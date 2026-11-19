#include "openmm/common/CommonKernels.h"
#include "openmm/common/ComputeForceInfo.h"
#include "openmm/common/ComputeParameterInfo.h"
#include "openmm/common/ComputeParameterSet.h"
#include "openmm/common/ContextSelector.h"
#include "openmm/CustomCompoundBondForce.h"
#include "openmm/KernelFactory.h"
#include "openmm/OpenMMException.h"
#include "openmm/Platform.h"
#include "openmm/cuda/CudaContext.h"
#include "openmm/cuda/CudaPlatform.h"
#include "openmm/internal/ContextImpl.h"
#include "openmm/internal/CustomCompoundBondForceImpl.h"
#include "openmm/internal/ForceImpl.h"
#include "openmm/internal/windowsExport.h"

#include <algorithm>
#include <array>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

using namespace OpenMM;

extern "C" int scaas_reference_update(
    int n_molecules,
    const int* oxygen_indices,
    const int* hydrogen1_indices,
    const int* hydrogen2_indices,
    int n_shells,
    const double* shell_outer_radius_nm,
    const double* shell_thickness_nm,
    const double* shell_cstb,
    int n_atoms,
    const double* positions_nm_flat,
    double center_x,
    double center_y,
    double center_z,
    int update_correction,
    int charge_correction,
    int step,
    int update_interval,
    double* theta_corr,
    double* theta_corr_accumulator,
    double* out_active,
    double* out_targets,
    double* out_corrections
);

namespace {

class SCAASCudaCustomCompoundBondForceKernel;

struct CudaNativeRuntimeDiagnostics {
    long long reportCalls = 0;
    long long primeCalls = 0;
    long long lastUpdateStep = -1;
    long long computeNsTotal = 0;
    long long setParamsNsTotal = 0;
    long long globalsUploadNsTotal = 0;
    long long posqDownloadNsTotal = 0;
    long long posqUnpackNsTotal = 0;
    long long paramPackNsTotal = 0;
    long long totalUpdateNs = 0;
    long long executeCalls = 0;
    std::vector<double> thetaCorr;
};

std::mutex& diagnosticsMutex() {
    static std::mutex mutex;
    return mutex;
}

std::unordered_map<const CustomCompoundBondForce*, CudaNativeRuntimeDiagnostics>& diagnosticsRegistry() {
    static std::unordered_map<const CustomCompoundBondForce*, CudaNativeRuntimeDiagnostics> registry;
    return registry;
}

struct RuntimeRegistryKey {
    const CustomCompoundBondForce* force;
    const ContextImpl* context;

    bool operator==(const RuntimeRegistryKey& other) const {
        return force == other.force && context == other.context;
    }
};

struct RuntimeRegistryKeyHash {
    std::size_t operator()(const RuntimeRegistryKey& key) const {
        const auto forceHash = static_cast<std::size_t>(reinterpret_cast<std::uintptr_t>(key.force));
        const auto contextHash = static_cast<std::size_t>(reinterpret_cast<std::uintptr_t>(key.context));
        return forceHash ^ (contextHash << 1);
    }
};

std::mutex& runtimeRegistryMutex() {
    static std::mutex mutex;
    return mutex;
}

std::unordered_map<RuntimeRegistryKey, SCAASCudaCustomCompoundBondForceKernel*, RuntimeRegistryKeyHash>& runtimeRegistry() {
    static std::unordered_map<RuntimeRegistryKey, SCAASCudaCustomCompoundBondForceKernel*, RuntimeRegistryKeyHash> registry;
    return registry;
}

void registerRuntimeKernel(
    const CustomCompoundBondForce* force,
    const ContextImpl* context,
    SCAASCudaCustomCompoundBondForceKernel* kernel
) {
    if (force == nullptr || context == nullptr || kernel == nullptr) {
        return;
    }
    std::lock_guard<std::mutex> lock(runtimeRegistryMutex());
    runtimeRegistry()[RuntimeRegistryKey{force, context}] = kernel;
}

void unregisterRuntimeKernel(const CustomCompoundBondForce* force, const ContextImpl* context) {
    if (force == nullptr || context == nullptr) {
        return;
    }
    std::lock_guard<std::mutex> lock(runtimeRegistryMutex());
    runtimeRegistry().erase(RuntimeRegistryKey{force, context});
}

SCAASCudaCustomCompoundBondForceKernel* findRuntimeKernel(
    const CustomCompoundBondForce* force,
    const ContextImpl* context
) {
    if (force == nullptr || context == nullptr) {
        return nullptr;
    }
    std::lock_guard<std::mutex> lock(runtimeRegistryMutex());
    auto it = runtimeRegistry().find(RuntimeRegistryKey{force, context});
    if (it == runtimeRegistry().end()) {
        return nullptr;
    }
    return it->second;
}

class ContextImplAccessor : private ForceImpl {
public:
    static ContextImpl& get(Context& context) {
        static ContextImplAccessor accessor;
        return accessor.getContextImpl(context);
    }

    void initialize(ContextImpl& /* context */) override {
    }

    const Force& getOwner() const override {
        throw OpenMMException("ContextImplAccessor does not own a Force.");
    }

    double calcForcesAndEnergy(
        ContextImpl& /* context */,
        bool /* includeForces */,
        bool /* includeEnergy */,
        int /* groups */
    ) override {
        throw OpenMMException("ContextImplAccessor cannot evaluate forces.");
    }

    std::map<std::string, double> getDefaultParameters() override {
        return std::map<std::string, double>();
    }

    std::vector<std::string> getKernelNames() override {
        return std::vector<std::string>();
    }
};

void registerDiagnostics(const CustomCompoundBondForce* force, int shellCount) {
    if (force == nullptr) {
        return;
    }
    CudaNativeRuntimeDiagnostics diag;
    if (shellCount > 0) {
        diag.thetaCorr.assign(static_cast<std::size_t>(shellCount), 0.0);
    }
    std::lock_guard<std::mutex> lock(diagnosticsMutex());
    diagnosticsRegistry()[force] = std::move(diag);
}

void unregisterDiagnostics(const CustomCompoundBondForce* force) {
    if (force == nullptr) {
        return;
    }
    std::lock_guard<std::mutex> lock(diagnosticsMutex());
    diagnosticsRegistry().erase(force);
}

void publishDiagnostics(const CustomCompoundBondForce* force, const CudaNativeRuntimeDiagnostics& diagnostics) {
    if (force == nullptr) {
        return;
    }
    std::lock_guard<std::mutex> lock(diagnosticsMutex());
    diagnosticsRegistry()[force] = diagnostics;
}

bool copyDiagnostics(const CustomCompoundBondForce* force, CudaNativeRuntimeDiagnostics& diagnostics) {
    if (force == nullptr) {
        return false;
    }
    std::lock_guard<std::mutex> lock(diagnosticsMutex());
    auto it = diagnosticsRegistry().find(force);
    if (it == diagnosticsRegistry().end()) {
        return false;
    }
    diagnostics = it->second;
    return true;
}

int findGlobalParameterIndex(const CustomCompoundBondForce& force, const std::string& name) {
    for (int i = 0; i < force.getNumGlobalParameters(); ++i) {
        if (force.getGlobalParameterName(i) == name) {
            return i;
        }
    }
    return -1;
}

bool parseEnvBool(const char* value, bool defaultValue) {
    if (value == nullptr) {
        return defaultValue;
    }
    std::string token(value);
    std::transform(token.begin(), token.end(), token.begin(), [](unsigned char c) {
        return static_cast<char>(std::tolower(c));
    });
    if (token == "1" || token == "true" || token == "on" || token == "yes") {
        return true;
    }
    if (token == "0" || token == "false" || token == "off" || token == "no") {
        return false;
    }
    return defaultValue;
}

bool enableNativeDeviceUpdateKernel() {
    const bool disabled = parseEnvBool(std::getenv("EVBOPENMM_SCAAS_DISABLE_DEVICE_UPDATE"), false);
    if (disabled) {
        return false;
    }
    // After rollback, the hybrid device-update path is again explicit opt-in.
    const char* legacyOptIn = std::getenv("EVBOPENMM_SCAAS_EXPERIMENTAL_DEVICE_UPDATE");
    return parseEnvBool(legacyOptIn, false);
}

const std::string& nativeCudaUpdateKernelSource() {
    static const std::string source = R"(
extern "C" __device__ inline double scaasClamp(double value, double lo, double hi) {
    return (value < lo ? lo : (value > hi ? hi : value));
}

extern "C" __global__ void scaasComputeThetaShellKernel(
    int numBonds,
    int shellCount,
    double innerBoundary,
    double centerX,
    double centerY,
    double centerZ,
    const int* oxygenIndices,
    const int* hydrogen1Indices,
    const int* hydrogen2Indices,
    const double* shellOuterRadius,
    const float4* posq,
    double* thetaBuffer,
    int* shellIndexBuffer
) {
    const int mol = blockIdx.x * blockDim.x + threadIdx.x;
    if (mol >= numBonds || numBonds <= 0 || shellCount <= 0) {
        return;
    }

    const int oxygen = oxygenIndices[mol];
    const int hydrogen1 = hydrogen1Indices[mol];
    const int hydrogen2 = hydrogen2Indices[mol];

    const float4 o = posq[oxygen];
    const float4 h1 = posq[hydrogen1];
    const float4 h2 = posq[hydrogen2];

    const double mux = (double) h1.x + (double) h2.x - 2.0 * (double) o.x;
    const double muy = (double) h1.y + (double) h2.y - 2.0 * (double) o.y;
    const double muz = (double) h1.z + (double) h2.z - 2.0 * (double) o.z;
    const double rcx = (double) o.x - (double) centerX;
    const double rcy = (double) o.y - (double) centerY;
    const double rcz = (double) o.z - (double) centerZ;

    const double muNorm = sqrt(mux * mux + muy * muy + muz * muz);
    const double rcNorm = sqrt(rcx * rcx + rcy * rcy + rcz * rcz);

    double theta = 0.0;
    if (muNorm > 1e-12 && rcNorm > 1e-12) {
        double scp = (mux * rcx + muy * rcy + muz * rcz) / (muNorm * rcNorm);
        scp = scaasClamp(scp, -1.0, 1.0);
        theta = acos(scp);
    }
    thetaBuffer[mol] = theta;

    int shellIdx = -1;
    if (rcNorm > innerBoundary) {
        shellIdx = 0;
        for (int candidate = shellCount - 1; candidate > 0; --candidate) {
            if (rcNorm <= shellOuterRadius[candidate]) {
                shellIdx = candidate;
                break;
            }
        }
    }
    shellIndexBuffer[mol] = shellIdx;
}
)";
    return source;
}

class SCAASCudaCustomCompoundBondForceKernel : public CalcCustomCompoundBondForceKernel {
public:
    SCAASCudaCustomCompoundBondForceKernel(
        std::string name,
        const Platform& platform,
        CudaContext& cu,
        const System& system
    )
        : CalcCustomCompoundBondForceKernel(name, platform),
          cu(cu),
          system(system),
          forceInfo(nullptr),
          boundForce(nullptr),
          fallbackKernel(nullptr),
          nativeRuntimeEnabled(false),
          nativeDeviceKernelEnabled(false),
          nativeRuntimeTagged(false),
          numBonds(0),
          numAtoms(system.getNumParticles()),
          shellCount(0),
          chargeCorrectionEnabled(false),
          updateInterval(1),
          scaasEnableGlobalIndex(-1),
          centerXGlobalIndex(-1),
          centerYGlobalIndex(-1),
          centerZGlobalIndex(-1),
          deviceKernelModule(nullptr),
          deviceKernelFunction(nullptr),
          deviceOutputPackedParameters(false),
          packedParameterDevicePointer(0),
          activeParameterDevicePointer(0),
          targetParameterDevicePointer(0),
          correctionParameterDevicePointer(0),
          owningContext(nullptr),
          lastProcessedStep(std::numeric_limits<long long>::min()) {
    }

    ~SCAASCudaCustomCompoundBondForceKernel() override {
        if (nativeRuntimeEnabled) {
            unregisterDiagnostics(boundForce);
            unregisterRuntimeKernel(boundForce, owningContext);
        }
    }

    void initialize(const System& system, const CustomCompoundBondForce& force) override {
        boundForce = &force;
        nativeRuntimeTagged = isNativeRuntimeForce(force);
        if (!nativeRuntimeTagged) {
            initializeFallback(system, force);
            return;
        }
        if (cu.getNumContexts() != 1 || cu.getContextIndex() != 0) {
            initializeFallback(system, force);
            return;
        }
        if (force.getNumParticlesPerBond() != 3 || force.getNumPerBondParameters() != 3) {
            initializeFallback(system, force);
            return;
        }
        if (force.getNumTabulatedFunctions() != 0) {
            initializeFallback(system, force);
            return;
        }
        if (force.getPerBondParameterName(0) != "active" ||
            force.getPerBondParameterName(1) != "theta_target" ||
            force.getPerBondParameterName(2) != "theta_corr") {
            initializeFallback(system, force);
            return;
        }

        scaasEnableGlobalIndex = findGlobalParameterIndex(force, "scaas_enable");
        centerXGlobalIndex = findGlobalParameterIndex(force, "xc");
        centerYGlobalIndex = findGlobalParameterIndex(force, "yc");
        centerZGlobalIndex = findGlobalParameterIndex(force, "zc");
        const int updateIntervalIndex = findGlobalParameterIndex(force, "scaas_update_interval");
        const int chargeCorrectionIndex = findGlobalParameterIndex(force, "scaas_charge_correction");
        const int shellCountIndex = findGlobalParameterIndex(force, "scaas_shell_count");

        if (centerXGlobalIndex < 0 || centerYGlobalIndex < 0 || centerZGlobalIndex < 0 ||
            updateIntervalIndex < 0 || chargeCorrectionIndex < 0 || shellCountIndex < 0) {
            initializeFallback(system, force);
            return;
        }

        updateInterval = std::max(1, static_cast<int>(force.getGlobalParameterDefaultValue(updateIntervalIndex) + 0.5));
        chargeCorrectionEnabled = force.getGlobalParameterDefaultValue(chargeCorrectionIndex) > 0.5;
        shellCount = std::max(0, static_cast<int>(force.getGlobalParameterDefaultValue(shellCountIndex) + 0.5));

        shellOuterRadius.assign(static_cast<std::size_t>(shellCount), 0.0);
        shellThickness.assign(static_cast<std::size_t>(shellCount), 0.0);
        shellCstb.assign(static_cast<std::size_t>(shellCount), 0.0);
        for (int i = 0; i < shellCount; ++i) {
            const std::string suffix = std::to_string(i);
            const int outerIndex = findGlobalParameterIndex(force, "scaas_shell_outer_" + suffix);
            const int thicknessIndex = findGlobalParameterIndex(force, "scaas_shell_thickness_" + suffix);
            const int cstbIndex = findGlobalParameterIndex(force, "scaas_shell_cstb_" + suffix);
            if (outerIndex < 0 || thicknessIndex < 0 || cstbIndex < 0) {
                initializeFallback(system, force);
                return;
            }
            shellOuterRadius[static_cast<std::size_t>(i)] = force.getGlobalParameterDefaultValue(outerIndex);
            shellThickness[static_cast<std::size_t>(i)] = force.getGlobalParameterDefaultValue(thicknessIndex);
            shellCstb[static_cast<std::size_t>(i)] = force.getGlobalParameterDefaultValue(cstbIndex);
        }

        ContextSelector selector(cu);

        const int numContexts = cu.getNumContexts();
        const int startIndex = cu.getContextIndex() * force.getNumBonds() / numContexts;
        const int endIndex = (cu.getContextIndex() + 1) * force.getNumBonds() / numContexts;
        numBonds = endIndex - startIndex;

        bondAtoms.assign(static_cast<std::size_t>(numBonds), std::vector<int>(3, 0));
        oxygenIndices.assign(static_cast<std::size_t>(numBonds), 0);
        hydrogen1Indices.assign(static_cast<std::size_t>(numBonds), 0);
        hydrogen2Indices.assign(static_cast<std::size_t>(numBonds), 0);

        owningContext = cu.getPlatformData().context;

        params = std::make_unique<ComputeParameterSet>(
            cu,
            force.getNumPerBondParameters(),
            numBonds,
            "scaasCustomCompoundBondParams"
        );

        std::vector<std::vector<float>> paramValues(static_cast<std::size_t>(numBonds));
        for (int i = 0; i < numBonds; ++i) {
            std::vector<double> bondParameters;
            force.getBondParameters(startIndex + i, bondAtoms[static_cast<std::size_t>(i)], bondParameters);
            oxygenIndices[static_cast<std::size_t>(i)] = bondAtoms[static_cast<std::size_t>(i)][0];
            hydrogen1Indices[static_cast<std::size_t>(i)] = bondAtoms[static_cast<std::size_t>(i)][1];
            hydrogen2Indices[static_cast<std::size_t>(i)] = bondAtoms[static_cast<std::size_t>(i)][2];
            paramValues[static_cast<std::size_t>(i)].resize(static_cast<std::size_t>(bondParameters.size()));
            for (int j = 0; j < static_cast<int>(bondParameters.size()); ++j) {
                paramValues[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] =
                    static_cast<float>(bondParameters[static_cast<std::size_t>(j)]);
            }
        }
        params->setParameterValues(paramValues);

        forceInfo = new ForceInfo(force);
        cu.addForce(forceInfo);

        globalParamNames.resize(static_cast<std::size_t>(force.getNumGlobalParameters()));
        globalParamValues.resize(static_cast<std::size_t>(force.getNumGlobalParameters()));
        for (int i = 0; i < force.getNumGlobalParameters(); ++i) {
            globalParamNames[static_cast<std::size_t>(i)] = force.getGlobalParameterName(i);
            globalParamValues[static_cast<std::size_t>(i)] = static_cast<float>(force.getGlobalParameterDefaultValue(i));
        }

        std::map<std::string, std::string> variables;
        for (int i = 0; i < 3; ++i) {
            const std::string index = cu.intToString(i + 1);
            variables["x" + index] = "pos" + index + ".x";
            variables["y" + index] = "pos" + index + ".y";
            variables["z" + index] = "pos" + index + ".z";
        }
        for (int i = 0; i < force.getNumPerBondParameters(); ++i) {
            variables[force.getPerBondParameterName(i)] = "bondParams" + params->getParameterSuffix(i);
        }
        if (force.getNumGlobalParameters() > 0) {
            globals.initialize<float>(cu, force.getNumGlobalParameters(), "scaasCustomCompoundBondGlobals");
            globals.upload(globalParamValues);
            const std::string argumentName = cu.getBondedUtilities().addArgument(globals, "float");
            for (int i = 0; i < force.getNumGlobalParameters(); ++i) {
                variables[force.getGlobalParameterName(i)] = argumentName + "[" + cu.intToString(i) + "]";
            }
        }

        std::map<std::string, Lepton::CustomFunction*> functions;
        std::vector<std::pair<std::string, std::string>> functionDefinitions;
        std::vector<const TabulatedFunction*> functionList;

        Lepton::ParsedExpression energyExpression = CustomCompoundBondForceImpl::prepareExpression(force, functions);
        std::map<std::string, Lepton::ParsedExpression> expressionMap;
        std::stringstream compute;
        for (int i = 0; i < static_cast<int>(params->getParameterInfos().size()); ++i) {
            ComputeParameterInfo& parameterInfo = params->getParameterInfos()[static_cast<std::size_t>(i)];
            const std::string argName = cu.getBondedUtilities().addArgument(parameterInfo.getArray(), parameterInfo.getType());
            compute << parameterInfo.getType() << " bondParams" << (i + 1) << " = " << argName << "[index];\n";
        }
        expressionMap["energy += "] = energyExpression;
        for (int i = 0; i < force.getNumEnergyParameterDerivatives(); ++i) {
            const std::string paramName = force.getEnergyParameterDerivativeName(i);
            const std::string derivVariable = cu.getBondedUtilities().addEnergyParameterDerivative(paramName);
            expressionMap[derivVariable + " += "] = energyExpression.differentiate(paramName).optimize();
        }
        for (int i = 0; i < 3; ++i) {
            const std::string index = cu.intToString(i + 1);
            const std::string forceName = "force" + index;
            compute << "real3 " << forceName << " = make_real3(0);\n";
            expressionMap[forceName + ".x -= "] = energyExpression.differentiate("x" + index).optimize();
            expressionMap[forceName + ".y -= "] = energyExpression.differentiate("y" + index).optimize();
            expressionMap[forceName + ".z -= "] = energyExpression.differentiate("z" + index).optimize();
        }

        compute << cu.getExpressionUtilities().createExpressions(
            expressionMap,
            variables,
            functionList,
            functionDefinitions,
            "temp",
            "real",
            force.usesPeriodicBoundaryConditions()
        );

        cu.getBondedUtilities().addInteraction(bondAtoms, compute.str(), force.getForceGroup());

        activeValues.assign(static_cast<std::size_t>(numBonds), 0.0);
        targetValues.assign(static_cast<std::size_t>(numBonds), 0.0);
        correctionValues.assign(static_cast<std::size_t>(numBonds), 0.0);
        thetaCorr.assign(static_cast<std::size_t>(shellCount), 0.0);
        thetaCorrAccumulator.assign(static_cast<std::size_t>(shellCount), 0.0);
        positionBuffer.assign(static_cast<std::size_t>(3 * numAtoms), 0.0);
        posqBuffer.assign(static_cast<std::size_t>(numAtoms), mm_float4());
        initializeNativeDeviceKernelState();

        runtimeDiagnostics = CudaNativeRuntimeDiagnostics();
        runtimeDiagnostics.thetaCorr.assign(thetaCorr.begin(), thetaCorr.end());
        registerDiagnostics(boundForce, shellCount);
        publishDiagnostics(boundForce, runtimeDiagnostics);
        registerRuntimeKernel(boundForce, owningContext, this);

        nativeRuntimeEnabled = true;
    }

    double execute(ContextImpl& context, bool includeForces, bool includeEnergy) override {
        if (fallbackKernel != nullptr) {
            return fallbackKernel->execute(context, includeForces, includeEnergy);
        }

        return executeRuntimeUpdate(context, context.getStepCount(), true);
    }

    void triggerNativeUpdate(ContextImpl& context, long long step) {
        if (fallbackKernel != nullptr) {
            throw OpenMMException("SCAAS native CUDA runtime hook is unavailable for fallback kernels.");
        }
        executeRuntimeUpdate(context, step, false);
    }

private:
    void synchronizeGlobalParameters(ContextImpl& context) {
        if (!globals.isInitialized()) {
            return;
        }

        ContextSelector selector(cu);
        bool changed = false;
        for (int i = 0; i < static_cast<int>(globalParamNames.size()); ++i) {
            const float value = static_cast<float>(context.getParameter(globalParamNames[static_cast<std::size_t>(i)]));
            if (value != globalParamValues[static_cast<std::size_t>(i)]) {
                changed = true;
            }
            globalParamValues[static_cast<std::size_t>(i)] = value;
        }
        if (changed) {
            const auto globalsUploadStart = std::chrono::steady_clock::now();
            globals.upload(globalParamValues);
            runtimeDiagnostics.globalsUploadNsTotal += std::chrono::duration_cast<std::chrono::nanoseconds>(
                std::chrono::steady_clock::now() - globalsUploadStart
            ).count();
        }
    }

    double executeRuntimeUpdate(ContextImpl& context, long long step, bool countExecuteCall) {
        ContextSelector selector(cu);
        if (countExecuteCall) {
            runtimeDiagnostics.executeCalls += 1;
        }
        synchronizeGlobalParameters(context);

        if (!nativeRuntimeEnabled || numBonds == 0) {
            publishDiagnostics(boundForce, runtimeDiagnostics);
            return 0.0;
        }

        if (step == lastProcessedStep) {
            publishDiagnostics(boundForce, runtimeDiagnostics);
            return 0.0;
        }

        if (scaasEnableGlobalIndex >= 0 &&
            globalParamValues[static_cast<std::size_t>(scaasEnableGlobalIndex)] <= 0.0f) {
            lastProcessedStep = step;
            publishDiagnostics(boundForce, runtimeDiagnostics);
            return 0.0;
        }

        const auto totalStart = std::chrono::steady_clock::now();

        const bool isPrimeUpdate = (lastProcessedStep == std::numeric_limits<long long>::min());
        const int updateCorrection = isPrimeUpdate ? 0 : 1;
        NativeUpdateTiming timing;
        if (nativeDeviceKernelEnabled) {
            executeDeviceKernelUpdate(step, updateCorrection, timing);
        }
        else {
            executeHostStagedUpdate(step, updateCorrection, timing);
        }

        if (isPrimeUpdate) {
            runtimeDiagnostics.primeCalls += 1;
        }
        else {
            runtimeDiagnostics.reportCalls += 1;
            runtimeDiagnostics.lastUpdateStep = step;
        }

        runtimeDiagnostics.computeNsTotal += timing.computeNs;
        runtimeDiagnostics.setParamsNsTotal += timing.setParamsNs;
        runtimeDiagnostics.posqDownloadNsTotal += timing.posqDownloadNs;
        runtimeDiagnostics.posqUnpackNsTotal += timing.posqUnpackNs;
        runtimeDiagnostics.paramPackNsTotal += timing.paramPackNs;
        runtimeDiagnostics.totalUpdateNs += std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now() - totalStart
        ).count();
        runtimeDiagnostics.thetaCorr.assign(thetaCorr.begin(), thetaCorr.end());

        lastProcessedStep = step;
        publishDiagnostics(boundForce, runtimeDiagnostics);
        return 0.0;
    }

    void copyParametersToContext(ContextImpl& context, const CustomCompoundBondForce& force) override {
        if (fallbackKernel != nullptr) {
            fallbackKernel->copyParametersToContext(context, force);
            return;
        }

        ContextSelector selector(cu);
        const int numContexts = cu.getNumContexts();
        const int startIndex = cu.getContextIndex() * force.getNumBonds() / numContexts;
        const int endIndex = (cu.getContextIndex() + 1) * force.getNumBonds() / numContexts;
        if (numBonds != endIndex - startIndex) {
            throw OpenMMException("updateParametersInContext: The number of bonds has changed");
        }
        if (numBonds == 0) {
            return;
        }

        std::vector<std::vector<float>> paramValues(static_cast<std::size_t>(numBonds));
        std::vector<int> particles;
        std::vector<double> parameters;
        for (int i = 0; i < numBonds; ++i) {
            force.getBondParameters(startIndex + i, particles, parameters);
            paramValues[static_cast<std::size_t>(i)].resize(static_cast<std::size_t>(parameters.size()));
            for (int j = 0; j < static_cast<int>(parameters.size()); ++j) {
                paramValues[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] =
                    static_cast<float>(parameters[static_cast<std::size_t>(j)]);
            }
        }
        params->setParameterValues(paramValues);
        cu.invalidateMolecules(forceInfo);
    }

    struct NativeUpdateTiming {
        long long computeNs = 0;
        long long setParamsNs = 0;
        long long posqDownloadNs = 0;
        long long posqUnpackNs = 0;
        long long paramPackNs = 0;
    };

    class ForceInfo : public ComputeForceInfo {
    public:
        explicit ForceInfo(const CustomCompoundBondForce& force) : force(force) {
        }

        int getNumParticleGroups() override {
            return force.getNumBonds();
        }

        void getParticlesInGroup(int index, std::vector<int>& particles) override {
            thread_local static std::vector<double> parameters;
            force.getBondParameters(index, particles, parameters);
        }

        bool areGroupsIdentical(int group1, int group2) override {
            thread_local static std::vector<int> particles;
            thread_local static std::vector<double> parameters1;
            thread_local static std::vector<double> parameters2;
            force.getBondParameters(group1, particles, parameters1);
            force.getBondParameters(group2, particles, parameters2);
            if (parameters1.size() != parameters2.size()) {
                return false;
            }
            for (int i = 0; i < static_cast<int>(parameters1.size()); ++i) {
                if (parameters1[static_cast<std::size_t>(i)] != parameters2[static_cast<std::size_t>(i)]) {
                    return false;
                }
            }
            return true;
        }

    private:
        const CustomCompoundBondForce& force;
    };

    void initializeNativeDeviceKernelState() {
        nativeDeviceKernelEnabled = false;
        deviceKernelModule = nullptr;
        deviceKernelFunction = nullptr;
        packedParameterArray = nullptr;
        activeParameterArray = nullptr;
        targetParameterArray = nullptr;
        correctionParameterArray = nullptr;
        deviceOutputPackedParameters = false;
        packedParameterDevicePointer = 0;
        activeParameterDevicePointer = 0;
        targetParameterDevicePointer = 0;
        correctionParameterDevicePointer = 0;

        if (numBonds <= 0 || shellCount <= 0) {
            return;
        }
        if (!enableNativeDeviceUpdateKernel()) {
            return;
        }
        if (cu.getUseDoublePrecision()) {
            return;
        }

        try {
            auto& parameterInfos = params->getParameterInfos();
            if (parameterInfos.size() == 1) {
                ComputeParameterInfo& info = parameterInfos[0];
                if (info.getType() != "float4") {
                    return;
                }
                packedParameterArray = &cu.unwrap(info.getArray());
                packedParameterDevicePointer = packedParameterArray->getDevicePointer();
                if (packedParameterDevicePointer == 0) {
                    return;
                }
                deviceOutputPackedParameters = true;
            }
            else if (parameterInfos.size() == 3) {
                for (ComputeParameterInfo& info : parameterInfos) {
                    if (info.getNumComponents() != 1 || info.getType() != "float") {
                        return;
                    }
                }
                activeParameterArray = &cu.unwrap(parameterInfos[0].getArray());
                targetParameterArray = &cu.unwrap(parameterInfos[1].getArray());
                correctionParameterArray = &cu.unwrap(parameterInfos[2].getArray());
                activeParameterDevicePointer = activeParameterArray->getDevicePointer();
                targetParameterDevicePointer = targetParameterArray->getDevicePointer();
                correctionParameterDevicePointer = correctionParameterArray->getDevicePointer();
                if (activeParameterDevicePointer == 0 || targetParameterDevicePointer == 0 || correctionParameterDevicePointer == 0) {
                    return;
                }
                deviceOutputPackedParameters = false;
            }
            else {
                return;
            }

            oxygenIndexDeviceArray.initialize<int>(cu, numBonds, "scaasOxygenIndices");
            hydrogen1IndexDeviceArray.initialize<int>(cu, numBonds, "scaasHydrogen1Indices");
            hydrogen2IndexDeviceArray.initialize<int>(cu, numBonds, "scaasHydrogen2Indices");
            oxygenIndexDeviceArray.upload(oxygenIndices);
            hydrogen1IndexDeviceArray.upload(hydrogen1Indices);
            hydrogen2IndexDeviceArray.upload(hydrogen2Indices);

            shellOuterRadiusDeviceArray.initialize<double>(cu, shellCount, "scaasShellOuter");
            shellOuterRadiusDeviceArray.upload(shellOuterRadius);

            thetaDeviceScratchArray.initialize<double>(cu, numBonds, "scaasThetaScratch");
            shellIndexDeviceScratchArray.initialize<int>(cu, numBonds, "scaasShellIndexScratch");
            thetaDeviceHostBuffer.assign(static_cast<std::size_t>(numBonds), 0.0);
            shellIndexDeviceHostBuffer.assign(static_cast<std::size_t>(numBonds), -1);
            shellMembersHost.assign(static_cast<std::size_t>(shellCount), std::vector<int>());
            if (deviceOutputPackedParameters) {
                packedParameterHostBuffer.assign(
                    static_cast<std::size_t>(numBonds),
                    mm_float4(0.0f, 0.0f, 0.0f, 0.0f)
                );
            }
            else {
                activeParameterHostBuffer.assign(static_cast<std::size_t>(numBonds), 0.0f);
                targetParameterHostBuffer.assign(static_cast<std::size_t>(numBonds), 0.0f);
                correctionParameterHostBuffer.assign(static_cast<std::size_t>(numBonds), 0.0f);
            }

            deviceKernelModule = cu.createModule(nativeCudaUpdateKernelSource());
            deviceKernelFunction = cu.getKernel(deviceKernelModule, "scaasComputeThetaShellKernel");
            nativeDeviceKernelEnabled = (deviceKernelFunction != nullptr);
        }
        catch (...) {
            nativeDeviceKernelEnabled = false;
            deviceKernelModule = nullptr;
            deviceKernelFunction = nullptr;
            packedParameterArray = nullptr;
            activeParameterArray = nullptr;
            targetParameterArray = nullptr;
            correctionParameterArray = nullptr;
            deviceOutputPackedParameters = false;
            packedParameterDevicePointer = 0;
            activeParameterDevicePointer = 0;
            targetParameterDevicePointer = 0;
            correctionParameterDevicePointer = 0;
        }
    }

    void executeDeviceKernelUpdate(long long step, int updateCorrection, NativeUpdateTiming& timing) {
        if (!nativeDeviceKernelEnabled || deviceKernelFunction == nullptr) {
            throw OpenMMException("SCAAS CUDA device update kernel is not initialized.");
        }

        const auto stageStart = std::chrono::steady_clock::now();
        int numBondsValue = numBonds;
        int shellCountValue = shellCount;
        double innerBoundaryValue =
            shellOuterRadius[static_cast<std::size_t>(shellCount - 1)] - shellThickness[static_cast<std::size_t>(shellCount - 1)]
        ;
        double centerXValue = static_cast<double>(globalParamValues[static_cast<std::size_t>(centerXGlobalIndex)]);
        double centerYValue = static_cast<double>(globalParamValues[static_cast<std::size_t>(centerYGlobalIndex)]);
        double centerZValue = static_cast<double>(globalParamValues[static_cast<std::size_t>(centerZGlobalIndex)]);

        CUdeviceptr oxygenPtr = oxygenIndexDeviceArray.getDevicePointer();
        CUdeviceptr hydrogen1Ptr = hydrogen1IndexDeviceArray.getDevicePointer();
        CUdeviceptr hydrogen2Ptr = hydrogen2IndexDeviceArray.getDevicePointer();
        CUdeviceptr shellOuterPtr = shellOuterRadiusDeviceArray.getDevicePointer();
        CUdeviceptr posqPtr = cu.getPosq().getDevicePointer();
        CUdeviceptr thetaScratchPtr = thetaDeviceScratchArray.getDevicePointer();
        CUdeviceptr shellIndexScratchPtr = shellIndexDeviceScratchArray.getDevicePointer();

        void* args[] = {
            &numBondsValue,
            &shellCountValue,
            &innerBoundaryValue,
            &centerXValue,
            &centerYValue,
            &centerZValue,
            &oxygenPtr,
            &hydrogen1Ptr,
            &hydrogen2Ptr,
            &shellOuterPtr,
            &posqPtr,
            &thetaScratchPtr,
            &shellIndexScratchPtr
        };

        const int kernelBlockSize = std::min(256, cu.getMaxThreadBlockSize());
        cu.executeKernel(deviceKernelFunction, args, numBondsValue, kernelBlockSize);

        thetaDeviceScratchArray.download(thetaDeviceHostBuffer);
        shellIndexDeviceScratchArray.download(shellIndexDeviceHostBuffer);

        if (updateCorrection && chargeCorrectionEnabled && step > 0 && (step % updateInterval) == 0) {
            for (int shellIdx = 0; shellIdx < shellCount; ++shellIdx) {
                const double cstbClamped = std::max(-1.0, std::min(1.0, shellCstb[static_cast<std::size_t>(shellIdx)]));
                const double targetMean = std::acos(cstbClamped);
                thetaCorr[static_cast<std::size_t>(shellIdx)] +=
                    thetaCorrAccumulator[static_cast<std::size_t>(shellIdx)] / static_cast<double>(updateInterval) - targetMean;
                thetaCorrAccumulator[static_cast<std::size_t>(shellIdx)] = 0.0;
            }
        }

        if (deviceOutputPackedParameters) {
            std::fill(
                packedParameterHostBuffer.begin(),
                packedParameterHostBuffer.end(),
                mm_float4(0.0f, 0.0f, 0.0f, 0.0f)
            );
        }
        else {
            std::fill(activeParameterHostBuffer.begin(), activeParameterHostBuffer.end(), 0.0f);
            std::fill(targetParameterHostBuffer.begin(), targetParameterHostBuffer.end(), 0.0f);
            std::fill(correctionParameterHostBuffer.begin(), correctionParameterHostBuffer.end(), 0.0f);
        }

        for (auto& members : shellMembersHost) {
            members.clear();
        }

        for (int mol = 0; mol < numBonds; ++mol) {
            const int shellIdx = shellIndexDeviceHostBuffer[static_cast<std::size_t>(mol)];
            if (shellIdx < 0 || shellIdx >= shellCount) {
                continue;
            }
            shellMembersHost[static_cast<std::size_t>(shellIdx)].push_back(mol);
        }

        for (int shellIdx = 0; shellIdx < shellCount; ++shellIdx) {
            auto& members = shellMembersHost[static_cast<std::size_t>(shellIdx)];
            if (members.empty()) {
                continue;
            }
            std::sort(
                members.begin(),
                members.end(),
                [this](int left, int right) {
                    const double thetaLeft = thetaDeviceHostBuffer[static_cast<std::size_t>(left)];
                    const double thetaRight = thetaDeviceHostBuffer[static_cast<std::size_t>(right)];
                    if (thetaLeft < thetaRight) {
                        return true;
                    }
                    if (thetaRight < thetaLeft) {
                        return false;
                    }
                    return left < right;
                }
            );

            const int memberCount = static_cast<int>(members.size());
            const double shellThetaCorrValue = thetaCorr[static_cast<std::size_t>(shellIdx)];
            const double cstb = shellCstb[static_cast<std::size_t>(shellIdx)];
            double shellThetaSum = 0.0;
            for (int rank = 1; rank <= memberCount; ++rank) {
                const int mol = members[static_cast<std::size_t>(rank - 1)];
                double arg = 1.0 + (1.0 - 2.0 * static_cast<double>(rank)) / static_cast<double>(memberCount);
                arg = std::max(-1.0, std::min(1.0, arg));
                const double thetaRank = std::acos(arg);
                double theta0 = thetaRank - 1.5 * std::sin(thetaRank) * cstb;
                theta0 = std::max(0.0, std::min(3.1415926535897932384626433832795, theta0));

                if (deviceOutputPackedParameters) {
                    packedParameterHostBuffer[static_cast<std::size_t>(mol)] =
                        mm_float4(1.0f, static_cast<float>(theta0), static_cast<float>(shellThetaCorrValue), 0.0f);
                }
                else {
                    activeParameterHostBuffer[static_cast<std::size_t>(mol)] = 1.0f;
                    targetParameterHostBuffer[static_cast<std::size_t>(mol)] = static_cast<float>(theta0);
                    correctionParameterHostBuffer[static_cast<std::size_t>(mol)] =
                        static_cast<float>(shellThetaCorrValue);
                }
                shellThetaSum += thetaDeviceHostBuffer[static_cast<std::size_t>(mol)];
            }
            if (updateCorrection && chargeCorrectionEnabled) {
                thetaCorrAccumulator[static_cast<std::size_t>(shellIdx)] +=
                    shellThetaSum / static_cast<double>(memberCount);
            }
        }

        const auto beforeUpload = std::chrono::steady_clock::now();
        timing.computeNs = std::chrono::duration_cast<std::chrono::nanoseconds>(beforeUpload - stageStart).count();
        if (deviceOutputPackedParameters) {
            if (packedParameterArray == nullptr) {
                throw OpenMMException("SCAAS CUDA packed parameter array is unavailable.");
            }
            packedParameterArray->upload(packedParameterHostBuffer);
        }
        else {
            if (activeParameterArray == nullptr || targetParameterArray == nullptr || correctionParameterArray == nullptr) {
                throw OpenMMException("SCAAS CUDA split parameter arrays are unavailable.");
            }
            activeParameterArray->upload(activeParameterHostBuffer);
            targetParameterArray->upload(targetParameterHostBuffer);
            correctionParameterArray->upload(correctionParameterHostBuffer);
        }
        timing.setParamsNs =
            std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - beforeUpload).count();
    }

    void executeHostStagedUpdate(long long step, int updateCorrection, NativeUpdateTiming& timing) {
        const auto downloadStart = std::chrono::steady_clock::now();
        cu.getPosq().download(posqBuffer);
        timing.posqDownloadNs = std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now() - downloadStart
        ).count();

        const auto unpackStart = std::chrono::steady_clock::now();
        for (int atom = 0; atom < numAtoms; ++atom) {
            const mm_float4& xyzq = posqBuffer[static_cast<std::size_t>(atom)];
            const std::size_t offset = static_cast<std::size_t>(3 * atom);
            positionBuffer[offset] = static_cast<double>(xyzq.x);
            positionBuffer[offset + 1] = static_cast<double>(xyzq.y);
            positionBuffer[offset + 2] = static_cast<double>(xyzq.z);
        }
        timing.posqUnpackNs = std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now() - unpackStart
        ).count();

        const auto computeStart = std::chrono::steady_clock::now();
        const int status = scaas_reference_update(
            numBonds,
            oxygenIndices.data(),
            hydrogen1Indices.data(),
            hydrogen2Indices.data(),
            shellCount,
            shellOuterRadius.empty() ? nullptr : shellOuterRadius.data(),
            shellThickness.empty() ? nullptr : shellThickness.data(),
            shellCstb.empty() ? nullptr : shellCstb.data(),
            numAtoms,
            positionBuffer.data(),
            static_cast<double>(globalParamValues[static_cast<std::size_t>(centerXGlobalIndex)]),
            static_cast<double>(globalParamValues[static_cast<std::size_t>(centerYGlobalIndex)]),
            static_cast<double>(globalParamValues[static_cast<std::size_t>(centerZGlobalIndex)]),
            updateCorrection,
            chargeCorrectionEnabled ? 1 : 0,
            static_cast<int>(step),
            updateInterval,
            thetaCorr.empty() ? nullptr : thetaCorr.data(),
            thetaCorrAccumulator.empty() ? nullptr : thetaCorrAccumulator.data(),
            activeValues.data(),
            targetValues.data(),
            correctionValues.data()
        );
        if (status != 0) {
            throw OpenMMException("SCAAS native CUDA runtime update failed.");
        }
        timing.computeNs = std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now() - computeStart
        ).count();

        const auto packStart = std::chrono::steady_clock::now();
        std::vector<std::vector<float>> paramValues(static_cast<std::size_t>(numBonds), std::vector<float>(3, 0.0f));
        for (int i = 0; i < numBonds; ++i) {
            paramValues[static_cast<std::size_t>(i)][0] = static_cast<float>(activeValues[static_cast<std::size_t>(i)]);
            paramValues[static_cast<std::size_t>(i)][1] = static_cast<float>(targetValues[static_cast<std::size_t>(i)]);
            paramValues[static_cast<std::size_t>(i)][2] = static_cast<float>(correctionValues[static_cast<std::size_t>(i)]);
        }
        timing.paramPackNs = std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now() - packStart
        ).count();

        const auto setParamsStart = std::chrono::steady_clock::now();
        params->setParameterValues(paramValues);
        timing.setParamsNs = std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now() - setParamsStart
        ).count();
    }

    bool isNativeRuntimeForce(const CustomCompoundBondForce& force) const {
        const int index = findGlobalParameterIndex(force, "scaas_native_runtime");
        if (index < 0) {
            return false;
        }
        return force.getGlobalParameterDefaultValue(index) > 0.5;
    }

    void initializeFallback(const System& system, const CustomCompoundBondForce& force) {
        fallbackKernel = std::make_unique<CommonCalcCustomCompoundBondForceKernel>(
            getName(),
            getPlatform(),
            cu,
            system
        );
        fallbackKernel->initialize(system, force);
    }

    CudaContext& cu;
    const System& system;

    ForceInfo* forceInfo;
    const CustomCompoundBondForce* boundForce;
    std::unique_ptr<CommonCalcCustomCompoundBondForceKernel> fallbackKernel;
    std::unique_ptr<ComputeParameterSet> params;
    ComputeArray globals;

    bool nativeRuntimeEnabled;
    bool nativeDeviceKernelEnabled;
    bool nativeRuntimeTagged;
    int numBonds;
    int numAtoms;
    int shellCount;
    bool chargeCorrectionEnabled;
    int updateInterval;

    int scaasEnableGlobalIndex;
    int centerXGlobalIndex;
    int centerYGlobalIndex;
    int centerZGlobalIndex;

    CUmodule deviceKernelModule;
    CUfunction deviceKernelFunction;
    bool deviceOutputPackedParameters;
    CudaArray* packedParameterArray;
    CudaArray* activeParameterArray;
    CudaArray* targetParameterArray;
    CudaArray* correctionParameterArray;
    CUdeviceptr packedParameterDevicePointer;
    CUdeviceptr activeParameterDevicePointer;
    CUdeviceptr targetParameterDevicePointer;
    CUdeviceptr correctionParameterDevicePointer;

    std::vector<std::string> globalParamNames;
    std::vector<float> globalParamValues;

    std::vector<std::vector<int>> bondAtoms;
    std::vector<int> oxygenIndices;
    std::vector<int> hydrogen1Indices;
    std::vector<int> hydrogen2Indices;

    std::vector<double> shellOuterRadius;
    std::vector<double> shellThickness;
    std::vector<double> shellCstb;

    std::vector<double> thetaCorr;
    std::vector<double> thetaCorrAccumulator;

    CudaArray oxygenIndexDeviceArray;
    CudaArray hydrogen1IndexDeviceArray;
    CudaArray hydrogen2IndexDeviceArray;
    CudaArray shellOuterRadiusDeviceArray;
    CudaArray thetaDeviceScratchArray;
    CudaArray shellIndexDeviceScratchArray;
    std::vector<double> thetaDeviceHostBuffer;
    std::vector<int> shellIndexDeviceHostBuffer;
    std::vector<std::vector<int>> shellMembersHost;
    std::vector<mm_float4> packedParameterHostBuffer;
    std::vector<float> activeParameterHostBuffer;
    std::vector<float> targetParameterHostBuffer;
    std::vector<float> correctionParameterHostBuffer;

    std::vector<double> activeValues;
    std::vector<double> targetValues;
    std::vector<double> correctionValues;

    std::vector<double> positionBuffer;
    std::vector<mm_float4> posqBuffer;

    ContextImpl* owningContext;
    long long lastProcessedStep;
    CudaNativeRuntimeDiagnostics runtimeDiagnostics;
};

class SCAASCudaKernelFactory : public KernelFactory {
public:
    KernelImpl* createKernelImpl(std::string name, const Platform& platform, ContextImpl& context) const override {
        CudaContext& cu = *static_cast<CudaPlatform::PlatformData*>(context.getPlatformData())->contexts[0];
        if (name == CalcCustomCompoundBondForceKernel::Name()) {
            return new SCAASCudaCustomCompoundBondForceKernel(name, platform, cu, context.getSystem());
        }
        throw OpenMMException(("Illegal kernel name requested from SCAAS CUDA factory: " + name).c_str());
    }
};

}  // namespace

extern "C" OPENMM_EXPORT int scaas_cuda_runtime_is_registered(void* force_ptr) {
    if (force_ptr == nullptr) {
        return 0;
    }
    const auto* force = reinterpret_cast<const CustomCompoundBondForce*>(force_ptr);
    CudaNativeRuntimeDiagnostics diagnostics;
    return copyDiagnostics(force, diagnostics) ? 1 : 0;
}

extern "C" OPENMM_EXPORT int scaas_cuda_runtime_get_diagnostics(
    void* force_ptr,
    int max_shells,
    double* out_theta_corr,
    int* out_shell_count,
    long long* out_report_calls,
    long long* out_prime_calls,
    long long* out_last_update_step,
    long long* out_compute_ns_total,
    long long* out_set_params_ns_total,
    long long* out_total_update_ns,
    long long* out_execute_calls
) {
    if (force_ptr == nullptr || out_shell_count == nullptr || out_report_calls == nullptr ||
        out_prime_calls == nullptr || out_last_update_step == nullptr || out_compute_ns_total == nullptr ||
        out_set_params_ns_total == nullptr || out_total_update_ns == nullptr || out_execute_calls == nullptr) {
        return 1;
    }

    const auto* force = reinterpret_cast<const CustomCompoundBondForce*>(force_ptr);
    CudaNativeRuntimeDiagnostics diagnostics;
    if (!copyDiagnostics(force, diagnostics)) {
        return 2;
    }

    *out_report_calls = diagnostics.reportCalls;
    *out_prime_calls = diagnostics.primeCalls;
    *out_last_update_step = diagnostics.lastUpdateStep;
    *out_compute_ns_total = diagnostics.computeNsTotal;
    *out_set_params_ns_total = diagnostics.setParamsNsTotal;
    *out_total_update_ns = diagnostics.totalUpdateNs;
    *out_execute_calls = diagnostics.executeCalls;

    const int shellCountValue = static_cast<int>(diagnostics.thetaCorr.size());
    *out_shell_count = shellCountValue;

    if (max_shells < 0) {
        return 3;
    }
    if (shellCountValue > 0 && max_shells > 0 && out_theta_corr != nullptr) {
        const int copyCount = std::min(shellCountValue, max_shells);
        for (int i = 0; i < copyCount; ++i) {
            out_theta_corr[i] = diagnostics.thetaCorr[static_cast<std::size_t>(i)];
        }
    }
    return 0;
}

extern "C" OPENMM_EXPORT int scaas_cuda_runtime_get_diagnostics_ex(
    void* force_ptr,
    int max_shells,
    double* out_theta_corr,
    int* out_shell_count,
    long long* out_report_calls,
    long long* out_prime_calls,
    long long* out_last_update_step,
    long long* out_compute_ns_total,
    long long* out_set_params_ns_total,
    long long* out_total_update_ns,
    long long* out_execute_calls,
    long long* out_globals_upload_ns_total,
    long long* out_posq_download_ns_total,
    long long* out_posq_unpack_ns_total,
    long long* out_param_pack_ns_total
) {
    if (force_ptr == nullptr || out_shell_count == nullptr || out_report_calls == nullptr ||
        out_prime_calls == nullptr || out_last_update_step == nullptr || out_compute_ns_total == nullptr ||
        out_set_params_ns_total == nullptr || out_total_update_ns == nullptr || out_execute_calls == nullptr ||
        out_globals_upload_ns_total == nullptr || out_posq_download_ns_total == nullptr ||
        out_posq_unpack_ns_total == nullptr || out_param_pack_ns_total == nullptr) {
        return 1;
    }

    const auto* force = reinterpret_cast<const CustomCompoundBondForce*>(force_ptr);
    CudaNativeRuntimeDiagnostics diagnostics;
    if (!copyDiagnostics(force, diagnostics)) {
        return 2;
    }

    *out_report_calls = diagnostics.reportCalls;
    *out_prime_calls = diagnostics.primeCalls;
    *out_last_update_step = diagnostics.lastUpdateStep;
    *out_compute_ns_total = diagnostics.computeNsTotal;
    *out_set_params_ns_total = diagnostics.setParamsNsTotal;
    *out_total_update_ns = diagnostics.totalUpdateNs;
    *out_execute_calls = diagnostics.executeCalls;
    *out_globals_upload_ns_total = diagnostics.globalsUploadNsTotal;
    *out_posq_download_ns_total = diagnostics.posqDownloadNsTotal;
    *out_posq_unpack_ns_total = diagnostics.posqUnpackNsTotal;
    *out_param_pack_ns_total = diagnostics.paramPackNsTotal;

    const int shellCountValue = static_cast<int>(diagnostics.thetaCorr.size());
    *out_shell_count = shellCountValue;

    if (max_shells < 0) {
        return 3;
    }
    if (shellCountValue > 0 && max_shells > 0 && out_theta_corr != nullptr) {
        const int copyCount = std::min(shellCountValue, max_shells);
        for (int i = 0; i < copyCount; ++i) {
            out_theta_corr[i] = diagnostics.thetaCorr[static_cast<std::size_t>(i)];
        }
    }
    return 0;
}

extern "C" OPENMM_EXPORT int scaas_cuda_runtime_trigger_update(
    void* force_ptr,
    void* context_ptr,
    long long step
) {
    if (force_ptr == nullptr || context_ptr == nullptr) {
        return 1;
    }

    const auto* force = reinterpret_cast<const CustomCompoundBondForce*>(force_ptr);
    auto* context = reinterpret_cast<Context*>(context_ptr);
    ContextImpl& contextImpl = ContextImplAccessor::get(*context);
    auto* kernel = findRuntimeKernel(force, &contextImpl);
    if (kernel == nullptr) {
        return 2;
    }

    try {
        kernel->triggerNativeUpdate(contextImpl, step);
    }
    catch (...) {
        return 3;
    }
    return 0;
}

extern "C" OPENMM_EXPORT void registerSCAASCudaKernelFactories() {
    try {
        Platform& platform = Platform::getPlatformByName("CUDA");
        platform.registerKernelFactory(CalcCustomCompoundBondForceKernel::Name(), new SCAASCudaKernelFactory());
    }
    catch (...) {
        // CUDA platform unavailable; keep plugin loadable on other platforms.
    }
}
