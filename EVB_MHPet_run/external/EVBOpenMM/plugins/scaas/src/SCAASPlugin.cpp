#include "openmm/internal/windowsExport.h"

#ifndef SCAAS_CUDA_DISABLED
extern "C" OPENMM_EXPORT void registerSCAASCudaKernelFactories();
#endif

/**
 * Plugin entry points discovered by OpenMM when loading dynamic plugin
 * libraries. Phase 2 intentionally registers no kernels yet.
 */
extern "C" OPENMM_EXPORT void registerPlatforms() {
}

extern "C" OPENMM_EXPORT void registerKernelFactories() {
#ifndef SCAAS_CUDA_DISABLED
    registerSCAASCudaKernelFactories();
#endif
}
