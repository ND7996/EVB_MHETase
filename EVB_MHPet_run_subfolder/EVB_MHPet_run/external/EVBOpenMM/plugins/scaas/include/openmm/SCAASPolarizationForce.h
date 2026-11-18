#ifndef OPENMM_SCAASPOLARIZATIONFORCE_H_
#define OPENMM_SCAASPOLARIZATIONFORCE_H_

#include "openmm/Force.h"

namespace OpenMM {

class ForceImpl;

/**
 * Phase 2 scaffold for the future native SCAAS polarization force.
 *
 * This placeholder compiles and exports a force type so plugin build/load
 * workflows can be validated before kernels are implemented.
 */
class SCAASPolarizationForce : public Force {
public:
    SCAASPolarizationForce() = default;
    ~SCAASPolarizationForce() override = default;

    bool usesPeriodicBoundaryConditions() const override {
        return false;
    }

protected:
    ForceImpl* createImpl() const override;
};

}  // namespace OpenMM

#endif  // OPENMM_SCAASPOLARIZATIONFORCE_H_
