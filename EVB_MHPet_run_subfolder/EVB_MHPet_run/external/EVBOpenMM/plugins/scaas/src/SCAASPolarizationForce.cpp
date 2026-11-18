#include "openmm/SCAASPolarizationForce.h"

#include "openmm/OpenMMException.h"

using namespace OpenMM;

ForceImpl* SCAASPolarizationForce::createImpl() const {
    throw OpenMMException(
        "SCAASPolarizationForce is a Phase 2 scaffold. "
        "Native kernels are not implemented yet."
    );
}
