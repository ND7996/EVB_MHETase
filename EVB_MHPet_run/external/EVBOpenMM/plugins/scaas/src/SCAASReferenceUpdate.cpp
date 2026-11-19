#include "openmm/internal/windowsExport.h"
#include "openmm/CustomCompoundBondForce.h"

#include <algorithm>
#include <cmath>
#include <vector>

namespace {

constexpr double PI = 3.14159265358979323846;

inline double clampValue(double value, double minValue, double maxValue) {
    if (value < minValue) {
        return minValue;
    }
    if (value > maxValue) {
        return maxValue;
    }
    return value;
}

}  // namespace

extern "C" OPENMM_EXPORT int scaas_reference_update(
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
) {
    if (n_molecules < 0 || n_shells < 0 || n_atoms < 0 || update_interval <= 0) {
        return 1;
    }
    if (!oxygen_indices || !hydrogen1_indices || !hydrogen2_indices || !positions_nm_flat ||
        !out_active || !out_targets || !out_corrections) {
        return 2;
    }
    if (n_shells > 0 && (!shell_outer_radius_nm || !shell_thickness_nm || !shell_cstb || !theta_corr ||
                         !theta_corr_accumulator)) {
        return 3;
    }

    if (update_correction && charge_correction && n_shells > 0 && step > 0 && (step % update_interval) == 0) {
        for (int shell_idx = 0; shell_idx < n_shells; ++shell_idx) {
            const double cstb_clamped = clampValue(shell_cstb[shell_idx], -1.0, 1.0);
            const double target_mean = std::acos(cstb_clamped);
            theta_corr[shell_idx] += theta_corr_accumulator[shell_idx] / static_cast<double>(update_interval) - target_mean;
            theta_corr_accumulator[shell_idx] = 0.0;
        }
    }

    std::vector<double> theta(n_molecules, 0.0);
    std::vector<double> radial(n_molecules, 0.0);

    for (int idx = 0; idx < n_molecules; ++idx) {
        const int o_idx = oxygen_indices[idx];
        const int h1_idx = hydrogen1_indices[idx];
        const int h2_idx = hydrogen2_indices[idx];
        if (o_idx < 0 || o_idx >= n_atoms || h1_idx < 0 || h1_idx >= n_atoms || h2_idx < 0 || h2_idx >= n_atoms) {
            return 4;
        }

        const int o_offset = 3 * o_idx;
        const int h1_offset = 3 * h1_idx;
        const int h2_offset = 3 * h2_idx;

        const double ox = positions_nm_flat[o_offset];
        const double oy = positions_nm_flat[o_offset + 1];
        const double oz = positions_nm_flat[o_offset + 2];

        const double h1x = positions_nm_flat[h1_offset];
        const double h1y = positions_nm_flat[h1_offset + 1];
        const double h1z = positions_nm_flat[h1_offset + 2];

        const double h2x = positions_nm_flat[h2_offset];
        const double h2y = positions_nm_flat[h2_offset + 1];
        const double h2z = positions_nm_flat[h2_offset + 2];

        const double mux = h1x + h2x - 2.0 * ox;
        const double muy = h1y + h2y - 2.0 * oy;
        const double muz = h1z + h2z - 2.0 * oz;

        const double rcx = ox - center_x;
        const double rcy = oy - center_y;
        const double rcz = oz - center_z;

        const double mu_norm = std::sqrt(mux * mux + muy * muy + muz * muz);
        const double rc_norm = std::sqrt(rcx * rcx + rcy * rcy + rcz * rcz);
        radial[idx] = rc_norm;
        if (mu_norm <= 1e-12 || rc_norm <= 1e-12) {
            theta[idx] = 0.0;
            continue;
        }
        const double scp = clampValue((mux * rcx + muy * rcy + muz * rcz) / (mu_norm * rc_norm), -1.0, 1.0);
        theta[idx] = std::acos(scp);
    }

    for (int idx = 0; idx < n_molecules; ++idx) {
        out_active[idx] = 0.0;
        out_targets[idx] = 0.0;
        out_corrections[idx] = 0.0;
    }

    std::vector<std::vector<int>> shell_members(static_cast<std::size_t>(n_shells));
    if (n_shells > 0) {
        const double inner_boundary = shell_outer_radius_nm[n_shells - 1] - shell_thickness_nm[n_shells - 1];
        for (int mol_idx = 0; mol_idx < n_molecules; ++mol_idx) {
            const double radius = radial[mol_idx];
            if (radius <= inner_boundary) {
                continue;
            }
            int shell_idx = 0;
            for (int candidate = n_shells - 1; candidate > 0; --candidate) {
                if (radius <= shell_outer_radius_nm[candidate]) {
                    shell_idx = candidate;
                    break;
                }
            }
            shell_members[static_cast<std::size_t>(shell_idx)].push_back(mol_idx);
        }
    }

    for (int shell_idx = 0; shell_idx < n_shells; ++shell_idx) {
        std::vector<int>& members = shell_members[static_cast<std::size_t>(shell_idx)];
        if (members.empty()) {
            continue;
        }
        std::sort(
            members.begin(),
            members.end(),
            [&theta](int left, int right) {
                if (theta[left] < theta[right]) {
                    return true;
                }
                if (theta[right] < theta[left]) {
                    return false;
                }
                return left < right;
            }
        );

        const int n_in_shell = static_cast<int>(members.size());
        const double cstb = shell_cstb[shell_idx];
        const double shell_theta_corr = theta_corr[shell_idx];
        double shell_theta_sum = 0.0;

        for (int rank = 1; rank <= n_in_shell; ++rank) {
            const int mol_idx = members[static_cast<std::size_t>(rank - 1)];
            double arg = 1.0 + (1.0 - 2.0 * static_cast<double>(rank)) / static_cast<double>(n_in_shell);
            arg = clampValue(arg, -1.0, 1.0);
            const double theta_rank = std::acos(arg);
            double theta0 = theta_rank - 1.5 * std::sin(theta_rank) * cstb;
            theta0 = clampValue(theta0, 0.0, PI);

            out_targets[mol_idx] = theta0;
            out_corrections[mol_idx] = shell_theta_corr;
            out_active[mol_idx] = 1.0;
            shell_theta_sum += theta[mol_idx];
        }

        if (update_correction && charge_correction) {
            theta_corr_accumulator[shell_idx] += shell_theta_sum / static_cast<double>(n_in_shell);
        }
    }

    return 0;
}

extern "C" OPENMM_EXPORT int scaas_bulk_set_polarization_bonds(
    void* force_ptr,
    int n_bonds,
    const int* oxygen_indices,
    const int* hydrogen1_indices,
    const int* hydrogen2_indices,
    const double* active,
    const double* targets,
    const double* corrections
) {
    if (n_bonds < 0) {
        return 10;
    }
    if (!force_ptr || !oxygen_indices || !hydrogen1_indices || !hydrogen2_indices || !active || !targets ||
        !corrections) {
        return 11;
    }

    auto* force = reinterpret_cast<OpenMM::CustomCompoundBondForce*>(force_ptr);
    if (n_bonds != force->getNumBonds()) {
        return 12;
    }

    std::vector<int> particles(3);
    std::vector<double> parameters(3);
    for (int bond_idx = 0; bond_idx < n_bonds; ++bond_idx) {
        particles[0] = oxygen_indices[bond_idx];
        particles[1] = hydrogen1_indices[bond_idx];
        particles[2] = hydrogen2_indices[bond_idx];
        parameters[0] = active[bond_idx];
        parameters[1] = targets[bond_idx];
        parameters[2] = corrections[bond_idx];
        force->setBondParameters(bond_idx, particles, parameters);
    }
    return 0;
}
