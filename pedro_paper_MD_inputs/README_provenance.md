# Deposited paper MD topology provenance

Copied into this folder on 3 November 2026 from the user-provided paper MD inputs.

| File | Size (bytes) | SHA-256 |
|---|---:|---|
| `MD/wtstep2.top` | 14056249 | `4073F3279EF5D643CBB2A616030E54FBEC01E26AF37754FC97492B0C7D31E3D1` |
| `MD/wtstep2.crd` | 2686785 | `18492030FE692D7A184FBA5D3180ED69FCECE6964E2AC7BB82D5779EAD04A896` |
| `MD/wtstep2_strip.pdb` | 655614 | `3266026B5E5FC851C04A8D2F48A4D75C3882795AEC173BE8825FAD01ABDFF184` |

The full-system R OpenMM force records were reproduced exactly from `wtstep2.top`. The R coordinates and periodic box for the saved System come from `mhetase_openmm_inputs/external_reference/SMD/wtstep2_8764.rst`, not `wtstep2.crd`: the latter belongs to another MD frame and carries a different periodic box. The deposited bundle does not contain a LEaP input/log, so the original force-field file names and exact build commands cannot be established from these files alone.
