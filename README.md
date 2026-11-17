# MHETase EVB and water simulations

The repository has two project folders:

| Folder | Contents | Start here |
|---|---|---|
| `EVB_MHPet/` | Wild-type MHETase two-step deacylation: structures, parameters, preparation, diagnostic sampling, analysis and proposal | [MHETase README](EVB_MHPet/README.md) · [GPU guide](EVB_MHPet/RUN_ON_GPU.md) · [Proposal](EVB_MHPet/proposal/PROPOSAL.md) |
| `Water_Bond_EVB_Test/` | Current Voth-reference water test and archived earlier water model/profiles | [Water README](Water_Bond_EVB_Test/README.md) · [Archived model and profiles](Water_Bond_EVB_Test/old_water/README.md) |

The MHETase implementation is a provisional diagnostic workflow. Calibration, meaningful independent-replica sampling and shared-intermediate validation remain pending; no converged physical enzyme barrier is claimed. The water model's scope and validation limits are documented in its own folder.

Generated simulation outputs remain local and should not be committed. Earlier repository layouts remain available in Git history.
