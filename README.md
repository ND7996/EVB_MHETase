# MHETase EVB and water simulations

The active enzyme workflow is **[EVB_MHPet_run](EVB_MHPet_run/README.md)**. Its scripts, configs, prepared structures and bundled EVBOpenMM are inside that folder.

On the current laptop, start from:

```bash
cd /home/hp/nayanika/github/EVB_MHETase/EVB_MHPet_run
conda activate mhpet-two-step
python scripts/check_environment.py --platform CUDA
```

[Step 1 and step 2 commands](EVB_MHPet_run/RUN_STEPS.md) · [GPU setup and sampling](EVB_MHPet_run/RUN_ON_GPU.md) · [Current proposal](EVB_MHPet_run/proposal/PROPOSAL.md)

The older `EVB_MHPet_discard/` is an archive. Water simulations are in [Water_Bond_EVB_Test](Water_Bond_EVB_Test/README.md). On another machine, change the initial checkout path; the commands inside the run folder remain relative.
