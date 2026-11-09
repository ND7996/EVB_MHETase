# Current water-model validation

The current model is the Voth EVB3.2 two-water restriction. [VOTH_REFERENCE_CALIBRATION.md](VOTH_REFERENCE_CALIBRATION.md) describes the implemented terms, actual reference fit, held-out energy/force checks, constraints and limits.

Current reproducibility fixtures are in `validation/voth_calibration/`. The old toy profile/FEP/scan outputs were removed at the user's request; prior Git revisions retain them. They are not inputs or validation data for the new model.

Native-model agreement is not experimental cluster calibration or a complete liquid-water model. The old toy FEP commands do not run the new force model.
