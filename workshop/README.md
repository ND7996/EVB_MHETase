# EVB lab workshops

| Workshop | Focus |
| --- | --- |
| [Kemp elimination](kemp_evb/README.md) | EVB theory in Q6/OpenMM, reduced teaching exercises and a full-enzyme relaxation-to-production adaptation with recorded results and validation limits. |
| [Water](evb_lab/README.md) | EVB/OpenMM/Q fundamentals and the Voth restricted-cluster workflow. |
| [MHETase](mhetase_wt/README.md) | Enzyme input audit, short classical endpoints and optional provisional mapping trial. |

The [old-water model](../old_water/README.md) and its archived coupling case studies remain separate. Each workshop labels which calculations are illustrative, executable, calibrated or still incomplete.

Start the ready-to-teach Kemp pack from the repository root:

```bash
python workshop/kemp_evb/start_workshop.py
```

It includes a 30-minute talk, 30-minute worksheet, instructor answers, installation pre-work and offline viewers with the small energy sample needed for recomputation. No new long simulation is required for the workshop.
