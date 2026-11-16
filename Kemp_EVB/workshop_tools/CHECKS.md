# Readiness verification

The pack is ready for teaching, with physical-result limitations stated throughout.

Verified in the execution workspace:

- Standard-library launcher verifies the delivered files against the manifest.
- Live preflight finds OpenMM8.6.1.dev-b399af4 and the inspected EVBOpenMM installation. The setup environment pins OpenMM8.6.1; this is analysis/exercise verification, not a claim of bitwise MD equivalence across builds.
- The core runner evaluates81 OpenMM points with finite forces and checks the lower eigenvalue against EVBOpenMM; five atoms, illustrative parameters.
- The profile runner uses the bundled21-window/1050-record sample and produces the source comparison9.572629 kcal/mol at 18 bins, without new enzyme MD.
- The scan runner generates25 grid pairs and five workshop target matches. The selected example is H12 ≈88.721774, alpha −110, conditional barrier≈13.2000 kcal/mol; it is explicitly not a prediction.
- All offline browser pages are copied with embedded data; no participant's ignored local run directory is needed. Relative landing-page links and source hashes are checked.
- The viewer's grey published reference / blue computed / optional amber baseline legend, explicit zero, maximum markers and common display-shift controls have been tested in a headless browser. Original data remain unchanged. A coarse maximum is not a validated molecular TS.
- Talk slides1–13 have30 minutes of declared timings. Practical slides14–15 support the30-minute worksheet; later slides are optional backup.
- The participant handout is a two-page PDF. Slide and image layout are checked during material generation and representative pages are visually inspected.

Numerical scripts remain in the full repository. Browser-only delivery needs this folder and a browser. The optional live practical requires the pre-work environment; materials rebuild needs separate instructor packages. Physical convergence, independent calibration and exact Q6 reproduction are not established by these readiness checks.
