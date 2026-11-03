# Local R/P nonbonded-exception connectivity difference

The R exception pair set is compared against the classes implied by mapped P covalent paths. This identifies pair removals/additions and pairs whose 1–2/1–3/1–4 class changes. It does not assign P charge products, LJ terms or numerical Amber scaling.

| Metric | Count |
|---|---:|
| R exception pairs touching local patch | 146 |
| P graph-derived exception pairs touching local patch | 146 |
| Pair identities shared | 133 |
| R-only pairs to remove/reclassify | 13 |
| P-only pairs to add | 13 |
| Shared pairs retaining the same path class | 133 |
| Shared pairs changing path class | 0 |

## Pair removals and additions by graph class

| Class | R-only pairs removed/reclassified | P-only pairs added |
|---|---:|---:|
| 1-2 | 3 | 2 |
| 1-3 | 3 | 4 |
| 1-4 | 7 | 7 |

## P graph-derived exception counts

| Path class | Total | Within local patch |
|---|---:|---:|
| 1-2 | 29 | 27 |
| 1-3 | 48 | 40 |
| 1-4 | 69 | 49 |

## Shared pairs with changed path class

| R atom references | R class | P class |
|---|---|---|

The JSON includes every retained, reclassified, removed and added pair with mapped atom references. Rebuild each P exception parameter using product charges/LJ values and the compatible Amber 1–4 convention.
