# Full-system product-site parameter coverage audit

Status: **PASS_MAPPING__P_PARAMETERS_ABSENT**

Static audit only. R-state values below establish provenance and are not product-state parameters. No QM, RESP, force-field assignment, OpenMM Context, energy, minimization, FEP, or EVB calculation was run.

Full mapped atoms: 73,608; local product atoms: 28; remaining mapped environment atoms: 73,580.

| P atom | P serial | R mapped atom | Element | Product-side source required |
|---|---:|---|---|---|
| Z:1:C1 | 2597 | 1:183:C1 | C | new TPA RESP charges + GAFF2 bonded/LJ parameters; atom-mapped source not generated |
| Z:1:O2 | 2598 | 1:183:O2 | O | new TPA RESP charges + GAFF2 bonded/LJ parameters; atom-mapped source not generated |
| Z:1:OH | 68233 | 1:20616:O | O | new TPA RESP charges + GAFF2 bonded/LJ parameters; atom-mapped source not generated |
| Z:1:HH | 68234 | 1:20616:H1 | H | new TPA RESP charges + GAFF2 bonded/LJ parameters; atom-mapped source not generated |
| Z:1:C2 | 2596 | 1:183:C2 | C | new TPA RESP charges + GAFF2 bonded/LJ parameters; atom-mapped source not generated |
| Z:1:C3 | 2594 | 1:183:C3 | C | new TPA RESP charges + GAFF2 bonded/LJ parameters; atom-mapped source not generated |
| Z:1:H3 | 2595 | 1:183:H3 | H | new TPA RESP charges + GAFF2 bonded/LJ parameters; atom-mapped source not generated |
| Z:1:C4 | 2592 | 1:183:C4 | C | new TPA RESP charges + GAFF2 bonded/LJ parameters; atom-mapped source not generated |
| Z:1:H4 | 2593 | 1:183:H4 | H | new TPA RESP charges + GAFF2 bonded/LJ parameters; atom-mapped source not generated |
| Z:1:C5 | 2587 | 1:183:C5 | C | new TPA RESP charges + GAFF2 bonded/LJ parameters; atom-mapped source not generated |
| Z:1:C6 | 2588 | 1:183:C6 | C | new TPA RESP charges + GAFF2 bonded/LJ parameters; atom-mapped source not generated |
| Z:1:H6 | 2589 | 1:183:H6 | H | new TPA RESP charges + GAFF2 bonded/LJ parameters; atom-mapped source not generated |
| Z:1:C7 | 2590 | 1:183:C7 | C | new TPA RESP charges + GAFF2 bonded/LJ parameters; atom-mapped source not generated |
| Z:1:H7 | 2591 | 1:183:H7 | H | new TPA RESP charges + GAFF2 bonded/LJ parameters; atom-mapped source not generated |
| Z:1:C8 | 2585 | 1:183:C8 | C | new TPA RESP charges + GAFF2 bonded/LJ parameters; atom-mapped source not generated |
| Z:1:O3 | 2584 | 1:183:O3 | O | new TPA RESP charges + GAFF2 bonded/LJ parameters; atom-mapped source not generated |
| Z:1:O4 | 2586 | 1:183:O4 | O | new TPA RESP charges + GAFF2 bonded/LJ parameters; atom-mapped source not generated |
| 1:183:N | 2604 | 1:183:N | N | standard compatible ff19SB Ser parameters; sourceable candidates need boundary/CMAP reconciliation |
| 1:183:H | 2605 | 1:183:H | H | standard compatible ff19SB Ser parameters; sourceable candidates need boundary/CMAP reconciliation |
| 1:183:CA | 2603 | 1:183:CA | C | standard compatible ff19SB Ser parameters; sourceable candidates need boundary/CMAP reconciliation |
| 1:183:HA | 2606 | 1:183:HA | H | standard compatible ff19SB Ser parameters; sourceable candidates need boundary/CMAP reconciliation |
| 1:183:CB | 2600 | 1:183:CB | C | standard compatible ff19SB Ser parameters; sourceable candidates need boundary/CMAP reconciliation |
| 1:183:HB2 | 2601 | 1:183:HB2 | H | standard compatible ff19SB Ser parameters; sourceable candidates need boundary/CMAP reconciliation |
| 1:183:HB3 | 2602 | 1:183:HB3 | H | standard compatible ff19SB Ser parameters; sourceable candidates need boundary/CMAP reconciliation |
| 1:183:OG | 2599 | 1:183:O1 | O | standard compatible ff19SB Ser parameters; sourceable candidates need boundary/CMAP reconciliation |
| 1:183:HG | 68235 | 1:20616:H2 | H | standard compatible ff19SB Ser parameters; sourceable candidates need boundary/CMAP reconciliation |
| 1:183:C | 2607 | 1:183:C | C | standard compatible ff19SB Ser parameters; sourceable candidates need boundary/CMAP reconciliation |
| 1:183:O | 2608 | 1:183:O | O | standard compatible ff19SB Ser parameters; sourceable candidates need boundary/CMAP reconciliation |

## Reactive pairs

| P-state pair | R-state mapped pair | Net change |
|---|---|---|
| Z:1:C1–1:183:OG | 1:183:C1–1:183:O1 | break acyl C1-Ser OG |
| Z:1:OH–1:183:HG | 1:20616:O–1:20616:H2 | break attacking-water O-H2; mapped as product OH-HH and Ser HG |
| Z:1:C1–Z:1:OH | 1:183:C1–1:20616:O | form TPA C1-OH |
| 1:183:OG–1:183:HG | 1:183:O1–1:20616:H2 | form regenerated Ser OG-HG |

## Still required before the P System exists

- Generate and review 17 TPA RESP partial charges (sum -1 e; O3/O4 equal) and GAFF2 terms.
- Assign regenerated Ser183 and review CYS182-SER183-GLU184 peptide boundary and CMAP terms against the exact deposited R force records.
- Reassign former water O/H atoms to product TPA/Ser chemistry; remove their TIP3P particle parameters.
- Rebuild all affected bond/angle/torsion/CMAP records and 1-2/1-3/1-4 exceptions in P particle order.
- Construct and audit the complete 73,608-particle P OpenMM System before EVB assembly.

The JSON report includes the R particle index, mass, charge, sigma and epsilon for every local atom as provenance. Do not transfer these reactant values automatically to P.
