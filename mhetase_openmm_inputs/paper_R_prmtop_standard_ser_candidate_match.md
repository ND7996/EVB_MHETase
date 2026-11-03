# Same-source standard Ser atom candidate in deposited Amber prmtop

The deposited `wtstep2.top` contains an ordinary 11-atom `SER` residue whose particle nonbonded records exactly match the existing extracted same-source standard-Ser template. This supplies a direct Amber-family candidate for regenerated Ser183 atom masses, charges, LJ values and atom types. It does not resolve peptide boundary terms, the site CMAP addition or P nonbonded exceptions.

| Product Ser atom | Amber atom type | Candidate charge (e) | Sigma (nm) | Epsilon (kJ/mol) |
|---|---|---:|---:|---:|
| N | N | -0.415700 | 0.324999852 | 0.711280000 |
| H | H | 0.271900 | 0.106907846 | 0.065688800 |
| CA | XC | -0.024900 | 0.339966951 | 0.457729600 |
| HA | H1 | 0.084300 | 0.247135304 | 0.065688800 |
| CB | 2C | 0.211700 | 0.339966951 | 0.457729600 |
| HB2 | H1 | 0.035200 | 0.247135304 | 0.065688800 |
| HB3 | H1 | 0.035200 | 0.247135304 | 0.065688800 |
| OG | OH | -0.654600 | 0.306647339 | 0.880313601 |
| HG | HO | 0.427500 | 0.089089872 | 0.000000000 |
| C | C | 0.597300 | 0.339966951 | 0.359824001 |
| O | O | -0.567900 | 0.295992190 | 0.878639999 |

Candidate Ser net charge: -0.00000000 e.

All values remain source candidates pending boundary/CMAP and full-P validation. The acyl-Ser183 R charges are not product charges. No simulation or energy calculation was performed.
