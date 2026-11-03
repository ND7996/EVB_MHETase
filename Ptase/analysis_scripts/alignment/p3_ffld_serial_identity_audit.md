# P3 FFLD row-to-PDB serial identity audit

**Status:** `PASS_ALL_FFLD_ROWS_MATCH_PDB_SERIAL_AND_ELEMENT`.

Parsed 8,091 atoms from the P3 PDB and 8,091 FFLD rows. The PDB serials are contiguous from 1 through 8,091. Every FFLD row name encodes the matching PDB serial and element (for example, `C2597` corresponds to PDB atom serial 2,597); the FFLD van der Waals element symbol also matches.

This closes the row-order/identity question for the supplied R parameter log. It does not establish parameter accuracy, repair the five missing disulfide terms, prove FFLD equivalence to EVBOpenMM OPLS-AA/M, or validate an EVB model. No System, Context, energy evaluation, minimization, or simulation was created.

Machine-readable details: `p3_ffld_serial_identity_audit.json`.
