PyMOL figures of the studied mutations (pymol-open-source, run headless).
Input: all_structs/snapshots/<variant>_model*.pdb (file residue number = paper number - 42).
  python3 -c "import pymol; pymol.finish_launching(['pymol','-cq']); exec(open('fig1.py').read())" over|close   -> overview / active-site close-up
  python3 -c "import pymol; pymol.finish_launching(['pymol','-cq']); exec(open('gal.py').read())"            -> one panel per mutant
  python3 tile.py                                                                                            -> mutant_gallery.png
Paths in the scripts point to the sandbox clone; adjust S (snapshot folder) in scene.py.
