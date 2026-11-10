"""Read the real DCD binary header after a small old-water FEP integration."""
import json
from pathlib import Path
import struct
import sys
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import patch
import numpy as np
from openmm import app
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import water_protocol as protocol


def dcd_header(path):
    data=path.read_bytes()
    assert data[4:8]==b'CORD'
    frames=struct.unpack_from('<i',data,8)[0]
    title_length=struct.unpack_from('<i',data,92)[0]
    atom_offset=92+4+title_length+4
    atoms=struct.unpack_from('<i',data,atom_offset+4)[0]
    return frames,atoms,data,atom_offset+12


class TrajectoryTests(unittest.TestCase):
    def test_fep_and_refinement_save_coordinates_and_matching_topology(self):
        root=Path(__file__).resolve().parents[1]
        cfg=json.loads((root/'configs/trial_fep.json').read_text())
        cfg.update(lambda_windows=3,equilibration_steps=10,production_steps=20,sample_interval=5)
        args=SimpleNamespace(run=True)
        with tempfile.TemporaryDirectory() as directory,patch.object(protocol,'OUT',Path(directory)):
            base=Path(directory);p=base/'test_fep.json';p.write_text(json.dumps(cfg))
            protocol.prepare()
            protocol.relax(root/'configs/trial_relax.json',args)
            protocol.fep(p,args)
            prefix=base/'fep/replica_101'
            nframes,natoms,data,start=dcd_header(prefix.with_suffix('.dcd'))
            self.assertEqual((nframes,natoms),(18,7))
            pdb=app.PDBFile(str(prefix.with_suffix('.pdb')))
            self.assertEqual([a.name for a in pdb.topology.atoms()],protocol.PARAMS['atom_order'])
            for axis in range(3):
                offset=start+axis*(4*natoms+8)+4
                coordinates=np.array(struct.unpack_from('<'+str(natoms)+'f',data,offset))
                self.assertTrue(np.isfinite(coordinates).all())
            manifest=json.loads(prefix.with_suffix('.trajectory.json').read_text())
            self.assertEqual(manifest['expected_frames'],nframes)
            self.assertEqual(manifest['status'],'completed')
            cfg.update(refine_lambdas=[.5],bridge_steps=10,plot_preview=False,max_runtime_seconds=60)
            protocol.refine_fep(cfg)
            refined=list((base/'fep').glob('refinement_*/replica_101.dcd'))
            self.assertEqual(len(refined),1)
            frames,atoms,_,_=dcd_header(refined[0])
            self.assertEqual((frames,atoms),(8,7))
            self.assertTrue(refined[0].with_suffix('.pdb').exists())
            self.assertEqual(dcd_header(prefix.with_suffix('.dcd'))[0],18)


if __name__=='__main__':unittest.main()
