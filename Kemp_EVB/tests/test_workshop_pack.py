"""Delivery checks: fresh-checkout data, exact timing and protected outputs."""
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
from urllib.parse import urlparse,unquote

PACK=Path(__file__).resolve().parents[2]/'workshop/kemp_evb'
sys.path.insert(0,str(PACK))
import start_workshop
import run_practical


class Links(HTMLParser):
    def __init__(self):super().__init__();self.references=[]
    def handle_starttag(self,tag,attrs):
        for key,value in attrs:
            if key in ('src','href') and value:self.references.append(value)


class WorkshopPackTests(unittest.TestCase):
    def test_delivered_files_and_sample_provenance(self):
        manifest=start_workshop.check_assets()
        self.assertEqual(manifest['talk_minutes'],30)
        self.assertEqual(manifest['practical_minutes'],30)
        raw_path=PACK/'data/short_run/replica_101_raw.json';raw=json.loads(raw_path.read_text())
        reference=json.loads((PACK/'data/PROVENANCE.json').read_text())
        self.assertEqual(hashlib.sha256(raw_path.read_bytes()).hexdigest(),reference['raw_sha256'])
        self.assertEqual(len(raw['windows']),21)
        self.assertEqual(sum(len(w['samples']) for w in raw['windows']),1050)
        self.assertFalse(reference['calibrated'])
        for source in ('index.html','viewers/evb_core.html','viewers/source_profile.html','viewers/parameter_scan.html'):
            path=PACK/source;parser=Links();parser.feed(path.read_text())
            for link in parser.references:
                url=urlparse(link)
                if url.scheme or url.netloc or not url.path:continue
                target=(path.parent/unquote(url.path)).resolve()
                self.assertTrue(target.is_relative_to(PACK.resolve()),link)
                self.assertTrue(target.is_file(),f'{source}: {link}')

    def test_talk_and_practical_sections_match_the_worksheet(self):
        slides=json.loads((PACK.parents[1]/'Kemp_EVB/workshop_tools/slides_content.json').read_text())
        talk=[s for s in slides if s['section']=='talk'];practical=[s for s in slides if s['section']=='practical']
        self.assertEqual(len(talk),13);self.assertEqual(sum(s['minutes'] for s in talk),30)
        self.assertEqual(len(practical),2)
        self.assertTrue((PACK/'PARTICIPANT_HANDOUT.pdf').is_file())

    def test_runner_does_not_replace_different_raw_data(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'replica_101_raw.json';path.write_bytes(b'preserve existing data')
            with patch.object(run_practical,'check_compute'),patch.object(run_practical.subprocess,'run') as command:
                with self.assertRaises(ValueError):run_practical.main(['--step','scan','--no-open','--output-dir',directory])
                command.assert_not_called()
            self.assertEqual(path.read_bytes(),b'preserve existing data')

if __name__=='__main__':unittest.main()
