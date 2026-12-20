import unittest
from tempfile import TemporaryDirectory
from pathlib import Path
from unittest.mock import patch
from PIL import Image
import SeismicLab4 as app


class OutputTests(unittest.TestCase):
    def test_offline_export(self):
        with TemporaryDirectory() as folder, patch.object(app,'ROOT',Path(folder)), \
             patch.object(app.e,'OUT'), patch.object(app.e,'VIDEO'), patch.object(app.e,'SPEED'):
            (app.ROOT/'stories.csv').write_bytes((app.e.ROOT/'stories.csv').read_bytes())
            row = dict(mode='synth', duration=5, rise=1, fall=2, freq=2, seed=42,
                       pga=.3, view='3', speed=1, video=False)
            path = Path(app.run(row)['folder'])
            self.assertTrue((path/'READY.txt').is_file())
            self.assertEqual(len((path/'story_results.csv').read_text().splitlines()),31)
            for name in ('peak_frame.png','peak_drift.png'):
                with Image.open(path/name) as im:
                    im.verify()
