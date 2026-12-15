"""Exercise the figure-gen integration with an abstract two-block diagram."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from xml.etree import ElementTree as ET

SCRIPT = Path(__file__).with_name("assay_figure.py")


class DiagramExport(unittest.TestCase):
    def test_utf8_and_dependency_resolution(self):
        with tempfile.TemporaryDirectory(dir=Path.cwd()) as folder:
            spec = Path(folder) / "input.json"
            spec.write_text(json.dumps({"kind": "amplicon",
                                        "segments": [[40, "A", "green"], [60, "B", "blue"]]}),
                            encoding="utf-8-sig")
            stem = Path(folder) / "figure"
            args = [sys.executable, str(SCRIPT), "--spec", str(spec), "--out", str(stem)]
            env = dict(os.environ, FIGURE_GEN_ASSETS=folder)
            bad = subprocess.run(args, env=env, capture_output=True, text=True)
            self.assertNotEqual(bad.returncode, 0)
            self.assertIn("FIGURE_GEN_ASSETS", bad.stderr)
            self.assertFalse(stem.with_suffix(".svg").exists())
            subprocess.run(args, check=True)
            self.assertTrue(ET.parse(stem.with_suffix(".svg")).findall(".//{*}text"))
            self.assertTrue(stem.with_suffix(".png").stat().st_size)


if __name__ == "__main__":
    unittest.main()
