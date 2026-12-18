"""Exercise installation without touching the user's skills or installing packages."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


INSTALL = Path(__file__).resolve().parents[1] / "install.py"
URL = "https://github.com/Echolees/figure-gen"


class InstallTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.home = Path(temp.name)
        self.skills = self.home / "skills"
        self.scripts = self.skills / "primer-gen" / "scripts"
        self.env = dict(os.environ, CODEX_HOME=str(self.home),
                        FIGURE_GEN_ASSETS="", FIGURE_GEN_DIR="")

    def run_script(self, path, **overrides):
        return subprocess.run([sys.executable, "-B", "-S", str(path)],
                              cwd=self.home, env={**self.env, **overrides},
                              capture_output=True, text=True)

    def install(self):
        result = self.run_script(INSTALL)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue((self.scripts.parent / "SKILL.md").is_file())
        return result.stdout + result.stderr

    def add_figure_gen(self, root):
        assets = root / "assets"
        assets.mkdir(parents=True)
        for filename in ("figure_gen_template.py", "figure_gen_palette.py",
                         "figure_gen_style.mplstyle", "svg_text.py", "svg_layout.py"):
            (assets / filename).touch()
        (root / "scripts").mkdir()
        (root / "scripts" / "svg_style.py").touch()

    def test_missing_skill_is_advisory(self):
        output = self.install()
        self.assertEqual(output.count(URL), 1)
        self.assertIn("skills/figure-gen", output)
        self.assertFalse((self.skills / "figure-gen").exists())
        # -S hides site packages. The notice must work even before pip setup.
        result = self.run_script(self.scripts / "bootstrap.py")
        self.assertEqual(result.stdout.count(URL), 1)
        render = self.run_script(self.scripts / "assay_figure.py")
        self.assertNotEqual(render.returncode, 0)
        self.assertIn(URL, render.stderr)

    def test_installed_skill_is_silent(self):
        self.add_figure_gen(self.skills / "figure-gen")
        self.assertNotIn("figure-gen", self.install().replace(str(self.home), ""))
        check = self.run_script(self.scripts / "check_figure_gen.py")
        self.assertEqual(check.returncode, 0)
        self.assertEqual(check.stdout + check.stderr, "")
        result = self.run_script(self.scripts / "bootstrap.py")
        self.assertNotIn("figure-gen", result.stdout + result.stderr)

    def test_overrides_and_incomplete_files(self):
        custom = self.home / "custom"
        self.add_figure_gen(custom)
        self.env["FIGURE_GEN_DIR"] = str(custom)
        self.assertNotIn(URL, self.install())
        check = self.scripts / "check_figure_gen.py"
        self.env["FIGURE_GEN_ASSETS"] = str(custom / "assets")
        result = self.run_script(check, FIGURE_GEN_DIR=str(self.home))
        self.assertEqual(result.stdout + result.stderr, "")
        (custom / "scripts" / "svg_style.py").unlink()
        self.assertIn(URL, self.run_script(check).stdout)

    def test_existing_primer_gen_is_preserved(self):
        self.scripts.mkdir(parents=True)
        original = self.scripts / "bootstrap.py"
        original.write_text("# local changes", encoding="utf-8")
        self.assertNotEqual(self.run_script(INSTALL).returncode, 0)
        self.assertEqual(original.read_text(encoding="utf-8"), "# local changes")


if __name__ == "__main__":
    unittest.main()
