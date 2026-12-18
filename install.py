"""Install primer-gen from a checkout or extracted ZIP using only Python 3."""
import os
from pathlib import Path
import shutil
import subprocess
import sys


def main():
    home = Path(os.environ.get("CODEX_HOME") or Path.home() / ".codex").expanduser()
    source = Path(__file__).resolve().parent / "skills" / "primer-gen"
    target = home / "skills" / "primer-gen"
    if target.exists():
        raise SystemExit(f"Already installed at {target}. No files changed.")
    shutil.copytree(source, target, ignore=shutil.ignore_patterns(
        "__pycache__", "*.py[co]", ".pytest_cache", ".primer-cache", ".venv"))
    print(f"Installed primer-gen to {target}", flush=True)
    # Check from the installed location so a checkout beside the source cannot mask a missing skill.
    subprocess.run([sys.executable, str(target / "scripts" / "check_figure_gen.py")], check=True)


if __name__ == "__main__":
    main()
