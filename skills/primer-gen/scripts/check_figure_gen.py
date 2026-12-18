"""Locate figure-gen without importing plotting packages. Stay silent when ready."""
import os
from pathlib import Path


def resolve_assets():
    """Use the same search order for installation checks and diagram export."""
    required = ("figure_gen_template.py", "figure_gen_palette.py",
                "figure_gen_style.mplstyle", "svg_text.py", "svg_layout.py")
    configured = (os.environ.get("FIGURE_GEN_ASSETS", "").strip() or
                  os.environ.get("FIGURE_GEN_DIR", "").strip())
    if configured:
        path = Path(configured).expanduser()
        candidates = [path, path / "assets"]
    else:
        home = Path(os.environ.get("CODEX_HOME") or Path.home() / ".codex").expanduser()
        here = Path(__file__).resolve()
        candidates = [here.parent.parent.parent / "figure-gen" / "assets",
                      home / "skills" / "figure-gen" / "assets"]
        candidates.extend(p / "figure-gen" / "skills" / "figure-gen" / "assets"
                          for p in here.parents)
    for candidate in candidates:
        if (all((candidate / name).is_file() for name in required)
                and (candidate.parent / "scripts" / "svg_style.py").is_file()):
            return candidate.resolve()
    return None


def missing_notice():
    message = ("primer-gen needs the figure-gen skill to draw assay diagrams. "
               "Install or update skills/figure-gen from https://github.com/Echolees/figure-gen")
    for name in ("FIGURE_GEN_ASSETS", "FIGURE_GEN_DIR"):
        if os.environ.get(name, "").strip():
            return message + f"\nCheck or unset {name}. It points to incomplete or missing files."
    return message


def check_figure_gen():
    if resolve_assets() is None:
        print(missing_notice())


if __name__ == "__main__":
    check_figure_gen()
