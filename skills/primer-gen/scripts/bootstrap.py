#!/usr/bin/env python
"""Check figure-gen and the core primer-gen Python packages.

    python scripts/bootstrap.py            # report what is missing
    python scripts/bootstrap.py --install  # pip-install the missing packages

primer3-py  -> primer3 (thermodynamics + design)
biopython   -> Bio (restriction enzymes, SeqIO / GenBank)
requests    -> HTTP (UCSC / Ensembl / FlyBase)
"""
import argparse
import importlib
import subprocess
import sys

from check_figure_gen import check_figure_gen

REQUIRED = [("primer3", "primer3-py"), ("Bio", "biopython"), ("requests", "requests")]


def status():
    missing = []
    for mod, pkg in REQUIRED:
        try:
            m = importlib.import_module(mod)
            ver = getattr(m, "__version__", "?")
            print("OK       %-12s %-12s %s" % (mod, pkg, ver))
        except Exception:
            print("MISSING  %-12s %-12s" % (mod, pkg))
            missing.append(pkg)
    return missing


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--install", action="store_true")
    a = ap.parse_args()
    check_figure_gen()
    missing = status()
    if not missing:
        print("all core Python packages present")
        return 0
    if not a.install:
        print("\nrun with --install to pip-install:", " ".join(missing))
        return 1
    print("\ninstalling:", " ".join(missing))
    subprocess.check_call([sys.executable, "-m", "pip", "install"] + missing)
    missing = status()
    return 0 if not missing else 1


if __name__ == "__main__":
    sys.exit(main())
