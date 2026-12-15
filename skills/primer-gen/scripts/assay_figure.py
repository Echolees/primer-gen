#!/usr/bin/env python
"""Assay schematics in the figure-gen house style (0.5 pt strokes, 8/10 pt Arial, mm canvas).

Kinds
-----
qpcr     mRNA exon map with junction-spanning primers + cDNA/gDNA comparison
amplicon genomic fragment bar with primer arrows and segment composition

Usage
-----
python assay_figure.py --spec spec.json --out figures/sec61a_qpcr
"""
import argparse
import json
import os
import sys

from pathlib import Path


def resolve_assets():
    """Respect explicit overrides and look for a complete figure-gen installation."""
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
    raise SystemExit("Incomplete figure-gen installation. Set FIGURE_GEN_ASSETS to "
                     "the current assets directory including svg_layout.py.")


FIGURE_GEN = str(resolve_assets())
sys.path.insert(0, FIGURE_GEN)
import matplotlib.pyplot as _plt          # noqa: E402
import figure_gen_template as ft              # noqa: E402  (applies the mplstyle)
import figure_gen_palette as fp               # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

_plt.rcParams["hatch.linewidth"] = 0.5
LW = fp.SVG["stroke_pt"]
F8 = fp.SVG["font_tick"]
F10 = fp.SVG["font_axis"]


def _block(ax, x0, x1, y0, y1, pair, hatch=None):
    p = fp.PAIRS[pair]
    ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, facecolor=p["fill"],
                           edgecolor=p["edge"], linewidth=LW, hatch=hatch,
                           joinstyle="miter"))


def _primer(ax, x0, x1, y, pair, name, above=True):
    p = fp.PAIRS[pair]
    ax.annotate("", xy=(x1, y), xytext=(x0, y),
                arrowprops=dict(arrowstyle="-|>", color=p["edge"], lw=LW,
                                shrinkA=0, shrinkB=0, mutation_scale=5))
    ax.text((x0 + x1) / 2, y + (0.07 if above else -0.07), name,
            fontsize=F8, ha="center",
            va="bottom" if above else "top", color=p["edge"])


def qpcr(spec, out_stem):
    exons = spec["exons"]                 # [[start, end, label, pair], ...]
    junc = spec.get("junctions", [])
    primers = spec["primers"]             # [{"name","start","end","dir"}]
    p0, p1 = spec["product"]
    span = spec.get("spanning", "")

    W, H = 100.0, 66.0
    fig = ft.new_figure(W, H)

    # ---- exon map ----
    ax = ft.panel(fig, W, H, left=13, bottom=38, width=84, height=23)
    ax.set_xlim(0, exons[-1][1])
    ax.set_ylim(-0.35, 1.85)
    ax.set_yticks([])
    for start, end, label, pair in exons:
        _block(ax, start - 1, end, 0.55, 0.95, pair)
        ax.text((start + end) / 2, 0.75, label, ha="center", va="center", fontsize=F8)
    for j in junc:
        ax.plot([j, j], [0.45, 1.05], color=fp.PAIRS["grey"]["edge"], lw=LW, ls=(0, (2.1, 1.4)))
    for pr in primers:
        if pr["dir"] == "+":                 # forward: 5'->3' points right
            x0, x1, y, pair, above = pr["start"] - 1, pr["end"], 1.20, "green", True
        else:                                # reverse: 5'->3' points left
            x0, x1, y, pair, above = pr["end"], pr["start"] - 1, 0.28, "red", False
        _primer(ax, x0, x1, y, pair, pr["name"], above=above)
    ax.plot([p0 - 1, p0 - 1, p1, p1], [1.52, 1.60, 1.60, 1.52],
            color=fp.PAIRS["grey"]["edge"], lw=LW, solid_capstyle="butt")
    ax.text((p0 + p1) / 2, 1.63, "%d bp" % (p1 - p0 + 1), ha="center", va="bottom", fontsize=F8)
    ft.finish(ax, frame="L")
    ax.set_xlabel(spec.get("xlabel", "mRNA position (nt)"), fontsize=F10, labelpad=2)

    # ---- cDNA / gDNA ----
    ax2 = ft.panel(fig, W, H, left=13, bottom=3, width=84, height=27)
    ax2.set_xlim(0, 1)
    ax2.set_ylim(0, 1.5)
    ax2.axis("off")
    ax2.text(0.0, 1.22, "cDNA", fontsize=F8, va="bottom", ha="left")
    ax2.text(0.0, 0.44, "gDNA", fontsize=F8, va="bottom", ha="left")
    _block(ax2, 0.10, 0.34, 0.98, 1.18, "green")
    _block(ax2, 0.34, 0.58, 0.98, 1.18, "blue")
    ax2.text(0.22, 1.08, spec.get("exon_a", "E2"), ha="center", va="center", fontsize=F8)
    ax2.text(0.46, 1.08, spec.get("exon_b", "E1"), ha="center", va="center", fontsize=F8)
    ax2.annotate("", xy=(0.42, 0.90), xytext=(0.28, 0.90),
                 arrowprops=dict(arrowstyle="-|>", color=fp.PAIRS["green"]["edge"], lw=LW,
                                 shrinkA=0, shrinkB=0, mutation_scale=5))
    ax2.text(0.60, 1.08, spec.get("cDNA_note", "%d bp product" % (p1 - p0 + 1)),
             fontsize=F8, va="center")
    _block(ax2, 0.10, 0.34, 0.22, 0.42, "green")
    _block(ax2, 0.34, 0.44, 0.22, 0.42, "red", hatch="////")
    _block(ax2, 0.44, 0.58, 0.22, 0.42, "blue")
    ax2.text(0.22, 0.32, spec.get("exon_a", "E2"), ha="center", va="center", fontsize=F8)
    ax2.text(0.39, 0.46, "intron", ha="center", va="bottom", fontsize=F8)
    ax2.text(0.51, 0.32, spec.get("exon_b", "E1"), ha="center", va="center", fontsize=F8)
    ax2.annotate("", xy=(0.345, 0.14), xytext=(0.30, 0.14),
                 arrowprops=dict(arrowstyle="-|>", color=fp.PAIRS["red"]["edge"], lw=LW,
                                 shrinkA=0, shrinkB=0, mutation_scale=5))
    ax2.annotate("", xy=(0.49, 0.14), xytext=(0.445, 0.14),
                 arrowprops=dict(arrowstyle="-|>", color=fp.PAIRS["red"]["edge"], lw=LW,
                                 shrinkA=0, shrinkB=0, mutation_scale=5))
    ax2.text(0.60, 0.32, spec.get("gDNA_note", "no product"), fontsize=F8, va="center")
    return ft.save(fig, out_stem)


def amplicon(spec, out_stem):
    segs = spec["segments"]
    primers = spec.get("primers", [])
    total = sum(s[0] for s in segs)
    W, H = 100.0, 40.0
    fig = ft.new_figure(W, H)
    ax = ft.panel(fig, W, H, left=13, bottom=12, width=84, height=20)
    ax.set_xlim(0, total)
    ax.set_ylim(-0.30, 1.45)
    ax.set_yticks([])
    x = 0
    for bp, label, pair in segs:
        _block(ax, x, x + bp, 0.55, 0.95, pair)
        if bp / total > 0.07:
            ax.text(x + bp / 2, 0.75, "%s\n%d bp" % (label, bp), ha="center", va="center", fontsize=F8)
        x += bp
    for pr in primers:
        above = pr["dir"] == "+"
        x0, x1 = ((pr["start"] - 1, pr["end"]) if above
                  else (pr["end"], pr["start"] - 1))
        _primer(ax, x0, x1, 1.20 if above else 0.28,
                "green" if above else "red", pr["name"], above=above)
    ft.finish(ax, frame="L")
    ax.set_xlabel(spec.get("xlabel", "fragment position (bp)"), fontsize=F10, labelpad=2)
    return ft.save(fig, out_stem)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec", required=True)
    ap.add_argument("--out", required=True, help="output stem (writes .svg and .png)")
    a = ap.parse_args(argv)
    with open(a.spec, encoding="utf-8-sig") as handle:
        spec = json.load(handle)
    if not isinstance(spec, dict):
        ap.error("expected a JSON object")
    kind = spec.get("kind", "qpcr")
    fn = {"qpcr": qpcr, "amplicon": amplicon}.get(kind)
    if not fn:
        raise SystemExit("unknown kind: " + kind)
    print(*fn(spec, a.out))


if __name__ == "__main__":
    main()
