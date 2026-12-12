"""Pie charts of where each sample's reads go, by transcript biotype (plot_read_composition_pie rule,
report.smk).

Input: read_composition_by_biotype.tsv (tally_biotypes.py; biotypes already ordered by reads over all
samples). One pie per sample plus one for all samples pooled. The MAX_SLICES biotypes with the most
reads get their own slice (and the same color in every pie); the rest, unannotated transcripts and
antisense-only reads are "other". Multimapped reads are split evenly over their alignments, so a pie
adds up to the reads. Two figures: all reads (png, with an unmapped slice) and mapped reads only
(png_mapped).
"""
import os
import sys

import numpy as np
import pandas as pd
from plotnine import (aes, coord_fixed, element_text, facet_wrap, geom_polygon, geom_text, ggplot, labs,
                      scale_fill_manual, scale_x_continuous, scale_y_continuous, theme, theme_void)

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # workflow/scripts
import plot_style  # noqa: E402,F401  Arial in every figure


sm = snakemake  # noqa: F821  (injected by Snakemake)
sys.stderr = open(sm.log[0], "w")

# categorical hues in fixed order (validated palette); grays for the catch-all slices
PALETTE = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2"]
MAX_SLICES = len(PALETTE)
FIXED = {"other": "#8c8c8c", "unmapped": "#d9d9d9"}

tab = pd.read_csv(sm.input[0], sep="\t", dtype={"sample": str})
samples = list(dict.fromkeys(tab["sample"]))
wide = tab.pivot(index="sample", columns="biotype", values="total_reads").reindex(samples).fillna(0)
wide.loc["All samples"] = wide.sum()
order = list(dict.fromkeys(tab["biotype"]))                       # file order = most reads first
named = [b for b in order if b not in ("unannotated", "antisense_only", "unmapped")
         and wide.loc["All samples", b] > 0][:MAX_SLICES]
counts = wide[named].copy()
counts["other"] = wide.drop(columns=named + ["unmapped"]).sum(axis=1)
counts["unmapped"] = wide["unmapped"]
counts = counts.loc[:, counts.sum() > 0]
COLOR = {b: PALETTE[i] for i, b in enumerate(named)} | FIXED


def label(s):
    return s.replace("_", " ")


def pie(counts, what, path):
    """One pie per row of counts (wedges as polygons: plotnine has no polar coordinates), clockwise
    from 12 o'clock; % labels on slices >= 3% (outside the pie below 10%)."""
    slices = list(counts.columns)
    poly, lab = [], []
    panels = list(counts.index)
    for smp in panels:
        tot = counts.loc[smp].sum()
        frac = (counts.loc[smp] / tot).to_numpy() if tot else np.zeros(len(slices))
        edges = np.concatenate([[0], np.cumsum(frac)])
        for s, a0, a1 in zip(slices, edges[:-1], edges[1:]):
            if a1 - a0 <= 0:
                continue
            th = np.linspace(a0, a1, max(2, int(np.ceil((a1 - a0) * 200)) + 1)) * 2 * np.pi
            x = np.concatenate([[0], np.sin(th), [0]]); y = np.concatenate([[0], np.cos(th), [0]])
            poly.append(pd.DataFrame({"x": x, "y": y, "slice": s, "sample": smp, "grp": f"{smp}|{s}"}))
            if a1 - a0 >= 0.03:
                m = (a0 + a1) * np.pi
                r = 0.62 if a1 - a0 >= 0.10 else 1.2         # small slices: label just outside the pie
                lab.append({"x": r * np.sin(m), "y": r * np.cos(m), "sample": smp, "slice": s,
                            "label": f"{100 * (a1 - a0):.0f}%"})
    poly = pd.concat(poly, ignore_index=True)
    lab = pd.DataFrame(lab, columns=["x", "y", "sample", "slice", "label"])
    title = {smp: f"{smp}\n{counts.loc[smp].sum():,.0f} {what}" for smp in panels}
    for d in (poly, lab):
        d["sample"] = pd.Categorical(d["sample"].map(title), categories=[title[p] for p in panels])
        d["slice"] = pd.Categorical(d["slice"].map(label), categories=[label(s) for s in slices])
    ncol = min(4, len(panels))
    nrow = int(np.ceil(len(panels) / ncol))
    p = (ggplot(poly, aes("x", "y", group="grp", fill="slice"))
         + geom_polygon(color="white", size=0.3)
         + geom_text(lab, aes("x", "y", label="label"), inherit_aes=False, size=8, color="black")
         + facet_wrap("sample", ncol=ncol)
         + scale_fill_manual(values={label(s): COLOR[s] for s in slices})
         + scale_x_continuous(limits=(-1.38, 1.38), expand=(0, 0))
         + scale_y_continuous(limits=(-1.38, 1.38), expand=(0, 0))
         + coord_fixed()
         + labs(fill="")
         + theme_void(base_size=10)
         + theme(figure_size=(3.0 * ncol + 1.8, 3.1 * nrow), legend_position="right",
                 strip_text=element_text(size=9, margin={"b": 4, "units": "pt"}),
                 panel_spacing=0.03, plot_margin=0.04))
    p.save(path, dpi=200, verbose=False)


pie(counts, "reads", sm.output.png)
pie(counts.drop(columns="unmapped", errors="ignore"), "mapped reads", sm.output.png_mapped)
