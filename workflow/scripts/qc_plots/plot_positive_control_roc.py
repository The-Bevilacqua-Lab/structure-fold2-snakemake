#!/usr/bin/env python3
"""
ROC curves of positive-control DMS reactivity against its known secondary structure (plotnine).

The structure (--structure: dot-bracket, CT or XRNA; see workflow/scripts/structure_io.py) gives the
classes, over A/C residues (the only ones DMS reports on):
  positive  unpaired A/C, plus A/C in any pair type given to --reactive-pairs (e.g. AG: in a sheared
            A-G pair the A's N1 is exposed, so DMS can still modify it)
  negative  A/C in a Watson-Crick-Franklin pair (A-U or C-G)
A/C in any other pair (A-A, A-C, ...) are left out. A residue in more than one pair takes the first
class that applies of WCF, other, reactive. High reactivity predicts "reactive", so each curve sweeps a
reactivity cut-off and plots the true-positive rate (positives called reactive) against the
false-positive rate (WCF-paired A/C called reactive). The AUC is the chance that a random positive A/C
is more reactive than a random WCF-paired one (ties count half).

Construct position p (reactivity.csv) is structure nucleotide p - --offset. Without --offset, the
offset is found by lining the structure's sequence up with the --transcript record of --fasta; either
way the script stops if the two sequences disagree (< --min-identity). --trim3 leaves out the last N
transcript positions (default 50; poorly covered by RT). One curve per --inputs file; writes the plot
and a CSV of AUC and class counts per label.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
from plotnine import (aes, coord_equal, element_blank, element_text, geom_abline, geom_path, ggplot, labs,
                      scale_color_manual, scale_x_continuous, scale_y_continuous, theme, theme_bw)

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # workflow/scripts
import plot_style  # noqa: E402,F401  Arial in every figure
import structure_io  # noqa: E402


PALETTE = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#7f7f7f",
           "#bcbd22", "#17becf"]


def pair_kind(a, b):
    """Order-free pair label, e.g. ('G', 'A') -> 'AG'."""
    return "".join(sorted(a + b))


def parse_pairs(values):
    """--reactive-pairs values ('AG', 'G-A', 'ga', ...) -> set of pair labels."""
    out = set()
    for v in values:
        bases = v.upper().replace("-", "").replace("T", "U")
        if len(bases) != 2 or set(bases) - set("ACGU"):
            sys.exit(f"--reactive-pairs: {v!r} is not a base pair (two of A, C, G, U)")
        kind = pair_kind(*bases)
        if kind in {"AU", "CG"}:
            sys.exit(f"--reactive-pairs: {v} is a Watson-Crick-Franklin pair (always the negative class)")
        if not set(kind) & {"A", "C"}:
            sys.exit(f"--reactive-pairs: {v} has no A or C, so it changes nothing (DMS reports on A/C only)")
        out.add(kind)
    return out


def structure_classes(seq, pairs, reactive):
    """Structure nucleotide -> 'wcf' / 'other' / 'reactive' / 'unpaired'. 'reactive' = in a pair type
    from --reactive-pairs, 'other' = in any other non-WCF pair. In several pairs: the first of wcf,
    other, reactive."""
    rank = {"unpaired": 0, "reactive": 1, "other": 2, "wcf": 3}
    cls = {i: "unpaired" for i in range(1, len(seq) + 1)}
    for i, j in pairs:
        kind = pair_kind(seq[i - 1], seq[j - 1])
        c = "wcf" if kind in {"AU", "CG"} else "reactive" if kind in reactive else "other"
        for k in (i, j):
            if rank[c] > rank[cls[k]]:
                cls[k] = c
    return cls


def roc_points(score, positive):
    """(FPR, TPR) at every distinct score threshold, highest score first; ties move diagonally."""
    order = np.argsort(-score, kind="stable")
    s, y = score[order], positive[order]
    last = np.r_[np.nonzero(np.diff(s))[0], len(s) - 1]       # last index of each tie group
    tp, fp = np.cumsum(y)[last], np.cumsum(~y)[last]
    return np.r_[0, fp / (~y).sum()], np.r_[0, tp / y.sum()]


def auc(score, positive):
    ranks = pd.Series(score).rank(method="average").to_numpy()
    n_pos, n_neg = positive.sum(), (~positive).sum()
    return (ranks[positive].sum() - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--inputs", nargs="+", required=True, help="reactivity.csv (transcript,position,base,reactivity)")
    ap.add_argument("--labels", nargs="+", required=True, help="One curve label per --inputs")
    ap.add_argument("--structure", required=True, help="Known structure: dot-bracket, .ct or .xrna")
    ap.add_argument("--fasta", required=True, help="FASTA holding the positive-control sequence")
    ap.add_argument("--transcript", required=True, help="Positive-control name (FASTA ID, reactivity.csv transcript)")
    ap.add_argument("--offset", type=int, default=None,
                    help="Construct position minus structure number [default: found from the sequences]")
    ap.add_argument("--min-identity", type=float, default=0.9,
                    help="[default = 0.9] stop when fewer bases than this match at the offset")
    ap.add_argument("--reactive-pairs", nargs="*", default=[],
                    help="Pair types whose A/C count as positives (e.g. AG); order and '-' don't matter")
    ap.add_argument("--trim3", type=int, default=50, help="[default = 50] leave out the last N transcript positions")
    ap.add_argument("--title", default=None, help="[default = '<transcript>: reactivity vs known structure']")
    ap.add_argument("--plot", required=True)
    ap.add_argument("--auc-csv", required=True)
    args = ap.parse_args()
    if len(args.inputs) != len(args.labels):
        ap.error("--inputs and --labels must be the same length")

    if args.title is None:
        args.title = f"{args.transcript}: reactivity vs known structure"
    seq, pairs = structure_io.read_structure(args.structure)
    construct = structure_io.read_fasta_record(args.fasta, args.transcript)
    offset = structure_io.align(construct, seq, args.offset, args.min_identity, label=args.structure)
    reactive = parse_pairs(args.reactive_pairs)
    cls = structure_classes(seq, pairs, reactive)
    if reactive:
        found = sorted(i + offset for i, c in cls.items() if c == "reactive" and seq[i - 1] in "AC")
        print(f"A/C in {', '.join(sorted(reactive))} pairs (positives), construct positions: {found or 'none'}")
    curves, rows = [], []
    for path, label in zip(args.inputs, args.labels):
        df = pd.read_csv(path)
        df.columns = ["transcript", "position", "base", "reactivity"]
        df = df[df["transcript"] == args.transcript].copy()
        if df.empty:
            sys.exit(f"{path}: no rows for transcript {args.transcript!r}")
        last = df["position"].max()
        df["nt"] = df["position"] - offset
        df["reactivity"] = pd.to_numeric(df["reactivity"], errors="coerce")
        df = df[(df["nt"] >= 1) & (df["nt"] <= len(seq)) & (df["position"] <= last - args.trim3)
                & df["reactivity"].notna() & df["base"].str.upper().isin(["A", "C"])]
        df["class"] = df["nt"].map(cls)
        df = df[df["class"].isin(["wcf", "unpaired", "reactive"])]
        positive = (df["class"] != "wcf").to_numpy()
        n_unp, n_rx = int((df["class"] == "unpaired").sum()), int((df["class"] == "reactive").sum())
        if positive.all() or not positive.any():
            sys.exit(f"{label}: need both positive and WCF-paired A/C with a reactivity for an ROC "
                     f"({positive.sum()} positive, {(~positive).sum()} paired; check --trim3 and coverage)")
        score = df["reactivity"].to_numpy()                       # high reactivity -> called unpaired
        a = auc(score, positive)
        fpr, tpr = roc_points(score, positive)
        name = f"{label} (AUC {a:.3f})"
        curves.append(pd.DataFrame({"fpr": fpr, "tpr": tpr, "curve": name}))
        rows.append({"label": label, "auc": round(a, 4), "n_unpaired": n_unp, "n_reactive_paired": n_rx,
                     "n_wcf_paired": int((~positive).sum()), "reactive_pairs": " ".join(sorted(reactive)),
                     "trim3": args.trim3, "offset": offset})
        print(f"{label}: AUC {a:.4f} ({n_unp} unpaired + {n_rx} reactive-paired, "
              f"{(~positive).sum()} WCF-paired A/C)")

    pd.DataFrame(rows).to_csv(args.auc_csv, index=False)
    data = pd.concat(curves, ignore_index=True)
    names = [c["curve"].iloc[0] for c in curves]
    data["curve"] = pd.Categorical(data["curve"], categories=names)
    r0 = rows[0]
    pos = f"unpaired A/C (n = {r0['n_unpaired']})"
    if reactive:
        pos += f" + A/C in {'/'.join('-'.join(k) for k in sorted(reactive))} pairs (n = {r0['n_reactive_paired']})"
    sub = f"positive = {pos}, negative = WCF-paired A/C (n = {r0['n_wcf_paired']})"
    if args.trim3:
        sub += f"; last {args.trim3} nt left out"
    p = (ggplot(data, aes("fpr", "tpr", color="curve"))
         + geom_abline(slope=1, intercept=0, color="grey", linetype="dashed")
         + geom_path(size=1)
         + scale_color_manual(values=[PALETTE[i % len(PALETTE)] for i in range(len(names))], name="")
         + scale_x_continuous(limits=(0, 1), expand=(0.01, 0.01))
         + scale_y_continuous(limits=(0, 1), expand=(0.01, 0.01))
         + coord_equal()
         + labs(x="False-positive rate (WCF-paired called reactive)", y="True-positive rate (positives called reactive)",
                title=args.title, subtitle=sub)
         + theme_bw(base_size=10)
         + theme(figure_size=(6.4, 5), panel_grid_minor=element_blank(), legend_position="right",
                 legend_title=element_blank(),
                 plot_subtitle=element_text(size=8, color="#555555")))
    p.save(args.plot, dpi=300, verbose=False)


if __name__ == "__main__":
    main()
