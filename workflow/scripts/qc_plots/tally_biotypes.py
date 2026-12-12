"""Reads per biotype in each sample (tally_read_biotypes rule, report.smk).

Inputs: per-sample transcript read counts and read summaries (transcript_read_counts.py), and the
user's transcript annotation (config transcript_annotations): a table with a header line, transcript
ID in the first column and biotype in the second, tab- or comma-separated.

A transcript not in the annotation is "positive_control" if it is the positive control
(positive_control_name), else "unannotated". In genotype mode, reference IDs are
<genotype>__<ID>; the <genotype>__ prefix is dropped when the full ID isn't in the annotation.

Output (long, one row per sample x biotype): sample, biotype, total_reads, unique_reads,
multimapped_reads (fractional: a read with n alignments counts 1/n on each), pct_of_mapped,
pct_of_reads. Every biotype in the annotation is listed (0 if no reads), then unannotated,
antisense_only (mapped, no forward-strand alignment) and unmapped, so each sample's total_reads
column sums to its reads. Stops if reads mapped but none landed on an annotated transcript (an ID
mismatch between the annotation and the reference).
"""
import sys

import pandas as pd

sm = snakemake  # noqa: F821  (injected by Snakemake)
sys.stderr = open(sm.log[0], "w")
P = sm.params

ann = {}
biotypes = []
if sm.input.get("annotations"):
    a = pd.read_csv(sm.input.annotations, sep=None, engine="python", dtype=str).iloc[:, :2].dropna()
    a.columns = ["transcript_id", "biotype"]
    a = a.apply(lambda c: c.str.strip())
    dup = a["transcript_id"].duplicated()
    if dup.any():
        print(f"WARNING: {dup.sum()} duplicated transcript IDs in the annotation; the first is kept",
              file=sys.stderr)
    a = a[~dup]
    ann = dict(zip(a["transcript_id"], a["biotype"]))
    biotypes = list(dict.fromkeys(a["biotype"]))
pc = P.positive_control or None
sep = P.genotype_sep or None
# same rows in every sample: annotation biotypes in file order, then the positive control (when
# the annotation doesn't list it), then unannotated
ORDER = [b for b in biotypes if b != "unannotated"]
if pc and pc not in ann and "positive_control" not in ORDER:
    ORDER.append("positive_control")
ORDER.append("unannotated")


def biotype(t):
    if t in ann:
        return ann[t]
    if sep and sep in t:
        b = t.split(sep, 1)[1]
        if b in ann:
            return ann[b]
        t = b
    return "positive_control" if t == pc else "unannotated"


rows = []
for counts, summary in zip(sm.input.counts, sm.input.summaries):
    s = pd.read_csv(summary, sep="\t", dtype={"sample": str}).iloc[0]
    c = pd.read_csv(counts, sep="\t", dtype={"transcript_id": str})
    c["biotype"] = c["transcript_id"].map(biotype)
    by = c.groupby("biotype")[["total", "unique", "multimapped"]].sum()
    if ann and s["mapped_reads"] > s["antisense_only_reads"] and \
            by.drop(index=["unannotated", "positive_control"], errors="ignore")["total"].sum() == 0:
        sys.exit(f"{s['sample']}: no reads on any transcript in the annotation; check that its IDs "
                 f"match the reference FASTA headers (e.g. {c['transcript_id'].iloc[0]!r})")
    by = by.reindex(ORDER, fill_value=0)
    by.loc["antisense_only"] = [s["antisense_only_reads"], float("nan"), float("nan")]
    by.loc["unmapped"] = [s["unmapped_reads"], float("nan"), float("nan")]
    by.columns = ["total_reads", "unique_reads", "multimapped_reads"]
    by["pct_of_mapped"] = 100 * by["total_reads"] / s["mapped_reads"] if s["mapped_reads"] else float("nan")
    by.loc["unmapped", "pct_of_mapped"] = float("nan")
    by["pct_of_reads"] = 100 * by["total_reads"] / s["total_reads"] if s["total_reads"] else float("nan")
    by.insert(0, "sample", s["sample"])
    rows.append(by.rename_axis("biotype").reset_index())
    print(f"{s['sample']}: {s['total_reads']:,} reads, {s['mapped_reads']:,} mapped, "
          f"{by.loc['unannotated', 'total_reads']:,.0f} on unannotated transcripts",
          file=sys.stderr)

out = pd.concat(rows, ignore_index=True)
# annotation biotypes by reads over all samples (most first), then the fixed rows
pooled = out[out["biotype"].isin(ORDER[:-1])].groupby("biotype", sort=False)["total_reads"].sum()
levels = list(pooled.sort_values(ascending=False, kind="stable").index) + ["unannotated", "antisense_only", "unmapped"]
out["biotype"] = pd.Categorical(out["biotype"], categories=levels)
out["_order"] = out.groupby("sample", sort=False).ngroup()      # samples in input order
out = out.sort_values(["_order", "biotype"]).reset_index(drop=True)
out = out[["sample", "biotype", "total_reads", "unique_reads",
                                           "multimapped_reads", "pct_of_mapped", "pct_of_reads"]]
out.round(3).to_csv(sm.output[0], sep="\t", index=False)
