"""Reads per transcript for one sample (transcript_read_counts rule, report.smk).

Input: the sample's merged, unfiltered SAM (unmapped reads included). Reads are grouped by name
(bowtie2 -a writes all alignments of a read together). Only forward-strand alignments count, as in
the reactivity (sam_filter drops reverse-strand ones):
  unique      : reads with exactly one forward-strand alignment, on that transcript
  multimapped : reads with n > 1 forward-strand alignments; each alignment gets 1/n of the read, so
                the column sums to the number of multimapped reads (fractional per transcript)
  total       : unique + multimapped

Outputs:
  counts  : transcript_id, total, unique, multimapped (transcripts with reads only)
  summary : one row for the sample: total_reads, unmapped_reads, mapped_reads (any alignment, either
            strand), unique_reads / multimapped_reads (by forward-strand alignments),
            antisense_only_reads (mapped, no forward-strand alignment)
"""
import sys
from collections import defaultdict

sm = snakemake  # noqa: F821  (injected by Snakemake)
sys.stderr = open(sm.log[0], "w")

UNMAPPED, REVERSE = 4, 16
uniq = defaultdict(int)     # transcript -> uniquely mapped reads
multi = defaultdict(float)  # transcript -> share of multimapped reads
n = dict(total=0, unmapped=0, mapped=0, unique=0, multimapped=0, antisense_only=0)


def add_read(unmapped, hits, n_fwd):
    """Count one read: hits = forward-strand alignments per transcript."""
    n["total"] += 1
    if unmapped:
        n["unmapped"] += 1
    elif n_fwd == 0:
        n["mapped"] += 1
        n["antisense_only"] += 1
    elif n_fwd == 1:
        n["mapped"] += 1
        n["unique"] += 1
        uniq[next(iter(hits))] += 1
    else:
        n["mapped"] += 1
        n["multimapped"] += 1
        for t, k in hits.items():
            multi[t] += k / n_fwd


read, unmapped, hits, n_fwd = None, False, {}, 0
with open(sm.input[0]) as sam:
    for line in sam:
        if line.startswith("@"):
            continue
        name, flag, ref, _ = line.split("\t", 3)   # only the first three fields are needed
        if name != read:
            if read is not None:
                add_read(unmapped, hits, n_fwd)
            read, unmapped, hits, n_fwd = name, False, {}, 0
        flag = int(flag)
        if flag & UNMAPPED:
            unmapped = True
        elif not flag & REVERSE:
            n_fwd += 1
            hits[ref] = hits.get(ref, 0) + 1
if read is not None:
    add_read(unmapped, hits, n_fwd)

with open(sm.output.counts, "w") as out:
    out.write("transcript_id\ttotal\tunique\tmultimapped\n")
    for t in sorted(set(uniq) | set(multi)):
        out.write(f"{t}\t{uniq[t] + multi[t]:.3f}\t{uniq[t]}\t{multi[t]:.3f}\n")

with open(sm.output.summary, "w") as out:
    out.write("sample\ttotal_reads\tunmapped_reads\tmapped_reads\tunique_reads\tmultimapped_reads\t"
              "antisense_only_reads\n")
    out.write(f"{sm.wildcards.sample}\t{n['total']}\t{n['unmapped']}\t{n['mapped']}\t{n['unique']}\t"
              f"{n['multimapped']}\t{n['antisense_only']}\n")
print(f"{sm.wildcards.sample}: {n}", file=sys.stderr)
