#!/usr/bin/env python3
"""
List the 3' bias training candidates (one ID per line): the transcripts of --fasta,
  --ids FILE     only those listed in FILE (one ID per line; config 3_prime_bias_transcripts)
  --cds GFF      only those with a CDS in this GFF3/GTF (config 3_prime_bias_coding_only)
The training step then picks from these by coverage (top_n or all_covered).

A transcript has a CDS when a CDS line names it: GTF transcript_id, GFF3 Parent (several
comma-separated parents allowed). IDs are matched as written and with a "transcript:" prefix
removed (Ensembl GFF3), so either form of FASTA header works.
"""

import argparse
import re
import sys

GTF_ATTR = re.compile(r'(\S+) "([^"]*)"')


def cds_transcripts(path):
    ids = set()
    with open(path) as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#") or len(fields) < 9 or fields[2] != "CDS":
                continue
            attrs = fields[8]
            gtf = GTF_ATTR.findall(attrs)
            if gtf:
                parents = [v for k, v in gtf if k == "transcript_id"]
            else:
                kv = dict(x.split("=", 1) for x in attrs.strip().strip(";").split(";") if "=" in x)
                parents = kv.get("Parent", "").split(",")
            for p in filter(None, parents):
                ids.add(p)
                if p.startswith("transcript:"):
                    ids.add(p[len("transcript:"):])
    return ids


def listed_ids(path):
    with open(path) as f:
        return {line.split()[0] for line in f if line.strip() and not line.startswith("#")}


def fasta_ids(path):
    with open(path) as f:
        return [line[1:].split()[0] for line in f if line.startswith(">")]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--fasta", required=True, help="Transcriptome FASTA (without spike-ins/extra RNAs)")
    parser.add_argument("--ids", help="Keep only these transcript IDs, one per line")
    parser.add_argument("--cds", help="Keep only transcripts with a CDS in this GFF3/GTF")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    keep = fasta_ids(args.fasta)
    print(f"{len(keep):,} transcripts in {args.fasta}")
    if args.ids:
        listed = listed_ids(args.ids)
        missing = listed.difference(keep)
        keep = [t for t in keep if t in listed]
        print(f"{len(keep):,} of the {len(listed):,} IDs in {args.ids} are in the transcriptome")
        if missing:
            print(f"WARNING: {len(missing):,} listed IDs are not in the transcriptome, e.g. {sorted(missing)[:5]}")
        if not keep:
            sys.exit(f"None of the IDs in {args.ids} match the transcriptome -- they must equal the first word "
                     "of the FASTA headers.")
    if args.cds:
        coding = cds_transcripts(args.cds)
        keep = [t for t in keep if t in coding]
        print(f"{len(keep):,} of them have a CDS in {args.cds}")
        if not keep:
            sys.exit(f"No candidate has a CDS in {args.cds} -- check it has CDS lines and the same transcript IDs "
                     "(or set 3_prime_bias_coding_only: false).")
    with open(args.output, "w") as out:
        out.writelines(t + "\n" for t in keep)


if __name__ == "__main__":
    main()
