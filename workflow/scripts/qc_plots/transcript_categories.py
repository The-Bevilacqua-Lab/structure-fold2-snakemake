"""Transcript ID -> target type for the read-composition QC (transcript_categories rule, report.smk).

  --base FASTA              base transcriptome: every record -> mRNA
  --set TYPE FASTA          (repeatable) every new record of FASTA -> TYPE (ncRNA, positive_control);
                            an ID seen earlier keeps its type, as the transcriptome keeps its first
                            copy (concat_fasta_unique.awk)
  --rrna-ids ID ...         transcripts -> rRNA, wherever they are (base or a set)
  --rrna-ids-file FILE      the same, one ID per line ('#' lines and blanks ignored)
  --genotype-sep SEP        genotype mode: an rRNA ID also matches <genotype><SEP><ID>

Stops if rRNA IDs were given but none is in the transcriptome (likely a naming mismatch); lists the
ones that aren't. Writes "<id>\t<type>" lines to --out. Windows line endings are ignored.
"""
import argparse
import gzip
import sys


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def ids(path):
    with opener(path) as f:
        for line in f:
            if line.startswith(">"):
                yield line[1:].split()[0]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--base", required=True)
    ap.add_argument("--set", nargs=2, action="append", default=[], metavar=("TYPE", "FASTA"))
    ap.add_argument("--rrna-ids", nargs="*", default=[])
    ap.add_argument("--rrna-ids-file")
    ap.add_argument("--genotype-sep")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    cat = {tid: "mRNA" for tid in ids(args.base)}
    print(f"{args.base}: {len(cat)} records -> mRNA")
    for typ, fasta in args.set:
        n = dup = 0
        for tid in ids(fasta):
            if tid in cat:
                dup += 1
                continue
            cat[tid] = typ
            n += 1
        print(f"{fasta}: {n} records -> {typ}" + (f" ({dup} IDs already present keep their type)" if dup else ""))

    wanted = list(args.rrna_ids)
    if args.rrna_ids_file:
        with opener(args.rrna_ids_file) as f:
            wanted += [line.strip() for line in f if line.strip() and not line.startswith("#")]
    if wanted:
        by_short = {}                                  # genotype mode: "<g><sep><id>" -> also under "<id>"
        if args.genotype_sep:
            for tid in cat:
                if args.genotype_sep in tid:
                    by_short.setdefault(tid.split(args.genotype_sep, 1)[1], []).append(tid)
        missing, n = [], 0
        for rid in dict.fromkeys(wanted):
            hits = ([rid] if rid in cat else []) + by_short.get(rid, [])
            if not hits:
                missing.append(rid)
            for tid in hits:
                cat[tid] = "rRNA"
                n += 1
        print(f"rrna_ids: {len(wanted) - len(missing)} of {len(set(wanted))} IDs found -> {n} transcripts labelled rRNA")
        if missing:
            print(f"  not in the transcriptome: {missing[:20]}{' ...' if len(missing) > 20 else ''}")
        if n == 0:
            sys.exit("rrna_ids: none of the IDs is in the transcriptome; they must match the FASTA IDs "
                     "(first word of the header) of the transcriptome or ncRNA set")

    with open(args.out, "w") as f:
        for tid, c in cat.items():
            f.write(f"{tid}\t{c}\n")
    counts = {}
    for c in cat.values():
        counts[c] = counts.get(c, 0) + 1
    print("types:", counts)


if __name__ == "__main__":
    main()
