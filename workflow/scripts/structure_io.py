"""
Read a known RNA secondary structure and line it up with the positive-control construct.

Structure formats (picked by file extension):
  .xrna                  XRNA drawing: sequence, x/y coordinates and <BasePairs> stacks
  .ct                    connectivity table (first structure only)
  anything else          dot-bracket: optional '>' header, a sequence line, then a structure line;
                         () [] {} <> brackets all count as pairs (pseudoknots allowed)

Numbering: construct position p (1-based, as in reactivity.csv) is structure nucleotide p - offset.
offset > 0 means the construct has extra 5' nucleotides the structure doesn't (p4p6: 2).
"""
import re
import sys

import numpy as np

BRACKETS = {")": "(", "]": "[", "}": "{", ">": "<"}


def _clean(seq):
    return seq.strip().upper().replace("T", "U")


def read_xrna(path):
    """Sequence, x/y coordinates and base pairs (1-based (i, j), i < j) from an XRNA file."""
    text = open(path).read()
    if "DataType='NucChar.XPos.YPos'>" not in text:
        sys.exit(f"{path}: no NucListData block with DataType='NucChar.XPos.YPos' (not an XRNA drawing?)")
    block = text.split("DataType='NucChar.XPos.YPos'>")[1].split("<")[0]
    rows = [line.split() for line in block.strip().splitlines() if line.strip()]
    seq = "".join(_clean(r[0]) for r in rows)
    xy = np.array([[float(r[1]), float(r[2])] for r in rows])
    pairs = []
    for a, n, b in re.findall(r"<BasePairs nucID='(\d+)' length='(\d+)' bpNucID='(\d+)'", text):
        a, n, b = int(a), int(n), int(b)
        pairs += [(a + k, b - k) for k in range(n)]
    return seq, xy, pairs


def read_ct(path):
    lines = [line.split() for line in open(path) if line.strip() and not line.startswith("#")]
    n = int(lines[0][0])
    rows = lines[1:n + 1]
    if len(rows) != n:
        sys.exit(f"{path}: CT header says {n} nucleotides but only {len(rows)} rows follow")
    seq = "".join(_clean(r[1]) for r in rows)
    pairs = [(int(r[0]), int(r[4])) for r in rows if int(r[4]) > int(r[0])]
    return seq, pairs


def read_dot_bracket(path):
    lines = [line.strip() for line in open(path) if line.strip() and not line.startswith((">", "#"))]
    if len(lines) < 2:
        sys.exit(f"{path}: dot-bracket needs a sequence line and a structure line")
    seq = _clean(lines[0])
    db = lines[1].split()[0]                         # drop a trailing free energy, e.g. "(-42.1)"
    if len(db) != len(seq):
        sys.exit(f"{path}: sequence ({len(seq)} nt) and structure ({len(db)} chars) differ in length")
    stacks = {o: [] for o in BRACKETS.values()}
    pairs = []
    for i, c in enumerate(db, start=1):
        if c in stacks:
            stacks[c].append(i)
        elif c in BRACKETS:
            if not stacks[BRACKETS[c]]:
                sys.exit(f"{path}: unbalanced '{c}' at position {i}")
            pairs.append((stacks[BRACKETS[c]].pop(), i))
        elif c not in ".-_,:":
            sys.exit(f"{path}: unexpected character {c!r} in the structure at position {i}")
    if any(stacks.values()):
        sys.exit(f"{path}: unbalanced brackets in the structure")
    return seq, sorted(pairs)


def read_structure(path):
    """(sequence, base pairs) from an XRNA, CT or dot-bracket file."""
    low = str(path).lower()
    if low.endswith(".xrna"):
        seq, _, pairs = read_xrna(path)
        return seq, pairs
    if low.endswith(".ct"):
        return read_ct(path)
    return read_dot_bracket(path)


def read_fasta_record(path, name):
    """Sequence of FASTA record `name` (ID = first word of the header)."""
    seqs, current = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            current = line[1:].split()[0]
            seqs[current] = []
        elif current is not None:
            seqs[current].append(line)
    if name not in seqs:
        sys.exit(f"{path}: no record named {name!r} (records: {', '.join(seqs) or 'none'}); "
                 "positive_control_name must be the FASTA ID")
    return _clean("".join(seqs[name]))


def compare(construct, structure, offset):
    """(identical, compared, mismatched structure positions) for structure nt i <-> construct i + offset."""
    same, total, bad = 0, 0, []
    for i, base in enumerate(structure, start=1):
        p = i + offset
        if 1 <= p <= len(construct):
            total += 1
            if construct[p - 1] == base:
                same += 1
            else:
                bad.append(i)
    return same, total, bad


def find_offset(construct, structure):
    """Ungapped offset with the most identical bases, over offsets where at least 90% of the shorter
    sequence overlaps the other."""
    need = 0.9 * min(len(construct), len(structure))
    best = None
    for offset in range(-len(structure) + 1, len(construct)):
        same, total, _ = compare(construct, structure, offset)
        if total >= need and (best is None or same > best[1]):
            best = (offset, same)
    return None if best is None else best[0]


def align(construct, structure, offset=None, min_identity=0.9, label="structure"):
    """Offset of the structure on the construct (detected when None), after checking that the two
    sequences agree there. Exits when identity < min_identity: an ROC against the wrong structure
    would look like a real result."""
    if offset is None:
        offset = find_offset(construct, structure)
        if offset is None:
            sys.exit(f"{label}: the structure ({len(structure)} nt) and the positive-control sequence "
                     f"({len(construct)} nt) don't overlap enough to line up")
    same, total, bad = compare(construct, structure, offset)
    identity = same / total if total else 0.0
    print(f"{label}: offset {offset} (construct position = structure nt + {offset}); "
          f"{same}/{total} bases identical ({identity:.1%})")
    if bad:
        print(f"  mismatched structure positions: {bad[:20]}{' ...' if len(bad) > 20 else ''}")
    if total < 0.9 * len(structure):
        print(f"  WARNING: only {total} of {len(structure)} structure nucleotides fall inside the construct")
    if identity < min_identity:
        sys.exit(f"{label}: only {identity:.1%} of bases match at offset {offset} (need {min_identity:.0%}). "
                 "Is the structure file for this positive control? Check positive_control_offset.")
    return offset
