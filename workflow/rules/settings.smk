############################################################################
# Shared settings: paths and options read from config.yaml
############################################################################

import os
import sys


def _flag(value, default=False):
    """A config on/off value: YAML booleans, or strings like "false"/"no"/"0"/"off" (from --config)."""
    if value is None:
        return default
    if isinstance(value, str):
        return value.strip().lower() not in ("false", "no", "0", "off", "")
    return bool(value)


TRANSCRIPT_SOURCE = config.get("transcript_source", "file")
if TRANSCRIPT_SOURCE not in ("file", "gffread"):
    raise ValueError(f"config['transcript_source'] must be 'file' or 'gffread', got {TRANSCRIPT_SOURCE!r}")

# gffread source only: run AGAT first to keep just the longest isoform per gene
# (off by default -- gffread then reads the GFF as given).
KEEP_LONGEST_ISOFORM = _flag(config.get("keep_longest_isoform"), False)

# gffread source only: keep just the transcripts with a CDS (on by default --
# set false to keep every transcript gffread extracts, ncRNAs included).
CDS_ONLY = _flag(config.get("cds_only"), True)

TMP = config.get("tmp_dir", "tmp")

# The large per-read intermediates (trimmed FASTQ, SAMs) are deleted once every rule that reads
# them has run, unless keep_intermediates is true. Deleted files are only rebuilt if a later run
# needs them again (e.g. after changing max_mismatch, or turning on genome_check).
KEEP_INTERMEDIATES = _flag(config.get("keep_intermediates"), False)


def intermediate(path):
    """temp() unless keep_intermediates: true."""
    return path if KEEP_INTERMEDIATES else temp(path)


# Read-trimming tool: "cutadapt" (default, StructureFold2's fastq_trimmer.py)
# or "fastp" -- see config.yaml's trimmer comment.
TRIMMER = config.get("trimmer", "cutadapt")
if TRIMMER not in ("cutadapt", "fastp"):
    raise ValueError(
        f"config['trimmer'] must be 'cutadapt' or 'fastp', got {TRIMMER!r}"
    )

# 3' adapter trimmed by fastp (trimmer: fastp); default is the Structure-seq
# 3' adapter, overridable with config key fastp_adapter.
FASTP_ADAPTER = str(config.get("fastp_adapter") or "GATCGGAAGAGCACACGTCTG").strip().upper()
if not FASTP_ADAPTER or set(FASTP_ADAPTER) - set("ACGTN"):
    raise ValueError(
        f"config['fastp_adapter'] must be a DNA sequence (A/C/G/T/N), got {FASTP_ADAPTER!r}"
    )

# Minimum read length kept by fastp (trimmer: fastp). Default 20, matching the
# cutadapt trimmer's -m 20 (fastq_trimmer.py); fastp's own default is 15.
try:
    FASTP_MIN_LENGTH = int(config.get("fastp_min_length", 20))
except (TypeError, ValueError):
    raise ValueError(
        f"config['fastp_min_length'] must be an integer, got {config.get('fastp_min_length')!r}"
    )
if FASTP_MIN_LENGTH < 1:
    raise ValueError(f"config['fastp_min_length'] must be >= 1, got {FASTP_MIN_LENGTH}")

# Maximum mismatches/indels per alignment kept by filter_sam (sam_filter.py
# -max_mismatch, sam_processing.smk). Default 3.
try:
    MAX_MISMATCH = int(config.get("max_mismatch", 3))
except (TypeError, ValueError):
    raise ValueError(
        f"config['max_mismatch'] must be an integer, got {config.get('max_mismatch')!r}"
    )
if MAX_MISMATCH < 0:
    raise ValueError(f"config['max_mismatch'] must be >= 0, got {MAX_MISMATCH}")

# Optional 3' coverage-bias correction of the +DMS RT-stops before the
# reactivity calculation
BIAS_CORRECTION = _flag(config.get("3_prime_bias_correction"), False)
BIAS_REFERENCE = config.get("3_prime_bias_reference", "pooled")
BIAS_N_TRANSCRIPTS = int(config.get("3_prime_bias_n_transcripts", 2500))
# Training candidates: the transcriptome's transcripts (not spike-ins or extra RNAs), or the
# 3_prime_bias_transcripts list (one ID per line); with 3_prime_bias_coding_only, only those with a
# CDS in the reference GFF (gff, or each genotype's). The training set is then picked from them:
# "top_n" (top 3_prime_bias_n_transcripts by coverage) or "all_covered" (every candidate with
# coverage >= 3_prime_bias_min_coverage in every ID's +DMS).
BIAS_TRAINING = config.get("3_prime_bias_training", "top_n")
BIAS_MIN_COVERAGE = float(config.get("3_prime_bias_min_coverage", 1))
BIAS_BINS = 50   # relative-position bins in the QC metagene plots
BIAS_TRANSCRIPTS = config.get("3_prime_bias_transcripts") or None
BIAS_CODING_ONLY = _flag(config.get("3_prime_bias_coding_only"), True)
for _old in ("3_prime_bias_annotation", "3_prime_bias_bins"):
    if _old in config:
        raise ValueError(f"{_old} was removed: the bias training uses the reference GFF (gff) "
                         "with 3_prime_bias_coding_only, and the plots always use 50 bins")
BIAS_TMP = f"{TMP}/bias_correction"
if BIAS_CORRECTION:
    if BIAS_REFERENCE not in ("pooled", "independent"):
        raise ValueError(
            "config['3_prime_bias_reference'] must be 'pooled' or 'independent', "
            f"got {BIAS_REFERENCE!r}"
        )
    if BIAS_TRAINING not in ("top_n", "all_covered"):
        raise ValueError(
            "config['3_prime_bias_training'] must be 'top_n' or 'all_covered', "
            f"got {BIAS_TRAINING!r}"
        )
    if BIAS_CODING_ONLY and TRANSCRIPT_SOURCE != "gffread" and not config.get("genotypes"):
        raise ValueError(
            "3_prime_bias_coding_only needs the reference GFF (transcript_source: gffread) to find CDSs. "
            "With a transcriptome FASTA set 3_prime_bias_coding_only: false, and optionally give "
            "3_prime_bias_transcripts (a list of training candidate IDs)."
        )

# G/U normalization (config.yaml's gu_normalization comment): each channel's ln(RT-stops + 1) is
# scaled by its mean over the G/U positions instead of over all positions (StructureFold2) before
# the -DMS subtraction. Applies to every reactivity: standard, raw, heat-corrected, depth-matched.
for _old in ("reactivity_normalization", "reactivity_min_gu", "depth_matching_normalization", "depth_matching_min_gu"):
    if _old in config:
        raise ValueError(f"{_old} was replaced by gu_normalization: true/false and gu_normalization_min_gu")
GU_NORMALIZATION = _flag(config.get("gu_normalization"), False)
GU_NORMALIZATION_MIN_GU = int(config.get("gu_normalization_min_gu", 20))
REACTIVITY_NORM_ARGS = f"-gu_norm -min_gu {GU_NORMALIZATION_MIN_GU}" if GU_NORMALIZATION else ""
DEPTH_MATCHING_NORM_ARGS = (f"--normalization gu --min-gu {GU_NORMALIZATION_MIN_GU}" if GU_NORMALIZATION
                            else "--normalization all")

# Optional depth-matched reactivity (workflow/rules/depth_matching.smk) -- see
# config.yaml's depth_matching comment.
DEPTH_MATCHING = _flag(config.get("depth_matching"), False)
DEPTH_MATCHING_DRAWS = int(config.get("depth_matching_draws", 100))
DEPTH_MATCHING_MATCH_MINUS = _flag(config.get("depth_matching_match_minus"), True)
DEPTH_MATCHING_ROC_TRIM3 = int(config.get("depth_matching_roc_trim3", 50))
DEPTH_MATCHING_SHARDS = int(config.get("depth_matching_shards", 1))
if DEPTH_MATCHING_SHARDS < 1:
    raise ValueError("depth_matching_shards must be >= 1")

# Optional RNA Framework XML copies of the reactivities (rf-norm format, one <transcript>.xml per
# transcript; reactivity.smk) -- see config.yaml's rnaframework_xml comment.
RNAFRAMEWORK_XML = _flag(config.get("rnaframework_xml"), False)

# Canonical transcriptome FASTA used by all downstream rules.
# It is produced by the prepare_transcriptome rule (transcriptome.smk).
TRANSCRIPTOME = f"{TMP}/resources/transcriptome.fa"

# Uppercase-only copy of TRANSCRIPTOME, produced by uppercase_transcriptome
# (transcriptome.smk).
TRANSCRIPTOME_UPPER = f"{TMP}/resources/transcriptome_upper.fa"

# ---------------------------------------------------------------------------
# Optional ncRNA set appended to the transcriptome before mapping (shared by both genotypes in
# genotype mode), so reads from rRNA/tRNA/snoRNA/lncRNA/... map there and not to similar mRNA:
# ncrna_fasta, or ncrna_gff (GFF3 or GTF) whose non-coding transcripts (no CDS, gffread --nc) are
# extracted from genome, so a full annotation works. Its reads count as ncRNA in the
# read-composition QC.
# rrna_ids: transcript IDs (a list, or a file with one per line) counted as rRNA in the
# read-composition QC, wherever they are in the transcriptome (base, ncRNA set).
# ---------------------------------------------------------------------------
_old_rna_keys = [k for k in config if k in ("ncrna_gtf", "ncrna_genome", "ncrna_noncoding_only")
                 or k.startswith(("rrna_", "lncrna_")) and k != "rrna_ids"]
if _old_rna_keys:
    raise ValueError(
        f"{_old_rna_keys}: the rRNA/ncRNA/lncRNA sets were merged into one ncRNA set. Use ncrna_fasta "
        "or ncrna_gff (GFF3 or GTF, sequences from genome); put rRNA/lncRNA sequences in it, and list "
        "rRNA transcript IDs under rrna_ids.")
NCRNA_FASTA = config.get("ncrna_fasta") or None
NCRNA_GFF = config.get("ncrna_gff") or None
if NCRNA_FASTA and NCRNA_GFF:
    raise ValueError("give ncrna_fasta or ncrna_gff, not both")
if NCRNA_GFF and not config.get("genome"):
    raise ValueError("ncrna_gff needs genome (the FASTA its sequences are extracted from)")
# FASTA appended to the transcriptome (gffread output when given as an annotation)
NCRNA_SET = NCRNA_FASTA or (f"{TMP}/resources/ncrna_gffread.fa" if NCRNA_GFF else None)
NCRNA_SOURCE = NCRNA_FASTA or (f"{NCRNA_GFF} (gffread from {config.get('genome')})" if NCRNA_GFF else None)

_rrna = config.get("rrna_ids") or []
RRNA_IDS_FILE = None    # a file of IDs (rule input), else the list goes on the command line
RRNA_IDS = []
if isinstance(_rrna, str):
    if not os.path.exists(_rrna):
        raise ValueError(f"rrna_ids: file not found: {_rrna} (give a list of IDs or a file, one per line)")
    RRNA_IDS_FILE = _rrna
else:
    RRNA_IDS = [str(x) for x in _rrna]

# Read-composition pie (report.smk): a read whose forward-strand alignments hit several types goes
# to the first of these; reads hitting none of them are "other". Default rRNA > mRNA (mRNA alone
# without rrna_ids).
READ_COMPOSITION_PRIORITY = config.get("read_composition_priority") or (
    ["rRNA", "mRNA"] if (RRNA_IDS or RRNA_IDS_FILE) else ["mRNA"])
if isinstance(READ_COMPOSITION_PRIORITY, str):
    READ_COMPOSITION_PRIORITY = READ_COMPOSITION_PRIORITY.replace(",", " ").split()

# ---------------------------------------------------------------------------
# Optional: estimate per-transcript relative abundance (RPKM and/or TPM)
# from the untreated (-DMS) RT-stop counts, via StructureFold2's own
# rtsc_abundances.py 
# ---------------------------------------------------------------------------
_ALLOWED_ABUNDANCE_MODES = {"RPKM", "TPM"}
ABUNDANCE_MODES = config.get("transcript_abundance", [])
if isinstance(ABUNDANCE_MODES, str):
    ABUNDANCE_MODES = [ABUNDANCE_MODES]
ABUNDANCE_MODES = sorted({m.upper() for m in ABUNDANCE_MODES})
_invalid_abundance_modes = set(ABUNDANCE_MODES) - _ALLOWED_ABUNDANCE_MODES
if _invalid_abundance_modes:
    raise ValueError(
        f"config['transcript_abundance'] must only contain {sorted(_ALLOWED_ABUNDANCE_MODES)}, "
        f"got {sorted(_invalid_abundance_modes)}"
    )


# Positive control (workflow/rules/positive_control.smk). Any positive_control_fasta gets the
# alignment-% QC (qc.smk). A known structure adds the ROC: positive_control_structure (dot-bracket,
# .ct or .xrna), falling back to positive_control_xrna. An XRNA drawing (positive_control_xrna) also
# adds the reactivity-on-structure plots. positive_control_offset = construct position minus
# structure number (p4p6: 2); left unset, the scripts find it by lining up the two sequences.
POSITIVE_CONTROL_NAME = config.get("positive_control_name", "")
POSITIVE_CONTROL_XRNA = config.get("positive_control_xrna") or None
POSITIVE_CONTROL_STRUCTURE = config.get("positive_control_structure") or POSITIVE_CONTROL_XRNA
POSITIVE_CONTROL_OFFSET = config.get("positive_control_offset")
# ROC: leave out the last N (3') positions. Default 50 (p4p6_roc_trim3 is the old key).
POSITIVE_CONTROL_ROC_TRIM3 = int(config.get("positive_control_roc_trim3", config.get("p4p6_roc_trim3", 50)))
# ROC: pair types whose A/C count as positives (reactive), e.g. [AG] for sheared A-G pairs whose A N1
# is exposed. Default none: positives are unpaired A/C only. Checked by plot_positive_control_roc.py.
POSITIVE_CONTROL_REACTIVE_PAIRS = config.get("positive_control_roc_reactive_pairs") or []
if isinstance(POSITIVE_CONTROL_REACTIVE_PAIRS, str):
    POSITIVE_CONTROL_REACTIVE_PAIRS = POSITIVE_CONTROL_REACTIVE_PAIRS.replace(",", " ").split()
POSITIVE_CONTROL_REACTIVE_PAIRS = [str(p) for p in POSITIVE_CONTROL_REACTIVE_PAIRS]
if POSITIVE_CONTROL_STRUCTURE:
    if not config.get("positive_control_fasta"):
        raise ValueError("positive_control_structure / positive_control_xrna need positive_control_fasta")
    if not POSITIVE_CONTROL_NAME:
        raise ValueError("positive_control_structure / positive_control_xrna need positive_control_name "
                         "(the FASTA ID of the positive control)")
    for _key, _path in [("positive_control_structure", POSITIVE_CONTROL_STRUCTURE),
                        ("positive_control_xrna", POSITIVE_CONTROL_XRNA)]:
        if _path and not os.path.exists(_path):
            raise ValueError(f"{_key}: file not found: {_path}")
    if POSITIVE_CONTROL_XRNA and not str(POSITIVE_CONTROL_XRNA).lower().endswith(".xrna"):
        raise ValueError(f"positive_control_xrna must be an XRNA (.xrna) file, got {POSITIVE_CONTROL_XRNA}")
    if POSITIVE_CONTROL_OFFSET is not None:
        POSITIVE_CONTROL_OFFSET = int(POSITIVE_CONTROL_OFFSET)
elif POSITIVE_CONTROL_NAME == "p4p6":
    # the name "p4p6" used to switch these plots on by itself
    print("NOTE: positive control p4p6 has no structure file, so no ROC or structure plots. Add\n"
          "  positive_control_xrna: resources/p4p6/p4p6.xrna\nto the config to get them.", file=sys.stderr)
# --offset for the plot scripts ("" = detect from the sequences)
POSITIVE_CONTROL_OFFSET_ARG = "" if POSITIVE_CONTROL_OFFSET is None else f"--offset {POSITIVE_CONTROL_OFFSET}"
POSITIVE_CONTROL_REACTIVE_ARG = (f"--reactive-pairs {' '.join(POSITIVE_CONTROL_REACTIVE_PAIRS)}"
                                 if POSITIVE_CONTROL_REACTIVE_PAIRS else "")

# ---------------------------------------------------------------------------
# Optional: two genotypes (species, or individuals of one species), each with its own genome and
# GFF/GTF (config key genotypes). Each genotype's transcripts are extracted with gffread from its
# own genome and renamed "<genotype>__<transcript_id>", so both live in one combined transcriptome
# (TRANSCRIPTOME) downstream without ID clashes; reads map only to their own genotype's transcripts
# (a per-genotype Bowtie2 index). The positive control and ncrna_fasta are shared and keep their
# names. Transcripts are matched between genotypes by identical ID, or by transcript_matching
# (TSV, one column per genotype name). See workflow/rules/genotypes.smk.
# ---------------------------------------------------------------------------
GENOTYPES = config.get("genotypes") or {}
GENOTYPE_MODE = bool(GENOTYPES)
GENOTYPE_NAMES = list(GENOTYPES)
GENOTYPE_SEP = "__"
GENOTYPE_DIR = f"{TMP}/resources/genotypes"
TRANSCRIPT_MATCHING = config.get("transcript_matching")
POOL_MINUS_ACROSS_GENOTYPES = _flag(config.get("pool_minus_across_genotypes"), False)
# Combined -DMS for every reactivity when pool_minus_across_genotypes is on (genotypes.smk)
CROSS_GENOTYPE_MINUS = f"{TMP}/output/se/pooled/combined_minus_cross_genotype.rtsc"
GENOTYPE_LIFTOVER = f"{config['output_dir']}/genotype_comparison/matched_transcripts.tsv"
# Optional variant-derived position map for the cross-genotype -DMS pooling (replaces the alignment)
CROSS_GENOTYPE_COORDINATE_MAP = config.get("cross_genotype_coordinate_map")
CROSS_GENOTYPE_MAP_REF = config.get("cross_genotype_coordinate_map_ref")
if GENOTYPE_MODE:
    if len(GENOTYPE_NAMES) != 2:
        raise ValueError(f"config['genotypes'] must name exactly 2 genotypes, got {GENOTYPE_NAMES}")
    for _g, _spec in GENOTYPES.items():
        if GENOTYPE_SEP in _g or not _g.replace("_", "").replace("-", "").isalnum():
            raise ValueError(f"genotype name {_g!r} must be letters/digits/-/_ and must not contain '{GENOTYPE_SEP}'")
        if not isinstance(_spec, dict):
            raise ValueError(f"config['genotypes'][{_g!r}] needs 'genome' and 'gtf' or 'gff'")
        if _spec.get("gff") and _spec.get("gtf") and _spec["gff"] != _spec["gtf"]:
            raise ValueError(f"config['genotypes'][{_g!r}] sets both 'gff' and 'gtf'; give one annotation")
        _spec["gff"] = _spec.get("gff") or _spec.get("gtf")   # 'gtf' is an alias: gffread reads GFF3 and GTF
        if not _spec.get("genome") or not _spec["gff"]:
            raise ValueError(f"config['genotypes'][{_g!r}] needs both 'genome' and an annotation ('gtf' or 'gff')")
    if TRANSCRIPT_SOURCE != "gffread":
        TRANSCRIPT_SOURCE = "gffread"   # each genotype's transcripts always come from its genome + GFF
    if CROSS_GENOTYPE_COORDINATE_MAP:
        CROSS_GENOTYPE_MAP_REF = CROSS_GENOTYPE_MAP_REF or GENOTYPE_NAMES[0]
        if CROSS_GENOTYPE_MAP_REF not in GENOTYPE_NAMES:
            raise ValueError(f"cross_genotype_coordinate_map_ref {CROSS_GENOTYPE_MAP_REF!r} must be one of {GENOTYPE_NAMES}")
        if not POOL_MINUS_ACROSS_GENOTYPES:
            raise ValueError("cross_genotype_coordinate_map is only used with pool_minus_across_genotypes: true")
    if POOL_MINUS_ACROSS_GENOTYPES and config.get("pool_replicates", "none") != "minus":
        raise ValueError(
            "pool_minus_across_genotypes needs pool_replicates: minus (every -DMS sample of both "
            "genotypes is pooled, then each matched transcript also gets the other genotype's -DMS)."
        )
elif TRANSCRIPT_MATCHING or POOL_MINUS_ACROSS_GENOTYPES:
    raise ValueError("transcript_matching / pool_minus_across_genotypes need config['genotypes']")


def genotype_annotation(genotype):
    """Annotation used for genotype's protein-coding list / position annotations (annotation_gtf, else gff)."""
    spec = GENOTYPES[genotype]
    return spec.get("annotation_gtf") or spec["gff"]


# ---------------------------------------------------------------------------
# Optional: map the reads Bowtie2 could not align to the transcriptome to the genome (HISAT2,
# splice-aware) and report where they land (config key genome_check; workflow/rules/genome_check.smk).
# One reference per genome: "genome" (config genome), or each genotype's own genome in genotype
# mode. Annotation used to place the reads: genome_check_annotation (or a genotype's
# genome_check_annotation), else annotation_gtf, else gff; none = chromosome-level only.
# genome_check_hisat2_index (or a genotype's hisat2_index): an existing HISAT2 index prefix to use
# instead of building one.
# ---------------------------------------------------------------------------
GENOME_CHECK = _flag(config.get("genome_check"), False)
GENOME_CHECK_DIR = f"{config['output_dir']}/genome_check"
GENOME_CHECK_TMP = f"{TMP}/genome_check"
# Chromosomes counted as organelle genomes (case-insensitive regex on the whole name)
GENOME_CHECK_ORGANELLES = config.get(
    "genome_check_organelles",
    r"(chr)?(Mt|M|MT|mito.*|mitochondri.*|Pt|C|chloroplast.*|plastid.*|plastome.*)",
)
# Read 5' ends of at most this many nt apart (same chromosome and strand) form one locus
GENOME_CHECK_LOCUS_GAP = int(config.get("genome_check_locus_gap", 50))
GENOME_CHECK_TOP_LOCI = int(config.get("genome_check_top_loci", 200))
GENOME_CHECK_REFS = {}   # reference name -> {"genome", "annotation", "index"}
if GENOME_CHECK:
    if GENOTYPE_MODE:
        for _g, _spec in GENOTYPES.items():
            GENOME_CHECK_REFS[_g] = {
                "genome": _spec["genome"],
                "annotation": _spec.get("genome_check_annotation") or genotype_annotation(_g),
                "index": _spec.get("hisat2_index", ""),
            }
    else:
        if not config.get("genome") and not config.get("genome_check_hisat2_index"):
            raise ValueError("genome_check needs config['genome'] (or genome_check_hisat2_index)")
        GENOME_CHECK_REFS["genome"] = {
            "genome": config.get("genome", ""),
            "annotation": config.get("genome_check_annotation")
            or config.get("annotation_gtf") or config.get("gff") or "",
            "index": config.get("genome_check_hisat2_index", ""),
        }
