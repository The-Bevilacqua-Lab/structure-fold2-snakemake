############################################################################
# Read composition by transcript biotype, and the self-contained HTML QC report
############################################################################

REPORT_HTML = f"{config['output_dir']}/qc/report.html"
COMPOSITION_DIR = f"{config['output_dir']}/qc/read_composition"
COMPOSITION_BIOTYPES = f"{config['output_dir']}/qc/read_composition_by_biotype.tsv"
COMPOSITION_PIE = f"{config['output_dir']}/qc/read_composition_pie.png"
COMPOSITION_PIE_MAPPED = f"{config['output_dir']}/qc/read_composition_pie_mapped.png"


rule transcript_read_counts:
    """
    Reads of one sample on each transcript, from every read in the merged, unfiltered SAM
    (transcript_read_counts.py). Only forward-strand alignments count, as in the reactivity:
    unique = reads with one forward alignment; multimapped = reads with n > 1, each alignment
    getting 1/n of the read; total = unique + multimapped. The summary has the sample's total,
    unmapped, mapped, unique, multimapped and antisense-only (no forward alignment) reads.
    """
    input:
        f"{TMP}/output/se/{{sample}}/{{sample}}_trimmed_mapped.sam",
    output:
        counts=f"{COMPOSITION_DIR}/{{sample}}_transcript_counts.tsv",
        summary=f"{COMPOSITION_DIR}/{{sample}}_read_summary.tsv",
    log:
        "logs/transcript_read_counts/{sample}.log",
    conda:
        "../envs/plotnine.yaml"
    script:
        "../scripts/qc_plots/transcript_read_counts.py"


rule tally_read_biotypes:
    """
    Reads per biotype in each sample: the transcript counts joined to transcript_annotations
    (transcript ID, biotype). One row per sample x biotype with total, unique and multimapped
    reads; transcripts not in the annotation are unannotated (the positive control is
    positive_control), plus antisense-only and unmapped rows, so each sample sums to its reads.
    """
    input:
        counts=expand(f"{COMPOSITION_DIR}/{{sample}}_transcript_counts.tsv", sample=SAMPLES),
        summaries=expand(f"{COMPOSITION_DIR}/{{sample}}_read_summary.tsv", sample=SAMPLES),
        annotations=[TRANSCRIPT_ANNOTATIONS] if TRANSCRIPT_ANNOTATIONS else [],
    output:
        COMPOSITION_BIOTYPES,
    params:
        positive_control=POSITIVE_CONTROL_NAME if config.get("positive_control_fasta") else "",
        genotype_sep=GENOTYPE_SEP if GENOTYPE_MODE else "",
    log:
        "logs/tally_read_biotypes.log",
    conda:
        "../envs/plotnine.yaml"
    script:
        "../scripts/qc_plots/tally_biotypes.py"


rule plot_read_composition_pie:
    """One pie per sample (+ all samples pooled) of reads by biotype, with unmapped reads; and the
    same for mapped reads only."""
    input:
        COMPOSITION_BIOTYPES,
    output:
        png=COMPOSITION_PIE,
        png_mapped=COMPOSITION_PIE_MAPPED,
    log:
        "logs/plot_read_composition_pie.log",
    conda:
        "../envs/plotnine.yaml"
    script:
        "../scripts/qc_plots/plot_read_composition_pie.py"


def report_inputs(wildcards):
    """Everything the HTML report embeds; mirrors the conditions in get_all_targets (targets.smk)."""
    out = config["output_dir"]
    d = {
        "alignment": f"{out}/qc/alignment_stats_summary.tsv",
        "composition": COMPOSITION_BIOTYPES,
        "composition_pie": COMPOSITION_PIE,
        "composition_pie_mapped": COMPOSITION_PIE_MAPPED,
        "specificity_plot": f"{out}/qc/specificity_plot.png",
        "specificity_tables": expand(f"{out}/specificity_{{sample}}.csv", sample=SAMPLES),
        "metagene_depth": f"{out}/qc/metagene/metagene_depth.png",
        "metagene_rtsc": f"{out}/qc/metagene/metagene_rtsc.png",
        "coverage": expand(f"{out}/{{id}}/coverage.csv", id=IDS_WITH_PLUS),
        "logo": "resources/sf2_snakemake_logo.png",
    }
    if len(CORRELATION_PLUS_IDS) > 1:
        d["rt_corr"] = f"{out}/qc/rt_stop_replicate_correlation.png"
        d["upset_replicates"] = f"{out}/qc/covered_transcripts_upset_replicates.png"
    if len(CORRELATION_MINUS_IDS) > 1:
        d["rt_corr_minus"] = f"{out}/qc/rt_stop_replicate_correlation_minus.png"
    if MERGED_IDS_DIFFER and len(IDS) > 1:
        d["upset_merged"] = f"{out}/qc/covered_transcripts_upset_merged.png"
    if config.get("positive_control_fasta"):
        d["positive_control"] = f"{out}/qc/positive_control_alignment_summary.tsv"
    # only the final reactivities: depth-matched when depth matching is on (built from the
    # 3' bias-corrected stops when that is on too), else the standard ones
    pc_qc = f"{out}/qc/depth_matched" if DEPTH_MATCHING else f"{out}/qc"
    if POSITIVE_CONTROL_STRUCTURE:
        d["pc_roc"] = f"{pc_qc}/positive_control_roc.png"
        d["pc_auc"] = f"{pc_qc}/positive_control_auc.csv"
    if POSITIVE_CONTROL_XRNA:
        d["pc_structure"] = f"{pc_qc}/positive_control_structure_all_samples.png"
    if BIAS_CORRECTION:
        d["bias_models"] = expand(f"{out}/{{id}}/3prime_bias_correction/model.tsv", id=IDS)
        d["bias_coverage_plots"] = expand(f"{out}/{{id}}/3prime_bias_correction/coverage_residual_metagene.png", id=IDS)
        d["bias_rtsc_plots"] = expand(f"{out}/{{id}}/3prime_bias_correction/rtsc_metagene_before_after.png", id=IDS)
    if DEPTH_MATCHING:
        d["depth_matched_corr"] = f"{out}/qc/depth_matched/rt_stop_replicate_correlation.png"
        d["depth_matched_summary"] = f"{out}/depth_matched/summary.tsv"
    if GENOME_CHECK:
        d["genome_check_summary"] = f"{out}/genome_check/summary.tsv"
        d["genome_check_loci"] = f"{out}/genome_check/top_loci.tsv"
        d["genome_check_plot"] = f"{out}/genome_check/categories.png"
    if HEAT_CORRECTION:
        d["heat_shared"] = f"{out}/qc/heat_correction_shared_transcripts.txt"
    if GENOTYPE_MODE:
        # per-genotype replicate QC replaces the run-wide versions; no matched RT-stop correlation
        for key in ("rt_corr", "rt_corr_minus", "upset_replicates", "depth_matched_corr"):
            d.pop(key, None)
        plus_g = [g for g in GENOTYPE_NAMES if len(GENOTYPE_PLUS_IDS[g]) > 1]
        minus_g = [g for g in GENOTYPE_NAMES if len(GENOTYPE_MINUS_IDS[g]) > 1]
        if plus_g:
            d["rt_corr"] = [f"{out}/qc/rt_stop_replicate_correlation_plus_{g}.png" for g in plus_g]
            d["upset_replicates"] = [f"{out}/qc/covered_transcripts_upset_replicates_{g}.png" for g in plus_g]
        if minus_g:
            d["rt_corr_minus"] = [f"{out}/qc/rt_stop_replicate_correlation_minus_{g}.png" for g in minus_g]
        d["genotype_liftover"] = GENOTYPE_LIFTOVER
        d["genotype_summary"] = f"{out}/genotype_comparison/reactivity_comparison_summary.tsv"
        d["genotype_plot"] = f"{out}/genotype_comparison/reactivity_comparison.png"
    return d


def _report_settings():
    s = {
        "output_dir": config["output_dir"],
        "samplesheet": config["samplesheet"],
        "transcript_source": TRANSCRIPT_SOURCE,
        "trimmer": TRIMMER,
        "max_mismatch (sam_filter)": MAX_MISMATCH,
        "pool_replicates": POOL_REPLICATES,
        "3_prime_bias_correction": BIAS_CORRECTION,
        "depth_matching": DEPTH_MATCHING,
        "heat correction (temperature column)": HEAT_CORRECTION,
        "positive_control_name": POSITIVE_CONTROL_NAME or "—",
        "positive_control_structure": POSITIVE_CONTROL_STRUCTURE or "—",
        "positive_control_roc_reactive_pairs": " ".join(POSITIVE_CONTROL_REACTIVE_PAIRS) or "—",
        "ncRNA set": NCRNA_SOURCE or "—",
        "transcript_annotations": TRANSCRIPT_ANNOTATIONS or "—",
    }
    if TRANSCRIPT_SOURCE == "gffread":
        s["cds_only"] = CDS_ONLY
        s["keep_longest_isoform"] = KEEP_LONGEST_ISOFORM
    if TRIMMER == "fastp":
        s["fastp_adapter"] = FASTP_ADAPTER
        s["fastp_min_length"] = FASTP_MIN_LENGTH
    if BIAS_CORRECTION:
        s["3_prime_bias_reference"] = BIAS_REFERENCE
        s["3_prime_bias_training"] = BIAS_TRAINING
        s["3_prime_bias_coding_only"] = BIAS_CODING_ONLY
        if BIAS_TRANSCRIPTS:
            s["3_prime_bias_transcripts"] = BIAS_TRANSCRIPTS
    if GENOTYPE_MODE:
        for g in GENOTYPE_NAMES:
            s[f"genotype {g}"] = f"{GENOTYPES[g]['genome']} + {GENOTYPES[g]['gff']}"
        s["transcript_matching"] = TRANSCRIPT_MATCHING or "identical IDs"
        s["pool_minus_across_genotypes"] = POOL_MINUS_ACROSS_GENOTYPES
    if GENOME_CHECK:
        for r, spec in GENOME_CHECK_REFS.items():
            s[f"genome_check ({r})"] = (f"{spec['index'] or spec['genome']} + "
                                       f"{spec['annotation'] or 'no annotation'}")
    s["gu_normalization"] = (f"on (>= {GU_NORMALIZATION_MIN_GU} G/U positions)" if GU_NORMALIZATION
                             else "off (mean over all positions)")
    if DEPTH_MATCHING:
        s["depth_matching_draws"] = DEPTH_MATCHING_DRAWS
        s["depth_matching_match_minus"] = DEPTH_MATCHING_MATCH_MINUS
    return s


rule qc_report:
    """Self-contained HTML report (tables + embedded figures) of every QC output of the run."""
    input:
        unpack(report_inputs),
    output:
        REPORT_HTML,
    params:
        title=config.get("report_title", "structure-fold2-snakemake QC report"),
        settings=_report_settings(),
        samples=samples_runs.astype(str).to_dict(orient="list"),
        ids=IDS,
        multiqc_link="multiqc_fastp/multiqc_report.html" if TRIMMER == "fastp" else "",
        genotype_names=GENOTYPE_NAMES,
    log:
        "logs/qc_report.log",
    conda:
        "../envs/plotnine.yaml"
    script:
        "../scripts/qc_plots/make_report.py"
