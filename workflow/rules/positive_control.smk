############################################################################
# Positive control vs its known structure (included when positive_control_structure or
# positive_control_xrna is set; see settings.smk).
#
#   plot_positive_control_roc           ROC + AUC of reactivity vs the structure (dot-bracket/CT/XRNA)
#   plot_positive_control_structure*    reactivity coloured onto the XRNA drawing (XRNA only)
#
# Both scripts line the structure's sequence up with the positive_control_name record of
# positive_control_fasta (or use positive_control_offset) and stop if they disagree.
# Depth-matched versions are in depth_matching.smk.
############################################################################

PC_LABEL = f"Positive control ({POSITIVE_CONTROL_NAME})"
# shared script arguments: sequence, name and offset
PC_ARGS = (f"--fasta {config['positive_control_fasta']} --transcript {POSITIVE_CONTROL_NAME} "
           f"{POSITIVE_CONTROL_OFFSET_ARG}")
# ROC only: which pair types count as positives
PC_ROC_ARGS = f"{PC_ARGS} {POSITIVE_CONTROL_REACTIVE_ARG}"


rule plot_positive_control_roc:
    """ROC of positive-control reactivity vs its structure: unpaired A/C (positive) vs WCF-paired A/C (negative)."""
    input:
        react=expand(f"{config['output_dir']}/{{id}}/reactivity.csv", id=IDS),
        structure=POSITIVE_CONTROL_STRUCTURE,
        fasta=config["positive_control_fasta"],
    output:
        plot=report(
            f"{config['output_dir']}/qc/positive_control_roc.png",
            category=PC_LABEL,
            subcategory="ROC",
        ),
        auc=f"{config['output_dir']}/qc/positive_control_auc.csv",
    log:
        "logs/plot_positive_control_roc.log",
    conda:
        "../envs/plotnine.yaml"
    params:
        labels=IDS,
        trim3=POSITIVE_CONTROL_ROC_TRIM3,
        pc=PC_ROC_ARGS,
    shell:
        """
        python3 workflow/scripts/qc_plots/plot_positive_control_roc.py \
            --inputs {input.react} --labels {params.labels} --structure {input.structure} {params.pc} \
            --trim3 {params.trim3} --plot {output.plot} --auc-csv {output.auc} >{log} 2>&1
        """


if POSITIVE_CONTROL_XRNA:

    rule plot_positive_control_structure:
        """Positive-control reactivity on its XRNA structure drawing, one ID."""
        input:
            react=f"{config['output_dir']}/{{id}}/reactivity.csv",
            xrna=POSITIVE_CONTROL_XRNA,
            fasta=config["positive_control_fasta"],
        output:
            report(
                f"{config['output_dir']}/{{id}}/positive_control_structure.png",
                category=PC_LABEL,
                subcategory="Per-replicate",
                labels={"id": "{id}"},
                caption="../report_captions/positive_control_structure.rst",
            ),
        log:
            "logs/plot_positive_control_structure/{id}.log",
        conda:
            "../envs/plotnine.yaml"
        params:
            pc=PC_ARGS,
        shell:
            """
            python3 workflow/scripts/qc_plots/plot_positive_control_structure.py \
                --inputs {input.react} --labels {wildcards.id} --xrna {input.xrna} {params.pc} \
                --output {output} >{log} 2>&1
            """

    rule plot_positive_control_structure_all_samples:
        """Positive-control reactivity on its XRNA structure drawing, every ID side by side."""
        input:
            react=expand(f"{config['output_dir']}/{{id}}/reactivity.csv", id=IDS),
            xrna=POSITIVE_CONTROL_XRNA,
            fasta=config["positive_control_fasta"],
        output:
            report(
                f"{config['output_dir']}/qc/positive_control_structure_all_samples.png",
                category=PC_LABEL,
                subcategory="All replicates",
                caption="../report_captions/positive_control_structure_all_samples.rst",
            ),
        log:
            "logs/plot_positive_control_structure_all_samples.log",
        conda:
            "../envs/plotnine.yaml"
        params:
            labels=IDS,
            pc=PC_ARGS,
        shell:
            """
            python3 workflow/scripts/qc_plots/plot_positive_control_structure.py \
                --inputs {input.react} --labels {params.labels} --xrna {input.xrna} {params.pc} \
                --output {output} >{log} 2>&1
            """
