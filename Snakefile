"""PIGA c7-c8 workflow for supplied haplotype assemblies."""

import os

shell.prefix = ["set -e"]
PIGA_DIR = os.path.dirname(os.path.abspath(workflow.snakefile))
# Make `all` the explicit default target. The first included rule is a
# checkpoint-dependent intermediate rule and cannot be used as a CLI target.

if "samples" not in config:
    raise ValueError("Config must provide samples: a two-column sample/sex table")
if "train_sample_list" not in config:
    config["train_sample_list"] = "config/train_samples.list"

samples_list, sample_sex_dict = [], {}
with open(config["samples"]) as samples_file:
    for line in samples_file:
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        fields = line.split()
        if len(fields) < 2:
            raise ValueError("Each samples row must contain sample ID and sex")
        sample, sex = fields[0], fields[1].lower()
        if sex not in {"female", "male"}:
            raise ValueError(f"Sex for {sample!r} must be 'female' or 'male'")
        samples_list.append(sample)
        sample_sex_dict[sample] = sex
if not samples_list:
    raise ValueError("The samples table contains no samples")
config["sex"] = sample_sex_dict

wildcard_constraints:
    sample="|".join(samples_list)

include: "rules/utils.smk"
include: "rules/construct_pangenome.smk"

if config.get("enable_graph_simplification", False):
    if not config.get("phased_snv"):
        raise ValueError("enable_graph_simplification requires phased_snv in the config")
    include: "rules/simplify_pangenome.smk"
else:
    include: "rules/retain_unsimplified.smk"

include: "rules/merge_pangenome.smk"

rule build_mgi_meryl_database:
    input:
        reads=get_sr_input_fastqs
    output:
        meryl_index="c3_merge_snv/sample_meryl/{sample}/{sample}.meryl/merylIndex"
    params:
        meryl_dir=lambda wildcards, output: os.path.dirname(output.meryl_index)
    threads: 4
    resources:
        mem_mb=30 * 1024,
        max_mem_gb=30
    shell:
        "meryl count k=21 memory={resources.max_mem_gb} threads={threads} output {params.meryl_dir} {input.reads:q}"

include: "rules/infer_diploid_path.smk"

rule all:
    default_target: True
    input:
        rules.all_infer_diploid_path.input,
        expand(
            "c8_diploid_path_infer/sample_assembly/{sample}/{sample}.integrate.phase.filter.vcf.gz",
            sample=list(set(samples_list) - set(train_sample_map.keys())),
        )
