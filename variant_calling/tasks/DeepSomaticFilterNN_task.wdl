version 1.0

# google/deepvariant:filter_nn make-examples / train / run
# see: 07182026_deepsomatic_filter_nn_make_examples_RUSH_001_006_008_054_10mbp_regions.sh
#      07182026_deepsomatic_filter_nn_train_RUSH_001__006_008_054_10mbp_regions.sh
#      07182026_deepsomatic_filter_nn_run_inference_RUSH_034_labeled_wg_4sample_model.sh

task make_examples {
    input {
        File bam
        File bai
        File vcf
        File vcf_idx
        File region_bed

        File reference
        File reference_idx
        File reference_gzi

        File gnomad_vcf
        File gnomad_vcf_idx

        File cpg_island_bed
        File cpg_island_bed_idx
        File cpg_shore_bed
        File cpg_shore_bed_idx
        File phastcons_bed
        File phastcons_bed_idx
        File segdup_bed
        File segdup_bed_idx

        String sample
        String output_suffix = "train"
        String label_field = "type"
        Boolean methylation = true
        Int min_mapq = 20
        Int workers = 8

        String docker_image = "google/deepvariant:filter_nn"
        # filter_nn fetches reads chunk by chunk and evicts them, so it should not need much memory
        # (~2 GB peak on RUSH_008's labeled-site reads); 32 GB leaves room for the full BAM
        Int threads = 8
        Int memSizeGB = 32
        # the full BAM (~110 GB for ~30x ONT) is localized, plus gnomAD (~5 GB) and the reference
        Int diskSizeGB = ceil(size(bam, "GB") + size(gnomad_vcf, "GB") + size(reference, "GB")) + 50
        Int preemptible = 3
    }

    command <<<
        set -o pipefail
        set -e
        set -u
        set -o xtrace

        # The BAM is localized in full. Streaming only the labeled-site reads with
        # `samtools view -M -L gs://...` OOMs on Terra: htslib 1.16 (this image) leaks
        # ~30-45 MB/s while seeking over GCS, regardless of -@ (reproduced on MOSR_006, 523 sites).
        ln -s ~{bam} sample.bam
        ln -s ~{bai} sample.bam.bai
        ln -s ~{vcf} sample.vcf.gz
        ln -s ~{vcf_idx} sample.vcf.gz.tbi

        ln -s ~{reference} reference.fa.gz
        ln -s ~{reference_idx} reference.fa.gz.fai
        ln -s ~{reference_gzi} reference.fa.gz.gzi

        mkdir -p annotations
        ln -s ~{cpg_island_bed} annotations/cpg_islands.bed.gz
        ln -s ~{cpg_island_bed_idx} annotations/cpg_islands.bed.gz.tbi
        ln -s ~{cpg_shore_bed} annotations/cpg_shores.bed.gz
        ln -s ~{cpg_shore_bed_idx} annotations/cpg_shores.bed.gz.tbi
        ln -s ~{phastcons_bed} annotations/phastcons.bed.gz
        ln -s ~{phastcons_bed_idx} annotations/phastcons.bed.gz.tbi
        ln -s ~{segdup_bed} annotations/segdups.bed.gz
        ln -s ~{segdup_bed_idx} annotations/segdups.bed.gz.tbi
        ln -s ~{gnomad_vcf} annotations/gnomad.genomes.v4.1.sites.small.vcf.bgz
        ln -s ~{gnomad_vcf_idx} annotations/gnomad.genomes.v4.1.sites.small.vcf.bgz.tbi

        filter_nn make-examples \
            --bam sample.bam \
            --vcf sample.vcf.gz \
            --region ~{region_bed} \
            --ref reference.fa.gz \
            --output ~{sample}.~{output_suffix}.parquet \
            --label-field ~{label_field} \
            ~{true="--methylation" false="" methylation} \
            --min-mapq ~{min_mapq} \
            --workers ~{workers} \
            --bed-annotation cpg_island:annotations/cpg_islands.bed.gz:binary \
            --bed-annotation cpg_shore:annotations/cpg_shores.bed.gz:binary \
            --bed-annotation phastcons:annotations/phastcons.bed.gz:value \
            --bed-annotation segdup:annotations/segdups.bed.gz:binary \
            --gnomad annotations/gnomad.genomes.v4.1.sites.small.vcf.bgz
    >>>

    output {
        File examples_parquet = "~{sample}.~{output_suffix}.parquet"
    }

    runtime {
        preemptible: preemptible
        docker: docker_image
        cpu: threads
        memory: memSizeGB + " GB"
        disks: "local-disk " + diskSizeGB + " HDD"
    }
}

task train {
    input {
        Array[File] train_parquet

        String output_prefix
        String model_type = "xgboost"

        String docker_image = "google/deepvariant:filter_nn"
        # xgboost on 5 samples x ~500-750 rows: 6 s, 0.24 GB peak on 4 CPUs
        Int threads = 4
        Int memSizeGB = 8
        Int diskSizeGB = ceil(size(train_parquet, "GB")) + 20
        Int preemptible = 3
    }

    command <<<
        set -o pipefail
        set -e
        set -u
        set -o xtrace

        filter_nn train \
            --input ~{sep=" --input " train_parquet} \
            --output ~{output_prefix}.json \
            --model-type ~{model_type}
    >>>

    output {
        File model = "~{output_prefix}.json"
        File model_columns = "~{output_prefix}.json.columns.json"
        File model_importances = "~{output_prefix}.json.importances.tsv"
    }

    runtime {
        preemptible: preemptible
        docker: docker_image
        cpu: threads
        memory: memSizeGB + " GB"
        disks: "local-disk " + diskSizeGB + " HDD"
    }
}

task run_inference {
    input {
        File model
        String model_type = "xgboost"
        Float threshold = 0.5

        File vcf
        File vcf_idx
        File bam
        File bai
        File? region_bed

        File reference
        File reference_idx
        File reference_gzi

        File gnomad_vcf
        File gnomad_vcf_idx

        File cpg_island_bed
        File cpg_island_bed_idx
        File cpg_shore_bed
        File cpg_shore_bed_idx
        File phastcons_bed
        File phastcons_bed_idx
        File segdup_bed
        File segdup_bed_idx

        String sample
        String output_suffix = "output_labeled.wg.filtered"

        String docker_image = "google/deepvariant:filter_nn"
        Int threads = 16
        Int memSizeGB = 300
        Int diskSizeGB = 5 * round(size(bam, "G")) + 50
    }

    command <<<
        set -o pipefail
        set -e
        set -u
        set -o xtrace

        ln -s ~{bam} sample.bam
        ln -s ~{bai} sample.bam.bai
        ln -s ~{vcf} sample.vcf.gz
        ln -s ~{vcf_idx} sample.vcf.gz.tbi

        ln -s ~{reference} reference.fa.gz
        ln -s ~{reference_idx} reference.fa.gz.fai
        ln -s ~{reference_gzi} reference.fa.gz.gzi

        mkdir -p annotations
        ln -s ~{cpg_island_bed} annotations/cpg_islands.bed.gz
        ln -s ~{cpg_island_bed_idx} annotations/cpg_islands.bed.gz.tbi
        ln -s ~{cpg_shore_bed} annotations/cpg_shores.bed.gz
        ln -s ~{cpg_shore_bed_idx} annotations/cpg_shores.bed.gz.tbi
        ln -s ~{phastcons_bed} annotations/phastcons.bed.gz
        ln -s ~{phastcons_bed_idx} annotations/phastcons.bed.gz.tbi
        ln -s ~{segdup_bed} annotations/segdups.bed.gz
        ln -s ~{segdup_bed_idx} annotations/segdups.bed.gz.tbi
        ln -s ~{gnomad_vcf} annotations/gnomad.genomes.v4.1.sites.small.vcf.bgz
        ln -s ~{gnomad_vcf_idx} annotations/gnomad.genomes.v4.1.sites.small.vcf.bgz.tbi

        filter_nn run \
            --model ~{model} \
            --model-type ~{model_type} \
            --threshold ~{threshold} \
            ~{"--region " + region_bed} \
            --vcf sample.vcf.gz \
            --bam sample.bam \
            --ref reference.fa.gz \
            --bed-annotation cpg_island:annotations/cpg_islands.bed.gz:binary \
            --bed-annotation cpg_shore:annotations/cpg_shores.bed.gz:binary \
            --bed-annotation phastcons:annotations/phastcons.bed.gz:value \
            --bed-annotation segdup:annotations/segdups.bed.gz:binary \
            --gnomad annotations/gnomad.genomes.v4.1.sites.small.vcf.bgz \
            --output ~{sample}_~{output_suffix}.vcf.gz
    >>>

    output {
        File filtered_vcf = "~{sample}_~{output_suffix}.vcf.gz"
    }

    runtime {
        docker: docker_image
        cpu: threads
        memory: memSizeGB + " GB"
        disks: "local-disk " + diskSizeGB + " SSD"
    }
}

# Relabels and subsets a make_examples parquet without touching the BAM.
# The features in a make_examples parquet depend only on the BAM and the site, not on the label, so one
# make_examples run (all autosomes, on a label VCF that still contains every site, e.g. _germrelabel) can be
# reused for any label version and any chromosome split:
#   - label = INFO/<label_field> from label_vcf, joined on chrom/pos/ref/alt
#   - rows whose site is absent from label_vcf are dropped (e.g. Tier B sites removed from the _illfix2 files);
#     filter_nn train would otherwise turn a missing label into 0 (negative)
#   - only rows on the requested chromosomes are kept
task select_examples {
    input {
        File examples_parquet
        File label_vcf
        String sample

        # odd_autosomes (chr1,3,...,21) | even_autosomes (chr2,...,22) | all_autosomes (chr1-22)
        String chromosomes = "odd_autosomes"
        String label_field = "type"
        # fail if a labeled site on the requested chromosomes has no row in the parquet
        # (i.e. make_examples did not cover it); set true to only report it
        Boolean allow_missing_sites = false

        String docker_image = "google/deepvariant:filter_nn"
        # a parquet is ~1-2k rows x 75 columns (<1 MB); polars + pysam need well under 1 GB
        Int threads = 1
        Int memSizeGB = 4
        Int diskSizeGB = 20
        Int preemptible = 3
    }

    command <<<
        set -o pipefail
        set -e
        set -u
        set -o xtrace

        python3 - <<'PY'
import sys
import polars as pl
import pysam

parquet, vcf, sample = "~{examples_parquet}", "~{label_vcf}", "~{sample}"
mode, label_field, allow_missing = "~{chromosomes}", "~{label_field}", "~{allow_missing_sites}" == "true"
nums = {"odd_autosomes": range(1, 23, 2), "even_autosomes": range(2, 23, 2), "all_autosomes": range(1, 23)}
if mode not in nums:
    sys.exit(f"chromosomes must be one of {sorted(nums)}, got {mode}")
chroms = [f"chr{i}" for i in nums[mode]]
key = ["chrom", "pos", "ref", "alt"]

ex = pl.read_parquet(parquet)
cols = ex.columns
n_ex_total = ex.height
ex = ex.filter(pl.col("chrom").is_in(chroms))
n_dup = ex.height - ex.unique(subset=key).height
if n_dup:
    sys.exit(f"{sample}: {n_dup} duplicate chrom/pos/ref/alt rows in {parquet}")

rows = []
with pysam.VariantFile(vcf) as f:
    if label_field not in f.header.info:
        sys.exit(f"{sample}: INFO/{label_field} not in {vcf} header")
    for r in f:
        if r.chrom not in chroms or r.alts is None or len(r.alts) != 1:
            continue
        lab = r.info.get(label_field)
        if isinstance(lab, tuple):
            lab = lab[0] if len(lab) == 1 else None
        rows.append((r.chrom, r.pos, r.ref, r.alts[0], lab))
lab = pl.DataFrame(rows, schema={"chrom": pl.Utf8, "pos": pl.Int64, "ref": pl.Utf8, "alt": pl.Utf8, "new_label": pl.Utf8},
                   orient="row").unique(subset=key, keep="first")
bad = lab.filter(~pl.col("new_label").is_in(["positive", "negative"]))
if bad.height:
    sys.exit(f"{sample}: {bad.height} labeled sites with INFO/{label_field} not positive|negative, e.g. {bad.head(3).rows()}")

ex = ex.with_columns(pl.col("pos").cast(pl.Int64))
out = ex.join(lab, on=key, how="inner").drop("label").rename({"new_label": "label"}).select(cols)
missing = lab.join(ex.select(key), on=key, how="anti")
n_pos = out.filter(pl.col("label") == "positive").height
summary = (f"{sample}\t{mode}\tparquet_rows_total={n_ex_total}\tparquet_rows_on_chroms={ex.height}"
           f"\tlabeled_sites_on_chroms={lab.height}\tkept={out.height}\tpositive={n_pos}\tnegative={out.height - n_pos}"
           f"\tdropped_unlabeled={ex.height - out.height}\tlabeled_without_example={missing.height}")
print(summary)
open(f"{sample}.selection_summary.tsv", "w").write(summary + "\n")
if missing.height and not allow_missing:
    sys.exit(f"{sample}: {missing.height} labeled sites have no example row (make_examples did not cover them), "
             f"e.g. {missing.head(3).rows()}; rerun make_examples over these chromosomes or set allow_missing_sites=true")
if out.height == 0:
    sys.exit(f"{sample}: no rows left after selection")
out.write_parquet(f"{sample}.{mode}.selected.parquet")
PY
    >>>

    output {
        File selected_parquet = "~{sample}.~{chromosomes}.selected.parquet"
        File selection_summary = "~{sample}.selection_summary.tsv"
    }

    runtime {
        preemptible: preemptible
        docker: docker_image
        cpu: threads
        memory: memSizeGB + " GB"
        disks: "local-disk " + diskSizeGB + " HDD"
    }
}

# Scores a make_examples parquet with a trained model (`filter_nn run --input`) and writes FNN_SCORE into vcf.
# No BAM, reference or annotation files are needed: the features are already in the parquet.
# Every parquet row is scored; vcf records without a parquet row are written unchanged (no FNN_SCORE).
task run_inference_from_examples {
    input {
        File model
        # <model>.columns.json from train; filter_nn looks for it next to the model to check the feature columns
        File model_columns
        String model_type = "xgboost"
        Float threshold = 0.5

        File examples_parquet
        # VCF to annotate, e.g. the sample's label VCF (its INFO/<label_field> is only used for the log summary)
        File vcf
        String label_field = "type"

        String sample
        String output_suffix = "output_labeled.wg.filtered"

        String docker_image = "google/deepvariant:filter_nn"
        # xgboost predict on ~1-2k rows plus a cyvcf2 pass over a ~1k-record VCF; 8 GB leaves a wide margin
        Int threads = 2
        Int memSizeGB = 8
        Int diskSizeGB = 20
        Int preemptible = 3
    }

    command <<<
        set -o pipefail
        set -e
        set -u
        set -o xtrace

        # filter_nn reads <model>.columns.json from the model's own path, so put both side by side
        ln -s ~{model} model.json
        ln -s ~{model_columns} model.json.columns.json

        filter_nn run \
            --model model.json \
            --model-type ~{model_type} \
            --threshold ~{threshold} \
            --input ~{examples_parquet} \
            --vcf ~{vcf} \
            --label-field ~{label_field} \
            --output ~{sample}_~{output_suffix}.vcf.gz
    >>>

    output {
        File filtered_vcf = "~{sample}_~{output_suffix}.vcf.gz"
    }

    runtime {
        preemptible: preemptible
        docker: docker_image
        cpu: threads
        memory: memSizeGB + " GB"
        disks: "local-disk " + diskSizeGB + " HDD"
    }
}
