version 1.0

# Scores one sample's make_examples parquet with a trained filter_nn model (`filter_nn run --input`), without the BAM.
# Single-sample version of DeepSomaticFilterNN_run_inference_from_examples_workflow.wdl, for running from a Terra
# data table (one row per sample, e.g. this.sample_id / this.examples_parquet / this.vcf).
#
# FNN_SCORE is computed only from the parquet; the VCF just decides which records are written and what else they carry
# (a PASS call set keeps its INFO/FORMAT annotations, a label VCF keeps its labels). Records with no parquet row
# (e.g. chrX/Y when make_examples used an autosome BED) keep their FILTER and get no FNN_SCORE.

import "../tasks/DeepSomaticFilterNN_task.wdl" as filter_nn

workflow DeepSomaticFilterNN_run_inference_from_examples_single_sample {
    input {
        String sample
        File examples_parquet
        # VCF to annotate with FNN_SCORE, e.g. the PASS call set or the label VCF
        File vcf

        File model
        File model_columns
        String model_type = "xgboost"
        # sets FILTER=FILTER_NN below this score; FNN_SCORE itself is unaffected
        Float threshold = 0.5

        # only used for filter_nn's log summary; a VCF without this INFO field still runs
        String label_field = "type"
        String output_suffix = "output_labeled.wg.filtered"
        Int preemptible = 3
    }

    call filter_nn.run_inference_from_examples as run_inference {
        input:
            model = model,
            model_columns = model_columns,
            model_type = model_type,
            threshold = threshold,
            examples_parquet = examples_parquet,
            vcf = vcf,
            label_field = label_field,
            sample = sample,
            output_suffix = output_suffix,
            preemptible = preemptible
    }

    output {
        File filtered_vcf = run_inference.filtered_vcf
    }
}
