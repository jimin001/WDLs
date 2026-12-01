version 1.0

# Scores make_examples parquets with a trained filter_nn model (`filter_nn run --input`), without the BAMs.
# Every parquet row is scored and FNN_SCORE is written into that sample's VCF. Pair with
# DeepSomaticFilterNN_train_from_examples_workflow.wdl; use the same parquets that make_examples wrote.

import "../tasks/DeepSomaticFilterNN_task.wdl" as filter_nn

workflow DeepSomaticFilterNN_run_inference_from_examples {
    input {
        File model
        File model_columns
        String model_type = "xgboost"
        Float threshold = 0.5

        # one entry per scored sample; all three arrays must be in the same sample order
        Array[String] samples
        Array[File] examples_parquets
        # VCFs to annotate with FNN_SCORE, e.g. the samples' label VCFs
        Array[File] vcfs

        String label_field = "type"
        String output_suffix = "output_labeled.wg.filtered"
        Int preemptible = 3
    }

    scatter (i in range(length(samples))) {
        call filter_nn.run_inference_from_examples as run_inference {
            input:
                model = model,
                model_columns = model_columns,
                model_type = model_type,
                threshold = threshold,
                examples_parquet = examples_parquets[i],
                vcf = vcfs[i],
                label_field = label_field,
                sample = samples[i],
                output_suffix = output_suffix,
                preemptible = preemptible
        }
    }

    output {
        Array[File] filtered_vcfs = run_inference.filtered_vcf
    }
}
