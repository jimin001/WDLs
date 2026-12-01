version 1.0

# Trains a filter_nn model from existing make_examples parquets, without the BAMs.
# Make the parquets once with DeepSomaticFilterNN_make_examples_train_workflow.wdl over all autosomes, on label VCFs
# that still contain every site (e.g. _germrelabel); then each label version / chromosome split / sample hold-out
# is a cheap run of this workflow:
#   select_examples (per sample): relabel from label_vcfs, drop sites absent from them (e.g. Tier B), keep `chromosomes`
#   train: filter_nn train on the selected rows
# Held-out samples are simply left out of the arrays. Score them with DeepSomaticFilterNN_run_inference_from_examples_workflow.wdl.

import "../tasks/DeepSomaticFilterNN_task.wdl" as filter_nn

workflow DeepSomaticFilterNN_train_from_examples {
    input {
        # one entry per training sample; all three arrays must be in the same sample order
        Array[String] samples
        # make_examples parquets covering at least `chromosomes`
        Array[File] examples_parquets
        # label VCFs whose INFO/<label_field> (positive | negative) is used for training, e.g. _germrelabel_illfix2
        Array[File] label_vcfs

        # odd_autosomes | even_autosomes | all_autosomes
        String chromosomes = "odd_autosomes"
        String label_field = "type"
        Boolean allow_missing_sites = false

        # model is written as <model_prefix>.json (+ .columns.json, .importances.tsv)
        String model_prefix = "xgboost_somatic_filter"
        String model_type = "xgboost"

        # train: 6 s / 0.24 GB peak on 5 samples; 8 GB is kept for headroom
        Int train_threads = 4
        Int train_memSizeGB = 8
        Int preemptible = 3
    }

    scatter (i in range(length(samples))) {
        call filter_nn.select_examples as select_examples {
            input:
                examples_parquet = examples_parquets[i],
                label_vcf = label_vcfs[i],
                sample = samples[i],
                chromosomes = chromosomes,
                label_field = label_field,
                allow_missing_sites = allow_missing_sites,
                preemptible = preemptible
        }
    }

    call filter_nn.train as train {
        input:
            train_parquet = select_examples.selected_parquet,
            output_prefix = model_prefix,
            model_type = model_type,
            threads = train_threads,
            memSizeGB = train_memSizeGB,
            preemptible = preemptible
    }

    output {
        Array[File] selected_parquets = select_examples.selected_parquet
        Array[File] selection_summaries = select_examples.selection_summary
        File model = train.model
        File model_columns = train.model_columns
        File model_importances = train.model_importances
    }
}
