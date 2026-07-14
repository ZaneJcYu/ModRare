# ModRare 0.1.0

* Initial release.
* Beta-distribution-based enrichment protocol for classifying probabilistic
  modification data (`build_enrichment_protocol()`, `apply_enrichment_protocol()`).
* Adaptive beta-mean cutoff estimation via subsampling (`sample_beta()`, `beta_cutoff()`).
* Automatic enrichment-order inference (`infer_enrich_list_until_comparable()`).
* Bimodal and FPR-based thresholding (`find_bimodal_threshold()`, `run_pipeline()`).
* Diagnostic visualization (`plot_threshold_diagnostic()`).
* modkit per-read TSV reader (`read_tsv()`).
