# Original scripts (historical record, not part of the pipeline)

These are the supplied scripts, byte for byte. Several contain paths specific to
the original computer or expect an earlier folder layout, so they are not
expected to run here. Use `scripts/` instead.

| Original script | Replaced by |
|---|---|
| 02_Essentiality/04_filter_deg_hits.py | essentiality/04_filter_deg_hits.py |
| 02_Essentiality/05_select_best_deg_hit.py | essentiality/05_select_best_deg_hit.py |
| 02_Essentiality/06_essentiality_summary.py | essentiality/06_summarize_essentiality.py |
| 03_Human_Homology/07_human_homology_summary.py | human_homology/07_screen_human_homology.py |
| 04_Integration/08_integrate_final_candidates.py | integration/08_integrate_final_candidates.py |
| 05_Supporting/analyze_core.py, extract_core.py | orthology/02_summarize_orthofinder.py |
| 05_Supporting/single_copy_core.py, create_core_dataset.py, annotation_summary.py, detailed_annotation.py | orthology/03_build_single_copy_core.py |
| 05_Supporting/summarize_human_hits.py, summarize_human_orthogroups.py | human_homology/07_screen_human_homology.py |
| 05_Supporting/create_excel.py, create_human_homology_excel.py | integration/09_export_excel.py |
