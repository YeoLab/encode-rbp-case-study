# Reproducibility audit

Audited on 2026-11-16 on branch `feature/reproducibility-audit`. This report covers the Python notebooks, checked-in results, draft figure, and manuscript. The repository's large ENCODE and RBP-ARK inputs are stored outside Git in `data/`.

## Findings and corrections

| Item | Verification and outcome |
| --- | --- |
| Candidate screen | Re-executed the screen calculations from notebook 00 using the cached public inputs. All 162 rows matched `results/screen_candidates.tsv`. |
| Differential splicing | Independently extracted the four PICALM events from the full cached rMATS rerun tables. They matched `results/panel_c_stats_rerun.tsv`: 150-nt exon ΔPSI +0.221 (K562) and +0.474 (HepG2); 24-nt exon −0.098 and −0.550. The four reported rMATS FDR fields are zero at output precision. |
| Splice-map event sets | Recomputed all six included, excluded, and background event lists from the full cached rMATS tables and liftover chain. Counts matched `results/rbp_maps_event_counts_rerun.tsv`, including HepG2 1,514, 913, and 2,267. |
| eCLIP traces | Fresh calculations from both the full and bundled lite K562 replicate-1 BAMs reproduced the checked-in PICALM peak locations and amplitudes. An older external cached map gave different K562 amplitudes. The workflow now invalidates bigWigs and maps when their recorded inputs change or are missing. |
| Optional window maps | Reran notebook 05 with pinned ENCODE rMATS accessions `ENCFF096LJD` and `ENCFF103PLX`. Corrected the background event totals to 9,521 (K562) and 9,012 (HepG2), regenerated both `results/window_map_*` tables, and added a Bonferroni P value across 13 bins and 12 comparisons. Independently recalculated all 12 Fisher tests from the saved counts. |
| Figure and manuscript | Redrew the figure from its saved inputs. Corrected the distance between the two exon centers from 11.6 to 12.2 kb in both figure renderers and regenerated the PNG and PDF. Updated the manuscript's embedded figure and clarified that knockdown RNA-seq profiles many eCLIP-profiled RBPs. The manuscript's PICALM ΔPSI values, event counts, and QKI log2 fold changes agree with the checked-in results and source tables. |

## Reproducibility checks

- Verified MD5 checksums for all 36 bundled lite-data files.
- Validated notebook format and Python syntax in all 14 notebooks; checked that generated workflow notebooks match their source cells.
- Checked Python module compilation, shell syntax, and `git diff --check`.
- Rendered and visually inspected all four manuscript pages after editing. The embedded image matches `figures/CS3_PICALM_QKI_draft.png` byte for byte.

## Scope limit

The complete approximately 45 GB download and end-to-end pipeline was not repeated. Verification used the cached full public inputs, fresh full and lite K562 replicate-1 map calculations, rerun candidate-screen calculations, and a complete rerun of the optional window-map notebook. A clean-machine run remains the final check for the entire workflow.
