# Changelog

## Unreleased

- Added a reproducibility audit report covering the notebooks, saved results, figure, and manuscript.
- Corrected the draft figure's distance between the two PICALM exon centers to 12.2 kb and updated both figure renderers.
- Updated the manuscript's embedded figure to the regenerated version and clarified that knockdown RNA-seq profiles many, rather than every, eCLIP-profiled RBP.
- Regenerated the optional window-map counts from pinned ENCODE rMATS accessions, correcting the K562 and HepG2 background totals to 9,521 and 9,012. Added accession provenance and a Bonferroni-adjusted P value for selecting the strongest of 13 bins across 12 comparisons.
- Made splice-map and eCLIP bigWig reuse depend on recorded inputs and strand direction, so stale cached files are regenerated.
- Corrected the README descriptions of figure panels, the draft figure's rMATS source and the annotation used in the candidate screen.
- Made the full notebook runner work on systems without `caffeinate`.
