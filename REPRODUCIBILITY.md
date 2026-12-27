# Reproducibility checks

The evidence-scoring audit was rerun on Python 3.12.16 with the pinned dependencies. All 19 numerical CSV/JSON outputs matched the archived calculation after filename and explanatory-label updates. A separate independent verification script checks the strict bulk intersection, six primary scores and ranks, severity multiplicity, progression FDR tallies, 26-candidate coverage, historical simulation reproduction, rank mass and 72-scheme grid.

Gene-level archived inputs were preserved byte for byte; historical field names and identifiers were retained where required for provenance. Raw expression matrices, individual sample metadata and per-sample module scores are not redistributed. Earlier scripts require the specified external and intermediate data; the limited repository is not a claim of full raw-to-final reconstruction.

See the README for execution commands, scope and licensing.
