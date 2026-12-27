# IgAN Integrative Genomics

Reproducibility materials for **Integrative renal transcriptomic and genetic prioritization of candidate genes in IgA nephropathy**.

Author: Khaled GHEDJATI

## Scope

This repository contains analysis code and derived gene-level or aggregate results. It reproduces the final descriptive evidence-scoring and sensitivity analyses from archived statistical model results. It does **not** claim end-to-end raw-to-final reconstruction, discovery of new causal genes, clinical prediction, or disease-specific de novo colocalization.

Raw patient-level expression, sample-level metadata, individual module scores, and manuscript files are excluded. Original data are obtained from their respective public archives under their own terms.

## Organization

| Directory | Contents |
| --- | --- |
| `discovery_audit/` | Retrospective methodology amendment and discovery audit code, with provenance |
| `external_cohort_analysis/` | Supplemental cohort analysis and QA code, protocols and provenance |
| `evidence_scoring/` | Archived aggregate inputs, executable scoring and sensitivity analysis, independent verification, generated results and figures |
| `figure_generation/` | Source for integrated manuscript figures |

## Run the reproducible evidence-scoring audit

Tested with Python 3.12.16 and pinned package versions. From the repository root:

```sh
python -m pip install -r requirements.txt
cd evidence_scoring
python recalculate.py
python plot_bulk.py
python verify.py
```

The workflow reruns the six-candidate evidence scores and ranks, 26-candidate audit, sensitivity analyses, progression statistics, severity comparisons, strict bulk intersection and related figures from archived model-result tables. The progression metadata check uses group counts (8 progressors, 9 non-progressors); the private original audit additionally checked uniqueness of sample IDs. No scoring calculation was altered. Frozen input files retain their original contents (including historical field names and identifiers) to preserve analytical provenance.

The discovery, external cohort and integrated figure scripts are supplied for method review but are **not standalone runnable** in this limited package: they require source datasets and/or intermediate files from the complete research archive. Refer to the corresponding protocols and public-source registers. No license or permission for third-party data is implied.

## Public data sources

- [GSE141295](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141295)
- [GSE175759](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE175759)
- [GSE210098](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE210098)
- [GSE127136](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE127136)
- [GSE286911](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE286911)
- [GSE116626](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE116626)
- [GSE93798](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE93798)

The discovery and external cohort source registers identify the original publications, genetic and QTL sources, and phenotype limitations. A public accession alone is not a blanket license to redistribute source datasets.

## Transparency

ChatGPT assisted workflow design, code drafting/debugging and statistical checks. The author is responsible for review of the code and scientific interpretation. The original software is available under the [MIT License](LICENSE). This license covers the original code and its software documentation only; it does not relicense third-party source datasets, or apply automatically to archived or derived research tables or research figures. Consult the original sources for their respective terms.

## Citation

Khaled GHEDJATI. *IgAN Integrative Genomics: Reproducibility materials*. GitHub repository, 2026. https://github.com/ghedjatikhaled-hue/IgAN-Integrative-Genomics. The accompanying research article is not represented as published here.
