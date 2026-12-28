# KIRC-MultiSurv
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25721817.svg)](https://doi.org/10.5281/zenodo.25721817)
**Version 1.0.0 | Research software**

Enock Kumi Ackaah — Department of Mathematics and Statistics, Georgia State University.

Companion software for the manuscript *A Transformer-Based Multimodal Framework for Survival Modeling in Clear Cell Renal Cell Carcinoma: Development, Robustness, and Statistical Reliability*.

KIRC-MultiSurv implements retrospective diagnosis-indexed progression-free interval (PFI) modeling in TCGA-KIRC using clinical predictors and transcriptomic representations. The original study used 529 patients and 159 events with patient-level 5 x 5 nested cross-validation. Implementations include clinical ridge Cox, genomic and multimodal elastic-net Cox, random survival forest, neural Cox, anchored and unanchored transformer Cox models, ablations, architectural and seed robustness, calibration, conditional uncertainty and exploratory interpretability.

## Computational reproducibility

Author-side staged reproduction was completed on Windows in R 4.6.0. All 19 audited internal stages (10A-17, 20, 21A-21F, including 10A-10E) passed the documented audits. All six manuscript tables passed 4,398 recorded checks. A final release-candidate validation passed 15/15 checks, including clean-process synthetic and dependency checks, saved-evidence integrity, and software source integrity. The historical audit inventoried 212 files; the staged release retained 54 unchanged R files and eight frozen aggregate reference CSVs. These audit checks overlap and are not independent hypothesis tests.

The release validator performs lightweight checks only: complete model reproduction and regenerated publication comparison remain NOT_RUN in that particular execution. The previously completed staged reproduction is separate evidence. Table 1 scientific equivalence includes documented wording/format differences; Table 4 has a documented CSV-column-order difference. See [Reproducibility](docs/REPRODUCIBILITY.md), [audit report](docs/AUDIT_REPORT.md), and [aggregate audit summaries](docs/validation/).

No full acquisition-to-publication replay from newly downloaded data, cross-platform reproduction, independent external validation, or clinical deployment validation has been established. This software is for research, not clinical decision-making.

## Repository layout

| Path | Contents |
|---|---|
| scripts/acquisition/ | TCGA data acquisition |
| scripts/preprocessing/ | Replicate resolution, endpoint QC, clinical features, partitions and genomic preprocessing |
| scripts/temporal_audit/ | Prediction-time and supplemental metadata audits |
| scripts/models/ | Baselines, transformer variants, ablations and robustness |
| scripts/evaluation/ | Calibration, uncertainty, interpretability and consolidation |
| scripts/publication/ | Six manuscript tables and historical consolidation |
| scripts/external_feasibility/ | Optional external-cohort feasibility and compatibility checks, not external validation |
| scripts/historical/ | Superseded scripts; dispatcher safeguards remain in effect |
| config/ | Dependencies, stage registry, source provenance, reference hashes and release inventory |
| reference_results/ | Eight frozen aggregate manuscript reference CSVs |
| tests/ and examples/ | Input checks, syntax and synthetic examples |
| docs/ | Installation, reproducibility, release documentation and aggregate audit evidence |

## Quick start

Run from the extracted package root using an appropriate R environment. Inspect the dependency inventory first. The dependency installer may access the network and change the local package library.

```sh
Rscript scripts/tools/install_dependencies.R
Rscript scripts/tools/validate_release.R
Rscript examples/inspect_reference_results.R
Rscript scripts/run_pipeline.R --profile internal
```

The dispatcher is plan-only unless you explicitly pass --execute and a separate analysis root. The internal profile needs the original study's authorized, partitioned and preprocessed inputs. Use a separate working copy and do not overwrite the sole original study. For example, to plan one stage:

```sh
Rscript scripts/run_pipeline.R --stage 10A
```

After reviewing inputs and the intended outputs, an authorized user may execute a single stage:

```sh
Rscript scripts/run_pipeline.R --stage 10A --root "PATH/TO/ANALYSIS_COPY" --execute
```

The full profile can involve data acquisition and requires the additional safeguards documented in [Reproducibility](docs/REPRODUCIBILITY.md). A newly downloaded dataset is not necessarily identical to the original frozen inputs.

## Data access, license and citation

Individual-level datasets, trained model weights, patient-level predictions, private audit files and original workstation archives are intentionally not packaged. Obtain study data from authorized sources under their applicable access and redistribution terms. Reference tables are aggregate scientific results and are not a substitute for individual-level input data.

The MIT License in LICENSE applies to the author's software code that the author owns or has permission to license. It does not extend to third-party datasets, dependencies, third-party assets or their separate terms. See [license](LICENSE) and [citation metadata](CITATION.cff). No DOI or public repository URL is asserted until actually assigned.


## Public-package verification

A clean-copy smoke test passed all six applicable tests without private study inputs.
The study-input check, full model replay and publication regeneration were NOT_RUN in that particular smoke test.
Both automated identifier findings were reviewed and confirmed as dummy placeholders.
