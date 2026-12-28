# Reproducibility protocol

## Scope and evidence

The author's staged replay used frozen original TCGA-KIRC study inputs and the same study design (529 patients, 159 events, patient-level 5 x 5 nested CV). It covered stage 10A-10E, 11-17, 20 and 21A-21F. Stages 01-09A3 (acquisition, preprocessing and temporal audits) were not included in that staged replay verification. Optional external feasibility stages and archived stages were excluded. A full, fresh acquisition-to-publication execution was not established.

| Manuscript table | Audited checks passed |
|---|---:|
| 1. Cohort characteristics | 22/22 |
| 2. Model comparisons | 614/614 |
| 3. Ablation studies | 1025/1025 |
| 4. Sensitivity and robustness | 766/766 |
| 5. Statistical uncertainty | 929/929 |
| 6. Calibration and predictive reliability | 1042/1042 |
| Total | 4398/4398 |

Recorded checks can overlap; the total is not a count of independent statistical tests. Numeric comparisons used an absolute tolerance of 1e-8 where specified by the audits. Table 1 had a failed exact LaTeX text check followed by a documented 22-check scientific-content equivalence review. Tables 2-4 had normalized LaTeX content matches, not exact text identity; Table 4 also had a documented column ordering difference. Table 5 and both Table 6 LaTeX documents matched in text, not necessarily at the byte level.

Script 20's reference consolidation was reconstructed from frozen original inputs. Table 5 reconstructs conditional percentile intervals from saved bootstrap draws, rather than resampling or fitting anew; Table 6 reconciles already reproduced calibration and uncertainty outputs. Bootstrap intervals condition on the fitted models, fixed outer folds, preprocessing/tuning and training censoring estimates; no seed independence, repeated model fitting uncertainty, multiplicity adjustment, or external validation is implied. ICI was a descriptive diagnostic without a bootstrap interval.

See the aggregate evidence in validation/. Private patient-level outputs and full audit records are not distributed.

## Verify included code and references

config/script_manifest.csv records original and portable SHA-256 fingerprints and stage status. config/source_reconciliation.csv records source-selection provenance. config/reference_manifest.csv protects the eight aggregate reference CSVs. config/release_file_manifest.csv inventories the candidate files other than itself. Use the lightweight validator before execution. Review dataset access permissions and the environment before acquiring data.

## Plan first, execute carefully

Run from the package root. Use the dispatcher --help to review the available profiles (upstream, preprocessing, temporal, modeling, evaluation, tables, internal, full). Without --execute it only displays a plan.

```sh
Rscript scripts/run_pipeline.R --profile internal
Rscript scripts/run_pipeline.R --profile tables
Rscript scripts/run_pipeline.R --stage 10A
```

Use a separate analysis directory, never the original sole study copy. The internal profile assumes existing study inputs and partitions. Stage-level execution allows expensive steps to be verified one by one and avoids accidentally overwriting the original outputs.

```sh
Rscript scripts/run_pipeline.R --stage 10A --root "PATH/TO/ANALYSIS_COPY" --execute
```

Before any model stage, the launcher checks the study inputs. Study runs may take hours. Inspect the per-stage logs and compare regenerated outputs with the aggregate references. Use scripts/tools/compare_reference_tables.R only after reviewing its expected arguments and input files. Preserve the original outputs separately and do not count pre-existing files as reruns.

The full profile has an additional --allow-full-replay gate. Network/acquisition stages require --allow-network, and external feasibility requires --allow-optional. Do not bypass the safeguards. Current GDC data may differ from frozen inputs. The optional external feasibility scripts are not evidence of independent external validation. Deprecated and byte-pinned archival stages are guarded by the launcher.

## Exposure and limitations

The package excludes individual-level data, predictions, checkpoints, raw private audit records and access credentials. Authorized investigators must independently obtain appropriate data and verify frozen input compatibility. The software is retrospective research software, not a clinical decision tool or a clinically validated product. Cross-platform and independently acquired full-cohort replay remain unestablished.

