# Author-side computational reproducibility audit

On December 28, 2026, the author completed a staged replay of the internal computational analyses and the six manuscript tables. The final release-candidate validation recorded 15/15 passing checks. It verified the prior staged audits separately from the lightweight validator, which ran in a clean Rscript process. The latter did not rerun all fitted models or regenerate publication tables.

Evidence totals: 19/19 verified stages; 6/6 manuscript tables; 4,398/4,398 manuscript checks under the reviewed Table 1 equivalence criterion; 212 private evidence files inventoried and checked; 54/54 R files unchanged in the registry finalization audit; 44 recorded portable source fingerprints; 8/8 frozen aggregate references verified.

The private source-verification history (RC1/RC2) includes original R source selection, source reconciliation, syntax repairs, and the correction of a temporary interactive stage-selection helper, not a change to dispatcher model selection. Source selection is recorded in config/source_reconciliation.csv. The final stage-status update changed metadata, not scientific calculation code.

Aggregate evidence is available in validation/. For exact comparison conventions, known discrepancies, and scientific limitations see REPRODUCIBILITY.md. External validation was not performed, and a new-data end-to-end replay and cross-platform reproduction have not been established.

