# Run from package root. Read-only inspection of frozen aggregate results.
tab <- read.csv("reference_results/Table02_Comparative_Model_Performance.csv")
print(tab[c("label","stage","harrell_C","IBS_0_to_5yr")],row.names=FALSE)
cat("These are previously generated aggregate results, not a new model evaluation.\n")
