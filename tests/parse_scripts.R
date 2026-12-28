# Run from package root, no patient data required.
paths <- list.files("scripts", pattern="\\.R$", recursive=TRUE, full.names=TRUE)
stopifnot(length(paths)>0)
for (p in paths) { parse(file=p); cat("PARSE OK:",p,"\n") }
cat("R syntax check complete:",length(paths),"files.\n")
