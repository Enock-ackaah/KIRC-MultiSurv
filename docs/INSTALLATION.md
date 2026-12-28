# Installation

The author's verified environment was Windows with R 4.6.0. Other operating systems and clean dependency resolution on another machine have not been independently established. Review config/dependencies.csv for required, optional and setup-only packages. The installer can modify your R package library and may need internet access. Native torch must be available for the torch synthetic tests.

From the package root, optionally install dependencies:

```sh
Rscript scripts/tools/install_dependencies.R
```

Run lightweight validation:

```sh
Rscript scripts/tools/validate_release.R
```

Validation checks syntax, dependencies, native torch, the synthetic Efron loss/gradient and Cox baseline, and frozen aggregate references. Without an authorized analysis copy, the study-input check is NOT_RUN. Complete model fitting and publication comparison are always NOT_RUN in this lightweight validator. Validation reports are created locally under validation_results/ and should not be published blindly.

Inspect the included reference summaries and a plan:

```sh
Rscript examples/inspect_reference_results.R
Rscript scripts/run_pipeline.R --help
Rscript scripts/run_pipeline.R --profile internal
```

For authorized study reproduction, use a separate analysis root with data/ and results/. In RStudio, specify TCGA_KIRC_PROJECT_ROOT for the study-input check, set the working directory to the package root and source scripts/tools/validate_release.R. Do not supply credentials in committed files. See REPRODUCIBILITY.md.

