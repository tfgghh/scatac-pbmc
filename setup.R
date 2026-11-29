# Install only packages used by this repository.
options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 1800)
if (getRversion() < "4.5.0" || getRversion() >= "4.6.0") {
  stop("Use R 4.5.x with Bioconductor 3.22 for this environment.")
}
dir.create(".r-library", showWarnings = FALSE)
project_library <- normalizePath(".r-library", winslash = "/")
existing_libraries <- .libPaths()
.libPaths(c(project_library, existing_libraries))
# Preserve both local and user libraries for source-package installation subprocesses.
Sys.setenv(R_LIBS_USER = paste(.libPaths(), collapse = .Platform$path.sep))
cran <- c("BiocManager", "Seurat")
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
bioc <- c("EnsDb.Hsapiens.v75", "GenomicRanges", "GenomeInfoDb", "BSgenome.Hsapiens.UCSC.hg19", "JASPAR2020", "TFBSTools")
required <- c(cran, bioc)
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) BiocManager::install(missing, version = "3.22", ask = FALSE, update = FALSE)
required <- c(cran, bioc)
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing packages: ", paste(missing, collapse = ", "))
message("Dependencies are ready.")
