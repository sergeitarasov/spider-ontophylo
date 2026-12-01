# Install the development package in this project's library, then check its API.
# No global R packages are changed. Run in a fresh R session.
if (!file.exists("ontophylo.Rproj")) setwd("ontophylo")
dir.create(".Rlibrary", showWarnings = FALSE)
.libPaths(c(normalizePath(".Rlibrary"), .libPaths()))
dir.create("results/environment", recursive = TRUE, showWarnings = FALSE)

# Default: the sibling GitHub/ontophylo checkout. Override when needed with
# Sys.setenv(ONTOPHYLO_SOURCE = "/path/to/ontophylo") before running this script.
package_source <- Sys.getenv("ONTOPHYLO_SOURCE", unset = "../../ontophylo")
package_repository <- "https://github.com/sergeitarasov/ontophylo.git"
package_branch <- "devel"
# Verified against the remote devel head on 1 December 2026.
package_commit <- "d1e6e05108cc243f0b8d317edc2fc2328fcde9f9"
required_exports <- c("fit_models", "paramo_stm", "read_stm", "branch_rates")
if ("ontophylo" %in% loadedNamespaces()) {
  stop("Restart R before setup so an already loaded OntoPhylo cannot mask the local installation.")
}
if (!file.exists(file.path(package_source, "DESCRIPTION"))) {
  stop("Set ONTOPHYLO_SOURCE to an OntoPhylo development checkout containing fit_models and paramo_stm.")
}
package_source <- normalizePath(package_source)
checkout_commit <- system2("git", c("-C", shQuote(package_source), "rev-parse", "HEAD"), stdout = TRUE)
checkout_changes <- system2("git", c("-C", shQuote(package_source), "status", "--porcelain"), stdout = TRUE)
stopifnot(identical(checkout_commit, package_commit), length(checkout_changes) == 0)
description <- read.dcf(file.path(package_source, "DESCRIPTION"))
stopifnot(description[1, "Package"] == "ontophylo")
imports <- strsplit(description[1, "Imports"], ",")[[1]]
imports <- trimws(gsub("\\s*\\(.*\\)", "", imports))
missing_packages <- character()
for (package in imports) {
  if (!requireNamespace(package, quietly = TRUE)) missing_packages <- c(missing_packages, package)
}
if (length(missing_packages)) {
  stop("Install these dependencies before setup: ", paste(missing_packages, collapse = ", "))
}

# Retain a content fingerprint even when the checkout has uncommitted changes.
source_files <- c("DESCRIPTION", "NAMESPACE", list.files(file.path(package_source, "R"),
                                                       pattern = "[.]R$", full.names = FALSE))
source_files[-c(1, 2)] <- file.path("R", source_files[-c(1, 2)])
source_manifest <- data.frame(file = source_files, sha256 = NA_character_)
for (i in seq_along(source_files)) {
  source_manifest$sha256[i] <- digest::digest(file = file.path(package_source, source_files[i]), algo = "sha256")
}
install_status <- system2(file.path(R.home("bin"), "R"),
  c("CMD", "INSTALL", "--library=.Rlibrary", shQuote(package_source)))
if (install_status != 0L) stop("OntoPhylo installation failed; see installation output above.")
stopifnot(dir.exists(".Rlibrary/ontophylo"))
library(ontophylo, lib.loc = ".Rlibrary")
stopifnot(all(required_exports %in% getNamespaceExports("ontophylo")))
for (i in seq_along(source_files)) {
  stopifnot(source_manifest$sha256[i] == digest::digest(
    file = file.path(package_source, source_files[i]), algo = "sha256"))
}
write.csv(source_manifest, "results/environment/ontophylo-source-files.csv", row.names = FALSE)
writeLines(c(paste("Repository:", package_repository), paste("Branch:", package_branch),
             paste("Commit:", package_commit), "Remote branch verified: 2026-12-01"),
           "results/environment/ontophylo-source.txt")
packages <- unique(c("ontophylo", imports, "systemfonts"))
versions <- data.frame(package = packages, version = NA_character_)
for (i in seq_along(packages)) versions$version[i] <- as.character(packageVersion(packages[i]))
write.csv(versions, "results/environment/package-versions.csv", row.names = FALSE)
writeLines(capture.output(sessionInfo()), "results/environment/session-info.txt")
cat("Project-local OntoPhylo installed and required functions verified.\n")
