dir.create("software/Rlib", recursive = TRUE, showWarnings = FALSE)
dependency_library <- "/projappl/project_2004996/hymenoptera-node-pattern-bias/Rlib"
.libPaths(c(normalizePath("software/Rlib"), dependency_library, .libPaths()))
description <- read.dcf("software/ontophylo/DESCRIPTION")
imports <- trimws(gsub("\\s*\\(.*\\)", "", strsplit(description[1, "Imports"], ",")[[1]]))
for (package in imports) {
  if (!requireNamespace(package, quietly = TRUE)) stop("Missing Roihu dependency: ", package)
}
# install.packages uses this process's library paths for the source installation.
install.packages("software/ontophylo", repos = NULL, type = "source", lib = "software/Rlib")
source("analyses/reconstruction/runtime.R")
stopifnot(normalizePath(find.package("ontophylo")) == normalizePath("software/Rlib/ontophylo"))
dir.create("results/environment", recursive = TRUE, showWarnings = FALSE)
packages <- unique(c("ontophylo", imports))
versions <- data.frame(package = packages, version = NA_character_, path = NA_character_)
for (i in seq_along(packages)) {
  versions$version[i] <- as.character(packageVersion(packages[i]))
  versions$path[i] <- find.package(packages[i])
}
write.csv(versions, "results/environment/roihu-package-versions.csv", row.names = FALSE)
writeLines(capture.output(sessionInfo()), "results/environment/roihu-session-info.txt")
tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
x <- c(a = "0", b = "0", c = "1", d = "1")
fitted <- ontophylo::fit_models(tree, x, models = c("ER", "SYM", "ARD"),
  root_p = "maddfitz", criterion = "AICc", nstarts = 0L, on_error = "stop")
mapped <- ontophylo::paramo_stm(fitted, n_stm = 3L, seed = 27L,
  store = "both", on_error = "stop")
stopifnot(all(fitted$status$status == "ok"), all(mapped$status$n_maps == 3L))
writeLines("Installation and synthetic ER/SYM/ARD fitting and mapping passed.",
           "results/environment/roihu-install-check.txt")
