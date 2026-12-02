# Reassign the three flagged characters without refitting or remapping anything.
source("analyses/reconstruction/runtime.R")
arguments <- commandArgs(trailingOnly = TRUE)
stopifnot(length(arguments) == 1L)
dataset <- arguments[1]
stopifnot(dataset %in% c("savimatrix", "silva_moreira"))
reviews <- read.csv("data/metadata/group_review.csv", stringsAsFactors = FALSE)
reviews <- reviews[reviews$dataset == dataset, ]
if (!nrow(reviews)) {
  cat(dataset, ": no flagged group reassignments.\n")
  quit(save = "no", status = 0)
}
root <- file.path("results/reconstruction", dataset)
outdir <- file.path("results/reconstruction", paste0(dataset, "_group_sensitivity"))
inputs <- readRDS(file.path(root, "inputs.rds"))
retained <- read.csv(file.path(root, "retained-characters.csv"), stringsAsFactors = FALSE)
rates <- readRDS(file.path(root, "group_branch_rates.rds"))
metadata <- readRDS(file.path(root, "group-rate-metadata.rds"))
stopifnot(metadata$input_sha256 == digest::digest(file = file.path(root, "inputs.rds"), algo = "sha256"),
          metadata$group_rates_sha256 == digest::digest(file = file.path(root, "group_branch_rates.rds"), algo = "sha256"),
          metadata$retained_character_sha256 == digest::digest(file = file.path(root, "retained-characters.csv"), algo = "sha256"))
whole_before <- rates[[1]] * 0
for (group in names(rates)) whole_before <- whole_before + rates[[group]]
changes <- data.frame()
for (i in seq_len(nrow(reviews))) {
  id <- reviews$character_id[i]
  old_group <- reviews$source_group[i]
  new_group <- reviews$suggested_group[i]
  stopifnot(old_group %in% names(rates), new_group %in% names(rates))
  original_row <- match(id, inputs$characters$character_id)
  stopifnot(!is.na(original_row), inputs$characters$group[original_row] == old_group)
  inputs$characters$group[original_row] <- new_group
  status <- "not_retained_no_rate_change"
  if (id %in% retained$character_id) {
    mapped <- readRDS(file.path(root, "maps", id, "mapped.rds"))
    counts <- ontophylo::read_stm(mapped, characters = id, type = "branch_counts")[[id]]
    key <- paste(inputs$tree$edge[, 1], inputs$tree$edge[, 2], sep = "_")
    mapped_key <- paste(mapped$tree$edge[, 1], mapped$tree$edge[, 2], sep = "_")
    order <- match(key, mapped_key)
    stopifnot(!anyNA(order), identical(colnames(counts), colnames(rates[[old_group]])))
    contribution <- counts[order, , drop = FALSE] / inputs$tree$edge.length
    rates[[old_group]] <- rates[[old_group]] - contribution
    rates[[new_group]] <- rates[[new_group]] + contribution
    # Subtraction of an exactly included contribution can leave floating error.
    stopifnot(min(rates[[old_group]]) > -1e-10)
    rates[[old_group]][rates[[old_group]] < 0] <- 0
    retained$group[retained$character_id == id] <- new_group
    status <- "reassigned_same_maps"
  }
  changes <- rbind(changes, data.frame(character_id = id, source_group = old_group,
                                      sensitivity_group = new_group, status = status))
}
whole_after <- rates[[1]] * 0
for (group in names(rates)) whole_after <- whole_after + rates[[group]]
stopifnot(max(abs(whole_before - whole_after)) < 1e-9)
for (group in names(rates)) stopifnot(any(retained$group == group))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
inputs$settings$primary_groups <- "sensitivity_three_suggested_reassignments"
saveRDS(inputs, file.path(outdir, "inputs.rds"))
saveRDS(rates, file.path(outdir, "group_branch_rates.rds"))
write.csv(retained, file.path(outdir, "retained-characters.csv"), row.names = FALSE)
write.csv(changes, file.path(outdir, "group-reassignments.csv"), row.names = FALSE)
metadata$settings <- inputs$settings
metadata$input_sha256 <- digest::digest(file = file.path(outdir, "inputs.rds"), algo = "sha256")
metadata$group_rates_sha256 <- digest::digest(file = file.path(outdir, "group_branch_rates.rds"), algo = "sha256")
metadata$retained_character_sha256 <- digest::digest(file = file.path(outdir, "retained-characters.csv"), algo = "sha256")
metadata$group_counts <- NULL
metadata$group_reassignments <- changes
metadata$whole_phenome_max_difference <- max(abs(whole_before - whole_after))
saveRDS(metadata, file.path(outdir, "group-rate-metadata.rds"))
status <- system2(file.path(R.home("bin"), "Rscript"),
  c("--vanilla", "analyses/reconstruction/04_summarize.R", dataset, outdir))
if (status != 0L) stop("Group sensitivity summarization failed.")
cat("Group sensitivity complete; the whole-phenome rates are unchanged.\n")
