# Prepare only the accepted delivery. No historical audit objects are needed.
if (!file.exists("ontophylo.Rproj")) setwd("ontophylo")
library(ape)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("results/input-checks", recursive = TRUE, showWarnings = FALSE)

matrix_files <- c(silva_moreira = "data/raw/Silva_Moreira_Phenotypic Matrixedited2_trimmed.txt.nex",
                  savimatrix = "data/raw/savimatrix_renamed_trimmed.nex")
tree_files <- c(silva_moreira = "data/raw/SilvaMoreira_trimmed_tree.tre",
                savimatrix = "data/raw/savimatrix_trimmed_tree.tre")
output_files <- c(silva_moreira = "data/processed/silva_moreira.rds",
                  savimatrix = "data/processed/savimatrix.rds")
input_files <- c(unname(matrix_files), unname(tree_files),
                 "data/raw/Character_groups.txt", "data/metadata/group_review.csv")
input_manifest <- data.frame(file = input_files, sha256 = NA_character_)
for (i in seq_along(input_files)) {
  input_manifest$sha256[i] <- digest::digest(file = input_files[i], algo = "sha256")
}

# Import character cells only; ignore the legacy embedded Savimatrix tree.
silva <- do.call(rbind, read.nexus.data(matrix_files["silva_moreira"]))
savi <- do.call(rbind, read.nexus.data(matrix_files["savimatrix"]))
silva[] <- toupper(silva)
savi[] <- toupper(savi)
colnames(silva) <- sprintf("CH%03d", seq_len(ncol(silva)))
colnames(savi) <- sprintf("CH%03d", seq_len(ncol(savi)))
matrices <- list(silva_moreira = silva, savimatrix = savi)
trees <- list(silva_moreira = read.tree(tree_files["silva_moreira"]),
              savimatrix = read.tree(tree_files["savimatrix"]))

# Transcribe supplied ranges, correcting spelling of group names only.
group_names <- c("Maple palp" = "male_palp", "Male palp" = "male_palp",
  "Female genitalia" = "female_genitalia", "Famale ganitalia" = "female_genitalia",
  "Prosoma" = "prosoma", "Famle palp" = "female_palp", "Legs" = "legs",
  "Abdomen" = "abdomen", "Behaviour" = "behaviour")
group_lines <- readLines("data/raw/Character_groups.txt", warn = FALSE)
groups <- data.frame()
dataset <- NA_character_
for (line in trimws(group_lines)) {
  if (!nzchar(line)) next
  if (line == "Silva_Moreira matrix") { dataset <- "silva_moreira"; next }
  if (line == "DataS1 matrix") { dataset <- "savimatrix"; next }
  stopifnot(!is.na(dataset), grepl(":", line))
  source_group <- trimws(sub(":.*$", "", line))
  group <- unname(group_names[source_group])
  stopifnot(!is.na(group))
  ranges <- trimws(sub("^[^:]*:", "", line))
  ranges <- gsub("\u2013", "-", ranges, fixed = TRUE)
  for (one_range in strsplit(ranges, " and ", fixed = TRUE)[[1]]) {
    limits <- as.integer(trimws(strsplit(one_range, "-", fixed = TRUE)[[1]]))
    stopifnot(length(limits) == 2, !anyNA(limits), limits[2] >= limits[1])
    ids <- seq(limits[1], limits[2])
    groups <- rbind(groups, data.frame(dataset = dataset, original_number = ids,
      character_id = sprintf("CH%03d", ids), source_group = group, group = group,
      group_review = "supplied", suggested_group = ""))
  }
}
reviews <- read.csv("data/metadata/group_review.csv", stringsAsFactors = FALSE)
stopifnot(all(reviews$decision %in% c("pending", "approved", "rejected")),
          !anyDuplicated(paste(reviews$dataset, reviews$character_id)))
for (i in seq_len(nrow(reviews))) {
  row <- which(groups$dataset == reviews$dataset[i] & groups$character_id == reviews$character_id[i])
  stopifnot(length(row) == 1, groups$source_group[row] == reviews$source_group[i],
            reviews$suggested_group[i] %in% unname(group_names))
  groups$group_review[row] <- reviews$decision[i]
  groups$suggested_group[row] <- reviews$suggested_group[i]
  if (reviews$decision[i] == "approved") groups$group[row] <- reviews$suggested_group[i]
}

# Keep available descriptions and state labels in the prepared objects.
description_lines <- readLines(matrix_files["savimatrix"], warn = FALSE)
description_lines <- grep("^\\s*[0-9]+ +'.*' */", description_lines, value = TRUE)
descriptions <- data.frame()
for (line in description_lines) {
  parts <- regmatches(line, regexec("^\\s*([0-9]+) +'((?:[^']|'')*)' */ *(.*)$", line, perl = TRUE))[[1]]
  stopifnot(length(parts) == 4)
  state_text <- sub("[,;]\\s*$", "", trimws(parts[4]))
  state_labels <- scan(text = state_text, what = character(), quote = "'", quiet = TRUE)
  descriptions <- rbind(descriptions, data.frame(original_number = as.integer(parts[2]),
    description = gsub("''", "'", parts[3], fixed = TRUE), state_labels = state_text,
    named_states = length(state_labels)))
}
stopifnot(identical(descriptions$original_number, seq_len(ncol(savi))))

summary <- data.frame()
characters <- data.frame()
tip_adjustments <- data.frame()
taxon_coverage <- data.frame()
for (dataset in names(matrices)) {
  mat <- matrices[[dataset]]
  tree_original <- trees[[dataset]]
  source_lines <- readLines(matrix_files[dataset], warn = FALSE)
  start <- grep("^\\s*MATRIX\\s*$", source_lines, ignore.case = TRUE)
  stopifnot(length(start) == 1)
  ends <- which(trimws(source_lines) == ";")
  end <- min(ends[ends > start])
  rows <- trimws(source_lines[seq(start + 1, end - 1)])
  rows <- rows[nzchar(rows)]
  taxa <- sub("\\s+.*$", "", rows)
  codes <- gsub("\\s+", "", sub("^\\S+\\s+", "", rows))
  literal <- do.call(rbind, strsplit(codes, ""))
  ntax <- as.integer(sub(".*NTAX=([0-9]+).*", "\\1", grep("NTAX=", source_lines, value = TRUE)))
  nchar_source <- as.integer(sub(".*NCHAR=([0-9]+).*", "\\1", grep("NCHAR=", source_lines, value = TRUE)))
  stopifnot(identical(rownames(mat), taxa), identical(unname(mat), unname(literal)),
            nrow(mat) == ntax, ncol(mat) == nchar_source, !anyDuplicated(taxa))
  symbols <- if (dataset == "silva_moreira") as.character(0:6) else c(0:9, LETTERS[1:5])
  stopifnot(all(mat %in% c(symbols, "?", "-")))
  stopifnot(inherits(tree_original, "phylo"), !inherits(tree_original, "multiPhylo"),
            !anyDuplicated(tree_original$tip.label), setequal(taxa, tree_original$tip.label),
            is.rooted(tree_original), all(table(tree_original$edge[, 1]) == 2),
            all(is.finite(tree_original$edge.length)), all(tree_original$edge.length > 1e-5))
  validity <- capture.output(checkValidPhylo(tree_original))
  stopifnot(!any(grepl("FATAL", validity)))
  mat <- mat[tree_original$tip.label, , drop = FALSE]

  # Strict downstream checks need a rounding-corrected derived Savimatrix tree.
  # Extend terminal edges to the deepest tip only if the default test fails.
  # Refuse discrepancies larger than rounding; never re-date or rescale the tree.
  depth_before <- node.depth.edgelength(tree_original)[seq_len(Ntip(tree_original))]
  stopifnot(is.ultrametric(tree_original, tol = 1e-7), diff(range(depth_before)) < 1e-5)
  tree <- tree_original
  delta <- rep(0, Ntip(tree))
  if (!is.ultrametric(tree_original)) {
    delta <- max(depth_before) - depth_before
    terminal_rows <- match(seq_len(Ntip(tree)), tree$edge[, 2])
    tree$edge.length[terminal_rows] <- tree$edge.length[terminal_rows] + delta
  }
  stopifnot(is.ultrametric(tree), identical(tree$edge, tree_original$edge),
            identical(tree$tip.label, tree_original$tip.label))
  tip_adjustments <- rbind(tip_adjustments, data.frame(dataset = dataset,
    taxon = tree$tip.label, original_root_tip = depth_before, terminal_extension = delta))

  annotation <- groups[groups$dataset == dataset, ]
  annotation <- annotation[order(annotation$original_number), ]
  stopifnot(identical(annotation$original_number, seq_len(ncol(mat))))
  annotation$description <- ""
  annotation$state_labels <- ""
  if (dataset == "savimatrix") {
    annotation$description <- descriptions$description
    annotation$state_labels <- descriptions$state_labels
  }
  annotation$n_states <- 0L
  annotation$observed_states <- ""
  annotation$scored <- colSums(mat != "?" & mat != "-")
  annotation$missing <- colSums(mat == "?")
  annotation$gap <- colSums(mat == "-")
  for (j in seq_len(ncol(mat))) {
    states <- symbols[symbols %in% mat[, j]]
    annotation$n_states[j] <- length(states)
    annotation$observed_states[j] <- paste(states, collapse = " ")
    if (dataset == "savimatrix") stopifnot(all(states %in% symbols[seq_len(descriptions$named_states[j])]))
  }
  annotation$preparation_status <- "variable_no_gap"
  annotation$preparation_status[annotation$gap > 0] <- "review_applicability"
  annotation$preparation_status[annotation$n_states == 1] <- "one_observed_state"
  annotation$preparation_status[annotation$n_states == 0] <- "no_scored_states"
  annotation$unrestricted_ard_rates <- annotation$n_states * (annotation$n_states - 1L)
  characters <- rbind(characters, annotation)
  taxon_coverage <- rbind(taxon_coverage, data.frame(dataset = dataset, taxon = rownames(mat),
    scored = rowSums(mat != "?" & mat != "-"), missing = rowSums(mat == "?"), gap = rowSums(mat == "-")))
  summary <- rbind(summary, data.frame(dataset = dataset, taxa = nrow(mat), characters = ncol(mat),
    exact_tree_matches = Ntip(tree), original_ultrametric_default = is.ultrametric(tree_original),
    prepared_ultrametric_default = is.ultrametric(tree), max_terminal_extension = max(delta),
    no_scored_states = sum(annotation$n_states == 0), one_observed_state = sum(annotation$n_states == 1),
    variable = sum(annotation$n_states > 1), variable_no_gap = sum(annotation$preparation_status == "variable_no_gap")))
  prepared <- list(dataset = dataset, tree = tree, tree_original = tree_original, data = mat,
    characters = annotation, time_unit = "source units; calibration unit not supplied",
    input_manifest = input_manifest)
  saveRDS(prepared, output_files[dataset])
}
write.csv(input_manifest, "results/input-checks/input-manifest.csv", row.names = FALSE)
write.csv(summary, "results/input-checks/summary.csv", row.names = FALSE)
write.csv(characters, "results/input-checks/characters.csv", row.names = FALSE)
write.csv(taxon_coverage, "results/input-checks/taxon-coverage.csv", row.names = FALSE)
write.csv(tip_adjustments, "results/input-checks/tip-rounding-adjustments.csv", row.names = FALSE)
for (i in seq_along(input_files)) {
  stopifnot(input_manifest$sha256[i] == digest::digest(file = input_files[i], algo = "sha256"))
}
print(summary)
cat("Prepared both datasets; all character cells retained, raw inputs unchanged.\n")
