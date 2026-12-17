#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# quality_summary.R : quality verdict for a PoolSeq sample, written as JSON
#
# It reads the results already produced by the workflow (Kraken2 report and/or
# BLAST table of the assembled contigs) and answers: is this sample the expected
# species, and if not, is it a contamination or the wrong species?
#
# Usage (standalone):
#   Rscript quality_summary.R --species Leporinus_acutidens --sex M \
#       --kraken Leporinus_acutidens_M_kraken.report \
#       --blast  Leporinus_acutidens_M_blast_output.tsv \
#       --out    Leporinus_acutidens_M_quality.json
#
#   --kraken and --blast are optional (at least one of them is required).
#   Optional thresholds (default in brackets):
#     --max_contamination_pct (2)    contamination threshold, 2 % = 1/50
#     --min_target_pct        (5)    below this, the expected species is "absent"
#     --noise_floor_pct       (0.5)  other species below this % are ignored as noise
#     --min_kraken_assigned   (100)  minimum number of species-level k-mers for Kraken
#     --aliases "Synonym 1,Synonym 2"  other names of the expected species in the taxonomy
#
# Usage (Snakemake `script:` directive): the same values are read from
# snakemake@input (kraken, blast), snakemake@output (json),
# snakemake@wildcards (species, sex) and snakemake@config[["quality"]].
#
# Verdicts:
#   OK             -> GOOD     : the expected species dominates, contamination < threshold
#   CONTAMINATION  -> BAD      : expected species present, but other species >= threshold
#   WRONG_SPECIES  -> BAD      : expected species (almost) absent, another one dominates
#   NO_DATA        -> UNKNOWN  : nothing usable in the input files
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(jsonlite)
})

# --- 1. Parameters: from Snakemake or from the command line ------------------
if (exists("snakemake")) {
  cfg         <- snakemake@config[["quality"]]
  species_id  <- snakemake@wildcards[["species"]]
  sex         <- snakemake@wildcards[["sex"]]
  file_kraken <- snakemake@input[["kraken"]]   # NULL if Kraken was not run
  file_blast  <- snakemake@input[["blast"]]    # NULL if BLAST was not run
  file_output <- snakemake@output[["json"]]
  aliases     <- as.character(unlist(cfg[["aliases"]][[species_id]]))
} else {
  args <- commandArgs(trailingOnly = TRUE)
  opt  <- list()
  i <- 1
  while (i <= length(args)) {
    if (startsWith(args[i], "--") && i < length(args)) {
      opt[[sub("^--", "", args[i])]] <- args[i + 1]
      i <- i + 2
    } else {
      stop("Unexpected argument: ", args[i])
    }
  }
  cfg         <- opt
  species_id  <- opt[["species"]]
  sex         <- ifelse(is.null(opt[["sex"]]), "NA", opt[["sex"]])
  file_kraken <- opt[["kraken"]]
  file_blast  <- opt[["blast"]]
  file_output <- opt[["out"]]
  aliases     <- if (!is.null(opt[["aliases"]])) str_trim(strsplit(opt[["aliases"]], ",")[[1]]) else character(0)
  if (is.null(species_id) || is.null(file_output) || (is.null(file_kraken) && is.null(file_blast))) {
    stop("Required: --species, --out and at least one of --kraken / --blast")
  }
}
sample_name <- paste(species_id, sex, sep = "_")

get_num <- function(key, default) if (!is.null(cfg[[key]])) as.numeric(cfg[[key]]) else default

# Contamination threshold: 1 foreign individual out of 50 = 2 %.
# Below it the sample is considered clean; at or above it, it is contaminated.
max_contamination_pct <- get_num("max_contamination_pct", 100 / 50)
min_target_pct        <- get_num("min_target_pct", 5)         # below this, expected species is absent
noise_floor_pct       <- get_num("noise_floor_pct", 0.5)      # other species below this % = noise
min_kraken_kmers      <- get_num("min_kraken_assigned", 100)  # minimum assigned k-mers to trust Kraken

# --- 2. Expected species -------------------------------------------------------
# Names are compared in lower case, with spaces instead of underscores.
norm_name <- function(x) x %>% str_replace_all("_", " ") %>% str_squish() %>% str_to_lower()
target_names     <- unique(norm_name(c(species_id, aliases)))
expected_species <- str_replace_all(species_id, "_", " ")

# --- 3. Read the results (same logic as the plot scripts) ----------------------
# Kraken2 report: keep the species rank ("S") and use the clade count as signal.
read_kraken <- function(path) {
  if (is.null(path) || !file.exists(path) || file.info(path)$size == 0) return(NULL)
  read.delim(
    path, header = FALSE, sep = "\t", quote = "", comment.char = "", stringsAsFactors = FALSE,
    col.names = c("pct", "kmers_clade", "kmers_taxon", "rang", "taxid", "name")
  ) %>%
    mutate(rang = str_trim(rang), species = str_trim(name)) %>%
    filter(rang == "S", kmers_clade > 0) %>%
    transmute(species, value = as.numeric(kmers_clade))
}

# BLAST table (outfmt 6 + header): best hit per contig, then keep good alignments.
# Each species is weighted by sequenced bases (contig length x SPAdes coverage).
read_blast <- function(path) {
  min_align_len <- 150   # minimum alignment length (bp), suited to COI fragments
  min_pident    <- 95    # minimum percent identity
  if (is.null(path) || !file.exists(path) || file.info(path)$size == 0) return(NULL)
  d <- read.delim(path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  if (nrow(d) == 0) return(NULL)
  d %>%
    mutate(
      contig     = coalesce(str_extract(qseqid, "^NODE_\\d+"), qseqid),
      contig_len = as.numeric(str_extract(qseqid, "(?<=length_)[0-9]+")),
      coverage   = as.numeric(str_extract(qseqid, "(?<=cov_)[0-9.]+")),
      species    = sseqid %>% str_remove("_[^_]+$") %>% str_replace_all("_", " ")
    ) %>%
    arrange(desc(bitscore), desc(pident)) %>%
    group_by(qseqid, contig, contig_len, coverage) %>%
    slice(1) %>%                                   # best hit of each contig
    ungroup() %>%
    filter(length >= min_align_len, pident >= min_pident) %>%
    mutate(bases_cov = coalesce(contig_len, length) * coalesce(coverage, 1)) %>%
    group_by(species) %>%
    summarise(value = sum(bases_cov, na.rm = TRUE), n_contigs = n(), .groups = "drop")
}

# --- 4. Verdict for one tool ---------------------------------------------------
empty_result <- function(status, unit, note) {
  list(status = status, unit = unit, note = note,
       target_pct = NA, contamination_pct = NA, noise_pct = NA,
       dominant_species = NA, dominant_pct = NA, top_species = list())
}

# df has one row per species with a numeric column `value` (k-mers or bases).
evaluate_shares <- function(df, unit, min_total = 0) {
  if (is.null(df) || nrow(df) == 0 || sum(df$value) <= 0) {
    return(empty_result("NO_DATA", unit, "no usable signal for any species"))
  }
  total <- sum(df$value)
  if (total < min_total) {
    return(empty_result("NO_DATA", unit, sprintf("only %d %s assigned (minimum %d)", round(total), unit, min_total)))
  }
  df <- df %>%
    mutate(pct = value / total * 100, is_target = norm_name(species) %in% target_names) %>%
    arrange(desc(value))

  target_pct <- sum(df$pct[df$is_target])
  other      <- df %>% filter(!is_target)
  contam_pct <- sum(other$pct[other$pct >= noise_floor_pct])   # real foreign species
  noise_pct  <- sum(other$pct[other$pct <  noise_floor_pct])   # ignored background

  status <- if (target_pct < min_target_pct) {
    "WRONG_SPECIES"
  } else if (round(contam_pct, 6) >= max_contamination_pct) {
    "CONTAMINATION"
  } else {
    "OK"
  }

  list(
    status            = status,
    unit              = unit,
    note              = NULL,
    target_pct        = round(target_pct, 3),
    contamination_pct = round(contam_pct, 3),
    noise_pct         = round(noise_pct, 3),
    dominant_species  = if (nrow(other) > 0) other$species[1] else NA,
    dominant_pct      = if (nrow(other) > 0) round(other$pct[1], 3) else NA,
    top_species       = df %>% slice_head(n = 10) %>% mutate(pct = round(pct, 3), value = round(value, 1))
  )
}

res_kraken <- if (!is.null(file_kraken)) evaluate_shares(read_kraken(file_kraken), "k-mers", min_kraken_kmers) else NULL
res_blast  <- if (!is.null(file_blast))  evaluate_shares(read_blast(file_blast), "bases") else NULL
results    <- Filter(Negate(is.null), list(kraken = res_kraken, blast = res_blast))

# --- 5. Combined verdict (the most severe one wins) ----------------------------
severity <- c(OK = 0, CONTAMINATION = 1, WRONG_SPECIES = 2)
valid    <- Filter(function(r) r$status %in% names(severity), results)

if (length(valid) == 0) {
  status       <- "NO_DATA"
  tools_agree  <- NA
  needs_review <- TRUE
} else {
  statuses     <- vapply(valid, function(r) r$status, character(1))
  status       <- names(severity)[max(severity[statuses]) + 1]
  tools_agree  <- length(unique(statuses)) == 1
  # manual review if the tools disagree, or if one of them had no usable data
  needs_review <- !tools_agree || length(valid) < length(results)
}
quality <- c(OK = "GOOD", CONTAMINATION = "BAD", WRONG_SPECIES = "BAD", NO_DATA = "UNKNOWN")[[status]]

# --- 6. Human-readable message -------------------------------------------------
describe <- function(name, r) {
  base <- sprintf("%s: %s %.1f%%", name, expected_species, r$target_pct)
  if (r$status == "OK") {
    sprintf("%s, other species %.1f%%", base, r$contamination_pct)
  } else {
    sprintf("%s, dominant other species %s (%.1f%%)", base, r$dominant_species, r$dominant_pct)
  }
}
verdict_text <- switch(status,
  OK            = sprintf("Species confirmed: %s dominates the reads.", expected_species),
  CONTAMINATION = sprintf("Contamination: %s is present but other species reach %.1f%% or more.", expected_species, max_contamination_pct),
  WRONG_SPECIES = sprintf("Wrong species: %s is (almost) absent, another species dominates.", expected_species),
  NO_DATA       = "No usable Kraken/BLAST result for this sample."
)
details <- paste(mapply(describe, names(valid), valid), collapse = " | ")
message <- if (nzchar(details)) paste(verdict_text, details) else verdict_text
if (isTRUE(!tools_agree)) message <- paste(message, "[Kraken and BLAST disagree: manual review needed]")

# --- 7. Write the JSON ---------------------------------------------------------
out <- list(
  sample           = sample_name,
  expected_species = expected_species,
  sex              = sex,
  quality          = quality,
  status           = status,
  tools_agree      = tools_agree,
  needs_review     = needs_review,
  message          = message,
  thresholds = list(
    max_contamination_pct = max_contamination_pct,
    min_target_pct        = min_target_pct,
    noise_floor_pct       = noise_floor_pct,
    min_kraken_assigned   = min_kraken_kmers
  ),
  kraken = res_kraken,
  blast  = res_blast
)

dir.create(dirname(file_output), recursive = TRUE, showWarnings = FALSE)
write_json(out, file_output, pretty = TRUE, auto_unbox = TRUE, na = "null", null = "null", digits = NA)
cat(quality, status, "-", message, "\n")