library(dplyr)
library(stringr)
library(ggplot2)
library(ggrepel)
library(patchwork)

# --- 1. INPUT / OUTPUT Snakemake ---
file_blast  <- snakemake@input[["blast"]]
file_output <- snakemake@output[["plot"]]
name_sample <- paste(snakemake@wildcards[["species"]], snakemake@wildcards[["sex"]], sep = "_")

# Security if the TSV file is empty
if (!file.exists(file_blast) || file.info(file_blast)$size == 0) {
  p_vide <- ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = paste("Blast file empty:", name_sample)) +
    theme_void()
  ggsave(file_output, p_vide, width = 11, height = 7, dpi = 300)
  quit(save = "no", status = 0)
}

# --- 2. Read and extract best hit per contig ---
# Filtres adaptés aux fragments COI : alignement >= 150 pb et identité >= 95%
min_align_len <- 150
min_pident    <- 95
top_n_contigs <- 8

data_all <- read.delim(file_blast, header = TRUE, sep = "\t", stringsAsFactors = FALSE) %>%
  mutate(
    sample     = name_sample,
    contig     = coalesce(str_extract(qseqid, "^NODE_\\d+"), qseqid),
    contig_len = as.numeric(str_extract(qseqid, "(?<=length_)[0-9]+")),
    coverage   = as.numeric(str_extract(qseqid, "(?<=cov_)[0-9.]+")),
    species    = sseqid %>% str_remove("_[^_]+$") %>% str_replace_all("_", " ")
  ) %>%
  arrange(desc(bitscore), desc(pident)) %>%
  group_by(sample, qseqid, contig, contig_len, coverage) %>%
  slice(1) %>%
  ungroup() %>%
  filter(length >= min_align_len, pident >= min_pident) %>%
  mutate(
    # Bases séquencées totales représentées par le contig
    bases_cov = coalesce(contig_len, length) * coverage,
    # Score mixte longueur + coverage avec priorité au coverage (exposant 1.5)
    score_mix = (coverage ^ 1.5) * coalesce(contig_len, length)
  ) %>%
  arrange(desc(score_mix), desc(coverage), desc(contig_len))

# Security if no hit passes filters
if (nrow(data_all) == 0) {
  p_vide <- ggplot() +
    annotate(
      "text", x = 0.5, y = 0.5,
      label = sprintf("No BLAST hit (length >= %d bp & pident >= %d%%) : %s", min_align_len, min_pident, name_sample)
    ) +
    theme_void()
  ggsave(file_output, p_vide, width = 11, height = 7, dpi = 300)
  quit(save = "no", status = 0)
}

# Données agrégées par espèce (sur l'ensemble des contigs validés) pour le graphique B
data_species <- data_all %>%
  group_by(sample, species) %>%
  summarise(
    n_contigs   = n(),
    total_bases = sum(bases_cov, na.rm = TRUE),
    max_cov     = max(coverage, na.rm = TRUE),
    .groups     = "drop"
  ) %>%
  arrange(desc(total_bases), desc(max_cov)) %>%
  mutate(
    pct_bases = (total_bases / sum(total_bases)) * 100,
    species   = factor(species, levels = unique(species)),
    y_mid     = rev(cumsum(rev(pct_bases))) - (pct_bases / 2)
  )

# Top N contigs selon le score mixte (coverage + longueur) pour le graphique A
data_top_contigs <- data_all %>%
  slice_head(n = top_n_contigs) %>%
  mutate(
    species = factor(species, levels = levels(data_species$species)),
    contig  = factor(contig, levels = unique(contig))
  )

# Synchronisation des niveaux de facteurs pour la légende commune
all_species_levels <- levels(data_species$species)
data_species$species     <- factor(data_species$species, levels = all_species_levels)
data_top_contigs$species <- factor(data_top_contigs$species, levels = all_species_levels)

# Palette dynamique selon le nombre d'espèces
n_sp <- length(all_species_levels)
palettes_species <- if (n_sp <= 8) {
  scale_fill_brewer(palette = "Set2", drop = FALSE)
} else {
  scale_fill_viridis_d(option = "D", drop = FALSE)
}

# --- 3. Graphic A : Top contigs (mix coverage + longueur, priorité coverage) ---
p_cov_raw <- ggplot(data_top_contigs, aes(x = sample, y = coverage, fill = species, group = contig)) +
  geom_col(position = position_dodge(width = 0.78, preserve = "single"), width = 0.62) +
  geom_text(
    aes(label = sprintf("%s (%d bp)\n%.1f× (%.1f%%)", contig, round(contig_len), coverage, pident)),
    position   = position_dodge(width = 0.78),
    angle      = 45,
    hjust      = 0,
    vjust      = 0.2,
    lineheight = 0.9,
    fontface   = "bold",
    size       = 3.0
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.42))) +
  coord_cartesian(clip = "off") +
  palettes_species +
  labs(
    title    = sprintf("Top %d contigs (coverage + length)", nrow(data_top_contigs)),
    subtitle = "Ranked by coverage & length priority (× = coverage, % = BLAST identity)",
    x        = NULL,
    y        = "Mean coverage (×)",
    fill     = "Species detected"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.margin = margin(t = 10, r = 25, b = 10, l = 10)
  )

# --- 4. Graphic B : Relative species proportion (weighted by length × coverage) ---
p_part_obs <- ggplot(data_species, aes(x = sample, y = pct_bases, fill = species)) +
  geom_col(width = 0.42, color = "white", linewidth = 0.4) +
  geom_text(
    data     = filter(data_species, pct_bases >= 5),
    aes(y = y_mid, label = sprintf("%.1f %%", pct_bases)),
    color    = "white",
    fontface = "bold",
    size     = 3.8
  ) +
  geom_label_repel(
    data               = filter(data_species, pct_bases < 5),
    aes(y = y_mid, label = sprintf("%.2f %%", pct_bases)),
    fill               = "white",
    color              = "grey15",
    fontface           = "bold",
    size               = 3.2,
    nudge_x            = 0.36,
    direction          = "y",
    box.padding        = 0.25,
    point.padding      = 0.1,
    max.overlaps       = Inf,
    show.legend        = FALSE,
    min.segment.length = 0,
    segment.color      = "grey45",
    segment.size       = 0.6
  ) +
  scale_y_continuous(
    labels = function(x) paste0(x, " %"),
    expand = expansion(mult = c(0.01, 0.04))
  ) +
  coord_cartesian(clip = "off") +
  palettes_species +
  labs(
    title    = "Observed relative proportion",
    subtitle = "Share of sequenced bases (length × coverage) by species",
    x        = NULL,
    y        = "Share of sequenced bases (%)",
    fill     = "Species detected"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.margin = margin(t = 10, r = 35, b = 10, l = 10)
  )

# --- 5. Assembly with shared bottom multi-column legend ---
n_legend_cols <- if (n_sp <= 2) n_sp else 3
fig_height    <- max(7, 6.5 + 0.3 * ceiling(n_sp / n_legend_cols))

figure_detection <- (p_cov_raw + p_part_obs) +
  plot_layout(widths = c(1.35, 1), guides = "collect") &
  guides(fill = guide_legend(ncol = n_legend_cols, byrow = TRUE)) &
  theme(
    legend.position  = "bottom",
    legend.box       = "vertical",
    legend.title     = element_text(face = "bold", size = 11),
    legend.text      = element_text(face = "italic", size = 10),
    legend.key.size  = unit(0.45, "cm")
  )

ggsave(file_output, figure_detection, width = 11.5, height = fig_height, dpi = 300)