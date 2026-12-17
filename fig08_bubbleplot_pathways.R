# =============================================================================
# fig08_bubbleplot_pathways.R
# Figure 8. Iron-acquisition pathways expressed by bacterial families in the
# three sample clusters. Bubble area = mean TPM of each pathway per family in
# each cluster; crosses = pathway genes present in the MAGs of a family but not
# expressed in that cluster (in MAGs active in that sample). Siderophore
# synthesis is counted only for MAGs expressing >= 3 distinct synthesis genes
# and carrying an antiSMASH siderophore / NRP-metallophore gene cluster.
# Families are ordered by Ward.D2 clustering of their pathway profiles.
#
# Output: output/fig08_bubbleplot_pathways.{pdf,png,jpg}
#         output/fig08_bubbleplot_values.tsv   (values shown, Table S3)
# =============================================================================
source("R/00_setup.R")
suppressPackageStartupMessages(library(patchwork))

antismash_families <- c("Burkholderiaceae")  # families with antiSMASH-confirmed siderophore BGCs
min_synthesis_genes <- 3
include_K02003      <- TRUE                  # generic ABC ATPase counted as non-specific transport
gene_col            <- "GeneID"              # each gene counted once per sample

width_cm   <- 24
cm_per_row <- 0.42
max_bubble <- 7                              # maximum bubble diameter (mm)

# Iron-storage genes: ferritin (ftnA), bacterioferritin (bfr), Dps, Bfr-associated ferredoxin (bfd)
storage_ko <- tibble(KO = c("K02217", "K03594", "K04047", "K02192"),
                     system_category = "iron_storage")

pathway_names <- c(
  siderophore_synthesis = "Siderophore Synthesis",
  siderophore_uptake    = "Siderophore Uptake",
  nonspecific_transport = "Non-specific",
  inorganic_iron        = "Inorganic Fe",
  heme_utilization      = "Heme Utilization",
  ferric_citrate        = "Ferric Citrate",
  iron_storage          = "Iron Storage"
)
pathway_colours <- c(
  "Siderophore Synthesis" = "#2A9D8F", "Siderophore Uptake" = "#E76F51",
  "Non-specific"          = "#9C89B8", "Inorganic Fe"       = "#457B9D",
  "Heme Utilization"      = "#E9C46A", "Ferric Citrate"     = "#8D99AE",
  "Iron Storage"          = "#8C6D46"
)
strip_labels <- c(
  "Siderophore Synthesis" = "Siderophore\nSynthesis",
  "Siderophore Uptake"    = "Siderophore\nUptake",
  "Non-specific"          = "Non-specific",
  "Inorganic Fe"          = "Inorganic Fe\n(Fe\u00b2\u207a/Fe\u00b3\u207a)",
  "Heme Utilization"      = "Heme\nUtilization",
  "Ferric Citrate"        = "Ferric\nCitrate",
  "Iron Storage"          = "Iron\nStorage"
)

# ---- KO roles ---------------------------------------------------------------
ko_roles <- read_tsv(FILES$ko_roles, show_col_types = FALSE) %>%
  select(KO, system_category) %>%
  bind_rows(storage_ko) %>%
  distinct(KO, .keep_all = TRUE)
if (include_K02003) {
  ko_roles <- ko_roles %>%
    mutate(system_category = if_else(KO == "K02003", "nonspecific_transport", system_category))
}

# ---- Genes ------------------------------------------------------------------
genes <- read_mapping() %>%
  semi_join(ko_roles, by = "KO") %>%
  filter(id %in% samples$id) %>%
  inner_join(ko_roles, by = "KO") %>%
  filter(!is.na(TPM)) %>%
  mutate(Cluster = paste0("Cluster", samples$cluster[match(id, samples$id)]))

cat("Samples:", n_distinct(genes$id), "(expected 30)\n")
print(table(distinct(genes, id, Cluster)$Cluster))        # expected 8 / 5 / 17

genes$.gene <- if (gene_col %in% names(genes)) genes[[gene_col]] else genes$KO

# Siderophore synthesis: only MAGs with >= 3 expressed synthesis genes in confirmed families
producers <- genes %>%
  filter(system_category == "siderophore_synthesis", TPM > 0) %>%
  group_by(MAG, family) %>%
  summarise(n_genes = n_distinct(.gene), .groups = "drop") %>%
  filter(n_genes >= min_synthesis_genes,
         str_remove(family, "^f__") %in% antismash_families) %>%
  pull(MAG)

genes_f <- genes %>%
  filter(system_category != "siderophore_synthesis" | MAG %in% producers)
if (gene_col %in% names(genes)) {
  genes_f <- genes_f %>% distinct(MAG, Sample, .gene, system_category, .keep_all = TRUE)
}

# MAGs active in each sample (at least one iron gene with TPM > 0)
active <- genes_f %>%
  group_by(MAG, Sample) %>%
  summarise(tot = sum(TPM, na.rm = TRUE), .groups = "drop") %>%
  filter(tot > 0)

clean_family <- function(d) d %>%
  filter(!is.na(family), family != "unknown", family != "") %>%
  mutate(family = str_remove(family, "^f__")) %>%
  filter(system_category %in% names(pathway_names)) %>%
  mutate(Pathway = factor(unname(pathway_names[system_category]), levels = unname(pathway_names)))

# ---- Mean TPM per family, cluster and pathway -------------------------------
fam_tpm <- genes_f %>%
  group_by(MAG, family, Cluster, Sample, system_category) %>%
  summarise(sum_tpm = sum(TPM, na.rm = TRUE), .groups = "drop") %>%
  clean_family() %>%
  group_by(family, Cluster, system_category, Pathway) %>%
  summarise(mean_tpm = mean(sum_tpm, na.rm = TRUE), .groups = "drop")

# Genes present but not expressed (only in MAGs active in that sample)
silent <- genes_f %>%
  semi_join(active, by = c("MAG", "Sample")) %>%
  clean_family() %>%
  group_by(family, Cluster, system_category, Pathway) %>%
  summarise(tpm_tot = sum(TPM, na.rm = TRUE), .groups = "drop") %>%
  filter(tpm_tot == 0)

write_tsv(fam_tpm, file.path(OUT_DIR, "fig08_bubbleplot_values.tsv"))

# ---- Clustering of families (Ward.D2) ---------------------------------------
mat <- fam_tpm %>%
  unite("Feature", Cluster, Pathway, sep = "_") %>%
  select(family, Feature, mean_tpm) %>%
  pivot_wider(names_from = Feature, values_from = mean_tpm, values_fill = 0) %>%
  column_to_rownames("family")
hc_fam    <- hclust(dist(mat), method = "ward.D2")
fam_order <- hc_fam$labels[hc_fam$order]
n_fam     <- length(fam_order)

fam_tpm <- fam_tpm %>% mutate(family = factor(family, levels = fam_order)) %>% filter(mean_tpm > 0)
silent  <- silent  %>% mutate(family = factor(family, levels = fam_order)) %>% filter(!is.na(family))

# ---- Dendrogram (base R hclust -> segments) ---------------------------------
dendro_segments <- function(hc) {
  n <- length(hc$order)
  leaf_pos <- setNames(seq_len(n), hc$order)
  x <- numeric(n - 1)
  get_x <- function(k) if (k < 0) leaf_pos[[as.character(-k)]] else x[k]
  seg <- vector("list", n - 1)
  for (i in seq_len(n - 1)) {
    a <- hc$merge[i, 1]; b <- hc$merge[i, 2]
    xa <- get_x(a); xb <- get_x(b)
    ya <- if (a < 0) 0 else hc$height[a]
    yb <- if (b < 0) 0 else hc$height[b]
    h  <- hc$height[i]
    x[i] <- (xa + xb) / 2
    seg[[i]] <- data.frame(x = c(xa, xb, xa), y = c(ya, yb, h),
                           xend = c(xa, xb, xb), yend = c(h, h, h))
  }
  do.call(rbind, seg)
}

# The dendrogram copies the structure of the bubble plot (an empty two-line
# strip and an invisible x axis) so that patchwork aligns leaves and rows.
p_dendro <- ggplot(dendro_segments(hc_fam) %>% mutate(lab = " \n ")) +
  geom_segment(aes(x = x, y = y, xend = xend, yend = yend), colour = "grey30", linewidth = 0.35) +
  facet_wrap(~ lab) +
  scale_x_continuous(limits = c(1, n_fam), expand = c(0, 0.6)) +
  scale_y_reverse(expand = c(0, 0), breaks = 0, labels = "C") +
  coord_flip() +
  theme_void() +
  theme(strip.text          = element_text(face = "bold", size = 9, lineheight = 0.9,
                                           margin = margin(3, 2, 3, 2), colour = NA),
        axis.text.x         = element_text(size = 8, face = "bold", colour = NA,
                                           margin = margin(t = 2.2)),
        axis.ticks.length.x = unit(2.75, "pt"),
        plot.margin         = margin(t = 4, r = 0, b = 2, l = 2))

# ---- Bubble plot ------------------------------------------------------------
silent_text <- "Gene present, no transcripts detected"

p_bubbles <- ggplot(fam_tpm, aes(x = Cluster, y = family)) +
  geom_point(aes(size = mean_tpm, fill = Pathway),
             shape = 21, colour = "black", stroke = 0.25, alpha = 0.85) +
  geom_point(data = silent, aes(x = Cluster, y = family, shape = silent_text),
             inherit.aes = FALSE, size = 1.8, stroke = 0.5, colour = "grey35") +
  scale_shape_manual(name = NULL, values = setNames(4, silent_text)) +
  scale_size_area(max_size = max_bubble, breaks = c(1, 10, 50, 150, 300)) +
  scale_fill_manual(values = pathway_colours, guide = "none") +
  scale_x_discrete(labels = function(x) sub("Cluster", "C", x)) +
  scale_y_discrete(limits = fam_order, drop = FALSE) +
  facet_wrap(~ Pathway, nrow = 1, labeller = as_labeller(strip_labels)) +
  labs(x = "C1\u2013C3: sample clusters 1\u20133") +
  theme_bw(base_size = 9) +
  theme(axis.title.y      = element_blank(),
        axis.title.x      = element_text(size = 9, face = "bold", margin = margin(t = 5)),
        axis.text.x       = element_text(size = 8, face = "bold", colour = "black"),
        axis.text.y       = element_text(size = 8.5, face = "bold.italic", colour = "black"),
        strip.background  = element_rect(fill = "grey92"),
        strip.text        = element_text(face = "bold", size = 9, lineheight = 0.9,
                                         margin = margin(3, 2, 3, 2)),
        panel.spacing.x   = unit(0.2, "lines"),
        legend.position   = "bottom",
        legend.box        = "horizontal",
        legend.title      = element_text(face = "bold", size = 9),
        legend.text       = element_text(size = 8.5),
        legend.spacing.x  = unit(0.3, "cm"),
        legend.margin     = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, 0, 0),
        panel.grid.major  = element_line(colour = "grey95"),
        plot.margin       = margin(t = 4, r = 4, b = 2, l = 2)) +
  guides(size  = guide_legend(title = "Mean TPM:", order = 1,
                              override.aes = list(shape = 21, fill = "grey50", colour = "black", stroke = 0.3)),
         shape = guide_legend(order = 2, override.aes = list(size = 2.5)))

p <- p_dendro + p_bubbles +
  plot_layout(widths = c(1, 12), guides = "collect") &
  theme(legend.position = "bottom")

save_figure(p, "fig08_bubbleplot_pathways", width_cm = width_cm, height_cm = cm_per_row * n_fam + 4)
