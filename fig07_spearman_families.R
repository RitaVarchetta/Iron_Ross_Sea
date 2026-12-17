# =============================================================================
# fig07_spearman_families.R
# Figure 7. Spearman rank correlations between the iron-uptake expression of
# bacterial families (sum of TPM of the MAGs of each family) and environmental
# variables. P-values adjusted with Benjamini-Hochberg across all tests:
#   *  adjusted p < 0.05      .  raw p < 0.05
#
# Output: output/fig07_spearman_families.{pdf,png,jpg}
#         output/fig07_spearman_families.tsv  (all r and p values)
# =============================================================================
source("R/00_setup.R")

min_samples_active <- 5     # family kept if iron-uptake TPM > 0 in at least 5 samples

var_groups <- list(
  "Iron"           = c("dFe", "Fe", "pFe", "Ligands", "Free_ligands", "logKFeL"),
  "Phytoplankton"  = c("Pseudo.nitzschia.spp.", "Phaeocystis.spp.", "Fragilariopsis",
                       "Corethron.spp.", "Navicula.spp."),
  "Organic matter" = c("Chlorophyll_a", "DOC", "POC", "POCPN")
)
variables <- unlist(var_groups, use.names = FALSE)

text_pt  <- 10
width_cm <- 18
cm_per_row <- 0.45

# ---- KOs: iron-uptake genes (in_spearman = TRUE), storage excluded ----------
ko_uptake <- read_tsv(FILES$ko_roles, show_col_types = FALSE) %>%
  filter(in_spearman) %>%
  select(KO, system_category)

# ---- Genes ------------------------------------------------------------------
genes <- read_mapping() %>%
  semi_join(ko_uptake, by = "KO") %>%
  filter(!is.na(id))

# ---- Metadata ---------------------------------------------------------------
meta_df <- read_metadata() %>%
  rownames_to_column("sample_meta") %>%
  mutate(id = sample_id(sample_meta))
if (anyNA(meta_df$id)) {
  warning("Unrecognised samples in metadata: ",
          paste(meta_df$sample_meta[is.na(meta_df$id)], collapse = ", "))
}
cat("Samples in metadata:", nrow(meta_df), "| in gene table:", n_distinct(genes$id), "\n")

# ---- Iron-uptake TPM per family and sample ----------------------------------
fam <- genes %>%
  inner_join(ko_uptake, by = "KO") %>%
  filter(system_category != "iron_storage") %>%
  filter(!is.na(family), family != "", family != "unknown") %>%
  mutate(family = str_remove(family, "^f__")) %>%
  filter(id %in% meta_df$id) %>%
  group_by(family, id) %>%
  summarise(TPM = sum(TPM, na.rm = TRUE), .groups = "drop") %>%
  complete(family, id = meta_df$id, fill = list(TPM = 0))

keep <- fam %>%
  group_by(family) %>%
  summarise(n_active = sum(TPM > 0), .groups = "drop") %>%
  filter(n_active >= min_samples_active)
fam <- semi_join(fam, keep, by = "family")
cat("Families analysed:", nrow(keep), "\n")

# ---- Correlations -----------------------------------------------------------
results <- fam %>%
  left_join(meta_df %>% select(id, all_of(variables)), by = "id") %>%
  pivot_longer(all_of(variables), names_to = "variable", values_to = "value") %>%
  group_by(family, variable) %>%
  summarise(
    n = sum(!is.na(value)),
    r = if (n >= 3) suppressWarnings(cor(TPM, value, method = "spearman", use = "complete.obs")) else NA_real_,
    p = if (n >= 3) suppressWarnings(cor.test(TPM, value, method = "spearman", exact = FALSE)$p.value) else NA_real_,
    .groups = "drop") %>%
  mutate(p_BH = p.adjust(p, method = "BH"),
         mark = case_when(p_BH < 0.05 ~ "*",
                          p < 0.05    ~ "\u00b7",
                          TRUE        ~ ""))

write_tsv(results, file.path(OUT_DIR, "fig07_spearman_families.tsv"))
cat("Correlations with BH-adjusted p < 0.05:", sum(results$p_BH < 0.05, na.rm = TRUE),
    "of", nrow(results), "tests\n")

# ---- Heatmap ----------------------------------------------------------------
group_of <- setNames(rep(names(var_groups), lengths(var_groups)), variables)
results_fig <- results %>%
  mutate(Group    = factor(group_of[variable], levels = names(var_groups)),
         variable = factor(variable, levels = variables))

p <- ggplot(results_fig, aes(x = variable, y = family, fill = r)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = mark), size = (text_pt + 3) / .pt, vjust = 0.75) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, limits = c(-1, 1), name = "Spearman r") +
  scale_x_discrete(labels = parse_var_labels) +
  facet_grid(cols = vars(Group), scales = "free_x", space = "free_x") +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = text_pt) +
  theme(axis.text.x      = element_text(angle = 45, hjust = 1, colour = "black", size = text_pt),
        axis.text.y      = element_text(face = "italic", colour = "black", size = text_pt),
        strip.text.x     = element_text(face = "bold", size = text_pt),
        panel.spacing.x  = unit(0.4, "lines"),
        strip.background = element_rect(fill = "grey90", colour = NA),
        legend.title     = element_text(size = text_pt - 1),
        legend.text      = element_text(size = text_pt - 2),
        panel.grid       = element_blank())

height_cm <- cm_per_row * n_distinct(results$family) + 4
save_figure(p, "fig07_spearman_families", width_cm = width_cm, height_cm = height_cm)
