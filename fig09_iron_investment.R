# =============================================================================
# fig09_iron_investment.R
# Figure 9. Investment in iron acquisition relative to basal transcriptional
# activity, per bacterial family (boxplots across the 30 samples).
#
# Index (per family f and sample j):
#   log2E = log2[(s_Fe + 0.1) / (s_ref + 0.1)]
#   s_Fe  = % share of family f in the community iron-uptake TPM
#   s_ref = mean % share of family f across single-copy marker genes
#           (each marker gene weighted equally)
# Families kept if s_ref >= 0.5% in >= 5 samples.
#
#   (A) specific iron-uptake systems only
#   (B) specific + non-specific systems (TonB-ExbB-ExbD and TolQ-TolR):
#       non-specific transcripts are added to the family numerator while the
#       community total stays that of the specific systems (fixed denominator),
#       so the index can only increase from A to B.
# Per family, a one-sample Wilcoxon signed-rank test checks whether the
# increase B - A exceeds 1 log2 unit (doubling); BH-adjusted p-values are
# shown as asterisks on panel B.
#
# Output: output/fig09_iron_investment.{pdf,png,jpg}
#         output/fig09_family_tests.tsv, output/fig09_family_summary.tsv
# =============================================================================
source("R/00_setup.R")
suppressPackageStartupMessages(library(patchwork))

ko_nonspecific <- c("K03832",             # TonB
                    "K03559", "K03561",   # ExbD, ExbB
                    "K03560", "K03562")   # TolR, TolQ
# Single-copy marker genes (KEGG KOs)
ko_marker <- c("K01409", "K01869", "K01873", "K01875", "K01883", "K01887", "K01889", "K01892",
               "K02863", "K02867", "K02871", "K02874", "K02876", "K02878", "K02881", "K02886",
               "K02890", "K02906", "K02926", "K02931", "K02933", "K02948", "K02950", "K02952",
               "K02956", "K02961", "K02965", "K02967", "K02982", "K02986", "K02988", "K02992",
               "K02994", "K02996", "K03040", "K03043", "K03076", "K03106", "K03110", "K06942")

pseudo      <- 0.1   # pseudocount (percentage points)
min_share   <- 0.5   # minimum s_ref (%) ...
min_samples <- 5     # ... in at least this many samples
max_taxa    <- 25
threshold   <- 1     # log2 increase tested from A to B (1 = doubling)

# ---- Data -------------------------------------------------------------------
ko_specific <- read_tsv(FILES$ko_roles, show_col_types = FALSE) %>%
  filter(in_spearman) %>% pull(KO) %>% unique() %>%
  setdiff(c(ko_nonspecific, "K02003"))
cat("Specific KOs:", length(ko_specific), "| non-specific KOs:", length(ko_nonspecific), "\n")

dat <- read_mapping() %>%
  transmute(id, KO, TPM, taxon = str_remove(family, "^f__")) %>%
  filter(KO %in% c(ko_specific, ko_nonspecific, ko_marker),
         !is.na(taxon), !taxon %in% c("", "unknown", "NA"),
         id %in% samples$id) %>%
  mutate(group = case_when(KO %in% ko_marker   ~ "ref",
                           KO %in% ko_specific ~ "spec",
                           TRUE                ~ "nonspec"))

# ---- Reference: family share of each marker gene, averaged over genes -------
ref <- dat %>% filter(group == "ref") %>%
  group_by(id, KO, taxon) %>% summarise(TPM = sum(TPM), .groups = "drop") %>%
  group_by(id, KO) %>% mutate(p = 100 * TPM / sum(TPM)) %>% ungroup() %>%
  complete(nesting(id, KO), taxon, fill = list(p = 0)) %>%
  group_by(id, taxon) %>% summarise(ref = mean(p), .groups = "drop")

# ---- Iron-uptake TPM per family and sample ----------------------------------
tpm_fam <- dat %>% filter(group != "ref") %>%
  group_by(id, taxon, group) %>% summarise(TPM = sum(TPM), .groups = "drop") %>%
  pivot_wider(names_from = group, values_from = TPM, values_fill = 0)
for (cc in c("spec", "nonspec")) if (!cc %in% names(tpm_fam)) tpm_fam[[cc]] <- 0

tot_spec <- tpm_fam %>% group_by(id) %>% summarise(tot_spec = sum(spec), .groups = "drop")

enr <- ref %>%
  left_join(tpm_fam, by = c("id", "taxon")) %>%
  left_join(tot_spec, by = "id") %>%
  mutate(across(c(spec, nonspec), ~ replace_na(.x, 0)),
         s_A = 100 * spec / tot_spec,                       # (A) specific only
         s_B = 100 * (spec + nonspec) / tot_spec,           # (B) fixed denominator
         log2E_A = log2((s_A + pseudo) / (ref + pseudo)),
         log2E_B = log2((s_B + pseudo) / (ref + pseudo)))

families <- enr %>% group_by(taxon) %>%
  summarise(n_ok = sum(ref >= min_share), mean_ref = mean(ref), .groups = "drop") %>%
  filter(n_ok >= min_samples) %>%
  slice_max(mean_ref, n = max_taxa) %>% pull(taxon)
enr <- filter(enr, taxon %in% families)

summary_fam <- enr %>% group_by(taxon) %>%
  summarise(median_log2E_A = median(log2E_A),
            median_log2E_B = median(log2E_B),
            nonspecific_share = sum(nonspec) / sum(spec + nonspec), .groups = "drop") %>%
  mutate(change = median_log2E_B - median_log2E_A) %>%
  arrange(desc(change))
print(summary_fam, n = Inf)
write_tsv(summary_fam, file.path(OUT_DIR, "fig09_family_summary.tsv"))

# ---- Per-family test: is the increase B - A larger than `threshold`? --------
tests <- enr %>%
  mutate(diff = log2E_B - log2E_A) %>%
  group_by(taxon) %>%
  summarise(n = n(),
            median_diff = median(diff),
            p = suppressWarnings(wilcox.test(diff, mu = threshold, alternative = "greater",
                                             exact = FALSE)$p.value),
            .groups = "drop") %>%
  mutate(p_adj = p.adjust(p, method = "BH"),
         stars = case_when(p_adj < 0.001 ~ "***", p_adj < 0.01 ~ "**",
                           p_adj < 0.05  ~ "*",   TRUE ~ "")) %>%
  arrange(desc(median_diff))
print(tests, n = Inf)
write_tsv(tests, file.path(OUT_DIR, "fig09_family_tests.tsv"))

# ---- Figure -----------------------------------------------------------------
fam_order <- enr %>% group_by(taxon) %>% summarise(m = median(log2E_A)) %>%
  arrange(m) %>% pull(taxon)

dat_fig <- enr %>%
  select(taxon, id, log2E_A, log2E_B) %>%
  pivot_longer(c(log2E_A, log2E_B), names_to = "version", values_to = "log2E") %>%
  mutate(taxon = factor(taxon, levels = fam_order))

star_pos <- dat_fig %>% filter(version == "log2E_B") %>%
  group_by(taxon) %>%
  summarise(x = boxplot.stats(log2E)$stats[5] + 0.25, .groups = "drop") %>%
  left_join(tests %>% select(taxon, stars), by = "taxon") %>%
  mutate(taxon = factor(taxon, levels = fam_order))
x_lim <- c(min(dat_fig$log2E), max(c(dat_fig$log2E, star_pos$x + 0.4)))

panel <- function(v, title, tag, fill, show_y = TRUE, stars = NULL) {
  ggplot(filter(dat_fig, version == v), aes(log2E, taxon)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.3) +
    geom_boxplot(fill = fill, colour = "grey25", alpha = 0.7, width = 0.7,
                 linewidth = 0.3, outlier.shape = NA) +
    { if (!is.null(stars)) geom_text(data = stars, aes(x = x, y = taxon, label = stars),
                                     inherit.aes = FALSE, size = 3.2, vjust = 0.75) } +
    scale_x_continuous(limits = x_lim) +
    labs(x = expression(log[2]*"(ratio)"), y = NULL, title = title, tag = tag) +
    theme_bw(base_size = 9) +
    theme(axis.text.y      = if (show_y) element_text(face = "italic", size = 9, colour = "black")
                             else element_blank(),
          axis.ticks.y     = if (show_y) element_line() else element_blank(),
          axis.text.x      = element_text(size = 8.5, colour = "black"),
          axis.title.x     = element_text(size = 9.5),
          panel.grid.minor = element_blank(),
          plot.title       = element_text(size = 9.5, face = "bold", lineheight = 0.95),
          plot.tag         = element_text(size = 11, face = "bold"),
          plot.margin      = margin(3, 6, 3, 3))
}

pA <- panel("log2E_A", "Iron-specific\nuptake systems", "A", "#9ECAE1")
pB <- panel("log2E_B", "Iron-specific + non-specific\n(TonB\u2013ExbB\u2013ExbD) systems", "B",
            "#FDAE6B", show_y = FALSE, stars = star_pos)

save_figure(pA | pB, "fig09_iron_investment", width_cm = 18, height_cm = 15)
