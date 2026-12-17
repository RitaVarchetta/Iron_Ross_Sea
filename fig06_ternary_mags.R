# =============================================================================
# fig06_ternary_mags.R
# Figure 6. Ternary plot of the distribution of iron-gene expression of each
# MAG among the three sample clusters. For each MAG, the mean TPM of iron-
# related genes in the samples of each cluster is converted to proportions of
# the three-cluster total. MAGs whose per-sample TPM differs among clusters
# (Kruskal-Wallis, Benjamini-Hochberg-adjusted p < 0.05) are coloured by order
# and circled; the others are shown in light grey.
#
# Output: output/fig06_ternary_mags.{pdf,png,jpg}
#         output/fig06_ternary_mags_coordinates_KW.tsv
# =============================================================================
source("R/00_setup.R")
suppressPackageStartupMessages(library(ggrepel))

min_total_tpm <- 1                    # MAGs with negligible iron-gene activity are excluded
alpha_kw      <- 0.05                 # BH-adjusted p threshold
grid_levels   <- c(0.25, 0.5, 0.75)
text_pt       <- 10

# Iron-related KOs included
ko_iron <- c(
  "K02003", "K02014", "K02015", "K02016", "K03559", "K03560", "K03561", "K03562",
  "K03646", "K03832", "K16087", "K16089", "K16091", "K23186", "K23188", "K25283",  # siderophore / TonB-dependent uptake
  "K02010", "K02011", "K02012", "K02013",                                          # Fe3+ ABC transport
  "K04758", "K04759", "K07243", "K11604", "K11607", "K11707"                        # Fe2+ transport
)

# ---- Data: TPM per sample x MAG (explicit zeros) ----------------------------
genes <- read_mapping() %>%
  filter(id %in% samples$id) %>%
  mutate(TPM = as.numeric(TPM))

per_sample <- genes %>%
  filter(KO %in% ko_iron) %>%
  group_by(id, MAG) %>%
  summarise(TPM = sum(TPM, na.rm = TRUE), .groups = "drop") %>%
  complete(id, MAG, fill = list(TPM = 0)) %>%
  mutate(Cluster = paste0("Cluster", samples$cluster[match(id, samples$id)]))

cat("Samples per cluster:\n"); print(table(distinct(per_sample, id, Cluster)$Cluster))

cluster_names <- c("Cluster1", "Cluster2", "Cluster3")
mag_wide <- per_sample %>%
  group_by(Cluster, MAG) %>% summarise(TPM_mean = mean(TPM), .groups = "drop") %>%
  pivot_wider(names_from = Cluster, values_from = TPM_mean, values_fill = 0) %>%
  mutate(total = rowSums(across(all_of(cluster_names)))) %>%
  filter(total >= min_total_tpm)
cat("MAGs plotted:", nrow(mag_wide), "\n")

# ---- Kruskal-Wallis per MAG on per-sample TPM, BH correction ----------------
kw <- per_sample %>%
  filter(MAG %in% mag_wide$MAG) %>%
  group_by(MAG) %>%
  summarise(kw_p = if (n_distinct(TPM) > 1) kruskal.test(TPM ~ factor(Cluster))$p.value else NA_real_,
            .groups = "drop") %>%
  mutate(kw_p_adj = p.adjust(kw_p, method = "BH"),
         is_significant = !is.na(kw_p_adj) & kw_p_adj < alpha_kw)
cat("MAGs differing among clusters (Kruskal-Wallis, BH p <", alpha_kw, "):",
    sum(kw$is_significant), "of", nrow(kw), "\n")

# ---- Ternary -> Cartesian coordinates ---------------------------------------
# vertices: Cluster 1 = (0, 0), Cluster 2 = (1, 0), Cluster 3 = (0.5, sqrt(3)/2)
ternary_to_xy <- function(a, b, c) tibble(x = b + 0.5 * c, y = c * sqrt(3) / 2)

make_gridlines <- function(levels) {
  map_dfr(levels, function(K) {
    bind_rows(
      bind_cols(ternary_to_xy(K, 0, 1 - K), ternary_to_xy(K, 1 - K, 0)) %>%
        setNames(c("x1", "y1", "x2", "y2")) %>% mutate(grp = paste0("a", K)),
      bind_cols(ternary_to_xy(0, K, 1 - K), ternary_to_xy(1 - K, K, 0)) %>%
        setNames(c("x1", "y1", "x2", "y2")) %>% mutate(grp = paste0("b", K)),
      bind_cols(ternary_to_xy(0, 1 - K, K), ternary_to_xy(1 - K, 0, K)) %>%
        setNames(c("x1", "y1", "x2", "y2")) %>% mutate(grp = paste0("c", K))
    )
  }) %>%
    pivot_longer(c(x1, x2, y1, y2), names_to = c(".value", "point"), names_pattern = "(x|y)(\\d)") %>%
    arrange(grp, point)
}

taxonomy <- genes %>%
  distinct(MAG, order) %>%
  mutate(order = str_remove(order, "^[a-z]__")) %>%
  distinct(MAG, .keep_all = TRUE)

mag_tern <- mag_wide %>%
  mutate(p1 = Cluster1 / total, p2 = Cluster2 / total, p3 = Cluster3 / total) %>%
  bind_cols(ternary_to_xy(.$p1, .$p2, .$p3)) %>%
  left_join(kw, by = "MAG") %>%
  left_join(taxonomy, by = "MAG")
write_tsv(mag_tern, file.path(OUT_DIR, "fig06_ternary_mags_coordinates_KW.tsv"))

# ---- Plot -------------------------------------------------------------------
gridlines <- make_gridlines(grid_levels)
triangle  <- tibble(x = c(0, 1, 0.5, 0), y = c(0, 0, sqrt(3) / 2, 0))
vertices  <- tibble(x = c(0, 1, 0.5), y = c(-0.05, -0.05, sqrt(3) / 2 + 0.05),
                    label = c("Cluster 1", "Cluster 2", "Cluster 3"))
sig <- filter(mag_tern, is_significant)

p <- ggplot() +
  geom_line(data = gridlines, aes(x, y, group = grp), colour = "grey85", linewidth = 0.3) +
  geom_path(data = triangle, aes(x, y), colour = "black", linewidth = 0.6) +
  geom_text(data = vertices, aes(x, y, label = label), fontface = "bold", size = (text_pt + 1) / .pt) +
  geom_point(data = filter(mag_tern, !is_significant), aes(x, y, size = total),
             colour = "grey82", alpha = 0.8) +
  geom_point(data = sig, aes(x, y, colour = order, size = total), alpha = 0.9) +
  geom_point(data = sig, aes(x, y, size = total), shape = 1, colour = "black",
             stroke = 0.9, show.legend = FALSE) +
  geom_text_repel(data = sig, aes(x, y, label = MAG), size = 1.6, fontface = "bold",
                  box.padding = 0.12, point.padding = 0.05, force = 0.5, max.overlaps = Inf,
                  min.segment.length = 0.2, segment.color = "grey60", segment.size = 0.2, seed = 1) +
  coord_fixed(clip = "off") +
  scale_size_continuous(trans = "log10", range = c(1, 5), name = "Mean TPM\n(iron uptake genes)") +
  guides(colour = guide_legend(title = "Orders", override.aes = list(size = 3), ncol = 1, order = 1),
         size   = guide_legend(order = 2, override.aes = list(colour = "grey50"))) +
  theme_void(base_size = text_pt) +
  theme(legend.title    = element_text(face = "bold", size = text_pt - 0.5),
        legend.text     = element_text(size = text_pt - 1.5),
        legend.key.size = unit(0.42, "cm"),
        plot.margin     = margin(10, 10, 10, 10))

save_figure(p, "fig06_ternary_mags", width_cm = 18, height_cm = 15)
