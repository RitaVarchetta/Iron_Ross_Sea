# =============================================================================
# fig05_lca_orders.R
# Figure 5. Lowest common ancestor (LCA)-based taxonomic affiliation of
# iron-uptake transcripts at the order level (relative contribution, % TPM).
#
# Input : FILES$lca_orders  wide table: first column = order (taxon),
#                           one column per sample (TPM); unassigned rows
#                           named "Unclassified"
# Output: output/fig05_lca_orders.{pdf,png,jpg}, output/fig05_lca_orders.tsv
# =============================================================================
source("R/00_setup.R")

top_n        <- 25     # orders shown individually; the rest are pooled as "Other"
legend_title <- "Order"

# ---- Data (wide -> long) ----------------------------------------------------
tab <- read.delim(FILES$lca_orders, sep = "\t", check.names = FALSE)
names(tab) <- trimws(gsub("\ufeff", "", names(tab)))
names(tab)[1] <- "Taxon"

dat <- tab %>%
  pivot_longer(-Taxon, names_to = "Sample", values_to = "TPM") %>%
  mutate(Taxon    = trimws(as.character(Taxon)),
         Taxon    = ifelse(is.na(Taxon) | Taxon == "", "Unclassified", Taxon),
         TPM      = as.numeric(TPM),
         station  = factor(station_of(Sample), levels = samples$station),
         transect = samples$transect[match(as.character(station), samples$station)])

if (anyNA(dat$station)) {
  print(unique(dat$Sample[is.na(dat$station)]))
  stop("Sample names not recognised (see above)")
}

# ---- Percentages per sample and top-N orders --------------------------------
perc <- dat %>%
  group_by(transect, station, Taxon) %>%
  summarise(TPM = sum(TPM, na.rm = TRUE), .groups = "drop") %>%
  group_by(station) %>%
  mutate(perc = 100 * TPM / sum(TPM)) %>%
  ungroup()

top <- perc %>%
  filter(Taxon != "Unclassified") %>%
  group_by(Taxon) %>% summarise(m = mean(perc), .groups = "drop") %>%
  slice_max(m, n = top_n, with_ties = FALSE) %>% pull(Taxon)        # most abundant first

perc <- perc %>%
  mutate(Taxon = case_when(Taxon %in% top          ~ Taxon,
                           Taxon == "Unclassified" ~ "Unclassified",
                           TRUE                    ~ "Other")) %>%
  group_by(transect, station, Taxon) %>%
  summarise(perc = sum(perc), .groups = "drop") %>%
  mutate(Taxon = factor(Taxon, levels = c(top, "Other", "Unclassified")))

write_tsv(perc, file.path(OUT_DIR, "fig05_lca_orders.tsv"))

pal <- c("#1F77B4", "#FF7F0E", "#2CA02C", "#D62728", "#9467BD", "#8C564B",
         "#E377C2", "#17BECF", "#BCBD22", "#AEC7E8", "#FFBB78", "#98DF8A",
         "#FF9896", "#C5B0D5", "#C49C94", "#F7B6D2", "#9EDAE5", "#DBDB8D",
         "#393B79", "#637939", "#8C6D31", "#843C39", "#7B4173", "#3182BD",
         "#E6550D", "#31A354", "#756BB1", "#636363", "#FDD0A2", "#C7E9C0")
stopifnot(length(top) <= length(pal))
colours <- c(setNames(pal[seq_along(top)], top), Other = "grey70", Unclassified = "grey40")

# ---- Plot -------------------------------------------------------------------
p <- ggplot(perc, aes(station, perc, fill = Taxon)) +
  geom_col(width = 0.85, colour = "white", linewidth = 0.1) +
  facet_grid(. ~ transect, scales = "free_x", space = "free_x") +
  scale_x_discrete(labels = station_label) +
  scale_fill_manual(values = colours, name = legend_title) +
  scale_y_continuous(expand = c(0, 0), labels = function(x) paste0(x, "%")) +
  labs(x = NULL, y = "Relative contribution (% TPM)") +
  theme_classic(base_size = 10) +
  theme(axis.text.x      = element_text(angle = 90, vjust = 0.5, hjust = 1, colour = "black", size = 8),
        axis.text.y      = element_text(colour = "black", size = 8.5),
        axis.title.y     = element_text(face = "bold"),
        strip.background = element_blank(),
        strip.text       = element_text(face = "bold", size = 10),
        panel.spacing    = unit(0.6, "lines"),
        legend.position  = "bottom",
        legend.title     = element_text(face = "bold", size = 9),
        legend.text      = element_text(size = 8),
        legend.key.size  = unit(0.32, "cm"),
        legend.margin    = margin(0, 0, 0, 0)) +
  guides(fill = guide_legend(ncol = 4, title.position = "top"))

save_figure(p, "fig05_lca_orders", width_cm = 18, height_cm = 14)
