# =============================================================================
# fig02_iron_categories.R
# Figure 2. Expression of iron-related functional genes at each station and
# depth: summed TPM of iron transport, siderophore (iron-chelating peptide)
# biosynthesis and iron storage genes (values in Table S2).
#
# Input : FILES$iron_categories  one row per sample; columns "Sample" + one
#                                column per category (TPM)
# Output: output/fig02_iron_categories.{pdf,png,jpg}
# =============================================================================
source("R/00_setup.R")

categories <- c("Iron transport", "Iron-chelating peptide biosynthesis", "Iron storage")
colours    <- c("#A84A2A", "#2F7FC1", "#EDB8A0")

# ---- Data -------------------------------------------------------------------
tab <- read.delim(FILES$iron_categories, sep = "\t", check.names = FALSE)
names(tab) <- trimws(gsub("\ufeff", "", names(tab)))
missing <- setdiff(c("Sample", categories), names(tab))
if (length(missing)) stop("Columns not found: ", paste(missing, collapse = ", "))

dat <- tab %>%
  pivot_longer(all_of(categories), names_to = "category", values_to = "TPM") %>%
  mutate(station  = factor(station_of(Sample), levels = samples$station),
         transect = samples$transect[match(as.character(station), samples$station)],
         category = factor(category, levels = categories))

if (anyNA(dat$station)) {
  print(unique(dat$Sample[is.na(dat$station)]))
  stop("Sample names not recognised (see above)")
}

# Thin vertical lines between stations (every two samples: 10 and 40 m)
separators <- dat %>%
  distinct(transect, station) %>%
  count(transect) %>%
  mutate(x = map(n, ~ seq(2.5, .x - 0.5, by = 2))) %>%
  unnest(x)

# ---- Plot -------------------------------------------------------------------
p <- ggplot(dat, aes(station, TPM, fill = category)) +
  geom_vline(data = separators, aes(xintercept = x), colour = "grey85", linewidth = 0.4) +
  geom_col(position = position_dodge(width = 0.8), width = 0.8) +
  facet_grid(. ~ transect, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = setNames(colours, categories), name = NULL) +
  scale_x_discrete(labels = station_label) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.03))) +
  labs(x = NULL, y = "TPM") +
  theme_classic(base_size = 10) +
  theme(axis.text.x        = element_text(angle = 90, vjust = 0.5, hjust = 1, colour = "black"),
        axis.text.y        = element_text(colour = "black"),
        axis.title.y       = element_text(face = "bold"),
        panel.grid.major.y = element_line(colour = "grey92"),
        panel.spacing.x    = unit(1.2, "lines"),
        strip.background   = element_blank(),
        strip.text         = element_text(face = "bold", size = 10),
        legend.position    = "top",
        legend.text        = element_text(size = 9),
        legend.key.size    = unit(0.35, "cm"),
        legend.margin      = margin(0, 0, 0, 0))

save_figure(p, "fig02_iron_categories", width_cm = 18, height_cm = 9)
