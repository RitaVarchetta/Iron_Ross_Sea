# =============================================================================
# fig04_environmental_fingerprint.R
# Figure 4. Environmental characteristics of the three sample clusters.
# Values are median z-scores per cluster (variables standardised across all
# 30 samples; phytoplankton abundances log10(x + 1)-transformed first).
# Dots mark clusters that differ from the remaining samples
# (Mann-Whitney test, one cluster vs the rest, p < 0.05).
# Also: PERMANOVA of the environmental variables among clusters (text).
#
# Output: output/fig04_environmental_fingerprint.{pdf,png,jpg}
#         output/fig04_environmental_fingerprint.tsv
# =============================================================================
source("R/00_setup.R")
suppressPackageStartupMessages(library(vegan))

var_groups <- list(
  "Phytoplankton"               = c("Pseudo.nitzschia.spp.", "Fragilariopsis", "Corethron.spp.",
                                    "Navicula.spp.", "Phaeocystis.spp."),
  "Biomass and\norganic matter" = c("Chlorophyll_a", "POC", "DOC", "POCPN"),
  "Iron chemistry"              = c("dFe", "pFe", "Fe", "Ligands", "Free_ligands", "logKFeL")
)
variables <- unlist(var_groups, use.names = FALSE)
group_of  <- setNames(rep(names(var_groups), lengths(var_groups)), variables)

# ---- Data -------------------------------------------------------------------
meta <- read_metadata()
missing <- setdiff(variables, names(meta))
if (length(missing)) stop("Columns not found: ", paste(missing, collapse = ", "))

ids <- sample_id(rownames(meta))
if (anyNA(ids)) stop("Unrecognised samples: ", paste(rownames(meta)[is.na(ids)], collapse = ", "))
cl <- factor(samples$cluster[match(ids, samples$id)])
print(table(cl))                                         # expected 8 / 5 / 17

X <- meta[, variables] %>% mutate(across(everything(), as.numeric))
X[phyto_vars] <- log10(X[phyto_vars] + 1)
Z <- as.data.frame(scale(X))                             # mean 0, SD 1 across all samples

# ---- Median z-score per cluster and one-vs-rest tests -----------------------
tab <- expand_grid(variable = variables, Cluster = levels(cl)) %>%
  rowwise() %>%
  mutate(median = median(Z[[variable]][cl == Cluster], na.rm = TRUE),
         p      = wilcox.test(Z[[variable]][cl == Cluster], Z[[variable]][cl != Cluster],
                              exact = FALSE, correct = TRUE)$p.value) %>%
  ungroup() %>%
  mutate(sig       = p < 0.05,
         label     = paste0(sprintf("%+.2f", median), ifelse(sig, " \u2022", "")),
         txt_col   = ifelse(abs(median) > 0.75, "white", "#222222"),
         Group     = factor(group_of[variable], levels = names(var_groups)),
         variable  = factor(variable, levels = rev(variables)))

n_cl <- table(cl)
tab$Cluster_lab <- factor(paste0("Cluster ", tab$Cluster, "\n(n = ", n_cl[tab$Cluster], ")"),
                          levels = paste0("Cluster ", levels(cl), "\n(n = ", n_cl, ")"))

write_tsv(tab %>% select(Group, variable, Cluster, median, p, sig),
          file.path(OUT_DIR, "fig04_environmental_fingerprint.tsv"))

# ---- PERMANOVA on z-scores (Euclidean distance) -----------------------------
set.seed(1)
ok <- complete.cases(Z)
print(adonis2(dist(Z[ok, ]) ~ cl[ok], permutations = 9999))

# ---- Heatmap ----------------------------------------------------------------
group_lines <- tibble(Group = factor(names(var_groups), levels = names(var_groups)),
                      n     = lengths(var_groups))

p <- ggplot(tab, aes(x = Cluster_lab, y = variable, fill = median)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = label, colour = txt_col,
                fontface = ifelse(sig, "bold", "plain")), size = 3.6) +
  scale_colour_identity() +
  geom_segment(data = group_lines, aes(x = 3.62, xend = 3.62, y = 0.6, yend = n + 0.4),
               inherit.aes = FALSE, colour = "#888888", linewidth = 0.5) +
  coord_cartesian(clip = "off") +
  scale_fill_distiller(palette = "RdBu", direction = -1,
                       limits = c(-1.2, 1.2), oob = scales::squish,
                       breaks = c(-1, -0.5, 0, 0.5, 1),
                       name = "below average   \u2190   median z-score   \u2192   above average") +
  scale_x_discrete(position = "top", expand = c(0, 0)) +
  scale_y_discrete(labels = parse_var_labels, expand = c(0, 0)) +
  facet_grid(rows = vars(Group), scales = "free_y", space = "free_y") +
  guides(fill = guide_colourbar(title.position = "bottom", title.hjust = 0.5,
                                barwidth = unit(9, "cm"), barheight = unit(0.35, "cm"))) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x.top  = element_text(face = "bold", colour = "black"),
        axis.text.y      = element_text(colour = "black"),
        panel.grid       = element_blank(),
        panel.spacing.y  = unit(0.25, "lines"),
        strip.text.y     = element_text(angle = 0, hjust = 0, face = "bold", colour = "#444444",
                                        margin = margin(l = 12)),
        strip.background = element_blank(),
        legend.position  = "bottom",
        legend.title     = element_text(size = 9))

save_figure(p, "fig04_environmental_fingerprint", width_cm = 16.5, height_cm = 20)
