# =============================================================================
# fig03_rda.R
# Figure 3. Redundancy analysis (RDA) of iron-transport gene expression in
# relation to environmental variables, and all related statistics.
#
#   1. Data: Hellinger-transformed iron-transport TPM per taxon;
#      phytoplankton abundances log10(x + 1)-transformed
#   2. Variable selection: a priori exclusions, stepwise VIF < 10, forward
#      selection with the double stopping criterion of Blanchet et al. (2008)
#      (vegan::ordiR2step)
#   3. Final model DOC + Corethron + Fe' + POC + log K'Fe'L: R2, adjusted R2,
#      global, marginal and per-axis permutation tests, VIF
#   4. Variance partitioning (organic matter / iron chemistry / phytoplankton)
#      with partial RDAs testing each unique fraction
#   5. Sample clusters (Ward.D2 on Hellinger distances, k = 3) and PERMANOVA
#   6. Figure: samples coloured by cluster with 95% confidence ellipses;
#      solid arrows = model variables; dashed arrows = supplementary variables
#      fitted a posteriori with envfit (Chl a and Pseudo-nitzschia)
#
# All permutation tests: 9999 permutations, set.seed(123). The whole script
# takes a few minutes because of the permutations.
#
# Output: output/fig03_rda.{pdf,png,jpg}
#         output/fig03_selection_vif.csv, fig03_selection_steps.csv,
#         output/fig03_selection_not_selected.csv, fig03_spearman_candidates.csv
#         output/fig03_varpart.pdf, fig03_varpart_unique_effects.tsv
# =============================================================================
source("R/00_setup.R")
suppressPackageStartupMessages({
  library(vegan)
  library(ggrepel)
})

n_perm  <- 9999
vif_max <- 10
fmt_p   <- function(p) ifelse(p < 0.001, "< 0.001", sprintf("= %.3f", p))

# Candidate explanatory variables, by thematic block
blocks <- list(
  Phytoplankton = c("Pseudo.nitzschia.spp.", "Phaeocystis.spp.", "Fragilariopsis",
                    "Corethron.spp.", "Navicula.spp."),
  OrganicMatter = c("Chlorophyll_a", "DOC", "POC", "POCPN", "mh", "c2", "c3", "c4"),
  IronChemistry = c("Ligands", "Free_ligands", "Fe", "pFe", "dFe", "LdFe", "logKFeL")
)
vars_all <- unlist(blocks, use.names = FALSE)

# A priori exclusions:
#   Ligands        = Free_ligands + dFe (rho = 0.89 with Free_ligands)
#   Fragilariopsis redundant with Pseudo-nitzschia
drop_apriori <- c("Ligands", "Fragilariopsis")

# Final model (result of section 2) and supplementary variables for the figure
model_vars <- c("DOC", "Corethron.spp.", "Fe", "POC", "logKFeL")
suppl_vars <- c("Chlorophyll_a", "Pseudo.nitzschia.spp.")

# =============================================================================
# 1. Data
# =============================================================================
tpm <- read.csv(FILES$transport_by_taxon, sep = ";", row.names = 1, check.names = FALSE)
rownames(tpm) <- trimws(rownames(tpm))
meta <- read_metadata()

only_tpm  <- setdiff(rownames(tpm), rownames(meta))
only_meta <- setdiff(rownames(meta), rownames(tpm))
if (length(only_tpm) || length(only_meta)) {
  stop("Sample names differ between files. Only in TPM: ", paste(only_tpm, collapse = ", "),
       " | only in metadata: ", paste(only_meta, collapse = ", "))
}
meta <- meta[rownames(tpm), , drop = FALSE]                  # same sample order
stopifnot(identical(rownames(tpm), rownames(meta)))

missing <- setdiff(vars_all, names(meta))
if (length(missing)) stop("Variables not found in metadata: ", paste(missing, collapse = ", "))
if (anyNA(meta[, vars_all])) stop("Missing values in the candidate variables")

meta_t <- meta
meta_t[phyto_vars] <- log10(meta_t[phyto_vars] + 1)
tpm_hell <- decostand(tpm, method = "hellinger")
cat("Samples:", nrow(tpm_hell), "| taxa:", ncol(tpm_hell), "\n")

# =============================================================================
# 2. Variable selection
# =============================================================================
# 2a. Collinearity among candidates
cor_mat <- round(cor(meta_t[, vars_all], method = "spearman"), 2)
write.csv(cor_mat, file.path(OUT_DIR, "fig03_spearman_candidates.csv"))
cc <- which(abs(cor_mat) > 0.7 & upper.tri(cor_mat), arr.ind = TRUE)
pairs <- data.frame(var1 = rownames(cor_mat)[cc[, 1]], var2 = colnames(cor_mat)[cc[, 2]],
                    rho = cor_mat[cc])
cat("\nCandidate pairs with |rho| > 0.7:\n"); print(pairs[order(-abs(pairs$rho)), ], row.names = FALSE)

# 2b. Stepwise removal of the variable with the highest VIF
v <- setdiff(vars_all, drop_apriori)
repeat {
  vf <- vif.cca(rda(reformulate(v, response = "tpm_hell"), data = meta_t))
  if (max(vf) < vif_max) break
  cat("VIF: removing", names(which.max(vf)), "(", round(max(vf), 1), ")\n")
  v <- setdiff(v, names(which.max(vf)))
}
vars_clean <- v
vif_clean  <- vif.cca(rda(reformulate(vars_clean, "tpm_hell"), data = meta_t))
write.csv(data.frame(Variable = names(vif_clean), VIF = vif_clean),
          file.path(OUT_DIR, "fig03_selection_vif.csv"), row.names = FALSE)

# 2c. Forward selection (Blanchet et al., 2008)
f_full   <- reformulate(vars_clean, response = "tpm_hell")
mod_full <- rda(f_full, data = meta_t)
cat("\nAdjusted R2 of the full model:", round(RsquareAdj(mod_full)$adj.r.squared, 3), "\n")

mod0 <- rda(tpm_hell ~ 1, data = meta_t)
set.seed(123)
sel <- ordiR2step(mod0, scope = f_full, permutations = n_perm, trace = FALSE)
print(sel$anova)
write.csv(as.data.frame(sel$anova), file.path(OUT_DIR, "fig03_selection_steps.csv"))

vars_sel <- all.vars(formula(sel))[-1]
cat("\nSelected variables:", paste(vars_sel, collapse = " + "), "\n")
if (!setequal(vars_sel, model_vars)) {
  warning("Selected variables differ from model_vars: ", paste(vars_sel, collapse = " + "))
}

# 2d. Variables not selected, conditioned on the selected model
not_sel <- setdiff(vars_clean, vars_sel)
cond_tests <- do.call(rbind, lapply(not_sel, function(x) {
  f <- as.formula(paste("tpm_hell ~", x, "+ Condition(", paste(vars_sel, collapse = " + "), ")"))
  set.seed(123)
  a <- anova(rda(f, data = meta_t), permutations = n_perm)
  data.frame(Variable = x, F = a$F[1], p = a$`Pr(>F)`[1])
}))
print(cond_tests[order(cond_tests$p), ], row.names = FALSE)
write.csv(cond_tests, file.path(OUT_DIR, "fig03_selection_not_selected.csv"), row.names = FALSE)

# =============================================================================
# 3. Final model: explained variance and tests
# =============================================================================
mod <- rda(reformulate(model_vars, response = "tpm_hell"), data = meta_t)

r2 <- RsquareAdj(mod)
cat(sprintf("\nFinal model: R2 = %.3f (%.1f%%), adjusted R2 = %.3f\n",
            r2$r.squared, 100 * r2$r.squared, r2$adj.r.squared))

set.seed(123)
glob <- anova.cca(mod, permutations = how(nperm = n_perm))
print(glob)
cat(sprintf("-> F(%d,%d) = %.2f, p %s\n", glob$Df[1], glob$Df[2], glob$F[1], fmt_p(glob$`Pr(>F)`[1])))

cat("\nVIF:\n"); print(round(vif.cca(mod), 2))

set.seed(123)
cat("\nMarginal effect of each variable:\n")
print(anova.cca(mod, by = "margin", permutations = how(nperm = n_perm)))

cat("\nVariance per canonical axis:\n")
print(round(summary(mod)$concont$importance, 3))
set.seed(123)
print(anova.cca(mod, by = "axis", permutations = how(nperm = n_perm)))

# =============================================================================
# 4. Variance partitioning
# =============================================================================
var_groups <- list(
  "Organic matter" = c("DOC", "POC"),
  "Iron chemistry" = c("Fe", "logKFeL"),
  "Phytoplankton"  = c("Corethron.spp.")
)
X  <- lapply(var_groups, function(v) meta_t[, v, drop = FALSE])
vp <- varpart(tpm_hell, X[[1]], X[[2]], X[[3]])
cat("\nVariance partitioning:\n"); print(vp)

pdf(file.path(OUT_DIR, "fig03_varpart.pdf"), width = 6, height = 6)
plot(vp, digits = 2, Xnames = names(var_groups), bg = c("#8C6D46", "#457B9D", "#2A9D8F"))
dev.off()

# Unique effect of each group: partial RDA conditioned on the other two groups
unique_effects <- map_dfr(names(var_groups), function(g) {
  others <- setdiff(unlist(var_groups), var_groups[[g]])
  f <- as.formula(paste("tpm_hell ~", paste(var_groups[[g]], collapse = " + "),
                        "+ Condition(", paste(others, collapse = " + "), ")"))
  m <- rda(f, data = meta_t)
  set.seed(123)
  a <- anova.cca(m, permutations = how(nperm = n_perm))
  tibble(group = g, R2adj_unique = round(RsquareAdj(m)$adj.r.squared, 3),
         F = round(a$F[1], 2), df = paste0(a$Df[1], ",", a$Df[2]), p = a$`Pr(>F)`[1])
})
print(unique_effects)
write_tsv(unique_effects, file.path(OUT_DIR, "fig03_varpart_unique_effects.tsv"))

# =============================================================================
# 5. Sample clusters and PERMANOVA
# =============================================================================
d_hell   <- dist(tpm_hell)
hc       <- hclust(d_hell, method = "ward.D2")
clusters <- factor(cutree(hc, k = 3))
cat("\nCluster sizes:\n"); print(table(clusters))      # expected 8 / 5 / 17

ids <- sample_id(names(clusters))
if (!identical(as.character(clusters), as.character(samples$cluster[match(ids, samples$id)]))) {
  warning("Clusters differ from cluster_members in 00_setup.R (possibly only in numbering).")
}

set.seed(123)
perm <- adonis2(d_hell ~ clusters, permutations = n_perm)
print(perm)
cat(sprintf("-> PERMANOVA: R2 = %.2f, F = %.2f, p %s\n",
            perm$R2[1], perm$F[1], fmt_p(perm$`Pr(>F)`[1])))

# =============================================================================
# 6. Figure 3
# =============================================================================
pal <- c("1" = "#E41A1C", "2" = "#377EB8", "3" = "#4DAF4A")

# Scores (scaling 2)
sc <- scores(mod, display = c("sites", "bp"), scaling = 2)
df_sites <- data.frame(RDA1 = sc$sites[, 1], RDA2 = sc$sites[, 2],
                       Sample = rownames(sc$sites))
df_sites$Cluster <- clusters[df_sites$Sample]
df_sites$Label   <- station_label(station_of(df_sites$Sample))

arr <- data.frame(RDA1 = sc$biplot[, 1], RDA2 = sc$biplot[, 2],
                  Var = rownames(sc$biplot), Type = "Model variables")

# Supplementary variables fitted a posteriori
set.seed(123)
ef <- envfit(mod, meta_t[, suppl_vars, drop = FALSE], permutations = n_perm)
print(ef)
ef_sc <- scores(ef, display = "vectors")
arr <- rbind(arr, data.frame(RDA1 = ef_sc[, 1], RDA2 = ef_sc[, 2],
                             Var = rownames(ef_sc), Type = "Supplementary (envfit)"))

# Scale arrows to the extent of the sample scores
mul <- 0.85 * max(abs(as.matrix(df_sites[, 1:2]))) / max(abs(as.matrix(arr[, 1:2])))
arr$RDA1  <- arr$RDA1 * mul
arr$RDA2  <- arr$RDA2 * mul
arr$Label <- var_labels[arr$Var]

perc <- 100 * eigenvals(mod)[1:2] / mod$tot.chi

p <- ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey80", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey80", linewidth = 0.4) +
  stat_ellipse(data = df_sites, aes(RDA1, RDA2, fill = Cluster, colour = Cluster),
               geom = "polygon", type = "t", level = 0.95, alpha = 0.12,
               linetype = 2, linewidth = 0.5) +
  geom_point(data = df_sites, aes(RDA1, RDA2, fill = Cluster),
             shape = 21, size = 2.6, colour = "white", stroke = 0.5) +
  geom_text_repel(data = df_sites, aes(RDA1, RDA2, label = Label, colour = Cluster),
                  size = 2.7, fontface = "bold", max.overlaps = 40,
                  min.segment.length = 0.3, segment.size = 0.25,
                  box.padding = 0.25, show.legend = FALSE) +
  geom_segment(data = subset(arr, Type != "Model variables"),
               aes(x = 0, y = 0, xend = RDA1, yend = RDA2, linetype = Type),
               colour = "grey45", linewidth = 0.6, arrow = arrow(length = unit(0.18, "cm"))) +
  geom_segment(data = subset(arr, Type == "Model variables"),
               aes(x = 0, y = 0, xend = RDA1, yend = RDA2, linetype = Type),
               colour = "firebrick", linewidth = 0.8,
               arrow = arrow(length = unit(0.2, "cm"), type = "closed")) +
  geom_text_repel(data = arr, aes(RDA1 * 1.08, RDA2 * 1.08, label = Label),
                  parse = TRUE, size = 3.9, fontface = "bold",
                  colour = ifelse(arr$Type == "Model variables", "firebrick", "grey35"),
                  segment.colour = NA, bg.color = "white", bg.r = 0.15) +
  scale_fill_manual(values = pal, name = "Cluster") +
  scale_colour_manual(values = pal, guide = "none") +
  scale_linetype_manual(values = c("Model variables" = "solid",
                                   "Supplementary (envfit)" = "22"), name = NULL) +
  guides(linetype = guide_legend(override.aes = list(colour = c("firebrick", "grey45")))) +
  labs(x = sprintf("RDA1 (%.1f%%)", perc[1]), y = sprintf("RDA2 (%.1f%%)", perc[2])) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        axis.text        = element_text(colour = "black"),
        axis.title       = element_text(face = "bold"),
        legend.position  = "right")

save_figure(p, "fig03_rda", width_cm = 20, height_cm = 12)

cat("\nvegan version:", as.character(packageVersion("vegan")), "\n")
