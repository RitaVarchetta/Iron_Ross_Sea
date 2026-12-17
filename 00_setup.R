# =============================================================================
# 00_setup.R
# Shared settings, sample table, cluster definitions and helper functions.
# Every figure script sources this file first.
#
# Run all scripts from the repository root (open the .Rproj file in RStudio,
# or setwd() to the repository folder).
# =============================================================================

suppressPackageStartupMessages(library(tidyverse))

# ---- Paths ------------------------------------------------------------------
DATA_DIR <- "data"
OUT_DIR  <- "output"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# Input files (see data/README.md for the expected format of each file)
FILES <- list(
  mapping            = file.path(DATA_DIR, "long_mapping_file_tutto.tsv"),      # gene-level TPM table
  ko_roles           = file.path(DATA_DIR, "iron_acquisition_ko_roles_v2.tsv"), # KO -> iron pathway
  metadata           = file.path(DATA_DIR, "phyto_metadata.csv"),               # environmental data
  transport_by_taxon = file.path(DATA_DIR, "taxa_ferro_trasporto.csv"),         # sample x taxon TPM (RDA)
  iron_categories    = file.path(DATA_DIR, "iron_categories_tpm.tsv"),          # TPM per functional category
  lca_orders         = file.path(DATA_DIR, "lca_ordini_trasporto.tsv")          # LCA order x sample TPM
)

# ---- Samples ----------------------------------------------------------------
# 30 metatranscriptomes: transects D, H, B; stations from offshore to coast; 10 and 40 m.
# The row order below is the plotting order used in all figures.
samples <- tribble(
  ~id,       ~station,
  "IBIZA01", "d3-10", "IBIZA02", "d3-40", "IBIZA03", "d2-10", "IBIZA04", "d2-40",
  "IBIZA05", "d1-10", "IBIZA06", "d1-40", "IBIZA07", "d-10",  "IBIZA09", "d-40",
  "IBIZA10", "h6-10", "IBIZA11", "h6-40", "IBIZA12", "h5-10", "IBIZA13", "h5-40",
  "IBIZA14", "h4-10", "IBIZA15", "h4-40", "IBIZA16", "h3-10", "IBIZA17", "h3-40",
  "IBIZA18", "h2-10", "IBIZA19", "h2-40", "IBIZA20", "h1-10", "IBIZA21", "h1-40",
  "IBIZA22", "h-10",  "IBIZA24", "h-40",  "IBIZA25", "b3-10", "IBIZA26", "b3-40",
  "IBIZA27", "b2-10", "IBIZA28", "b2-40", "IBIZA29", "b1-10", "IBIZA30", "b1-40",
  "IBIZA31", "b-10",  "IBIZA33", "b-40"
)

# Sample clusters (Ward.D2 clustering of Hellinger-transformed iron-transport
# expression, k = 3; recomputed and checked in fig03_rda.R)
cluster_members <- list(
  "1" = c("IBIZA01", "IBIZA02", "IBIZA03", "IBIZA05", "IBIZA12", "IBIZA17", "IBIZA20", "IBIZA21"),
  "2" = c("IBIZA04", "IBIZA06", "IBIZA09", "IBIZA13", "IBIZA15"),
  "3" = c("IBIZA07", "IBIZA10", "IBIZA11", "IBIZA14", "IBIZA16", "IBIZA18", "IBIZA19",
          "IBIZA22", "IBIZA24", "IBIZA25", "IBIZA26", "IBIZA27", "IBIZA28", "IBIZA29",
          "IBIZA30", "IBIZA31", "IBIZA33")
)

samples <- samples %>%
  mutate(transect = factor(paste("Transect", toupper(substr(station, 1, 1))),
                           levels = c("Transect D", "Transect H", "Transect B")),
         depth    = as.integer(sub(".*-", "", station)),
         cluster  = factor(stack(cluster_members)$ind[match(id, stack(cluster_members)$values)],
                           levels = names(cluster_members)))
stopifnot(!anyNA(samples$cluster))

# Three samples whose read files do not carry the IBIZAxx code
sample_aliases <- c(
  "IBIZA-D-T01-RNA-P2_non_rRNA_R1.fq.gz TPM" = "IBIZA07",
  "IBIZA-H-T01-RNA-P2_non_rRNA_R1.fq.gz TPM" = "IBIZA22",
  "IBIZA-B-T01-RNA-P2_non_rRNA_R1.fq.gz TPM" = "IBIZA31"
)

# ---- Helper functions -------------------------------------------------------

# Station code ("d3-10") from any sample name: "St.d3-10m", "IBIZA01-d3-10", "d3_10" ...
station_from_name <- function(x) {
  m <- str_match(tolower(x), "(?<![a-z0-9])([bdh]\\d?)[-_](10|40)(?![0-9])")
  ifelse(is.na(m[, 1]), NA_character_, paste0(m[, 2], "-", m[, 3]))
}

# IBIZAxx code from any sample name (alias, IBIZA code, or station name)
sample_id <- function(x) {
  x   <- trimws(x)
  out <- unname(sample_aliases[x])
  out <- coalesce(out, str_extract(x, "IBIZA\\d+"))
  coalesce(out, samples$id[match(station_from_name(x), samples$station)])
}

# Station code from any sample name (station in the name first, then IBIZA code)
station_of <- function(x) {
  coalesce(station_from_name(x), samples$station[match(sample_id(x), samples$id)])
}

# Axis label: "St. b3-40m"; stations without a number in upper case: "St. B-40m"
station_label <- function(st) {
  paste0("St. ", sub("^([bdh])-", "\\U\\1-", st, perl = TRUE), "m")
}

# Gene-level table (one row per gene x sample), with English column names
read_mapping <- function(path = FILES$mapping) {
  read_tsv(path, show_col_types = FALSE) %>%
    dplyr::rename(MAG = matches("^Nome"),
                  any_of(c(family = "famiglia", order = "ordine"))) %>%
    mutate(id = sample_id(Sample))
}

# Plot labels of the environmental variables (plotmath)
var_labels <- c(
  dFe                   = '"dFe"',
  Fe                    = 'Fe*minute',
  pFe                   = '"pFe"',
  Ligands               = '"Ligands"',
  Free_ligands          = '"Free ligands"',
  logKFeL               = 'log~italic(K)[Fe*minute*L]^minute',
  Pseudo.nitzschia.spp. = 'italic("Pseudo-nitzschia")',
  Phaeocystis.spp.      = 'italic("Phaeocystis")',
  Fragilariopsis        = 'italic("Fragilariopsis")',
  Corethron.spp.        = 'italic("Corethron")',
  Navicula.spp.         = 'italic("Navicula")',
  Chlorophyll_a         = 'Chl~italic(a)',
  DOC                   = '"DOC"',
  POC                   = '"POC"',
  POCPN                 = '"POC:PN"'
)
parse_var_labels <- function(x) {
  parse(text = ifelse(x %in% names(var_labels), var_labels[x], paste0('"', x, '"')))
}

# Phytoplankton abundances are log10(x + 1)-transformed in all analyses
phyto_vars <- c("Pseudo.nitzschia.spp.", "Phaeocystis.spp.", "Fragilariopsis",
                "Corethron.spp.", "Navicula.spp.")

# Environmental metadata (rows = samples), with an IBIZA id column
read_metadata <- function(path = FILES$metadata) {
  meta <- read.delim(path, sep = ";", row.names = 1, check.names = FALSE)
  names(meta)    <- trimws(names(meta))
  rownames(meta) <- trimws(rownames(meta))
  meta
}

# Save a figure at print size as vector PDF plus 600-dpi PNG and JPG
save_figure <- function(plot, name, width_cm, height_cm,
                        formats = c("pdf", "png", "jpg"), dpi = 600) {
  for (f in formats) {
    file <- file.path(OUT_DIR, paste0(name, ".", f))
    if (f == "pdf") {
      ggsave(file, plot, width = width_cm, height = height_cm, units = "cm",
             device = cairo_pdf, limitsize = FALSE)
    } else {
      ggsave(file, plot, width = width_cm, height = height_cm, units = "cm",
             dpi = dpi, bg = "white", limitsize = FALSE)
    }
  }
  message("Saved: ", paste(file.path(OUT_DIR, paste0(name, ".", formats)), collapse = ", "))
}
