#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(readxl)
  library(ggplot2)
  library(patchwork)
  library(sandwich)
  library(lmtest)
})

set.seed(20260710)

script_arg <- commandArgs(trailingOnly = FALSE)[grep("^--file=", commandArgs(trailingOnly = FALSE))][1]
script_path <- sub("^--file=", "", script_arg)
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
raw_dir <- file.path(root, "data", "raw", "external_validation")
processed_dir <- file.path(root, "data", "processed")
figure_dir <- file.path(root, "figures")
docs_dir <- file.path(root, "docs")
dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(docs_dir, recursive = TRUE, showWarnings = FALSE)

modules <- list(
  atrial_fibrotic_substrate_score = unique(c(
    "COL1A1", "COL1A2", "COL3A1", "POSTN", "FN1", "THBS2", "LUM", "DCN",
    "ACTA2", "TAGLN", "TGFBI", "CCN2", "MMP2", "TIMP1", "SERPINE1", "LOXL2"
  )),
  immune_adipose_border_score = c(
    "CD3D", "CD3E", "CD8A", "CD69", "PDCD1", "CCL5", "CXCL13", "CXCL9",
    "CXCL10", "IFNG", "GZMB", "LST1", "C1QA", "C1QB", "CD68", "TLR2",
    "TLR4", "IL1B", "NFKBIA"
  ),
  atrial_electrical_remodeling_score = c(
    "NPPA", "NPPB", "KCNN2", "KCNN3", "KCNJ2", "KCNJ5", "CACNA1C", "RYR2",
    "ATP2A2", "CAMK2D", "GJA1", "GJA5", "SCN5A", "HCN4", "PITX2", "TBX5",
    "ATRNL1", "MYH7"
  )
)

short_names <- c(
  atrial_fibrotic_substrate_score = "Fibrotic substrate",
  immune_adipose_border_score = "Immune-adipose border",
  atrial_electrical_remodeling_score = "Electrical remodelling"
)

parse_gencode <- function(gtf_path, cache_path) {
  if (file.exists(cache_path)) {
    return(fread(cache_path))
  }
  con <- gzfile(gtf_path, open = "rt")
  on.exit(close(con), add = TRUE)
  ids <- character()
  symbols <- character()
  repeat {
    lines <- readLines(con, n = 100000, warn = FALSE)
    if (!length(lines)) break
    lines <- lines[grepl("\tgene\t", lines, fixed = TRUE)]
    if (!length(lines)) next
    fields <- strsplit(lines, "\t", fixed = TRUE)
    attrs <- vapply(fields, `[`, character(1), 9)
    gene_id <- sub('.*gene_id "([^"]+)".*', "\\1", attrs)
    gene_name <- sub('.*gene_name "([^"]+)".*', "\\1", attrs)
    ids <- c(ids, sub("\\..*$", "", gene_id))
    symbols <- c(symbols, gene_name)
  }
  out <- unique(data.table(gene_id = ids, gene_symbol = symbols))
  fwrite(out, cache_path, sep = "\t")
  out
}

aggregate_counts_to_symbol <- function(count_dt, map_dt, mean_values = FALSE) {
  gene_col <- names(count_dt)[1]
  count_dt[[gene_col]] <- sub("\\..*$", "", count_dt[[gene_col]])
  count_dt <- merge(
    count_dt,
    map_dt,
    by.x = gene_col,
    by.y = "gene_id",
    all.x = FALSE,
    all.y = FALSE
  )
  numeric_cols <- setdiff(names(count_dt), c(gene_col, "gene_symbol"))
  mat <- as.matrix(count_dt[, ..numeric_cols])
  storage.mode(mat) <- "numeric"
  if (mean_values) {
    summed <- rowsum(mat, group = count_dt$gene_symbol, reorder = FALSE)
    denom <- as.numeric(table(factor(count_dt$gene_symbol, levels = rownames(summed))))
    summed / denom
  } else {
    rowsum(mat, group = count_dt$gene_symbol, reorder = FALSE)
  }
}

log_cpm <- function(counts) {
  lib <- colSums(counts)
  if (any(lib <= 0)) stop("A sample has a non-positive library size")
  log2(sweep(counts, 2, lib, "/") * 1e6 + 1)
}

gene_z_matrix <- function(expr) {
  keep <- apply(expr, 1, sd, na.rm = TRUE) > 0
  expr <- expr[keep, , drop = FALSE]
  z <- t(scale(t(expr)))
  z[!is.finite(z)] <- NA_real_
  z
}

score_modules <- function(expr, dataset, metadata) {
  z <- gene_z_matrix(expr)
  score_list <- lapply(names(modules), function(module_name) {
    present <- intersect(modules[[module_name]], rownames(z))
    if (length(present) < 3) stop(paste("Insufficient genes for", module_name, "in", dataset))
    data.frame(
      sample = colnames(z),
      score = colMeans(z[present, , drop = FALSE], na.rm = TRUE),
      module = module_name,
      n_genes = length(present),
      stringsAsFactors = FALSE
    )
  })
  scores <- bind_rows(score_list) %>%
    left_join(metadata, by = "sample") %>%
    mutate(dataset = dataset)
  coverage <- bind_rows(lapply(names(modules), function(module_name) {
    data.frame(
      dataset = dataset,
      module = module_name,
      gene = modules[[module_name]],
      present = modules[[module_name]] %in% rownames(z),
      stringsAsFactors = FALSE
    )
  }))
  list(scores = scores, coverage = coverage, z = z, expr = expr[rownames(z), , drop = FALSE])
}

hedges_g <- function(values, group) {
  af <- values[group == "AF"]
  sr <- values[group == "SR"]
  n1 <- length(af)
  n0 <- length(sr)
  df <- n1 + n0 - 2
  pooled <- sqrt(((n1 - 1) * var(af) + (n0 - 1) * var(sr)) / df)
  d <- (mean(af) - mean(sr)) / pooled
  correction <- 1 - 3 / (4 * df - 1)
  g <- correction * d
  se <- sqrt((n1 + n0) / (n1 * n0) + g^2 / (2 * df))
  c(g = g, se = se, lower = g - 1.96 * se, upper = g + 1.96 * se, n_af = n1, n_sr = n0)
}

robust_model <- function(data, covariates) {
  data <- data %>% mutate(AF = as.integer(condition == "AF"))
  formula_terms <- c("AF", covariates)
  fit <- lm(as.formula(paste("score ~", paste(formula_terms, collapse = " + "))), data = data)
  test <- coeftest(fit, vcov. = vcovHC(fit, type = "HC3"))
  row <- test["AF", ]
  df <- fit$df.residual
  data.frame(
    adjusted_beta = unname(row[1]),
    adjusted_se = unname(row[2]),
    adjusted_p = unname(row[4]),
    adjusted_lower = unname(row[1] - qt(0.975, df) * row[2]),
    adjusted_upper = unname(row[1] + qt(0.975, df) * row[2])
  )
}

compare_dataset <- function(scores, dataset_name, covariates) {
  scores %>%
    filter(.data$dataset == .env$dataset_name) %>%
    group_by(module) %>%
    group_modify(~ {
      dat <- .x
      effect <- hedges_g(dat$score, dat$condition)
      tt <- t.test(score ~ condition, data = dat)
      wt <- suppressWarnings(wilcox.test(score ~ condition, data = dat, exact = FALSE))
      adj <- robust_model(dat, covariates)
      data.frame(
        n_af = effect["n_af"],
        n_sr = effect["n_sr"],
        mean_af = mean(dat$score[dat$condition == "AF"]),
        mean_sr = mean(dat$score[dat$condition == "SR"]),
        hedges_g = effect["g"],
        hedges_se = effect["se"],
        hedges_lower = effect["lower"],
        hedges_upper = effect["upper"],
        welch_p = tt$p.value,
        wilcoxon_p = wt$p.value,
        adj
      )
    }) %>%
    ungroup() %>%
    mutate(dataset = dataset_name, .before = 1)
}

score_single_module <- function(z, genes) {
  present <- intersect(genes, rownames(z))
  colMeans(z[present, , drop = FALSE], na.rm = TRUE)
}

leave_one_gene_out <- function(scored, metadata, dataset, covariates) {
  bind_rows(lapply(names(modules), function(module_name) {
    present <- intersect(modules[[module_name]], rownames(scored$z))
    bind_rows(lapply(present, function(held_out) {
      tmp <- metadata
      tmp$score <- score_single_module(scored$z, setdiff(present, held_out))
      adj <- robust_model(tmp, covariates)
      data.frame(
        dataset = dataset,
        module = module_name,
        held_out_gene = held_out,
        adjusted_beta = adj$adjusted_beta,
        adjusted_p = adj$adjusted_p
      )
    }))
  }))
}

expression_matched_controls <- function(scored, metadata, dataset, iterations = 1000) {
  gene_means <- rowMeans(scored$expr, na.rm = TRUE)
  ranks <- rank(gene_means, ties.method = "average")
  bins <- pmin(10L, pmax(1L, ceiling(10 * ranks / length(ranks))))
  names(bins) <- rownames(scored$z)
  all_signature <- unique(unlist(modules))

  bind_rows(lapply(names(modules), function(module_name) {
    present <- intersect(modules[[module_name]], rownames(scored$z))
    observed <- hedges_g(score_single_module(scored$z, present), metadata$condition)["g"]
    random_g <- numeric(iterations)
    for (i in seq_len(iterations)) {
      candidates <- character()
      used <- character()
      for (gene in present) {
        pool <- names(bins)[bins == bins[gene] & !(names(bins) %in% c(all_signature, used))]
        if (!length(pool)) pool <- setdiff(names(bins), c(all_signature, used))
        pick <- sample(pool, 1)
        candidates <- c(candidates, pick)
        used <- c(used, pick)
      }
      random_score <- score_single_module(scored$z, candidates)
      random_g[i] <- hedges_g(random_score, metadata$condition)["g"]
    }
    data.frame(
      dataset = dataset,
      module = module_name,
      observed_hedges_g = observed,
      empirical_two_sided_p = (1 + sum(abs(random_g) >= abs(observed))) / (iterations + 1),
      empirical_percentile = mean(random_g <= observed),
      random_mean = mean(random_g),
      random_sd = sd(random_g),
      iterations = iterations
    )
  }))
}

meta_analyse <- function(effects) {
  effects %>%
    filter(dataset %in% c("CTSN", "GSE69890")) %>%
    group_by(module) %>%
    group_modify(~ {
      dat <- .x
      yi <- dat$hedges_g
      vi <- dat$hedges_se^2
      wi <- 1 / vi
      fixed <- sum(wi * yi) / sum(wi)
      fixed_se <- sqrt(1 / sum(wi))
      q <- sum(wi * (yi - fixed)^2)
      df <- length(yi) - 1
      c_term <- sum(wi) - sum(wi^2) / sum(wi)
      tau2 <- max(0, (q - df) / c_term)
      wr <- 1 / (vi + tau2)
      random <- sum(wr * yi) / sum(wr)
      random_se <- sqrt(1 / sum(wr))
      data.frame(
        dataset = "Random-effects meta-analysis",
        n_af = sum(dat$n_af),
        n_sr = sum(dat$n_sr),
        hedges_g = random,
        hedges_se = random_se,
        hedges_lower = random - 1.96 * random_se,
        hedges_upper = random + 1.96 * random_se,
        Q = q,
        Q_p = pchisq(q, df = df, lower.tail = FALSE),
        I2 = ifelse(q > 0, max(0, (q - df) / q) * 100, 0),
        tau2 = tau2,
        fixed_g = fixed,
        fixed_lower = fixed - 1.96 * fixed_se,
        fixed_upper = fixed + 1.96 * fixed_se
      )
    }) %>%
    ungroup()
}

gene_map <- parse_gencode(
  file.path(raw_dir, "gencode.v32.annotation.gtf.gz"),
  file.path(raw_dir, "gencode.v32.gene_map.tsv")
)

# CTSN left atrial appendage cohort: 31 AF and 31 SR samples.
ctsn_raw <- fread(file.path(raw_dir, "counts.ctsn.tsv"), check.names = FALSE)
ctsn_counts <- aggregate_counts_to_symbol(ctsn_raw, gene_map)
ctsn_meta <- fread(file.path(raw_dir, "meta.ctsn.tsv")) %>%
  transmute(sample, condition, sex = SEX)
ctsn_counts <- ctsn_counts[, ctsn_meta$sample, drop = FALSE]
ctsn_scored <- score_modules(log_cpm(ctsn_counts), "CTSN", ctsn_meta)

# GSE69890 left atrial appendage cohort: retain AF/AF and no-AF/SR samples.
jh_raw <- fread(file.path(raw_dir, "GSM1712025_raw_counts.txt.gz"), check.names = FALSE)
jh_counts <- aggregate_counts_to_symbol(jh_raw, gene_map)
jh_aa <- read.csv(gzfile(file.path(raw_dir, "GSM1712025_phenotypes_aa.txt.gz")), row.names = 1, check.names = FALSE)
jh_eu <- read.csv(gzfile(file.path(raw_dir, "GSM1712025_phenotypes_euro.txt.gz")), row.names = 1, check.names = FALSE)
jh_pheno <- as.data.frame(t(cbind(
  jh_aa[c("sexFemale", "AtrialRhythm"), ],
  jh_eu[c("sexFemale", "AtrialRhythm"), ]
)), stringsAsFactors = FALSE)
jh_pheno$sample <- rownames(jh_pheno)
jh_pheno$population <- ifelse(jh_pheno$sample %in% colnames(jh_aa), "African ancestry", "European ancestry")
jh_pheno$condition <- ifelse(
  jh_pheno$AtrialRhythm == "Yes AF/AF Rhythm", "AF",
  ifelse(jh_pheno$AtrialRhythm == "No AF/Sinus Rhythm", "SR", NA_character_)
)
jh_pheno$sex <- ifelse(as.numeric(jh_pheno$sexFemale) == 1, "Female", "Male")
jh_meta <- jh_pheno %>%
  filter(!is.na(condition), sample %in% colnames(jh_counts)) %>%
  select(sample, condition, sex, population)
jh_counts <- jh_counts[, jh_meta$sample, drop = FALSE]
jh_scored <- score_modules(log_cpm(jh_counts), "GSE69890", jh_meta)

# GSE135445 EAT RNA-seq cohort: six persistent AF and six SR samples.
eat_raw <- read_excel(file.path(raw_dir, "GSE135445_Expression_Gene.xlsx"), sheet = "gene_exp", skip = 8)
eat_sample_cols <- c("AGZ", "BYP", "LJ", "LSQ", "QP", "SHY", "SSF", "SYL", "THY", "XJQ", "XXX", "ZYQ")
eat_values <- as.matrix(eat_raw[, eat_sample_cols])
storage.mode(eat_values) <- "numeric"
eat_expr <- rowsum(eat_values, group = eat_raw$Gene_Name, reorder = FALSE)
eat_denom <- as.numeric(table(factor(eat_raw$Gene_Name, levels = rownames(eat_expr))))
eat_expr <- eat_expr / eat_denom
eat_meta <- data.frame(
  sample = eat_sample_cols,
  condition = ifelse(eat_sample_cols %in% c("LSQ", "QP", "SHY", "THY", "XXX", "ZYQ"), "AF", "SR"),
  stringsAsFactors = FALSE
)
eat_scored <- score_modules(log2(eat_expr + 1), "GSE135445_EAT", eat_meta)

all_scores <- bind_rows(ctsn_scored$scores, jh_scored$scores, eat_scored$scores)
all_coverage <- bind_rows(ctsn_scored$coverage, jh_scored$coverage, eat_scored$coverage)

effects <- bind_rows(
  compare_dataset(all_scores, "CTSN", c("sex")),
  compare_dataset(all_scores, "GSE69890", c("sex", "population")),
  compare_dataset(all_scores, "GSE135445_EAT", character())
)
meta_results <- meta_analyse(effects)

loo <- bind_rows(
  leave_one_gene_out(ctsn_scored, ctsn_meta, "CTSN", c("sex")),
  leave_one_gene_out(jh_scored, jh_meta, "GSE69890", c("sex", "population")),
  leave_one_gene_out(eat_scored, eat_meta, "GSE135445_EAT", character())
)

random_controls <- bind_rows(
  expression_matched_controls(ctsn_scored, ctsn_meta, "CTSN"),
  expression_matched_controls(jh_scored, jh_meta, "GSE69890"),
  expression_matched_controls(eat_scored, eat_meta, "GSE135445_EAT")
)

hill <- read_excel(file.path(raw_dir, "Hill2024_Supplementary_Data_4.xlsx"), sheet = "Sheet1") %>%
  filter(!is.na(logFC.CR)) %>%
  mutate(module = case_when(
    gene %in% modules$atrial_fibrotic_substrate_score ~ "atrial_fibrotic_substrate_score",
    gene %in% modules$immune_adipose_border_score ~ "immune_adipose_border_score",
    gene %in% modules$atrial_electrical_remodeling_score ~ "atrial_electrical_remodeling_score",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(module)) %>%
  select(gene, celltype, module, N.samples.grp1, N.samples.grp2, logFC.CR, adj.P.Val.CR)

fwrite(all_scores, file.path(processed_dir, "external_validation_sample_scores.tsv"), sep = "\t")
fwrite(all_coverage, file.path(processed_dir, "external_validation_gene_coverage.tsv"), sep = "\t")
fwrite(effects, file.path(processed_dir, "external_validation_effects.tsv"), sep = "\t")
fwrite(meta_results, file.path(processed_dir, "external_validation_meta_analysis.tsv"), sep = "\t")
fwrite(loo, file.path(processed_dir, "external_validation_leave_one_gene_out.tsv"), sep = "\t")
fwrite(random_controls, file.path(processed_dir, "external_validation_random_controls.tsv"), sep = "\t")
fwrite(hill, file.path(processed_dir, "hill2024_module_gene_overlap.tsv"), sep = "\t")

palette <- c(
  "CTSN" = "#1B4965",
  "GSE69890" = "#2A9D8F",
  "Random-effects meta-analysis" = "#111111",
  "GSE135445_EAT" = "#C14953"
)
module_order <- c(
  "atrial_fibrotic_substrate_score",
  "immune_adipose_border_score",
  "atrial_electrical_remodeling_score"
)

forest_data <- bind_rows(
  effects %>% filter(dataset %in% c("CTSN", "GSE69890")) %>%
    select(dataset, module, hedges_g, hedges_lower, hedges_upper),
  meta_results %>% select(dataset, module, hedges_g, hedges_lower, hedges_upper)
) %>%
  mutate(
    module_label = factor(short_names[module], levels = rev(unname(short_names[module_order]))),
    dataset = factor(dataset, levels = c("CTSN", "GSE69890", "Random-effects meta-analysis"))
  )

p_forest <- ggplot(forest_data, aes(x = hedges_g, y = module_label, colour = dataset, shape = dataset)) +
  geom_vline(xintercept = 0, colour = "#999999", linewidth = 0.5, linetype = 2) +
  geom_errorbar(aes(xmin = hedges_lower, xmax = hedges_upper), width = 0.18, linewidth = 0.7,
                orientation = "y", position = position_dodge(width = 0.55)) +
  geom_point(size = 2.6, position = position_dodge(width = 0.55)) +
  scale_colour_manual(values = palette) +
  labs(
    title = "b  Independent left-atrial cohorts",
    x = "Hedges' g (AF - SR)", y = NULL, colour = NULL, shape = NULL
  ) +
  theme_classic(base_size = 9) +
  theme(
    plot.title = element_text(face = "bold", size = 10),
    legend.position = "bottom",
    legend.text = element_text(size = 7)
  )

eat_effects <- effects %>%
  filter(dataset == "GSE135445_EAT") %>%
  mutate(module_label = factor(short_names[module], levels = rev(unname(short_names[module_order]))))
p_eat <- ggplot(eat_effects, aes(x = module_label, y = hedges_g)) +
  geom_hline(yintercept = 0, colour = "#999999", linewidth = 0.5, linetype = 2) +
  geom_errorbar(aes(ymin = hedges_lower, ymax = hedges_upper), width = 0.16, colour = palette["GSE135445_EAT"]) +
  geom_point(size = 3, colour = palette["GSE135445_EAT"]) +
  coord_flip() +
  labs(title = "c  Independent EAT cohort", x = NULL, y = "Hedges' g (AF - SR)") +
  theme_classic(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 10))

heat <- effects %>%
  mutate(
    dataset_label = recode(dataset, CTSN = "CTSN\n(n=62)", GSE69890 = "GSE69890\n(n=180)", GSE135445_EAT = "EAT\n(n=12)"),
    dataset_label = factor(dataset_label, levels = c("CTSN\n(n=62)", "GSE69890\n(n=180)", "EAT\n(n=12)")),
    module_label = factor(short_names[module], levels = unname(short_names[module_order]))
  )
p_heat <- ggplot(heat, aes(x = dataset_label, y = module_label, fill = adjusted_beta)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%+.2f\nP=%.3f", adjusted_beta, adjusted_p)), size = 2.45, lineheight = 0.9) +
  scale_fill_gradient2(low = "#34699A", mid = "white", high = "#C14953", midpoint = 0) +
  labs(title = "d  Covariate-adjusted contrasts", x = NULL, y = NULL, fill = "Adjusted beta") +
  theme_minimal(base_size = 9) +
  theme(
    plot.title = element_text(face = "bold", size = 10),
    panel.grid = element_blank(),
    axis.text.x = element_text(size = 7),
    axis.text.y = element_text(size = 8),
    legend.position = "right"
  )

random_plot <- random_controls %>%
  mutate(
    dataset_label = recode(dataset, CTSN = "CTSN", GSE69890 = "GSE69890", GSE135445_EAT = "EAT"),
    dataset_label = factor(dataset_label, levels = c("CTSN", "GSE69890", "EAT")),
    module_label = factor(short_names[module], levels = unname(short_names[module_order])),
    evidence = -log10(empirical_two_sided_p)
  )
p_random <- ggplot(random_plot, aes(x = dataset_label, y = module_label, fill = observed_hedges_g)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("P=%.3f", empirical_two_sided_p)), size = 2.45) +
  scale_fill_gradient2(low = "#34699A", mid = "white", high = "#C14953", midpoint = 0) +
  labs(title = "e  Matched random controls", x = NULL, y = NULL,
       fill = "Observed g") +
  theme_minimal(base_size = 9) +
  theme(
    plot.title = element_text(face = "bold", size = 10),
    panel.grid = element_blank(),
    axis.text.x = element_text(size = 7, angle = 28, hjust = 1),
    legend.position = "right"
  )

cohort_text <- data.frame(
  x = c(1, 2, 3, 4),
  y = 0.92,
  label = c(
    "Spatial discovery\nGSE261363\n4 patients, 48 ROIs",
    "Atrial validation\nCTSN + GSE69890\n242 samples",
    "EAT validation\nGSE135445\n12 samples",
    "Cell-state anchoring\nGSE238242 + GSE255612\n41 donors"
  )
)
p_design <- ggplot(cohort_text, aes(x, y, label = label)) +
  geom_segment(aes(x = 1, xend = 4, y = 1.18, yend = 1.18), linewidth = 0.8, colour = "#777777") +
  geom_point(aes(y = 1.18), shape = 21, size = 5.5, fill = c("#E9C46A", "#2A9D8F", "#C14953", "#457B9D"), colour = "white", stroke = 1.1) +
  geom_text(size = 2.8, lineheight = 0.95, fontface = "bold") +
  annotate("text", x = 0.55, y = 1.38, label = "a  Evidence architecture", hjust = 0, fontface = "bold", size = 3.5) +
  coord_cartesian(xlim = c(0.5, 4.5), ylim = c(0.68, 1.42), clip = "off") +
  theme_void()

middle_row <- p_forest + p_eat + plot_layout(widths = c(1.12, 1))
bottom_row <- p_heat + p_random + plot_layout(widths = c(1.08, 1))
figure <- p_design / middle_row / bottom_row +
  plot_layout(heights = c(0.65, 1.35, 1.35)) +
  plot_annotation(
    title = "Cross-cohort transfer of prespecified AF interface modules",
    theme = theme(plot.title = element_text(face = "bold", size = 12, hjust = 0.5))
  )

ggsave(file.path(figure_dir, "Figure_6_external_bulk_validation.png"), figure, width = 7.2, height = 8.2, dpi = 400, bg = "white")
ggsave(file.path(figure_dir, "Figure_6_external_bulk_validation.pdf"), figure, width = 7.2, height = 8.2, device = "pdf", bg = "white")
ggsave(file.path(figure_dir, "Figure_6_external_bulk_validation.tiff"), figure, width = 7.2, height = 8.2, dpi = 600, compression = "lzw", bg = "white")

loo_summary <- loo %>%
  group_by(dataset, module) %>%
  summarise(
    n_tests = n(),
    positive_fraction = mean(adjusted_beta > 0),
    negative_fraction = mean(adjusted_beta < 0),
    .groups = "drop"
  )

effect_lines <- effects %>%
  mutate(line = sprintf(
    "- %s, %s: n=%d AF/%d SR, Hedges' g %.2f (95%% CI %.2f to %.2f), adjusted beta %.2f, HC3 P=%.4g.",
    dataset, short_names[module], n_af, n_sr, hedges_g, hedges_lower, hedges_upper, adjusted_beta, adjusted_p
  )) %>%
  pull(line)

meta_lines <- meta_results %>%
  mutate(line = sprintf(
    "- %s: random-effects g %.2f (95%% CI %.2f to %.2f), I2 %.1f%%, Q-test P=%.4g.",
    short_names[module], hedges_g, hedges_lower, hedges_upper, I2, Q_p
  )) %>%
  pull(line)

report <- c(
  "# External cohort validation report",
  "",
  "## Design",
  "",
  "The four-patient GeoMx cohort remains the only spatial discovery dataset. To reduce dependence on that small cohort without overstating replication, the three prespecified modules were transferred without refitting to two independent left-atrial bulk RNA-seq cohorts (CTSN and GSE69890; 161 AF and 81 SR samples in total) and an independent EAT RNA-seq cohort (GSE135445; 6 persistent AF and 6 SR samples). Gene-wise z scores were averaged within each module. Primary external contrasts used sample-level Hedges' g and HC3-robust regression adjusted for sex, and for sex plus ancestry group in GSE69890.",
  "",
  "## Results",
  "",
  effect_lines,
  "",
  "## Two-cohort left-atrial meta-analysis",
  "",
  meta_lines,
  "",
  "## Robustness",
  "",
  paste0("- Leave-one-gene-out direction fractions: ", paste(sprintf(
    "%s/%s %.0f%% positive and %.0f%% negative",
    loo_summary$dataset, short_names[loo_summary$module],
    100 * loo_summary$positive_fraction, 100 * loo_summary$negative_fraction
  ), collapse = "; "), "."),
  "- Expression-matched random-module controls used 1,000 iterations per dataset and module; empirical values are in external_validation_random_controls.tsv.",
  "",
  "## Interpretation boundary",
  "",
  "These cohorts test cross-platform and cross-compartment generalization of the molecular modules, not replication of border-versus-distal spatial topology. The topology claim therefore remains discovery-level, whereas module-level AF association is evaluated in substantially larger independent cohorts. GSE255612 additionally provides cell-type-specific support for ATRNL1 within the electrical-remodelling module in 18 AF and 16 control donors.",
  ""
)
writeLines(report, file.path(docs_dir, "external_cohort_validation_report.md"))

cat("External validation complete\n")
cat(paste(effect_lines, collapse = "\n"), "\n")
cat(paste(meta_lines, collapse = "\n"), "\n")
