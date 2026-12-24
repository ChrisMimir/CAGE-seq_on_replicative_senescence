# ------------------------------------------------------------------------------
#Extended Data Figure S1A/B
# ------------------------------------------------------------------------------
# =============================================================================
# M1. HUVEC CAGE-seq analysis: SenMayo mean Z-score trajectory and formal statistical validation of the acceleration phase
#   1. Mean Z-score scoring (consistent with the HFF validation analysis)
#   2. Breakpoint scan (data-driven)
#   3. Two-phase segmented regression: rates / acceleration fold change / interaction P value
#   4. Bootstrap 95% CI for the breakpoint <-- Basis for 'bootstrap CI' in Methods
#   5. Linear/quadratic/Gompertz model comparison <-- Basis for 'AIC/BIC' in Methods
#   6. Main figure: trajectory and rate panels
#   7. Breakpoint tests for individual Hallmark pathways
# Input objects: eset ($counts with Entrez row names; $samples$group containing p03-p18) and sen
# =============================================================================

library(tidyverse)
library(broom)
library(patchwork)
# =============================================================================
# 1. SenMayo ssGSEA scoring (HUVEC; replaces Section 1 of the mean Z-score version)
# =============================================================================
library(GSVA)

sen_use <- intersect(sen, rownames(eset$counts))
cat("SenMayo 基因检出:", length(sen_use), "/", length(sen), "\n")

ssgsea_res <- gsva(ssgseaParam(exprData = eset$counts,
                               geneSets = list(SenMayo = sen_use)))

analysis_df <- tibble(
  Sample  = colnames(eset$counts),
  Class   = eset$samples$group,
  Passage = as.numeric(gsub("p0?", "", eset$samples$group)),
  Score   = as.numeric(ssgsea_res["SenMayo", ])
) %>% arrange(Passage)

print(analysis_df, n = 18)
# =============================================================================
# 2. Breakpoint scan (data-driven): iterate over internal passage points and select the point with the smallest interaction P value
# =============================================================================
pd_points  <- sort(unique(analysis_df$Passage))
candidates <- pd_points[pd_points > min(pd_points) & pd_points < max(pd_points)]
cat("候选断点:", candidates, "\n")

scan_breakpoint <- function(df, cands) {
  pmin <- min(df$Passage)
  map_dfr(cands, function(anchor) {
    pre <- df %>% filter(Passage <= anchor) %>%
      mutate(Phase = "Pre",   D = Passage - pmin)
    acc <- df %>% filter(Passage >= anchor) %>%
      mutate(Phase = "Accel", D = Passage - anchor)
    dat <- bind_rows(pre, acc) %>%
      mutate(Phase = factor(Phase, levels = c("Pre", "Accel")))
    fit <- lm(Score ~ D * Phase, data = dat)
    tibble(anchor = anchor,
           p_int  = summary(fit)$coefficients["D:PhaseAccel", "Pr(>|t|)"])
  })
}

scan_tbl <- scan_breakpoint(analysis_df, candidates)
print(scan_tbl)

anchor_pd <- scan_tbl$anchor[which.min(scan_tbl$p_int)]
cat("\n>>> 数据驱动断点: P", anchor_pd,
    "（交互项 p =", signif(min(scan_tbl$p_int), 3), "）\n")

# =============================================================================
# 3. Two-phase segmented regression: rates / acceleration fold change / interaction P value
# =============================================================================
fit_two_phase <- function(df, anchor) {
  pmin <- min(df$Passage)
  pre <- df %>% filter(Passage <= anchor) %>%
    mutate(Phase = "Pre",   D = Passage - pmin)
  acc <- df %>% filter(Passage >= anchor) %>%
    mutate(Phase = "Accel", D = Passage - anchor)
  dat <- bind_rows(pre, acc) %>%
    mutate(Phase = factor(Phase, levels = c("Pre", "Accel")))
  fit <- lm(Score ~ D * Phase, data = dat)
  cf  <- coef(fit)
  list(fit = fit, data = dat,
       rate_pre   = unname(cf["D"]),
       rate_accel = unname(cf["D"] + cf["D:PhaseAccel"]),
       p_int      = summary(fit)$coefficients["D:PhaseAccel", "Pr(>|t|)"])
}

tp <- fit_two_phase(analysis_df, anchor_pd)
rate_pre      <- tp$rate_pre
rate_accel    <- tp$rate_accel
fold_change   <- rate_accel / rate_pre
p_interaction <- tp$p_int
analysis_sub  <- tp$data

phase_levels <- c(paste0("P", min(pd_points), "-P", anchor_pd, " (Pre)"),
                  paste0("P", anchor_pd, "-P16 (Accel)"))

# =============================================================================
# 4. Bootstrap 95% CI for the breakpoint
#    (1000 resamples with replacement within passage groups, repeating the breakpoint scan each time)
# =============================================================================
set.seed(2026)
n_boot <- 1000

boot_anchors <- replicate(n_boot, {
  bdf <- analysis_df %>%
    group_by(Passage) %>%
    slice_sample(prop = 1, replace = TRUE) %>%
    ungroup()
  tb <- tryCatch(scan_breakpoint(bdf, candidates), error = function(e) NULL)
  if (is.null(tb)) NA_real_ else tb$anchor[which.min(tb$p_int)]
})

ci_break <- quantile(boot_anchors, c(0.025, 0.975), na.rm = TRUE)
cat("\n断点 bootstrap 95% CI: [ P", ci_break[1], ", P", ci_break[2], "]",
    "（", sum(!is.na(boot_anchors)), "次有效重抽样）\n")
cat("断点分布:\n")
print(table(boot_anchors))
cat(sprintf("断点位于 P12 的重抽样比例: %.1f%%\n",
            100 * mean(boot_anchors == 12, na.rm = TRUE)))

# =============================================================================
# 5. Model comparison: linear vs quadratic vs Gompertz (AIC/BIC)
# =============================================================================
fit_lin  <- lm(Score ~ Passage, data = analysis_df)
fit_quad <- lm(Score ~ poly(Passage, 2, raw = TRUE), data = analysis_df)

fit_gomp <- tryCatch(
  nls(Score ~ a * exp(-b * exp(-c * Passage)), data = analysis_df,
      start = list(a = max(analysis_df$Score) - min(analysis_df$Score) + 1,
                   b = 3, c = 0.2),
      control = nls.control(maxiter = 200)),
  error = function(e) { message("Gompertz 拟合未收敛: ", conditionMessage(e)); NULL })

model_cmp <- tibble(
  Model = c("Linear", "Quadratic", "Gompertz"),
  AIC   = c(AIC(fit_lin), AIC(fit_quad),
            if (!is.null(fit_gomp)) AIC(fit_gomp) else NA),
  BIC   = c(BIC(fit_lin), BIC(fit_quad),
            if (!is.null(fit_gomp)) BIC(fit_gomp) else NA)
) %>% mutate(dAIC = AIC - min(AIC, na.rm = TRUE))
print(model_cmp)

# Model curve comparison
pred_grid <- tibble(Passage = seq(min(pd_points), max(pd_points), length.out = 200)) %>%
  mutate(Linear    = predict(fit_lin, newdata = .),
         Quadratic = predict(fit_quad, newdata = .),
         Gompertz  = if (!is.null(fit_gomp)) predict(fit_gomp, newdata = .) else NA_real_)

p_models <- ggplot(analysis_df, aes(x = Passage, y = Score)) +
  geom_point(size = 2.2, color = "grey30") +
  geom_line(data = pred_grid, aes(y = Linear,    color = "Linear"),    linewidth = 0.9) +
  geom_line(data = pred_grid, aes(y = Quadratic, color = "Quadratic"), linewidth = 0.9) +
  {if (!is.null(fit_gomp))
    geom_line(data = pred_grid, aes(y = Gompertz, color = "Gompertz"), linewidth = 0.9)} +
  scale_color_manual(values = c("Linear" = "grey50", "Quadratic" = "#00AFBB",
                                "Gompertz" = "#F8766D")) +
  scale_x_continuous(breaks = pd_points) +
  labs(title = "Model comparison for SenMayo trajectory",
       subtitle = paste0("AIC: Linear = ", round(AIC(fit_lin), 1),
                         ", Quadratic = ", round(AIC(fit_quad), 1),
                         if (!is.null(fit_gomp))
                           paste0(", Gompertz = ", round(AIC(fit_gomp), 1)) else ""),
       x = "Passage", y = "SenMayo Score (mean Z-score)", color = NULL) +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold"), legend.position = "top")
print(p_models)

# =============================================================================
# 6. Main figure: Panel A trajectory + Panel B rates
# =============================================================================
points_df <- analysis_df %>%
  mutate(PhaseCol = if_else(Passage <= anchor_pd, "Pre", "Accel"))

max_score <- max(analysis_df$Score); min_score <- min(analysis_df$Score)
score_range <- max_score - min_score

p_panel_a <- ggplot() +
  annotate("rect", xmin = min(pd_points) - 0.5, xmax = anchor_pd,
           ymin = -Inf, ymax = Inf, fill = "#00AFBB", alpha = 0.08) +
  annotate("rect", xmin = anchor_pd, xmax = 16.5,
           ymin = -Inf, ymax = Inf, fill = "#F8766D", alpha = 0.08) +
  annotate("text", x = (min(pd_points) + anchor_pd) / 2,
           y = max_score + score_range * 0.05, label = "Pre-senescence",
           color = "#00AFBB", fontface = "bold", size = 3.8) +
  annotate("text", x = (anchor_pd + 16) / 2,
           y = max_score + score_range * 0.05, label = "Acceleration",
           color = "#F8766D", fontface = "bold", size = 3.8) +
  geom_smooth(data = analysis_sub %>% filter(Phase == "Pre"),
              aes(x = Passage, y = Score), method = "lm", se = TRUE,
              color = "#00AFBB", fill = "#00AFBB", alpha = 0.18) +
  geom_smooth(data = analysis_sub %>% filter(Phase == "Accel"),
              aes(x = Passage, y = Score), method = "lm", se = TRUE,
              color = "#F8766D", fill = "#F8766D", alpha = 0.18) +
  geom_point(data = points_df, aes(x = Passage, y = Score, color = PhaseCol),
             size = 2.8, alpha = 0.9) +
  geom_vline(xintercept = anchor_pd, linetype = "dashed", color = "grey40",
             linewidth = 0.5) +
  scale_color_manual(values = c("Pre" = "#00AFBB", "Accel" = "#F8766D")) +
  scale_x_continuous(breaks = pd_points) +
  coord_cartesian(ylim = c(min_score - score_range * 0.05,
                           max_score + score_range * 0.12)) +
  labs(title = "SenMayo Score Trajectory",
       subtitle = paste0("Score = mean Z-score of SenMayo genes; breakpoint P",
                         anchor_pd, " (data-driven), bootstrap 95% CI: P",
                         ci_break[1], "–P", ci_break[2]),
       x = "Passage", y = "SenMayo Score (mean Z-score)") +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(size = 9, color = "grey30"),
        axis.title = element_text(face = "bold"),
        axis.text = element_text(color = "black"),
        legend.position = "none")

rate_df <- data.frame(
  Phase = factor(phase_levels, levels = phase_levels),
  Rate  = c(rate_pre, rate_accel),
  Group = factor(c("Pre", "Accel"), levels = c("Pre", "Accel"))
)
max_rate <- max(rate_df$Rate); min_rate <- min(rate_df$Rate, 0)

p_panel_b <- ggplot(rate_df, aes(x = Phase, y = Rate, fill = Group)) +
  geom_hline(yintercept = 0, color = "grey40", linewidth = 0.4) +
  geom_col(width = 0.5, alpha = 0.85, color = "black", linewidth = 0.3) +
  scale_fill_manual(values = c("Pre" = "#00AFBB", "Accel" = "#F8766D")) +
  geom_text(aes(label = sprintf("%.4f / P", Rate),
                vjust = ifelse(rate_df$Rate >= 0, 1.5, -0.5)),
            color = ifelse(rate_df$Rate >= 0, "white", "black"),
            fontface = "bold", size = 3.5) +
  annotate("segment", x = 1, xend = 2, y = max_rate * 1.12, yend = max_rate * 1.12,
           linewidth = 0.6, arrow = arrow(ends = "both", length = unit(0.08, "inches"))) +
  annotate("text", x = 1.5, y = max_rate * 1.25,
           label = sprintf("%.2f-Fold Acceleration\n(Interaction p = %.2e)",
                           fold_change, p_interaction),
           fontface = "bold", size = 3.5, color = "#F8766D") +
  scale_y_continuous(limits = c(min(min_rate * 1.2, 0), max_rate * 1.45),
                     expand = c(0, 0)) +
  scale_x_discrete(labels = function(x) gsub(" (", "\n(", x, fixed = TRUE)) +
  labs(title = "Passage-Normalized Rate Comparison",
       x = NULL, y = "Rate (ΔZ-score / Passage)") +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12),
        axis.title = element_text(face = "bold"),
        axis.text = element_text(color = "black"),
        legend.position = "none")

print(p_panel_a + p_panel_b + plot_layout(widths = c(1.2, 1)))

cat("\n=========== HUVEC 结果摘要 ===========\n")
cat("评分: SenMayo mean Z-score（", nrow(sen_z), "个基因）\n")
cat("断点: P", anchor_pd, "（数据驱动；95% CI: P", ci_break[1], "-P", ci_break[2], "）\n")
cat(sprintf("Pre  速率: %+.4f ΔZ/P\n", rate_pre))
cat(sprintf("Accel速率: %+.4f ΔZ/P\n", rate_accel))
cat(sprintf("加速倍数 : %.2f-fold (interaction p = %.2e)\n", fold_change, p_interaction))


# =============================================================================
# GSE63577 longitudinal RNA-seq validation (standard RNA-seq workflow)
# QC/normalization: filterByExpr -> TMM -> logCPM (standard edgeR/limma workflow)
# Downstream: GESECA (Hallmark + SenMayo) and per-sample SenMayo ssGSEA trajectories
# =============================================================================

library(readxl)
library(tidyverse)
library(edgeR)
library(limma)
library(fgsea)
library(msigdbr)
library(GSEABase)
library(GSVA)
library(org.Hs.eg.db)
library(clusterProfiler)   # bitr

# =============================================================================
# 1. Read and combine data (as before)
# =============================================================================
f1 <- "C:/Users/Jiaqi/Documents/task/review/data/GSE63577_counts_rpkm_exvivo_jenage_data.xls"
f2 <- "C:/Users/Jiaqi/Documents/task/review/data/GSE63577_exVivo_counts_RPKMs_II.xls"

c1 <- read_excel(f1, sheet = "counts")
c2 <- read_excel(f2, sheet = "counts")
names(c2) <- trimws(names(c2))

sel1 <- grep("^HFF_PD|^MRC_5_PD", names(c1), value = TRUE)
sel2 <- grep("^HFF_PD|^MRC_5_PD", names(c2), value = TRUE)

counts_merged <- c1 %>%
  dplyr::select(ensembl_gene_id, external_gene_id, gene_biotype, all_of(sel1)) %>%
  left_join(c2 %>% dplyr::select(ensembl_gene_id, all_of(sel2)),
            by = "ensembl_gene_id")

sample_info <- tibble(Sample = c(sel1, sel2)) %>%
  mutate(
    CellLine = if_else(grepl("^HFF", Sample), "HFF", "MRC-5"),
    PD = as.numeric(str_extract(Sample, "(?<=PD)\\d+")),
    Group = str_remove(Sample, "_\\d+$")
  ) %>%
  arrange(CellLine, PD)

count_mat <- counts_merged %>%
  dplyr::select(all_of(sample_info$Sample)) %>%
  as.matrix()

# =============================================================================
# 2. Standard RNA-seq QC
# =============================================================================
# QC Figure 1: library sizes
tibble(Sample = colnames(count_mat), LibSize = colSums(count_mat)) %>%
  left_join(sample_info, by = "Sample") %>%
  ggplot(aes(x = reorder(Sample, PD), y = LibSize / 1e6, fill = CellLine)) +
  geom_col(color = "black", linewidth = 0.2) +
  facet_wrap(~ CellLine, scales = "free_x") +
  labs(x = NULL, y = "Library size (millions)", title = "QC: library sizes") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

# Construct the DGEList (filter before gene-level deduplication)
group_vec <- factor(sample_info$Group, levels = unique(sample_info$Group))
dge <- DGEList(counts = count_mat,
               genes = counts_merged[, c("ensembl_gene_id", "external_gene_id", "gene_biotype")],
               group = group_vec)

# Standard filtering with filterByExpr (threshold determined automatically from the group design; no top-N truncation)
keep <- filterByExpr(dge)
dge <- dge[keep, , keep.lib.sizes = FALSE]
cat("filterByExpr 后基因数:", nrow(dge), "\n")

# TMM normalization + logCPM (standard RNA-seq output)
dge <- calcNormFactors(dge, method = "TMM")
logCPM <- cpm(dge, log = TRUE, prior.count = 1)

# QC Figure 2: boxplots before and after normalization
par(mfrow = c(1, 2))
boxplot(log2(count_mat[keep, ] + 1), las = 2, cex.axis = 0.5,
        main = "Before TMM (log2 counts)", outline = FALSE)
boxplot(logCPM, las = 2, cex.axis = 0.5,
        main = "After TMM (logCPM)", outline = FALSE)
par(mfrow = c(1, 1))

# QC Figure 3: PCA (samples should separate mainly by PD/cell line, with no outlier samples)
pca <- prcomp(t(logCPM), scale. = FALSE)
var_exp <- round(100 * summary(pca)$importance[2, 1:2], 1)
as.data.frame(pca$x[, 1:2]) %>%
  mutate(Sample = rownames(.)) %>%
  left_join(sample_info, by = "Sample") %>%
  ggplot(aes(x = PC1, y = PC2, color = PD, shape = CellLine)) +
  geom_point(size = 3) +
  scale_color_viridis_c() +
  labs(x = paste0("PC1 (", var_exp[1], "%)"),
       y = paste0("PC2 (", var_exp[2], "%)"),
       title = "QC: PCA of logCPM") +
  theme_classic(base_size = 11)

# =============================================================================
# 3. Symbol -> Entrez (deduplicate: retain the row with the highest mean logCPM for each Entrez ID)
# =============================================================================
id_map <- bitr(dge$genes$external_gene_id,
               fromType = "SYMBOL", toType = "ENTREZID", OrgDb = odb)

expr_df <- as.data.frame(logCPM) %>%
  mutate(external_gene_id = dge$genes$external_gene_id,
         mean_expr = rowMeans(logCPM)) %>%
  inner_join(id_map, by = c("external_gene_id" = "SYMBOL")) %>%
  group_by(ENTREZID) %>%
  slice_max(mean_expr, n = 1, with_ties = FALSE) %>%
  ungroup()

E <- as.matrix(expr_df[, sample_info$Sample])
rownames(E) <- expr_df$ENTREZID
cat("映射到 Entrez 的基因数:", nrow(E), "\n")

# =============================================================================
# 4. Gene sets: Hallmark + SenMayo
# =============================================================================
pathwaysDF <- msigdbr(species = "Homo sapiens", category = "H")
pathways <- split(as.character(pathwaysDF$entrez_gene), pathwaysDF$gs_name)

gmt.file <- "C:/Users/Jiaqi/Documents/Code/R/aging/SAUL_SEN_MAYO.v2023.2.Hs.gmt"
sen <- gmtPathways(gmt.file)
sen <- bitr(sen$SAUL_SEN_MAYO, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = odb)
sen <- as.character(sen$ENTREZID)

# =============================================================================
# 5. GESECA (using logCPM, run separately for each cell line)
# =============================================================================
run_geseca <- function(cellline) {
  idx <- sample_info$CellLine == cellline
  E_sub <- E[, idx]
  grp <- factor(sample_info$Group[idx], levels = unique(sample_info$Group[idx]))
  
  set.seed(1)
  gesecaRes <- geseca(pathways, E_sub, minSize = 15, maxSize = 500, eps = 0)
  cat("\n=====", cellline, ": top pathways =====\n")
  print(head(gesecaRes, 10))
  
  print(plotCoregulationProfile(pathway = sen, E = E_sub, conditions = grp) +
          ggtitle(paste0(cellline, ": SenMayo coregulation across PD")))
  
  print(plotGesecaTable(gesecaRes |> head(10), pathways, E = E_sub,
                        colors = c("#00AFBB", "#FFFFFF", "#F8766D")) +
          ggtitle(paste0(cellline, ": top-10 Hallmark pathways")))
  
  invisible(gesecaRes)
}

geseca_hff  <- run_geseca("HFF")
geseca_mrc5 <- run_geseca("MRC-5")

# =============================================================================
# 6. Per-sample SenMayo ssGSEA trajectories (key validation plot for assessing sigmoidal/accelerated patterns)
# =============================================================================
sen_list <- list(SenMayo = sen)
ssgsea_scores <- gsva(ssgseaParam(exprData = E, geneSets = sen_list))

traj_df <- tibble(
  Sample = colnames(ssgsea_scores),
  Score = as.numeric(ssgsea_scores["SenMayo", ])
) %>%
  left_join(sample_info, by = "Sample")

print(traj_df, n = 30)

# Trajectory plots: cell lines side by side, with points + mean lines + LOESS trends
ggplot(traj_df, aes(x = PD, y = Score)) +
  geom_smooth(method = "loess", se = TRUE, color = "#F8766D",
              fill = "#F8766D", alpha = 0.15, linewidth = 0.9, span = 0.9) +
  geom_line(stat = "summary", fun = mean, color = "grey40",
            linetype = "dashed", linewidth = 0.7) +
  geom_point(aes(color = CellLine), size = 2.5, alpha = 0.85) +
  facet_wrap(~ CellLine, scales = "free_x") +
  scale_color_manual(values = c("HFF" = "#00AFBB", "MRC-5" = "#7E6148")) +
  labs(x = "Population Doubling (PD)", y = "SenMayo score (ssGSEA)",
       title = "SenMayo trajectory across population doublings",
       subtitle = "logCPM (TMM) input; red curve = LOESS fit") +
  theme_classic(base_size = 11) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))

# =============================================================================
# 7. Preliminary quantitative assessment of nonlinearity: AIC comparison of linear vs quadratic models (formal breakpoint testing in M1)
# =============================================================================
traj_df %>%
  group_by(CellLine) %>%
  group_modify(~ {
    fit_lin <- lm(Score ~ PD, data = .x)
    fit_quad <- lm(Score ~ poly(PD, 2, raw = TRUE), data = .x)
    tibble(
      AIC_linear = round(AIC(fit_lin), 1),
      AIC_quadratic = round(AIC(fit_quad), 1),
      prefer_quadratic = AIC(fit_quad) < AIC(fit_lin) - 2,   # Only consider substantial evidence when delta AIC > 2
      quad_term_p = signif(summary(fit_quad)$coefficients[3, 4], 3)
    )
  }) %>%
  print()


#----------------------
#---------------FIG S1C-------------------------
# ------------------------------------------------------------------------------
# 1. Load the required R packages
# ------------------------------------------------------------------------------
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(tidyverse)
library(SummarizedExperiment)

# ------------------------------------------------------------------------------
# 2. Extract data from the CAGE-seq core object RSE and aggregate to the gene level
# ------------------------------------------------------------------------------
rse_tss <- subset(RSE, clusterType == "TSS")

# Check and complete Symbol annotations
if (!"symbol" %in% colnames(rowData(rse_tss))) {
  if ("geneID" %in% colnames(rowData(rse_tss))) {
    rowData(rse_tss)$symbol <- mapIds(
      odb, 
      keys = as.character(rowData(rse_tss)$geneID), 
      column = "SYMBOL", 
      keytype = "ENTREZID"
    )
  }
}

rse_rowdata <- as.data.frame(rowData(rse_tss))
target_genes <- c("SERPINE1", "CDKN1A", "CCL2", "GPNMB", "CXCL8", "CDKN2A", "ICAM1", "SELE","LMNB1", "MKI67") # Add or remove genes as needed

# Filter rows containing the target genes
target_idx <- which(rse_rowdata$symbol %in% target_genes)
selected_tss_rse <- rse_tss[target_idx, ]
selected_symbols <- rowData(selected_tss_rse)$symbol

# Extract the TPM expression matrix
raw_tpm_matrix <- assay(selected_tss_rse, "TPM")

# ------------------------------------------------------------------------------
# Key modification 1: sum expression across multiple TSSs by gene Symbol (sum TPM per gene)
# ------------------------------------------------------------------------------
gene_tpm_df <- as.data.frame(raw_tpm_matrix) %>%
  mutate(Gene_Symbol = selected_symbols) %>%
  group_by(Gene_Symbol) %>%
  summarise(across(everything(), sum, .names = "{col}")) # Sum TSS expression for each gene

# Convert to a matrix with gene Symbols as row names
gene_tpm_matrix <- as.matrix(gene_tpm_df %>% column_to_rownames("Gene_Symbol"))

# ------------------------------------------------------------------------------
# 3. Extract samples and order by passage (P3 -> P18)
# ------------------------------------------------------------------------------
sample_info <- as.data.frame(colData(selected_tss_rse)) %>%
  rownames_to_column("Sample_ID") %>%
  mutate(
    Passage_num = as.numeric(gsub("p0?", "", Class)),
    Passage = paste0("P", Passage_num)
  ) %>%
  arrange(Passage_num)

# Reorder columns by passage
gene_tpm_sorted <- gene_tpm_matrix[, sample_info$Sample_ID, drop = FALSE]

# ------------------------------------------------------------------------------
# Key modification 2: apply row Z-score normalization to gene-level expression
# ------------------------------------------------------------------------------
scaled_gene_expr <- t(scale(t(gene_tpm_sorted)))

# ------------------------------------------------------------------------------
# 4. Construct the heatmap (minimalist style without redundant axes or duplicate left annotation strips)
# ------------------------------------------------------------------------------
all_passages <- unique(sample_info$Passage)

# 1. Top passage annotation (Viridis gradient)
passage_col_palette <- colorRampPalette(c("#440154", "#31688E", "#35B779", "#FDE725"))(length(all_passages))
names(passage_col_palette) <- all_passages

column_ha <- HeatmapAnnotation(
  Passage = factor(sample_info$Passage, levels = all_passages),
  col = list(Passage = passage_col_palette),
  annotation_name_gp = gpar(fontsize = 9, fontface = "bold"),
  show_annotation_name = TRUE,
  annotation_legend_param = list(
    Passage = list(
      direction = "horizontal",
      title_position = "topleft",
      nrow = 1
    )
  )
)

# 2. Heatmap color scale (cyan-white-red Morandi palette, matching panel f)
col_fun <- colorRamp2(
  c(-2, 0, 2), 
  c("#1BB7B5", "#FFFFFF", "#FA7875")
)

# 3. Draw the final gene heatmap
ht <- Heatmap(
  scaled_gene_expr,
  name = "Row Z-score",
  col = col_fun,
  
  rect_gp = gpar(col = "white", lwd = 0.5), # Very thin white separators
  border = TRUE,                            # Black outer border
  
  top_annotation = column_ha,
  
  cluster_columns = FALSE, # Preserve the passage time axis
  cluster_rows = TRUE,     # Cluster genes
  
  show_row_names = TRUE,   # Show gene Symbols only, without coordinates/chromosome information
  show_column_names = FALSE,
  
  column_title = "Senescent Marker Expression Dynamics",
  
  row_title_gp = gpar(fontsize = 10, fontface = "bold"),
  column_title_gp = gpar(fontsize = 11, fontface = "bold"),
  row_names_gp = gpar(fontsize = 9, fontface = "plain"), # Set gene names in italics according to academic conventions
  
  # Configure the expression legend to display horizontally
  heatmap_legend_param = list(
    direction = "horizontal",
    title_position = "topleft",
    legend_width = unit(4, "cm"),
    title_gp = gpar(fontsize = 9, fontface = "bold"),
    labels_gp = gpar(fontsize = 8)
  )
)

# Draw the heatmap and place the legends at the bottom
draw(
  ht, 
  heatmap_legend_side = "bottom", 
  annotation_legend_side = "bottom",
  merge_legend = TRUE,
  padding = unit(c(2, 2, 2, 10), "mm") # Reduce the original right margin now that row names are shorter
)

#——Figure S1E/F---------------
#——----------------------
# =============================================================================
# HFF (GSE63577) PD-normalized SenMayo aging-rate analysis (mean Z-score version)
# Scoring: Z-score each SenMayo gene, then average by sample (GESECA-compatible, absolute-expression scale)
# Breakpoint: PD64 (data-driven selection)
# Inputs: E (TMM logCPM matrix), sen (SenMayo Entrez vector), sample_info
# Output: display on screen only; do not write to disk
# =============================================================================

library(tidyverse)
library(broom)
library(patchwork)

# =============================================================================
# 1. Calculate SenMayo mean Z-score (HFF only)
# =============================================================================
hff_idx <- sample_info$CellLine == "HFF"
hff_samples <- sample_info$Sample[hff_idx]
E_hff <- E[, hff_samples]

sen_use <- intersect(sen, rownames(E_hff))
cat("SenMayo 基因检出:", length(sen_use), "/", length(sen), "\n")

# Z-score each gene across HFF samples, then average by sample
sen_z <- t(scale(t(E_hff[sen_use, ])))
sen_z <- sen_z[complete.cases(sen_z), ]   # Remove genes with no variation across samples (sd = 0 produces NA)

analysis_df <- tibble(
  Sample = colnames(sen_z),
  PD = sample_info$PD[match(Sample, hff_samples)],
  Score = colMeans(sen_z, na.rm = TRUE)
) %>%
  arrange(PD)

print(analysis_df)

# =============================================================================
# 2. Construct two-phase data with PD64 as the shared anchor
# =============================================================================
anchor_pd <- 64
pd_points <- sort(unique(analysis_df$PD))

pre_df <- analysis_df %>%
  filter(PD <= anchor_pd) %>%
  mutate(Phase = "Pre",   Delta_PD = PD - min(pd_points))

accel_df <- analysis_df %>%
  filter(PD >= anchor_pd) %>%
  mutate(Phase = "Accel", Delta_PD = PD - anchor_pd)

phase_levels <- c(paste0("PD", min(pd_points), "-PD", anchor_pd, " (Pre)"),
                  paste0("PD", anchor_pd, "-PD", max(pd_points), " (Accel)"))

analysis_sub <- bind_rows(pre_df, accel_df) %>%
  mutate(Phase = factor(if_else(Phase == "Pre", phase_levels[1], phase_levels[2]),
                        levels = phase_levels))

# Deduplicate anchor points for the scatter plot (plot the anchor only once)
points_df <- analysis_df %>%
  mutate(PhaseCol = if_else(PD <= anchor_pd, "Pre", "Accel"))

# =============================================================================
# 3. Statistics: phase-specific rates, fold change, and interaction P value
# =============================================================================
fit_interaction <- lm(Score ~ Delta_PD * Phase,
                      data = bind_rows(pre_df, accel_df) %>%
                        mutate(Phase = factor(Phase, levels = c("Pre", "Accel"))))
model_summary <- summary(fit_interaction)
coef_vals <- coef(fit_interaction)

rate_pre   <- unname(coef_vals["Delta_PD"])
rate_accel <- unname(rate_pre + coef_vals["Delta_PD:PhaseAccel"])
fold_change <- rate_accel / rate_pre
p_interaction <- model_summary$coefficients["Delta_PD:PhaseAccel", "Pr(>|t|)"]

rate_df <- data.frame(
  Phase = phase_levels,
  Rate = c(rate_pre, rate_accel),
  Group = factor(c("Pre", "Accel"), levels = c("Pre", "Accel"))
)

# =============================================================================
# 4. Panel A: PD trajectory + phase shading + phase-specific 95% CIs
# =============================================================================
max_score <- max(analysis_df$Score)
min_score <- min(analysis_df$Score)
score_range <- max_score - min_score

p_panel_a <- ggplot() +
  annotate("rect", xmin = min(pd_points) - 2, xmax = anchor_pd,
           ymin = -Inf, ymax = Inf, fill = "#00AFBB", alpha = 0.08) +
  annotate("rect", xmin = anchor_pd, xmax = max(pd_points) + 2,
           ymin = -Inf, ymax = Inf, fill = "#F8766D", alpha = 0.08) +
  annotate("text", x = (min(pd_points) + anchor_pd) / 2,
           y = max_score + score_range * 0.05, label = "Pre-senescence",
           color = "#00AFBB", fontface = "bold", size = 3.8) +
  annotate("text", x = (anchor_pd + max(pd_points)) / 2,
           y = max_score + score_range * 0.05, label = "Acceleration",
           color = "#F8766D", fontface = "bold", size = 3.8) +
  geom_smooth(data = filter(analysis_sub, Phase == phase_levels[1]),
              aes(x = PD, y = Score), method = "lm", se = TRUE,
              color = "#00AFBB", fill = "#00AFBB", alpha = 0.18) +
  geom_smooth(data = filter(analysis_sub, Phase == phase_levels[2]),
              aes(x = PD, y = Score), method = "lm", se = TRUE,
              color = "#F8766D", fill = "#F8766D", alpha = 0.18) +
  geom_point(data = points_df, aes(x = PD, y = Score, color = PhaseCol),
             size = 2.8, alpha = 0.9) +
  geom_vline(xintercept = anchor_pd, linetype = "dashed", color = "grey40",
             linewidth = 0.5) +
  scale_color_manual(values = c("Pre" = "#00AFBB", "Accel" = "#F8766D")) +
  scale_x_continuous(breaks = pd_points) +
  coord_cartesian(ylim = c(min_score - score_range * 0.05,
                           max_score + score_range * 0.12)) +
  labs(title = "A. SenMayo Score Trajectory in HFF (GSE63577)",
       subtitle = paste0("Score = mean Z-score of SenMayo genes; ",
                         "breakpoint at PD", anchor_pd, " (data-driven)"),
       x = "Population Doubling (PD)",
       y = "SenMayo Score (mean Z-score)") +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(size = 9, color = "grey30"),
        axis.title = element_text(face = "bold"),
        axis.text = element_text(color = "black"),
        legend.position = "none")

# =============================================================================
# 5. Panel B: PD-normalized rate comparison + fold change
# =============================================================================
max_rate <- max(rate_df$Rate)
min_rate <- min(rate_df$Rate, 0)   # Handle a pre-phase slope close to zero or negative

p_panel_b <- ggplot(rate_df, aes(x = Phase, y = Rate, fill = Group)) +
  geom_hline(yintercept = 0, color = "grey40", linewidth = 0.4) +
  geom_col(width = 0.5, alpha = 0.85, color = "black", linewidth = 0.3) +
  scale_fill_manual(values = c("Pre" = "#00AFBB", "Accel" = "#F8766D")) +
  geom_text(aes(label = sprintf("%.4f / PD", Rate),
                vjust = ifelse(rate_df$Rate >= 0, 1.5, -0.5)),
            color = ifelse(rate_df$Rate >= 0, "white", "black"),
            fontface = "bold", size = 3.5) +
  annotate("segment", x = 1, xend = 2,
           y = max_rate * 1.12, yend = max_rate * 1.12,
           linewidth = 0.6, arrow = arrow(ends = "both", length = unit(0.08, "inches"))) +
  annotate("text", x = 1.5, y = max_rate * 1.25,
           label = sprintf("%.2f-Fold Acceleration\n(Interaction p = %.2e)",
                           fold_change, p_interaction),
           fontface = "bold", size = 3.5, color = "#F8766D") +
  scale_y_continuous(limits = c(min(min_rate * 1.2, 0), max_rate * 1.45),
                     expand = c(0, 0)) +
  scale_x_discrete(labels = function(x) gsub(" (", "\n(", x, fixed = TRUE)) +
  labs(title = "B. PD-Normalized Rate Comparison",
       x = NULL,
       y = "Rate (ΔZ-score / PD)") +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12),
        axis.title = element_text(face = "bold"),
        axis.text = element_text(color = "black"),
        legend.position = "none")

# =============================================================================
# 6. Combine output and summarize results
# =============================================================================
final_plot <- p_panel_a + p_panel_b + plot_layout(widths = c(1.2, 1))
print(final_plot)

cat("\n=========== 结果摘要 ===========\n")
cat("评分方式: SenMayo mean Z-score（", nrow(sen_z), "个基因）\n")
cat("转折点: PD", anchor_pd, "（数据驱动选择）\n")
cat(sprintf("Pre  速率: %+.4f ΔZ/PD (PD%d-PD%d)\n", rate_pre, min(pd_points), anchor_pd))
cat(sprintf("Accel速率: %+.4f ΔZ/PD (PD%d-PD%d)\n", rate_accel, anchor_pd, max(pd_points)))
cat(sprintf("加速倍数 : %.2f-fold (interaction p = %.2e)\n", fold_change, p_interaction))

#-------------------------------


#Extended Data Figure S2A
#--------------------------------------

# Step 1: Extract TPM and format the data
tpm_matrix <- assay(RSE, "TPM")

anno_df <- as.data.frame(rowData(RSE)) %>%
  rownames_to_column("cluster_id") %>%
  select(cluster_id, txType)

sample_info <- as.data.frame(colData(RSE)) %>%
  rownames_to_column("sample_name") %>%
  select(sample_name, Class)

tpm_long <- as.data.frame(tpm_matrix) %>%
  rownames_to_column("cluster_id") %>%
  pivot_longer(-cluster_id, names_to = "sample_name", values_to = "TPM") %>%
  left_join(anno_df, by = "cluster_id") %>%
  left_join(sample_info, by = "sample_name") %>%
  mutate(logTPM = log2(TPM + 1)) %>%
  filter(!is.na(txType))

# Step 2: Calculate mean expression by txType and Class
tpm_summary <- tpm_long %>%
  group_by(txType, Class) %>%
  summarise(mean_logTPM = mean(logTPM, na.rm = TRUE), .groups = "drop")

# Optional: ensure that the Class order is correct
tpm_summary$Class <- factor(tpm_summary$Class,
                            levels = c("p03", "p09", "p12", "p14", "p16", "p18"))

ggplot(tpm_summary, aes(x = Class, y = mean_logTPM, fill = Class)) +
  geom_col(color = "black", width = 0.7, alpha = 0.9) +
  facet_wrap(~ txType, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = c(
    "p03" = "#F8766D",
    "p09" = "#C49A00",
    "p12" = "#53B400",
    "p14" = "#00C1AA",
    "p16" = "#00B0F6",
    "p18" = "#A58AFF"
  )) +
  labs(x= "passage", y = expression("log2(TPM)")) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    axis.title = element_text(face = "bold"),
    strip.text = element_text(face = "bold", size = 13),
    panel.spacing = unit(1, "lines"),
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5)
  )

ggplot(tpm_summary, aes(x = Class, y = mean_logTPM, fill = Class)) +
  geom_col(width = 0.7, alpha = 0.9, 
           # 1. Correction: remove black borders
           color = NA) +
  facet_wrap(~ txType, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = c(
    "p03" = "#F8766D",
    "p09" = "#C49A00",
    "p12" = "#53B400",
    "p14" = "#00C1AA",
    "p16" = "#00B0F6",
    "p18" = "#A58AFF"
  )) +
  labs(x= "passage", y = expression("log2(TPM)")) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    axis.title = element_text(face = "bold"),
    # 2. Correction: remove the background/borders of facet titles
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 13),
    panel.spacing = unit(1, "lines"),
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5)
  )



#Extended Data Figure S2B
#Prepare TSS-TE data
TE <- read.table("C:/Users/Jiaqi/Documents/Code/R/aging/human_TE_TSS.txt",
                 header=TRUE, stringsAsFactors=FALSE, fill=TRUE, sep='\t')
head(TE)
TE$strand <- ifelse(TE$strand == "", "*", TE$strand)
TE_DE <- GRanges(
  seqnames = TE$chr,
  ranges = IRanges(start = TE$start, end = TE$end),
  strand = TE$strand,
  type = TE$type,
  transposon  = TE$transposon,
  gene_id = TE$gene_id,
  gene_name = TE$gene_name)
head(TE_DE)

TERSE <- RSE

normalized_counts <- counts(dds, normalized = TRUE)


assay(TERSE, "size_factor_normalized_counts") <- normalized_counts

# Extract the normalized count matrix
expr_matrix <- assay(TERSE, "size_factor_normalized_counts")  # Replace with the appropriate assay name

# Extract group information
group_info <- colData(TERSE)$Class  # Group information
group_info <- factor(group_info)
average_exp <- apply(expr_matrix, 1, function(x) tapply(x, group_info, mean, na.rm = TRUE))

# Convert the mean expression matrix to a data frame
average_exp_df <- as.data.frame(t(average_exp)) 
# Add group names to the column names
colnames(average_exp_df) <- levels(group_info)
# Add mean expression values to rowData
rowData(TERSE)$average_exp <- average_exp_df

rowData(TERSE)$type <- "none"
rowData(TERSE)$transposon <- "none"
overlaps <- findOverlaps(rowRanges(RSE), TE_DE)

# Extract overlapping row indices
TERSE_hits <- queryHits(overlaps)
TE_DE_hits <- subjectHits(overlaps)

# Merge matched annotations (handle duplicate matches)
aggregated_type <- tapply(TE_DE$type[TE_DE_hits], TERSE_hits, paste, collapse = ",")
aggregated_transposon <- tapply(TE_DE$transposon[TE_DE_hits], TERSE_hits, paste, collapse = ",")

# Align annotation information to TERSE rows
aligned_type <- rep("none", nrow(TERSE))
aligned_transposon <- rep("none", nrow(TERSE))

# Update annotations by index
aligned_type[as.numeric(names(aggregated_type))] <- aggregated_type
aligned_transposon[as.numeric(names(aggregated_transposon))] <- aggregated_transposon

# Add the aligned annotation information to rowData
rowData(TERSE)$type <- aligned_type
rowData(TERSE)$transposon <- aligned_transposon

# Check the results
head(rowData(TERSE))

TERSE <- TERSE[rowData(TERSE)$type != "none", ]

# Extract the normalized count matrix
expr_matrix <- assay(TERSE, "size_factor_normalized_counts")  # Replace with your normalized count matrix

# Extract group information
group_info <- colData(TERSE)$Class  # Replace with your group column

# Convert group information to a factor
group_info <- factor(group_info)

# Calculate total expression counts per group
total_expression <- colSums(expr_matrix)

# Summarize total counts by group
group_totals <- tapply(total_expression, group_info, sum)

# Convert to data frame format
group_totals_df <- data.frame(
  Class = names(group_totals),
  TotalExpression = as.numeric(group_totals)
)

ggplot(group_totals_df, aes(x = Class, y = TotalExpression)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  theme_minimal(base_size = 15) +
  labs(
    title = "Overall Transposable elements expression",
    x = "Class",
    y = "Total Expression"
  )

TEA <- TERSE
rowData(TEA)$transposon
te_blind <- DESeqDataSet(TEA, design = ~ 1)
# Use varianceStabilizingTransformation
te_blind <- varianceStabilizingTransformation(te_blind, blind = TRUE)

plotPCA(te_blind, "Class")

TEA_seqs <- TEA %>% 
  rowRanges() %>%
  swapRanges() %>%
  unstrand() %>%
  add(500) %>% 
  getSeq(bsg, names = .)
transposon_data <- rowData(TEA)$transposon

# Split with strsplit and pad missing values with NA
transposon_split <- lapply(strsplit(transposon_data, "\\|"), function(x) {
  if (length(x) < 3) {
    c(x, rep(NA, 3 - length(x)))  # If fewer than 3 elements, pad with NA
  } else {
    x[1:3]  # If 3 or more elements, retain only the first 3 columns
  }
})

transposon_split <- do.call(rbind, transposon_split)
# Name the split results as three columns
colnames(transposon_split) <- c("class", "family", "subfamily")

# Store the matrix directly in the transposon field
rowData(TEA)$transposon <- transposon_split
rowData(TEA)$transposon

# Get all transposon classes
transposon_classes <- unique(rowData(TEA)$transposon[, "class"])

calculate_transposon_matrix <- function(expr_matrix, group_info, transposon_classes, transposon_annotation) {
  # Initialize the results matrix
  result_matrix <- matrix(0, nrow = length(transposon_classes), ncol = length(levels(group_info)))
  rownames(result_matrix) <- transposon_classes
  colnames(result_matrix) <- levels(group_info)
  
  # Calculate weighted expression of each class by group
  for (group in levels(group_info)) {
    # Filter samples for the current group
    group_samples <- which(group_info == group)
    
    # Expression matrix for the current group
    group_expr <- expr_matrix[, group_samples]
    
    # Calculate total expression for each transposon class
    for (class in transposon_classes) {
      # Filter TSSs for the current class
      class_tss <- which(transposon_annotation == class)
      
      # Sum weighted expression
      result_matrix[class, group] <- sum(group_expr[class_tss, ], na.rm = TRUE)
    }
  }
  
  return(result_matrix)
}

# Extract the required data
expr_matrix <- assay(TEA, "size_factor_normalized_counts")  # Replace with the normalized count matrix
group_info <- factor(colData(TEA)$Class)  # Replace with group information
transposon_annotation <- rowData(TEA)$transposon[, "class"]  # Transposon class annotation

# Calculate the results matrix
transposon_matrix <- calculate_transposon_matrix(expr_matrix, group_info, transposon_classes, transposon_annotation)

head(transposon_matrix)

transposon_df <- as.data.frame(transposon_matrix)
transposon_df <- transposon_df %>%
  rownames_to_column(var = "class") %>%
  pivot_longer(cols = -class, names_to = "Group", values_to = "Expression")

# Draw the stacked bar chart
ggplot(transposon_df, aes(x = Group, y = Expression, fill = class)) +
  geom_bar(stat = "identity") +
  theme_minimal(base_size = 15) +
  scale_fill_brewer(palette = "Set3") +
  labs(
    title = "Transposon Class Expression",
    x = "Passage",
    y = "Expression (TPM)",
    fill = "Transposon Class"
  )

#-------------------------------
# Use the TPM matrix (or normalized counts)
tpm_matrix <- assay(TERSE, "TPM")  # Or size_factor_normalized_counts

# Extract sample information
sample_info <- as.data.frame(colData(TERSE)) %>%
  rownames_to_column("sample_name") %>%
  select(sample_name, Class)

# Extract annotation information (transposon and location type)
anno_df <- as.data.frame(rowData(TERSE)) %>%
  rownames_to_column("tss_id") %>%
  mutate(
    TE_class = sapply(strsplit(transposon, "\\|"), `[`, 1),
    TE_class = ifelse(is.na(TE_class) | TE_class == "", "none", TE_class)
  )

tpm_long <- as.data.frame(tpm_matrix) %>%
  rownames_to_column("tss_id") %>%
  pivot_longer(-tss_id, names_to = "sample_name", values_to = "TPM") %>%
  left_join(anno_df, by = "tss_id") %>%
  left_join(sample_info, by = "sample_name") %>%
  filter(TE_class != "none" & !is.na(txType) & !is.na(Class)) %>%
  mutate(logTPM = log2(TPM + 1))

te_summary <- tpm_long %>%
  group_by(txType, Class) %>%
  summarise(mean_logTPM = mean(logTPM, na.rm = TRUE),
            .groups = "drop")

# Ensure consistent Class order
te_summary$Class <- factor(te_summary$Class, 
                           levels = c("p03", "p09", "p12", "p14", "p16", "p18"))

# Match the PCA plot colors
my_cols <- c("p03" = "#F8766D","p09" = "#C49A00","p12" = "#53B400",
             "p14" = "#00C1AA","p16" = "#00B0F6","p18" = "#A58AFF")

ggplot(te_summary, aes(x = Class, y = mean_logTPM, fill = Class)) +
  geom_col(color = "black", width = 0.7, alpha = 0.9) +
  facet_wrap(~ txType, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = my_cols) +
  labs(
    title = "Transposable elements derived TSS by genomic location",
    x = "Cell passage",
    y = expression("mean log2(TPM)")
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title = element_text(face = "bold"),
    strip.text = element_text(face = "bold", size = 13),
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5)
  )


# ==============================================================================
# Fig S2A / S2B: add statistical tests (standalone code; does not modify Extended_fig.R)
# ==============================================================================
# Prerequisite: Extended_fig.R has been run, and RSE (S2A) and TEA (S2B) exist in the environment
# Statistical design:
#   S2A: use mean log2(TPM) per class within each biological replicate as the replicate value,
#        two-sided unpaired t tests for P16 vs P12 (also output P9 vs P3), with BH correction across 9 classes;
#        add brackets and significance annotations above P12-P16 in the figure.
#   S2B: sum expression per TE class within each replicate and log2-transform the values,
#        then apply the same t tests (BH correction across 4 classes); retain the stacked bars and
#        add asterisks above the P16 bars (for the LTR P16 vs P12 test); print the full P-value table for all four classes to the console.
# ==============================================================================

library(dplyr)
library(tidyr)
library(ggplot2)

sig_label <- function(p) {
  ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns")))
}
t_test_group <- function(df, value, class_col, g1, g2) {
  v1 <- df[[value]][df[[class_col]] == g1]
  v2 <- df[[value]][df[[class_col]] == g2]
  if (length(v1) < 2 || length(v2) < 2) return(NA_real_)
  t.test(v1, v2)$p.value
}

# ------------------------------------------------------------------------------
# SECTION A: Fig S2A (expression of 9 TSS classes across passages)
# ------------------------------------------------------------------------------

## 1. Reconstruct per-replicate data (independent variable names; do not affect original script objects)
s2a_long <- as.data.frame(assay(RSE, "TPM")) %>%
  rownames_to_column("cluster_id") %>%
  pivot_longer(-cluster_id, names_to = "sample_name", values_to = "TPM") %>%
  left_join(as.data.frame(rowData(RSE)) %>%
              rownames_to_column("cluster_id") %>%
              select(cluster_id, txType), by = "cluster_id") %>%
  left_join(as.data.frame(colData(RSE)) %>%
              rownames_to_column("sample_name") %>%
              select(sample_name, Class), by = "sample_name") %>%
  mutate(logTPM = log2(TPM + 1)) %>%
  filter(!is.na(txType))

s2a_levels <- c("p03", "p09", "p12", "p14", "p16", "p18")

## 2. Mean log2(TPM) for each class x replicate (corresponding to the original bar heights)
s2a_rep <- s2a_long %>%
  group_by(txType, Class, sample_name) %>%
  summarise(rep_mean = mean(logTPM, na.rm = TRUE), .groups = "drop")

## 3. Test P16 vs P12 and P9 vs P3 for each class, with BH correction
s2a_stats <- s2a_rep %>%
  group_by(txType) %>%
  summarise(p_acc = t_test_group(pick(everything()), "rep_mean", "Class", "p16", "p12"),
            p_pre = t_test_group(pick(everything()), "rep_mean", "Class", "p09", "p03"),
            .groups = "drop") %>%
  mutate(padj_acc = p.adjust(p_acc, method = "BH"),
         padj_pre = p.adjust(p_pre, method = "BH"),
         sig_acc  = sig_label(padj_acc),
         sig_pre  = sig_label(padj_pre))

cat("\n===== Fig S2A：各类 TSS 的组间 t 检验（BH 校正）=====\n")
print(s2a_stats, digits = 3)

## 4. Original plot data (overall mean for each class x passage)
s2a_summary <- s2a_long %>%
  group_by(txType, Class) %>%
  summarise(mean_logTPM = mean(logTPM, na.rm = TRUE), .groups = "drop") %>%
  mutate(Class = factor(Class, levels = s2a_levels))

## 5. Bracket and asterisk positions (P12-P16, x positions 3 and 5; spacing based on the value range of each class)
s2a_anno <- s2a_summary %>%
  group_by(txType) %>%
  summarise(ymax = max(mean_logTPM),
            ymin = min(mean_logTPM), .groups = "drop") %>%
  left_join(s2a_stats, by = "txType") %>%
  mutate(off  = 0.06 * (ymax - ymin) + 0.02 * ymax,  # Class-specific adaptive spacing
         y_br = ymax + off,          # Bracket height
         y_tx = y_br + 0.9 * off,    # Asterisk directly above the bracket
         x1 = 3, x2 = 5, xmid = 4)

## 6. Plot (same as the original, with brackets and annotations only)

## 6a. SEM for each class x passage (based on 3 biological replicates)
s2a_sem <- s2a_rep %>%
  group_by(txType, Class) %>%
  summarise(sem = sd(rep_mean, na.rm = TRUE) / sqrt(n()), .groups = "drop")

s2a_summary <- s2a_summary %>%
  left_join(s2a_sem, by = c("txType", "Class"))
p_s2a <- ggplot(s2a_summary, aes(x = Class, y = mean_logTPM, fill = Class)) +
  geom_col(width = 0.7, alpha = 0.9, color = NA) +
  geom_errorbar(data = s2a_summary,
                aes(x = Class, ymin = mean_logTPM - sem, ymax = mean_logTPM + sem),
                width = 0.3, linewidth = 0.3, color = "grey30") +
  facet_wrap(~ txType, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = c(
    "p03" = "#F8766D", "p09" = "#C49A00", "p12" = "#53B400",
    "p14" = "#00C1AA", "p16" = "#00B0F6", "p18" = "#A58AFF")) +
  geom_segment(data = s2a_anno,
               aes(x = x1, xend = x2, y = y_br, yend = y_br),
               inherit.aes = FALSE, linewidth = 0.4) +
  geom_segment(data = s2a_anno,
               aes(x = x1, xend = x1, y = y_br - off / 2, yend = y_br),
               inherit.aes = FALSE, linewidth = 0.4) +
  geom_segment(data = s2a_anno,
               aes(x = x2, xend = x2, y = y_br - off / 2, yend = y_br),
               inherit.aes = FALSE, linewidth = 0.4) +
  geom_text(data = s2a_anno,
            aes(x = xmid, y = y_tx, label = sig_acc),
            inherit.aes = FALSE, size = 3.5, fontface = "bold", vjust = 0) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.25))) +
  labs(x = "passage", y = expression("log2(TPM)"),
       subtitle = "Bracket: P16 vs P12, two-tailed unpaired t-test on replicate-level values, BH-adjusted across categories") +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    axis.title = element_text(face = "bold"),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 13),
    panel.spacing = unit(1, "lines"),
    legend.position = "none",
    plot.subtitle = element_text(size = 9, hjust = 0.5),
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5)
  )
print(p_s2a)
# ------------------------------------------------------------------------------
# SECTION B: Fig S2B (stacked bars for four TE classes, option A: only add asterisks, leave the original plot unchanged)
# ------------------------------------------------------------------------------

## 1. Total expression per TE class x replicate (consistent with the original stacked-bar composition)
s2b_expr <- assay(TEA, "size_factor_normalized_counts")
s2b_class <- rowData(TEA)$transposon[, "class"]
s2b_classes <- unique(s2b_class)
s2b_group <- factor(colData(TEA)$Class, levels = s2a_levels)

s2b_rep_mat <- sapply(s2b_classes, function(cl) {
  colSums(s2b_expr[which(s2b_class == cl), , drop = FALSE], na.rm = TRUE)
})
s2b_rep <- as.data.frame(s2b_rep_mat) %>%
  rownames_to_column("sample_name") %>%
  mutate(Class = s2b_group) %>%
  pivot_longer(-c(sample_name, Class), names_to = "TE_class", values_to = "Expression") %>%
  mutate(logExpr = log2(Expression + 1))

## 2. Test P16 vs P12 and P9 vs P3 separately for the four classes, with BH correction
s2b_stats <- s2b_rep %>%
  group_by(TE_class) %>%
  summarise(p_acc = t_test_group(pick(everything()), "logExpr", "Class", "p16", "p12"),
            p_pre = t_test_group(pick(everything()), "logExpr", "Class", "p09", "p03"),
            .groups = "drop") %>%
  mutate(padj_acc = p.adjust(p_acc, method = "BH"),
         padj_pre = p.adjust(p_pre, method = "BH"),
         sig_acc  = sig_label(padj_acc),
         sig_pre  = sig_label(padj_pre))

cat("\n===== Fig S2B：TE 各类的组间 t 检验（BH 校正）=====\n")
print(s2b_stats, digits = 3)

## 3. Original stacked-bar data (class sorted alphabetically to preserve the original stacking order)
s2b_df <- as.data.frame(s2b_matrix) %>%
  mutate(Group = levels(s2b_group)) %>%
  pivot_longer(-Group, names_to = "class", values_to = "Expression") %>%
  mutate(Group = factor(Group, levels = s2a_levels),
         class = factor(class, levels = sort(s2b_classes)))

## 4. Legend labels: class (P16 vs P12: significance)
s2b_lab <- s2b_stats %>%
  mutate(label = paste0(TE_class, " (P16 vs P12: ", sig_acc, ")"))
legend_labels <- setNames(s2b_lab$label, s2b_lab$TE_class)

## 5. Plot (theme, colors, and stacking same as the original; only the legend carries statistics)
p_s2b <- ggplot(s2b_df, aes(x = Group, y = Expression, fill = class)) +
  geom_bar(stat = "identity") +
  theme_minimal(base_size = 15) +
  scale_fill_brewer(
    palette = "Set3",
    labels = legend_labels[levels(s2b_df$class)],
    name = "Transposon Class"
  ) +
  labs(
    title = "Transposon Class Expression",
    subtitle = "In parentheses: two-tailed unpaired t-test on replicate-level sums (log2), BH-adjusted; ns, *P < 0.05, **P < 0.01, ***P < 0.001",
    x = "Passage",
    y = "Expression (TPM)"
  ) +
  theme(plot.subtitle = element_text(size = 8.5, hjust = 0.5),
        legend.text = element_text(size = 10))
print(p_s2b)

#------------------------------------
#------------------------------------

# ==============================================================================
# Fig S2E / S2F: statistical tests and plotting
# Extract the two passage contrasts directly from dds to avoid res_ovy being overwritten
# Display plots directly in RStudio; do not write to disk
# ==============================================================================

library(DESeq2)
library(dplyr)
library(tidyr)
library(ggplot2)

# ==============================================================================
# 1. General functions
# ==============================================================================

sig_label <- function(p) {
  ifelse(
    p < 0.001, "***",
    ifelse(
      p < 0.01, "**",
      ifelse(p < 0.05, "*", "ns")
    )
  )
}

test_2x2 <- function(tab) {
  if (any(tab < 5)) {
    fisher.test(tab)$p.value
  } else {
    chisq.test(tab)$p.value
  }
}

# ==============================================================================
# 2. Reconstruct Sharp/Broad data from differential-expression results and highTSSs
# ==============================================================================

compute_s2e <- function(de_table, highTSSs) {
  
  de <- as.data.frame(de_table)
  
  de_ids <- if ("row" %in% colnames(de)) {
    de$row
  } else {
    rownames(de)
  }
  
  ids <- rownames(highTSSs)
  shape <- as.character(rowData(highTSSs)$shape)
  
  if (is.null(ids) || is.null(de_ids)) {
    stop("TSS identifiers are missing.")
  }
  
  if (anyNA(shape)) {
    stop("Some highTSSs have no Sharp/Broad assignment.")
  }
  
  m <- match(ids, de_ids)
  
  cat(sprintf(
    "TSS identifier matching: %d/%d\n",
    sum(!is.na(m)),
    length(ids)
  ))
  
  # Prevent unmatched TSSs from being incorrectly assigned to NotDE
  if (anyNA(m)) {
    stop(
      "Some highTSSs were not found in the differential-expression table; ",
      "check identifiers before plotting."
    )
  }
  
  tibble(
    id = ids,
    shape = factor(shape, levels = c("Sharp", "Broad")),
    padj = de$padj[m],
    lfc = de$log2FoldChange[m]
  ) %>%
    mutate(
      dir = case_when(
        !is.na(padj) & padj < 0.05 & lfc > 0 ~ "Up",
        !is.na(padj) & padj < 0.05 & lfc < 0 ~ "Down",
        TRUE ~ "NotDE"
      )
    )
}

# ==============================================================================
# 3. Check the required objects
# ==============================================================================

if (!exists("dds") || !exists("RSE") || !exists("highTSSs")) {
  stop("dds, RSE and highTSSs must already exist in the R environment.")
}

if (!"Class" %in% colnames(colData(dds))) {
  stop(
    "The current dds has no Class variable. ",
    "Please use the dds generated from RSE in CAGE-seq_Analysis.R."
  )
}

required_groups <- c("p03", "p09", "p12", "p16")

if (!all(required_groups %in% unique(as.character(dds$Class)))) {
  stop("The current dds does not contain all required passage groups.")
}

if (!"shape" %in% colnames(rowData(highTSSs))) {
  stop(
    "highTSSs has no shape column. ",
    "Please run calcShape and the Sharp/Broad assignment first."
  )
}

# ==============================================================================
# 4. Extract differential-expression results for P9 vs P3 and P16 vs P12 separately
# ==============================================================================

get_phase_res <- function(numerator, denominator) {
  
  results(
    dds,
    contrast = c("Class", numerator, denominator),
    alpha = 0.05,
    independentFiltering = TRUE,
    tidy = TRUE
  ) %>%
    bind_cols(as.data.frame(rowData(RSE))) %>%
    as_tibble() %>%
    filter(clusterType == "TSS")
}

s2e_pre <- compute_s2e(
  get_phase_res("p09", "p03"),
  highTSSs
)

s2e_acc <- compute_s2e(
  get_phase_res("p16", "p12"),
  highTSSs
)

# Prevent accidental reuse of the same result for both phases
if (isTRUE(all.equal(s2e_pre$padj, s2e_acc$padj)) &&
    isTRUE(all.equal(s2e_pre$lfc, s2e_acc$lfc))) {
  stop("The two contrasts returned identical results; check the dds object.")
}

# ==============================================================================
# 5. Figure S2E: counts, percentages, and statistical tests
# ==============================================================================

count_tbl <- function(df, phase) {
  
  df %>%
    group_by(shape) %>%
    summarise(
      N = n(),
      Up = sum(dir == "Up"),
      Down = sum(dir == "Down"),
      NotDE = sum(dir == "NotDE"),
      .groups = "drop"
    ) %>%
    mutate(Phase = phase)
}

phase_levels <- c("(P9 vs P3)", "(P16 vs P12)")

s2e_counts <- bind_rows(
  count_tbl(s2e_pre, phase_levels[1]),
  count_tbl(s2e_acc, phase_levels[2])
)

cat("\n===== S2E counts and percentages =====\n")

print(
  s2e_counts %>%
    mutate(
      Up_pct = round(100 * Up / N, 1),
      Down_pct = round(100 * Down / N, 1),
      NotDE_pct = round(100 * NotDE / N, 1)
    )
)

# Compare Sharp vs Broad separately for each phase and direction
s2e_tests <- s2e_counts %>%
  group_by(Phase) %>%
  group_modify(~{
    
    sh <- .x[.x$shape == "Sharp", ]
    br <- .x[.x$shape == "Broad", ]
    
    tibble(
      Direction = c("Up", "Down"),
      p_value = c(
        test_2x2(matrix(
          c(
            sh$Up, sh$N - sh$Up,
            br$Up, br$N - br$Up
          ),
          nrow = 2
        )),
        test_2x2(matrix(
          c(
            sh$Down, sh$N - sh$Down,
            br$Down, br$N - br$Down
          ),
          nrow = 2
        ))
      )
    )
  }) %>%
  ungroup() %>%
  mutate(
    padj = p.adjust(p_value, method = "BH"),
    sig = sig_label(padj)
  )

cat("\n===== S2E Sharp vs Broad tests, BH-adjusted =====\n")
print(s2e_tests, digits = 3)

# ==============================================================================
# 6. Figure S2E: preserve the original layout and stacking order
# ==============================================================================

# Set the factor order to Up, Down, NotDE,
# After ggplot stacking: NotDE at the bottom, Down in the middle, and Up at the top
s2e_plot <- s2e_counts %>%
  mutate(
    Phase = factor(Phase, levels = phase_levels)
  ) %>%
  pivot_longer(
    cols = c(Up, Down, NotDE),
    names_to = "Dir",
    values_to = "Count"
  ) %>%
  mutate(
    Pct = Count / N,
    Dir = factor(Dir, levels = c("Up", "Down", "NotDE"))
  )

# Place phase-specific statistical text above the corresponding bars
s2e_anno <- s2e_tests %>%
  mutate(
    Phase = factor(Phase, levels = phase_levels)
  ) %>%
  group_by(Phase) %>%
  summarise(
    label = paste0(
      "Up: ", sig[Direction == "Up"], "\n",
      "Down: ", sig[Direction == "Down"]
    ),
    .groups = "drop"
  ) %>%
  mutate(
    x = as.numeric(Phase),
    y = 1.035
  )

p_s2e <- ggplot(
  s2e_plot,
  aes(x = Phase, y = Pct, fill = Dir)
) +
  geom_col(
    width = 0.65,
    color = "black",
    linewidth = 0.3
  ) +
  geom_text(
    aes(label = sprintf("%.1f%%", 100 * Pct)),
    position = position_stack(vjust = 0.5),
    color = "white",
    size = 3.2,
    fontface = "bold"
  ) +
  facet_wrap(~ shape) +
  geom_text(
    data = s2e_anno,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    size = 3.2,
    fontface = "bold",
    vjust = 0,
    lineheight = 0.95
  ) +
  scale_fill_manual(
    values = c(
      "Up" = "#F8766D",
      "Down" = "#00BFC4",
      "NotDE" = "grey85"
    ),
    breaks = c("Up", "Down", "NotDE"),
    labels = c("Up", "Down", "Not DE")
  ) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0, 1.22),
    expand = c(0, 0),
    breaks = seq(0, 1, 0.25)
  ) +
  labs(
    title = "Fraction of regulated TSSs within each promoter class",
    subtitle = paste0(
      "Sharp vs Broad for each phase and direction; ",
      "BH-adjusted P values"
    ),
    x = NULL,
    y = "Percentage of expressed TSSs (%)",
    fill = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "top",
    plot.subtitle = element_text(size = 9, hjust = 0.5),
    strip.background = element_rect(
      color = "black",
      fill = "white"
    ),
    strip.text = element_text(face = "bold")
  )

print(p_s2e)

# ==============================================================================
# 7. Figure S2F: Wilcoxon test of |log2FC| in the acceleration phase
# ==============================================================================

s2f_df <- s2e_acc %>%
  filter(dir != "NotDE") %>%
  mutate(
    absLFC = abs(lfc),
    Direction = factor(dir, levels = c("Up", "Down"))
  )

s2f_tests <- s2f_df %>%
  group_by(Direction) %>%
  summarise(
    p_value = wilcox.test(absLFC ~ shape)$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    padj = p.adjust(p_value, method = "BH"),
    sig = sig_label(padj)
  )

cat("\n===== S2F Wilcoxon tests, BH-adjusted =====\n")
print(s2f_tests, digits = 3)

# ==============================================================================
# 8. Figure S2F: means, SEMs, and comparison brackets
# ==============================================================================

s2f_summary <- s2f_df %>%
  group_by(shape, Direction) %>%
  summarise(
    mean_abs = mean(absLFC),
    sem = sd(absLFC) / sqrt(n()),
    .groups = "drop"
  ) %>%
  mutate(
    y = ifelse(
      Direction == "Up",
      mean_abs,
      -mean_abs
    )
  )

up_max <- max(
  s2f_summary$mean_abs[s2f_summary$Direction == "Up"] +
    s2f_summary$sem[s2f_summary$Direction == "Up"]
)

dn_max <- max(
  s2f_summary$mean_abs[s2f_summary$Direction == "Down"] +
    s2f_summary$sem[s2f_summary$Direction == "Down"]
)

off <- 0.15 * max(up_max, dn_max)
y_lim <- max(up_max, dn_max) + 2.6 * off

s2f_brackets <- tibble(
  Direction = factor(
    c("Up", "Down"),
    levels = c("Up", "Down")
  ),
  y = c(
    up_max + 0.65 * off,
    -(dn_max + 0.65 * off)
  ),
  y_text = c(
    up_max + 1.05 * off,
    -(dn_max + 1.05 * off)
  ),
  label = s2f_tests$sig[
    match(c("Up", "Down"), s2f_tests$Direction)
  ]
) %>%
  mutate(
    tick_y = y + ifelse(
      Direction == "Up",
      -0.18 * off,
      0.18 * off
    )
  )

p_s2f <- ggplot(
  s2f_summary,
  aes(x = shape, y = y, fill = Direction)
) +
  geom_col(
    width = 0.55,
    color = "black",
    linewidth = 0.3
  ) +
  geom_errorbar(
    aes(ymin = y - sem, ymax = y + sem),
    width = 0.2,
    linewidth = 0.4
  ) +
  geom_hline(
    yintercept = 0,
    color = "grey40"
  ) +
  geom_segment(
    data = s2f_brackets,
    aes(x = 1, xend = 2, y = y, yend = y),
    inherit.aes = FALSE,
    linewidth = 0.45
  ) +
  geom_segment(
    data = s2f_brackets,
    aes(x = 1, xend = 1, y = tick_y, yend = y),
    inherit.aes = FALSE,
    linewidth = 0.45
  ) +
  geom_segment(
    data = s2f_brackets,
    aes(x = 2, xend = 2, y = tick_y, yend = y),
    inherit.aes = FALSE,
    linewidth = 0.45
  ) +
  geom_text(
    data = s2f_brackets,
    aes(x = 1.5, y = y_text, label = label),
    inherit.aes = FALSE,
    size = 5,
    fontface = "bold"
  ) +
  scale_fill_manual(
    values = c(
      "Up" = "#F8766D",
      "Down" = "#00BFC4"
    )
  ) +
  coord_cartesian(
    ylim = c(-y_lim, y_lim)
  ) +
  labs(
    title = paste0(
      "Regulatory Magnitude in Accelerating Senescence ",
      "(P16 vs P12)"
    ),
    subtitle = paste0(
      "Wilcoxon rank-sum tests (Sharp vs Broad), ",
      "BH-adjusted"
    ),
    x = "Promoter Shape Architecture",
    y = "Mean |log2FC| ± SEM"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "top",
    plot.subtitle = element_text(size = 9, hjust = 0.5)
  )

print(p_s2f)

#------------------------------------------
#FIG2G

# =============================================================================
# Figure S2G: composition of differentially used TSSs
#
# Four categories:
#   canonical / Sharp
#   canonical / Broad
#   noncanonical / Sharp
#   noncanonical / Broad
#
# Denominator: all differentially expressed TSSs within each
# Phase x Direction group.
#
# This differs from Figure S2E, whose denominator is all highly expressed
# TSSs within each promoter class.
#
# Required upstream objects: RSE, dds, CTSSs.
# The figure is displayed directly in RStudio; no files are written.
# =============================================================================

suppressPackageStartupMessages({
  library(CAGEfightR)
  library(DESeq2)
  library(SummarizedExperiment)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(scales)
})

## ---- 0. Check upstream objects ----------------------------------------------

required_objects <- c("RSE", "dds", "CTSSs")

missing_objects <- required_objects[
  !vapply(required_objects, exists, logical(1), mode = "any")
]

if (length(missing_objects) > 0) {
  stop(
    "Missing upstream object(s): ",
    paste(missing_objects, collapse = ", "),
    ". Please run CAGE-seq_Analysis.R first."
  )
}

required_classes <- c("p03", "p09", "p12", "p16")

if (!all(required_classes %in% as.character(dds$Class))) {
  stop(
    "The dds object must contain p03, p09, p12 and p16 ",
    "in its Class column."
  )
}

## ---- 1. Assign Sharp/Broad classes to all TSSs -------------------------------
# S2G includes all differentially used TSSs, not only highTSSs.
# Use the same pooled CTSS data and 10th-90th IQR definition.

allTSSs_S2G <- subset(RSE, clusterType == "TSS")

allTSSs_S2G <- CAGEfightR::calcShape(
  allTSSs_S2G,
  pooled = CTSSs,
  shapeFunction = CAGEfightR::shapeIQR,
  lower = 0.10,
  upper = 0.90
)

shape_all_S2G <- tibble(
  row = rownames(allTSSs_S2G),
  Shape = ifelse(
    is.na(SummarizedExperiment::rowData(allTSSs_S2G)$IQR),
    NA_character_,
    ifelse(
      SummarizedExperiment::rowData(allTSSs_S2G)$IQR < 8,
      "Sharp",
      "Broad"
    )
  )
)

if (is.null(shape_all_S2G$row) ||
    anyDuplicated(shape_all_S2G$row)) {
  stop("TSS row names must be present and unique.")
}

if (anyNA(shape_all_S2G$Shape)) {
  stop(
    "Some TSSs have no Sharp/Broad assignment; ",
    "inspect the IQR calculations."
  )
}

cat("\nSharp/Broad assignments among all TSSs:\n")
print(table(shape_all_S2G$Shape))

## ---- 2. Obtain the two DESeq2 contrasts -------------------------------------

get_s2g_results <- function(numerator, denominator, phase_label) {
  
  de <- DESeq2::results(
    dds,
    contrast = c("Class", numerator, denominator),
    alpha = 0.05,
    independentFiltering = TRUE,
    tidy = TRUE
  ) %>%
    dplyr::bind_cols(
      as.data.frame(SummarizedExperiment::rowData(RSE))
    ) %>%
    dplyr::as_tibble() %>%
    dplyr::filter(clusterType == "TSS")
  
  if (!"row" %in% colnames(de)) {
    stop(
      "The DESeq2 result table does not contain ",
      "the TSS identifier column 'row'."
    )
  }
  
  if (anyDuplicated(de$row)) {
    stop(
      "Duplicated TSS identifiers were found ",
      "in the DESeq2 result table."
    )
  }
  
  de %>%
    dplyr::select(
      row,
      log2FoldChange,
      padj,
      txType
    ) %>%
    dplyr::left_join(shape_all_S2G, by = "row") %>%
    dplyr::mutate(
      Phase = phase_label,
      
      Direction = dplyr::case_when(
        !is.na(padj) & padj < 0.05 & log2FoldChange > 0 ~ "Up",
        !is.na(padj) & padj < 0.05 & log2FoldChange < 0 ~ "Down",
        TRUE ~ "NotDE"
      ),
      
      Origin = dplyr::case_when(
        is.na(txType) ~ NA_character_,
        txType == "promoter" ~ "canonical",
        TRUE ~ "noncanonical"
      )
    )
}

s2g_all <- dplyr::bind_rows(
  get_s2g_results(
    numerator = "p09",
    denominator = "p03",
    phase_label = "P9 vs P3"
  ),
  get_s2g_results(
    numerator = "p16",
    denominator = "p12",
    phase_label = "P16 vs P12"
  )
) %>%
  dplyr::mutate(
    Phase = factor(
      Phase,
      levels = c("P9 vs P3", "P16 vs P12")
    ),
    Direction = factor(
      Direction,
      levels = c("Up", "Down", "NotDE")
    ),
    Origin = factor(
      Origin,
      levels = c("canonical", "noncanonical")
    ),
    Shape = factor(
      Shape,
      levels = c("Sharp", "Broad")
    )
  )

if (anyNA(s2g_all$Origin) || anyNA(s2g_all$Shape)) {
  stop("Some TSSs lack annotation or promoter-shape assignments.")
}

# Confirm that the two contrasts are not accidentally identical.
pre_signature <- s2g_all %>%
  dplyr::filter(Phase == "P9 vs P3") %>%
  dplyr::arrange(row)

acc_signature <- s2g_all %>%
  dplyr::filter(Phase == "P16 vs P12") %>%
  dplyr::arrange(row)

if (identical(
  pre_signature$Direction,
  acc_signature$Direction
)) {
  stop(
    "The two contrasts returned identical regulation assignments; ",
    "check dds."
  )
}

## ---- 3. Calculate four-category counts and percentages -----------------------

# Bottom-to-top stacking order.
category_levels <- c(
  "noncanonical / Broad",
  "noncanonical / Sharp",
  "canonical / Broad",
  "canonical / Sharp"
)

s2g_de <- s2g_all %>%
  dplyr::filter(Direction %in% c("Up", "Down")) %>%
  dplyr::mutate(
    Direction = factor(
      Direction,
      levels = c("Up", "Down")
    ),
    Category = factor(
      paste(Origin, Shape, sep = " / "),
      levels = category_levels
    )
  )

# Explicit dplyr::count avoids conflicts with other loaded packages.
s2g_counts <- s2g_de %>%
  dplyr::count(
    Phase,
    Direction,
    Category,
    .drop = FALSE
  ) %>%
  dplyr::group_by(Phase, Direction) %>%
  dplyr::mutate(
    Total = sum(n),
    Pct = n / Total,
    
    # Suppress labels only for very small segments to prevent overlap.
    # Their counts and percentages are still printed in the console.
    Label = ifelse(
      n > 0 & Pct >= 0.035,
      sprintf(
        "%s\n(%.0f%%)",
        scales::comma(n),
        100 * Pct
      ),
      ""
    )
  ) %>%
  dplyr::ungroup()

cat("\n===== Figure S2G: counts and percentages =====\n")

print(
  s2g_counts %>%
    dplyr::mutate(
      Percent = round(100 * Pct, 1)
    ) %>%
    dplyr::select(
      Phase,
      Direction,
      Category,
      n,
      Total,
      Percent
    ),
  n = 16
)

## ---- 4. Summarize canonical/noncanonical composition -------------------------

s2g_origin_summary <- s2g_de %>%
  dplyr::count(
    Phase,
    Direction,
    Origin,
    .drop = FALSE
  ) %>%
  dplyr::group_by(Phase, Direction) %>%
  dplyr::mutate(
    Total = sum(n),
    Percent = round(100 * n / Total, 1)
  ) %>%
  dplyr::ungroup() %>%
  dplyr::filter(Origin == "noncanonical") %>%
  dplyr::select(
    Phase,
    Direction,
    Noncanonical_n = n,
    Total,
    Percent
  )

cat("\n===== Noncanonical fractions used in the manuscript =====\n")
print(s2g_origin_summary)

# Automatic check against the values reported in the revised manuscript.
expected_origin <- tibble(
  Phase = factor(
    c(
      "P9 vs P3",
      "P9 vs P3",
      "P16 vs P12",
      "P16 vs P12"
    ),
    levels = c("P9 vs P3", "P16 vs P12")
  ),
  Direction = factor(
    c("Up", "Down", "Up", "Down"),
    levels = c("Up", "Down")
  ),
  Expected_n = c(
    476L,
    237L,
    2851L,
    1398L
  ),
  Expected_total = c(
    2025L,
    1545L,
    7529L,
    6469L
  ),
  Expected_percent = c(
    23.5,
    15.3,
    37.9,
    21.6
  )
)

origin_check <- expected_origin %>%
  dplyr::left_join(
    s2g_origin_summary,
    by = c("Phase", "Direction")
  ) %>%
  dplyr::mutate(
    Match = Noncanonical_n == Expected_n &
      Total == Expected_total &
      abs(Percent - Expected_percent) < 0.05
  )

cat("\n===== Consistency check against the reported values =====\n")
print(origin_check)

if (!isTRUE(all(origin_check$Match))) {
  warning(
    "The current results differ from the reported S2G values. ",
    "Check that RSE, dds and CTSSs come from the same unchanged analysis."
  )
} else {
  message(
    "All S2G counts and noncanonical percentages match the manuscript."
  )
}

## ---- 5. Plot Figure S2G ------------------------------------------------------

# Main-figure palette:
# teal #00AFBB and coral #F8766D.
# Sharp uses saturated colors; Broad uses lighter shades.

category_colors <- c(
  "canonical / Sharp"     = "#00AFBB",
  "canonical / Broad"     = "#8ADADD",
  "noncanonical / Sharp"  = "#F8766D",
  "noncanonical / Broad"  = "#FDB6AF"
)

p_s2g <- ggplot(
  s2g_counts,
  aes(
    x = Direction,
    y = Pct,
    fill = Category
  )
) +
  geom_col(
    width = 0.62,
    color = "black",
    linewidth = 0.35,
    position = position_stack(reverse = FALSE)
  ) +
  geom_text(
    aes(label = Label),
    position = position_stack(
      vjust = 0.5,
      reverse = FALSE
    ),
    color = "black",
    size = 3.1,
    lineheight = 0.95,
    family = "Arial"
  ) +
  facet_wrap(
    ~ Phase,
    nrow = 1
  ) +
  scale_fill_manual(
    values = category_colors,
    breaks = rev(category_levels),
    drop = FALSE
  ) +
  scale_y_continuous(
    breaks = seq(0, 1, 0.25),
    labels = scales::percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    title = "Composition of differentially used TSSs",
    x = NULL,
    y = "Percentage of DE TSSs (%)",
    fill = NULL
  ) +
  theme_classic(
    base_size = 12,
    base_family = "Arial"
  ) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 14
    ),
    axis.text = element_text(
      color = "black"
    ),
    axis.text.x = element_text(
      size = 11
    ),
    strip.background = element_rect(
      fill = "white",
      color = "black"
    ),
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    legend.position = "right",
    legend.key.size = grid::unit(0.45, "cm"),
    legend.text = element_text(size = 9),
    panel.spacing = grid::unit(0.8, "lines"),
    plot.margin = margin(6, 8, 6, 6)
  )

print(p_s2g)

## ---- 5. Plot Figure S2G with internal and callout labels --------------------
# Wide segments are labeled inside the bars.
# Narrow segments are labeled outside the bars with leader lines.

if (!requireNamespace("ggrepel", quietly = TRUE)) {
  stop("Please install the 'ggrepel' package before running this section.")
}

suppressPackageStartupMessages({
  library(ggrepel)
})

# Segments below this fraction are labeled outside the bars.
label_threshold <- 0.075

# Main-figure palette: teal and coral.
category_colors <- c(
  "canonical / Sharp"     = "#00AFBB",
  "canonical / Broad"     = "#8ADADD",
  "noncanonical / Sharp"  = "#F8766D",
  "noncanonical / Broad"  = "#FDB6AF"
)

# Calculate segment boundaries explicitly so that the labels always match
# the stacking order of the bars.
s2g_plot_data <- s2g_counts %>%
  dplyr::mutate(
    Direction = factor(Direction, levels = c("Up", "Down")),
    Category = factor(Category, levels = category_levels)
  ) %>%
  dplyr::arrange(Phase, Direction, Category) %>%
  dplyr::group_by(Phase, Direction) %>%
  dplyr::mutate(
    x = as.numeric(Direction),
    y_end = cumsum(Pct),
    y_start = y_end - Pct,
    y_mid = (y_start + y_end) / 2,
    Label_all = ifelse(
      n > 0,
      sprintf("%s\n(%.1f%%)", scales::comma(n), 100 * Pct),
      ""
    ),
    # Leader lines start at the outer edge of each bar.
    x_anchor = dplyr::if_else(
      Direction == "Up",
      x - 0.31,
      x + 0.31
    )
  ) %>%
  dplyr::ungroup()

s2g_inside <- s2g_plot_data %>%
  dplyr::filter(n > 0, Pct >= label_threshold)

s2g_outside_up <- s2g_plot_data %>%
  dplyr::filter(
    n > 0,
    Pct < label_threshold,
    Direction == "Up"
  )

s2g_outside_down <- s2g_plot_data %>%
  dplyr::filter(
    n > 0,
    Pct < label_threshold,
    Direction == "Down"
  )

p_s2g <- ggplot(s2g_plot_data) +
  
  # Explicit rectangles preserve the original stacking order.
  geom_rect(
    aes(
      xmin = x - 0.31,
      xmax = x + 0.31,
      ymin = y_start,
      ymax = y_end,
      fill = Category
    ),
    color = "black",
    linewidth = 0.35
  ) +
  
  # Labels for sufficiently wide segments.
  geom_text(
    data = s2g_inside,
    aes(x = x, y = y_mid, label = Label_all),
    color = "black",
    size = 2.8,
    lineheight = 0.95,
    family = "Arial"
  ) +
  
  # Callout labels for narrow segments in the Up bars.
  geom_text_repel(
    data = s2g_outside_up,
    aes(x = x_anchor, y = y_mid, label = Label_all),
    nudge_x = -0.30,
    hjust = 1,
    direction = "y",
    color = "black",
    size = 2.8,
    lineheight = 0.95,
    family = "Arial",
    box.padding = 0.20,
    point.padding = 0,
    force = 1,
    min.segment.length = 0,
    segment.color = "grey35",
    segment.linewidth = 0.35,
    max.overlaps = Inf,
    seed = 123,
    show.legend = FALSE
  ) +
  
  # Callout labels for narrow segments in the Down bars.
  geom_text_repel(
    data = s2g_outside_down,
    aes(x = x_anchor, y = y_mid, label = Label_all),
    nudge_x = 0.30,
    hjust = 0,
    direction = "y",
    color = "black",
    size = 2.8,
    lineheight = 0.95,
    family = "Arial",
    box.padding = 0.20,
    point.padding = 0,
    force = 1,
    min.segment.length = 0,
    segment.color = "grey35",
    segment.linewidth = 0.35,
    max.overlaps = Inf,
    seed = 123,
    show.legend = FALSE
  ) +
  
  facet_wrap(~ Phase, nrow = 1) +
  
  scale_fill_manual(
    values = category_colors,
    breaks = rev(category_levels),
    drop = FALSE
  ) +
  
  scale_x_continuous(
    breaks = c(1, 2),
    labels = c("Up", "Down"),
    limits = c(0, 3),
    expand = expansion(mult = 0)
  ) +
  
  scale_y_continuous(
    breaks = seq(0, 1, 0.25),
    labels = scales::percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0.02))
  ) +
  
  coord_cartesian(ylim = c(0, 1), clip = "off") +
  
  labs(
    title = "Composition of differentially used TSSs",
    x = NULL,
    y = "Percentage of DE TSSs (%)",
    fill = NULL
  ) +
  
  theme_classic(base_size = 12, base_family = "Arial") +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    axis.text = element_text(color = "black"),
    axis.text.x = element_text(size = 11),
    strip.background = element_rect(fill = "white", color = "black"),
    strip.text = element_text(face = "bold", size = 11),
    legend.position = "right",
    legend.key.size = grid::unit(0.45, "cm"),
    legend.text = element_text(size = 9),
    panel.spacing = grid::unit(0.8, "lines"),
    plot.margin = margin(8, 10, 6, 10)
  )

print(p_s2g)

# Use the aspect ratio of the currently displayed RStudio plot.
pdf_size <- dev.size("in")

ggsave(
  filename = "Figure_S2G.pdf",
  plot = p_s2g,
  device = grDevices::cairo_pdf,
  width = pdf_size[1],
  height = pdf_size[2],
  units = "in",
  limitsize = FALSE,
  bg = "white"
)

# ------------------------------------------------------------------------------
#Extended Data Figure S3E
# ------------------------------------------------------------------------------
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(tidyverse)
library(SummarizedExperiment)
library(scales) # For automatically generating colors matching any number of genes

# ------------------------------------------------------------------------------
# 2. Extract independent TSSs of target genes from the core CAGE-seq object RSE
# ------------------------------------------------------------------------------
rse_tss <- subset(RSE, clusterType == "TSS")

# Check and complete Symbol annotation
if (!"symbol" %in% colnames(rowData(rse_tss))) {
  if ("geneID" %in% colnames(rowData(rse_tss))) {
    rowData(rse_tss)$symbol <- mapIds(
      odb, 
      keys = as.character(rowData(rse_tss)$geneID), 
      column = "SYMBOL", 
      keytype = "ENTREZID"
    )
  }
}

# Extract rowData and filter target genes (corrected the extra comma in the original code)
rse_rowdata <- as.data.frame(rowData(rse_tss))
target_genes <- c("SP1", "SP2", "SP3", "SP4", "SP5", "SP6", "SP7", "SP8", "SP9") # 👈 Freely add or remove genes here
target_idx <- which(rse_rowdata$symbol %in% target_genes)

# Subset the corresponding RSE and rowData
selected_tss_rse <- rse_tss[target_idx, ]
selected_rowdata <- rse_rowdata[target_idx, ]

# Extract genomic coordinates (Chr:Start-End) and construct labels
tss_ranges <- rowRanges(selected_tss_rse)
coords_str <- paste0(seqnames(tss_ranges), ":", start(tss_ranges), "-", end(tss_ranges))
# Example format: SP1 (chr1:144715981-144716144;+)
display_labels <- paste0(as.character(selected_rowdata$symbol), " (", rownames(selected_rowdata), ")")
# ------------------------------------------------------------------------------
# 3. Extract the TPM expression matrix and sort by passage
# ------------------------------------------------------------------------------
tss_tpm_matrix <- assay(selected_tss_rse, "TPM")
rownames(tss_tpm_matrix) <- display_labels

# Extract sample information and sort by passage (P3 -> P18)
sample_info <- as.data.frame(colData(selected_tss_rse)) %>%
  rownames_to_column("Sample_ID") %>%
  mutate(
    Passage_num = as.numeric(gsub("p0?", "", Class)),
    Passage = paste0("P", Passage_num)
  ) %>%
  arrange(Passage_num)

tss_tpm_sorted <- tss_tpm_matrix[, sample_info$Sample_ID, drop = FALSE]

# Perform row-wise Z-score normalization for each TSS
scaled_tss_expr <- t(scale(t(tss_tpm_sorted)))

# ------------------------------------------------------------------------------
# 4. Construct the heatmap (dynamic color assignment and layout protection)
# ------------------------------------------------------------------------------
all_passages <- unique(sample_info$Passage)

#  1. Top Passage annotation (Viridis gradient)
passage_col_palette <- colorRampPalette(c("#440154", "#31688E", "#35B779", "#FDE725"))(length(all_passages))
names(passage_col_palette) <- all_passages

column_ha <- HeatmapAnnotation(
  Passage = factor(sample_info$Passage, levels = all_passages),
  col = list(Passage = passage_col_palette),
  annotation_name_gp = gpar(fontsize = 9, fontface = "bold"),
  show_annotation_name = TRUE,
  annotation_legend_param = list(
    Passage = list(
      direction = "horizontal",
      title_position = "topleft",
      nrow = 1
    )
  )
)

# 2. Left Gene annotation (key modification: automatically assign evenly distributed colors based on the number of input genes)
gene_belonging <- as.character(selected_rowdata$symbol)
unique_genes <- unique(gene_belonging)
num_genes <- length(unique_genes)

# Use hue_pal to dynamically sample the hue circle and generate high-contrast colors for each gene
gene_cols <- setNames(hue_pal()(num_genes), unique_genes)

row_ha <- rowAnnotation(
  Gene = gene_belonging,
  col = list(Gene = gene_cols),
  annotation_name_gp = gpar(fontsize = 9, fontface = "bold"),
  show_annotation_name = TRUE,
  annotation_legend_param = list(
    Gene = list(
      direction = "horizontal",
      title_position = "topleft",
      nrow = 1
    )
  )
)

#  3. Heatmap body (cyan-white-red Morandi-style color palette)
col_fun <- colorRamp2(
  c(-2, 0, 2), 
  c("#1BB7B5", "#FFFFFF", "#FA7875")
)

# Draw the final heatmap
ht <- Heatmap(
  scaled_tss_expr,
  name = "Row Z-score",
  col = col_fun,
  
  rect_gp = gpar(col = "white", lwd = 0.5), # Very thin white grid lines
  border = TRUE,                           # Black outer border
  
  top_annotation = column_ha,
  left_annotation = row_ha,
  
  cluster_columns = FALSE, # Preserve the passage time axis
  cluster_rows = TRUE,    # Cluster rows
  
  show_row_names = TRUE,
  show_column_names = FALSE,
  
  column_title = "SP Family Expression Dynamics",
  
  row_title_gp = gpar(fontsize = 10, fontface = "bold"),
  column_title_gp = gpar(fontsize = 11, fontface = "bold"),
  row_names_gp = gpar(fontsize = 8, fontfamily = "sans"),
  
  row_names_max_width = unit(15, "cm"),
  
  # Display the expression legend horizontally
  heatmap_legend_param = list(
    direction = "horizontal",
    title_position = "topleft",
    legend_width = unit(4, "cm"),
    title_gp = gpar(fontsize = 9, fontface = "bold"),
    labels_gp = gpar(fontsize = 8)
  )
)

# Draw the heatmap and place the legends at the bottom, leaving extra space on the right for long labels
draw(
  ht, 
  heatmap_legend_side = "bottom", 
  annotation_legend_side = "bottom",
  merge_legend = TRUE,
  padding = unit(c(2, 2, 2, 80), "mm") # Reserve 80 mm of right margin
)

#----------Extended Data Figure S5B--------------------------------------#
# Assume RSE contains TSS-level reads
RSE_tss <- subset(RSE, clusterType == "TSS")

# Design matrix: time groups (e.g., six passages)
colData(RSE_tss)$group <- factor(colData(RSE_tss)$Class,
                                 levels = c("p03","p09","p12","p14","p16","p18"))

dds <- DESeqDataSet(RSE_tss, design = ~ group)

# Filter low-expression TSSs
dds <- dds[rowSums(counts(dds)) > 10, ]

# DESeq normalization and differential-expression analysis
dds <- DESeq(dds)

# Example: p03 vs p18
res <- results(dds, contrast = c("group", "p18", "p03"))
res <- lfcShrink(dds, contrast = c("group", "p18", "p03"), res = res, type = "ashr")

# Add symbol annotations
res$symbol <- rowData(RSE_tss)$symbol[match(rownames(res), rownames(RSE_tss))]

# Add significance labels
res$DE <- ifelse(res$padj < 0.05 & res$log2FoldChange > 1, "Up",
                 ifelse(res$padj < 0.05 & res$log2FoldChange < -1, "Down", "NS"))

#Extract all comparison results
comparisons <- combn(levels(colData(RSE_tss)$group), 2, simplify = FALSE)

# Summarize differential-expression results for each group
summary_list <- lapply(comparisons, function(comp) {
  res <- results(dds, contrast = c("group", comp[2], comp[1]))
  res$comparison <- paste(comp[2], "vs", comp[1])
  res$DE <- ifelse(res$padj < 0.05 & abs(res$log2FoldChange) > 1,
                   ifelse(res$log2FoldChange > 0, "Up", "Down"), "NS")
  res
})



summary_list <- lapply(comparisons, function(comp) {
  res <- results(dds, contrast = c("group", comp[2], comp[1]))
  res <- lfcShrink(dds, contrast = c("group", comp[2], comp[1]), res = res, type = "ashr")
  
  res_df <- as.data.frame(res)   # Convert to data.frame
  res_df$comparison <- paste(comp[2], "vs", comp[1])
  res_df$gene_id <- rownames(res_df)
  res_df$DE <- ifelse(res_df$padj < 0.05 & abs(res_df$log2FoldChange) > 1,
                      ifelse(res_df$log2FoldChange > 0, "Up", "Down"), "NS")
  return(res_df)
})

dt <- do.call(rbind, summary_list)

# Global statistics
summary_table <- dt %>%
  group_by(comparison, DE) %>%
  summarise(n = n()) %>%
  tidyr::pivot_wider(names_from = DE, values_from = n, values_fill = 0)

knitr::kable(summary_table,
             caption = "Global summary of differentially expressed TSSs.")

links <- cor_links

sig_tss_by_group <- dt %>%
  filter(padj < 0.05 & abs(log2FoldChange) > 1) %>%
  group_by(comparison) %>%
  summarise(sig_tss = list(unique(gene_id)))

tss_ids <- names(RSE_tss)

link_pairs <- purrr::map2_df(
  names(links),
  links$revmap,
  ~ data.frame(
    enhancer = .x,
    TSS = tss_ids[.y]
  )
)

enh_summary <- sig_tss_by_group %>%
  mutate(
    enh_count = purrr::map_int(sig_tss, ~ {
      sum(link_pairs$TSS %in% .x)
    })
  ) %>%
  select(comparison, enh_count)

ggplot(enh_summary, aes(x = comparison, y = enh_count)) +
  geom_col(fill = "#009E73", width = 0.7) +
  theme_bw(base_size = 14) +
  labs(
    x = "Comparison",
    y = "Number of enhancers linked to DE TSSs"
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

selected_comparisons <- c("p09 vs p03", "p12 vs p09", "p14 vs p12", "p16 vs p14", "p18 vs p16")

# Extract and sort
enh_plot_df <- enh_summary %>%
  filter(comparison %in% selected_comparisons) %>%
  mutate(comparison = factor(comparison, levels = selected_comparisons))

# Custom colors
my_colors <- c(
  "#F8766D",
  "#C49A00",
  "#53B400",
  "#00C1AA",
  "#00B0F6"
)

# Plot
p <- ggplot(enh_plot_df, aes(x = comparison, y = enh_count, fill = comparison)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.3) +
  scale_fill_manual(values = my_colors) +
  labs(
    x = "Contrast",
    y = "Number of enhancers linked to DE TSSs"
  ) +
  theme_bw(base_size = 14) +
  theme(
    # Remove the right and top borders
    panel.border = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.5),
    # Remove grid lines
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    # Rotate x-axis text
    axis.text.x = element_text(angle = 45, hjust = 1),
    # Remove the legend
    legend.position = "none"
  )

# Display
print(p)
