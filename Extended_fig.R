# ------------------------------------------------------------------------------
#Extended Data Figure S1A/B
# ------------------------------------------------------------------------------
# =============================================================================
# M1. HUVEC CAGE 端：SenMayo mean Z-score 轨迹 + 加速期的正式统计验证
#   1. mean Z-score 评分（与 HFF 验证端口径统一）
#   2. 断点扫描（数据驱动）
#   3. 两阶段分段回归：速率 / 加速倍数 / 交互项 p
#   4. 断点的 bootstrap 95% CI          <—— Methods 中 "bootstrap CI" 的依据
#   5. linear/quadratic/Gompertz 比较    <—— Methods 中 "AIC/BIC" 的依据
#   6. 主图：轨迹 + 速率双面板
#   7. Hallmark 通路逐一拐点检验
# 输入对象：eset（$counts 行名 Entrez，$samples$group 为 p03-p18）、sen
# =============================================================================

library(tidyverse)
library(broom)
library(patchwork)
# =============================================================================
# 1. SenMayo ssGSEA 评分（HUVEC，替代 mean Z-score 版第 1 节）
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
# 2. 断点扫描（数据驱动）：遍历内部传代点，取交互项 p 最小者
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
# 3. 两阶段分段回归：速率 / 加速倍数 / 交互项 p 值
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
# 4. 断点的 bootstrap 95% CI
#    （传代组内有放回重抽样 1000 次，每次重新扫描断点）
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
# 5. 模型比较：linear vs quadratic vs Gompertz（AIC/BIC）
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

# 模型曲线对比图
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
# 6. 主图：Panel A 轨迹 + Panel B 速率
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
# GSE63577 纵向 RNA-seq 验证（常规 RNA-seq 流程版）
# QC/标准化：filterByExpr -> TMM -> logCPM（edgeR/limma 标准流程）
# 下游：GESECA（Hallmark + SenMayo）+ 每样本 SenMayo ssGSEA 轨迹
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
# 1. 读取与拼接（同前）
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
# 2. 常规 RNA-seq QC
# =============================================================================
# QC 图1：文库大小
tibble(Sample = colnames(count_mat), LibSize = colSums(count_mat)) %>%
  left_join(sample_info, by = "Sample") %>%
  ggplot(aes(x = reorder(Sample, PD), y = LibSize / 1e6, fill = CellLine)) +
  geom_col(color = "black", linewidth = 0.2) +
  facet_wrap(~ CellLine, scales = "free_x") +
  labs(x = NULL, y = "Library size (millions)", title = "QC: library sizes") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

# 构建 DGEList（基因级去重前先过滤）
group_vec <- factor(sample_info$Group, levels = unique(sample_info$Group))
dge <- DGEList(counts = count_mat,
               genes = counts_merged[, c("ensembl_gene_id", "external_gene_id", "gene_biotype")],
               group = group_vec)

# 常规过滤：filterByExpr（按组设计自动定阈值），不再用 top-N 截取
keep <- filterByExpr(dge)
dge <- dge[keep, , keep.lib.sizes = FALSE]
cat("filterByExpr 后基因数:", nrow(dge), "\n")

# TMM 标准化 + logCPM（常规 RNA-seq 标准输出）
dge <- calcNormFactors(dge, method = "TMM")
logCPM <- cpm(dge, log = TRUE, prior.count = 1)

# QC 图2：标准化前后 boxplot
par(mfrow = c(1, 2))
boxplot(log2(count_mat[keep, ] + 1), las = 2, cex.axis = 0.5,
        main = "Before TMM (log2 counts)", outline = FALSE)
boxplot(logCPM, las = 2, cex.axis = 0.5,
        main = "After TMM (logCPM)", outline = FALSE)
par(mfrow = c(1, 1))

# QC 图3：PCA（应主要按 PD/细胞系分离，无离群样本）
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
# 3. Symbol -> Entrez（去重：每个 Entrez 保留 logCPM 均值最高的一行）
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
# 4. 基因集：Hallmark + SenMayo
# =============================================================================
pathwaysDF <- msigdbr(species = "Homo sapiens", category = "H")
pathways <- split(as.character(pathwaysDF$entrez_gene), pathwaysDF$gs_name)

gmt.file <- "C:/Users/Jiaqi/Documents/Code/R/aging/SAUL_SEN_MAYO.v2023.2.Hs.gmt"
sen <- gmtPathways(gmt.file)
sen <- bitr(sen$SAUL_SEN_MAYO, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = odb)
sen <- as.character(sen$ENTREZID)

# =============================================================================
# 5. GESECA（基于 logCPM，按细胞系分别运行）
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
# 6. 每样本 SenMayo ssGSEA 分数轨迹（关键验证图：判断 S 形/加速）
# =============================================================================
sen_list <- list(SenMayo = sen)
ssgsea_scores <- gsva(ssgseaParam(exprData = E, geneSets = sen_list))

traj_df <- tibble(
  Sample = colnames(ssgsea_scores),
  Score = as.numeric(ssgsea_scores["SenMayo", ])
) %>%
  left_join(sample_info, by = "Sample")

print(traj_df, n = 30)

# 轨迹图：两个细胞系并排，散点 + 均值连线 + LOESS 趋势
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
# 7. 非线性的定量初判：线性 vs 二次模型 AIC 比较（正式断点检验留给 M1）
# =============================================================================
traj_df %>%
  group_by(CellLine) %>%
  group_modify(~ {
    fit_lin <- lm(Score ~ PD, data = .x)
    fit_quad <- lm(Score ~ poly(PD, 2, raw = TRUE), data = .x)
    tibble(
      AIC_linear = round(AIC(fit_lin), 1),
      AIC_quadratic = round(AIC(fit_quad), 1),
      prefer_quadratic = AIC(fit_quad) < AIC(fit_lin) - 2,   # ΔAIC>2 才算有实质证据
      quad_term_p = signif(summary(fit_quad)$coefficients[3, 4], 3)
    )
  }) %>%
  print()


#----------------------
#---------------FIG S1C-------------------------
# ------------------------------------------------------------------------------
# 1. 加载必需的 R 包
# ------------------------------------------------------------------------------
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(tidyverse)
library(SummarizedExperiment)

# ------------------------------------------------------------------------------
# 2. 从 CAGE-seq 核心对象 RSE 中提取并聚合到基因级别 (Gene Level)
# ------------------------------------------------------------------------------
rse_tss <- subset(RSE, clusterType == "TSS")

# 检查并补全 Symbol 注释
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
target_genes <- c("SERPINE1", "CDKN1A", "CCL2", "GPNMB", "CXCL8", "CDKN2A", "ICAM1", "SELE","LMNB1", "MKI67") # 👈 可自由增减

# 筛选包含目标基因的行
target_idx <- which(rse_rowdata$symbol %in% target_genes)
selected_tss_rse <- rse_tss[target_idx, ]
selected_symbols <- rowData(selected_tss_rse)$symbol

# 提取 TPM 表达矩阵
raw_tpm_matrix <- assay(selected_tss_rse, "TPM")

# ------------------------------------------------------------------------------
# 💡 核心修改 1：按基因 Symbol 将多个 TSS 的表达量求和 (Sum TPM per Gene)
# ------------------------------------------------------------------------------
gene_tpm_df <- as.data.frame(raw_tpm_matrix) %>%
  mutate(Gene_Symbol = selected_symbols) %>%
  group_by(Gene_Symbol) %>%
  summarise(across(everything(), sum, .names = "{col}")) # 同一基因的 TSS 表达量相加

# 转换为以纯基因名 (Symbol) 为行名的矩阵
gene_tpm_matrix <- as.matrix(gene_tpm_df %>% column_to_rownames("Gene_Symbol"))

# ------------------------------------------------------------------------------
# 3. 提取 Samples 并按 Passage 排序 (P3 -> P18)
# ------------------------------------------------------------------------------
sample_info <- as.data.frame(colData(selected_tss_rse)) %>%
  rownames_to_column("Sample_ID") %>%
  mutate(
    Passage_num = as.numeric(gsub("p0?", "", Class)),
    Passage = paste0("P", Passage_num)
  ) %>%
  arrange(Passage_num)

# 按代数对列重排
gene_tpm_sorted <- gene_tpm_matrix[, sample_info$Sample_ID, drop = FALSE]

# ------------------------------------------------------------------------------
# 💡 核心修改 2：对基因级别的表达量做 Row Z-score 标准化
# ------------------------------------------------------------------------------
scaled_gene_expr <- t(scale(t(gene_tpm_sorted)))

# ------------------------------------------------------------------------------
# 4. 构建热图（简洁风，不带多余的坐标与重复左侧条带）
# ------------------------------------------------------------------------------
all_passages <- unique(sample_info$Passage)

# 🎨 1. 顶部 Passage 注释 (Viridis 渐变)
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

# 🎨 2. 热图配色 (图 f 青-白-红 莫兰迪配色)
col_fun <- colorRamp2(
  c(-2, 0, 2), 
  c("#1BB7B5", "#FFFFFF", "#FA7875")
)

# 🎨 3. 绘制最终基因热图
ht <- Heatmap(
  scaled_gene_expr,
  name = "Row Z-score",
  col = col_fun,
  
  rect_gp = gpar(col = "white", lwd = 0.5), # 极细白分隔线
  border = TRUE,                            # 黑色外边框
  
  top_annotation = column_ha,
  
  cluster_columns = FALSE, # 保持代数时间轴
  cluster_rows = TRUE,     # 基因聚类
  
  show_row_names = TRUE,   # 仅显示纯基因名，不含坐标/染色体信息
  show_column_names = FALSE,
  
  column_title = "Senescent Marker Expression Dynamics",
  
  row_title_gp = gpar(fontsize = 10, fontface = "bold"),
  column_title_gp = gpar(fontsize = 11, fontface = "bold"),
  row_names_gp = gpar(fontsize = 9, fontface = "plain"), # 基因名按学术规范设为斜体
  
  # 设置表达量图例横向显示
  heatmap_legend_param = list(
    direction = "horizontal",
    title_position = "topleft",
    legend_width = unit(4, "cm"),
    title_gp = gpar(fontsize = 9, fontface = "bold"),
    labels_gp = gpar(fontsize = 8)
  )
)

# 绘制热图并将图例放置于底部
draw(
  ht, 
  heatmap_legend_side = "bottom", 
  annotation_legend_side = "bottom",
  merge_legend = TRUE,
  padding = unit(c(2, 2, 2, 10), "mm") # 因行名变短，将原右侧边距优化缩小
)

#——Figure S1E/F---------------
#——----------------------
# =============================================================================
# HFF（GSE63577）PD 标准化的 SenMayo 衰老速率分析（mean Z-score 评分版）
# 评分：SenMayo 基因逐基因 Z-score 后按样本取平均（GESECA 同源、绝对表达口径）
# 转折点：PD64（数据驱动选择）
# 输入：E（TMM logCPM 矩阵）、sen（SenMayo Entrez 向量）、sample_info
# 输出：仅屏幕显示，不写硬盘
# =============================================================================

library(tidyverse)
library(broom)
library(patchwork)

# =============================================================================
# 1. 计算 SenMayo mean Z-score（仅 HFF）
# =============================================================================
hff_idx <- sample_info$CellLine == "HFF"
hff_samples <- sample_info$Sample[hff_idx]
E_hff <- E[, hff_samples]

sen_use <- intersect(sen, rownames(E_hff))
cat("SenMayo 基因检出:", length(sen_use), "/", length(sen), "\n")

# 每个基因跨 HFF 样本做 Z-score，再按样本取均值
sen_z <- t(scale(t(E_hff[sen_use, ])))
sen_z <- sen_z[complete.cases(sen_z), ]   # 剔除跨样本无变异的基因（sd=0 产生 NA）

analysis_df <- tibble(
  Sample = colnames(sen_z),
  PD = sample_info$PD[match(Sample, hff_samples)],
  Score = colMeans(sen_z, na.rm = TRUE)
) %>%
  arrange(PD)

print(analysis_df)

# =============================================================================
# 2. 两阶段数据构建：PD64 为共享锚点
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

# 散点去重（锚点只画一次）
points_df <- analysis_df %>%
  mutate(PhaseCol = if_else(PD <= anchor_pd, "Pre", "Accel"))

# =============================================================================
# 3. 统计：两阶段速率、Fold Change、Interaction p-value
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
# 4. 绘图 Panel A：PD 轨迹 + 阶段阴影 + 各自 95% CI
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
# 5. 绘图 Panel B：PD 标准化速率对比 + Fold Change
# =============================================================================
max_rate <- max(rate_df$Rate)
min_rate <- min(rate_df$Rate, 0)   # 兼容 pre 段斜率接近 0 或为负的情况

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
# 6. 组合输出 + 结果摘要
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

# Step 1: 提取 TPM 并整理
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

# Step 2: 计算平均表达（按 txType 和 Class）
tpm_summary <- tpm_long %>%
  group_by(txType, Class) %>%
  summarise(mean_logTPM = mean(logTPM, na.rm = TRUE), .groups = "drop")

# 可选：确保 Class 顺序正确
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
           # 1. 修正点：去除黑色边框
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
    # 2. 修正点：去除小图标题的背景/边框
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

# 提取归一化计数矩阵
expr_matrix <- assay(TERSE, "size_factor_normalized_counts")  # 替换为合适的 assay 名称

# 提取分组信息
group_info <- colData(TERSE)$Class  # 分组信息
group_info <- factor(group_info)
average_exp <- apply(expr_matrix, 1, function(x) tapply(x, group_info, mean, na.rm = TRUE))

# 转换平均表达矩阵为数据框
average_exp_df <- as.data.frame(t(average_exp)) 
# 给列名添加分组名称
colnames(average_exp_df) <- levels(group_info)
# 将平均表达量添加到 rowData
rowData(TERSE)$average_exp <- average_exp_df

rowData(TERSE)$type <- "none"
rowData(TERSE)$transposon <- "none"
overlaps <- findOverlaps(rowRanges(RSE), TE_DE)

# 提取重叠的行索引
TERSE_hits <- queryHits(overlaps)
TE_DE_hits <- subjectHits(overlaps)

# 合并匹配的注释（处理重复匹配）
aggregated_type <- tapply(TE_DE$type[TE_DE_hits], TERSE_hits, paste, collapse = ",")
aggregated_transposon <- tapply(TE_DE$transposon[TE_DE_hits], TERSE_hits, paste, collapse = ",")

# 将注释信息对齐到 TERSE 的行
aligned_type <- rep("none", nrow(TERSE))
aligned_transposon <- rep("none", nrow(TERSE))

# 按索引更新注释信息
aligned_type[as.numeric(names(aggregated_type))] <- aggregated_type
aligned_transposon[as.numeric(names(aggregated_transposon))] <- aggregated_transposon

# 将对齐的注释信息添加到 rowData
rowData(TERSE)$type <- aligned_type
rowData(TERSE)$transposon <- aligned_transposon

# 检查结果
head(rowData(TERSE))

TERSE <- TERSE[rowData(TERSE)$type != "none", ]

# 提取归一化计数矩阵
expr_matrix <- assay(TERSE, "size_factor_normalized_counts")  # 替换为您的归一化计数矩阵

# 提取分组信息
group_info <- colData(TERSE)$Class  # 替换为您的分组列名

# 将分组信息转化为因子
group_info <- factor(group_info)

# 计算每组表达总计数
total_expression <- colSums(expr_matrix)

# 按分组统计总计数
group_totals <- tapply(total_expression, group_info, sum)

# 转换为数据框格式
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
# 使用 varianceStabilizingTransformation
te_blind <- varianceStabilizingTransformation(te_blind, blind = TRUE)

plotPCA(te_blind, "Class")

TEA_seqs <- TEA %>% 
  rowRanges() %>%
  swapRanges() %>%
  unstrand() %>%
  add(500) %>% 
  getSeq(bsg, names = .)
transposon_data <- rowData(TEA)$transposon

# 用 strsplit 拆分，并填充缺失值为 NA
transposon_split <- lapply(strsplit(transposon_data, "\\|"), function(x) {
  if (length(x) < 3) {
    c(x, rep(NA, 3 - length(x)))  # 如果长度小于 3，补充 NA
  } else {
    x[1:3]  # 如果长度大于或等于 3，仅取前 3 列
  }
})

transposon_split <- do.call(rbind, transposon_split)
# 将拆分结果命名为三列
colnames(transposon_split) <- c("class", "family", "subfamily")

# 将矩阵直接存储在 transposon 字段中
rowData(TEA)$transposon <- transposon_split
rowData(TEA)$transposon

# 获取所有转座子类别
transposon_classes <- unique(rowData(TEA)$transposon[, "class"])

calculate_transposon_matrix <- function(expr_matrix, group_info, transposon_classes, transposon_annotation) {
  # 初始化结果矩阵
  result_matrix <- matrix(0, nrow = length(transposon_classes), ncol = length(levels(group_info)))
  rownames(result_matrix) <- transposon_classes
  colnames(result_matrix) <- levels(group_info)
  
  # 按组计算每个类别的加权表达量
  for (group in levels(group_info)) {
    # 筛选当前组的样本
    group_samples <- which(group_info == group)
    
    # 当前组的表达矩阵
    group_expr <- expr_matrix[, group_samples]
    
    # 计算每个转座子类别的总表达量
    for (class in transposon_classes) {
      # 筛选当前类别的 TSS
      class_tss <- which(transposon_annotation == class)
      
      # 计算加权表达量总和
      result_matrix[class, group] <- sum(group_expr[class_tss, ], na.rm = TRUE)
    }
  }
  
  return(result_matrix)
}

# 提取必要数据
expr_matrix <- assay(TEA, "size_factor_normalized_counts")  # 替换为归一化计数矩阵
group_info <- factor(colData(TEA)$Class)  # 替换为分组信息
transposon_annotation <- rowData(TEA)$transposon[, "class"]  # 转座子类别注释

# 计算结果矩阵
transposon_matrix <- calculate_transposon_matrix(expr_matrix, group_info, transposon_classes, transposon_annotation)

head(transposon_matrix)

transposon_df <- as.data.frame(transposon_matrix)
transposon_df <- transposon_df %>%
  rownames_to_column(var = "class") %>%
  pivot_longer(cols = -class, names_to = "Group", values_to = "Expression")

# 绘制堆叠柱状图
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
# 取 TPM 矩阵（或 normalized counts）
tpm_matrix <- assay(TERSE, "TPM")  # 或 size_factor_normalized_counts

# 提取样本信息
sample_info <- as.data.frame(colData(TERSE)) %>%
  rownames_to_column("sample_name") %>%
  select(sample_name, Class)

# 提取注释信息（转座子与位置类型）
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

# 确保 Class 顺序一致
te_summary$Class <- factor(te_summary$Class, 
                           levels = c("p03", "p09", "p12", "p14", "p16", "p18"))

# PCA 图一致配色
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
# Fig S2A / S2B：添加统计检验（独立代码，不改 Extended_fig.R）
# ==============================================================================
# 前提：Extended_fig.R 已运行，环境中有 RSE（S2A）和 TEA（S2B）。
# 统计设计：
#   S2A：每个类别在每个生物学重复内的 mean log2(TPM) 作为重复值，
#        P16 vs P12（同时输出 P9 vs P3）两尾非配对 t 检验，9 类间 BH 校正；
#        图中 P12–P16 上方加括号＋显著性标注。
#   S2B：每个 TE 类在每个重复内的表达总和作为重复值，log2 转换后
#        做同样的 t 检验（4 类间 BH 校正）；堆叠柱保留，P16 柱上方
#        加星号（对应 LTR 的 P16 vs P12 检验），四类完整 P 值表打印到控制台。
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
# SECTION A：Fig S2A（9 类 TSS 逐传代表达）
# ------------------------------------------------------------------------------

## 1. 重建逐重复数据（独立变量名，不影响原脚本对象）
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

## 2. 每个类别 × 每个重复的 mean log2(TPM)（与原图柱高对应）
s2a_rep <- s2a_long %>%
  group_by(txType, Class, sample_name) %>%
  summarise(rep_mean = mean(logTPM, na.rm = TRUE), .groups = "drop")

## 3. 每类做 P16 vs P12、P9 vs P3 检验，BH 校正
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

## 4. 原图数据（各类 × 传代的总平均）
s2a_summary <- s2a_long %>%
  group_by(txType, Class) %>%
  summarise(mean_logTPM = mean(logTPM, na.rm = TRUE), .groups = "drop") %>%
  mutate(Class = factor(Class, levels = s2a_levels))

## 5. 括号与星号位置（P12–P16，x 位置 3 与 5；按各类数值范围计算间距）
s2a_anno <- s2a_summary %>%
  group_by(txType) %>%
  summarise(ymax = max(mean_logTPM),
            ymin = min(mean_logTPM), .groups = "drop") %>%
  left_join(s2a_stats, by = "txType") %>%
  mutate(off  = 0.06 * (ymax - ymin) + 0.02 * ymax,  # 各类自适应的间距
         y_br = ymax + off,          # 括号横线高度
         y_tx = y_br + 0.9 * off,    # 星号在括号正上方
         x1 = 3, x2 = 5, xmid = 4)

## 6. 绘图（与原图一致，仅加括号和标注）

## 6a. 每个类别 × 传代的 SEM（基于 3 个生物学重复）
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
# SECTION B：Fig S2B（TE 四类表达堆叠柱，方案 A：仅加星号，原图不动）
# ------------------------------------------------------------------------------

## 1. 每个 TE 类 × 每个重复的表达总和（与原堆叠柱的构成一致）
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

## 2. 四类分别做 P16 vs P12、P9 vs P3 检验，BH 校正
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

## 3. 原堆叠柱数据（class 按字母序，保持原图堆叠次序）
s2b_df <- as.data.frame(s2b_matrix) %>%
  mutate(Group = levels(s2b_group)) %>%
  pivot_longer(-Group, names_to = "class", values_to = "Expression") %>%
  mutate(Group = factor(Group, levels = s2a_levels),
         class = factor(class, levels = sort(s2b_classes)))

## 4. 图例标签：类别 (P16 vs P12: 显著性)
s2b_lab <- s2b_stats %>%
  mutate(label = paste0(TE_class, " (P16 vs P12: ", sig_acc, ")"))
legend_labels <- setNames(s2b_lab$label, s2b_lab$TE_class)

## 5. 绘图（主题、配色、堆叠均与原图一致，仅图例携带统计）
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

# =============================================================================
# Final combined script for Figures S2E and S2F
#
# Run after CAGE-seq_Analysis.R has created dds, RSE and highTSSs.
# highTSSs must contain rowData(highTSSs)$shape with Sharp/Broad assignments.
#
# S2E: Overall DE fraction (Up + Down), Sharp vs Broad within each contrast.
#      Two tests are adjusted together using the BH method.
# S2F: Absolute log2 fold changes, Sharp vs Broad within each contrast and
#      direction. Four Wilcoxon tests are adjusted together using BH.
#
# Both panels use Broad on the left and Sharp on the right.
# Figures are displayed in RStudio; no files are written.
# =============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(SummarizedExperiment)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(scales)
})

# ---- 1. Helper functions ------------------------------------------------------

sig_label <- function(p) {
  case_when(
    is.na(p) ~ NA_character_,
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
    TRUE ~ "ns"
  )
}

test_overall_de <- function(sharp_de, sharp_n, broad_de, broad_n) {
  tab <- matrix(
    c(sharp_de, sharp_n - sharp_de, broad_de, broad_n - broad_de),
    nrow = 2, byrow = TRUE
  )
  chi <- suppressWarnings(chisq.test(tab, correct = FALSE))
  if (any(chi$expected < 5)) fisher.test(tab)$p.value else chi$p.value
}

# ---- 2. Check upstream objects ------------------------------------------------

required_objects <- c("dds", "RSE", "highTSSs")
missing_objects <- required_objects[
  !vapply(required_objects, exists, logical(1), mode = "any")
]
if (length(missing_objects) > 0) {
  stop(
    "Missing upstream object(s): ", paste(missing_objects, collapse = ", "),
    ". Run CAGE-seq_Analysis.R first."
  )
}
if (!"Class" %in% colnames(colData(dds))) {
  stop("Use the dds object generated from RSE in CAGE-seq_Analysis.R.")
}
if (!all(c("p03", "p09", "p12", "p16") %in% unique(as.character(dds$Class)))) {
  stop("dds does not contain p03, p09, p12 and p16.")
}
if (!"shape" %in% colnames(rowData(highTSSs))) {
  stop("Run calcShape and the Sharp/Broad assignment first.")
}
shape_values <- as.character(rowData(highTSSs)$shape)
if (anyNA(shape_values) || !all(shape_values %in% c("Sharp", "Broad"))) {
  stop("Every highly expressed TSS must have a Sharp or Broad assignment.")
}

# ---- 3. Extract both DESeq2 contrasts ----------------------------------------

get_phase_results <- function(numerator, denominator) {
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

prepare_tss_results <- function(de_table) {
  de_table <- as.data.frame(de_table)
  de_ids <- if ("row" %in% colnames(de_table)) de_table$row else rownames(de_table)
  tss_ids <- rownames(highTSSs)
  
  if (is.null(de_ids) || is.null(tss_ids)) stop("TSS identifiers are missing.")
  if (anyDuplicated(de_ids) || anyDuplicated(tss_ids)) {
    stop("TSS identifiers must be unique in both inputs.")
  }
  
  m <- match(tss_ids, de_ids)
  cat(sprintf("TSS identifier matching: %d/%d\n", sum(!is.na(m)), length(tss_ids)))
  if (anyNA(m)) stop("Some highly expressed TSSs were not found in the DE table.")
  
  tibble(
    id = tss_ids,
    shape = factor(
      as.character(rowData(highTSSs)$shape),
      levels = c("Broad", "Sharp")
    ),
    padj = de_table$padj[m],
    log2FC = de_table$log2FoldChange[m]
  ) %>%
    mutate(
      Direction = case_when(
        !is.na(padj) & padj < 0.05 & log2FC > 0 ~ "Up",
        !is.na(padj) & padj < 0.05 & log2FC < 0 ~ "Down",
        TRUE ~ "NotDE"
      )
    )
}

phase_levels <- c("P9 vs P3", "P16 vs P12")
s2e_pre <- prepare_tss_results(get_phase_results("p09", "p03"))
s2e_acc <- prepare_tss_results(get_phase_results("p16", "p12"))

if (isTRUE(all.equal(s2e_pre$padj, s2e_acc$padj)) &&
    isTRUE(all.equal(s2e_pre$log2FC, s2e_acc$log2FC))) {
  stop("The two passage contrasts returned identical results.")
}

# ---- 4. S2E: counts, percentages and overall-DE tests ------------------------

count_by_class <- function(df, phase) {
  df %>%
    group_by(shape) %>%
    summarise(
      N = n(),
      Up = sum(Direction == "Up"),
      Down = sum(Direction == "Down"),
      NotDE = sum(Direction == "NotDE"),
      .groups = "drop"
    ) %>%
    mutate(Phase = phase, TotalDE = Up + Down)
}

s2e_counts <- bind_rows(
  count_by_class(s2e_pre, phase_levels[1]),
  count_by_class(s2e_acc, phase_levels[2])
) %>%
  mutate(Phase = factor(Phase, levels = phase_levels))

s2e_tests <- bind_rows(lapply(phase_levels, function(current_phase) {
  current <- filter(s2e_counts, Phase == current_phase)
  sharp <- filter(current, shape == "Sharp")
  broad <- filter(current, shape == "Broad")
  
  if (nrow(sharp) != 1 || nrow(broad) != 1) {
    stop("Each contrast must contain one Sharp row and one Broad row.")
  }
  
  tibble(
    Phase = current_phase,
    Sharp_DE = sharp$TotalDE,
    Sharp_N = sharp$N,
    Broad_DE = broad$TotalDE,
    Broad_N = broad$N,
    p_value = test_overall_de(
      sharp$TotalDE, sharp$N, broad$TotalDE, broad$N
    )
  )
})) %>%
  mutate(
    Sharp_pct = 100 * Sharp_DE / Sharp_N,
    Broad_pct = 100 * Broad_DE / Broad_N,
    delta_pp = Sharp_pct - Broad_pct,
    padj_BH = p.adjust(p_value, method = "BH"),
    sig = sig_label(padj_BH),
    Phase = factor(Phase, levels = phase_levels)
  )

cat("\n===== S2E: counts and percentages =====\n")
print(
  s2e_counts %>%
    mutate(
      TotalDE_pct = round(100 * TotalDE / N, 2),
      Up_pct = round(100 * Up / N, 2),
      Down_pct = round(100 * Down / N, 2),
      NotDE_pct = round(100 * NotDE / N, 2)
    ),
  digits = 5
)

cat("\n===== S2E: overall DE tests; BH adjustment across two tests =====\n")
print(s2e_tests, digits = 5)

# ---- 5. S2E: final PDF-compatible plot ---------------------------------------

s2e_plot <- s2e_counts %>%
  pivot_longer(
    cols = c(Up, Down, NotDE),
    names_to = "Direction",
    values_to = "Count"
  ) %>%
  mutate(
    Percentage = Count / N,
    Direction = factor(Direction, levels = c("Up", "Down", "NotDE"))
  ) %>%
  arrange(Phase, shape, Direction)

s2e_annotations <- s2e_tests %>%
  transmute(
    Phase,
    label = sig,
    bracket_y = 1.055,
    tick_y = 1.025,
    text_y = 1.085
  )

common_theme <- theme_classic(base_size = 12, base_family = "sans") +
  theme(
    legend.position = "top",
    legend.title = element_blank(),
    legend.text = element_text(size = 10, family = "sans"),
    axis.title = element_text(size = 11, family = "sans"),
    axis.text = element_text(size = 10, color = "black", family = "sans"),
    strip.background = element_rect(color = "black", fill = "white"),
    strip.text = element_text(size = 11, face = "bold", family = "sans"),
    panel.spacing = grid::unit(0.8, "lines"),
    plot.margin = margin(5.5, 5.5, 5.5, 5.5)
  )

p_s2e <- ggplot(
  s2e_plot,
  aes(x = shape, y = Percentage, fill = Direction)
) +
  # Not DE forms the lower component; Up and Down remain at the top.
  geom_col(
    width = 0.65, color = "black", linewidth = 0.3,
    position = position_stack(reverse = FALSE)
  ) +
  geom_text(
    aes(label = sprintf("%.1f%%", 100 * Percentage), group = Direction),
    position = position_stack(vjust = 0.5, reverse = FALSE),
    color = "black", size = 3.1, fontface = "bold", family = "sans"
  ) +
  facet_wrap(~ Phase, nrow = 1) +
  geom_segment(
    data = s2e_annotations,
    aes(x = 1, xend = 2, y = bracket_y, yend = bracket_y),
    inherit.aes = FALSE, linewidth = 0.45
  ) +
  geom_segment(
    data = s2e_annotations,
    aes(x = 1, xend = 1, y = tick_y, yend = bracket_y),
    inherit.aes = FALSE, linewidth = 0.45
  ) +
  geom_segment(
    data = s2e_annotations,
    aes(x = 2, xend = 2, y = tick_y, yend = bracket_y),
    inherit.aes = FALSE, linewidth = 0.45
  ) +
  geom_text(
    data = s2e_annotations,
    aes(x = 1.5, y = text_y, label = label),
    inherit.aes = FALSE, size = 5, fontface = "bold", family = "sans"
  ) +
  scale_fill_manual(
    values = c("Up" = "#F8766D", "Down" = "#00AFBB", "NotDE" = "grey85"),
    breaks = c("Up", "Down", "NotDE"),
    labels = c("Up", "Down", "Not DE")
  ) +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    breaks = seq(0, 1, 0.25),
    expand = expansion(mult = c(0, 0))
  ) +
  coord_cartesian(ylim = c(0, 1.14), clip = "on") +
  labs(
    title = NULL, subtitle = NULL, x = NULL,
    y = "Highly expressed TSSs (%)", fill = NULL
  ) +
  common_theme

print(p_s2e)

# ---- 6. S2F: fold-change data and four magnitude tests -----------------------

s2f_df <- bind_rows(
  s2e_pre %>% mutate(Phase = phase_levels[1]),
  s2e_acc %>% mutate(Phase = phase_levels[2])
) %>%
  filter(Direction != "NotDE") %>%
  mutate(
    Phase = factor(Phase, levels = phase_levels),
    absLFC = abs(log2FC),
    Direction = factor(Direction, levels = c("Up", "Down"))
  )

if (anyNA(s2f_df$absLFC)) {
  stop("Some differentially expressed TSSs have missing fold changes.")
}

s2f_tests <- s2f_df %>%
  group_by(Phase, Direction) %>%
  group_modify(~{
    sharp_values <- .x$absLFC[.x$shape == "Sharp"]
    broad_values <- .x$absLFC[.x$shape == "Broad"]
    if (length(sharp_values) < 2 || length(broad_values) < 2) {
      stop("Each S2F group must contain at least two TSSs.")
    }
    tibble(
      Sharp_n = length(sharp_values),
      Broad_n = length(broad_values),
      Sharp_median = median(sharp_values),
      Broad_median = median(broad_values),
      p_value = wilcox.test(
        sharp_values, broad_values,
        alternative = "two.sided", exact = FALSE
      )$p.value
    )
  }) %>%
  ungroup() %>%
  mutate(
    padj_BH = p.adjust(p_value, method = "BH"),
    sig = sig_label(padj_BH)
  )

s2f_summary <- s2f_df %>%
  group_by(Phase, shape, Direction) %>%
  summarise(
    n = n(),
    mean_abs = mean(absLFC),
    median_abs = median(absLFC),
    sd_abs = sd(absLFC),
    sem = sd_abs / sqrt(n),
    .groups = "drop"
  ) %>%
  mutate(y = if_else(Direction == "Up", mean_abs, -mean_abs))

cat("\n===== S2F: group summaries =====\n")
print(s2f_summary, digits = 5)
cat("\n===== S2F: Wilcoxon tests; BH adjustment across four tests =====\n")
print(s2f_tests, digits = 5)

# ---- 7. S2F: final PDF-compatible plot ---------------------------------------

s2f_limits <- s2f_summary %>%
  group_by(Phase, Direction) %>%
  summarise(bar_max = max(mean_abs + sem), .groups = "drop")

s2f_offset <- 0.15 * max(s2f_limits$bar_max)
s2f_y_limit <- max(s2f_limits$bar_max) + 2.8 * s2f_offset

s2f_brackets <- s2f_limits %>%
  left_join(s2f_tests, by = c("Phase", "Direction")) %>%
  mutate(
    y = if_else(
      Direction == "Up",
      bar_max + 0.65 * s2f_offset,
      -(bar_max + 0.65 * s2f_offset)
    ),
    y_text = if_else(
      Direction == "Up",
      bar_max + 1.10 * s2f_offset,
      -(bar_max + 1.10 * s2f_offset)
    ),
    tick_y = y + if_else(
      Direction == "Up", -0.18 * s2f_offset, 0.18 * s2f_offset
    ),
    label = sig
  )

p_s2f <- ggplot(
  s2f_summary,
  aes(x = shape, y = y, fill = Direction)
) +
  geom_col(width = 0.55, color = "black", linewidth = 0.3) +
  geom_errorbar(
    aes(ymin = y - sem, ymax = y + sem),
    width = 0.2, linewidth = 0.4
  ) +
  geom_hline(yintercept = 0, color = "grey40", linewidth = 0.4) +
  facet_wrap(~ Phase, nrow = 1) +
  geom_segment(
    data = s2f_brackets,
    aes(x = 1, xend = 2, y = y, yend = y),
    inherit.aes = FALSE, linewidth = 0.45
  ) +
  geom_segment(
    data = s2f_brackets,
    aes(x = 1, xend = 1, y = tick_y, yend = y),
    inherit.aes = FALSE, linewidth = 0.45
  ) +
  geom_segment(
    data = s2f_brackets,
    aes(x = 2, xend = 2, y = tick_y, yend = y),
    inherit.aes = FALSE, linewidth = 0.45
  ) +
  geom_text(
    data = s2f_brackets,
    aes(x = 1.5, y = y_text, label = label),
    inherit.aes = FALSE, size = 5, fontface = "bold", family = "sans"
  ) +
  scale_fill_manual(values = c("Up" = "#F8766D", "Down" = "#00AFBB")) +
  coord_cartesian(
    ylim = c(-s2f_y_limit, s2f_y_limit),
    clip = "on"
  ) +
  labs(
    title = NULL, subtitle = NULL, x = NULL,
    y = "Mean |log2FC| \u00B1 SEM", fill = NULL
  ) +
  common_theme

print(p_s2f)

cat("\nAnalysis completed. Figures were displayed in RStudio; no files were written.\n")
cat("Significance: ns, not significant; *P < 0.05; **P < 0.01; ***P < 0.001.\n")

#------------------------------------------
# =============================================================================
# Figure S2G and response-letter stratified GC analyses
# Unified highly expressed DE-TSS framework
#
# Required upstream objects from CAGE-seq_Analysis.R: RSE, dds and CTSSs.
#
# Shared analysis definition:
#   1. DESeq2 testing is performed using the complete dds object.
#   2. DE TSSs are defined by padj < 0.05 and the sign of log2FoldChange.
#      No additional log2-fold-change cutoff is applied.
#   3. DE results are intersected with highly expressed TSSs defined by
#      clusterType == "TSS" and score / ncol(RSE) >= 10.
#   4. Sharp/Broad classes are calculated from pooled CTSSs using the
#      10th-90th percentile IQR; IQR < 8 bp defines Sharp TSSs.
#   5. Figure S2G and all stratified GC analyses use the same de_high object.
#
# Five plots are displayed in RStudio:
#   - Figure S2G
#   - P9 versus P3: Sharp-TSS stratified GC
#   - P9 versus P3: Broad-TSS stratified GC
#   - P16 versus P12: Sharp-TSS stratified GC
#   - P16 versus P12: Broad-TSS stratified GC
# No files are written.
# =============================================================================

suppressPackageStartupMessages({
  library(Biostrings)
  library(BSgenome)
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(CAGEfightR)
  library(DESeq2)
  library(GenomicRanges)
  library(SummarizedExperiment)
  library(dplyr)
  library(ggplot2)
  library(scales)
  library(ggrepel)
})

## ---- 1. Validate upstream objects -------------------------------------------

required_objects <- c("RSE", "dds", "CTSSs")
missing_objects <- required_objects[
  !vapply(required_objects, exists, logical(1), mode = "any")
]
if (length(missing_objects) > 0L) {
  stop(
    "Missing upstream object(s): ",
    paste(missing_objects, collapse = ", "),
    ". Run CAGE-seq_Analysis.R first."
  )
}

if (!identical(rownames(dds), rownames(RSE))) {
  stop("dds and RSE must have identical row names in the same order.")
}

required_classes <- c("p03", "p09", "p12", "p16")
if (!all(required_classes %in% as.character(dds$Class))) {
  stop("dds must contain p03, p09, p12 and p16 in its Class column.")
}

required_row_columns <- c("clusterType", "score", "txType")
if (!all(required_row_columns %in% colnames(SummarizedExperiment::rowData(RSE)))) {
  stop(
    "RSE rowData must contain: ",
    paste(required_row_columns, collapse = ", ")
  )
}

bsg <- BSgenome.Hsapiens.UCSC.hg38

## ---- 2. Rebuild the highly expressed TSS annotation --------------------------

high_tss_unified <- RSE[
  SummarizedExperiment::rowData(RSE)$clusterType == "TSS" &
    SummarizedExperiment::rowData(RSE)$score / ncol(RSE) >= 10,
]

high_tss_unified <- CAGEfightR::calcShape(
  high_tss_unified,
  pooled = CTSSs,
  shapeFunction = CAGEfightR::shapeIQR,
  lower = 0.10,
  upper = 0.90
)

high_iqr <- SummarizedExperiment::rowData(high_tss_unified)$IQR
high_shape <- ifelse(high_iqr < 8, "Sharp", "Broad")

if (anyDuplicated(rownames(high_tss_unified))) {
  stop("Highly expressed TSS identifiers must be unique.")
}
if (anyNA(high_shape)) {
  stop("Some highly expressed TSSs lack Sharp/Broad assignments.")
}

# Core-promoter sequences: -40 to +10 bp relative to each dominant TSS.
high_ranges <- CAGEfightR::swapRanges(
  SummarizedExperiment::rowRanges(high_tss_unified)
)
high_ranges <- GenomicRanges::promoters(
  high_ranges,
  upstream = 40,
  downstream = 10
)
high_sequences <- BSgenome::getSeq(bsg, high_ranges)

base_counts <- Biostrings::alphabetFrequency(
  high_sequences,
  baseOnly = TRUE
)[, c("A", "C", "G", "T"), drop = FALSE]
valid_bases <- rowSums(base_counts)
if (any(!is.finite(valid_bases) | valid_bases <= 0)) {
  stop("Some promoter sequences contain no A/C/G/T bases.")
}

high_annotation <- tibble::tibble(
  TSS = rownames(high_tss_unified),
  Shape = high_shape,
  IQR = high_iqr,
  Mean_CAGE_score = SummarizedExperiment::rowData(high_tss_unified)$score /
    ncol(RSE),
  GC = 100 * (base_counts[, "G"] + base_counts[, "C"]) / valid_bases
)

high_shape_counts <- high_annotation %>%
  dplyr::count(Shape, name = "n")

cat("\n===== Highly expressed TSS universe =====\n")
cat("Total highly expressed TSSs:", nrow(high_annotation), "\n")
print(high_shape_counts)
cat("Expected for the current data set: Sharp = 650; Broad = 7,360.\n")

## ---- 3. Extract DESeq2 results and intersect with highly expressed TSSs -------

get_contrast <- function(numerator, denominator, phase_label) {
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
  
  if (!"row" %in% colnames(de) || anyDuplicated(de$row)) {
    stop("DESeq2 results must contain unique TSS identifiers in the row column.")
  }
  
  de %>%
    dplyr::transmute(
      TSS = as.character(row),
      Phase = phase_label,
      txType = as.character(txType),
      log2FoldChange = log2FoldChange,
      padj = padj,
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
    ) %>%
    # This join restricts the complete DESeq2 results to highly expressed TSSs.
    dplyr::inner_join(high_annotation, by = "TSS")
}

contrast_results_high <- dplyr::bind_rows(
  get_contrast("p09", "p03", "P9 vs P3"),
  get_contrast("p16", "p12", "P16 vs P12")
)

universe_audit <- contrast_results_high %>%
  dplyr::count(Phase, name = "Matched_highly_expressed_TSSs")

cat("\n===== High-expression matching audit =====\n")
print(universe_audit)
if (any(universe_audit$Matched_highly_expressed_TSSs != nrow(high_annotation))) {
  stop("Some highly expressed TSSs were not matched to the DESeq2 results.")
}

cat("\n===== txType-to-origin mapping in the highly expressed set =====\n")
print(
  contrast_results_high %>%
    dplyr::distinct(txType, Origin) %>%
    dplyr::arrange(txType)
)

# This is the single shared input for Figure S2G and every stratified GC test.
de_high <- contrast_results_high %>%
  dplyr::filter(
    Direction %in% c("Up", "Down"),
    !is.na(Shape),
    !is.na(Origin),
    is.finite(GC)
  ) %>%
  dplyr::mutate(
    Phase = factor(Phase, levels = c("P9 vs P3", "P16 vs P12")),
    Direction = factor(Direction, levels = c("Up", "Down")),
    Shape = factor(Shape, levels = c("Sharp", "Broad")),
    Origin = factor(Origin, levels = c("canonical", "noncanonical"))
  )

if (anyDuplicated(de_high[c("TSS", "Phase")])) {
  stop("The shared DE set contains duplicated TSS-phase rows.")
}

cat("\n===== Shared highly expressed DE-TSS counts =====\n")
print(
  de_high %>%
    dplyr::count(Phase, Direction, Shape, Origin, .drop = FALSE),
  n = 16
)

## ---- 4. Figure S2G: four-category counts and percentages ----------------------

category_levels <- c(
  "noncanonical / Broad",
  "noncanonical / Sharp",
  "canonical / Broad",
  "canonical / Sharp"
)

s2g_counts <- de_high %>%
  dplyr::mutate(
    Category = factor(
      paste(Origin, Shape, sep = " / "),
      levels = category_levels
    )
  ) %>%
  dplyr::count(Phase, Direction, Category, .drop = FALSE) %>%
  dplyr::group_by(Phase, Direction) %>%
  dplyr::mutate(
    Total = sum(n),
    Pct = dplyr::if_else(Total > 0, n / Total, NA_real_)
  ) %>%
  dplyr::ungroup()

s2g_origin_summary <- de_high %>%
  dplyr::count(Phase, Direction, Origin, .drop = FALSE) %>%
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

cat("\n===== Figure S2G counts and percentages =====\n")
print(
  s2g_counts %>%
    dplyr::mutate(Percent = round(100 * Pct, 1)) %>%
    dplyr::select(Phase, Direction, Category, n, Total, Percent),
  n = 16
)

cat("\n===== Noncanonical fractions in the shared highly expressed DE set =====\n")
print(s2g_origin_summary)

## ---- 5. Figure S2G: retain the successful plotting layout ---------------------

# Wide segments are labeled inside the bars.
# Narrow segments are labeled outside the bars with leader lines.
label_threshold <- 0.075

category_colors <- c(
  "canonical / Sharp" = "#00AFBB",
  "canonical / Broad" = "#8ADADD",
  "noncanonical / Sharp" = "#F8766D",
  "noncanonical / Broad" = "#FDB6AF"
)

# Explicit segment boundaries keep labels aligned with the stacking order.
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
  geom_text(
    data = s2g_inside,
    aes(x = x, y = y_mid, label = Label_all),
    color = "black",
    size = 2.8,
    lineheight = 0.95,
    family = "Arial"
  ) +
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
  facet_wrap(~Phase, nrow = 1) +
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

## ---- 6. Reconcile Figure S2G and stratified-GC sample sizes -------------------

s2g_strata_counts <- de_high %>%
  dplyr::count(Phase, Direction, Shape, Origin, name = "S2G_n")

gc_strata_counts <- de_high %>%
  dplyr::count(Phase, Direction, Shape, Origin, name = "GC_n")

count_audit <- dplyr::full_join(
  s2g_strata_counts,
  gc_strata_counts,
  by = c("Phase", "Direction", "Shape", "Origin")
) %>%
  dplyr::mutate(
    S2G_n = dplyr::coalesce(S2G_n, 0L),
    GC_n = dplyr::coalesce(GC_n, 0L),
    Match = S2G_n == GC_n
  )

cat("\n===== S2G versus stratified-GC sample-size audit =====\n")
print(count_audit, n = 16)
if (!all(count_audit$Match)) {
  stop("Figure S2G and stratified-GC sample sizes do not match.")
}

## ---- 7. Eight stratified GC tests per contrast, with separate BH adjustment ---

specifications <- list(
  list(
    "Sharp canonical: Up vs Down", "Up_vs_Down",
    "Sharp", "canonical", "Up", "canonical", "Down"
  ),
  list(
    "Sharp noncanonical: Up vs Down", "Up_vs_Down",
    "Sharp", "noncanonical", "Up", "noncanonical", "Down"
  ),
  list(
    "Broad canonical: Up vs Down", "Up_vs_Down",
    "Broad", "canonical", "Up", "canonical", "Down"
  ),
  list(
    "Broad noncanonical: Up vs Down", "Up_vs_Down",
    "Broad", "noncanonical", "Up", "noncanonical", "Down"
  ),
  list(
    "Sharp upregulated: canonical vs noncanonical",
    "Canonical_vs_noncanonical",
    "Sharp", "canonical", "Up", "noncanonical", "Up"
  ),
  list(
    "Sharp downregulated: canonical vs noncanonical",
    "Canonical_vs_noncanonical",
    "Sharp", "canonical", "Down", "noncanonical", "Down"
  ),
  list(
    "Broad upregulated: canonical vs noncanonical",
    "Canonical_vs_noncanonical",
    "Broad", "canonical", "Up", "noncanonical", "Up"
  ),
  list(
    "Broad downregulated: canonical vs noncanonical",
    "Canonical_vs_noncanonical",
    "Broad", "canonical", "Down", "noncanonical", "Down"
  )
)

run_gc_tests <- function(phase_label) {
  gc_data <- de_high %>%
    dplyr::filter(Phase == phase_label)
  
  test_table <- dplyr::bind_rows(
    lapply(specifications, function(s) {
      x <- gc_data$GC[
        gc_data$Shape == s[[3]] &
          gc_data$Origin == s[[4]] &
          gc_data$Direction == s[[5]]
      ]
      y <- gc_data$GC[
        gc_data$Shape == s[[3]] &
          gc_data$Origin == s[[6]] &
          gc_data$Direction == s[[7]]
      ]
      
      if (length(x) < 2L || length(y) < 2L) {
        stop("Fewer than two TSSs in comparison: ", s[[1]])
      }
      
      test <- stats::wilcox.test(
        x,
        y,
        alternative = "two.sided",
        exact = FALSE
      )
      
      tibble::tibble(
        Phase = phase_label,
        Comparison = s[[1]],
        Test_type = s[[2]],
        Shape = s[[3]],
        Origin_1 = s[[4]],
        Direction_1 = s[[5]],
        Origin_2 = s[[6]],
        Direction_2 = s[[7]],
        n_1 = length(x),
        n_2 = length(y),
        Median_1 = stats::median(x),
        Median_2 = stats::median(y),
        P_value = test$p.value
      )
    })
  )
  
  # Each contrast has its own family of eight tests.
  test_table %>%
    dplyr::mutate(Adjusted_P = stats::p.adjust(P_value, method = "BH"))
}

gc_tests <- dplyr::bind_rows(
  run_gc_tests("P9 vs P3"),
  run_gc_tests("P16 vs P12")
)

gc_group_summary <- de_high %>%
  dplyr::group_by(Phase, Shape, Origin, Direction) %>%
  dplyr::summarise(
    n = dplyr::n(),
    Mean_GC = mean(GC),
    Median_GC = stats::median(GC),
    Q1_GC = stats::quantile(GC, 0.25),
    Q3_GC = stats::quantile(GC, 0.75),
    .groups = "drop"
  )

cat("\n===== Stratified-GC group summaries =====\n")
print(gc_group_summary, n = 16, digits = 4)

cat("\n===== Eight Wilcoxon tests per contrast; BH adjustment within contrast =====\n")
print(gc_tests, n = 16, width = Inf, digits = 4)

## ---- 8. Response-letter GC plots ----------------------------------------------

format_adjusted_p <- function(p) {
  ifelse(
    p < 0.001,
    "adj. P < 0.001",
    paste0("adj. P = ", formatC(p, format = "f", digits = 3))
  )
}

make_shape_gc_plot <- function(phase_label, shape_label) {
  plot_data <- de_high %>%
    dplyr::filter(Phase == phase_label, Shape == shape_label) %>%
    dplyr::mutate(
      Direction = factor(Direction, levels = c("Down", "Up")),
      Origin = factor(
        Origin,
        levels = c("canonical", "noncanonical"),
        labels = c("Canonical", "Noncanonical")
      )
    )
  
  annotations <- gc_tests %>%
    dplyr::filter(
      Phase == phase_label,
      Test_type == "Up_vs_Down",
      Shape == shape_label
    ) %>%
    dplyr::mutate(
      Origin = factor(
        Origin_1,
        levels = c("canonical", "noncanonical"),
        labels = c("Canonical", "Noncanonical")
      ),
      Label = format_adjusted_p(Adjusted_P)
    ) %>%
    dplyr::left_join(
      plot_data %>%
        dplyr::group_by(Origin) %>%
        dplyr::summarise(Max_GC = max(GC), .groups = "drop"),
      by = "Origin"
    ) %>%
    dplyr::mutate(Text_y = pmin(Max_GC + 5.8, 106))
  
  n_data <- gc_group_summary %>%
    dplyr::filter(Phase == phase_label, Shape == shape_label) %>%
    dplyr::mutate(
      Direction = factor(Direction, levels = c("Down", "Up")),
      Origin = factor(
        Origin,
        levels = c("canonical", "noncanonical"),
        labels = c("Canonical", "Noncanonical")
      )
    )
  
  ggplot(
    plot_data,
    aes(x = Direction, y = GC, fill = Direction)
  ) +
    geom_boxplot(
      width = 0.58,
      linewidth = 0.35,
      outlier.shape = 21,
      outlier.size = 0.30,
      outlier.alpha = 0.08,
      outlier.stroke = 0.1
    ) +
    facet_wrap(~Origin, nrow = 1) +
    geom_segment(
      data = annotations,
      aes(
        x = 1,
        xend = 2,
        y = Text_y - 1.8,
        yend = Text_y - 1.8
      ),
      inherit.aes = FALSE,
      linewidth = 0.35
    ) +
    geom_text(
      data = annotations,
      aes(x = 1.5, y = Text_y, label = Label),
      inherit.aes = FALSE,
      size = 3
    ) +
    geom_text(
      data = n_data,
      aes(
        x = Direction,
        y = 1.5,
        label = paste0("n = ", n)
      ),
      inherit.aes = FALSE,
      size = 2.8,
      color = "black"
    ) +
    scale_fill_manual(
      values = c("Down" = "#00AFBB", "Up" = "#F8766D")
    ) +
    scale_y_continuous(
      limits = c(0, 108),
      breaks = seq(0, 100, 20),
      expand = c(0, 0)
    ) +
    labs(
      title = paste0(
        "GC content by annotation origin - ",
        shape_label
      ),
      subtitle = paste0(
        phase_label,
        "; highly expressed DE TSSs; individual TSSs; ",
        "two-sided Wilcoxon tests"
      ),
      x = NULL,
      y = "GC content per TSS (%)",
      fill = NULL
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 12),
      plot.subtitle = element_text(size = 8.5),
      axis.text = element_text(color = "black"),
      strip.background = element_rect(fill = "white", color = "black"),
      strip.text = element_text(face = "bold"),
      legend.position = "none"
    )
}

p_gc_p9_sharp <- make_shape_gc_plot("P9 vs P3", "Sharp")
p_gc_p9_broad <- make_shape_gc_plot("P9 vs P3", "Broad")
p_gc_p16_sharp <- make_shape_gc_plot("P16 vs P12", "Sharp")
p_gc_p16_broad <- make_shape_gc_plot("P16 vs P12", "Broad")

print(p_s2g)
# Display the plot in RStudio first.
print(p_s2g)

# Use the exact dimensions of the current RStudio plotting device.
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

print(p_gc_p9_sharp)
print(p_gc_p9_broad)
print(p_gc_p16_sharp)
print(p_gc_p16_broad)

# Keep all data, tests and plots available for inspection in the RStudio session.
unified_s2g_gc_results <- list(
  high_annotation = high_annotation,
  contrast_results_high = contrast_results_high,
  shared_de_data = de_high,
  s2g_counts = s2g_counts,
  s2g_origin_summary = s2g_origin_summary,
  count_audit = count_audit,
  gc_group_summary = gc_group_summary,
  gc_tests = gc_tests,
  figure_s2g = p_s2g,
  gc_p9_sharp = p_gc_p9_sharp,
  gc_p9_broad = p_gc_p9_broad,
  gc_p16_sharp = p_gc_p16_sharp,
  gc_p16_broad = p_gc_p16_broad
)

cat("\nAll five plots were displayed in RStudio; no files were written.\n")
cat("Figure S2G and all GC analyses used the same highly expressed DE-TSS set.\n")
cat("Use View(unified_s2g_gc_results$gc_tests) to inspect the complete test table.\n")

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
# 假设 RSE 含有 TSS 层面的 reads
RSE_tss <- subset(RSE, clusterType == "TSS")

# 设计矩阵：时间组（例如 6 个传代）
colData(RSE_tss)$group <- factor(colData(RSE_tss)$Class,
                                 levels = c("p03","p09","p12","p14","p16","p18"))

dds <- DESeqDataSet(RSE_tss, design = ~ group)

# 过滤低表达 TSS
dds <- dds[rowSums(counts(dds)) > 10, ]

# DESeq 归一化与差异分析
dds <- DESeq(dds)

# 示例：p03 vs p18
res <- results(dds, contrast = c("group", "p18", "p03"))
res <- lfcShrink(dds, contrast = c("group", "p18", "p03"), res = res, type = "ashr")

# 加上 symbol 注释
res$symbol <- rowData(RSE_tss)$symbol[match(rownames(res), rownames(RSE_tss))]

# 添加显著标记
res$DE <- ifelse(res$padj < 0.05 & res$log2FoldChange > 1, "Up",
                 ifelse(res$padj < 0.05 & res$log2FoldChange < -1, "Down", "NS"))

#提取所有比较结果
comparisons <- combn(levels(colData(RSE_tss)$group), 2, simplify = FALSE)

# 汇总每组差异结果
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
  
  res_df <- as.data.frame(res)   # ✅ 转为 data.frame
  res_df$comparison <- paste(comp[2], "vs", comp[1])
  res_df$gene_id <- rownames(res_df)
  res_df$DE <- ifelse(res_df$padj < 0.05 & abs(res_df$log2FoldChange) > 1,
                      ifelse(res_df$log2FoldChange > 0, "Up", "Down"), "NS")
  return(res_df)
})

dt <- do.call(rbind, summary_list)

# 全局统计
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

# 提取并排序
enh_plot_df <- enh_summary %>%
  filter(comparison %in% selected_comparisons) %>%
  mutate(comparison = factor(comparison, levels = selected_comparisons))

# 自定义颜色
my_colors <- c(
  "#F8766D",
  "#C49A00",
  "#53B400",
  "#00C1AA",
  "#00B0F6"
)

# 绘制
p <- ggplot(enh_plot_df, aes(x = comparison, y = enh_count, fill = comparison)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.3) +
  scale_fill_manual(values = my_colors) +
  labs(
    x = "Contrast",
    y = "Number of enhancers linked to DE TSSs"
  ) +
  theme_bw(base_size = 14) +
  theme(
    # 去除右侧与上方边框
    panel.border = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.5),
    # 去除网格线
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    # X轴文字倾斜
    axis.text.x = element_text(angle = 45, hjust = 1),
    # 去掉图例
    legend.position = "none"
  )

# 展示
print(p)
