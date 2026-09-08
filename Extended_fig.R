# ------------------------------------------------------------------------------
#Extended Data Figure 1a/b
# ------------------------------------------------------------------------------
# 1. Load required R packages
# ------------------------------------------------------------------------------
library(GSVA)
library(tidyverse)
library(broom)
library(patchwork) # For high-quality multi-panel figure composition

# ------------------------------------------------------------------------------
# 2. Extract data from eset and sen and construct the data frame
# ------------------------------------------------------------------------------
sen_gene_list <- list(SenMayo = sen)
ssgsea_params <- ssgseaParam(exprData = eset$counts, geneSets = sen_gene_list)
ssgsea_res <- gsva(ssgsea_params)

sample_classes <- eset$samples$group
passage_numeric <- as.numeric(gsub("p0?", "", sample_classes))

analysis_df <- data.frame(
  Sample = colnames(eset$counts),
  Class = sample_classes,
  Passage = passage_numeric,
  Score = as.numeric(ssgsea_res["SenMayo", ])
)

# Filter key passages
analysis_sub <- analysis_df %>%
  filter(Passage %in% c(3, 9, 12, 16)) %>%
  mutate(
    Phase = if_else(Passage %in% c(3, 9), "P3-P9 (Pre)", "P12-P16 (Accel)"),
    Delta_Passage = if_else(Phase == "P3-P9 (Pre)", Passage - 3, Passage - 12)
  )

# ------------------------------------------------------------------------------
# 3. Statistical analysis: rates, fold change, and interaction p-value
# ------------------------------------------------------------------------------
fit_interaction <- lm(Score ~ Delta_Passage * Phase, data = analysis_sub)
model_summary <- summary(fit_interaction)

# Calculate absolute rates
rate_pre <- coef(fit_interaction)["Delta_Passage"]
rate_accel <- rate_pre + coef(fit_interaction)["Delta_Passage:PhaseP3-P9 (Pre)"] * (-1)

# Calculate fold change
fold_change <- rate_accel / rate_pre

# Interaction term p-value
p_interaction <- model_summary$coefficients[nrow(model_summary$coefficients), "Pr(>|t|)"]

# Construct summary data frame for Panel B
rate_df <- data.frame(
  Phase = factor(c("P3-P9\n(Pre-senescence)", "P12-P16\n(Acceleration)"), 
                 levels = c("P3-P9\n(Pre-senescence)", "P12-P16\n(Acceleration)")),
  Rate = c(rate_pre, rate_accel),
  Group = c("Pre", "Accel")
)

# ------------------------------------------------------------------------------
# 4. Panel A: Trajectory plot with stage-specific background shading
# ------------------------------------------------------------------------------
p_panel_a <- ggplot(analysis_sub, aes(x = Passage, y = Score)) +
  # Add background shading to distinguish different phases
  annotate("rect", xmin = 2.5, xmax = 9.5, ymin = -Inf, ymax = Inf, fill = "#00AFBB", alpha = 0.1) +
  annotate("rect", xmin = 11.5, xmax = 16.5, ymin = -Inf, ymax = Inf, fill = "#F8766D", alpha = 0.1) +
  # Add phase labels
  annotate("text", x = 6, y = max(analysis_sub$Score) * 1.02, label = "Pre-senescence", color = "#00AFBB", fontface = "bold", size = 3.8) +
  annotate("text", x = 14, y = max(analysis_sub$Score) * 1.02, label = "Acceleration", color = "#F8766D", fontface = "bold", size = 3.8) +
  # Fit separate slope lines for each phase
  geom_smooth(data = filter(analysis_sub, Phase == "P3-P9 (Pre)"), method = "lm", se = TRUE, color = "#00AFBB", fill = "#7570B3", alpha = 0.2) +
  geom_smooth(data = filter(analysis_sub, Phase == "P12-P16 (Accel)"), method = "lm", se = TRUE, color = "#F8766D", fill = "#D95F02", alpha = 0.2) +
  # Add jittered data points
  geom_jitter(aes(color = Phase), width = 0.15, size = 2.8, alpha = 0.85) +
  scale_color_manual(values = c("P3-P9 (Pre)" = "#00AFBB", "P12-P16 (Accel)" = "#F8766D")) +
  scale_x_continuous(breaks = c(3, 9, 12, 16)) +
  labs(
    title = "A. SenMayo Score Trajectory",
    x = "Cell Passage",
    y = "SenMayo Score (ssGSEA)"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    legend.position = "none"
  )

# ------------------------------------------------------------------------------
# 5. Panel B: Rate comparison and fold-change visualization (Bar Plot)
# ------------------------------------------------------------------------------
p_panel_b <- ggplot(rate_df, aes(x = Phase, y = Rate, fill = Group)) +
  geom_col(width = 0.5, alpha = 0.85, color = "black", linewidth = 0.3) +
  scale_fill_manual(values = c("Pre" = "#00AFBB", "Accel" = "#F8766D")) +
  # Add rate labels on top of the bars
  geom_text(aes(label = sprintf("%.4f / p", Rate)), vjust = 1.5, color = "white", fontface = "bold", size = 3.5) +
  # Add fold-change arrow/arc and corresponding value
  annotate("segment", x = 1, xend = 2, y = max(rate_df$Rate) * 1.15, yend = max(rate_df$Rate) * 1.15,
           linewidth = 0.6, arrow = arrow(ends = "both", length = unit(0.08, "inches"))) +
  annotate("text", x = 1.5, y = max(rate_df$Rate) * 1.25, 
           label = sprintf("%.2f-Fold Increase\n(Interaction p = %.2e)", fold_change, p_interaction),
           fontface = "bold", size = 3.6, color = "#F8766D") +
  scale_y_continuous(limits = c(0, max(rate_df$Rate) * 1.45), expand = c(0, 0)) +
  labs(
    title = "B. Rate Comparison & Acceleration",
    x = NULL,
    y = "Score Increase Rate (ΔScore / Passage)"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    legend.position = "none"
  )

# ------------------------------------------------------------------------------
# 6. Combine the final figure (Patchwork)
# ------------------------------------------------------------------------------
final_plot <- p_panel_a + p_panel_b + plot_layout(widths = c(1.2, 1))

print(final_plot)

#--------------------------------------

#Extended Data Figure 1c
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



#Extended Data Figure 1d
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
# ------------------------------------------------------------------------------
#Extended Data Figure 2e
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

#----------Extended Data Figure 4b--------------------------------------#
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
