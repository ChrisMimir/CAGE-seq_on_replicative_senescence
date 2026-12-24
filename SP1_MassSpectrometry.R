# ============================================================================
# SP1 mass spectrometry analysis and figure generation
# Combined workflow:
#   Part 1: XIC and annotated MS2 spectra
#   Part 2: Ratio-based comparison of SP1 isoform marker peptides
# Note: update the input and output paths before running on another machine.
# ============================================================================

# ============================================================================
# PART 1: XIC AND ANNOTATED MS2 SPECTRA
# ============================================================================

# ============================================================================
# Mass spectrometry evidence for SP1b: XIC (+/-10 ppm) and annotated MS2 spectra
# Data sources: Thermo RAW (CISR6499-01_P6 / CISR6499-02_P17) + DIA-NN report CISR6499re.tsv
#
# Figures (display and export each figure independently; do not combine panels; arrange panels manually as needed):
#   XIC: two peptides x two samples = 4 figures (SP1b is required; SP1a/c controls can be disabled with the switch)
#   MS2: two peptides x two samples = 4 figures (annotation by matching theoretical b/y fragments within +/-10 ppm)
#
# Usage: open in RStudio and select Source
# Dependency: rawrr (automatically installed via BiocManager if missing; Windows requires .NET Framework, usually preinstalled)
# Note: RAW files are approximately 950 MB; 1-3 minutes per XIC extraction is normal
# No files are written by default; set SAVE_FILE to TRUE to export figures
# ============================================================================

# ---- 0. Adjustable parameters -----------------------------------------------
SAVE_FILE <- FALSE
OUT_DIR   <- "C:/Users/Jiaqi/Documents/kimi/tasks/2026-10-05/13-50-22-53cfc8cb/outputs/SP1_MS_figures"

RAW_DIR   <- "C:/Users/Jiaqi/Downloads/CISR6499_再解析/CISR6499_再解析　MS data"
REPORT_TSV <- "C:/Users/Jiaqi/Downloads/CISR6499_再解析/CISR6499_再解析　DIA-NN/CISR6499re.tsv"

PPM_TOL   <- 10        # Mass tolerance (ppm); the median MS2 mass error in the local data is approximately 2.4 ppm
XIC_WIN   <- 1.5       # XIC x-axis zoom window (RT +/- minutes)
DO_AC_CONTROL <- TRUE  # Whether to also generate plots for the SP1a/c control peptide

FIG_W <- 6.0; FS_TITLE <- 10; FS_AXIS <- 8.5; FS_NOTE <- 8
C_B <- "#SP1b (coral red)
C_A <- "#SP1a/c (teal)
C_BION <- "#b ions in the spectra
C_YION <- "#y ions in the spectra
C_UNK  <- "#Unmatched peaks

# ---- 1. Packages ------------------------------------------------------------
if (!requireNamespace("rawrr", quietly = TRUE)) BiocManager::install("rawrr")
library(rawrr); library(data.table); library(ggplot2); library(scales)

theme_pub <- theme_classic(base_size = FS_AXIS, base_family = "sans") +
  theme(axis.text = element_text(size = FS_AXIS, colour = "black"),
        plot.title = element_text(size = FS_TITLE, face = "bold"),
        plot.subtitle = element_text(size = FS_NOTE, colour = "#444444"),
        legend.position = "none",
        plot.margin = margin(2, 6, 2, 2))

# ---- 2. Extract RT / PEP / Q.Value / Ms2.Scan from the DIA-NN report --------
peps <- data.frame(
  key    = c("SP1b", "SP1ac"),
  seq    = c("MDEMTAVVK", "SDQDHSMDEMTAVVK"),
  modseq = c("(UniMod:1)MDEMTAVVK", "(UniMod:1)SDQDHSMDEMTAVVK"),
  z      = c(2, 3),
  mz     = c(533.2514, 578.91516),   # Use Precursor.Mz from the DIA-NN report
  color  = c(C_B, C_A),
  stringsAsFactors = FALSE)

rep <- fread(REPORT_TSV,
             select = c("Run", "Modified.Sequence", "Precursor.Charge",
                        "Precursor.Mz", "RT", "RT.Start", "RT.Stop",
                        "Q.Value", "PEP"))
rep <- rep[Modified.Sequence %in% peps$modseq]
rep[, run := sub("\\.raw$", "", basename(Run))]
rep <- merge(rep,
             data.frame(modseq = peps$modseq, key = peps$key, stringsAsFactors = FALSE),
             by.x = "Modified.Sequence", by.y = "modseq")
stopifnot(nrow(rep) == nrow(peps) * 2)  # Two peptides x two samples
print(rep[, .(run, key, Precursor.Mz, RT, Q.Value, PEP)])

raw_of <- function(run) file.path(RAW_DIR, paste0(run, ".raw"))

# Select MS2 scans from the RAW index:
# Note that the 'Ms2.Scan' numbers in the DIA-NN report do not match Thermo scan numbers (observed offset approximately 700),
# so do not use the reported scan numbers. Instead, select scans whose isolation window contains the precursor m/z (8-Da window in this method) and whose RT is closest.
idx_cache <- new.env()
get_index <- function(raw) {
  if (is.null(idx_cache[[raw]])) idx_cache[[raw]] <- rawrr::readIndex(raw)
  idx_cache[[raw]]
}
pick_ms2_scan <- function(idx, mz, rt, half_win = 4.0, rt_tol = 0.1) {
  cand <- idx[idx$MSOrder == "Ms2" &
              abs(idx$precursorMass - mz) < half_win &
              abs(idx$StartTime - rt) < rt_tol, ]
  if (nrow(cand) == 0) stop("未找到 MS2 扫描：m/z ", mz, " RT ", rt)
  cand[which.min(abs(cand$StartTime - rt)), ]
}

# ---- 3. Theoretical fragment calculation (monoisotopic residue masses; N-alpha-acetyl +42.010565) ----
AA <- c(A=71.03711, R=156.10111, N=114.04293, D=115.02694, C=160.03065,
        E=129.04259, Q=128.05858, G=57.02146, H=137.05891, I=113.08406,
        L=113.08406, K=128.09496, M=131.04049, F=147.06841, P=97.05276,
        S=87.03203, T=101.04768, W=186.07931, Y=163.06333, V=99.06841)
ACETYL <- 42.010565; H2O <- 18.010565; PROTON <- 1.007276

theo_frags <- function(seq) {
  v <- AA[strsplit(seq, "")[[1]]]; n <- length(v)
  bm <- cumsum(v)[1:(n-1)] + ACETYL + PROTON          # b ions carry N-alpha-acetyl
  ym <- rev(cumsum(rev(v)))[1:(n-1)] + H2O + PROTON   # y ions
  data.frame(ion = c(paste0("b", 1:(n-1)), paste0("y", 1:(n-1))),
             mz  = c(bm, ym), stringsAsFactors = FALSE)
}

match_frags <- function(peaks, frags, ppm) {
  peaks$ion <- NA; peaks$err_ppm <- NA
  for (i in seq_len(nrow(frags))) {
    d <- abs(peaks$mz - frags$mz[i]) / frags$mz[i] * 1e6
    j <- which(d < ppm)
    if (length(j)) { j <- j[which.max(peaks$int[j])]
      peaks$ion[j] <- frags$ion[i]; peaks$err_ppm[j] <- round(d[j], 1) }
  }
  peaks
}

# ---- 4. Generate XIC and MS2 plots for each sample x peptide -----------------
plots <- list()
for (i in seq_len(nrow(rep))) {
  r <- rep[i]; pep <- peps[peps$key == r$key, ]; raw <- raw_of(r$run)
  lab <- paste0(pep$key, "_", r$run)

  ## 4a. XIC (MS1, +/-PPM_TOL ppm) ----------------------------------------------
  xc <- rawrr::readChromatogram(raw, mass = pep$mz, tol = PPM_TOL)  # The tol unit is ppm
  x  <- if (!is.null(xc$times)) xc else xc[[1]]   # Compatible with return structures from different rawrr versions
  xdf <- data.frame(rt = x$times, int = x$intensities)
  xdf$rel <- xdf$int / max(xdf$int, na.rm = TRUE) * 100
  plots[[paste0("XIC_", lab)]] <- ggplot(xdf, aes(rt, rel)) +
    geom_line(colour = pep$color, linewidth = 0.5) +
    annotate("rect", xmin = r$RT.Start, xmax = r$RT.Stop,
             ymin = 0, ymax = 105, alpha = 0.15, fill = pep$color) +
    annotate("point", x = r$RT, y = 100, colour = pep$color, size = 1.6) +
    annotate("text", x = r$RT, y = 107,
             label = sprintf("RT %.2f min\nPEP %.1e", r$RT, r$PEP),
             size = FS_NOTE * 0.32, colour = "#333333", hjust = 0.5) +
    coord_cartesian(xlim = c(r$RT - XIC_WIN, r$RT + XIC_WIN)) +
    labs(title = paste0(pep$modseq, " (z", pep$z, ")  ±", PPM_TOL, " ppm XIC"),
         subtitle = paste0(r$run, "   Q.Value ", formatC(r$Q.Value, format = "e", digits = 1)),
         x = "retention time (min)", y = "relative intensity (%)") +
    theme_pub

  ## 4b. Annotated MS2 (select scans from the RAW index; rawrr spectrum fields are mZ/intensity) ----
  hit <- pick_ms2_scan(get_index(raw), pep$mz, r$RT)
  sp  <- rawrr::readSpectrum(raw, scan = hit$scan)[[1]]
  mz  <- sp$mZ; int <- sp$intensity
  if (length(mz) == 0 && length(sp$centroid.mZ) > 0) {  # Fallback: use the centroid stream
    mz <- sp$centroid.mZ; int <- sp$centroid.intensity
  }
  pk <- data.frame(mz = mz, int = int)
  pk$rel <- pk$int / max(pk$int, na.rm = TRUE) * 100
  pk <- match_frags(pk, theo_frags(pep$seq), PPM_TOL)
  pk$grp <- ifelse(is.na(pk$ion), "unmatched",
                   ifelse(substr(pk$ion, 1, 1) == "b", "b", "y"))
  n_matched <- sum(!is.na(pk$ion))
  matched_pct <- sum(pk$rel[!is.na(pk$ion)])

  plots[[paste0("MS2_", lab)]] <- ggplot(pk) +
    geom_segment(aes(x = mz, xend = mz, y = 0, yend = rel, colour = grp),
                 linewidth = 0.55) +
    geom_point(data = pk[!is.na(pk$ion), ],
               aes(mz, rel), size = 0.8) +
    geom_text(data = pk[!is.na(pk$ion) & pk$rel > 4, ],
              aes(mz, rel, label = ion), vjust = -0.6,
              size = FS_NOTE * 0.32, colour = "#333333") +
    scale_colour_manual(values = c(b = C_BION, y = C_YION, unmatched = C_UNK)) +
    labs(title = paste0("MS/MS  ", pep$modseq, " (z", pep$z, "+)  ", r$run),
         subtitle = sprintf("scan %d, RT %.2f min, PEP %.1e | matched b/y: %d ions, %.0f%% of base peak",
                            hit$scan, hit$StartTime, r$PEP, n_matched, matched_pct),
         x = "m/z", y = "relative intensity (%)") +
    theme_pub

  cat(sprintf("[%s] matched %d/%d fragment ions (%.0f%% intensity), ppm errors: %s\n",
              lab, n_matched, nrow(theo_frags(pep$seq)), matched_pct,
              paste(pk$err_ppm[!is.na(pk$ion)], collapse = ", ")))
}

# SP1a/c control switch: when disabled, retain only plots for the SP1b peptide
if (!DO_AC_CONTROL)
  plots <- plots[!grepl("SP1ac", names(plots))]

# ---- 5. Display / export ----------------------------------------------------
# Display each figure independently (use the arrows in the Plots pane); do not combine or assemble panels
for (nm in names(plots)) { print(plots[[nm]]) }

if (SAVE_FILE) {
  if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE)
  for (nm in names(plots))
    ggsave(file.path(OUT_DIR, paste0(nm, ".pdf")), plots[[nm]],
           width = FIG_W, height = 3.4)
  cat("已写出", length(plots), "张图至", OUT_DIR, "\n")
}

# ============================================================================
# PART 2: RATIO-BASED COMPARISON OF SP1 ISOFORM MARKER PEPTIDES
# ============================================================================

# ============================================================================
# SP1b fraction of total SP1 - ratio-based comparison (no absolute quant)
# Data: DIA-NN re-analysis peptide matrix (CISR6499re.pr_matrix.tsv)
#
# Method:
#   * Denominator "total SP1" = median intensity of SP1 peptides SHARED by
#     all isoforms (10 peptides -> robust against single-peptide bias).
#   * Numerators = isoform-specific peptides (both N-alpha-acetylated):
#       MDEMTAVVK        -> SP1b
#       SDQDHSMDEMTAVVK  -> SP1a/c
#   * The fold change of each ratio (P17 vs P6) cancels ionization-efficiency
#     bias, IP-enrichment differences and loading differences simultaneously,
#     because the SAME peptide pair is measured in both samples.
#   * n = 1 per sample -> descriptive comparison only, no statistics.
#
# Outputs (written next to the input file):
#   SP1b_fraction_of_totalSP1.pdf / .png  (figure)
#   SP1b_fraction_source_data.csv         (source data)
# ============================================================================

# ---- packages (auto-install if missing) -----------------------------------
pkgs <- c("ggplot2", "dplyr", "tidyr", "gridExtra", "scales")
for (p in pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
  library(p, character.only = TRUE)
}

# ---- 1. read data -----------------------------------------------------------
tsv_path <- "C:/Users/Jiaqi/Downloads/CISR6499re.pr_matrix.tsv"
# If the path fails on your machine, comment the line above and use:
# tsv_path <- file.choose()

if (!file.exists(tsv_path)) stop("Input file not found: ", tsv_path)

df <- read.delim(tsv_path, sep = "\t", check.names = FALSE,
                 stringsAsFactors = FALSE, fileEncoding = "UTF-8")
sample_cols <- colnames(df)[11:12]
sample_labs <- c("CISR6499-01 (P6)", "CISR6499-02 (P17)")

cat("Intensity columns detected:\n  ", sample_cols[1], "\n  ", sample_cols[2], "\n\n")

# ---- 2. denominator: shared SP1 peptides -----------------------------------
shared_peps <- c("EACTCPYCK", "EACTCPYCKDSEGR", "FACPECPK", "KFACPECPK",
                 "KQHICHIQGCGK", "QHICHIQGCGK", "GVGGNNGGNGNGGGAFSQAR",
                 "REACTCPYCK", "WHTGERPFMCTWSYCGK",
                 "VSGLQGSDALNIQQNQTSGGSLQAGQQK")
sp <- df[df$Stripped.Sequence %in% shared_peps, ]
if (nrow(sp) == 0) stop("Shared SP1 peptides not found - check the input file.")
sp_med <- c(median(sp[[sample_cols[1]]][sp[[sample_cols[1]]] > 0], na.rm = TRUE),
            median(sp[[sample_cols[2]]][sp[[sample_cols[2]]] > 0], na.rm = TRUE))

# ---- 3. numerators: isoform markers ----------------------------------------
mk_rows <- lapply(c("MDEMTAVVK", "SDQDHSMDEMTAVVK"), function(pp) {
  sub <- df[df$Stripped.Sequence == pp, ]
  data.frame(peptide = pp,
             raw_P6  = sum(sub[[sample_cols[1]]], na.rm = TRUE),
             raw_P17 = sum(sub[[sample_cols[2]]], na.rm = TRUE))
})
pep <- do.call(rbind, mk_rows)
pep$isoform <- ifelse(pep$peptide == "MDEMTAVVK", "SP1b", "SP1a/c")
pep$isoform <- factor(pep$isoform, levels = c("SP1b", "SP1a/c"))
pep$frac_P6  <- pep$raw_P6  / sp_med[1]
pep$frac_P17 <- pep$raw_P17 / sp_med[2]
pep$log2FC   <- log2(pep$frac_P17 / pep$frac_P6)
print(pep)

out_dir  <- "C:/Users/Jiaqi/Documents/kimi/tasks/2026-10-05/13-50-22-53cfc8cb/outputs/SP1_MS_figures"
out_csv  <- file.path(out_dir, "SP1b_fraction_source_data.csv")
out_pdf  <- file.path(out_dir, "SP1b_fraction_of_totalSP1.pdf")
out_png  <- file.path(out_dir, "SP1b_fraction_of_totalSP1.png")
write.csv(pep, out_csv, row.names = FALSE)

# ---- 4. figure --------------------------------------------------------------
plot_long <- data.frame(
  isoform  = rep(pep$isoform, 2),
  sample   = c(rep(sample_labs[1], nrow(pep)), rep(sample_labs[2], nrow(pep))),
  fraction = c(pep$frac_P6, pep$frac_P17)
)
plot_long$isoform <- factor(plot_long$isoform, levels = c("SP1b", "SP1a/c"))

delta_fc <- pep$log2FC[pep$isoform == "SP1b"] - pep$log2FC[pep$isoform == "SP1a/c"]

pA <- ggplot(plot_long, aes(x = isoform, y = fraction, fill = sample)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.65,
           colour = "black", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.3f", fraction)),
            position = position_dodge(width = 0.75), vjust = -0.4, size = 3.2) +
  scale_fill_manual(values = c("grey85", "steelblue")) +
  labs(title = "A  Isoform marker per unit total SP1",
       subtitle = paste0("marker / median of ", length(unique(sp$Stripped.Sequence)),
                         " shared SP1 peptides; n = 1/sample"),
       x = NULL, y = "marker / total SP1 (a.u.)", fill = NULL) +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold"), legend.position = "top") +
  ylim(0, max(plot_long$fraction) * 1.2)

pA

fc_long <- data.frame(isoform = pep$isoform, log2FC = pep$log2FC)
fc_long$isoform <- factor(fc_long$isoform, levels = c("SP1b", "SP1a/c"))

pB <- ggplot(fc_long, aes(x = isoform, y = log2FC, fill = isoform)) +
  geom_col(width = 0.55, colour = "black", linewidth = 0.3, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%+.2f", log2FC)),
            vjust = ifelse(fc_long$log2FC >= 0, -0.4, 1.2), size = 3.5) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  scale_fill_manual(values = c("tomato", "grey70")) +
  labs(title = "B  Change of the ratio (P17 vs P6)",
       subtitle = sprintf("normalization-free; relative shift SP1b vs SP1a/c = %+.2f log2", delta_fc),
       x = NULL, y = "log2 fold change (P17 / P6)") +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold")) +
  ylim(min(fc_long$log2FC) * 1.5, max(fc_long$log2FC) * 2)

pB
combined <- gridExtra::arrangeGrob(pA, pB, ncol = 2)


ggsave(out_pdf, combined, width = 9.5, height = 4.8)
ggsave(out_png, combined, width = 9.5, height = 4.8, dpi = 300)

cat("\nSaved:\n  ", out_pdf, "\n  ", out_png, "\n  ", out_csv, "\n")
