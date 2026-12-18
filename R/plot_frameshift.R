# plot_frameshift.R: frameshift stacked barplot (Kroll et al. 2021 eLife, Fig 2A style) from ampliCan's config_summary.csv.
#
# Repeats the arithmetic of Francois Kroll's public script f0knockout/MiSeq/MiSeq_frameshiftstack.R, with the defaults
# of his ggFrameshift() (documented in the header of ggStack.R, github.com/francoiskroll/cutter_dev):
#   mincov = 30   minimum coverage, "above or equal to", in read PAIRS (1 pair = 1x), as ampliCan counts
#   colours #5a6974 (grey, edited in frame) and #f1876b (orange, frameshifted); 159.1 x 82.03 mm
#
# Per sample, from config_summary.csv (all counts are after ampliCan's normalisation to the controls):
#   edit          = Reads_Edited / Reads_Filtered * 100                          (% reads with an indel at the cut window)
#   frameshift    = Reads_Frameshifted / Reads_Filtered * 100                    (% reads whose indels sum to a non-multiple of 3)
#   nonframeshift = (Reads_Edited - Reads_Frameshifted) / Reads_Filtered * 100   (% edited but in frame)
#   frameshift + nonframeshift = edit, so the stacked bar's height is the % edited reads. NaN (0/0) -> 0.
#
# One panel per guideRNA; within it, controls (Control = 1/TRUE) first, then the other samples, in config order.
# Bars are labelled with the sample ID. Optional: a csv with columns Barcode and any of `panel` (panel title) and
# `label` (bar label) to replace these.
#
# Usage: Rscript plot_frameshift.R <config_summary.csv> <out_dir> [labels.csv]
# Writes: frameshift_per_sample.csv, frameshift_summary_by_panel.csv, frameshift_barplot.pdf / .png

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 2:3)
summ_file <- args[1]; out_dir <- args[2]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages({ library(ggplot2); library(reshape2) })

mincov <- 30
mutated_col <- "#5a6974"
frameshift_col <- "#f1876b"

summ0 <- read.csv(summ_file, check.names = FALSE, stringsAsFactors = FALSE)
summ0$order <- seq_len(nrow(summ0))
summ0$is_control <- toupper(as.character(summ0$Control)) %in% c("1", "TRUE")
summ0$panel <- summ0$guideRNA
summ0$label <- summ0$ID
if (length(args) == 3) {
  lab <- read.csv(args[3], stringsAsFactors = FALSE)
  stopifnot("Barcode" %in% names(lab))
  m <- match(summ0$Barcode, lab$Barcode)
  for (k in intersect(c("panel", "label"), names(lab))) summ0[[k]] <- ifelse(is.na(m), summ0[[k]], lab[[k]][m])
}

# --- the maths of MiSeq_frameshiftstack.R ---
summ0$edit <- (summ0$Reads_Edited / summ0$Reads_Filtered) * 100
summ0$frameshift <- (summ0$Reads_Frameshifted / summ0$Reads_Filtered) * 100
summ0$nonframeshift <- ((summ0$Reads_Edited - summ0$Reads_Frameshifted) / summ0$Reads_Filtered) * 100
for (k in c("edit", "frameshift", "nonframeshift")) summ0[[k]][is.nan(summ0[[k]])] <- 0
summ0$kept_mincov <- summ0$Reads_Filtered >= mincov

# --- per-sample table (all samples, including those below coverage) ---
summ0$panel <- factor(summ0$panel, levels = unique(summ0$panel))
summ0 <- summ0[order(summ0$panel, !summ0$is_control, summ0$order), ]
tab_cols <- c("ID", "Barcode", "panel", "label", "is_control", "Reads", "PRIMER_DIMER", "Low_Score", "Reads_Filtered",
              "Reads_Edited", "Reads_Frameshifted", "edit", "frameshift", "nonframeshift", "kept_mincov")
write.csv(summ0[, tab_cols], file.path(out_dir, "frameshift_per_sample.csv"), row.names = FALSE)

# --- plot (samples with >= mincov only, as ggFrameshift) ---
summ <- summ0[summ0$kept_mincov, ]
summ$xkey <- factor(paste(summ$panel, summ$Barcode), levels = unique(paste(summ$panel, summ$Barcode)))
summ_m <- melt(summ[, c("xkey", "panel", "nonframeshift", "frameshift")],
               id.vars = c("xkey", "panel"), variable.name = "type", value.name = "prop")
summ_m$type <- factor(summ_m$type, levels = c("nonframeshift", "frameshift"))
n_drop <- tapply(!summ0$kept_mincov, summ0$panel, sum)
facet_lab <- setNames(paste0(names(n_drop), "\n(", n_drop, " below ", mincov, "x not shown)"), names(n_drop))

p <- ggplot(summ_m, aes(x = xkey, y = prop, fill = type)) +
  geom_col(width = 0.85) +
  facet_grid(~ panel, scales = "free_x", space = "free_x", labeller = labeller(panel = facet_lab)) +
  scale_fill_manual(drop = FALSE, values = c(mutated_col, frameshift_col), labels = c("edited, in frame", "frameshifted")) +
  scale_x_discrete(labels = setNames(summ$label, summ$xkey)) +
  coord_cartesian(ylim = c(0, 100)) +
  ylab("% reads") + xlab(NULL) +
  theme_minimal() +
  theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
        axis.text.x = element_text(size = 5, angle = 90, vjust = 0.5, hjust = 1),
        axis.text.y = element_text(size = 7), axis.title = element_text(size = 9),
        strip.text = element_text(size = 6), legend.position = "top", legend.title = element_blank(),
        legend.text = element_text(size = 8))
ggsave(file.path(out_dir, "frameshift_barplot.pdf"), plot = p, width = 159.1, height = 82.03, units = "mm", useDingbats = FALSE)
ggsave(file.path(out_dir, "frameshift_barplot.png"), plot = p, width = 159.1 * 1.6, height = 82.03 * 1.6,
       units = "mm", dpi = 200, bg = "white")

# --- summary per panel, non-control samples with >= mincov ---
inj <- summ[!summ$is_control, ]
inj$frameshift_of_edited <- ifelse(inj$edit > 0, inj$frameshift / inj$edit * 100, NA)
by_panel <- do.call(rbind, lapply(split(inj, droplevels(inj$panel)), function(d) data.frame(
  panel = as.character(d$panel[1]), n_samples = nrow(d),
  edit_mean = mean(d$edit), edit_sd = sd(d$edit), edit_min = min(d$edit), edit_max = max(d$edit),
  frameshift_mean = mean(d$frameshift), frameshift_of_edited_mean = mean(d$frameshift_of_edited, na.rm = TRUE),
  coverage_median = median(d$Reads_Filtered))))
write.csv(by_panel, file.path(out_dir, "frameshift_summary_by_panel.csv"), row.names = FALSE)
print(by_panel, digits = 3)
cat("plots and tables written to", out_dir, "\n")
