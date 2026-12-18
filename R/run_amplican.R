# run_amplican.R: run ampliCan's amplicanPipeline() with the settings of Francois Kroll's MiSeq protocol.
#
# Three non-default settings (from the protocol); every other argument is left at ampliCan's default:
#   min_freq        = 0.005  an event found in the pooled control reads (Control = 1) of the same guideRNA + Group at a
#                            frequency > 0.5 % is removed from the injected samples (ampliCan's amplicanNormalize).
#                            Note: it does NOT remove rare events within an injected sample.
#   average_quality = 25     reads whose mean base quality (Phred) is < 25 are dropped
#   cut_buffer      = 12     the expected cut site is the UPPER-CASE part of the Amplicon column (the PAM, in the
#                            protocol's format), widened by 12 bp on each side; an indel counts as an edit only if it
#                            overlaps that window (ampliCan's default is 5)
#
# Usage: Rscript run_amplican.R <config.csv> <fastq_folder> <results_folder> [resume]
#   resume: finish a run that stopped, in the same results folder (ampliCan >= 1.31's own continue = TRUE reuses the
#           files that run already saved). For ampliCan 1.8.2 use resume_amplican_1.8.2.R instead.

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 3:4)
config <- normalizePath(args[1], mustWork = TRUE)
fastq_folder <- normalizePath(args[2], mustWork = TRUE)
results_folder <- args[3]
resume <- length(args) == 4 && args[4] == "resume"

# ampliCan cannot overwrite an earlier run
if (!resume && dir.exists(results_folder) && length(list.files(results_folder, all.files = TRUE, no.. = TRUE)) > 0)
  stop("results folder is not empty: ", results_folder, " (move or delete it yourself before re-running)")
if (resume && !file.exists(file.path(results_folder, "RunParameters.txt")))
  stop("resume asked, but ", results_folder, " has no earlier ampliCan run")
dir.create(results_folder, recursive = TRUE, showWarnings = FALSE)
results_folder <- normalizePath(results_folder)

suppressPackageStartupMessages(library(amplican))

amplicanPipeline(config = config,
                 fastq_folder = fastq_folder,
                 results_folder = results_folder,
                 min_freq = 0.005,
                 average_quality = 25,
                 cut_buffer = 12)

writeLines(capture.output(sessionInfo()), file.path(results_folder, "sessionInfo.txt"))
cat("ampliCan finished. Results in", results_folder, "\n")
