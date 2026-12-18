# resume_amplican_1.8.2.R: finish an ampliCan 1.8.2 run from its saved events, in a fresh R session.
#
# Why: ampliCan 1.8.2 has no `continue` option (added in later versions). If R stops right after ampliCan has written
# alignments/raw_events.csv (seen during testing: out-of-memory kill, data.table "R_Reprotect" error), this script does
# the rest of the run.
#
# What it does: NO ampliCan code is retyped. It takes the body of the installed amplican::amplicanPipeline,
# finds the statement `data.table::setDT(aln)` that directly follows the raw_events.csv write, and evaluates
# every statement from there to the write of config_summary.csv (overlaps, consensus, primer filter,
# PRIMER_DIMER, Low_Score, Reads_Filtered, shift, normalise, summarise), unchanged. The two objects those
# statements need are the ones ampliCan itself saved at that point:
#   aln  <- data.table::fread("alignments/raw_events.csv")          (what ampliCan had just written)
#   cfgT <- experimentData(readRDS("alignments/AlignmentsExperimentSet.rds"))   (= experimentData(aln) in the pipeline)
# All pipeline arguments are the function's own defaults except the three we set in run_amplican.R
# (min_freq = 0.005, average_quality = 25, cut_buffer = 12). Reports are not knitted (they do not change numbers).
# Tested: runs finished this way gave config_summary.csv files identical to uninterrupted runs.
#
# Usage: Rscript resume_amplican_1.8.2.R <results_folder>
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1)
results_folder <- normalizePath(args[1], mustWork = TRUE)
suppressPackageStartupMessages(library(amplican))
stopifnot(as.character(packageVersion("amplican")) == "1.8.2")
resultsFolder <- file.path(results_folder, "alignments")
stopifnot(file.exists(file.path(resultsFolder, "raw_events.csv")),
          !file.exists(file.path(results_folder, "config_summary.csv")))

f <- amplican::amplicanPipeline
# the pipeline's environment: every argument at its default, then our three settings
e <- new.env(parent = environment(f))           # parent = ampliCan namespace, so internal functions resolve
for (a in names(formals(f))) if (!identical(formals(f)[[a]], quote(expr = ))) assign(a, eval(formals(f)[[a]], e), envir = e)
assign("min_freq", 0.005, envir = e); assign("average_quality", 25, envir = e); assign("cut_buffer", 12, envir = e)
assign("results_folder", results_folder, envir = e)
assign("resultsFolder", resultsFolder, envir = e)
message("Reading complete events - unfiltered (raw_events.csv written by the stopped run)...")
assign("aln", data.table::fread(file.path(resultsFolder, "raw_events.csv")), envir = e)
assign("cfgT", experimentData(readRDS(file.path(resultsFolder, "AlignmentsExperimentSet.rds"))), envir = e)

stmts <- as.list(body(f))[-1]                   # drop the `{`
txt <- vapply(stmts, function(s) paste(deparse(s), collapse = " "), "")
i_from <- which(txt == "data.table::setDT(aln)")[1]
i_to <- grep("config_summary.csv", txt, fixed = TRUE)[1]
stopifnot(!is.na(i_from), !is.na(i_to), i_to > i_from,
          grepl("raw_events.csv", txt[i_from - 1], fixed = TRUE))   # the statement before must be the raw_events write
message("Evaluating amplicanPipeline statements ", i_from, "..", i_to, " of ", length(stmts), " unchanged:")
for (k in i_from:i_to) {
  message("  ", substr(txt[k], 1, 100))
  eval(stmts[[k]], envir = e)
}
writeLines(c(capture.output(sessionInfo()), "", "Finished by resume_amplican_1.8.2.R from raw_events.csv"),
           file.path(results_folder, "sessionInfo_resume.txt"))
message("Finished: config_summary.csv written.")
