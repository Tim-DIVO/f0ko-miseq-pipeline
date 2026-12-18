# prepare_inputs.R: check the ampliCan config and derive the inputs of Francois Kroll's alignment scripts from it.
#
# 1. Checks the config has ampliCan's columns, one row per well (Barcode), and that every Amplicon has exactly one
#    UPPER-CASE block (ampliCan's expected cut site; in the protocol's format: the PAM).
# 2. Reference amplicons: one fasta file per distinct Amplicon sequence, refs/amplicon_<k>.fa (k = order of first
#    appearance in the config), containing the Amplicon text exactly as in the config: one line, case kept. This is
#    the format the protocol asks for (lower case, PAM upper case).
# 3. Finds each well's two fastq files (Forward_Reads / Reverse_Reads) anywhere below <fastq_dir>, and checks that
#    the file names work with alignFilterBackSingle.command, which derives the reverse-read file and the well name
#    from the forward file name:  reverse = (text before the first "R") + "R2_" + (5th "_"-separated field),
#    and requires the 4th "_"-separated field to be "R1"  (standard MiSeq names: A01_S1_L001_R1_001.fastq.gz).
# 4. Writes wells.tsv: Barcode, forward fastq path, reverse fastq path, reference file name.
#
# Usage: Rscript prepare_inputs.R <amplican_config.csv> <fastq_dir> <out_dir>

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3)
cfg_file <- args[1]; fastq_dir <- normalizePath(args[2], mustWork = TRUE); out_dir <- args[3]
fail <- function(...) { message("ERROR: ", ...); quit(status = 1) }

cfg <- read.csv(cfg_file, stringsAsFactors = FALSE, check.names = FALSE, colClasses = "character")
need <- c("ID", "Barcode", "Forward_Reads", "Reverse_Reads", "Group", "Control", "guideRNA",
          "Forward_Primer", "Reverse_Primer", "Direction", "Amplicon")
miss <- setdiff(need, names(cfg))
if (length(miss)) fail("config is missing column(s): ", paste(miss, collapse = ", "))
if (anyDuplicated(cfg$Barcode)) fail("config has duplicated Barcode(s): ", paste(unique(cfg$Barcode[duplicated(cfg$Barcode)]), collapse = ", "))
n_upper <- vapply(gregexpr("[ACGTN]+", cfg$Amplicon), function(m) sum(m > 0), 0L)
if (any(n_upper != 1)) fail("Amplicon must contain exactly one UPPER-CASE block (the expected cut site / PAM); rows: ",
                            paste(cfg$ID[n_upper != 1], collapse = ", "))

# 2. references
dir.create(file.path(out_dir, "refs"), recursive = TRUE, showWarnings = FALSE)
amps <- unique(cfg$Amplicon)
ref_name <- setNames(sprintf("amplicon_%d.fa", seq_along(amps)), amps)
for (a in amps) writeLines(c(paste0(">", sub("\\.fa$", "", ref_name[[a]])), a), file.path(out_dir, "refs", ref_name[[a]]))

# 3. fastq files
all_fq <- list.files(fastq_dir, pattern = "\\.fastq\\.gz$", recursive = TRUE, full.names = TRUE)
find_fq <- function(f) {
  hit <- all_fq[basename(all_fq) == f]
  if (length(hit) != 1) fail(length(hit), " files named ", f, " found below ", fastq_dir, " (need exactly 1)")
  hit
}
francois_rev <- function(fwd) {
  parts <- strsplit(fwd, "_", fixed = TRUE)[[1]]
  if (length(parts) < 5 || parts[4] != "R1") return(NA_character_)
  paste0(strsplit(fwd, "R", fixed = TRUE)[[1]][1], "R2_", parts[5])
}
for (i in seq_len(nrow(cfg))) {
  r <- francois_rev(cfg$Forward_Reads[i])
  if (is.na(r) || r != cfg$Reverse_Reads[i])
    fail("fastq names of ", cfg$Barcode[i], " (", cfg$Forward_Reads[i], ", ", cfg$Reverse_Reads[i], ") do not follow the ",
         "MiSeq pattern <name>_S<n>_L001_R1_001.fastq.gz / ..._R2_001.fastq.gz that alignFilterBackSingle.command needs ",
         "(no letter R in <name>).")
}
wells <- data.frame(Barcode = cfg$Barcode,
                    forward = vapply(cfg$Forward_Reads, find_fq, ""),
                    reverse = vapply(cfg$Reverse_Reads, find_fq, ""),
                    reference = unname(ref_name[cfg$Amplicon]))
write.table(wells, file.path(out_dir, "wells.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(nrow(cfg), "wells,", length(amps), "reference amplicon(s):", paste(ref_name, collapse = ", "), "\n")
