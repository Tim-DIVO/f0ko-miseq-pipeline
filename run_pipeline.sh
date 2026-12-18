#!/usr/bin/env bash
# run_pipeline.sh: Francois Kroll's MiSeq F0-knockout analysis, from MiSeq fastq files to a frameshift barplot.
# Run setup_env.sh once first. The steps are described in README.md.
#
# Usage:  bash run_pipeline.sh <amplican_config.csv> <fastq_dir> <out_dir>
#   amplican_config.csv  ampliCan config, one row per well (columns: README.md). Passed to ampliCan unchanged.
#   fastq_dir            folder containing the MiSeq *_R1_001.fastq.gz / *_R2_001.fastq.gz files (searched recursively,
#                        so the per-well folders the MiSeq writes can be given as they are)
#   out_dir              everything is written here; nothing is written anywhere else
#
# Settings (environment variables, optional):
#   AMPLICAN_ENV  new (default): R 4.5.3 + ampliCan 1.36.2 (current Bioconductor release)
#                 lab: R 3.6.3 + ampliCan 1.8.2 (reproduces the MiSeq lab computer exactly; README.md)
#   READS         filtered (default): ampliCan runs on reads that passed Francois's alignment filter (step 4)
#                 unfiltered: ampliCan runs on the fastq files as they came off the MiSeq (steps 2-4 are skipped)
#
# Francois's two shell scripts (f0knockout/MiSeq/, fetched by setup_env.sh) run UNMODIFIED. They hard-code two paths:
#   ~/Dropbox/phd/fastarefs/<ref>.fa       reference amplicons + their index files
#   ~/packages/jvarkit/dist/samjdk.jar     jvarkit's samjdk tool, used for the soft-clip filter
# Instead of editing them, HOME is pointed at <out_dir>/home, which has exactly those paths, only for each call.
set -euo pipefail

[ $# -eq 3 ] || { sed -n '2,15p' "$0"; exit 1; }
PIPE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
FASTQ_IN="$(cd "$2" && pwd)"
mkdir -p "$3"; OUT="$(cd "$3" && pwd)"
AMPLICAN_ENV="${AMPLICAN_ENV:-new}"
READS="${READS:-filtered}"
case "$AMPLICAN_ENV" in lab|new) ;; *) echo "AMPLICAN_ENV must be lab or new"; exit 1 ;; esac
case "$READS" in filtered|unfiltered) ;; *) echo "READS must be filtered or unfiltered"; exit 1 ;; esac
export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/micromamba}"
ALIGN="$MAMBA_ROOT_PREFIX/envs/f0ko-align"
RENV="$MAMBA_ROOT_PREFIX/envs/f0ko-amplican-$AMPLICAN_ENV"   # the ampliCan run itself
PLOTENV="$MAMBA_ROOT_PREFIX/envs/f0ko-amplican-new"           # input check + plot (base R / ggplot2 only)
RSCRIPT="$PLOTENV/bin/Rscript"
FK="$PIPE/f0knockout/MiSeq"
FK_COMMIT=670ee926f4022c02f8473ef3d7f572fcb996c837
FAKEHOME="$OUT/home"
ALLFASTQ="$OUT/allfastq"
LOGS="$OUT/logs"
RUN="${AMPLICAN_ENV}_${READS}"
AMPLICAN_OUT="$OUT/amplican_$RUN"
mkdir -p "$LOGS"
log() { echo; echo "==== $* ===="; }

# ---- 0. Francois's scripts must be byte-identical to the pinned upstream commit ----
log "0. checking f0knockout scripts"
for f in MiSeq/alignFilterBackSingle.command MiSeq/prepareFastaRef.command; do
  [ "$(git -C "$PIPE/f0knockout" hash-object --no-filters "$f")" = "$(git -C "$PIPE/f0knockout" rev-parse "$FK_COMMIT:$f")" ] \
    || { echo "ERROR: $f is not identical to upstream $FK_COMMIT (run setup_env.sh)"; exit 1; }
done
echo "ok: identical to upstream $FK_COMMIT"

# ---- 1. check the config; reference amplicons and fastq list from it ----
log "1. checking config, writing reference amplicons"
"$RSCRIPT" "$PIPE/R/prepare_inputs.R" "$CONFIG" "$FASTQ_IN" "$OUT"

# ---- 2. gather the fastq files of the config's wells into one folder (copies) ----
log "2. gathering fastq files into $ALLFASTQ"
mkdir -p "$ALLFASTQ"
tail -n +2 "$OUT/wells.tsv" | while IFS=$'\t' read -r well fwd rvs ref; do
  for f in "$fwd" "$rvs"; do [ -e "$ALLFASTQ/$(basename "$f")" ] || cp "$f" "$ALLFASTQ/"; done
done
echo "$(ls "$ALLFASTQ"/*.fastq.gz | wc -l) fastq.gz files"

if [ "$READS" = filtered ]; then
  # ---- 3. references into ~/Dropbox/phd/fastarefs (= $FAKEHOME/...), indexed with prepareFastaRef.command ----
  log "3. reference amplicons: prepareFastaRef.command"
  FASTAREFS="$FAKEHOME/Dropbox/phd/fastarefs"
  mkdir -p "$FASTAREFS"
  for f in "$OUT"/refs/*.fa; do
    r=$(basename "$f")
    if [ -f "$FASTAREFS/${r%.fa}.dict" ] && cmp -s "$f" "$FASTAREFS/$r"; then echo "$r indexed before"; continue; fi
    cp "$f" "$FASTAREFS/$r"
    HOME="$FAKEHOME" PATH="$ALIGN/bin:$PATH" bash "$FK/prepareFastaRef.command" "$r" > "$LOGS/prepareFastaRef_${r%.fa}.log" 2>&1
    echo "$r: $(sed -n 2p "$f" | tr -d '\n' | wc -c) bp, upper-case part = $(sed -n 2p "$f" | tr -cd 'ACGTN')"
  done
  # samjdk.jar for ~/packages/jvarkit/dist/: current jvarkit ships a single jvarkit.jar instead of one jar per tool.
  # This jar contains only a manifest that starts jvarkit's SamJdk class from the conda jvarkit.jar.
  JVDIST="$FAKEHOME/packages/jvarkit/dist"
  mkdir -p "$JVDIST"
  JVJAR=$(ls "$ALIGN"/share/jvarkit-*/jvarkit.jar)
  printf 'Main-Class: com.github.lindenb.jvarkit.tools.samjs.SamJdk\nClass-Path: file://%s\n' "$JVJAR" > "$JVDIST/manifest.txt"
  "$ALIGN/bin/jar" cfm "$JVDIST/samjdk.jar" "$JVDIST/manifest.txt"

  # ---- 4. align, filter, convert back to fastq: alignFilterBackSingle.command, one call per well ----
  # Run from inside allfastq. Keeps reads that are > 140 bp, mapping quality > 40, < 20 % soft-clipped;
  # writes them to allfastq/filterfastq/ under the original file names.
  log "4. alignFilterBackSingle.command, one call per well"
  cd "$ALLFASTQ"
  tail -n +2 "$OUT/wells.tsv" | while IFS=$'\t' read -r well fwd rvs ref; do
    f=$(basename "$fwd"); w="${f%%_*}"; w="${w#*-}"
    if [ -f "filterfastq/$f" ] && [ -f "${w}_filter.bam" ]; then echo "$well done before"; continue; fi
    HOME="$FAKEHOME" PATH="$ALIGN/bin:$PATH" bash "$FK/alignFilterBackSingle.command" "$f" "$ref" > "$LOGS/align_${well}.log" 2>&1
    [ -s "filterfastq/$f" ] || { echo "ERROR: no filtered reads written for $well (log: $LOGS/align_${well}.log)"; exit 1; }
    echo "$well -> $ref"
  done
  cd "$PIPE"

  # read counts before / after the filter (QC table, not used further)
  counts="$OUT/read_counts_per_well.tsv"
  printf 'well\treference\traw_read_pairs\tfiltered_read_pairs\n' > "$counts"
  tail -n +2 "$OUT/wells.tsv" | while IFS=$'\t' read -r well fwd rvs ref; do
    f=$(basename "$fwd")
    printf '%s\t%s\t%s\t%s\n' "$well" "$ref" $(( $(zcat "$ALLFASTQ/$f" | wc -l) / 4 )) \
      $(( $(zcat "$ALLFASTQ/filterfastq/$f" | wc -l) / 4 )) >> "$counts"
  done
  echo "read counts per well -> $counts"
  FASTQ="$ALLFASTQ/filterfastq"
else
  log "3-4. skipped (READS=unfiltered)"
  FASTQ="$ALLFASTQ"
fi

# ---- 5. ampliCan ----
log "5. ampliCan: env $AMPLICAN_ENV ($("$RENV/bin/Rscript" -e 'cat(R.version.string, "/ ampliCan", as.character(packageVersion("amplican")))')), $READS reads"
[ ! -e "$AMPLICAN_OUT" ] || { echo "ERROR: $AMPLICAN_OUT exists; move it away first (ampliCan cannot overwrite)"; exit 1; }
if ! PATH="$RENV/bin:$PATH" Rscript "$PIPE/R/run_amplican.R" "$CONFIG" "$FASTQ" "$AMPLICAN_OUT" > "$LOGS/amplican_$RUN.log" 2>&1; then
  # Fallback: if R stops after ampliCan wrote alignments/raw_events.csv, finish the run from that file (README.md).
  echo "ampliCan stopped: $(grep -m1 -E 'segfault|Error|Killed' "$LOGS/amplican_$RUN.log" || echo 'killed')"
  [ -f "$AMPLICAN_OUT/alignments/raw_events.csv" ] && grep -q "Saving complete events" "$LOGS/amplican_$RUN.log" \
    || { echo "stopped before raw_events.csv was written; cannot finish"; tail -30 "$LOGS/amplican_$RUN.log"; exit 1; }
  if [ "$AMPLICAN_ENV" = lab ]; then
    echo "finishing from raw_events.csv with R/resume_amplican_1.8.2.R"
    PATH="$RENV/bin:$PATH" Rscript "$PIPE/R/resume_amplican_1.8.2.R" "$AMPLICAN_OUT" > "$LOGS/amplican_${RUN}_resume.log" 2>&1 \
      || { tail -30 "$LOGS/amplican_${RUN}_resume.log"; exit 1; }
  else
    echo "resuming with ampliCan's own continue = TRUE"
    PATH="$RENV/bin:$PATH" Rscript "$PIPE/R/run_amplican.R" "$CONFIG" "$FASTQ" "$AMPLICAN_OUT" resume > "$LOGS/amplican_${RUN}_resume.log" 2>&1 \
      || { tail -30 "$LOGS/amplican_${RUN}_resume.log"; exit 1; }
  fi
fi
echo "ampliCan done -> $AMPLICAN_OUT"

# ---- 6. frameshift stacked barplot ----
log "6. frameshift plot"
"$RSCRIPT" "$PIPE/R/plot_frameshift.R" "$AMPLICAN_OUT/config_summary.csv" "$OUT/plots_$RUN"
echo; echo "done. Main table: $AMPLICAN_OUT/config_summary.csv   Plot: $OUT/plots_$RUN/frameshift_barplot.pdf"
