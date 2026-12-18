# f0ko-miseq-pipeline

Analysis of MiSeq amplicon sequencing from F0 knockouts ("crispants"), following Francois Kroll's protocol
([Kroll et al. 2021, eLife](https://doi.org/10.7554/eLife.59683); scripts: [francoiskroll/f0knockout](https://github.com/francoiskroll/f0knockout)).
Input: the MiSeq fastq files and one ampliCan config file. Output: per sample, the % of reads that carry an indel at the
cut site (% edited) and the % whose indels shift the reading frame (% frameshifted), as a table and a stacked barplot.

## Run it

You need a Linux terminal: Linux, macOS (Terminal), or on Windows **WSL** (see [Windows](#windows)).

1. **Get the code**
   ```bash
   git clone https://github.com/Tim-DIVO/f0ko-miseq-pipeline.git
   cd f0ko-miseq-pipeline
   ```
2. **Install, once** (downloads all tools into `~/micromamba`: ~4 GB plus download cache, roughly half an hour):
   ```bash
   bash setup_env.sh
   ```
3. **Write your ampliCan config**: a csv with one row per well. Columns are described [below](#the-config-file);
   an empty template is in `example/config_template.csv`.
4. **Run**:
   ```bash
   bash run_pipeline.sh my_config.csv path/to/fastq_folder path/to/output_folder
   ```
   `fastq_folder` is the folder the MiSeq gave you. The fastq files may sit in sub-folders (one per well); they are
   found by name. On a 56-well plate this takes ~35 min and ~4 GB of RAM.
5. **Results**, inside `output_folder`:
   - `plots_new_filtered/frameshift_barplot.pdf`: the plot
   - `plots_new_filtered/frameshift_per_sample.csv`: % edited and % frameshifted per sample
   - `amplican_new_filtered/config_summary.csv`: ampliCan's read counts per sample; `amplican_new_filtered/reports/`: ampliCan's html reports

Two settings, given in front of the command (defaults in bold):

| setting | values |
|---|---|
| `READS` | **`filtered`**: ampliCan analyses only the reads that pass Francois's alignment filter (step 4 below), as in the protocol. `unfiltered`: ampliCan analyses all reads. |
| `AMPLICAN_ENV` | **`new`**: R 4.5.3 + ampliCan 1.36.2 (current Bioconductor release). `lab`: R 3.6.3 + ampliCan 1.8.2, the versions on the MiSeq lab computer this was validated against. |

To reproduce the lab computer exactly: `AMPLICAN_ENV=lab READS=unfiltered bash run_pipeline.sh my_config.csv fastq_folder out_folder`.
Running more combinations into the same output folder is fine: alignment and filtering are reused, each combination
gets its own `amplican_<env>_<reads>` and `plots_<env>_<reads>` folders.

## The config file

ampliCan's standard config format. One row per well; the pipeline passes it to ampliCan unchanged.

| column | content |
|---|---|
| `ID` | sample name; used as the bar label in the plot |
| `Barcode` | unique per row, e.g. the well (`A01`) |
| `Forward_Reads`, `Reverse_Reads` | file names of the well's two fastq files, e.g. `A01_S1_L001_R1_001.fastq.gz` and `A01_S1_L001_R2_001.fastq.gz`. Names only, no folders. They must follow the MiSeq pattern `<name>_S<n>_L001_R1_001.fastq.gz` / `..._R2_001.fastq.gz` with no letter `R` in `<name>` (Francois's script finds the R2 file from the R1 name); the pipeline checks this. |
| `Group` | ampliCan's grouping; controls are pooled per `guideRNA` + `Group` |
| `Control` | `1` for control samples (e.g. scrambled-guide-injected), `0` otherwise. Indels found in the pooled controls of the same guide in > 0.5 % of reads are treated as background and removed from the other samples. |
| `guideRNA` | guide sequence (also the panel title in the plot) |
| `Forward_Primer`, `Reverse_Primer` | primer sequences as they appear in the reads (without the MiSeq adapter overhangs) |
| `Direction` | `0` if the guide is on the amplicon's forward strand, `1` if on the reverse strand |
| `Amplicon` | the PCR product, primers included, **lower case, with the PAM in UPPER CASE** (exactly one upper-case block). ampliCan counts an indel only if it overlaps the upper-case part ± 12 bp. The same sequence is used as the reference for the alignment filter. |
| `Donor` | leave empty |

## What it does

`run_pipeline.sh`, step by step. Francois's two shell scripts (`alignFilterBackSingle.command`, `prepareFastaRef.command`)
are downloaded by `setup_env.sh` from his repository at a pinned commit and run **unmodified**; step 0 checks they are
byte-identical to that commit. They expect their reference files and the jvarkit tool under fixed paths in the home
folder; instead of editing them, `HOME` is pointed at `output_folder/home`, which has those paths, for each call.

| step | what | details |
|---|---|---|
| 0 | check Francois's scripts | git hash against the pinned commit `670ee92` |
| 1 | check the config, make references | `R/prepare_inputs.R`: required columns, one row per `Barcode`, one upper-case block per `Amplicon`, fastq names; writes each distinct `Amplicon` (exactly as written in the config) to `refs/amplicon_<k>.fa` and finds every well's fastq files |
| 2 | gather fastq files | copies the config's fastq files into `allfastq/` |
| 3 | index references | `prepareFastaRef.command` (bwa index, samtools faidx, picard dictionary) |
| 4 | align and filter | `alignFilterBackSingle.command`, once per well: `bwa mem -M` against the well's amplicon, then keeps reads that are longer than 140 bp, have mapping quality > 40 and are < 20 % soft-clipped (jvarkit samjdk); writes them back to fastq (bedtools bamtofastq) in `allfastq/filterfastq/`. Steps 3–4 are skipped with `READS=unfiltered`. |
| 5 | ampliCan | `R/run_amplican.R`: `amplicanPipeline()` with Francois's three settings, everything else at ampliCan's defaults: `min_freq = 0.005` (background removal using the controls, see `Control`), `average_quality = 25` (reads with mean base quality < 25 are dropped), `cut_buffer = 12` (indels must overlap the upper-case part of `Amplicon` ± 12 bp) |
| 6 | plot | `R/plot_frameshift.R`, the arithmetic of Francois's `MiSeq_frameshiftstack.R`. Per sample: % edited = `Reads_Edited / Reads_Filtered × 100`, % frameshifted = `Reads_Frameshifted / Reads_Filtered × 100` (frameshifted = the read's indels sum to a length that is not a multiple of 3). Samples with fewer than 30 read pairs (`Reads_Filtered`) are left out of the plot, but kept in the table. One panel per guide, controls first. |

`config_summary.csv` columns used: `Reads` (read pairs assigned to the well by its primers), `PRIMER_DIMER` and
`Low_Score` (reads ampliCan removes as primer dimers / poor alignments), `Reads_Filtered = Reads − PRIMER_DIMER − Low_Score`,
`Reads_Edited`, `Reads_Frameshifted` (after background removal using the controls).

If R stops after ampliCan has saved its events table (`alignments/raw_events.csv`), the run is finished from that file
automatically: with ampliCan's own `continue` option (`new`) or with `R/resume_amplican_1.8.2.R` (`lab`, which has no
such option; it runs the rest of the installed `amplicanPipeline` code unchanged). Both were checked to give results
identical to uninterrupted runs.

## The two ampliCan versions

| | `lab` | `new` |
|---|---|---|
| R | 3.6.3 | 4.5.3 |
| ampliCan | 1.8.2 (Bioconductor 3.10, 2019), git commit `e1a60b3` | 1.36.2 (Bioconductor 3.24), git commit `9156593` |
| other packages | Bioconductor 3.10 set, Matrix 1.2-18, data.table 1.14.0 | Bioconductor 3.22 set, data.table 1.18.6.1 |
| environment | `env/f0ko-amplican-lab.yml` (+ exact `.linux-64.lock`) | `env/f0ko-amplican-new.yml` (+ exact `.linux-64.lock`) |

Bioconda has neither ampliCan version, so `setup_env.sh` installs the nearest bioconda build to get the matching
Bioconductor dependencies and then compiles the exact version from Bioconductor's git at the pinned commit.

What changed in ampliCan between the two (from its source code and changelog):

| | 1.8.2 | 1.36.2 | effect |
|---|---|---|---|
| `primer_mismatch` default | 0 | 2 | a read is assigned to a well if its primers match with up to 2 mismatches → ~15–30 % more reads per well; % values barely change |
| `Low_Score` filter (removes reads with a poor alignment score) | k-means split of the alignment scores, applied whatever its size | CLARA split, seeded; skipped if it would remove > 25 % of a well's reads | at high editing rates the low-scoring reads are mostly the edited ones, so 1.8.2 could remove a third of a well's reads |
| other | | bug fixes in cut-site overlap with `cut_buffer`, control events counted once; `continue` option | |

## Validation against the MiSeq lab computer

Test data: one MiSeq plate, 56 wells (3 guides; per guide 4 control and 15 injected larvae, one control well not
sequenced). The lab computer (macOS, R 3.6.3, ampliCan 1.8.2) ran ampliCan on the **unfiltered** reads with the same
config and settings. This repository was run on the same fastq files and config, and every `config_summary.csv` was
compared with the lab computer's, well by well. 55 of 56 wells have ≥ 30 read pairs; differences below are over those.

| run | wells with identical counts | wells where % edited or % frameshifted differs by > 1 pp | > 5 pp |
|---|---|---|---|
| `lab`, unfiltered | **56 of 56: every column identical** (except the fastq paths) | 0 | 0 |
| `new`, unfiltered | 0 (`Reads` +15 to +29 %, median +23 %; `primer_mismatch`) | 4 (largest: 4.3 pp % frameshifted) | 0 |
| `lab`, filtered | 4 | 11 | 2 (largest: 9.8 pp) |
| `new`, filtered | 0 | 12 | 2 (largest: 9.9 pp) |

pp = percentage points. Median absolute difference to the lab computer per well: `new` unfiltered 0.02 pp (% edited) and
0.10 pp (% frameshifted); `lab` filtered 0.03 and 0.09 pp; `new` filtered 0.05 and 0.22 pp.

- **Unfiltered, `lab`**: identical to the lab computer.
- **`new` vs `lab`**: ~23 % more reads per well, and no `Low_Score` removal in the three wells where 1.8.2 removed 34–38 %
  of reads; per-sample percentages change by < 1 pp in 51 of 55 wells.
- **Filtered vs unfiltered**: the alignment filter changes more than the ampliCan version. Reads with large deletions are
  soft-clipped by the aligner and can fail the < 20 % soft-clip rule: in two wells the filter removed 60 % and 85 % of reads.
- **Mean per guide** (injected samples, ≥ 30 read pairs) agrees within 0.8 pp across all runs:

| | guide 1 (n = 15) % edited / % frameshifted | guide 2 (n = 15) | guide 3 (n = 14) |
|---|---|---|---|
| lab computer | 86.7 / 71.5 | 82.2 / 66.8 | 86.8 / 67.8 |
| `lab`, unfiltered | 86.7 / 71.5 | 82.2 / 66.8 | 86.8 / 67.8 |
| `new`, unfiltered | 86.7 / 71.5 | 82.1 / 66.7 | 86.8 / 67.8 |
| `lab`, filtered | 86.7 / 71.7 | 82.3 / 67.1 | 86.7 / 68.3 |
| `new`, filtered | 86.7 / 71.8 | 82.3 / 67.0 | 86.7 / 68.5 |

## Platforms

- **Linux (x86_64)**: tested on Ubuntu 24.04 (under WSL2). The environments are built from the exact lock files in `env/`.
- **macOS**: not tested. `setup_env.sh` builds the environments from the `.yml` files (same packages, solved fresh).
  In `env/f0ko-amplican-lab.yml` and `env/f0ko-amplican-new.yml`, replace `gxx_linux-64` by `clangxx_osx-64`. On Apple
  silicon (M1 and later) run setup as `CONDA_SUBDIR=osx-64 bash setup_env.sh` (Intel builds via Rosetta), because the
  old bioconda packages (samtools 1.11, R 3.6) do not exist for ARM Macs.
- <a id="windows"></a>**Windows**: through WSL (Windows Subsystem for Linux) only. bwa, samtools and bedtools, which the
  alignment filter uses, have no Windows versions. WSL is part of Windows 10/11 but is off by default: open PowerShell
  **as administrator**, run `wsl --install`, restart, and set a user name when Ubuntu opens. On university-managed PCs this
  usually needs IT. Then run all commands above in the Ubuntu terminal. Tips:
  - Keep the repository and `output_folder` in the Linux home folder (`~/...`): that is much faster than writing to
    Windows drives. Windows files are visible from Ubuntu under `/mnt/c/...`; the Linux home folder is visible from
    Windows Explorer under `\\wsl$\<distribution, e.g. Ubuntu>\home\<user>`.
  - WSL gets half of the computer's RAM. If a run is killed for lack of memory (WSL closes), create
    `C:\Users\<you>\.wslconfig` with the two lines `[wsl2]` and `swap=16GB`, then run `wsl --shutdown` in PowerShell.

## Credits

- Protocol and the alignment/filter scripts: Francois Kroll ([f0knockout](https://github.com/francoiskroll/f0knockout), MIT licence).
  Kroll F. et al. (2021) A simple and effective F0 knockout method for rapid screening of behaviour and other complex phenotypes. *eLife* 10:e59683.
- ampliCan: Labun K. et al. (2019) Accurate analysis of genuine CRISPR editing events with ampliCan. *Genome Research* 29:843–847.
