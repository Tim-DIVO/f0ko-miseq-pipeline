#!/usr/bin/env bash
# setup_env.sh: one-time install of everything run_pipeline.sh needs (Linux, macOS, or Windows via WSL).
# Tested on Ubuntu 24.04 under WSL2 (Windows 11), x86_64. Should work on any Linux x86_64.
# macOS: not tested. The .yml files are used instead of the linux-64 lock files (same packages, solved fresh);
# on Apple-silicon Macs run it as  CONDA_SUBDIR=osx-64 bash setup_env.sh  (Rosetta), because the old
# bioconda builds (samtools 1.11, R 3.6) do not exist for osx-arm64. The C++ compiler package in the two
# ampliCan .yml files is Linux-only; on macOS swap gxx_linux-64 for clangxx_osx-64.
#
#   1. micromamba (single-binary conda) -> ~/.local/bin/micromamba, envs in ~/micromamba (override with MM / MAMBA_ROOT_PREFIX)
#   2. conda env f0ko-align          bwa 0.7.17, samtools 1.11, bedtools 2.30.0, picard, jvarkit, java
#      conda env f0ko-amplican-new   R 4.5.3 + ampliCan 1.36.2 (current Bioconductor release)
#      conda env f0ko-amplican-lab   R 3.6.3 + ampliCan 1.8.2  (reproduces the MiSeq lab computer exactly)
#      On Linux x86_64 they are built from env/*.linux-64.lock: exact package builds with md5 checksums.
#      Bioconda does not have either ampliCan version, so each env installs the nearest bioconda build
#      (for its Bioconductor dependencies) and then compiles the wanted ampliCan from Bioconductor's own git,
#      at a pinned commit (step 3).
#   4. Francois Kroll's scripts: github.com/francoiskroll/f0knockout, folder MiSeq/ only, pinned commit,
#      checked out with LF line endings (Windows git would otherwise turn them into CRLF and bash breaks).
set -euo pipefail

PIPE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/micromamba}"
MM="${MM:-$HOME/.local/bin/micromamba}"
FK_REPO=https://github.com/francoiskroll/f0knockout.git
FK_COMMIT=670ee926f4022c02f8473ef3d7f572fcb996c837   # 2022-04-15, latest commit of f0knockout
AMPLICAN_GIT=https://git.bioconductor.org/packages/amplican
declare_amplican() {  # env name -> "version commit"
  case "$1" in
    f0ko-amplican-new) echo "1.36.2 9156593390b8148bfb495b16cc6505aa9c31d8aa" ;;   # branch RELEASE_3_24
    f0ko-amplican-lab) echo "1.8.2 e1a60b34a41290694a6a9ee36aca8e09133386a1" ;;    # branch RELEASE_3_10, 2019-12-10
  esac
}

# ---- 1. micromamba ----
if [ ! -x "$MM" ]; then
  case "$(uname -s)-$(uname -m)" in
    Linux-x86_64)  plat=linux-64 ;;
    Darwin-arm64)  plat=osx-arm64 ;;
    Darwin-x86_64) plat=osx-64 ;;
    *) echo "unsupported platform $(uname -s)-$(uname -m)"; exit 1 ;;
  esac
  mkdir -p "$(dirname "$MM")"
  tmp="$(mktemp -d)"
  curl -Ls "https://micro.mamba.pm/api/micromamba/$plat/latest" | tar -xj -C "$tmp" bin/micromamba
  mv "$tmp/bin/micromamba" "$MM"
fi
echo "micromamba $("$MM" --version)"

# ---- 2. conda envs ----
for env in f0ko-align f0ko-amplican-new f0ko-amplican-lab; do
  if [ -d "$MAMBA_ROOT_PREFIX/envs/$env" ]; then
    echo "env $env exists, skipping (remove $MAMBA_ROOT_PREFIX/envs/$env yourself to rebuild)"
    continue
  fi
  lock="$PIPE/env/$env.linux-64.lock"
  if [ "$(uname -s)-$(uname -m)" = "Linux-x86_64" ] && [ -f "$lock" ]; then
    echo "creating $env from exact lock file $lock"
    "$MM" create -y -n "$env" -f "$lock"
  else
    echo "creating $env from $PIPE/env/$env.yml (not an exact lock: versions may differ slightly)"
    "$MM" create -y -f "$PIPE/env/$env.yml"
  fi
done

# ---- 3. ampliCan from Bioconductor git, pinned commits ----
for env in f0ko-amplican-new f0ko-amplican-lab; do
  read -r ver commit <<< "$(declare_amplican "$env")"
  R="$MAMBA_ROOT_PREFIX/envs/$env/bin/Rscript"
  if [ "$("$R" -e 'cat(as.character(packageVersion("amplican")))')" = "$ver" ]; then echo "$env: ampliCan $ver installed"; continue; fi
  src="$MAMBA_ROOT_PREFIX/src/amplican_$ver"
  [ -d "$src/.git" ] || git clone -q "$AMPLICAN_GIT" "$src"
  git -C "$src" checkout -q "$commit"
  grep -q "^Version: $ver$" "$src/DESCRIPTION" || { echo "ERROR: commit $commit is not ampliCan $ver"; exit 1; }
  PATH="$MAMBA_ROOT_PREFIX/envs/$env/bin:$PATH" R CMD INSTALL --no-lock "$src"
  [ "$("$R" -e 'cat(as.character(packageVersion("amplican")))')" = "$ver" ] || { echo "ERROR: ampliCan $ver not installed in $env"; exit 1; }
  echo "$env: $("$R" -e 'cat(R.version.string, "/ ampliCan", as.character(packageVersion("amplican")))')"
done

# ---- 4. Francois's scripts (pinned, LF line endings) ----
FK="$PIPE/f0knockout"
if [ ! -d "$FK/.git" ]; then
  git -c core.autocrlf=false clone --filter=blob:none --no-checkout "$FK_REPO" "$FK"
fi
git -C "$FK" config core.autocrlf false
git -C "$FK" config core.eol lf
git -C "$FK" sparse-checkout set MiSeq
git -C "$FK" checkout -q "$FK_COMMIT"
for f in MiSeq/alignFilterBackSingle.command MiSeq/prepareFastaRef.command; do
  [ "$(git -C "$FK" hash-object --no-filters "$f")" = "$(git -C "$FK" rev-parse "$FK_COMMIT:$f")" ] \
    || { echo "ERROR: $f differs from upstream commit $FK_COMMIT"; exit 1; }
done
echo "f0knockout scripts at $FK_COMMIT, byte-identical to upstream"

echo "setup done"
