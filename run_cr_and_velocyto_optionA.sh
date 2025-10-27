#!/usr/bin/env bash
set -euo pipefail

# ===== Safe defaults for tunables (compatible with `set -u`) =====
: "${REPO_ROOT:=$HOME/code/bioinformatics/snRNA_sequencing_data_preparation_scripts}"
: "${DATA_ROOT:=/mnt/eight/bioinformatics/pola_sn_RNA_sequence_datasets/25159-01_20250514_fastq.gz_files}"
: "${BDGP_DIR:=/mnt/eight/bioinformatics/pola_sn_RNA_sequence_datasets/BDGP6.32_inputs}"
: "${FASTQ_DIR:=$DATA_ROOT}"
: "${RMSK_GTF:=$REPO_ROOT/ref/rmsk.gtf}"     # optional RepeatMasker GTF for velocyto
: "${EXCLUDE_GLOBS:=}"                      # e.g. "*_L001_*"
: "${CR_THREADS:=32}"
: "${CR_LOCALMEM:=160}"                      # GB RAM for cellranger count
: "${PIN_CPUS:=}"                            # e.g. "0-31" to pin, or "" to disable
: "${ULIMIT_NOFILE:=1048576}"
: "${TMPDIR:=$REPO_ROOT/.tmp}"

# FASTQ validation toggles
: "${SKIP_VALIDATE:=0}"                      # 1 = skip validator entirely
: "${FASTQ_VALIDATE_MODE:=sample}"           # sample | full
: "${FASTQ_VALIDATE_SAMPLE_READS:=100000}"   # ~100k reads/header check per file in sample mode

# ===== Core tools =====
export PATH="/opt/cellranger-9.0.1:$PATH"
command -v cellranger >/dev/null 2>&1 || { echo "ERROR: cellranger not found at /opt/cellranger-9.0.1" >&2; exit 1; }
command -v velocyto   >/dev/null 2>&1 || { echo "ERROR: velocyto not found (install via conda: velocyto.py + loompy)" >&2; exit 1; }

# ===== Central logging for the wrapper =====
LOG_DIR="$REPO_ROOT/logs"
mkdir -p "$LOG_DIR"
STAMP="$(date +%Y%m%d_%H%M%S)"
LOG_FILE="$LOG_DIR/pipeline_${STAMP}.log"
TRACE_FILE="$LOG_DIR/pipeline_${STAMP}.trace"

# Mirror all stdout/stderr to a log file
exec > >(tee -a "$LOG_FILE") 2>&1
echo "[info $(date '+%F %T')] Logging to $LOG_FILE"

# Optional detailed bash trace: TRACE=1 ./run_cr_and_velocyto_optionA.sh
export PS4='+ $(date "+%F %T") ${BASH_SOURCE}:${LINENO}:${FUNCNAME[0]:-main}() '
if [[ "${TRACE:-0}" == "1" ]]; then
  exec 19> >(tee -a "$TRACE_FILE")
  export BASH_XTRACEFD=19
  set -x
  echo "[info $(date '+%F %T')] Bash trace to $TRACE_FILE (TRACE=1)"
fi

# ===== Helper functions =====
sanitize_id () { echo "$1" | sed -E 's/[^A-Za-z0-9_-]+/_/g'; }

section() {
  echo
  echo "========== $* =========="
  echo "[time $(date '+%F %T')]"
}

timer_start() { SEC_START=$(date +%s); }
timer_end()   { local end; end=$(date +%s); echo "[time] elapsed: $(( end-SEC_START )) s"; }

# NEW: skip-on-fail validator (and quarantine skipped symlinks)
validate_fastqs () {
  local dir="$1"; local bad=0
  local quarantine="$dir/_quarantine_skipped"
  mkdir -p "$quarantine"

  section "FASTQ validation ($dir) mode=$FASTQ_VALIDATE_MODE"
  shopt -s nullglob
  for fq in "$dir"/*.fastq.gz; do
    local base; base="$(basename "$fq")"

    # Skip files matching EXCLUDE_GLOBS outright
    local ex=0
    for pat in $EXCLUDE_GLOBS; do
      [[ -n "$pat" && "$base" == $pat ]] && { ex=1; break; }
    done
    if (( ex==1 )); then
      echo "[skip] excluded pattern: $base"
      continue
    fi

    echo "[check] $base"

    # 1) gzip integrity; if fails → skip and quarantine the symlink (remove from run)
    if command -v pigz >/dev/null 2>&1; then
      if ! pigz -t "$fq" >/dev/null 2>&1; then
        echo "[skip] gzip corrupt: $base (quarantined)"
        # move only the symlink (if it's a real file, leave it but mark as skipped)
        if [[ -L "$fq" ]]; then mv -f "$fq" "$quarantine/"; else echo "[warn] regular file (not symlink), leaving in place"; fi
        continue
      fi
    else
      if ! gzip -t "$fq" >/dev/null 2>&1; then
        echo "[skip] gzip corrupt: $base (quarantined)"
        if [[ -L "$fq" ]]; then mv -f "$fq" "$quarantine/"; else echo "[warn] regular file (not symlink), leaving in place"; fi
        continue
      fi
    fi

    # 2) Structure checks
    if [[ "$FASTQ_VALIDATE_MODE" == "sample" ]]; then
      local nlines=$(( FASTQ_VALIDATE_SAMPLE_READS * 4 ))
      if ! zcat "$fq" 2>/dev/null | head -n "$nlines" | \
           awk 'NR%4==1{if(substr($0,1,1)!="@")exit 1}
                NR%4==3{if(substr($0,1,1)!="+")exit 1}'; then
        echo "[skip] structure bad in first ${FASTQ_VALIDATE_SAMPLE_READS} reads: $base (quarantined)"
        if [[ -L "$fq" ]]; then mv -f "$fq" "$quarantine/"; else echo "[warn] regular file (not symlink), leaving in place"; fi
        continue
      fi
      if ! zcat "$fq" 2>/dev/null | tail -n 40000 | \
           awk 'NR%4==1{if(substr($0,1,1)!="@")exit 1}
                NR%4==3{if(substr($0,1,1)!="+")exit 1}'; then
        echo "[skip] structure bad near EOF: $base (quarantined)"
        if [[ -L "$fq" ]]; then mv -f "$fq" "$quarantine/"; else echo "[warn] regular file (not symlink), leaving in place"; fi
        continue
      fi
      echo "[ok] sampled structure"
    else
      # FULL mode (slow)
      if ! zcat "$fq" 2>/dev/null | \
           awk 'NR%4==1{if(substr($0,1,1)!="@")exit 1}
                NR%4==3{if(substr($0,1,1)!="+")exit 1}'; then
        echo "[skip] full-structure bad: $base (quarantined)"
        if [[ -L "$fq" ]]; then mv -f "$fq" "$quarantine/"; else echo "[warn] regular file (not symlink), leaving in place"; fi
        continue
      fi
      echo "[ok] full integrity + structure"
    fi
  done

  # NOTE: we no longer fail the run when we encounter bad files—we skip/quarantine them.
  echo "[ok] FASTQ validation complete (bad files skipped & quarantined in $(realpath -m "$quarantine"))"
}

clean_nested_dirs () {
  local dir="$1"
  shopt -s dotglob
  for entry in "$dir"/*; do
    [[ -e "$entry" ]] || continue
    if [[ -d "$entry" && ! -L "$entry" ]]; then
      echo "[warn] Removing unexpected directory under data/: $entry"
      rm -rf -- "$entry"
    elif [[ -L "$entry" && -d "$entry" ]]; then
      echo "[warn] Removing nested directory symlink under data/: $entry"
      rm -f -- "$entry"
    fi
  done
}

on_error() {
  local ec=$?
  echo
  echo "[fail $(date '+%F %T')] Script aborted with exit code $ec"
  echo "[hint] Check: $LOG_FILE"
  exit $ec
}
trap on_error ERR

# ===== Reference / layout =====
REF_NAME="$(sanitize_id 'BDGP6.32')"  # standard reference name (mkref has no intron flag)
FA_COMBINED="${BDGP_DIR}/Drosophila_melanogaster.BDGP6.32.dna.primary_assembly.fa"
GTF_BDGP="${BDGP_DIR}/Drosophila_melanogaster.BDGP6.32.109.chr.gtf"

REPO_REF_DIR="$REPO_ROOT/ref"
REPO_DATA_DIR="$REPO_ROOT/data"
REF_DIR="$REPO_REF_DIR/$REF_NAME"
CR_OUT_BASE="${CR_OUT_BASE:-$REPO_ROOT/cellranger_runs}"
REPO_WORK_CR="$REPO_ROOT/work/cr"
REPO_VELO_DIR="$REPO_WORK_CR/velocyto"
LOOM_MANIFEST="$REPO_VELO_DIR/loom_manifest.txt"

# ===== Prechecks =====
section "Prechecks and setup"
mkdir -p "$REPO_REF_DIR" "$REPO_DATA_DIR" "$CR_OUT_BASE" "$REPO_WORK_CR" "$REPO_VELO_DIR" "$TMPDIR"
[[ -s "$FA_COMBINED" ]] || { echo "ERROR: FASTA not found: $FA_COMBINED" >&2; exit 1; }
[[ -s "$GTF_BDGP"   ]] || { echo "ERROR: GTF not found:   $GTF_BDGP"   >&2; exit 1; }
ulimit -n "$ULIMIT_NOFILE" || true
export TMPDIR
echo "[ok] TMPDIR=$TMPDIR  CORES=$CR_THREADS  MEM_GB=$CR_LOCALMEM  PIN=$PIN_CPUS"
echo "[ok] FASTQ_VALIDATE_MODE=$FASTQ_VALIDATE_MODE  SAMPLE_READS=$FASTQ_VALIDATE_SAMPLE_READS  SKIP_VALIDATE=$SKIP_VALIDATE"

# ===== 1) Link reference files =====
section "Link reference"
ln -sfn "$FA_COMBINED" "$REPO_REF_DIR/genome.fa"
ln -sfn "$GTF_BDGP"   "$REPO_REF_DIR/genes.gtf"
echo "[ok] ref/genome.fa -> $FA_COMBINED"
echo "[ok] ref/genes.gtf -> $GTF_BDGP"

# Purge any previously linked FASTQ symlinks to avoid stale/excluded files persisting
section "Purge old FASTQ symlinks"
find "$REPO_DATA_DIR" -maxdepth 1 -type l -name '*.fastq.gz' -print -delete || true

# ===== 2) Link FASTQs with exclusion filter =====
section "Link FASTQs (source=$FASTQ_DIR  exclude='$EXCLUDE_GLOBS')"
shopt -s nullglob
all_fqs=( "$FASTQ_DIR"/*_R[12]_*.fastq.gz )
filtered_fqs=()
for fq in "${all_fqs[@]}"; do
  base="$(basename "$fq")"; skip=0
  for pat in $EXCLUDE_GLOBS; do
    [[ -n "$pat" && "$base" == $pat ]] && { skip=1; break; }
  done
  (( skip==0 )) && filtered_fqs+=( "$fq" )
done
(( ${#filtered_fqs[@]} > 0 )) || { echo "ERROR: no FASTQs found after applying EXCLUDE_GLOBS='$EXCLUDE_GLOBS'"; exit 1; }

for fq in "${filtered_fqs[@]}"; do ln -sfn "$fq" "$REPO_DATA_DIR/"; done
echo "[ok] Linked ${#filtered_fqs[@]} FASTQs into $REPO_DATA_DIR"
[[ -n "$EXCLUDE_GLOBS" ]] && echo "[info] EXCLUDE_GLOBS active: $EXCLUDE_GLOBS"

# Extra safety: remove any files that still match EXCLUDE_GLOBS (in case they pre-existed)
for pat in $EXCLUDE_GLOBS; do
  [[ -z "$pat" ]] && continue
  matches=( "$REPO_DATA_DIR"/$pat )
  if compgen -G "${matches[0]}" >/dev/null; then
    echo "[warn] Removing excluded files still present: $pat"
    find "$REPO_DATA_DIR" -maxdepth 1 -type l -name "$(basename "$pat")" -print -delete || true
  fi
done

# Quarantine any *regular files* that match EXCLUDE_GLOBS (we only want symlinks here)
for pat in $EXCLUDE_GLOBS; do
  [[ -z "$pat" ]] && continue
  while IFS= read -r -d '' real; do
    echo "[warn] Quarantining real excluded FASTQ: $(basename "$real")"
    mkdir -p "$REPO_DATA_DIR/_quarantine"
    mv "$real" "$REPO_DATA_DIR/_quarantine/"
  done < <(find "$REPO_DATA_DIR" -maxdepth 1 -type f -name "$(basename "$pat")" -print0)
done

# Also remove any nested dir symlinks/dirs that could leak excluded files
clean_nested_dirs "$REPO_DATA_DIR"

# Validate FASTQs (skippable, and now skip-on-fail)
if [[ "$SKIP_VALIDATE" -eq 1 ]]; then
  echo "[info] SKIP_VALIDATE=1 — skipping FASTQ validation"
else
  validate_fastqs "$REPO_DATA_DIR"
fi

# ===== 3) Build reference (mkref; no include-introns here) =====
if [[ ! -d "$REF_DIR" ]]; then
  section "Build reference ($REF_NAME)"
  timer_start
  (
    cd "$REPO_REF_DIR"
    if [[ -n "$PIN_CPUS" ]]; then
      taskset -c "$PIN_CPUS" cellranger mkref \
        --genome="$REF_NAME" \
        --fasta="$REPO_REF_DIR/genome.fa" \
        --genes="$REPO_REF_DIR/genes.gtf" \
        --nthreads="$CR_THREADS"
    else
      cellranger mkref \
        --genome="$REF_NAME" \
        --fasta="$REPO_REF_DIR/genome.fa" \
        --genes="$REPO_REF_DIR/genes.gtf" \
        --nthreads="$CR_THREADS"
    fi
  )
  timer_end
else
  echo "[*] Using existing reference: $REF_DIR"
fi

# ===== 4) Detect sample prefixes from linked FASTQs =====
section "Detect samples"
mapfile -t SAMPLES < <(basename -a "$REPO_DATA_DIR"/*_R1_*.fastq.gz | awk -F'_' '{print $1}' | sort -u)
(( ${#SAMPLES[@]} > 0 )) || { echo "ERROR: Could not infer sample prefixes in $REPO_DATA_DIR" >&2; exit 1; }
printf '  - %s\n' "${SAMPLES[@]}"

# ===== 5) Per-sample: cellranger count + velocyto =====
: > "$LOOM_MANIFEST"
for SAMPLE_PREFIX in "${SAMPLES[@]}"; do
  SAFE_SAMPLE="$(sanitize_id "$SAMPLE_PREFIX")"
  CR_ID="${SAFE_SAMPLE}_snrna"
  RUN_DIR="$CR_OUT_BASE/$CR_ID"

  section "cellranger count  [sample=$SAMPLE_PREFIX  id=$CR_ID]"
  timer_start
  if [[ ! -d "$RUN_DIR/outs" ]]; then
    (
      cd "$CR_OUT_BASE"
      if [[ -n "$PIN_CPUS" ]]; then
        taskset -c "$PIN_CPUS" cellranger count \
          --id="$CR_ID" \
          --create-bam=true \
          --transcriptome="$REF_DIR" \
          --fastqs="$REPO_DATA_DIR" \
          --sample="$SAMPLE_PREFIX" \
          --include-introns=true \
          --localcores="$CR_THREADS" \
          --localmem="$CR_LOCALMEM"
      else
        cellranger count \
          --id="$CR_ID" \
          --create-bam=true \
          --transcriptome="$REF_DIR" \
          --fastqs="$REPO_DATA_DIR" \
          --sample="$SAMPLE_PREFIX" \
          --include-introns=true \
          --localcores="$CR_THREADS" \
          --localmem="$CR_LOCALMEM"
      fi
    )
  else
    echo "[*] Found existing outs/: $RUN_DIR/outs (skipping count)"
  fi
  echo "[info] Cell Ranger main log: $RUN_DIR/_log"
  timer_end

  # Verify outputs for velocyto
  for p in "$RUN_DIR/outs/raw_feature_bc_matrix" \
           "$RUN_DIR/outs/filtered_feature_bc_matrix" \
           "$RUN_DIR/outs/possorted_genome_bam.bam"; do
    [[ -e "$p" ]] || { echo "ERROR: Missing expected output for $CR_ID: $p" >&2; exit 2; }
  done

  # ----- velocyto run10x -----
  section "velocyto run10x  [sample=$SAMPLE_PREFIX]"
  timer_start
  SAMPLE_OUTS_LINK="$REPO_WORK_CR/outs-$SAFE_SAMPLE"
  ln -sfn "$RUN_DIR/outs" "$SAMPLE_OUTS_LINK"

  if [[ -s "$RMSK_GTF" ]]; then
    VELO_MASK_ARG=(-m "$RMSK_GTF")
  else
    VELO_MASK_ARG=()
    echo "[warn] No RepeatMasker GTF at $RMSK_GTF — proceeding without -m"
  fi

  VLOG="$LOG_DIR/velocyto_${SAFE_SAMPLE}.log"
  (
    cd "$REPO_WORK_CR"
    if [[ -n "$PIN_CPUS" ]]; then
      taskset -c "$PIN_CPUS" velocyto run10x "${VELO_MASK_ARG[@]}" "$SAMPLE_OUTS_LINK" "$REPO_REF_DIR/genes.gtf"
    else
      velocyto run10x "${VELO_MASK_ARG[@]}" "$SAMPLE_OUTS_LINK" "$REPO_REF_DIR/genes.gtf"
    fi
  ) |& tee -a "$VLOG"
  echo "[info] velocyto log: $VLOG"
  timer_end

  # Capture loom path
  LOOM_PATH="$(ls -1 "$REPO_VELO_DIR"/*"${SAFE_SAMPLE}"*.loom 2>/dev/null | head -n1 || true)"
  if [[ -z "$LOOM_PATH" ]]; then
    LOOM_PATH="$(ls -1 "$REPO_VELO_DIR"/*.loom 2>/dev/null | tail -n1 || true)"
  fi
  [[ -n "$LOOM_PATH" ]] || { echo "ERROR: velocyto did not produce a .loom for $SAFE_SAMPLE" >&2; exit 3; }

  echo "$LOOM_PATH" >> "$LOOM_MANIFEST"
  echo "[ok] Loom for $SAFE_SAMPLE: $LOOM_PATH"
done

# ===== 6) Optional: merge looms → one h5ad (if merger script present) =====
section "Merge looms → h5ad (optional)"
MERGER="$REPO_ROOT/merge_loom_to_h5ad.py"
MERGED_OUT="$REPO_VELO_DIR/merged_velocity.h5ad"
if [[ -s "$LOOM_MANIFEST" && -f "$MERGER" ]]; then
  timer_start
  if python "$MERGER" --manifest "$LOOM_MANIFEST" --out "$MERGED_OUT" --min_cells 3; then
    echo "[ok] merged h5ad: $MERGED_OUT"
  else
    echo "[warn] merge failed — ensure scVelo env is active and merger script exists"
  fi
  timer_end
else
  echo "[info] Skipping merge: missing manifest or merger script."
fi

echo
echo "========================================"
echo "ALL DONE"
echo "Reference dir:  $REF_DIR"
echo "CR runs:        $CR_OUT_BASE"
echo "Velocyto looms: $REPO_VELO_DIR"
echo "Manifest:       $LOOM_MANIFEST"
echo "Merged h5ad:    $MERGED_OUT (if created)"
echo "Pipeline log:   $LOG_FILE"
[[ "${TRACE:-0}" == "1" ]] && echo "Trace log:      $TRACE_FILE"
echo "========================================"
