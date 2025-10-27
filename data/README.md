# 📂 data/

This directory is intentionally **not version-controlled** (see `.gitignore`).

It holds symlinks to raw and filtered sequencing reads (`*.fastq.gz`) used by
the pipeline. All FASTQs originate from `/mnt/eight/bioinformatics/...` and are
linked here automatically by `run_cr_and_velocyto_optionA.sh`.

**Do not copy or commit** FASTQ files into this repository — they are very large
and environment-specific.

Typical contents created by the pipeline:
- `*_R1_*.fastq.gz`, `*_R2_*.fastq.gz` – symlinks to source reads  
- `_quarantine_skipped/` – corrupt or excluded files quarantined automatically  
- `_quarantine/` – real files that matched `EXCLUDE_GLOBS`  
- `README.md` – this explanatory file
