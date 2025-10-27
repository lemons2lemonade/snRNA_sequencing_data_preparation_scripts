# 📂 ref/

Reference genomes and gene annotations used by the pipeline.

This folder is rebuilt automatically when running
`run_cr_and_velocyto_optionA.sh` (via `cellranger mkref`).

**Do not commit** large `.fa`, `.gtf`, or `reference/` subdirectories.

Typical generated contents:
- `genome.fa` – symlink to your Drosophila BDGP6.32 FASTA
- `genes.gtf` – symlink to annotation (e.g., BDGP6.32.109.chr.gtf)
- `BDGP6.32/` – Cell Ranger–formatted reference folder
- `rmsk.gtf` – optional RepeatMasker file for velocyto
- `README.md` – this explanatory file
