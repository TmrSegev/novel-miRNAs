# novel-miRNAs — agent notes

## How this repo is operated

- **Edit locally** on the laptop, **push to git**, then **pull on the cluster**.
- **Auto-commit + push:** After each meaningful change in this repo, commit and `git push` to `origin` without asking. Do not wait for an explicit “commit/push” request. Still never force-push, amend others’ commits, or rewrite history unless explicitly asked.
- Cluster path for scripts: `/groups/vaksler_group/Isana_Tzah/novel-miRNAs`
- Data and job submission live on the cluster; coding agents do not run the pipeline there.
- **Default pipeline doc:** `docs/pipeline_v5.md` (not v4). Every command there must be **copy-paste ready** for a human SSH session (exported vars + absolute `$REPO/...` invocations). Do not assume an agent will execute those phases.

## Job wrappers (`cluster_sbatch/`)

- Slurm wrappers live in-repo under `cluster_sbatch/` (source of truth):
  - `{Species}/` — old-genome bash/`Bash` (symlinked from `$BASH_DIR`)
  - `{Species}_newGenome/` — new-genome bash: **per-file** `*.sbatch` links under `$BASH_DIR` (Hofstenia also keeps mapper run dirs there). Never a whole-dir symlink into git — Slurm cwd follows it and `../genome` misses Charles_seq.
  - `scripts/{Species}/` and `scripts/{Species}_newGenome/` — filter `*.sbatch` (per-file links under `$SPECIES_DIR/scripts/`)
  - `mirdeep_test/{Species|Species_newGenome}/{lib}/` — per-library `mirdeep_test.sbatch`
  - `RNAcentral/` — BLAST (incl. `blast_*_newgenome_queries.sbatch`) + `miRNAs/{Species|Species_newGenome}/intersections.sbatch`
- On the cluster, Charles_seq / RNAcentral sbatch paths are **symlinks** into this tree; edit in git, then `git pull`. After adding new-genome wrappers, run `cluster_sbatch/symlink_newgenome_on_cluster.sh` once. Do not hand-edit the symlink targets as separate copies.
- **Hofstenia is the canonical shared pattern** (per-library discovery, featureCounts naming like `miRNA_miRdeep_*`). Nematodes follow it unless species-specific (path casing, nested sRNAbench out, BLAST, miRBase). sRNAbench is `sRNAbench_{lib}.sbatch` on all species; sequential nematode `srnabench.LEGACY.sbatch` is unused.
- Phase 1 wrapper names are the same on old and new tracks (`cutadapt.sbatch`, `bowtie_index.sbatch`, `makeseqobj.sbatch`, `star_genome_indexing.sbatch`). `nm Species new_genome` only switches `$TRACK`, genome FASTA, and output roots. Nematode new-genome cutadapt reuses the old-track Fastq/TrimmedFastq (same reads). Hofstenia has no cutadapt (reads already filtered).

## Pipeline run / overwrite notes

- Use `$TRACK` (`{Species}` vs `{Species}_newGenome`) so RNA-mi / Ziv / BLAST query paths stay separated. See overwrite + Verify sections in `docs/pipeline_v5.md`.
- Cluster env loader (source, do not execute): `env/load_pipeline_env.sh` — or `env/moba_aliases.sh` → `nm Macrosperma`. Libraries come from `pipeline_config.py`.
- **Hofstenia_newGenome** already has prior outputs (multiple `result_*.csv` dates per library; filter must use the newest mtime). Nematode `_newGenome`: Macrosperma and Elegans Phase 2 done; Sulstoni miRDeep needs the whitespace-stripped FASTA (`$GENOME_FA_NO_WS`).
- Phase 12 (`oscar_phase12.py` → `$RNA_MI_DIR/final_candidates_v2_<species>.xlsx`, e.g. `final_candidates_v2_elegans.xlsx`) is nematode **`_newGenome` only** (needs genome annotation GFF); skip old genomes and Hofstenia. Oscar primary filters 0–7 define sheet `Filtered`; sheet `(A) Unfiltered` is for Oscar scoring. Phase 13–14 are not yet wired to v2 `Filtered`. Nematode featureCounts `--fraction` is an **extra** sbatch step (`*_fraction.sbatch`); do not overwrite sep/flanked counts.
- Snapshot existing tracks before re-running in-place phases (esp. old genomes and Hofstenia_newGenome).
- Phase 11 fold scratch (`settings.ini`, `ct.txt`, `ct_file.ct`) is a per-run temp directory, deleted when `Ziv_feature_SOS.py` exits. The workbook is still `$BASE/Ziv_Features/all_remaining_after_ziv_${TRACK}.xlsx`. Tracks may fold at the same time.
