# Chromosome-level polygenic scoring with Slurm

[`calculate_by_chromosome.slurm`](./calculate_by_chromosome.slurm) conducts PRS calculation by chromosome using pgsc_calc. Each task reads the Mediaflux file paths, downloads the PLINK binary fileset to project storage, creates a pgsc_calc samplesheet, and calculates chromosome-level polygenic scores.

Project storage is typically limited to around 1 TB, even after a quota increase, so staging all chromosomes at once is impractical. The workflow downloads the genotype files for one chromosome, runs pgsc_calc, and deletes the temporary genotype files after successful scoring to free up space for the next chromosome.

If anyone manages to get a 10 TB quota, don’t forget to share your secret with the team!
## Preparation before submitting this slurm
1. Create `chromosome_manifest.csv` in the directory where you will run `sbatch`. The manifest lists the chromosome number, Mediaflux path, and file type for each input file. The script currently supports PLINK binary files (`.fam`, `.bim`, and `.bed`).

   | chromosome | mediaflux_path | file_type |
   | --- | --- | --- |
   | 1 | `/example/path/ukb_imp_chr01_v3.fam` | `.fam` |
   | 1 | `/example/path/ukb_imp_chr01_v3.bim` | `.bim` |
   | 1 | `/example/path/ukb_imp_chr01_v3.bed` | `.bed` |

Each chromosome must have exactly one entry of each type. The rows can appear in any order. Replace the example paths with the actual Mediaflux paths. Use integer chromosome numbers and fields without embedded commas.
2. Check the module names, email address, `mediaflux_config`, `nextflow_config`, `staging_root`, and `results_dir` in the script. The example uses the Singularity profile with Apptainer and pins pgsc_calc to `v2.2.0`.
3. Confirm that `--target_build GRCh37` matches the genotype files. Set `sampleset_name` and `--pgs_id` for your analysis. The script currently uses `UKB` and `PGS000004`.

# Submit and monitor
It is recommended to set working directory under data directory ("/data/gpfs/projects/your_project").

## Test one chromosome first 
sbatch --array=22 calculate_prs_with_progress.slurm

## After the test succeeds, submit the other autosomes
sbatch --array=1-21%1 calculate_prs_with_progress.slurm

Use `--array=1-22%1` for a fresh run of all autosomes. `%1` limits the array to one active task at a time. Check project storage before increasing concurrency.
The log file (.out) records input preparation, download, samplesheet creation, scoring, and cleanup. 

## Results and temporary files

- **Results:** Each task writes to the directory passed to `--outdir`.
- **Staging:** Each task creates its own directory under `staging_root`. After successful scoring, the script removes the three staged genotype files and the temporary samplesheet. A failed run retains the files for troubleshooting. Nextflow's work files can still use disk space after cleanup.
- **Score interpretation:** Each run produces a chromosome-level contribution. Check the variant-matching report for each PGS before combining results. When combining chromosome scores, use raw weighted sums aligned by sample and PGS ID. 
