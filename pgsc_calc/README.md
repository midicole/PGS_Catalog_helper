# Chromosome-level polygenic scoring with Slurm

[`calculate_by_chromosome.slurm`](./calculate_by_chromosome.slurm) conducts PRS calculation by chromosome using pgsc_calc. Each task reads the Mediaflux file paths, downloads the PLINK binary fileset to project storage, creates a pgsc_calc samplesheet, and calculates chromosome-level polygenic scores.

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
It is recommended to set working directory under data directory ("/data/gpfs/projects/your_project")
