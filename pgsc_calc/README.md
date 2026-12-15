# Chromosome-level polygenic scoring with Slurm

[`calculate_by_chromosome.slurm`](./calculate_by_chromosome.slurm) conducts PRS calculation by chromosome using pgsc_calc. Each task reads the Mediaflux file paths, downloads the PLINK binary fileset to project storage, creates a pgsc_calc samplesheet, and calculates chromosome-level polygenic scores.

## Preparation before submitting this slurm
1. Create `chromosome_manifest.csv` in the directory where you will run `sbatch`. The manifest lists the chromosome number, Mediaflux path, and file type for each input file. The script currently supports PLINK binary files (`.fam`, `.bim`, and `.bed`).

   | chromosome | mediaflux_path | file_type |
   | --- | --- | --- |
   | 1 | `/example/path/ukb_imp_chr01_v3.fam` | `.fam` |
   | 1 | `/example/path/ukb_imp_chr01_v3.bim` | `.bim` |
   | 1 | `/example/path/ukb_imp_chr01_v3.bed` | `.bed` |

3. 
