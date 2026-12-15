#!/bin/bash

# Template for calculating polygenic scores by chromosome using pgsc_calc.
# 1. Load software modules
# 2. Download genotype files to a temporary directory
# 3. Run pgsc_calc
# 4. Remove temporary genotype files

# Slurm job settings
## Set the wall time limit (D-HH:MM:SS).
#SBATCH --time=1-16:00:00

## Replace this with your email address.
#SBATCH --mail-user=your_email@example.com
#SBATCH --mail-type=ALL

## Request compute resources
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=100G

## Choose a name for the Slurm log file.
#SBATCH --output=try_run_%A_%a.out

# Load required software modules
module load Anaconda3/2024.02-1
module load Apptainer/1.2.3
module load Nextflow
module load unimelb-mf-clients

chrom="${SLURM_ARRAY_TASK_ID:?Submit this script with sbatch --array}"
printf -v chrom_padded '%02d' "$chrom"

## Added: timestamped progress messages
log() {
    printf '[%s] [chr%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$chrom_padded" "$*"
}

# Submit from the directory that contains chromosome_manifest.csv.
manifest="$SLURM_SUBMIT_DIR/chromosome_manifest.csv"

# Replace these paths with your own.
staging_root="/data/gpfs/projects/punim2401/try_run/temp_data"
mediaflux_config="/home/mud1/mflux.cfg"
nextflow_config="/home/mud1/plink/pgsc_calc/my_custom.config" 

# Select exactly one .fam, .bim, and .bed path for this chromosome.
log "Starting input preparation. Reading $manifest"

if ! paths=$(awk -F, -v chr="$chrom" '
    NR > 1 && $1 == chr {
        sub(/\r$/, "", $3)
        if ($2 != "" && $3 ~ /^\.(fam|bim|bed)$/) {
            path[$3] = $2
            count[$3]++
        }
    }
    END {
        if (count[".fam"] != 1 || count[".bim"] != 1 || count[".bed"] != 1)
            exit 1
        print path[".fam"]
        print path[".bim"]
        print path[".bed"]
    }
' "$manifest"); then
    printf 'Expected one .fam, one .bim, and one .bed for chromosome %s in %s\n' \
        "$chrom" "$manifest" >&2
    exit 1
fi

mediaflux_paths=()
while IFS= read -r path; do
    mediaflux_paths+=("$path")
done <<< "$paths"

first_name="${mediaflux_paths[0]##*/}"
file_prefix="${first_name%.*}"
# Check that all three files share the same prefix.
for path in "${mediaflux_paths[@]}"; do
    filename="${path##*/}"
    if [[ "${filename%.*}" != "$file_prefix" ]]; then
        echo "The three PLINK filenames do not share a common prefix." >&2
        exit 1
    fi
done

## 2. Download the PLINK files and automatically create a pgsc_calc samplesheet 
# Some chromosome files approach 900 GB. So we have to calculate PRSs by chromosomes
mkdir -p -- "$staging_root" || exit 1
staging_dir=$(mktemp -d "$staging_root/chr${chrom_padded}.${SLURM_JOB_ID}.XXXXXX") || exit 1
cd "$staging_dir" || exit 1

log "Starting Mediaflux download for $file_prefix into $staging_dir"

unimelb-mf-download \
    --mf.config "$mediaflux_config" \
    --nb-workers 4 \
    --out . \
    "${mediaflux_paths[@]}" || exit 1

for extension in fam bim bed; do
    if [[ ! -s "$file_prefix.$extension" ]]; then
        printf 'Missing or empty genotype file: %s\n' "$file_prefix.$extension" >&2
        exit 1
    fi
done

sampleset_name="UKB"  # Change this to your dataset name, e.g. iCOGS
samplesheet="$staging_dir/inputs_chr${chrom_padded}.csv"
printf 'sampleset,path_prefix,chrom,format\n%s,%s,%s,bfile\n' \
    "$sampleset_name" "$staging_dir/$file_prefix" "$chrom" \
    > "$samplesheet" || exit 1

## 3. Run pgsc_calc

# Keep the published results outside the temporary genotype directory.
results_dir="/data/gpfs/projects/punim2401/try_run/chr${chrom_padded}_${SLURM_JOB_ID}"
mkdir -p -- "$results_dir" || exit 1

# Use a low overlap threshold for single-chromosome scoring.
# Check the variant matching report before combining chromosome scores.
log "Starting PRS calculation with pgsc_calc v2.2.0"
log "Results directory: $results_dir"

if nextflow -c "$nextflow_config" run pgscatalog/pgsc_calc \
    -r v2.2.0 \
    -profile singularity \
    --input "$samplesheet" \
    --target_build GRCh37 \
    --min_overlap 0.0001 \
    --outdir "$results_dir" \
    --pgs_id PGS000004
then
    log "Nextflow completed successfully"
    ## 4. Remove temporary genotype files after successful scoring
    rm -- "$staging_dir/$file_prefix.fam" \
        "$staging_dir/$file_prefix.bim" \
        "$staging_dir/$file_prefix.bed" \
        "$samplesheet" || exit 1
else
    status=$?
    printf 'pgsc_calc failed. Temporary files were kept in %s\n' \
        "$staging_dir" >&2
    exit "$status"
fi