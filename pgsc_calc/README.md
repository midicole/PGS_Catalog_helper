# Chromosome-level polygenic scoring with Slurm

[`calculate_by_chromosome.slurm`](./calculate_by_chromosome.slurm) runs one Slurm array task per chromosome. Each task reads the Mediaflux file paths, downloads the PLINK binary fileset to project storage, creates a pgsc_calc samplesheet, and calculates chromosome-level polygenic scores.
