# Long-read bacterial genome assembly

Nextflow workflow for long-read bacterial genome assembly with Hybracter, plus sequence statistics, genome quality assessment, Mash screening and MLST. The workflow is being prepared for reproducible execution with Singularity/Apptainer containers and SLURM.

**Status: scaffold in progress.** Container versions and immutable image digests have been selected. The workflow, database setup instructions and SLURM run have not yet been completed or tested. Do not use this repository for production analyses yet.

## Planned tools

`containers.tsv` records the selected tool releases, image references and digests. Hybracter 0.14.1 is the maintained upstream HPC image; the other tools use versioned Biocontainers images. The Hybracter image includes its workflow environments and database. CheckM2 and Mash reference databases will be stored outside the repository and supplied through `CHECKM2_DB` and `MASH_DB`.

The previous FASTCAT step was used only to concatenate FASTQ files; the workflow will replace that step with a validated streaming concatenation and gzip, while SeqKit provides the read statistics. This avoids depending on a separate FASTCAT container.

## Requirements

- Linux, Java 17+, Nextflow, SingularityCE or Apptainer; SLURM for the cluster profile.
- Internet access to obtain the pinned images and the database snapshots.
- Writable storage for image cache, database files and the Nextflow work directory. Work and database paths must be accessible from compute nodes.

## Get the project and images

```bash
git clone https://github.com/kayanac/bacterial_genome_assembly.git
cd bacterial_genome_assembly
mkdir -p images
```

The workflow will use pinned registry images by default. Pull them in advance if compute nodes cannot access the container registry:

```bash
export SINGULARITY_CACHEDIR=/path/to/singularity-cache
export SINGULARITY_TMPDIR=/path/to/singularity-build-tmp
mkdir -p "$SINGULARITY_CACHEDIR" "$SINGULARITY_TMPDIR"

tail -n +2 containers.tsv | while IFS=$'\t' read -r tool version image digest; do
  singularity pull "images/${tool}.sif" "docker://${image%:*}@${digest}" </dev/null || exit 1
done
```

Replace the example cache and temporary paths with writable paths suitable for your system. The exact database preparation commands and run command will be added after the workflow has been refactored and tested.
