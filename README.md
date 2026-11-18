# Long-read bacterial genome assembly

Nextflow workflow for long-read bacterial genome assembly with Hybracter, plus sequence statistics, genome quality assessment, Mash screening and MLST. The workflow is being prepared for reproducible execution with Singularity/Apptainer containers and SLURM.

**Status: scaffold in progress.** Container versions and immutable image digests have been selected, and a database preparation script is provided but has not yet been run on a cluster. The Nextflow workflow and SLURM run have not yet been completed or tested. Do not use this repository for production analyses yet.

## Planned tools

`containers.tsv` records the selected tool releases, image references and digests. Hybracter 0.14.1 is the maintained upstream HPC image; the other tools use versioned Biocontainers images. The Hybracter image includes its workflow environments and database. The selected CheckM2 and Mash reference database sources are recorded in `databases.tsv`; downloaded data will be stored outside the repository and supplied through `CHECKM2_DB` and `MASH_DB`.

The Mash reference will combine the current RefSeq prokaryotic representative-genome sketch with a dated RefSeq plasmid snapshot, preserving the existing genome-plus-plasmid screening scope. Because the NCBI plasmid archive is updated over time, record the snapshot date and checksums and keep the downloaded files unchanged for reruns.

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

Replace the example cache and temporary paths with writable paths suitable for your system. Do not continue if a pull fails; resolve it and pull the missing image first.

## Prepare databases

The database preparation script downloads CheckM2 1.1.0 data, the RefSeq prokaryotic Mash sketch v238, and the current NCBI RefSeq plasmid FASTA archives, then builds one combined Mash sketch. It records the snapshot date and checksums. Use a new database path; the script intentionally refuses to overwrite an existing one. Downloading and sketching the plasmid collection may take time and storage, so use a suitable SLURM allocation if required by your cluster.

```bash
# Choose absolute paths on filesystems suitable for your cluster.
export DB_ROOT=/path/to/new/bacterial-assembly-databases
export SETUP_TMP=/path/to/writable/setup-temporary-directory

MASH_CPUS=4 scripts/prepare_databases.sh "$DB_ROOT" "$SETUP_TMP"
```

After setup, export the two database paths for the workflow:

```bash
export CHECKM2_DB="$DB_ROOT/checkm2/uniref100.KO.1.dmnd"
export MASH_DB="$DB_ROOT/mash/refseq_genomes_and_plasmids.msh"
(cd "$DB_ROOT" && sha256sum -c sha256sums.txt)
```

Keep the database directory and checksum file unchanged for reproducible reruns. `MLST` scheme data and Hybracter's internal environments/database are provided by their pinned images.
