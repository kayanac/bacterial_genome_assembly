# Long-read bacterial genome assembly

Nextflow workflow for long-read bacterial genome assembly with Hybracter, plus sequence statistics, genome quality assessment, Mash screening and MLST. The workflow is being prepared for reproducible execution with Singularity/Apptainer containers and SLURM.

**Status: draft.** The workflow parses and builds a graph with Nextflow 26.10.6. A complete run, database setup and SLURM/container execution have not yet been validated. Inspect results before research use.

## Tools and databases

`containers.tsv` records the selected tool releases, image references and digests. Hybracter 0.14.1 is the maintained upstream HPC image; the other tools use versioned Biocontainers images. The Hybracter image includes its workflow environments and database. The selected CheckM2 and Mash reference database sources are recorded in `databases.tsv`; downloaded data will be stored outside the repository and supplied through `CHECKM2_DB` and `MASH_DB`.

The Mash reference will combine the current RefSeq prokaryotic representative-genome sketch with a dated RefSeq plasmid snapshot. Because the NCBI plasmid archive is updated over time, record the snapshot date and checksums and keep the downloaded files unchanged for reruns.

FASTQ files are streamed together and gzipped; SeqKit provides read statistics.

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

Replace the example cache and temporary paths with writable paths suitable for your system. For Apptainer, replace `singularity` with `apptainer`. Do not continue if a pull fails; resolve it and pull the missing image first. Container SIF files are optional because the config uses pinned registry digests.

## Input layout

Put each sample's long-read FASTQ files directly in its own subdirectory. Files may end in `.fastq`, `.fastq.gz`, `.fq` or `.fq.gz`; multiple files in a sample directory are concatenated in sorted filename order.

```text
input/
├── sampleA/
│   ├── reads_1.fastq.gz
│   └── reads_2.fastq.gz
└── sampleB/
    └── reads.fq.gz
```

Sample directory names must be unique and contain letters, digits, dots, underscores or hyphens, beginning with a letter or digit. `--samples sampleA,sampleB` optionally selects samples. `--sample_date YYYYMMDD` optionally appends one shared date to output names.

## Prepare databases

The database preparation script downloads CheckM2 1.1.0 data, the RefSeq prokaryotic Mash sketch v238, and the current NCBI RefSeq plasmid FASTA archives, then builds one combined Mash sketch. It reads the NCBI directory index and downloads only matching plasmid FASTA archives; `DOWNLOAD_JOBS` controls parallel downloads (default 4). Existing valid downloads are checked and reused after an interrupted setup. It records the snapshot date and checksums. Use a new database path; the script intentionally refuses to overwrite an existing one. Downloading and sketching the plasmid collection may take time and storage, so use a suitable SLURM allocation if required by your cluster. Review site policies and confirm adequate storage before starting; a failed setup leaves partial files at `DB_ROOT`, which can be resumed with the documented option.

```bash
# Choose absolute paths on filesystems suitable for your cluster.
export DB_ROOT=/path/to/new/bacterial-assembly-databases
export SETUP_TMP=/path/to/writable/setup-temporary-directory

MASH_CPUS=4 scripts/prepare_databases.sh "$DB_ROOT" "$SETUP_TMP"
```

After setup, export the two database paths for the workflow:

```bash
export CHECKM2_DB="$DB_ROOT/checkm2/CheckM2_database/uniref100.KO.1.dmnd"
export MASH_DB="$DB_ROOT/mash/refseq_genomes_and_plasmids.msh"
(cd "$DB_ROOT" && sha256sum -c sha256sums.txt)
```

Keep the database directory and checksum file unchanged for reproducible reruns. `MLST` scheme data and Hybracter's internal environments/database are provided by their pinned images.

If setup stopped after CheckM2 finished downloading, resume using the existing database and any valid Mash files already downloaded:

```bash
MASH_CPUS=4 scripts/prepare_databases.sh "$DB_ROOT" "$SETUP_TMP" --reuse-checkm2
```

The script verifies the expected CheckM2 file and resumes valid Mash downloads. It refuses to overwrite existing Mash sketches or checksums; inspect the partial setup before retrying if you already see those outputs.

## Run on SLURM

Set `CHECKM2_DB` and `MASH_DB` to the prepared absolute paths. Run Nextflow from a login node according to your cluster's policies; SLURM executes the tasks. Set the work directory to persistent storage visible to compute nodes so Nextflow can resume completed tasks. Hybracter runs in node-local scratch by default; `--use_scratch false` runs it in the persistent task directory instead.

```bash
export CHECKM2_DB=/path/to/bacterial-assembly-databases/checkm2/CheckM2_database/uniref100.KO.1.dmnd
export MASH_DB=/path/to/bacterial-assembly-databases/mash/refseq_genomes_and_plasmids.msh

nextflow -c nextflow_assembly.config run genome_assembly_hybracter.nf \
  -profile slurm \
  --inputDir /path/to/input \
  --outDir "$PWD/results" \
  --run_name example \
  --cpus 4 --hybracter_cpus 16 --checkm2_cpus 16 --mash_cpus 4 \
  --memory '32 GB' --time '6h' --mash_memory '32 GB' \
  -work-dir "$PWD/work-example"
```

By default, Hybracter uses Medaka's `--bacteria` mode. It attempts to select a bacterial model from the reads' basecaller metadata; Hybracter 0.14.1 falls back to `r1041_e82_400bps_bacterial_methylation` if model resolution fails, so check the polishing logs and model compatibility with your reads. To deliberately use another model, pass the workflow option `--medaka_model MODEL`; the workflow then passes both `--medaka_override` and `--medakaModel MODEL` to Hybracter instead of using its bacterial default. Choose a model compatible with your basecaller and chemistry.

The workflow uses Hybracter's `--auto` for chromosome-size estimation and its two-column long-read sample sheet. Its temporary files and Snakemake source cache are placed in the task's temporary directory instead of the container's home directory. The Hybracter task's default time limit is 72 hours and memory request is 128 GB.

Mash requests 32 GB per sample by default; adjust `--mash_memory` for the reference sketch and cluster limits. This is separate from the general `--memory` setting. Increasing it changes the Mash task script so `-resume` reruns Mash rather than caching a previously recorded failure.

Results are published under `results/<run_name>/`, including per-sample assemblies and statuses, combined summaries, and `<run_name>_tool_status_summary.tsv`. Tool failures and samples with no exported assembly result in a nonzero final task. Keep the work directory and inspect task logs if a run fails. When using `-resume`, check task statuses carefully: a task that recorded a tool failure may still be cached and not retried.
