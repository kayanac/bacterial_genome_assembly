nextflow.enable.dsl = 2

params.inputDir = null
params.outDir = null
params.run_name = null
params.sample_date = ''
params.samples = ''
params.cpus = 4
params.hybracter_cpus = 16
params.checkm2_cpus = 16
params.mash_cpus = 4
params.min_read_length = 1000
params.min_read_quality = 9
params.medaka_model = ''
params.use_scratch = true
params.memory = '32 GB'
params.time = '06h'
params.hybracter_memory = '128 GB'
params.hybracter_time = '72h'
params.checkm2_memory = '32 GB'
params.checkm2_time = '04h'
params.mash_memory = '32 GB'

process CONCAT_FASTQ {
    tag { sample_id }
    container params.seqkit_container
    cpus { params.cpus as Integer }
    memory { params.memory }
    time { params.time }

    publishDir "${params.outDir}/${params.run_name}", mode: 'copy', overwrite: true,
        saveAs: { name -> "${sample_label}_hybracter/${name}" }

    input:
    tuple val(sample_id), val(sample_label), path(fastq_files)

    output:
    tuple val(sample_id), val(sample_label),
        path("${sample_label}_concat.fastq.gz"),
        path("${sample_label}_concat_status.tsv"),
        emit: concat_out

    script:
    """
    set -euo pipefail

    CONCAT="${sample_label}_concat.fastq.gz"
    STATUS="${sample_label}_concat_status.tsv"
    mapfile -d '' FASTQS < <(find -L . -maxdepth 1 -type f \\
      \\( -iname '*.fastq' -o -iname '*.fastq.gz' -o -iname '*.fq' -o -iname '*.fq.gz' \\) \\
      -print0 | sort -z)

    if [ \${#FASTQS[@]} -eq 0 ]; then
      : > "\$CONCAT"
      printf '%s\\tCONCAT\\tCONCAT_FAILED_NO_FASTQ\\n' '${sample_id}' > "\$STATUS"
      exit 0
    fi

    rc=0
    {
      for f in "\${FASTQS[@]}"; do
        case "\${f,,}" in
          *.gz) gzip -cd -- "\$f" ;;
          *) cat -- "\$f" ;;
        esac
      done
    } | gzip -c > "\$CONCAT" || rc=\$?

    if [ "\$rc" -eq 0 ] && [ -s "\$CONCAT" ]; then
      printf '%s\\tCONCAT\\tCONCAT_OK\\n' '${sample_id}' > "\$STATUS"
    else
      printf '%s\\tCONCAT\\tCONCAT_FAILED\\n' '${sample_id}' > "\$STATUS"
    fi
    """
}

process RUN_HYBRACTER_SAMPLE {
    tag { sample_id }
    container params.hybracter_container
    scratch { params.use_scratch ? true : false }
    cpus { params.hybracter_cpus as Integer }
    memory { params.hybracter_memory }
    time { params.hybracter_time }

    publishDir "${params.outDir}/${params.run_name}", mode: 'copy', overwrite: true,
        saveAs: { name -> name.endsWith('_hybracter_status.tsv') ? "${sample_label}_hybracter/${name}" : null }

    input:
    tuple val(sample_id), val(sample_label), path(concat_fastq_gz), path(concat_status)

    output:
    tuple val(sample_id), val(sample_label),
        path('hybracter_out'),
        path("${sample_label}_hybracter_status.tsv"),
        emit: hybracter_out

    script:
    def medakaArgs = params.medaka_model ? "--medaka_override --medakaModel '${params.medaka_model}'" : ''
    """
    set -euo pipefail
    mkdir -p hybracter_out
    STATUS="${sample_label}_hybracter_status.tsv"

    if grep -q 'CONCAT_FAILED' '${concat_status}'; then
      printf '%s\\tHYBRACTER\\tHYBRACTER_SKIPPED_CONCAT_FAILED\\n' '${sample_id}' > "\$STATUS"
      exit 0
    fi
    if [ ! -s '${concat_fastq_gz}' ]; then
      printf '%s\\tHYBRACTER\\tHYBRACTER_FAILED_EMPTY_INPUT\\n' '${sample_id}' > "\$STATUS"
      exit 0
    fi

    export TMPDIR="\$PWD/.tmp"
    export TMP="\$TMPDIR"
    export TEMP="\$TMPDIR"
    export XDG_CACHE_HOME="\$TMPDIR/cache"
    mkdir -p "\$XDG_CACHE_HOME"
    trap 'rm -rf -- "\$TMPDIR"' EXIT

    printf '%s,%s\\n' '${sample_label}' '${concat_fastq_gz}' > list.csv
    rc=0
    hybracter long --input list.csv --output hybracter_out \\
      --threads ${task.cpus} \\
      --min_length ${params.min_read_length} \\
      --min_quality ${params.min_read_quality} \\
      --auto ${medakaArgs} \\
      > hybracter.log 2>&1 || rc=\$?

    if [ "\$rc" -eq 0 ]; then
      printf '%s\\tHYBRACTER\\tHYBRACTER_OK\\n' '${sample_id}' > "\$STATUS"
    else
      printf '%s\\tHYBRACTER\\tHYBRACTER_FAILED_RC_%s\\n' '${sample_id}' "\$rc" > "\$STATUS"
      tail -n 200 hybracter.log >&2 || true
    fi
    """
}

process EXPORT_SAMPLE_ASSETS {
    tag { sample_id }
    container params.seqkit_container
    cpus 1
    memory '2 GB'
    time '01h'

    publishDir "${params.outDir}/${params.run_name}", mode: 'copy', overwrite: true,
        saveAs: { name -> "${sample_label}_hybracter/${name}" }

    input:
    tuple val(sample_id), val(sample_label), path(hyb_out), path(hyb_status)

    output:
    tuple val(sample_id), val(sample_label), path('*'), emit: sample_exports

    script:
    """
    set -euo pipefail
    HYB='${hyb_out}'
    SAMPLE='${sample_label}'
    STATUS="\${SAMPLE}_export_status.tsv"
    FINAL="\${SAMPLE}_hybracter.fasta"
    SUMMARY="\${SAMPLE}_hybracter_summary.tsv"
    # Copy filtered/trimmed reads if Hybracter produced a non-empty file.
    src_filt_trim=\$(find "\$HYB/processing/qc" -maxdepth 1 -type f \\
      -name "\${SAMPLE}_filt_trim.fastq.gz" -print -quit 2>/dev/null || true)
    if [ -n "\$src_filt_trim" ] && [ -s "\$src_filt_trim" ]; then
      cp -p "\$src_filt_trim" "\${SAMPLE}_filt_trim.fastq.gz"
    fi

    # Copy Flye intermediates if present and non-empty.
    asm_dir="\$HYB/processing/assemblies/\$SAMPLE"
    if [ -d "\$asm_dir" ]; then
      [ -s "\$asm_dir/assembly.fasta" ] && cp -p "\$asm_dir/assembly.fasta" "\${SAMPLE}_flye_assembly.fasta"
      [ -s "\$asm_dir/assembly_graph.gfa" ] && cp -p "\$asm_dir/assembly_graph.gfa" "\${SAMPLE}_flye_assembly.gfa"
    fi

    SRC_DIR=""
    for candidate in complete incomplete; do
      candidate_dir="\$HYB/FINAL_OUTPUT/\$candidate"
      if [ -s "\$candidate_dir/\${SAMPLE}_final.fasta" ]; then
        SRC_DIR="\$candidate_dir"
        break
      fi
    done

    if [ -n "\$SRC_DIR" ]; then
      cp -p "\$SRC_DIR/\${SAMPLE}_final.fasta" "\$FINAL"
      [ -s "\$SRC_DIR/\${SAMPLE}_chromosome.fasta" ] && cp -p "\$SRC_DIR/\${SAMPLE}_chromosome.fasta" "\${SAMPLE}_hybracter_chromosome.fasta"
      [ -s "\$SRC_DIR/\${SAMPLE}_per_contig_stats.tsv" ] && cp -p "\$SRC_DIR/\${SAMPLE}_per_contig_stats.tsv" "\${SAMPLE}_hybracter_contig_stats.tsv"
      [ -s "\$SRC_DIR/\${SAMPLE}_plasmid.fasta" ] && cp -p "\$SRC_DIR/\${SAMPLE}_plasmid.fasta" "\${SAMPLE}_hybracter_plasmid.fasta"
      if [ -s "\$SRC_DIR/\${SAMPLE}_summary.tsv" ]; then
        cp -p "\$SRC_DIR/\${SAMPLE}_summary.tsv" "\$SUMMARY"
      else
        : > "\$SUMMARY"
      fi
      if [ ! -s "\${SAMPLE}_hybracter_plasmid.fasta" ] && [ "\$SRC_DIR" = "\$HYB/FINAL_OUTPUT/complete" ]; then
        printf 'No plasmid generated for %s\\n' "\$SAMPLE" > "\${SAMPLE}_no_plasmid.txt"
      fi
      printf '%s\\tEXPORT\\tASSEMBLY_EXPORTED\\n' '${sample_id}' > "\$STATUS"
    else
      : > "\$FINAL"
      : > "\$SUMMARY"
      printf '%s\\tEXPORT\\tNO_ASSEMBLY_EXPORTED\\n' '${sample_id}' > "\$STATUS"
    fi
    """
}

process SEQKIT_COMBINED {
    tag { sample_id }
    container params.seqkit_container
    cpus { params.cpus as Integer }
    memory '8 GB'
    time '01h'

    publishDir "${params.outDir}/${params.run_name}", mode: 'copy', overwrite: true,
        saveAs: { name -> "${sample_label}_hybracter/${name}" }

    input:
    tuple val(sample_id), val(sample_label), path(concat_fastq_gz), path(hyb_out)

    output:
    tuple val(sample_id), val(sample_label),
        path("${sample_label}_seqkitstats.tsv"),
        path("${sample_label}_seqkit_status.tsv"),
        emit: seqkit_result

    script:
    """
    set -euo pipefail
    SAMPLE='${sample_label}'
    PRE="\${SAMPLE}_concat.fastq.gz"
    STATS="\${SAMPLE}_seqkitstats.tsv"
    STATUS="\${SAMPLE}_seqkit_status.tsv"
    rc=0

    if [ -s '${concat_fastq_gz}' ]; then
      seqkit stats -j ${task.cpus} -a -b -T '${concat_fastq_gz}' > pre.tsv || rc=\$?
    else
      rc=1
    fi

    POST_SRC=\$(find '${hyb_out}/processing/qc' -maxdepth 1 -type f \\
      -name "\${SAMPLE}_filt_trim.fastq.gz" -print -quit 2>/dev/null || true)
    if [ "\$rc" -eq 0 ] && [ -n "\$POST_SRC" ] && [ -s "\$POST_SRC" ]; then
      seqkit stats -j ${task.cpus} -a -b -T "\$POST_SRC" > post.tsv || rc=\$?
    fi

    if [ -s pre.tsv ]; then
      {
        printf 'stage\\t'
        head -n 1 pre.tsv
        awk 'NR > 1 && NF { print "pre\\t"\$0 }' pre.tsv
        if [ -s post.tsv ]; then
          awk 'NR > 1 && NF { print "post\\t"\$0 }' post.tsv
        fi
      } > "\$STATS"
    else
      printf 'stage\\tfile\\tformat\\ttype\\tnum_seqs\\tsum_len\\tmin_len\\tavg_len\\tmax_len\\n' > "\$STATS"
    fi

    if [ "\$rc" -eq 0 ]; then
      printf '%s\\tSEQKIT\\tSEQKIT_OK\\n' '${sample_id}' > "\$STATUS"
    else
      printf '%s\\tSEQKIT\\tSEQKIT_FAILED\\n' '${sample_id}' > "\$STATUS"
    fi
    """
}

process COLLATE_HYBRACTER_SUMMARY {
    tag 'collate_hybracter_summary'
    container params.seqkit_container
    cpus 1
    memory '1 GB'
    time '00h20m'

    publishDir "${params.outDir}/${params.run_name}", mode: 'copy', overwrite: true

    input:
    path summaries

    output:
    path "${params.run_name}_hybracter_summary.tsv"

    script:
    """
    set -euo pipefail
    OUT="${params.run_name}_hybracter_summary.tsv"
    : > "\$OUT"
    header_written=
    for f in *_hybracter_summary.tsv; do
      [ "\$f" = "\$OUT" ] && continue
      [ -s "\$f" ] || continue
      if [ -z "\$header_written" ]; then
        head -n 1 "\$f" >> "\$OUT"
        header_written=1
      fi
      tail -n +2 "\$f" >> "\$OUT"
    done
    if [ -z "\$header_written" ]; then
      printf 'sample\\tstatus\\nNONE\\tNO_SUMMARIES_FOUND\\n' > "\$OUT"
    fi
    """
}

process COLLATE_SEQKIT_SUMMARY {
    tag 'collate_seqkit_summary'
    container params.seqkit_container
    cpus 1
    memory '1 GB'
    time '00h20m'

    publishDir "${params.outDir}/${params.run_name}", mode: 'copy', overwrite: true

    input:
    path stat_files

    output:
    path "${params.run_name}_seqkitstats_summary.tsv"

    script:
    """
    set -euo pipefail
    OUT="${params.run_name}_seqkitstats_summary.tsv"
    : > "\$OUT"
    header_written=
    for f in *_seqkitstats.tsv; do
      [ "\$f" = "\$OUT" ] && continue
      [ -s "\$f" ] || continue
      if [ -z "\$header_written" ]; then
        head -n 1 "\$f" >> "\$OUT"
        header_written=1
      fi
      tail -n +2 "\$f" >> "\$OUT"
    done
    if [ -z "\$header_written" ]; then
      printf 'stage\\tfile\\tformat\\ttype\\tnum_seqs\\tsum_len\\tmin_len\\tavg_len\\tmax_len\\n' > "\$OUT"
    fi
    """
}

process CHECKM2 {
    tag 'checkm2'
    container params.checkm2_container
    cpus { params.checkm2_cpus as Integer }
    memory { params.checkm2_memory }
    time { params.checkm2_time }

    publishDir "${params.outDir}/${params.run_name}", mode: 'copy', overwrite: true

    input:
    path final_fastas

    output:
    path "${params.run_name}_checkm2_quality_report.tsv"
    path "${params.run_name}_checkm2_status.tsv", emit: status

    script:
    """
    set -euo pipefail
    mkdir -p genomes
    for f in *_hybracter.fasta; do
      [ -s "\$f" ] && cp -p "\$f" genomes/
    done
    REPORT="${params.run_name}_checkm2_quality_report.tsv"
    STATUS="${params.run_name}_checkm2_status.tsv"
    if [ -z "\$(find genomes -maxdepth 1 -type f -name '*.fasta' -print -quit)" ]; then
      : > "\$REPORT"
      printf 'RUN\\tCHECKM2\\tCHECKM2_SKIPPED_NO_ASSEMBLIES\\n' > "\$STATUS"
      exit 0
    fi

    rc=0
    checkm2 predict --input genomes --output-directory checkm2_results \\
      --database_path '${params.checkm2_db}' -x fasta --threads ${task.cpus} \\
      > checkm2.log 2>&1 || rc=\$?
    if [ "\$rc" -eq 0 ] && [ -s checkm2_results/quality_report.tsv ]; then
      cp -p checkm2_results/quality_report.tsv "\$REPORT"
      printf 'RUN\\tCHECKM2\\tCHECKM2_OK\\n' > "\$STATUS"
    else
      : > "\$REPORT"
      printf 'RUN\\tCHECKM2\\tCHECKM2_FAILED_RC_%s\\n' "\$rc" > "\$STATUS"
      tail -n 200 checkm2.log >&2 || true
    fi
    """
}

process MLST_RUN_ALL {
    tag 'mlst_all'
    container params.mlst_container
    cpus 1
    memory '2 GB'
    time '01h'

    publishDir "${params.outDir}/${params.run_name}", mode: 'copy', overwrite: true

    input:
    path final_fastas

    output:
    path "${params.run_name}_mlst_results.tsv"
    path "${params.run_name}_mlst_status.tsv", emit: status

    script:
    """
    set -euo pipefail
    OUT="${params.run_name}_mlst_results.tsv"
    STATUS="${params.run_name}_mlst_status.tsv"
    mapfile -t FASTAS < <(find -L . -maxdepth 1 -type f -name '*_hybracter.fasta' -size +0c | sort)
    if [ \${#FASTAS[@]} -eq 0 ]; then
      : > "\$OUT"
      printf 'RUN\\tMLST\\tMLST_SKIPPED_NO_ASSEMBLIES\\n' > "\$STATUS"
      exit 0
    fi
    rc=0
    mlst "\${FASTAS[@]}" > "\$OUT" 2> mlst.stderr || rc=\$?
    if [ "\$rc" -eq 0 ]; then
      printf 'RUN\\tMLST\\tMLST_OK\\n' > "\$STATUS"
    else
      printf 'RUN\\tMLST\\tMLST_FAILED_RC_%s\\n' "\$rc" > "\$STATUS"
      tail -n 200 mlst.stderr >&2 || true
    fi
    """
}

process MASH_SAMPLE {
    tag { sample_id }
    container params.mash_container
    cpus { params.mash_cpus as Integer }
    memory { params.mash_memory }
    time '2h'

    publishDir "${params.outDir}/${params.run_name}", mode: 'copy', overwrite: true,
        saveAs: { name -> "${sample_label}_hybracter/${name}" }

    input:
    tuple val(sample_id), val(sample_label), path(final_fasta)

    output:
    path("${sample_label}_hybracter.mash.txt")
    path("${sample_label}_mash_status.tsv", emit: status)

    script:
    """
    set -euo pipefail
    OUT="${sample_label}_hybracter.mash.txt"
    STATUS="${sample_label}_mash_status.tsv"
    if [ ! -s '${final_fasta}' ]; then
      : > "\$OUT"
      printf '%s\\tMASH\\tMASH_SKIPPED_NO_ASSEMBLY\\n' '${sample_id}' > "\$STATUS"
      exit 0
    fi

    printf 'Mash memory requested: %s; allocated: %s\\n' '${params.mash_memory as nextflow.util.MemoryUnit}' '${task.memory}' >&2
    rc=0
    mash screen -w -p ${task.cpus} '${params.mash_db}' '${final_fasta}' \\
      > "\$OUT" 2> mash.stderr || rc=\$?
    if [ "\$rc" -eq 0 ]; then
      printf '%s\\tMASH\\tMASH_OK\\n' '${sample_id}' > "\$STATUS"
    else
      printf '%s\\tMASH\\tMASH_FAILED_RC_%s\\n' '${sample_id}' "\$rc" > "\$STATUS"
      tail -n 200 mash.stderr >&2 || true
    fi
    """
}

process WRITE_TOOL_STATUS_SUMMARY {
    tag 'write_tool_status_summary'
    container params.seqkit_container
    cpus 1
    memory '1 GB'
    time '00h20m'

    publishDir "${params.outDir}/${params.run_name}", mode: 'copy', overwrite: true

    input:
    path status_files

    output:
    path "${params.run_name}_tool_status_summary.tsv"

    script:
    """
    set -euo pipefail
    OUT="${params.run_name}_tool_status_summary.tsv"
    printf 'Sample\\tTool\\tResult\\n' > "\$OUT"
    for f in *_status.tsv; do
      [ -s "\$f" ] && cat "\$f" >> "\$OUT"
    done
    """
}

process FAIL_ON_TOOL_ERRORS {
    tag 'fail_on_tool_errors'
    container params.seqkit_container
    cpus 1
    memory '1 GB'
    time '00h20m'

    publishDir "${params.outDir}/${params.run_name}", mode: 'copy', overwrite: true

    input:
    path status_summary

    output:
    path "${params.run_name}_final_status.txt"

    script:
    """
    set -euo pipefail
    if awk -F '\\t' 'NR > 1 && \$3 ~ /_FAILED|NO_ASSEMBLY_EXPORTED|SKIPPED/ { failed = 1 } END { exit !failed }' '${status_summary}'; then
      echo 'One or more tools failed; see ${params.run_name}_tool_status_summary.tsv.' >&2
      printf 'FAILED\\n' > "${params.run_name}_final_status.txt"
      exit 1
    fi
    printf 'OK\\n' > "${params.run_name}_final_status.txt"
    """
}

workflow {
    def missing = []
    if (!params.inputDir) missing << '--inputDir'
    if (!params.outDir) missing << '--outDir'
    if (!params.run_name) missing << '--run_name'
    if (missing) {
        log.error "Missing required parameter(s): ${missing.join(', ')}"
        exit 1
    }

    if (!(params.run_name ==~ /^[A-Za-z0-9][A-Za-z0-9._-]*$/)) {
        log.error 'Invalid --run_name; use letters, digits, dots, underscores or hyphens, starting with a letter or digit.'
        exit 1
    }
    if (params.sample_date && !(params.sample_date ==~ /^\d{8}$/)) {
        log.error '--sample_date must be omitted or use YYYYMMDD.'
        exit 1
    }
    if (params.medaka_model && !(params.medaka_model ==~ /^[A-Za-z0-9._-]+$/)) {
        log.error '--medaka_model contains unsupported characters.'
        exit 1
    }

    def integerParams = [
        params.cpus, params.hybracter_cpus, params.checkm2_cpus,
        params.mash_cpus, params.min_read_length, params.min_read_quality
    ]
    if (integerParams.any { !it.toString().isInteger() }) {
        log.error 'CPU counts, minimum read length and minimum read quality must be integers.'
        exit 1
    }
    if ([params.cpus, params.hybracter_cpus, params.checkm2_cpus, params.mash_cpus]
        .any { (it as Integer) < 1 }) {
        log.error 'CPU counts must be at least 1.'
        exit 1
    }
    if ((params.min_read_length as Integer) < 1 || (params.min_read_quality as Integer) < 0) {
        log.error 'Read length must be positive and read quality cannot be negative.'
        exit 1
    }

    if (!params.checkm2_db || !params.mash_db) {
        log.error 'Set CHECKM2_DB and MASH_DB or pass --checkm2_db and --mash_db.'
        exit 1
    }
    [
        [name: 'CheckM2', path: file(params.checkm2_db).toFile()],
        [name: 'Mash', path: file(params.mash_db).toFile()]
    ].each { database ->
        if (!database.path.absolute || !database.path.exists() || !database.path.canRead()) {
            log.error "${database.name} database must be an existing, readable absolute path: ${database.path}"
            exit 1
        }
    }

    def inputRoot = file(params.inputDir).toFile()
    if (!inputRoot.isDirectory() || !inputRoot.canRead()) {
        log.error "Input directory must exist and be readable: ${params.inputDir}"
        exit 1
    }
    def allSampleDirs = inputRoot.listFiles()?.findAll { it.isDirectory() }?.sort { it.name } ?: []
    def wantedSamples = params.samples?.trim()
        ? params.samples.split(',').collect { it.trim() }.findAll { it }
        : []
    if (wantedSamples && wantedSamples.size() != wantedSamples.toSet().size()) {
        log.error '--samples contains duplicate sample names.'
        exit 1
    }
    def unknownSamples = wantedSamples.findAll { requested ->
        !allSampleDirs.any { it.name == requested }
    }
    if (unknownSamples) {
        log.error "Requested sample(s) not found under ${params.inputDir}: ${unknownSamples.join(', ')}"
        exit 1
    }
    def sampleDirs = wantedSamples
        ? allSampleDirs.findAll { wantedSamples.contains(it.name) }
        : allSampleDirs
    if (!sampleDirs) {
        log.error "No sample subdirectories found in: ${params.inputDir}"
        exit 1
    }

    def samples = sampleDirs.collect { sampleDir ->
        def sampleId = sampleDir.name
        if (!(sampleId ==~ /^[A-Za-z0-9][A-Za-z0-9._-]*$/)) {
            log.error "Invalid sample directory name '${sampleId}'; use letters, digits, dots, underscores or hyphens, starting with a letter or digit."
            exit 1
        }
        def reads = sampleDir.listFiles()?.findAll {
            it.isFile() && it.canRead() && (it.name ==~ /(?i).+\.(fastq|fq)(\.gz)?$/)
        }?.sort { it.name } ?: []
        if (!reads) {
            log.error "No readable .fastq, .fastq.gz, .fq or .fq.gz files found in ${sampleDir}"
            exit 1
        }
        def sampleLabel = params.sample_date ? "${sampleId}_${params.sample_date}" : sampleId
        tuple(sampleId, sampleLabel, reads.collect { it.toPath() })
    }

    def samples_ch = Channel.fromList(samples)
    def concat_res = CONCAT_FASTQ(samples_ch)
    def hybracter_res = RUN_HYBRACTER_SAMPLE(concat_res.concat_out)
    def exports_res = EXPORT_SAMPLE_ASSETS(hybracter_res.hybracter_out)

    def seqkit_input = concat_res.concat_out
        .join(hybracter_res.hybracter_out, by: 0)
        .map { sample_id, sample_label, concat_fastq, concat_status, hyb_label, hyb_out, hyb_status ->
            tuple(sample_id, sample_label, concat_fastq, hyb_out)
        }
    def seqkit_res = SEQKIT_COMBINED(seqkit_input)

    def exported_files = exports_res.sample_exports
        .flatMap { sample_id, sample_label, files ->
            files.collect { path -> tuple(sample_id, sample_label, path) }
        }
    def final_fastas = exported_files.filter { sample_id, sample_label, path ->
        path.name.endsWith('_hybracter.fasta')
    }
    def summaries = exported_files.filter { sample_id, sample_label, path ->
        path.name.endsWith('_hybracter_summary.tsv')
    }.map { sample_id, sample_label, path -> path }

    COLLATE_HYBRACTER_SUMMARY(summaries.collect())
    COLLATE_SEQKIT_SUMMARY(seqkit_res.seqkit_result.map { sample_id, sample_label, stats, status -> stats }.collect())

    def run_fastas = final_fastas.map { sample_id, sample_label, path -> path }.collect()
    def checkm2_res = CHECKM2(run_fastas)
    def mlst_res = MLST_RUN_ALL(run_fastas)
    def mash_res = MASH_SAMPLE(final_fastas)

    def concat_status = concat_res.concat_out.map { sample_id, sample_label, fastq, status -> status }
    def hyb_status = hybracter_res.hybracter_out.map { sample_id, sample_label, hyb_out, status -> status }
    def export_status = exported_files
        .filter { sample_id, sample_label, path -> path.name.endsWith('_export_status.tsv') }
        .map { sample_id, sample_label, path -> path }
    def seqkit_status = seqkit_res.seqkit_result.map { sample_id, sample_label, stats, status -> status }
    def all_status_files = concat_status
        .mix(hyb_status)
        .mix(export_status)
        .mix(seqkit_status)
        .mix(mash_res.status)
        .mix(checkm2_res.status)
        .mix(mlst_res.status)
        .collect()
    def status_summary = WRITE_TOOL_STATUS_SUMMARY(all_status_files)
    FAIL_ON_TOOL_ERRORS(status_summary)
}
