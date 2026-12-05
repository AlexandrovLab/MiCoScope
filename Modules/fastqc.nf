nextflow.enable.dsl=2

// FastQC names its report after the input file, and MultiQC names the sample after FastQC's
// "Filename". Five stages per sample publish here, and FASTQ inputs keep their own names, so two
// samples whose files are both R1.fastq.gz collided (review T11). Each input is linked as
// <sample>.<stage>.<mate>.fastq(.gz) before FastQC sees it, and reports are published per sample.
def fastqcStage(String process) {
    [FASTQC1: 'raw', FASTQC2: 'filtered', FASTQCHG38: 'after_hg38', FASTQCT2T: 'after_t2t',
     FASTQCPANGENOME: 'host_depleted'][process.tokenize(':')[-1]] ?: process.tokenize(':')[-1]
}

process FASTQC {
    label 'per_sample'   // --sample_failure_strategy
    scratch true
    label 'fastqc'
    // Per-sample folder through saveAs: Nextflow 26 rejects an input variable in the publishDir path (review D14).
    publishDir(params.fastqc_dir, mode: 'copy', saveAs: { fn -> "${sampleID}/${fn}" })
    conda "${params.fastqc_env}"
    errorStrategy 'retry'
    maxRetries 3

    input:
    tuple val(sampleID), path(reads)

    output:
    path("*.html"), emit: html
    path("*.zip"), emit: zip

    script:
    def read_files = reads instanceof Collection ? reads : [reads]
    def stage = fastqcStage(task.process)
    def links = read_files.withIndex().collect { f, i ->
        // R1/R2 for a paired input; 'reads' for one file (single-end, or the pipeline's own
        // single-stream files after fastp).
        def mate = read_files.size() == 2 ? "R${i + 1}" : (read_files.size() == 1 ? 'reads' : "F${i + 1}")
        def ext = f.name.endsWith('.gz') ? 'fastq.gz' : 'fastq'
        [f.name, "${sampleID}.${stage}.${mate}.${ext}"]
    }
    def linkCmds = links.findAll { src, dst -> src != dst }
                        .collect { src, dst -> "ln -s \"${src}\" \"${dst}\"" }.join('\n    ')
    def inputs = links.collect { src, dst -> "\"${dst}\"" }.join(' ')

    """
    set -euo pipefail
    ${ToolVersions.record(task, params, 'fastqc')}
    ${linkCmds}
    fastqc -t ${task.cpus} --outdir ./ ${inputs}
    """
}
