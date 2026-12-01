nextflow.enable.dsl=2

// The MetaPhlAn command, shared by the primary profile and the HUMAnN-only profile.
//
// MetaPhlAn 4.2 renamed --bowtie2db to --db_dir and --bowtie2out to --mapout (the 4.2.x binary
// rejects the old names: "unrecognized arguments", vJan26 arm, 22 Nov 2026). --index, -o, --nproc
// and --input_type are unchanged. The dialect is read from the installed binary's help text,
// captured whole before it is searched: piping `metaphlan --help` into `grep -q` under pipefail
// can fail on SIGPIPE when grep stops early, which picked the wrong dialect (review T07). A
// binary that offers neither flag stops the task instead of guessing.
def metaphlanCommand(String sample, String inputs, String dbDir, String index, int cpus, String extra) {
    """
    gzip -dc ${inputs} > "${sample}.trimmed.fastq"

    MPA_HELP=\$(metaphlan --help 2>&1 || true)
    case "\$MPA_HELP" in
        *--db_dir*)    DB_FLAG=--db_dir;    MAP_FLAG=--mapout ;;
        *--bowtie2db*) DB_FLAG=--bowtie2db; MAP_FLAG=--bowtie2out ;;
        *) echo "ERROR: metaphlan --help shows neither --db_dir nor --bowtie2db; unknown MetaPhlAn CLI" >&2
           exit 1 ;;
    esac

    metaphlan "${sample}.trimmed.fastq" \\
        "\$DB_FLAG" "${dbDir}" \\
        --index ${index} \\
        "\$MAP_FLAG" "${sample}.metagenome.bowtie2.bz2" \\
        ${extra} \\
        --nproc ${cpus} \\
        --input_type fastq \\
        -o "${sample}.profiled_metagenome.txt"
    """
}

process metaphlan4 {
    label 'per_sample'   // --sample_failure_strategy
    label 'process_high'
    scratch true
    // Intermediate read/alignment files are published only with --save_intermediates true;
    publishDir "${params.metaphlan4_dir}", mode: 'copy', saveAs: { fn -> (params.save_intermediates.toString() == 'true' || !(fn =~ /\.(fastq|fq|fasta|fa|sam|bam|bowtie2\.bz2)(\.gz|\.bz2)?$/)) ? fn : null }
    conda "${Mpa.env(params)}"  // 4.1.1 or 4.2 by database (lib/Mpa.groovy)

    input:
    tuple val(sampleID), path(reads)

    // Digests of the helper scripts / references this task uses (Provenance.code/.data). A val
    // input, so editing a script or swapping a reference invalidates -resume for exactly the
    // dependent tasks; embedding it in the script text does NOT (verified 2026-09-23).
    val deps
    output:
    // sampleID is carried so downstream steps can join this profile back to its
    // sample instead of looking it up by path in the published output directory.
    tuple val(sampleID),
          path("*.metagenome.bowtie2.bz2"),
          path("*.sam.bz2"),
          path("*.profiled_metagenome.txt")


    script:
    def read_files = reads instanceof Collection ? reads : [reads]
    def inputs = read_files.collect { "\"${it}\"" }.join(' ')
    """
    # A failing stage inside a pipeline must fail the task.
    set -o pipefail
    ${ToolVersions.record(task, params, 'metaphlan bowtie2')}
    ${metaphlanCommand(sampleID, inputs, Mpa.dbDir(params), Mpa.index(params), task.cpus as int, "-s \"${sampleID}.sam.bz2\"")}
    """
}

// The profile HUMAnN reads when the primary database is newer than HUMAnN 3.9 accepts
// (lib/Mpa.groovy separateHumannProfile). Same reads, vJun23-era database, MetaPhlAn 4.1. Its
// output goes to HUMAnN only, never to consensus or the merged tables, so requesting functional
// profiles cannot change the taxonomy (review D05/S28). Published under METAPHLAN4/humann_profile/.
process metaphlan4_humann {
    label 'per_sample'   // --sample_failure_strategy
    label 'process_high'
    scratch true
    publishDir "${params.metaphlan4_dir}/humann_profile", mode: 'copy', saveAs: { fn -> fn.endsWith('.profiled_metagenome.txt') ? fn : null }
    conda "${Mpa.humannEnv(params)}"

    input:
    tuple val(sampleID), path(reads)
    val deps

    output:
    tuple val(sampleID), path("*.profiled_metagenome.txt")

    script:
    def read_files = reads instanceof Collection ? reads : [reads]
    def inputs = read_files.collect { "\"${it}\"" }.join(' ')
    """
    set -o pipefail
    ${ToolVersions.record(task, params, 'metaphlan bowtie2')}
    ${metaphlanCommand(sampleID, inputs, Mpa.humannDbDir(params), Mpa.humannIndex(params), task.cpus as int, '')}
    """
}
