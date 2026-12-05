// =============================================================================
// ALIGNMENT VALIDATION (opt-in: --run_alignment_validation)
// =============================================================================
//
// Consensus asks whether two classifiers agreed; decontam asks whether the reagents put a taxon
// there. This asks whether a taxon's reads actually come from its genome, and catches
// misassignment: rRNA/plasmid pile-ups, reads of an absent relative, and "shadow" species that
// only share reads with a real one. Design and thresholds
// (from a simulation benchmark on public genomes): docs/running/alignment_validation.md.
//
//   validationSpeciesList -> buildValidationRef (cached per species list) -> verifyValidationReference
//     -> alignForValidation (batches of samples, one minimap2 run each) -> applyValidationMask
//
// Bracken counts stay the quantity downstream; validation only zeroes (sample, species) cells
// that FAILED. minimap2 counts are reported, never used.
// =============================================================================

nextflow.enable.dsl=2

// RefSeq snapshot month for the validation reference: --validation_refseq_snapshot, else the month
// this run started. Both processes call it, so they always agree within a run.
def validationSnapshot() {
    params.validation_refseq_snapshot ?: workflow.start.toString().substring(0, 7)
}

def validationIndexSettings() {
    [preset: '-x sr', divisor: 1000000000, margin: 2]
}

def validationEnvironmentFingerprint(location) {
    def spec = new File(location.toString())
    if (spec.isFile()) return Provenance.content(spec)
    def records = new File(spec, 'conda-meta').listFiles()?.findAll { it.isFile() && it.name.endsWith('.json') }
    if (!records) throw new IllegalArgumentException("Validation environment has no lockfile or conda package records: ${location}")
    def manifest = records.sort { it.name }.collect { "${it.name}=${Provenance.content(it)}" }.join('\n')
    return java.security.MessageDigest.getInstance('SHA-256').digest(manifest.getBytes('UTF-8')).encodeHex().toString()
}

process validationSpeciesList {
    label 'process_low'
    conda "${params.validation_env}"
    publishDir "${params.validation_dir}", mode: 'copy'

    input:
    path species_table
    path taxdb

    // Digests of the helper scripts / references this task uses (Provenance.code/.data). A val
    // input, so editing a script or swapping a reference invalidates -resume for exactly the
    // dependent tasks; embedding it in the script text does NOT (verified 2026-09-23).
    val deps
    output:
    tuple env('REF_KEY'), path("validation_species.tsv"), emit: species

    script:
    // Everything that determines the reference goes into its storeDir cache key: the species
    // (taxids, in the script), the build settings, and the builder/helper scripts' digests (deps).
    // A changed builder or setting must not silently reuse an old reference.
    // The RefSeq snapshot MONTH is in the key too: within a month the cache is
    // reused; a new month gets a new key and a fresh panel instead of silently replacing the old
    // one. Per-genome summary dates are in validation_reference_manifest.tsv.
    def index = validationIndexSettings()
    def settings = "max_genomes=${params.validation_max_genomes};ani=${params.validation_dedup_ani};" +
                   "anchor=${params.validation_anchor_ani};margin=${params.validation_relabel_margin};" +
                   "group=${params.validation_group_ani};" +
                   "max_missing=${params.validation_max_missing_frac};t2t=GCF_009914755.1;" +
                   "refseq=${validationSnapshot()};deps=${deps};v7;" +
                   "env=${validationEnvironmentFingerprint(params.validation_env)};max_ref_gb=${params.validation_max_ref_gb};" +
                   "index=${index.preset};index_size=fasta_bytes/${index.divisor}+${index.margin}"
    def taxdb_arg = taxdb ? "--taxdb \"${taxdb}\"" : ""
    """
    set -euo pipefail
    ${ToolVersions.record(task, params, 'python')}
    python "${params.scripts}/validation_species_list.py" \\
        --species_table "${species_table}" \\
        ${taxdb_arg} \\
        --min_support ${params.validation_min_support} \\
        --key_settings "${settings}"
    REF_KEY=\$(cat ref_key.txt)
    """
}

process buildValidationRef {
    tag "ref-${ref_key}"
    cpus 16
    memory { 96.GB * task.attempt }
    time { 12.h * task.attempt }
    conda "${params.validation_env}"
    // Cached per species list + build settings: a re-run, or another run with the same
    // species, reuses the index without rebuilding or re-downloading.
    storeDir { "${params.validation_cache_dir}/ref-${ref_key}" }

    input:
    tuple val(ref_key), path(species)

    output:
    tuple val(ref_key),
          path("validation_reference.mmi"),
          path("contig_labels.tsv"),
          path("validation_reference_manifest.tsv"),
          path("missing_species.tsv"),
          path("validation_reference_receipt.json"), emit: ref
    // Every genome download that failed, kept with the reference so a partial build is on record (review T09).
    path("failed_downloads.tsv"), emit: failed_downloads
    // Within-group ANI range and chained groups (review S06).
    path("ani_groups.tsv"), emit: ani_groups

    script:
    def index = validationIndexSettings()
    """
    set -euo pipefail
    ${ToolVersions.record(task, params, 'python minimap2 skani')}
    python "${params.scripts}/build_validation_ref.py" \\
        --species "${species}" \\
        --cache_dir "${params.validation_cache_dir}/downloads" \\
        --max_genomes ${params.validation_max_genomes} \\
        --dedup_ani ${params.validation_dedup_ani} \\
        --anchor_ani ${params.validation_anchor_ani} \\
        --relabel_margin ${params.validation_relabel_margin} \\
        --group_ani ${params.validation_group_ani} \\
        --max_missing_frac ${params.validation_max_missing_frac} \\
        --snapshot ${validationSnapshot()} \\
        --max_ref_gb ${params.validation_max_ref_gb} \\
        --threads ${task.cpus}

    # ONE-PART index. minimap2's default batch (-I 8G) split the benchmark reference in two,
    # mapped every read against each part separately and reported it twice: microbes and human
    # never competed. -I is set above the reference size, and a split is refused.
    GB=\$(( \$(stat -c %s validation_reference.fna) / ${index.divisor} + ${index.margin} ))
    minimap2 ${index.preset} -I \${GB}G -t ${task.cpus} -d validation_reference.mmi validation_reference.fna 2> index.log
    PARTS=\$(grep -c "loaded/built the index" index.log || true)
    if [ "\$PARTS" -ne 1 ]; then
        echo "ERROR: validation index has \$PARTS parts (expected 1); competition would be broken" >&2
        exit 1
    fi
    python "${params.scripts}/validate_reference_bundle.py" --key "${ref_key}" --create
    rm -f validation_reference.fna
    """
}

process verifyValidationReference {
    tag "${ref_key}"
    label 'process_low'
    conda "${params.validation_env}"
    cache false

    input:
    tuple val(ref_key), path(index), path(contig_labels), path(manifest), path(missing), path(receipt)

    output:
    env('REF_FINGERPRINT'), emit: fingerprint

    script:
    def explicit = params.validation_ref ? file(params.validation_ref).name : ''
    def key = receipt && (explicit ==~ /ref-[0-9a-f]{16}/) ? explicit.substring(4) : ref_key
    """
    set -euo pipefail
    ${ToolVersions.record(task, params, 'python')}
    REF_FINGERPRINT=\$(python "${params.scripts}/validate_reference_bundle.py" --key "${key}")
    """
}

// Open an existing reference without writing anything into its directory. Legacy references
// without a build receipt can be opened explicitly, but never as a matching automatic cache hit.
def validationRefFiles(directory, key) {
    def receipt = file("${directory}/validation_reference_receipt.json")
    tuple(key,
          file("${directory}/validation_reference.mmi", checkIfExists: true),
          file("${directory}/contig_labels.tsv", checkIfExists: true),
          file("${directory}/validation_reference_manifest.tsv", checkIfExists: true),
          file("${directory}/missing_species.tsv", checkIfExists: true),
          (receipt.exists() || java.nio.file.Files.isSymbolicLink(receipt)) ? receipt : [])
}

workflow VALIDATION_REFERENCE {
    take:
    CANDIDATES

    main:
    if (params.validation_ref) {
        def refDir = file(params.validation_ref, checkIfExists: true)
        CANDIDATES.map { key, table -> validationRefFiles(refDir, 'prebuilt') }
            .set { REFERENCE }
    } else {
        // A corrupt or partial cache is diagnosed, never overwritten by an implicit rebuild.
        def existing = CANDIDATES.branch { key, table ->
            hit: file("${params.validation_cache_dir}/ref-${key}").exists()
            miss: true
        }
        buildValidationRef(existing.miss)
        existing.hit.map { key, table ->
            validationRefFiles(file("${params.validation_cache_dir}/ref-${key}"), key)
        }.mix(buildValidationRef.out.ref).set { REFERENCE }
    }
    verifyValidationReference(REFERENCE)
    REFERENCE.map { key, index, labels, manifest, missing, receipt ->
        tuple(key, index, labels, manifest, missing)
    }.combine(verifyValidationReference.out.fingerprint)
        .first().set { CHECKED_REFERENCE }

    emit:
    ref = CHECKED_REFERENCE
}

process alignForValidation {
    tag "${sample_ids.size()} sample(s)"
    cpus 16
    // Scales with the reference. Benchmarked peak RSS = index size + ~9 GB (12 GB index ->
    // 21 GB; 24 GB -> 32 GB), so request 1.2 x index + 12 GB, doubled per retry.
    // No Groovy (long) cast: the Nextflow 26 strict parser rejects it (caught by tests/integration).
    memory { Math.ceil(index.size() / 1e9 * 1.2 + 12).toLong().GB * task.attempt }
    time { 12.h * task.attempt }
    conda "${params.validation_env}"
    scratch true
    publishDir "${params.validation_dir}/per_sample", mode: 'copy'

    input:
    tuple val(sample_ids), path(reads)
    tuple val(ref_key), path(index), path(contig_labels), path(manifest), path(missing), val(ref_fingerprint)
    path species_table
    path groups

    // Digests of the helper scripts / references this task uses (Provenance.code/.data). A val
    // input, so editing a script or swapping a reference invalidates -resume for exactly the
    // dependent tasks; embedding it in the script text does NOT (verified 2026-09-23).
    val deps
    output:
    path("*.validation_stats.tsv"), emit: stats
    // Alignments rejected for covering < --validation_min_query_cov of the read (review S02).
    path("*.validation_alignment_qc.tsv"), emit: alignment_qc
    path("*.validated_reads.fasta.gz"), optional: true, emit: reads

    script:
    // One minimap2 run per batch: the index (tens of GB) loads once. Read names are prefixed
    // <sample>:: so the scorer can split the stream back into samples.
    def pairs = [sample_ids, reads].transpose()
    def stream = pairs.collect { id, f ->
        "gzip -dc \"${f}\" | awk -v S='${id}' 'NR%4==1{sub(/^@/, \"@\" S \"::\")} {print}'"
    }.join('\n        ')
    def groups_arg = groups ? "--groups \"${groups}\"" : ""
    def export_arg = params.validation_export_reads.toString() == 'true' ? "--export_reads" : ""
    def rescue_arg = params.validation_group_rescue_shared.toString() == 'true' ? "--group_rescue_shared" : ""
    // Same rule as host depletion: with -ax sr, minimap2 pairs adjacent mate-named reads, so the
    // result would depend on whether mates arrive interleaved (BAM route) or not (FASTQ route).
    def frag = params.host_depletion_frag.toString() == 'no' ? '--frag=no' : ''
    """
    set -euo pipefail
    ${ToolVersions.record(task, params, 'minimap2 python')}
    {
        ${stream}
    } | minimap2 -ax sr ${frag} -t ${task.cpus} -p 0.99 -N ${params.validation_minimap_n} --secondary=yes "${index}" /dev/stdin 2> minimap2.log \\
      | python "${params.scripts}/validation_score.py" \\
            --samples "${sample_ids.join(',')}" \\
            --contigs "${contig_labels}" \\
            --species_table "${species_table}" \\
            ${groups_arg} \\
            --min_support ${params.validation_min_support} \\
            --min_confirmed ${params.validation_min_confirmed} \\
            --min_bins_ratio ${params.validation_min_bins_ratio} \\
            --min_identity ${params.validation_min_identity} \\
            --min_query_cov ${params.validation_min_query_cov} \\
            --min_unique_frac ${params.validation_min_unique_frac} \\
            --bins_reads ${params.validation_bins_reads} \\
            ${rescue_arg} \\
            ${export_arg}
    """
}

process applyValidationMask {
    label 'process_low'
    conda "${params.validation_env}"
    publishDir "${params.validation_dir}", mode: 'copy'

    input:
    path species_table
    path stats
    path groups
    val no_candidates

    // Digests of the helper scripts / references this task uses (Provenance.code/.data). A val
    // input, so editing a script or swapping a reference invalidates -resume for exactly the
    // dependent tasks; embedding it in the script text does NOT (verified 2026-09-23).
    val deps
    output:
    path("validated.species.tsv"), emit: species
    path("validated.genus.tsv"), emit: genus
    path("validation_matrix.tsv")
    path("validation_stats.all.tsv")
    path("validation_mask_report.tsv"), emit: report
    path("alignment_validation_status.tsv"), emit: status
    // Reviews S03-S05: species-level evidence only (NA = not established), status shares, group totals.
    path("validated.high_confidence.species.tsv"), emit: high_confidence
    path("validation_status_summary.tsv"), emit: status_summary
    path("validated.group_resolved.tsv"), emit: group_resolved

    script:
    def groups_arg = groups ? "--groups \"${groups}\"" : ""
    def stats_arg = no_candidates ? "--no-candidates" : "--stats ${stats}"
    """
    ${ToolVersions.record(task, params, 'python')}
    python "${params.scripts}/apply_validation_mask.py" \\
        --species_table "${species_table}" \\
        ${stats_arg} \\
        ${groups_arg}
    """
}

// Digests of the validation scripts, in the same order as the process inputs.
def validationDeps(List paths) {
    paths.collect { Provenance.code(it) }.join(';')
}

workflow ALIGNMENT_VALIDATION {
    take:
    VALIDATION_TABLE
    CLASSIFICATION_READS

    main:
    def groupsFile = params.validation_groups ? file(params.validation_groups, checkIfExists: true) : []
    def taxdb = params.validation_ref ? [] :
        file(params.validation_taxdb ?: "${params.kraken_db}/taxDB", checkIfExists: true)
    validationSpeciesList(VALIDATION_TABLE, taxdb, validationDeps(["${params.scripts}/validation_species_list.py", "${params.scripts}/validation_common.py", "${params.scripts}/count_tables.py", "${params.scripts}/build_validation_ref.py", "${params.scripts}/validation_ani.py", "${params.scripts}/validate_reference_bundle.py", "${params.scripts}/database_versions.py"]))
    def candidates = validationSpeciesList.out.species.filter { key, table -> key != 'no_candidates' }
    def noCandidates = validationSpeciesList.out.species.first().map { key, table -> key == 'no_candidates' }

    VALIDATION_REFERENCE(candidates)
    // Batches are cut from the samples SORTED by ID, not in arrival order (confirmed twice
    // on CRC50 2026-10-02/05): arrival order differs between runs, so the same samples formed different
    // batches, every alignForValidation cache key changed and -resume re-aligned the whole cohort.
    // Validation waits for the whole cohort anyway (its reference is built from the consensus table).
    def validationBatchSize = params.validation_batch_size.toString().toInteger()
    // Only samples that are columns of the species table are validated. Under
    // --sample_failure_strategy ignore a sample whose Bracken task failed still has host-depleted
    // reads; batched in, the scorer stopped on it ("not columns of ...", exit 1) and the strict
    // cohort step ended the run after hours of validation. Such a sample is named in the log here
    // and is failed_at_classification in the QC summary.
    VALIDATION_TABLE.first()
        .map { table -> table.withReader { it.readLine() }.tokenize('\t').drop(1).collect { it.trim() } as Set }
        .set { VALIDATION_TABLE_SAMPLES }
    CLASSIFICATION_READS
        .combine(VALIDATION_TABLE_SAMPLES)
        .branch { id, reads, columns ->
            in_table: id.toString() in columns
            absent: true
        }
        .set { VALIDATION_CANDIDATES }
    VALIDATION_CANDIDATES.absent.subscribe { id, reads, columns ->
        log.warn "Alignment validation: sample ${id} is not in the species table (its classification failed or was ignored); not validated"
    }
    VALIDATION_CANDIDATES.in_table
        .map { id, reads, columns -> tuple(id, reads) }
        .toSortedList { a, b -> a[0].toString() <=> b[0].toString() }
        .flatMap { all -> all.collate(validationBatchSize) }
        .map { batch -> tuple(batch.collect { it[0] }, batch.collect { it[1] }) }
        .set { VALIDATION_BATCHES }
    alignForValidation(VALIDATION_BATCHES, VALIDATION_REFERENCE.out.ref,
                       VALIDATION_TABLE.first(), groupsFile,
                       validationDeps(["${params.scripts}/validation_score.py", "${params.scripts}/validation_common.py", "${params.scripts}/count_tables.py"]))
    applyValidationMask(VALIDATION_TABLE, alignForValidation.out.stats.flatten().collect().ifEmpty([]), groupsFile, noCandidates,
                        validationDeps(["${params.scripts}/apply_validation_mask.py", "${params.scripts}/validation_common.py", "${params.scripts}/count_tables.py"]))

    emit:
    species = applyValidationMask.out.species
    genus = applyValidationMask.out.genus
    report = applyValidationMask.out.report
    status = applyValidationMask.out.status
}

process compareDecontamLevels {
    label 'process_low'
    conda "${params.validation_env}"
    publishDir "${params.validation_dir}", mode: 'copy'

    input:
    path species_final
    path genus_final

    // Digests of the helper scripts / references this task uses (Provenance.code/.data). A val
    // input, so editing a script or swapping a reference invalidates -resume for exactly the
    // dependent tasks; embedding it in the script text does NOT (verified 2026-09-23).
    val deps
    output:
    path("decontam_species_vs_genus.tsv")

    script:
    """
    ${ToolVersions.record(task, params, 'python')}
    python "${params.scripts}/compare_decontam_levels.py" \\
        --species_final "${species_final}" --genus_final "${genus_final}"
    """
}
