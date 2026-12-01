import groovy.json.JsonOutput
import groovy.json.JsonSlurper
import java.nio.channels.FileChannel
import java.nio.file.Files
import java.nio.file.LinkOption
import java.nio.file.Path
import java.nio.file.Paths
import java.nio.file.StandardCopyOption
import java.nio.file.StandardOpenOption
import java.security.MessageDigest

/** Own stage publications for one session and keep their previous files out of a resumed run. */
class RunPublication {
    private static final String CONTROL = '.micoscope-publication'
    private static final List TARGETS = [
        'unmapped_bam_dir', 'mapped_reads_dir', 'fastqc_dir', 'multiqc_dir', 'qc_summary_dir',
        'krakenuniq_bracken_dir', 'metaphlan4_dir', 'humann3_dir', 'consensus_taxa_dir',
        'decontam_dir', 'batch_corr_dir', 'validation_dir',
    ]
    private static final List PER_LAUNCH = ['launch_id', 'tracedir']
    private final Map<Path, List<Path>> targets
    private final List<FileChannel> locks = []
    private final String attempt

    private RunPublication(Map<Path, List<Path>> targets, String runName) {
        this.targets = targets
        this.attempt = "${runName}-${UUID.randomUUID()}".toString()
    }

    static RunPublication open(Map params, Object sessionId, String runName) {
        final Path out = canonical(params.outdir)
        final List<Path> outputs = TARGETS.findAll { params.containsKey(it) && params[it] }
            .collect { canonical(params[it]) }.unique()
        final List<Path> external = outputs.findAll { !it.startsWith(out) }
        if (external.any { out.startsWith(it) }) {
            throw new IllegalArgumentException('A stage output directory cannot contain the main output directory')
        }
        final List<Path> owners = [out] + external.findAll { dir ->
            !external.any { parent -> parent != dir && dir.startsWith(parent) }
        }
        final Map<Path, List<Path>> targets = [:]
        owners.sort { it.toString() }.each { owner ->
            targets[owner] = outputs.findAll { it.startsWith(owner) }
        }
        // launch_id and the tracedir built from it are new on every launch (per-launch execution
        // records, review T04); they say where this launch's trace goes, not what it computes, so a
        // same-setting -resume must not see them as changed settings.
        def settings = new TreeMap(params.findAll { key, value -> !(key.toString() in PER_LAUNCH) }
            .collectEntries { key, value -> [(key.toString()): value?.toString()] })
        def inputs = ['sample', 'metadata_file', 'consensus_otu_table', 'decontam_otu_table']
            .findAll { params.containsKey(it) && params[it] }
            .collectEntries { key -> [(key): Provenance.content(params[key]) ?: Provenance.data(params[key])] }
        def identity = [
            session: sessionId.toString(),
            params_sha256: MessageDigest.getInstance('SHA-256').digest(
                JsonOutput.toJson(settings).getBytes('UTF-8')).encodeHex().toString(),
            inputs: inputs,
        ]
        def publication = new RunPublication(targets, runName)
        try {
            publication.begin(identity)
            return publication
        } catch (Exception e) {
            publication.close()
            throw e
        }
    }

    private void begin(Map identity) {
        Map<Path, Map> previous = [:]
        targets.each { owner, dirs ->
            def meta = owner.resolve(CONTROL)
            if (Files.isSymbolicLink(meta)) {
                throw new IllegalStateException("Unexpected symbolic link for MiCoScope publication records: ${meta}")
            }
            Files.createDirectories(meta)
            def channel = FileChannel.open(meta.resolve('lock'), StandardOpenOption.CREATE, StandardOpenOption.WRITE)
            locks.add(channel)
            if (channel.tryLock() == null) {
                throw new IllegalStateException("Another MiCoScope run is publishing to ${owner}")
            }
            def assigned = read(meta.resolve('owner.json'))
            if (assigned != null && assigned != identity) {
                throw new IllegalStateException("MiCoScope output directory belongs to another run or its inputs changed. Use a different output directory: ${owner}")
            }
            Map recorded = read(meta.resolve('manifest.json'))?.files ?: [:]
            Map found = inventory(owner, dirs)
            if (found.any { path, stamp -> recorded[path] != stamp } || (assigned == null && found)) {
                throw new IllegalStateException("Untracked or modified files are present in the MiCoScope output directory. Use a different output directory: ${owner}")
            }
            previous[owner] = found
        }
        previous.each { owner, files ->
            def meta = owner.resolve(CONTROL)
            def destination = meta.resolve('quarantine').resolve(attempt)
            if (files) {
                Files.createDirectories(destination)
                Files.copy(meta.resolve('manifest.json'), destination.resolve('manifest.json'))
            }
            files.keySet().each { relative ->
                def archived = destination.resolve('files').resolve(relative)
                Files.createDirectories(archived.parent)
                Files.move(owner.resolve(relative), archived)
            }
            if (!Files.exists(meta.resolve('owner.json'))) write(meta.resolve('owner.json'), identity)
        }
    }

    void finish(boolean success) {
        targets.each { owner, dirs ->
            write(owner.resolve(CONTROL).resolve('manifest.json'), [
                attempt: attempt, status: success ? 'completed' : 'failed', files: inventory(owner, dirs),
            ])
        }
    }

    void close() {
        locks.reverseEach { it.close() }
    }

    private static Path canonical(Object value) {
        def path = Paths.get(value.toString()).toAbsolutePath().normalize()
        if (Files.exists(path)) return path.toRealPath()
        return canonical(path.parent).resolve(path.fileName)
    }

    private static Map inventory(Path owner, List<Path> dirs) {
        Map files = new TreeMap()
        dirs.each { scan(owner, it, files) }
        return files
    }

    private static void scan(Path owner, Path path, Map files) {
        if (path == owner.resolve(CONTROL) || !Files.exists(path, LinkOption.NOFOLLOW_LINKS)) return
        if (Files.isDirectory(path, LinkOption.NOFOLLOW_LINKS)) {
            Files.list(path).withCloseable { children -> children.forEach { scan(owner, it, files) } }
        } else if (Files.isRegularFile(path, LinkOption.NOFOLLOW_LINKS)) {
            files[owner.relativize(path).toString()] = [
                bytes: Files.size(path), modified: Files.getLastModifiedTime(path).toString(),
            ]
        } else {
            throw new IllegalStateException("Unexpected file type in a MiCoScope output directory: ${path}")
        }
    }

    private static Map read(Path path) {
        Files.exists(path) ? (Map) new JsonSlurper().parseText(Files.readString(path)) : null
    }

    private static void write(Path path, Map value) {
        def temporary = Files.createTempFile(path.parent, '.manifest-', '.json')
        Files.writeString(temporary, JsonOutput.prettyPrint(JsonOutput.toJson(value)) + "\n")
        Files.move(temporary, path, StandardCopyOption.ATOMIC_MOVE, StandardCopyOption.REPLACE_EXISTING)
    }
}
