import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.Paths
import java.security.MessageDigest

/**
 * Fingerprints for the things a task depends on but does not declare: helper scripts,
 * reference indexes, annotation files and databases.
 *
 * Nextflow hashes a task from its declared inputs and its rendered script. A
 * reference or helper referenced only as a path string inside the script is neither,
 * so rebuilding an index in place, or editing a helper, leaves every hash unchanged
 * and `-resume` reuses tasks that no longer correspond to the current code. These digests
 * reach each process as a `val deps` input, which IS part of the task hash (embedding
 * them in the script text is not: verified 2026-09-23).
 *
 * Two modes, because the inputs differ by orders of magnitude:
 *
 *   code(...)  content of every file, recursively. For the scripts directory -- 22
 *              files, under half a megabyte -- an edit must invalidate, and nothing
 *              else will catch it.
 *   data(...)  relative path, size and modification time of every entry down to three
 *              levels (a file rebuilt inside a database subdirectory, such
 *              as the HUMAnN ChocoPhlAn/UniRef trees, left the top level unchanged; the
 *              pangenome indexes have their own any-depth inventory, pangenome()). Content is never read:
 *              an 8.6 GB index cannot be hashed on every launch. A rebuilt file changes
 *              size or timestamp, which this sees; a byte-level edit that preserves
 *              both is not a failure mode any cheap check catches.
 *
 * A path that does not exist is treated as an index prefix -- Bowtie2 and minimap2
 * indexes are named `<prefix>.1.bt2`, `<prefix>.fna` and so on -- and the siblings
 * sharing that prefix are fingerprinted instead.
 */
class Provenance {

    /** Content of every file below `target`, recursively. For code, not for data. */
    /**
     * Build byproducts, which must not reach the digest.
     *
     * code() hashed everything under scripts/, including __pycache__ -- which is
     * gitignored, so the task hash depended on files that are not source at all. Running
     * any helper script rewrote a .pyc and invalidated all fifteen processes that carry
     * this digest, so a -resume after executing one script re-ran the entire cohort. At
     * 2,054 samples that is hours of compute for a byproduct. It also made the digest
     * non-reproducible across machines -- different interpreter versions or optimisation
     * levels write different .pyc -- which undermines the equivalence record exists
     * to provide.
     *
     * A changed reference or helper script invalidate the cache. A .pyc is
     * neither. Observed 2026-09-22: one regenerated .pyc cost a full cache miss.
     */
    private static boolean generated(File f) {
        def path = f.absolutePath
        return path.contains('/__pycache__/') ||
               path.contains('/.ipynb_checkpoints/') ||
               path.contains('/.git/') ||
               f.name.endsWith('.pyc') ||
               f.name.endsWith('.pyo') ||
               f.name == '.DS_Store'
    }

    static String code(Object target) {
        Path root = resolve(target)
        if (root == null) return 'unset'
        if (!Files.exists(root)) return missing(root)

        def digest = MessageDigest.getInstance('SHA-256')
        def files = []
        if (Files.isDirectory(root)) {
            root.toFile().eachFileRecurse { f ->
                if (f.isFile() && !generated(f)) files << f
            }
        } else {
            files << root.toFile()
        }
        files.sort { it.absolutePath }
        files.each { f ->
            digest.update(f.name.getBytes('UTF-8'))
            digest.update(f.bytes)
        }
        return "${short_(digest)}/content"
    }

    /** Relative path, size and mtime down to three levels. For references and databases. */
    static String data(Object target) {
        Path root = resolve(target)
        if (root == null) return 'unset'
        if (!Files.exists(root)) return prefix(root)

        def digest = MessageDigest.getInstance('SHA-256')
        def entries = Files.isDirectory(root) ? listing(root) : [describe(root)]
        entries.sort()
        entries.each { digest.update(it.getBytes('UTF-8')) }
        return "${short_(digest)}/meta"
    }

    /**
     * Full SHA-256 of one small file's content: the sample sheet and metadata table
     *. name/size/mtime is not enough for these -- editing one row of a sheet
     * can keep the size, and copying it resets the mtime. Only the digest is returned;
     * a file above `maxBytes` falls back to data(), which never reads content.
     */
    static String content(Object target, long maxBytes = 256L * 1024 * 1024) {
        Path root = resolve(target)
        if (root == null) return 'unset'
        if (!Files.exists(root)) return missing(root)
        if (Files.isDirectory(root) || Files.size(root) > maxBytes) return data(target)
        def digest = MessageDigest.getInstance('SHA-256')
        root.toFile().withInputStream { stream ->
            byte[] buffer = new byte[1 << 16]
            int n
            while ((n = stream.read(buffer)) > 0) digest.update(buffer, 0, n)
        }
        return "sha256:${digest.digest().encodeHex()}"
    }

    /**
     * The conda env specs: conda_envs/*.yml and conda_envs/lock/*, by content.
     * Deliberately not code(conda_envs/): that would also hash the build logs and the
     * unused/ ymls, so a new build log would read as a changed environment.
     */
    static String specs(Object target) {
        Path root = resolve(target)
        if (root == null) return 'unset'
        if (!Files.isDirectory(root)) return missing(root)
        def files = []
        root.toFile().eachFile { f -> if (f.isFile() && f.name.endsWith('.yml')) files << f }
        def lock = root.resolve('lock').toFile()
        if (lock.isDirectory()) lock.eachFile { f -> if (f.isFile() && !generated(f)) files << f }
        if (!files) return missing(root)
        files.sort { it.absolutePath }
        def digest = MessageDigest.getInstance('SHA-256')
        files.each { f ->
            digest.update(root.relativize(f.toPath()).toString().getBytes('UTF-8'))
            digest.update(f.bytes)
        }
        return "${short_(digest)}/content"
    }

    // ---- internals ----

    private static Path resolve(Object target) {
        if (target == null) return null
        String text = target.toString().trim()
        return text ? Paths.get(text) : null
    }

    /** Siblings sharing a basename prefix: how multi-file indexes are named. */
    private static String prefix(Path root) {
        Path parent = root.getParent()
        String base = root.getFileName().toString()
        if (parent == null || !Files.exists(parent)) return missing(root)

        def siblings = []
        parent.toFile().eachFile { f -> if (f.name.startsWith(base)) siblings << describe(f.toPath()) }
        if (!siblings) return missing(root)

        def digest = MessageDigest.getInstance('SHA-256')
        siblings.sort()
        siblings.each { digest.update(it.getBytes('UTF-8')) }
        return "${short_(digest)}/prefix"
    }

    /**
     * The pangenome indexes, in the order mapping applies them (review T15): `target` itself when it
     * is a file, else every regular file named *.mmi below it at ANY depth, sorted by path relative
     * to it. mapReads maps against exactly this list, the launch check requires it to be non-empty
     * and pangenome() fingerprints it, so the three can no longer disagree (the fingerprint used to
     * stop three levels down while mapping searched every level).
     */
    static List<Path> pangenomeIndexes(Object target) {
        Path root = resolve(target)
        if (root == null || !Files.exists(root)) return []
        if (!Files.isDirectory(root)) return [root]
        def found = []
        def stream = Files.walk(root)
        try {
            stream.iterator().each { Path p ->
                if (Files.isRegularFile(p) && p.fileName.toString().endsWith('.mmi')) found << p
            }
        } finally {
            stream.close()
        }
        return found.sort { a, b -> root.relativize(a).toString() <=> root.relativize(b).toString() }
    }

    /**
     * Fingerprint of the pangenome index inventory: relative path, size and mtime of each index
     * pangenomeIndexes() returns, in order. Adding, removing, renaming, reordering or rebuilding
     * an index at any depth changes it; unrelated files beside the indexes do not.
     */
    static String pangenome(Object target) {
        Path root = resolve(target)
        if (root == null) return 'unset'
        if (!Files.exists(root)) return missing(root)
        def digest = MessageDigest.getInstance('SHA-256')
        Path base = Files.isDirectory(root) ? root : root.parent
        pangenomeIndexes(root).each { p ->
            digest.update("${base.relativize(p)}:${describe(p)}\n".toString().getBytes('UTF-8'))
        }
        return "${short_(digest)}/mmi"
    }

    private static List<String> listing(Path dir) {
        def entries = []
        def stream = Files.walk(dir, 3)
        try {
            stream.iterator().each { Path p ->
                if (p != dir) entries << "${dir.relativize(p)}:${describe(p)}".toString()
            }
        } finally {
            stream.close()
        }
        return entries
    }

    private static String describe(Path p) {
        def file = p.toFile()
        long size = file.isDirectory() ? -1L : file.length()
        return "${file.name}:${size}:${file.lastModified()}"
    }

    private static String missing(Path root) {
        return "absent(${root.getFileName()})"
    }

    private static String short_(MessageDigest digest) {
        return digest.digest().encodeHex().toString().substring(0, 12)
    }
}
