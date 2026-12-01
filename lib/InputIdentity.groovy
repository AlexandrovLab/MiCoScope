import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.attribute.BasicFileAttributes

/**
 * One sequencing file, one sample (review T02).
 *
 * Unique sample IDs were enforced, but the same file could sit under two IDs (Tumor_001 and
 * Tumor_002 both pointing at A.bam), giving two identical profiles that inflate prevalence and
 * create pseudoreplicates. Files are compared by identity, not by the text in the sheet: the
 * resolved real path, and the filesystem's file key (device + inode) where it has one, so a
 * relative path, an absolute path and a symlink to the same file all count as one file, and
 * R1/R2 swapped across samples is caught. Only read inputs are checked; a shared CRAM reference
 * is expected and never compared. Distinct libraries from one patient (different files) pass.
 *
 * --allow_shared_inputs true turns the stop into a launch warning for deliberate technical
 * replicates; the parameter is recorded with every other parameter in the run record.
 * Kept out of main.nf: v1-parser 65,535-character limit on the workflow block.
 */
class InputIdentity {

    /** A stable identity for one file: file key when the filesystem has one, else the real path. */
    static String identity(Path p) {
        try {
            def real = p.toRealPath()
            def key = Files.readAttributes(real, BasicFileAttributes)?.fileKey()
            return key != null ? "key:${key}" : "path:${real}"
        } catch (UnsupportedOperationException | IOException e) {
            return "uri:${p.toUri()}"   // object stores (s3://, gs://): no real path or inode; compare the URI
        }
    }

    static String display(Path p) {
        try { return p.toRealPath().toString() } catch (UnsupportedOperationException | IOException e) { return p.toUri().toString() }
    }

    /**
     * rows: [sampleID, [Path, ...]] per sample. Returns null when no file is used twice, else a
     * message naming each shared file and the samples (or mates) that use it.
     */
    static String problem(List rows) {
        def owners = [:].withDefault { [] }
        def shown = [:]
        rows.each { row ->
            def id = row[0].toString()
            def files = row[1] instanceof Collection ? row[1] : [row[1]]
            files.eachWithIndex { f, i ->
                def p = f instanceof Path ? f : java.nio.file.Paths.get(f.toString())
                def k = identity(p)
                owners[k] << (files.size() > 1 ? "${id} (mate ${i + 1})" : id)
                shown.putIfAbsent(k, display(p))
            }
        }
        def shared = owners.findAll { k, ids -> ids.size() > 1 }
        if (!shared) return null
        return "The same input file is used more than once in the sample sheet: " +
               shared.collect { k, ids -> "${shown[k]} -> ${ids.join(', ')}" }.sort().join('; ') +
               ". Each sample needs its own sequencing file(s); for deliberate technical replicates " +
               "set --allow_shared_inputs true (recorded in the run record)."
    }
}
