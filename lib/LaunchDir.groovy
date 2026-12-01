import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.Paths
import java.nio.file.StandardCopyOption

/**
 * pipeline_info/latest -> this launch's folder (review T04). Each launch writes its trace, report,
 * timeline, DAG, RUN_REPORT.txt and provenance record into pipeline_info/<launch_id>/; the link is
 * only a convenience for finding the newest one. It is replaced atomically (a temporary link moved
 * over the old one), so a reader never sees it missing, and two launches racing simply leave it on
 * whichever moved last. Nothing in the pipeline reads it. A --tracedir outside pipeline_info/ gets
 * no link. Failure to create it never stops a run.
 */
class LaunchDir {
    static String linkLatest(Object tracedir) {
        try {
            Path dir = Paths.get(tracedir.toString()).toAbsolutePath().normalize()
            Path parent = dir.parent
            if (parent == null || parent.fileName?.toString() != 'pipeline_info') return null
            Files.createDirectories(dir)
            Path tmp = parent.resolve(".latest.${UUID.randomUUID().toString().take(8)}")
            Files.createSymbolicLink(tmp, dir.fileName)
            Files.move(tmp, parent.resolve('latest'), StandardCopyOption.REPLACE_EXISTING, StandardCopyOption.ATOMIC_MOVE)
            return parent.resolve('latest').toString()
        } catch (Exception e) {
            return null
        }
    }
}
