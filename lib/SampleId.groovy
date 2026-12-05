/**
 * The rule every sample ID must meet, on every input route (review T12).
 *
 * IDs name files, folders and command arguments throughout the pipeline (FastQC links, HUMAnN's
 * --output-basename, per-sample publish folders). A leading '-' turns such a name into an option
 * ("--help" would reach a tool as its help flag), and a leading '.' makes a hidden or relative-dot
 * name. So the first character must be a letter or digit, the rest letters, digits, '.', '_' or
 * '-', at most 128 characters. Ordinary TCGA barcodes, Hartwig and lab IDs all meet it.
 */
class SampleId {
    static final int MAX_LENGTH = 128
    static final String RULE = "start with a letter or digit, then only letters, digits, '.', '_' or '-', at most ${MAX_LENGTH} characters"

    /** null when ID is valid, else the reason. */
    static String problem(Object id) {
        def s = id == null ? '' : id.toString()
        if (!s) return "Sample ID is empty"
        if (s.length() > MAX_LENGTH) return "Sample ID '${s.take(40)}...' is ${s.length()} characters; IDs must ${RULE}"
        if (!(s ==~ /[A-Za-z0-9][A-Za-z0-9._-]*/)) return "Sample ID '${s}' is not allowed; IDs must ${RULE}"
        return null
    }
}
