/**
 * Which MetaPhlAn database, index and environment this launch uses.
 *
 * Primary profile: always the configured database (--metaphlan_db; vJan26 on TSCC) and its
 * MetaPhlAn version. It is the only MetaPhlAn input to consensus, the merged tables and every
 * taxonomic output, whether or not HUMAnN runs (review D05/S28, 26 Nov 2026).
 *
 * HUMAnN profile: HUMAnN 3.9 refuses profiles from databases newer than vJun23 ("not generated
 * with the database version v3 or vJun23"; probed 23 Nov 2026). When functional profiles are
 * requested (--skip_humann3 false) and the primary index is newer, a SEPARATE MetaPhlAn run on
 * --metaphlan_db_vjun23 with MetaPhlAn 4.1 makes the profile HUMAnN reads. That profile feeds
 * HUMAnN only. When the primary index is already vJun23-era, HUMAnN reuses the primary profile.
 *
 * --metaphlan_index (default auto: the single mpa_*.pkl in the directory) and --metaphlan4_env
 * apply to the primary profile; the HUMAnN profile always takes its index from the single
 * mpa_*.pkl in --metaphlan_db_vjun23. Every method is pure over params and the database
 * directory listing; modules and main.nf call the same methods, so the launch check, the tasks
 * and the run record cannot disagree.
 */
class Mpa {

    /** --skip_humann3 false, in either the Boolean (24.10) or String (26.x) form. */
    static boolean humannRequested(Map params) {
        def v = params.skip_humann3
        return v == false || v?.toString() == 'false'
    }

    /** Profiles from this index are accepted by HUMAnN 3.9. */
    static boolean humannCompatible(String index) {
        return index != null && (index.contains('vJun23') || index.startsWith('mpa_v3'))
    }

    static boolean autoIndex(Map params) {
        return params.metaphlan_index == null || params.metaphlan_index.toString() == 'auto'
    }

    /** The single mpa_*.pkl in dir, without .pkl; null when there is none or more than one. */
    static String detect(Object dir) {
        if (dir == null) return null
        def d = new File(dir.toString())
        if (!d.isDirectory()) return null
        def pkls = (d.listFiles()?.toList() ?: []).findAll { it.isFile() && it.name ==~ /mpa_.*\.pkl/ }
        return pkls.size() == 1 ? pkls[0].name[0..-5] : null
    }

    /** MetaPhlAn version for an index: 4.1 for v3/vJun23-era indexes, 4.2 otherwise. */
    static String envFor(Map params, String idx) {
        return humannCompatible(idx) ? params.metaphlan41_env.toString() : params.metaphlan42_env.toString()
    }

    // ---- primary profile: consensus and every taxonomic output ----

    /** The database directory the primary MetaPhlAn run reads. */
    static String dbDir(Map params) {
        return params.metaphlan_db?.toString()
    }

    /** The index name inside dbDir(). */
    static String index(Map params) {
        return autoIndex(params) ? detect(dbDir(params)) : params.metaphlan_index.toString()
    }

    /** The conda env spec of the primary run, unless --metaphlan4_env sets it explicitly. */
    static String env(Map params) {
        def explicit = params.metaphlan4_env?.toString()
        if (explicit && explicit != 'auto') return explicit
        return envFor(params, index(params))
    }

    // ---- HUMAnN profile: functional profiling only ----

    /** True when HUMAnN needs its own MetaPhlAn run because the primary index is too new. */
    static boolean separateHumannProfile(Map params) {
        return humannRequested(params) && !humannCompatible(index(params))
    }

    static String humannDbDir(Map params) {
        return separateHumannProfile(params) ? params.metaphlan_db_vjun23?.toString() : dbDir(params)
    }

    static String humannIndex(Map params) {
        return separateHumannProfile(params) ? detect(humannDbDir(params)) : index(params)
    }

    static String humannEnv(Map params) {
        return separateHumannProfile(params) ? envFor(params, humannIndex(params)) : env(params)
    }

    /** null when consistent, else the message main.nf stops the launch with. */
    static String check(Map params) {
        def dir = dbDir(params)
        def idx = index(params)
        if (idx == null)
            return "--metaphlan_index auto: ${dir} must hold exactly one mpa_*.pkl; " +
                   "pass --metaphlan_index to choose one"
        if (dir && new File(dir).isDirectory() && !new File(dir, "${idx}.pkl").exists())
            return "MetaPhlAn database ${dir} has no ${idx}.pkl (check --metaphlan_index)"
        if (separateHumannProfile(params)) {
            def hdir = params.metaphlan_db_vjun23?.toString()
            if (!hdir)
                return "--skip_humann3 false needs a vJun23-era MetaPhlAn database for HUMAnN 3.9: set " +
                       "--metaphlan_db_vjun23 (the primary index '${idx}' is newer). The primary profile " +
                       "is unchanged; this database is used only for the profile HUMAnN reads"
            def hidx = humannIndex(params)
            if (hidx == null)
                return "--metaphlan_db_vjun23: ${hdir} must hold exactly one mpa_*.pkl"
            if (!humannCompatible(hidx))
                return "--metaphlan_db_vjun23 holds '${hidx}', which HUMAnN 3.9 does not accept " +
                       "(it needs a vJun23-era or v3 database)"
        }
        return null
    }

    /** One line for the launch log. */
    static String describe(Map params) {
        def line = "MetaPhlAn: ${index(params)} in ${dbDir(params)}"
        if (separateHumannProfile(params))
            line += "; HUMAnN profile (separate run, functional profiling only): " +
                    "${humannIndex(params)} in ${humannDbDir(params)}"
        return line
    }
}
