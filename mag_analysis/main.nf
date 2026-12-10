#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

// ============================================================================
// Dana MAG Analysis Pipeline - Nextflow DSL2
// ============================================================================
//
// Technology-agnostic downstream analysis pipeline for metagenome-assembled
// genomes (MAGs). Accepts a pre-computed assembly + depth table (+ optional
// BAMs) from any assembler (nanopore_assembly, illumina_assembly, or external).
//
// Runs binning (7 binners + 3 consensus), annotation, taxonomy, metabolic
// profiling, mobile genetic element detection, eukaryotic analysis, ecosystem
// services mapping, phylogenetics, and interactive visualization.
//
// Usage:
//   nextflow run main.nf --assembly /path/to/assembly.fasta \
//       --depths /path/to/depths.txt [options] -resume
//
// ============================================================================

// ============================================================================
// Help message
// ============================================================================

def helpMessage() {
    log.info """
    =========================================
     Dana MAG Analysis Pipeline
     https://github.com/rec3141/danaSeq
    =========================================

    Usage:
      nextflow run main.nf --assembly FILE --depths FILE [options] -resume

    Required:
      --assembly FILE    Path to assembly FASTA (e.g. assembly.fasta)
      --depths FILE      Path to MetaBAT2-format depth table (e.g. depths.txt)
      --outdir DIR       Output directory [default: results]

    Optional inputs:
      --bam_dir DIR      Directory containing *.sorted.bam + *.sorted.bam.bai files
                         (needed for BAM-based binners: SemiBin2, LorBin, COMEBin)
      --tnf FILE         Path to tetranucleotide frequency table (for viz t-SNE/UMAP)
      --assembly_info FILE  Assembler metadata (for viz)

    Caching:
      --store_dir DIR    Persistent cache directory (storeDir)

    Binning:
      --run_semibin      Include SemiBin2 (needs --bam_dir) [default: false]
      --run_maxbin       Include MaxBin2 [default: false]
      --run_lorbin       Include LorBin (needs --bam_dir) [default: false]
      --run_comebin      Include COMEBin (needs --bam_dir) [default: false]
      --comebin_on_cpu   Run COMEBin when no GPU is visible; otherwise it is skipped,
                         since on CPU it takes days on a co-assembly [default: false]
      --binners_only     Run the selected binners and stop: no DAS Tool, Binette,
                         MAGScoT or CheckM2. For running the binners on a GPU node
                         ahead of a full run that shares --store_dir [default: false]
      --run_vamb         Include VAMB [default: false]
      --run_vamb_tax     Include taxonomy-guided VAMB (needs --run_sendsketch and --sendsketch_address) [default: false]
      --run_binette      Run Binette consensus (needs --checkm2_db) [default: false]
      --run_magscot      Run MAGScoT consensus [default: false]
      --run_derep        Dereplicate consensus bins with galah (needs --checkm2_db)
                         [default: false]

    Annotation:
      --annotator STR    'prokka', 'bakta', or 'none' [default: bakta]

    Taxonomy:
      --run_kaiju, --run_kraken2, --run_sendsketch, --run_rrna

    MGE detection:
      --run_genomad, --run_checkv, --run_integronfinder, --run_islandpath,
      --run_macsyfinder, --run_defensefinder
      --run_mge_annotate (needs --run_genomad; annotates consensus bins, never changes them)
      --mge_alt_export --mge_export_min_plasmid_score X --mge_export_min_virus_score Y [--mge_rescue_unbinned]

    Metabolic profiling:
      --run_metabolism, --run_antismash, --run_ecossdb
      --protein_db_dir DIR  Protein reference DBs searched with the annotation proteins
                           (needs --run_metabolism): one subdir per DB holding
                           <name>.hmm (hmmsearch) and/or <name>.dmnd (DIAMOND blastp),
                           an optional <name>.genes.tsv catalogue and <name>.opts
                           cutoff, e.g. CANT-HYD, HADEG, TIGRFAM. Same layout as
                           nanopore_live --pollutant_dbs.
      --hmm_cut STR        Default hmmsearch cutoff: tc|ga|nc or an E-value [default: tc]
      --protein_db_opts STR  Default DIAMOND cutoffs [default: id=50,qcov=50,scov=50,evalue=1e-5]
      --protein_db_chunk N   Proteins per parallel hmmsearch job; 0 = one search [default: 50000]
      --protein_db_cpus N    CPUs for each protein DB search [default: --medium_cpus]
      --metacyc_db DIR     Licensed MetaCyc flat files (download-databases.sh --metacyc);
                           MetaCyc pathways per MAG are skipped without it (Bakta only)
      --metacyc_refs DIR   Open references for MetaCyc pathways (download-databases.sh --metacyc-refs)
      --metacyc_taxonomy S Taxonomic ranges from gtdbtk | sendsketch | none [default: gtdbtk;
                           sendsketch is used when GTDB-Tk is off]
      --metacyc_cpus N     CPUs for its DIAMOND search [default: --medium_cpus]

    Eukaryotic:
      --run_eukaryotic, --run_metaeuk, --run_marferret

    Quality & Phylogenetics:
      --checkm2_db, --run_gtdbtk, --gtdbtk_db

    Visualization:
      --run_viz          Build interactive dashboard [default: false]

    Shortcut:
      --all              run-mag-analysis.sh only: expands to every --run_* flag (still requires DB paths)

    """.stripIndent()
}

// Resolve the effective annotator from params. Defined as a function so it can
// be called from inside the entry workflow under strict syntax — top-level
// `def x = ...` assignments don't propagate across function boundaries.
def resolveAnnotator() {
    return params.annotator ?:
        (params.run_bakta ? 'bakta' : (params.run_prokka ? 'prokka' : 'none'))
}

// COMEBin on CPU runs for days on a co-assembly (and has failed there), so it
// runs only where a GPU is visible unless --comebin_on_cpu. A result already
// in --store_dir, built from the current inputs (store_key), can supply the outputs when the
// BAM inputs are available.
def runComebin(String store_key) {
    if (!params.run_comebin) return false
    if (!params.bam_dir) {
        log.warn "COMEBin skipped: --bam_dir is required."
        return false
    }
    if (!files("${params.bam_dir}/*.sorted.bam")) {
        log.warn "COMEBin skipped: no *.sorted.bam files in ${params.bam_dir}."
        return false
    }
    if (params.store_dir) {
        def stored = file("${params.store_dir}/binning/comebin")
        def assignments = stored.resolve('comebin_bins.tsv')
        if (storeMatches('binning/comebin', store_key)) {
            if (assignments.size() == 0 && !stored.resolve('status.tsv').isFile()) {
                log.warn "COMEBin cached no result: empty assignment table without a recorded reason in ${stored}."
            }
            return true
        }
        // A stored result from other inputs, or incomplete, is moved aside after the run's checks.
        storeAfterChecks('binning/comebin', store_key)
    }
    if (params.comebin_on_cpu || gpuVisible()) return true
    log.warn "COMEBin skipped: no GPU visible (--gpu ${params.gpu}). Run it where one is, or pass --comebin_on_cpu true."
    return false
}

// Protein reference DBs under --protein_db_dir for one search method (ext 'hmm'
// or 'dmnd'): [ [dbname, dbfile, annot_path_or_NONE, cutoff_opts], ... ], one
// entry per <sub>/<sub>.<ext>. Cutoff: <name>.opts beside the DB file, else the
// catalogue's per-target thresholds (hmm, when <name>.genes.tsv has a
// `threshold` column), else the default. Matches nanopore_live's
// protein_db_entries, so a DB directory gives the same hits in both pipelines.
def proteinDbEntries(String ext, String default_opts) {
    if (!params.protein_db_dir) return []
    def root = file(params.protein_db_dir)
    if (!root.isDirectory()) error "ERROR: --protein_db_dir is not a directory: ${params.protein_db_dir}"
    def entries = []
    root.listFiles().findAll { it.isDirectory() }.sort { it.name }.each { sub ->
        def f = file("${sub}/${sub.name}.${ext}")
        if (!f.exists()) return
        def annot = file("${sub}/${sub.name}.genes.tsv")
        def optsf = file("${sub}/${sub.name}.opts")
        def opts  = default_opts
        if (optsf.exists()) {
            opts = optsf.text.readLines().find { it.trim() && !it.trim().startsWith('#') }?.trim() ?: default_opts
        } else if (ext == 'hmm' && annot.exists() && annot.readLines()[0].split('\t').contains('threshold')) {
            opts = 'catalogue'
        }
        entries << [ sub.name, f, annot.exists() ? annot.toString() : 'NONE', opts ]
    }
    return entries
}

// MetaCyc pathways need both reference dirs and Bakta's annotation TSV. Returns whether the
// step runs, logging one line saying why when it does not.
def metacycEnabled(String annotator) {
    if (!params.run_metabolism || annotator == 'none') return false
    if (!params.metacyc_db) {
        log.info "MetaCyc pathways skipped: no --metacyc_db (licensed MetaCyc; see download-databases.sh --metacyc)."
        return false
    }
    def missing = ['pathways.dat', 'reactions.dat', 'classes.dat'].findAll { !file("${params.metacyc_db}/${it}").exists() }
    if (missing) {
        log.warn "MetaCyc pathways skipped: ${params.metacyc_db} lacks ${missing.join(', ')} (install with download-databases.sh --metacyc)."
        return false
    }
    if (!params.metacyc_refs || !file("${params.metacyc_refs}/seqref/seqref.dmnd").exists()) {
        log.warn "MetaCyc pathways skipped: no open references at --metacyc_refs ${params.metacyc_refs ?: '(unset)'} (download-databases.sh --metacyc-refs)."
        return false
    }
    if (annotator != 'bakta') {
        log.warn "MetaCyc pathways skipped: they read Bakta's annotation TSV (--annotator bakta)."
        return false
    }
    return true
}

// SHA-256 over the content of every file in the given bin directories, independent of the
// order the directories arrive in.
def fastaDirsDigest(dirs) {
    def perDir = (dirs instanceof List ? dirs : [dirs]).collect { d ->
        // Resolve the root (a stored bin directory can be a symlink) and follow links inside it.
        def root = (d as java.nio.file.Path).toRealPath()
        def md = java.security.MessageDigest.getInstance('SHA-256')
        def fs = []
        java.nio.file.Files.walk(root, java.nio.file.FileVisitOption.FOLLOW_LINKS).withCloseable { st ->
            st.filter { java.nio.file.Files.isRegularFile(it) }.forEach { fs << it }
        }
        def buf = new byte[1 << 16]
        fs.sort { root.relativize(it).toString() }.each { f ->
            md.update(root.relativize(f).toString().getBytes('UTF-8'))
            md.update((byte) 0)
            java.nio.file.Files.newInputStream(f).withCloseable { ins ->
                int n
                while ((n = ins.read(buf)) > 0) md.update(buf, 0, n)
            }
            md.update((byte) 0)
        }
        md.digest().encodeHex().toString()
    }.sort()
    return java.security.MessageDigest.getInstance('SHA-256').digest(perDir.join('\n').getBytes('UTF-8')).encodeHex().toString()
}

// The CheckM2 DIAMOND database file under --checkm2_db (Binette declares it as an input).
def checkm2Dmnd() {
    def found = files("${params.checkm2_db}/**.dmnd")
    if (!found) error "No .dmnd file found under --checkm2_db ${params.checkm2_db}"
    return found.sort { it.toString() }[0]
}

// Store keys for the binners and CheckM2.
//
// storeDir skips a task whenever its declared outputs exist in the store, without looking at
// the inputs. Each binner and CHECKM2 therefore takes a key, a SHA-256 over the content of its
// inputs, its parameters, its conda environment spec and its process source, and writes it to
// store_key.txt beside its outputs. Before the task is created, freshStore() compares the key
// with the stored one; a store built from other inputs (or holding no key) is moved aside to
// <store>.stale so the task reruns. The key is also a task input, so -resume without
// --store_dir reruns on the same changes.
storeDigests = new java.util.concurrent.ConcurrentHashMap()

def sha256Hex(String s) {
    return java.security.MessageDigest.getInstance('SHA-256').digest(s.getBytes('UTF-8')).encodeHex().toString()
}

// SHA-256 of a file's bytes, at most once per file per run. A missing file digests as
// 'missing' so the channel that reads it reports the error.
def fileContentDigest(f) {
    def p = (f as java.nio.file.Path)
    if (!java.nio.file.Files.isRegularFile(p)) return 'missing'
    def real = p.toRealPath()
    return storeDigests.computeIfAbsent("content:${real}".toString()) { k ->
        def md = java.security.MessageDigest.getInstance('SHA-256')
        def buf = new byte[1 << 16]
        java.nio.file.Files.newInputStream(real).withCloseable { ins ->
            int n
            while ((n = ins.read(buf)) > 0) md.update(buf, 0, n)
        }
        md.digest().encodeHex().toString()
    }
}

// Digest of every file a path or glob names, in name order.
def pathsDigest(pattern) {
    def fs = files(pattern.toString()).sort { it.toString() }
    return sha256Hex(fs.collect { "${it.name}\t${fileContentDigest(it)}" }.join('\n'))
}

// A large file keyed on its name, size and the bytes of its first and last MiB, without
// reading it in full (BAMs, the CheckM2 DIAMOND database).
def sampledDigest(f) {
    def p = (f as java.nio.file.Path).toRealPath()
    def size = java.nio.file.Files.size(p)
    def md = java.security.MessageDigest.getInstance('SHA-256')
    def window = 1L << 20
    java.nio.channels.FileChannel.open(p).withCloseable { ch ->
        [[0L, Math.min(window, size)], [Math.max(0L, size - window), size]].each { range ->
            def bb = java.nio.ByteBuffer.allocate((int) (range[1] - range[0]))
            long pos = range[0]
            while (bb.hasRemaining() && ch.read(bb, pos + bb.position()) > 0) { }
            md.update(bb.array(), 0, bb.position())
        }
    }
    return "${p.fileName}\t${size}\t${md.digest().encodeHex()}".toString()
}

// The sorted BAMs under --bam_dir, each sampled (sampledDigest): reading every BAM in full
// on each run would take minutes to hours.
def bamsDigest(String dir) {
    return sha256Hex(files("${dir}/*.sorted.bam").sort { it.name }.collect { sampledDigest(it) }.join('\n'))
}

// The one CheckM2 DIAMOND file CHECKM2 uses: --checkm2_db itself, or the first .dmnd under it.
def checkm2DmndFile() {
    return file(params.checkm2_db).isDirectory() ? checkm2Dmnd() : file(params.checkm2_db, checkIfExists: true)
}

// The text of one process definition in modules/binning.nf, so a change to its script reruns it.
def processSourceDigest(String name) {
    def text = file("${projectDir}/modules/binning.nf").text
    def m = (text =~ /(?m)^process\s+${name}\s*\{/)
    if (!m.find()) error "Process ${name} not found in modules/binning.nf"
    int depth = 0
    for (int i = m.end() - 1; i < text.length(); i++) {
        def c = text.substring(i, i + 1)
        if (c == '{') depth++
        else if (c == '}' && --depth == 0) return sha256Hex(text.substring(m.start(), i + 1))
    }
    error "Unbalanced braces in process ${name} of modules/binning.nf"
}

// The conda spec a process's environment is built from (envs/merged/<name>.yml, else envs/<name>.yml).
def envDigest(String name) {
    for (f in ["${projectDir}/envs/merged/${name}.yml", "${projectDir}/envs/${name}.yml"]) {
        if (file(f).exists()) return fileContentDigest(file(f))
    }
    return 'none'
}

def storeKey(String proc, String env, List inputs) {
    return sha256Hex(([proc, processSourceDigest(proc), envDigest(env)] + inputs.collect { it.toString() }).join('\n'))
}

// Delete a file tree without following symbolic links (a link is removed, never its target).
def deleteTree(java.nio.file.Path root) {
    def paths = []
    java.nio.file.Files.walk(root).withCloseable { st -> st.forEach { paths << it } }
    paths.sort { -it.nameCount }.each { java.nio.file.Files.delete(it) }
}

// Whether a stored result is complete: CheckM2 needs its report; a binner needs its
// assignment table and a FASTA in bins/ for every bin the table names. VAMB and taxVAMB may
// store clusters with no FASTA at all (every bin below --minfasta), so for them an empty bins/
// also passes.
def storeComplete(java.nio.file.Path dir) {
    def F = java.nio.file.Files
    def tool = dir.fileName.toString()
    if (tool == 'checkm2') return F.isRegularFile(dir.resolve('quality_report.tsv'))
    def tsv = dir.resolve("${tool}_bins.tsv")
    def bins = dir.resolve('bins')
    if (!F.isRegularFile(tsv) || !F.isDirectory(bins)) return false
    def fastas = (bins.toFile().list() ?: []).findAll { it.endsWith('.fa') } as Set
    if (tool.startsWith('vamb') && !fastas) return true
    def named = tsv.readLines().collect { it.split('\t') }.findAll { it.size() > 1 }.collect { it[1].trim() } as Set
    return named.every { fastas.contains("${it}.fa".toString()) }
}

// Whether --store_dir/<sub> holds a complete result built with this key.
def storeMatches(String sub, String key) {
    if (!params.store_dir) return false
    def dir = file("${params.store_dir}/${sub}") as java.nio.file.Path
    def stamp = dir.resolve('store_key.txt')
    return java.nio.file.Files.isRegularFile(stamp) && stamp.text.trim() == key && storeComplete(dir)
}

// Keep the store at --store_dir/<sub> only if it is complete and was built with this key;
// otherwise move it to <sub>.stale (an earlier .stale is deleted, with a warning), so storeDir
// finds no outputs and the task reruns. Moving a symlinked store (seed-store-dir.sh) moves the
// link, never the results it points to. -preview never changes the store.
def freshStore(String sub, String key) {
    if (!params.store_dir || workflow.preview) return key
    def nofollow = java.nio.file.LinkOption.NOFOLLOW_LINKS
    def dir = file("${params.store_dir}/${sub}") as java.nio.file.Path
    if (!java.nio.file.Files.exists(dir, nofollow)) return key
    if (storeMatches(sub, key)) return key
    def stamp = dir.resolve('store_key.txt')
    def stored = java.nio.file.Files.isRegularFile(stamp) ? stamp.text.trim() : null
    def stale = dir.resolveSibling("${dir.fileName}.stale")
    if (java.nio.file.Files.exists(stale, nofollow)) {
        log.warn "Discarding ${stale}, the result set aside the last time ${sub} was invalidated, to make room for the current one."
        deleteTree(stale)
    }
    java.nio.file.Files.move(dir, stale)
    def why = !stored ? "has no input key" : (stored == key ? "is incomplete" : "was built from other inputs")
    log.warn "Stored ${sub} ${why} (assembly, depths or BAMs, parameters, tool environment or process script); moved to ${stale}, it reruns."
    return key
}

// Stores checked while the workflow is being built are only recorded here; freshStore runs on
// them at the end of the workflow body, after every check that can stop the run, so a run that
// stops before its first task leaves the store as it was.
pendingStores = new LinkedHashMap()

def storeAfterChecks(String sub, String key) {
    pendingStores[sub] = key
    return key
}

def applyPendingStores() {
    pendingStores.each { sub, key -> freshStore(sub as String, key as String) }
}

def gpuVisible() {
    if (params.gpu.toString() in ['false', 'off', 'cpu']) return false
    try {
        def p = ['nvidia-smi', '-L'].execute()
        p.waitFor()
        return p.exitValue() == 0
    } catch (Exception e) {
        return false
    }
}

def validateParams() {
    if (params.help) {
        helpMessage()
        System.exit(0)
    }
    if (!params.assembly) {
        log.error "ERROR: --assembly is required. Provide path to assembly FASTA."
        System.exit(1)
    }
    if (!params.depths) {
        log.error "ERROR: --depths is required. Provide path to MetaBAT2-format depth table."
        System.exit(1)
    }
    def ann = resolveAnnotator()
    if (ann == 'bakta' && !params.bakta_light_db) {
        log.error "ERROR: --bakta_light_db is required when using Bakta annotation."
        System.exit(1)
    }
    if (ann == 'bakta' && params.bakta_extra && !params.bakta_db) {
        log.error "ERROR: --bakta_db is required when using --bakta_extra."
        System.exit(1)
    }
    if (ann != 'none') {
        log.info "Annotator: ${ann}"
    }
    if (params.run_derep && !params.checkm2_db) {
        log.warn "--run_derep needs --checkm2_db to rank genomes by quality; dereplication is skipped."
    }
}

// ============================================================================
// Import modules
// ============================================================================

include { BIN_SEMIBIN2 }        from './modules/binning'
include { BIN_METABAT2 }        from './modules/binning'
include { BIN_MAXBIN2 }         from './modules/binning'
include { BIN_LORBIN }          from './modules/binning'
include { BIN_COMEBIN }         from './modules/binning'
include { VAMB_INPUT }          from './modules/binning'
include { BIN_VAMB }            from './modules/binning'
include { BIN_VAMB_TAX }        from './modules/binning'
include { DASTOOL_CONSENSUS }   from './modules/binning'
include { BINETTE_CONSENSUS }   from './modules/binning'
include { MAGSCOT_CONSENSUS }   from './modules/binning'
include { CHECKM2 }             from './modules/binning'
include { DEREP_GALAH }         from './modules/derep'
include { GTDBTK_CLASSIFY }     from './modules/phylogeny'
include { PROKKA_ANNOTATE }     from './modules/annotation'
include { BAKTA_BASIC }          from './modules/annotation'
include { BAKTA_EXTRA }          from './modules/annotation'
include { BAKTA_EXTRA_IDS }      from './modules/annotation'
include { KAIJU_CONTIG_CLASSIFY } from './modules/taxonomy'
include { KAIJU_CLASSIFY }      from './modules/taxonomy'
include { KRAKEN2_CLASSIFY }   from './modules/taxonomy'
include { SENDSKETCH_CLASSIFY } from './modules/taxonomy'
include { RNA_CLASSIFY }       from './modules/rrna'
include { GENOMAD_CLASSIFY }    from './modules/mge'
include { CHECKV_QUALITY }      from './modules/mge'
include { MGE_BIN_ANNOTATE }    from './modules/mge'
include { INTEGRONFINDER }      from './modules/mge'
include { ISLANDPATH_DIMOB }    from './modules/mge'
include { MACSYFINDER }         from './modules/mge'
include { DEFENSEFINDER }       from './modules/mge'
include { TIARA_CLASSIFY }      from './modules/eukaryotic'
include { WHOKARYOTE_CLASSIFY } from './modules/eukaryotic'
include { METAEUK_PREDICT }     from './modules/eukaryotic'
include { MARFERRET_CLASSIFY }  from './modules/eukaryotic'
include { KOFAMSCAN }           from './modules/metabolism'
include { EMAPPER }             from './modules/metabolism'
include { DBCAN }               from './modules/metabolism'
include { PROTEIN_DB_HMM }      from './modules/metabolism'
include { PROTEIN_DB_DIAMOND }  from './modules/metabolism'
include { METACYC_SEARCH }      from './modules/metabolism'
include { METACYC_PATHWAYS }    from './modules/metabolism'
include { MERGE_ANNOTATIONS }   from './modules/metabolism'
include { MAP_TO_BINS }         from './modules/metabolism'
include { KEGG_MODULES }        from './modules/metabolism'
include { MINPATH }             from './modules/metabolism'
include { KEGG_DECODER }        from './modules/metabolism'
include { ANTISMASH }           from './modules/metabolism'
include { ECOSSDB_MAP }         from './modules/metabolism'
include { ECOSSDB_SCORE }       from './modules/metabolism'
include { ECOSSDB_SDG }         from './modules/metabolism'
include { ECOSSDB_VIZ }         from './modules/metabolism'
include { CALCULATE_GENE_DEPTHS } from './modules/gene_depths'
include { VIZ_PREPROCESS as VIZ_STAGE1 } from './modules/viz'
include { VIZ_PREPROCESS as VIZ_STAGE2 } from './modules/viz'
include { VIZ_PREPROCESS as VIZ_STAGE3 } from './modules/viz'
include { VIZ_PREPROCESS as VIZ_STAGE4 } from './modules/viz'

// ============================================================================
// Helper: stage assembly inputs into outdir so viz preprocess can find them
// ============================================================================

process STAGE_INPUTS {
    tag "stage_inputs"
    label 'process_low'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path(assembly)
    path(depths)
    path(tnf)

    output:
    path("assembly/assembly.fasta"), emit: assembly
    path("assembly/assembly_info.txt")
    path("assembly/gc.tsv")
    path("assembly/tnf.tsv"), optional: true, emit: tnf
    path("mapping/depths.txt")

    script:
    """
    mkdir -p assembly mapping
    cp ${assembly} assembly/assembly.fasta
    # Generate assembly_info.txt (contig lengths) from FASTA
    awk '/^>/{if(name) print name "\\t" len; name=substr(\$1,2); len=0; next} {len+=length(\$0)} END{if(name) print name "\\t" len}' ${assembly} \
        | sort -k2,2nr \
        | awk 'BEGIN{print "#seq_name\\tlength\\tcov.\\tcirc.\\trepeat\\tmult.\\talt_group\\tgraph_path"} {print \$1 "\\t" \$2 "\\tNA\\tN\\tN\\t1\\t*\\t*"}' \
        > assembly/assembly_info.txt
    # Compute per-contig GC%
    awk '/^>/{if(name) printf "%s\\t%.2f\\n", name, (gc/(gc+at))*100; name=substr(\$1,2); gc=0; at=0; next} {for(i=1;i<=length(\$0);i++){c=substr(\$0,i,1); if(c~/[GCgc]/)gc++; else at++}} END{if(name) printf "%s\\t%.2f\\n", name, (gc/(gc+at))*100}' ${assembly} \
        | awk 'BEGIN{print "contig_id\\tgc_pct"} {print}' \
        > assembly/gc.tsv
    # Stage the tetranucleotide-frequency table (for viz t-SNE/UMAP) if one was
    # provided. preprocess.py reads it from ${params.outdir}/assembly/tnf.tsv, so it
    # must be published beside gc.tsv here rather than only handed to the viz process.
    if [ -s ${tnf} ]; then cp ${tnf} assembly/tnf.tsv; fi
    cp ${depths} mapping/depths.txt
    """
}

// ============================================================================
// Main workflow
// ============================================================================

// Binner outcome report. Each requested binner and consensus step ends the run in one
// state: disabled (not requested), skipped (requested, prerequisite missing; reason
// given), not_run (consensus under --binners_only), or launched. A launched step is
// reported from what this run's task emitted, never from files left on disk: its
// status.tsv value where the process writes one, otherwise ok / completed_empty from the
// emitted assignments. A launched step that emitted nothing is no_result when the run
// finished (its task failed and was ignored, or its inputs never arrived; the Nextflow
// log tells which) or not_completed when the run itself stopped. Cached (storeDir or
// -resume) results emit like fresh ones. Each table names its run, and the previous
// table is removed when a run starts, so an older table cannot pass for this run's.
binnerSeen   = new java.util.concurrent.ConcurrentHashMap()
binnerStatus = new java.util.concurrent.ConcurrentHashMap()
binnerPlan   = new LinkedHashMap()

def planBinners(boolean comebin_enabled, boolean vamb_tax_enabled) {
    def p = new LinkedHashMap()
    def put = { name, requested, launched, reason -> p[name] = requested ? (launched ? ['launched', ''] : ['skipped', reason]) : ['disabled', ''] }
    put('semibin',  params.run_semibin, params.run_semibin && params.bam_dir, 'needs --bam_dir')
    put('metabat',  true, true, '')
    put('maxbin',   params.run_maxbin, params.run_maxbin, '')
    put('lorbin',   params.run_lorbin, params.run_lorbin && params.bam_dir, 'needs --bam_dir')
    put('comebin',  params.run_comebin, comebin_enabled, 'needs --bam_dir with *.sorted.bam and a visible GPU (or --comebin_on_cpu, or a stored result); see the COMEBin warning above')
    put('vamb',     params.run_vamb, params.run_vamb, '')
    put('vamb_tax', params.run_vamb_tax, vamb_tax_enabled, 'needs --run_sendsketch true and --sendsketch_address')
    p['dastool'] = params.binners_only ? ['not_run', '--binners_only'] : ['launched', '']
    if (!params.run_binette)      p['binette'] = ['disabled', '']
    else if (!params.checkm2_db)  p['binette'] = ['skipped', 'needs --checkm2_db']
    else if (params.binners_only) p['binette'] = ['not_run', '--binners_only']
    else                          p['binette'] = ['launched', '']
    if (!params.run_magscot)      p['magscot'] = ['disabled', '']
    else if (params.binners_only) p['magscot'] = ['not_run', '--binners_only']
    else                          p['magscot'] = ['launched', '']
    return p
}

def binnerOutcome(String name, boolean runSucceeded) {
    def (state, reason) = binnerPlan[name]
    if (state != 'launched') return [state, reason]
    if (!binnerSeen.containsKey(name)) {
        return runSucceeded ? ['no_result', 'no output emitted: the task failed and was ignored, or its inputs never arrived (see the Nextflow log)']
                            : ['not_completed', 'the run stopped before this step finished']
    }
    if (binnerStatus.containsKey(name)) {
        def lines = java.nio.file.Files.readAllLines(binnerStatus[name] as java.nio.file.Path).findAll { it.trim() }
        def value = lines.size() >= 2 ? lines[1].split('\t')[0].trim() : ''
        return value ? [value, ''] : ['completed_status_unreadable', 'status.tsv has no value row']
    }
    def out = binnerSeen[name] as java.nio.file.Path
    def nonEmpty
    if (java.nio.file.Files.isDirectory(out)) {
        def entries = java.nio.file.Files.list(out)
        try { nonEmpty = entries.anyMatch { java.nio.file.Files.isRegularFile(it) && java.nio.file.Files.size(it) > 0 } }
        finally { entries.close() }
    } else {
        nonEmpty = java.nio.file.Files.size(out) > 0
    }
    return nonEmpty ? ['ok', ''] : ['completed_empty', 'no assignments and no status recorded']
}

// A table left by an earlier run must not be read as this run's if this run cannot write one.
def removePreviousBinnerReport() {
    def old = new File("${params.outdir}/binning/binner_status.tsv")
    if (old.exists() && !old.delete())
        log.warn "Could not remove the previous ${old}; check its run_name line before trusting it"
}

// Written to a temporary name and moved into place, so a reader never sees a partial table.
def writeBinnerReport(boolean runSucceeded) {
    if (binnerPlan.isEmpty()) return
    def dir = new File("${params.outdir}/binning")
    dir.mkdirs()
    def tmp = new File(dir, ".binner_status.tsv.${ProcessHandle.current().pid()}.tmp")
    def rows = ["# run_name=${workflow.runName}\tsession_id=${workflow.sessionId}\tstarted=${workflow.start}\tsuccess=${runSucceeded}",
                'binner\tstate\tdetail']
    binnerPlan.keySet().each { name ->
        def (state, detail) = binnerOutcome(name, runSucceeded)
        rows << "${name}\t${state}\t${detail}"
        if (state in ['no_result', 'not_completed', 'skipped', 'completed_empty', 'completed_status_unreadable'])
            log.warn "Binner ${name}: ${state}${detail ? ' (' + detail + ')' : ''}"
    }
    tmp.text = rows.join('\n') + '\n'
    java.nio.file.Files.move(tmp.toPath(), new File(dir, 'binner_status.tsv').toPath(),
        java.nio.file.StandardCopyOption.REPLACE_EXISTING, java.nio.file.StandardCopyOption.ATOMIC_MOVE)
}

workflow {

    main:

    validateParams()
    def effective_annotator = resolveAnnotator()
    // Store keys (see freshStore): the assembly, depth table and BAMs each digested once.
    def asm_digest   = pathsDigest(params.assembly)
    def depth_digest = pathsDigest(params.depths)
    def bam_digest   = params.bam_dir ? bamsDigest(params.bam_dir.toString()) : 'none'
    def comebin_key  = storeKey('BIN_COMEBIN', 'comebin', [asm_digest, bam_digest])
    def comebin_enabled = runComebin(comebin_key)
    def vamb_tax_enabled = params.run_vamb_tax && params.run_sendsketch && params.sendsketch_address
    if (params.run_vamb_tax && !vamb_tax_enabled) {
        log.warn "VAMB-tax skipped: --run_sendsketch true and --sendsketch_address are required."
    }
    def metacyc_enabled = metacycEnabled(effective_annotator)
    // The consensus steps (and the database lookups they need) run only on a full run.
    def binette_on = params.run_binette && params.checkm2_db && !params.binners_only
    def magscot_on = params.run_magscot && !params.binners_only
    binnerPlan.putAll(planBinners(comebin_enabled as boolean, vamb_tax_enabled as boolean))
    removePreviousBinnerReport()

    // 1. Create channels from file-based inputs
    ch_assembly = Channel.fromPath(params.assembly, checkIfExists: true)
    ch_depths   = Channel.fromPath(params.depths, checkIfExists: true)

    // Optional BAM files for BAM-based binners
    if (params.bam_dir) {
        ch_bam_files = Channel.fromPath("${params.bam_dir}/*.sorted.bam")
            .mix(Channel.fromPath("${params.bam_dir}/*.sorted.bam.bai"))
            .collect()
    } else {
        ch_bam_files = Channel.empty()
    }

    // Optional TNF for viz
    if (params.tnf) {
        ch_tnf = Channel.fromPath(params.tnf, checkIfExists: true)
    } else {
        ch_tnf = Channel.empty()
    }

    // 1b. Publish assembly inputs into outdir so viz preprocess can find them
    STAGE_INPUTS(ch_assembly, ch_depths, ch_tnf.ifEmpty(file("${projectDir}/assets/NO_FILE")))

    // 2. Gene annotation on assembly (optional)
    ch_proteins       = Channel.empty()
    ch_gff            = Channel.empty()
    ch_annotation_tsv = Channel.empty()

    if (effective_annotator == 'prokka') {
        PROKKA_ANNOTATE(ch_assembly)
        ch_proteins       = PROKKA_ANNOTATE.out.proteins
        ch_gff            = PROKKA_ANNOTATE.out.gff
        ch_annotation_tsv = PROKKA_ANNOTATE.out.tsv
    } else if (effective_annotator == 'bakta') {
        BAKTA_BASIC(ch_assembly)
        ch_proteins       = BAKTA_BASIC.out.proteins
        ch_gff            = BAKTA_BASIC.out.gff
        ch_annotation_tsv = BAKTA_BASIC.out.tsv

        if (params.bakta_extra) {
            ch_assembly_after_basic = BAKTA_BASIC.out.proteins
                .combine(ch_assembly)
                .map { prot, asm -> asm }
            BAKTA_EXTRA(ch_assembly_after_basic)
            // Protein tools below keep using the basic proteins/GFF; this
            // renames extra-run features to the basic locus tags so the
            // two runs can be joined by ID.
            BAKTA_EXTRA_IDS(
                BAKTA_BASIC.out.tsv,
                BAKTA_EXTRA.out.tsv
                    .mix(BAKTA_EXTRA.out.gff, BAKTA_EXTRA.out.proteins,
                         BAKTA_EXTRA.out.hypotheticals, BAKTA_EXTRA.out.gbff)
                    .collect()
            )
            ch_annotation_tsv = BAKTA_EXTRA_IDS.out.tsv
        }
    }

    // 2b. Kaiju taxonomy — six-frame translation on contigs
    if (params.run_kaiju && params.kaiju_db) {
        KAIJU_CONTIG_CLASSIFY(ch_assembly)
    }

    // 2b2. Kaiju per-gene (requires annotation)
    if (params.run_kaiju && params.kaiju_db && effective_annotator != 'none') {
        KAIJU_CLASSIFY(ch_proteins, ch_gff)
    }

    // 2b3. Kraken2 k-mer taxonomy
    if (params.run_kraken2 && params.kraken2_db) {
        KRAKEN2_CLASSIFY(ch_assembly)
    }

    // 2b4. BBSketch/sendsketch GTDB taxonomy
    if (params.run_sendsketch && params.sendsketch_address) {
        SENDSKETCH_CLASSIFY(ch_assembly)
    }

    // 2b5. RNA gene classification
    if (params.run_rrna && params.silva_ssu_db) {
        RNA_CLASSIFY(ch_assembly)
    }

    // 2c. Eukaryotic classification
    if (params.run_eukaryotic) {
        TIARA_CLASSIFY(ch_assembly)
        // Whokaryote's calculate_features.py parses the Prodigal GFF attribute layout
        // (rbs_motif as the 4th ';'-field). Feeding it our Bakta/Prokka annotation GFF
        // crashes with IndexError, so pass NO_GFF and let whokaryote run its own prodigal.
        WHOKARYOTE_CLASSIFY(ch_assembly, file('NO_GFF'))

        if (params.run_metaeuk && params.metaeuk_db) {
            METAEUK_PREDICT(
                ch_assembly,
                TIARA_CLASSIFY.out.classifications,
                WHOKARYOTE_CLASSIFY.out.classifications
            )

            if (params.run_marferret && params.marferret_db) {
                MARFERRET_CLASSIFY(
                    METAEUK_PREDICT.out.proteins,
                    file(params.marferret_db)
                )
            }
        }
    }

    // 2d. Mobile genetic element detection
    if (params.run_genomad && params.genomad_db) {
        GENOMAD_CLASSIFY(ch_assembly)

        if (params.run_checkv && params.checkv_db) {
            CHECKV_QUALITY(GENOMAD_CLASSIFY.out.virus_fasta)
        }
    }

    if (params.run_integronfinder) {
        INTEGRONFINDER(ch_assembly)
    }

    if (params.run_islandpath && effective_annotator != 'none') {
        ISLANDPATH_DIMOB(ch_assembly, ch_gff, ch_proteins)
    }

    if (params.run_macsyfinder && effective_annotator != 'none' && params.macsyfinder_models) {
        MACSYFINDER(ch_proteins)
    }

    if (params.run_defensefinder && effective_annotator != 'none') {
        DEFENSEFINDER(ch_proteins, ch_gff)
    }

    // 2e. Metabolic profiling
    ch_annot_for_merge = Channel.empty()

    if (params.run_metabolism && effective_annotator != 'none') {
        if (params.kofam_db) {
            KOFAMSCAN(ch_proteins, file("${params.kofam_db}/profiles"), file("${params.kofam_db}/ko_list"))
            ch_annot_for_merge = ch_annot_for_merge.mix(
                KOFAMSCAN.out.ko_assignments.map { ['kofamscan', it] }
            )
        }

        if (params.eggnog_db) {
            EMAPPER(ch_proteins, file(params.eggnog_db))
            ch_annot_for_merge = ch_annot_for_merge.mix(
                EMAPPER.out.annotations.map { ['emapper', it] }
            )
        }

        if (params.dbcan_db) {
            DBCAN(ch_proteins, file(params.dbcan_db))
            ch_annot_for_merge = ch_annot_for_merge.mix(
                DBCAN.out.overview.map { ['dbcan', it] }
            )
        }

        // Protein reference DBs (CANT-HYD, HADEG, TIGRFAM, ...): one task per DB.
        def hmm_entries  = proteinDbEntries('hmm', params.hmm_cut)
        def dmnd_entries = proteinDbEntries('dmnd', params.protein_db_opts)
        if (hmm_entries) {
            log.info "HMM databases: ${hmm_entries.collect { "${it[0]} (${it[3]})" }.join(', ')}"
            PROTEIN_DB_HMM(ch_proteins.combine(Channel.fromList(hmm_entries)))
            ch_annot_for_merge = ch_annot_for_merge.mix(
                PROTEIN_DB_HMM.out.tsv.map { ['protein_db', it] }
            )
        }
        if (dmnd_entries) {
            log.info "DIAMOND databases: ${dmnd_entries.collect { "${it[0]} (${it[3]})" }.join(', ')}"
            PROTEIN_DB_DIAMOND(ch_proteins.combine(Channel.fromList(dmnd_entries)))
            ch_annot_for_merge = ch_annot_for_merge.mix(
                PROTEIN_DB_DIAMOND.out.tsv.map { ['protein_db', it] }
            )
        }
        if (params.protein_db_dir && !hmm_entries && !dmnd_entries) {
            log.warn "--protein_db_dir ${params.protein_db_dir} holds no <name>/<name>.hmm or .dmnd; no protein DB searched."
        }
    }

    // MetaCyc reference search starts as soon as the proteins exist; pathways follow in step 6b.
    if (metacyc_enabled) {
        METACYC_SEARCH(ch_proteins, file(params.metacyc_refs))
    }

    // 2f. Per-gene depths (requires annotation GFF + BAMs)
    if (effective_annotator != 'none' && params.bam_dir) {
        CALCULATE_GENE_DEPTHS(ch_bam_files, ch_gff)
    }

    // 3. Binners run in parallel
    ch_binner_results = Channel.empty()

    if (params.run_semibin && params.bam_dir) {
        BIN_SEMIBIN2(ch_assembly, ch_bam_files,
            storeAfterChecks('binning/semibin', storeKey('BIN_SEMIBIN2', 'binning', [asm_digest, bam_digest])))
        ch_binner_results = ch_binner_results.mix(
            BIN_SEMIBIN2.out.bins.map { ['semibin', it] }
        )
    }

    // MetaBAT2 (depth-based, always runs)
    BIN_METABAT2(ch_assembly, ch_depths,
        storeAfterChecks('binning/metabat', storeKey('BIN_METABAT2', 'binning', [asm_digest, depth_digest, params.metabat_min_cls])))
    ch_binner_results = ch_binner_results.mix(
        BIN_METABAT2.out.bins.map { ['metabat', it] }
    )

    if (params.run_maxbin) {
        BIN_MAXBIN2(ch_assembly, ch_depths,
            storeAfterChecks('binning/maxbin', storeKey('BIN_MAXBIN2', 'binning', [asm_digest, depth_digest])))
        ch_binner_results = ch_binner_results.mix(
            BIN_MAXBIN2.out.bins.map { ['maxbin', it] }
        )
    }

    if (params.run_lorbin && params.bam_dir) {
        BIN_LORBIN(ch_assembly, ch_bam_files,
            storeAfterChecks('binning/lorbin', storeKey('BIN_LORBIN', 'binning', [asm_digest, bam_digest, params.lorbin_min_length])))
        ch_binner_results = ch_binner_results.mix(
            BIN_LORBIN.out.bins.map { ['lorbin', it] }
        )
    }

    if (comebin_enabled) {
        BIN_COMEBIN(ch_assembly, ch_bam_files, storeAfterChecks('binning/comebin', comebin_key))
        ch_binner_results = ch_binner_results.mix(
            BIN_COMEBIN.out.bins.map { ['comebin', it] }
        )
    }

    // VAMB_INPUT drops contigs VAMB cannot profile (see modules/binning.nf); one run serves both.
    if (params.run_vamb || vamb_tax_enabled) {
        VAMB_INPUT(ch_assembly, ch_depths)
    }

    if (params.run_vamb) {
        BIN_VAMB(VAMB_INPUT.out.assembly, VAMB_INPUT.out.depths,
            storeAfterChecks('binning/vamb', storeKey('BIN_VAMB', 'vamb', [asm_digest, depth_digest])))
        ch_binner_results = ch_binner_results.mix(
            BIN_VAMB.out.bins.map { ['vamb', it] }
        )
    }

    if (vamb_tax_enabled) {
        ch_vamb_tax_in = SENDSKETCH_CLASSIFY.out.contig_taxonomy.ifEmpty {
            log.warn "VAMB-tax skipped: SendSketch produced no taxonomy table. Check the SENDSKETCH_CLASSIFY task."
            return []
        }.filter { it }
        BIN_VAMB_TAX(
            VAMB_INPUT.out.assembly,
            VAMB_INPUT.out.depths,
            ch_vamb_tax_in,
            ch_vamb_tax_in.map { tax ->
                freshStore('binning/vamb_tax', storeKey('BIN_VAMB_TAX', 'vamb', [asm_digest, depth_digest, fileContentDigest(tax)]))
            }
        )
        ch_binner_results = ch_binner_results.mix(
            BIN_VAMB_TAX.out.bins.map { ['vamb_tax', it] }
        )
    }

    ch_binner_results.subscribe { label, f -> binnerSeen[label] = f }
    if (comebin_enabled)  BIN_COMEBIN.out.status.subscribe  { binnerStatus['comebin']  = it }
    if (vamb_tax_enabled) BIN_VAMB_TAX.out.status.subscribe { binnerStatus['vamb_tax'] = it }

    // 4. DAS Tool consensus. With --binners_only the consensus steps and
    // CheckM2 get no input and do not run, so nothing is stored from a
    // partial set of binners.
    ch_consensus_in = params.binners_only ? Channel.empty() : ch_binner_results
    ch_bin_labels = ch_consensus_in.collect { it[0] }
    ch_bin_files  = ch_consensus_in.collect { it[1] }

    DASTOOL_CONSENSUS(
        ch_assembly,
        ch_bin_files,
        ch_bin_labels
    )
    DASTOOL_CONSENSUS.out.contig2bin.subscribe { binnerSeen['dastool'] = it }

    // 4a'. Mobile-element annotation of the consensus bins (opt-in; reads geNomad/CheckV outputs)
    if (params.run_mge_annotate) {
        if (!(params.run_genomad && params.genomad_db)) {
            error "--run_mge_annotate needs --run_genomad and --genomad_db"
        }
        if (params.mge_alt_export && (params.mge_export_min_plasmid_score == null || params.mge_export_min_virus_score == null)) {
            error "--mge_alt_export needs explicit --mge_export_min_plasmid_score and --mge_export_min_virus_score (uncalibrated; no defaults)"
        }
        def no_file_mge = file("${projectDir}/assets/NO_FILE")
        def ch_checkv_status  = (params.run_checkv && params.checkv_db) ? CHECKV_QUALITY.out.status  : Channel.value(no_file_mge)
        def ch_checkv_quality = (params.run_checkv && params.checkv_db) ? CHECKV_QUALITY.out.quality : Channel.value(no_file_mge)
        MGE_BIN_ANNOTATE(
            ch_assembly,
            DASTOOL_CONSENSUS.out.contig2bin,
            GENOMAD_CLASSIFY.out.status,
            GENOMAD_CLASSIFY.out.summary,
            GENOMAD_CLASSIFY.out.virus_summary,
            GENOMAD_CLASSIFY.out.plasmid_summary,
            GENOMAD_CLASSIFY.out.provirus_coords,
            ch_checkv_status,
            ch_checkv_quality
        )
    }

    // 4a. Binette consensus refinement
    if (binette_on) {
        ch_binner_fastas = BIN_METABAT2.out.fastas
        if (params.run_semibin && params.bam_dir) {
            ch_binner_fastas = ch_binner_fastas.mix(BIN_SEMIBIN2.out.fastas)
        }
        if (params.run_maxbin) {
            ch_binner_fastas = ch_binner_fastas.mix(BIN_MAXBIN2.out.fastas)
        }
        if (params.run_lorbin && params.bam_dir) {
            ch_binner_fastas = ch_binner_fastas.mix(BIN_LORBIN.out.fastas)
        }
        if (comebin_enabled) {
            ch_binner_fastas = ch_binner_fastas.mix(BIN_COMEBIN.out.fastas)
        }
        if (params.run_vamb) {
            ch_binner_fastas = ch_binner_fastas.mix(BIN_VAMB.out.fastas)
        }
        if (vamb_tax_enabled) {
            ch_binner_fastas = ch_binner_fastas.mix(BIN_VAMB_TAX.out.fastas)
        }
        // Binette reads FASTA files inside these bin directories; a digest of their content
        // goes in with them, because the cache does not hash files inside a directory input.
        BINETTE_CONSENSUS(ch_assembly, ch_binner_fastas.collect().map { dirs -> [dirs, fastaDirsDigest(dirs)] }, checkm2Dmnd())
        BINETTE_CONSENSUS.out.bins.subscribe { binnerSeen['binette'] = it }
    }

    // 4b. MAGScoT consensus refinement
    if (magscot_on) {
        MAGSCOT_CONSENSUS(ch_assembly, ch_bin_files, ch_bin_labels,
            file("${params.magscot_hmm_dir}/gtdbtk_rel207_tigrfam.hmm", checkIfExists: true),
            file("${params.magscot_hmm_dir}/gtdbtk_rel207_Pfam-A.hmm", checkIfExists: true),
            file("${params.magscot_hmm_dir}/profiles/gtdb_rel207_default_markers.tsv", checkIfExists: true))
        MAGSCOT_CONSENSUS.out.bins.subscribe   { binnerSeen['magscot'] = it }
        MAGSCOT_CONSENSUS.out.status.subscribe { binnerStatus['magscot'] = it }
    }

    // 4c. Metabolic merge + map to bins
    if (params.run_metabolism && effective_annotator != 'none') {
        ch_annot_labels = ch_annot_for_merge.collect { it[0] }
        ch_annot_files  = ch_annot_for_merge.collect { it[1] }

        MERGE_ANNOTATIONS(ch_annot_labels, ch_annot_files)

        ch_all_binner_bins = ch_binner_results.collect { it[1] }
        MAP_TO_BINS(MERGE_ANNOTATIONS.out.merged, DASTOOL_CONSENSUS.out.contig2bin, ch_all_binner_bins, ch_gff)

        KEGG_MODULES(MAP_TO_BINS.out.per_mag)
        MINPATH(MAP_TO_BINS.out.per_mag)
        KEGG_DECODER(MAP_TO_BINS.out.per_mag)

        // ECOSSDB ecosystem services
        if (params.run_ecossdb) {
            def ecossdb_db = "${projectDir}/ecossdb/db"
            ch_es_mapping  = Channel.fromPath("${ecossdb_db}/mappings/es_gene_mapping.tsv")
            ch_es_ontology = Channel.fromPath("${ecossdb_db}/ontology/cices_v5.2.tsv")

            ECOSSDB_MAP(
                MAP_TO_BINS.out.community,
                DASTOOL_CONSENSUS.out.contig2bin,
                ch_es_mapping,
                ch_es_ontology
            )

            ECOSSDB_SCORE(
                ECOSSDB_MAP.out.catalog,
                ch_es_mapping,
                params.ecossdb_role_weights
            )

            if (params.ecossdb_sdg) {
                ch_sdg_crosswalk = Channel.fromPath("${ecossdb_db}/ontology/sdg/cices_to_sdg.tsv")
                ch_sdg_targets   = Channel.fromPath("${ecossdb_db}/ontology/sdg/sdg_targets.tsv")
                ECOSSDB_SDG(
                    ECOSSDB_SCORE.out.scores,
                    ch_sdg_crosswalk,
                    ch_sdg_targets
                )
            }

            ch_es_hierarchy = Channel.fromPath("${ecossdb_db}/ontology/es_hierarchy.json")
            ECOSSDB_VIZ(
                ECOSSDB_SCORE.out.scores,
                ECOSSDB_MAP.out.catalog,
                ECOSSDB_MAP.out.mag_profiles,
                ch_es_hierarchy,
                DASTOOL_CONSENSUS.out.contig2bin,
                ch_es_mapping
            )
        }
    }

    // 4d. antiSMASH
    if (params.run_antismash) {
        def antismash_gff = ch_gff ?: file('NO_GFF')
        ANTISMASH(ch_assembly, antismash_gff)
    }

    // 5. Quality assessment with CheckM2
    if (params.checkm2_db) {
        ch_all_bins = BIN_METABAT2.out.fastas
        if (params.run_semibin && params.bam_dir) {
            ch_all_bins = ch_all_bins.mix(BIN_SEMIBIN2.out.fastas)
        }
        if (params.run_maxbin) {
            ch_all_bins = ch_all_bins.mix(BIN_MAXBIN2.out.fastas)
        }
        if (params.run_lorbin && params.bam_dir) {
            ch_all_bins = ch_all_bins.mix(BIN_LORBIN.out.fastas)
        }
        if (comebin_enabled) {
            ch_all_bins = ch_all_bins.mix(BIN_COMEBIN.out.fastas)
        }
        if (params.run_vamb) {
            ch_all_bins = ch_all_bins.mix(BIN_VAMB.out.fastas)
        }
        if (vamb_tax_enabled) {
            ch_all_bins = ch_all_bins.mix(BIN_VAMB_TAX.out.fastas)
        }
        ch_all_bins = ch_all_bins.mix(DASTOOL_CONSENSUS.out.bins)
        if (binette_on) {
            ch_all_bins = ch_all_bins.mix(BINETTE_CONSENSUS.out.fastas)
        }
        if (magscot_on) {
            ch_all_bins = ch_all_bins.mix(MAGSCOT_CONSENSUS.out.fastas)
        }
        ch_all_bins = params.binners_only ? Channel.empty() : ch_all_bins.collect()

        // CheckM2 reads the FASTA files inside these bin directories (keyed on their content) and
        // one DIAMOND file, resolved here and passed to the task (keyed by sampledDigest).
        // Under --binners_only CHECKM2 gets no bins and does not run, so the database is not looked up.
        def checkm2_dmnd = params.binners_only ? file('NO_DMND') : checkm2DmndFile()
        CHECKM2(ch_all_bins, checkm2_dmnd, ch_all_bins.map { dirs ->
            freshStore('binning/checkm2', storeKey('CHECKM2', 'quality',
                [fastaDirsDigest(dirs), params.checkm2_max_bin_bp, sampledDigest(checkm2_dmnd)]))
        })

        // 5b. Species-level dereplication of the consensus bins, keeping the
        // best-scoring CheckM2 genome of each cluster
        if (params.run_derep) {
            ch_derep_bins = DASTOOL_CONSENSUS.out.bins
            if (binette_on) {
                ch_derep_bins = ch_derep_bins.mix(BINETTE_CONSENSUS.out.fastas)
            }
            if (magscot_on) {
                ch_derep_bins = ch_derep_bins.mix(MAGSCOT_CONSENSUS.out.fastas)
            }
            DEREP_GALAH(ch_derep_bins.collect(), CHECKM2.out.report)
        }
    }

    // 6. GTDB-Tk phylogenetic classification
    if (params.run_gtdbtk && params.gtdbtk_db && !params.binners_only) {
        ch_gtdbtk_bins = BIN_METABAT2.out.fastas
        if (params.run_semibin && params.bam_dir) {
            ch_gtdbtk_bins = ch_gtdbtk_bins.mix(BIN_SEMIBIN2.out.fastas)
        }
        if (params.run_maxbin) {
            ch_gtdbtk_bins = ch_gtdbtk_bins.mix(BIN_MAXBIN2.out.fastas)
        }
        if (params.run_lorbin && params.bam_dir) {
            ch_gtdbtk_bins = ch_gtdbtk_bins.mix(BIN_LORBIN.out.fastas)
        }
        if (comebin_enabled) {
            ch_gtdbtk_bins = ch_gtdbtk_bins.mix(BIN_COMEBIN.out.fastas)
        }
        if (params.run_vamb) {
            ch_gtdbtk_bins = ch_gtdbtk_bins.mix(BIN_VAMB.out.fastas)
        }
        if (vamb_tax_enabled) {
            ch_gtdbtk_bins = ch_gtdbtk_bins.mix(BIN_VAMB_TAX.out.fastas)
        }
        ch_gtdbtk_bins = ch_gtdbtk_bins.mix(DASTOOL_CONSENSUS.out.bins)
        if (binette_on) {
            ch_gtdbtk_bins = ch_gtdbtk_bins.mix(BINETTE_CONSENSUS.out.fastas)
        }
        if (magscot_on) {
            ch_gtdbtk_bins = ch_gtdbtk_bins.mix(MAGSCOT_CONSENSUS.out.fastas)
        }
        ch_gtdbtk_bins = ch_gtdbtk_bins.collect()

        GTDBTK_CLASSIFY(ch_gtdbtk_bins)
    }

    // 6b. MetaCyc pathways per DAS Tool MAG and for the community
    if (metacyc_enabled) {
        def no_file = file("${projectDir}/assets/NO_FILE")
        def gtdbtk_on = params.run_gtdbtk && params.gtdbtk_db && !params.binners_only
        def sketch_on = params.run_sendsketch && params.sendsketch_address
        // The high tier needs taxonomic ranges (EcoCyc benchmark: precision 0.79 with them,
        // 0.73 without), so without GTDB-Tk the sendsketch contig calls stand in.
        if (params.metacyc_taxonomy == 'gtdbtk' && gtdbtk_on) {
            ch_mc_tax = GTDBTK_CLASSIFY.out.taxonomy.map { ['gtdbtk', it] }
        } else if (sketch_on && (params.metacyc_taxonomy == 'sendsketch' || params.metacyc_taxonomy == 'gtdbtk')) {
            if (params.metacyc_taxonomy == 'gtdbtk') {
                log.warn "MetaCyc taxonomic ranges from sendsketch: GTDB-Tk is not running (--run_gtdbtk / --gtdbtk_db)."
            }
            ch_mc_tax = SENDSKETCH_CLASSIFY.out.contig_taxonomy.map { ['sendsketch', it] }
        } else {
            if (params.metacyc_taxonomy != 'none') {
                log.info "MetaCyc taxonomic-range rules off: --metacyc_taxonomy ${params.metacyc_taxonomy} has no results in this run."
            }
            ch_mc_tax = Channel.value(['none', no_file])
        }
        METACYC_PATHWAYS(
            METACYC_SEARCH.out.hits,
            ch_annotation_tsv,
            MERGE_ANNOTATIONS.out.merged,
            DASTOOL_CONSENSUS.out.contig2bin,
            ch_gff,
            params.kofam_db ? file("${params.kofam_db}/ko_list") : no_file,
            ch_mc_tax,
            file(params.metacyc_db),
            file(params.metacyc_refs)
        )
    }

    // 7. Viz dashboard
    if (params.run_viz) {
        // Stage 1: TNF done (or assembly-only snapshot). Trigger off STAGE_INPUTS so
        // viz1 runs only after tnf.tsv/gc.tsv are published into the outdir, which is
        // where preprocess.py reads them from (not the staged process inputs).
        ch_viz1_input = STAGE_INPUTS.out.tnf.ifEmpty(STAGE_INPUTS.out.assembly).collect()
        VIZ_STAGE1(ch_viz1_input, false, false)

        // The stages all write the same viz/data directory, so each one also
        // waits for the one before it (done or failed: a failed stage emits
        // nothing and the channel just closes). Without this, a resumed run
        // whose inputs are all stored starts every stage at once, and they
        // remove and rename each other's files.
        ch_viz_prev = VIZ_STAGE1.out.done

        // Stage 2: annotation done
        if (effective_annotator != 'none') {
            VIZ_STAGE2(ch_proteins.collect().mix(ch_viz_prev).collect(), true, false)
            ch_viz_prev = VIZ_STAGE2.out.done
        }

        // Stage 3: binning + quality done
        ch_viz_stage3 = DASTOOL_CONSENSUS.out.summary.collect()
        if (params.checkm2_db) {
            ch_viz_stage3 = ch_viz_stage3.mix(CHECKM2.out.report.collect())
        }
        VIZ_STAGE3(ch_viz_stage3.mix(ch_viz_prev).collect(), true, false)

        // Stage 4: final barrier
        ch_viz_stage4 = DASTOOL_CONSENSUS.out.summary.collect()
        if (params.checkm2_db) {
            ch_viz_stage4 = ch_viz_stage4.mix(CHECKM2.out.report.collect())
        }
        if (effective_annotator == 'bakta' && params.bakta_extra) {
            ch_viz_stage4 = ch_viz_stage4.mix(BAKTA_EXTRA_IDS.out.tsv.collect())
        }
        if (params.run_genomad && params.genomad_db) {
            ch_viz_stage4 = ch_viz_stage4.mix(GENOMAD_CLASSIFY.out.summary.collect())
        }
        if (params.run_integronfinder) {
            ch_viz_stage4 = ch_viz_stage4.mix(INTEGRONFINDER.out.integrons.collect())
        }
        if (params.run_islandpath && effective_annotator != 'none') {
            ch_viz_stage4 = ch_viz_stage4.mix(ISLANDPATH_DIMOB.out.islands.collect())
        }
        if (params.run_macsyfinder && effective_annotator != 'none' && params.macsyfinder_models) {
            ch_viz_stage4 = ch_viz_stage4.mix(MACSYFINDER.out.systems.collect())
        }
        if (params.run_defensefinder && effective_annotator != 'none') {
            ch_viz_stage4 = ch_viz_stage4.mix(DEFENSEFINDER.out.systems.collect())
        }
        if (params.run_eukaryotic) {
            ch_viz_stage4 = ch_viz_stage4.mix(WHOKARYOTE_CLASSIFY.out.classifications.collect())
            if (params.run_metaeuk && params.metaeuk_db && params.run_marferret && params.marferret_db) {
                ch_viz_stage4 = ch_viz_stage4.mix(MARFERRET_CLASSIFY.out.contigs.collect())
            }
        }
        if (params.run_kraken2 && params.kraken2_db) {
            ch_viz_stage4 = ch_viz_stage4.mix(KRAKEN2_CLASSIFY.out.contig_taxonomy.collect())
        }
        if (params.run_rrna && params.silva_ssu_db) {
            ch_viz_stage4 = ch_viz_stage4.mix(RNA_CLASSIFY.out.contig_classifications.collect())
        }
        if (params.run_sendsketch && params.sendsketch_address) {
            ch_viz_stage4 = ch_viz_stage4.mix(SENDSKETCH_CLASSIFY.out.contig_taxonomy.collect())
        }
        if (params.run_kaiju && params.kaiju_db) {
            ch_viz_stage4 = ch_viz_stage4.mix(KAIJU_CONTIG_CLASSIFY.out.contig_taxonomy.collect())
        }
        if (params.run_metabolism && effective_annotator != 'none') {
            ch_viz_stage4 = ch_viz_stage4.mix(KEGG_MODULES.out.modules.collect())
            ch_viz_stage4 = ch_viz_stage4.mix(MINPATH.out.pathways.collect())
            ch_viz_stage4 = ch_viz_stage4.mix(KEGG_DECODER.out.output.collect())
            if (params.run_ecossdb) {
                ch_viz_stage4 = ch_viz_stage4.mix(ECOSSDB_VIZ.out.json.collect())
            }
        }
        if (metacyc_enabled) {
            ch_viz_stage4 = ch_viz_stage4.mix(METACYC_PATHWAYS.out.pathways.collect())
        }
        if (params.run_antismash) {
            ch_viz_stage4 = ch_viz_stage4.mix(ANTISMASH.out.summary.collect())
            ch_viz_stage4 = ch_viz_stage4.mix(ANTISMASH.out.json.collect())
        }
        if (params.run_gtdbtk && params.gtdbtk_db && !params.binners_only) {
            ch_viz_stage4 = ch_viz_stage4.mix(GTDBTK_CLASSIFY.out.taxonomy.collect())
        }
        VIZ_STAGE4(ch_viz_stage4.mix(VIZ_STAGE3.out.done).collect(), true, true)
    }

    // Channel.fromPath(checkIfExists) reports a missing input only once the dataflow starts,
    // after this point, so the same inputs are checked here before any store is moved.
    files(params.assembly.toString(), checkIfExists: true)
    files(params.depths.toString(), checkIfExists: true)
    if (params.tnf) files(params.tnf.toString(), checkIfExists: true)

    // Every check that can stop the run has passed: bring the stores recorded above up to date.
    applyPendingStores()

    workflow.onComplete = {
        try {
            writeBinnerReport(workflow.success as boolean)
        } catch (Exception e) {
            log.warn "Could not write binning/binner_status.tsv: ${e.message}"
        }
        def msg = """\
            Pipeline completed at : ${workflow.complete}
            Duration              : ${workflow.duration}
            Success               : ${workflow.success}
            Exit status           : ${workflow.exitStatus}
            Output directory      : ${params.outdir}
            """.stripIndent()
        println msg

        // Run manifest — record pipeline version, resolved parameters, and per-process tool
        // images so downstream reporting (omc-platform Methods drafting + agents) can state
        // what actually ran instead of "not specified in the outputs". (danaSeq #24)
        try {
            def outDir = new File("${params.outdir}")
            if (outDir.exists()) {
                def safeParams = params.collectEntries { k, v ->
                    [k, (v == null || v instanceof Number || v instanceof Boolean || v instanceof String || v instanceof List || v instanceof Map) ? v : "${v}"]
                }
                def sysEnv = System.getenv()
                def bakedSha = sysEnv['DANASEQ_GIT_SHA']
                def manifest = [
                    pipeline        : "${workflow.manifest.name ?: 'danaSeq'} v${workflow.manifest.version ?: 'dev'}",
                    revision        : (workflow.revision ?: workflow.commitId ?: null),
                    // Null for every run launched from the .sif — there is no git
                    // repo inside — so fall back to the SHA baked in at image build.
                    commit_id       : (workflow.commitId ?: bakedSha),
                    // Where that id came from, as a token a reader can switch on.
                    commit_source   : (workflow.commitId ? 'git-checkout'
                                       : (bakedSha ? 'container-build' : 'unknown')),
                    container_git_ref: sysEnv['DANASEQ_GIT_REF'],
                    container_built : sysEnv['DANASEQ_BUILD_DATE'],
                    // MD5 of main.nf — pins the source even with no git and no build arg.
                    script_id       : workflow.scriptId,
                    nextflow_version: "${nextflow.version}",
                    command_line    : workflow.commandLine,
                    started         : "${workflow.start}",
                    completed       : "${workflow.complete}",
                    duration        : "${workflow.duration}",
                    success         : workflow.success,
                    containers      : workflow.container,
                    parameters      : safeParams,
                ]
                new File(outDir, 'run_manifest.json').text =
                    groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(manifest))
                println "[INFO] Wrote run manifest: ${params.outdir}/run_manifest.json"
            }
        } catch (Exception e) {
            println "[WARN] Could not write run_manifest.json: ${e.message}"
        }

        if (!workflow.success) {
            println "[WARNING] Pipeline completed with errors. Check .nextflow.log for details."
        }
    }

    workflow.onError = {
        println "[ERROR] Pipeline failed: ${workflow.errorMessage}"
    }
}
