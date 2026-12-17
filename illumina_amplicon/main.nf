#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

// ============================================================================
// dānaSeq Illumina Amplicon Pipeline - Nextflow DSL2
// ============================================================================
//
// Amplicon sequencing analysis pipeline: demultiplexing, primer removal,
// denoising, chimera removal, taxonomy assignment, phylogeny,
// normalization, clustering, network analysis, and visualization.
//
// Usage:
//   nextflow run main.nf --input /path/to/reads -resume
//
// ============================================================================

// ============================================================================
// Help message
// ============================================================================

def helpMessage() {
    log.info """
    =========================================
     dānaSeq Illumina Amplicon Pipeline
     https://github.com/rec3141/danaSeq
    =========================================

    Usage:
      nextflow run main.nf --input /path/to/reads [options] -resume

    Required:
      --input DIR          Input directory containing demultiplexed paired-end
                           *.fastq.gz files

    Primer removal:
      --primers_fwd PATH   Forward primer FASTA (overrides detection)
      --primers_rev PATH   Reverse primer FASTA (overrides detection)
      --primer_error_rate  Cutadapt error rate [default: 0.12]
      --readthrough_min_overlap N  Min bases of the opposite primer before a read's
                           3' end is trimmed as read-through [default: 10]
      --primer_detect_reads N  Reads sampled for primer detection [default: 500]
      --min_group_samples N    Min samples before a run/assay group is pooled [default: 3]

    Demultiplexing (optional):
      --run_demultiplex    Enable demultiplexing with Mr_Demuxy [default: false]
      --forward_bcs PATH   Forward barcode file
      --reverse_bcs PATH   Reverse barcode file

    Denoising parameters:
      --maxEE N            Max expected errors [default: 2]
      --truncQ N           Truncate at first base with quality <= N [default: 2]
      --maxN N             Max Ns [default: 0]
      --truncLen_fwd N     Truncate forward reads at position N [default: 0 = off]
      --truncLen_rev N     Truncate reverse reads at position N [default: 0 = off]
      --min_overlap N      Min overlap for pair merging [default: 12]
      --chimera_method M   pooled | consensus | per-sample [default: pooled]

    QC filtering:
      --min_seq_length N   Min sequence length [default: 50]
      --min_reads N        Min reads per sample [default: 100]
      --min_samples N      Min samples per ESV [default: 2]
      --min_seqs N         Min total reads per ESV [default: 3]

    Output:
      --outdir DIR         Output directory [default: results]
      --store_dir DIR      Persistent cache directory [default: off]

    Taxonomy:
      --ref_databases STR  Reference databases (semicolon-separated):
                           "name:path:Level1,Level2,..." [default: none]
      --taxonomy_seed N    RNG seed for taxonomy bootstraps [default: 100]
      --run_phylogeny      Build phylogenetic tree (MAFFT + FastTree) [default: false]

    Metadata:
      --metadata PATH      MIMARKS-compliant TSV/CSV metadata file [default: none]
      --sample_id_column S Column name matching sample IDs [default: sample_name]

    Network:
      --min_prevalence N   Min samples per ASV for the co-occurrence network [default: 5]

    Resources:
      --threads N          General thread count [default: 8]
      --denoise_cpus N     CPUs for denoising processes [default: 8]
      --denoise_memory S   Memory for denoising processes [default: '16 GB']
    """.stripIndent()
}

// ============================================================================
// Parameter validation
// ============================================================================

def validateParams() {
    if (!params.input && !params.samplesheet) {
        log.error "ERROR: --input or --samplesheet is required. Run with --help for usage."
        System.exit(1)
    }
    if (params.run_demultiplex && (!params.forward_bcs || !params.reverse_bcs)) {
        log.error "ERROR: --forward_bcs and --reverse_bcs are required when --run_demultiplex is enabled."
        System.exit(1)
    }
}

// ============================================================================
// Module imports
// ============================================================================

// Stage A: Preprocessing and denoising
include { DEMULTIPLEX }       from './modules/demultiplex'
include { DETECT_PRIMERS }      from './modules/primers'
include { RESOLVE_PRIMER_SET }  from './modules/primers'
include { SPLIT_PRIMER_PAIR }   from './modules/primers'
include { SPLIT_BY_ASSAY }      from './modules/primers'
include { REMOVE_PRIMERS }      from './modules/primers'
include { PRIMER_ASSIGNMENT } from './modules/primers'
include { AUTO_TRIM }         from './modules/denoise'
include { TRUNC_POLICY }      from './modules/denoise'
include { FILTER_TRIM }       from './modules/denoise'
include { LEARN_ERRORS }      from './modules/denoise'
include { DENOISE }           from './modules/denoise'
include { MERGE_SEQTABS }     from './modules/merge'
include { REMOVE_CHIMERAS }   from './modules/merge'
include { FILTER_SEQTAB }     from './modules/merge'

// Stage B: Taxonomy, phylogeny, renormalization
include { ASSIGN_TAXONOMY }   from './modules/taxonomy'
include { BUILD_PHYLOGENY }   from './modules/phylogeny'
include { RENORMALIZE }       from './modules/renormalize'

// Stage C: Metadata, clustering, network, visualization
include { LOAD_METADATA }     from './modules/metadata'
include { CLUSTER_TSNE }      from './modules/cluster'
include { NETWORK_SPARCC }    from './modules/network'
include { BUILD_VIZ }         from './modules/shiny'
include { PLACE_GLOBE }       from './modules/globe'
include { BUNDLE_VIZ_SITE }  from './modules/shiny'

// ============================================================================
// Main workflow
// ============================================================================


// ── Sequencing-run recovery ──────────────────────────────────────────────────
//
// `plate` groups samples for TRUNC_POLICY (which collapses the group's per-sample
// truncation lengths by an explicit policy) and LEARN_ERRORS
// (one DADA2 error model per group). The grouping has to be the sequencing run:
// one sample per group fits a parametric error model on as few as ~1.4k reads,
// and picks a truncation length from one sample's ragged length distribution.
//
// The grouping is recoverable from the Illumina read name,
// instrument:run:flowcell:lane:tile:x:y, whose first four fields are exactly the
// unit DADA2 wants an error model for. Where it sits depends on where the reads
// came from:
//
//   raw bcl2fastq:  @A01426:955:HJWTHDRX5:2:2101:22471:1329 1:N:0:GTCCTTGA+ACTCTCCA
//                    └── read name (field 1) ──────────┘ └── comment: read:filtered:control:index
//   SRA:            @SRR38958117.1 M04437:232:000000000-BNWCH:1:1101:16513:1933 length=251
//                                  └── original read name (field 2) ──────────┘
//
// SRA rewrites the identifier but fasterq-dump keeps the submitter's original
// name in field 2 (822/822 runs across every dataset checked, NCBI and DDBJ), and
// raw reads carry it as the identifier itself. Field 2 is checked first, then
// field 1, and each only counts if it is shaped like a read name: the raw
// comment `1:N:0:<index>` also splits on colons, and taken as a run id it puts
// every sample in a group of its own (each index is one sample). Neither shaped
// like a read name — SRA without original names — falls back to the
// accession/plate split.
def runIdFromReads(reads) {
    try {
        // Indexable unless it is a single path: asking "is it an array?" needs
        // Object[], which the strict parser rejects, so ask the other way round.
        def single = reads instanceof CharSequence || reads instanceof java.nio.file.Path
        def first = single ? reads : reads[0]
        def path = first as java.nio.file.Path
        def raw = java.nio.file.Files.newInputStream(path)
        def stream = path.toString().endsWith('.gz') ? new java.util.zip.GZIPInputStream(raw) : raw
        def line = new BufferedReader(new InputStreamReader(stream)).readLine()
        stream.close()
        if (!line) return null
        def fields = line.trim().replaceFirst(/^@/, '').split(/\s+/)
        def candidates = fields.size() > 1 ? [fields[1], fields[0]] : [fields[0]]
        for (name in candidates) {
            def parts = name.split(':')
            // instrument:run:flowcell:lane:tile:x:y, with a numeric run and lane.
            // The bcl2fastq comment (1:N:0:<index>) has four fields and fails this.
            if (parts.size() >= 7 && parts[1] ==~ /\d+/ && parts[3] ==~ /\d+/) {
                // The group name becomes part of a filename (e.g. <plate>_errF.pkl),
                // and Nextflow escapes colons in paths, which then don't resolve. Keep
                // it filesystem-safe while still readable as instrument_run_flowcell_lane.
                return parts[0..3].join(':').replaceAll(/[^A-Za-z0-9._-]/, '_')
            }
        }
        return null
    }
    catch (Exception e) {
        return null
    }
}

// Grouping key for AUTO_TRIM and LEARN_ERRORS: the sequencing run when we can
// recover it, else the historical accession/plate split.
//
// The assay is part of the key because one flowcell can carry more than one
// amplicon, and those differ in both length and error structure — a 16S V3-V4
// product and an 18S V4 product on the same run want their own truncation and
// their own error model. Where a run carries a single assay this is a no-op.
def plateFor(meta, reads, assay = null) {
    def base = runIdFromReads(reads)
    if (!base) {
        // No original read names to recover the sequencing run from. What is left
        // is the sample id, and a prefix of it only groups when the id has one:
        // `PLATE1_A01_S3` shares `PLATE1_A01` with its neighbours, `SRR16930995`
        // shares nothing. A base equal to the sample id puts every sample in a
        // group of one, which then trips --min_group_samples and pools the entire
        // run — the assay split is computed, keyed, and then discarded.
        def parts = meta.id.split('_')
        def derived = parts.size() > 2 ? parts[0..1].join('_') : parts[0]
        base = derived == meta.id ? null : derived
    }
    def key = (assay && assay != 'none') ? (base ? "${base}__${assay}" : assay) : base
    // Neither a run nor an assay: samples whose detection found nothing, in a
    // study with no original read names. One group that says it knows nothing,
    // rather than one group per sample that pools to the same place by accident.
    return (key ?: 'unassigned').replaceAll(/[^A-Za-z0-9._-]/, '_')
}

workflow {

    // --help lives here rather than at the top of the file: a statement outside
    // a process, workflow or function is not script-level syntax any more.
    if (params.help) {
        helpMessage()
        System.exit(0)
    }
    validateParams()

    // 1. Discover input reads
    if (params.samplesheet) {
        // ── Samplesheet mode: CSV with sample_id, run, plate_id, r1_path, r2_path, primer_pair ──
        ch_samplesheet = Channel.fromPath(params.samplesheet)
            .splitCsv(header: true)
            .filter { row ->
                // Only include selected rows
                (row.selected ?: '1') == '1'
            }
            .map { row ->
                def meta = [
                    id: "${row.run}_${row.sample_id}",
                    sample_id: row.sample_id,
                    run: row.run,
                    plate: "${row.run}_${row.plate_id}",
                    primer_pair: row.primer_pair ?: '',
                ]
                [meta, file(row.r1_path), file(row.r2_path)]
            }

        // Filter by primer pair if specified
        if (params.primers) {
            ch_samplesheet = ch_samplesheet.filter { meta, r1, r2 ->
                meta.primer_pair == params.primers
            }
        }

        ch_demuxed = ch_samplesheet

    } else if (params.input) {
        def input_dir = file(params.input)
        if (!input_dir.isDirectory()) {
            error "ERROR: --input directory does not exist: ${params.input}\nRun with --help for usage."
        }

        // 2. Optional demultiplexing
        if (params.run_demultiplex) {
            ch_raw = Channel.fromPath("${params.input}/*.fastq.gz")
                .map { fastq ->
                    def name = fastq.baseName.replace('.fastq', '')
                    def lane = name.split('_')[0]
                    [[id: lane], fastq]
                }
                .groupTuple()

            DEMULTIPLEX(ch_raw,
                        file(params.forward_bcs),
                        file(params.reverse_bcs))
            ch_demuxed = DEMULTIPLEX.out.reads.flatten()
                .filter { it.name.endsWith('.fastq.gz') }
                .map { fastq ->
                    def name = fastq.baseName.replace('.fastq', '').replace('.ctrimmed', '')
                    [[id: name], fastq]
                }
        } else {
            // Pair up R1/R2 files by sample prefix
            ch_demuxed = Channel.fromFilePairs("${params.input}/*_{R1,R2,1,2}*.fastq.gz", flat: true)
                .map { sample_id, r1, r2 ->
                    [[id: sample_id], r1, r2]
                }
        }
    }

    // 3. Remove primers with cutadapt (skip if input is already trimmed)
    // Cutadapt's own per-adapter counts are the record of which assay each sample
    // really carries, so collect the logs from whichever branch ran. Stays empty
    // when primer removal is skipped, and BUILD_VIZ handles that.
    ch_cutadapt_logs = Channel.empty()
    // Where each sample's amplicon sits on the SSU references. Only the detection
    // path can know this; the other paths were told their primers.
    ch_positions = Channel.value(file('NO_POSITIONS'))
    // Whether the assay is ribosomal at all. Only primer detection can tell —
    // when primers are supplied we are not in a position to second-guess them,
    // so assume they mean what an rRNA reference database expects.
    ch_ribosomal = Channel.value(true)
    if (params.samplesheet) {
        // Samplesheet mode: primer removal happens per primer_pair
        ch_trimmed = ch_demuxed
            .map { meta, r1, r2 ->
                if (!meta.plate) {
                    meta = meta + [plate: plateFor(meta, r1)]
                }
                [meta, r1, r2]
            }

        // If samplesheet has primer_pair and we have primer files, run cutadapt
        if (params.samplesheet && !params.skip_primer_removal) {
            ch_pair_reads = ch_trimmed.filter { meta, _r1, _r2 -> meta.primer_pair }
                .map { meta, r1, r2 -> [meta.primer_pair, meta, r1, r2] }
            // One split per distinct pair, not per sample.
            ch_pair_files = ch_pair_reads
                .map { pair, _meta, _r1, _r2 ->
                    [pair, file("${projectDir}/primers/primers-${pair}.fa")]
                }
                .unique()
            SPLIT_PRIMER_PAIR(ch_pair_files)
            ch_with_primers = ch_pair_reads
                .combine(SPLIT_PRIMER_PAIR.out.ends, by: 0)
                .map { _pair, meta, r1, r2, pfwd, prev -> [meta, r1, r2, pfwd, prev] }

            REMOVE_PRIMERS(ch_with_primers)
            ch_cutadapt_logs = REMOVE_PRIMERS.out.log
            ch_trimmed = REMOVE_PRIMERS.out.reads
                .map { meta, r1, r2, assay, readthrough ->
                    [meta + [plate: plateFor(meta, r1, assay), readthrough: readthrough], r1, r2]
                }
        }
    } else if (params.primers_fwd && params.primers_rev) {
        // Already one file per end, which is what REMOVE_PRIMERS takes: -g gets
        // the forward file for R1, -G the reverse file for R2. Handing the same
        // file to both ends trims R2 with the forward primer, and
        // --discard-untrimmed then drops ~every pair.
        ch_with_primers = ch_demuxed
            .combine(Channel.fromPath(params.primers_fwd).first())
            .combine(Channel.fromPath(params.primers_rev).first())
        REMOVE_PRIMERS(ch_with_primers)
        ch_cutadapt_logs = REMOVE_PRIMERS.out.log
        ch_trimmed = REMOVE_PRIMERS.out.reads
            .map { meta, r1, r2, assay, readthrough ->
                [meta + [plate: plateFor(meta, r1, assay), readthrough: readthrough], r1, r2]
            }
    } else {
        // Detection runs whatever happens to the reads afterwards. It answers two
        // questions that used to be one: which assay each sample belongs to, and
        // whether there is a primer on the reads to remove. Only the second can
        // send a run past cutadapt, and a run that skips cutadapt still needs the
        // first — reads whose primers were stripped before submission are still
        // two assays if that is what they are.
        DETECT_PRIMERS(ch_demuxed)
        // report is optional, so an all-samples-failed detection would leave this
        // empty, RESOLVE_PRIMER_SET would never run, and the pipeline would end
        // with no output and no error. Say so instead.
        ch_detections = DETECT_PRIMERS.out.report
            .collect(sort: true)
            .ifEmpty { error "no primers were detected in any sample — nothing to trim with" }
        RESOLVE_PRIMER_SET(ch_detections)
        // One accession can hold two libraries. Split before anything downstream
        // sees the reads, so each stream is a sample with one assay — which is
        // what the error models, the truncation lengths and the chimera table
        // all assume. Runs holding one assay come through untouched.
        SPLIT_BY_ASSAY(ch_demuxed, RESOLVE_PRIMER_SET.out.report.first())
        ch_demuxed = SPLIT_BY_ASSAY.out.reads
            .flatMap { meta, r1s, r2s ->
                def a = (r1s instanceof List ? r1s : [r1s]).sort { it.name }
                def b = (r2s instanceof List ? r2s : [r2s]).sort { it.name }
                (0..<a.size()).collect { i ->
                    def id = a[i].name.replaceAll(/_R1\.fastq\.gz$/, '')
                    // The assay rides on the name the splitter gave the stream,
                    // so plateFor() needs no lookup for a split sample.
                    def suffix = id.contains('__') ? id.substring(id.indexOf('__') + 2) : null
                    [meta + [id: id, run_id: meta.id, assay: suffix], a[i], b[i]]
                }
            }
        // Coordinates now follow the streams, which have new names.
        ch_positions = SPLIT_BY_ASSAY.out.positions
            .collectFile(name: 'assay_positions.tsv', keepHeader: true, skip: 1)
            .first()

        ch_resolved = RESOLVE_PRIMER_SET.out.report
            .map { rep -> new groovy.json.JsonSlurper().parse(rep.toFile()) }
            .first()
        ch_ribosomal = ch_resolved.map { it.ribosomal != false }

        // --skip_primer_removal is the submitter saying so; primer_set.json's
        // `trim` is the reads saying so. Either is enough to leave them alone:
        // trimming reads that carry no primer takes the front of the amplicon.
        ch_do_trim = ch_resolved.map {
            !params.skip_primer_removal && (it.trim_fwd != false || it.trim_rev != false)
        }

        // The assay key, from the resolved set rather than from cutadapt's
        // per-adapter counts, so it is the same key whether or not cutadapt runs.
        ch_assay_of = ch_resolved.map { it.assay_of ?: [:] }

        // .first() makes the resolved set a value channel, so every sample is
        // paired with it. Without it the set is a queue channel of one item, the
        // pairing stops as soon as that item is consumed, and every sample after
        // the first is silently dropped.
        ch_routed = ch_demuxed
            .combine(ch_do_trim)
            .combine(ch_assay_of)
            .branch { _meta, _r1, _r2, do_trim, _assay ->
                trim: do_trim
                keep: !do_trim
            }

        // Trim from ch_demuxed rather than from DETECT_PRIMERS' own output: every
        // sample is trimmed with the resolved set, so one whose detection found
        // nothing must still reach cutadapt.
        ch_with_primers = ch_routed.trim
            .map { meta, r1, r2, _do_trim, _assay -> [meta, r1, r2] }
            .combine(RESOLVE_PRIMER_SET.out.primers_fwd.first())
            .combine(RESOLVE_PRIMER_SET.out.primers_rev.first())
        REMOVE_PRIMERS(ch_with_primers)
        ch_cutadapt_logs = REMOVE_PRIMERS.out.log

        ch_trimmed = REMOVE_PRIMERS.out.reads
            .combine(ch_assay_of)
            .map { meta, r1, r2, assay, readthrough, assay_of ->
                // cutadapt reports no winning adapter when R1 is the end that was
                // already trimmed, so fall back to the key the set resolved.
                def key = meta.assay ?: (assay && assay != 'none' ? assay : assay_of[meta.id])
                [meta + [plate: plateFor(meta, r1, key), readthrough: readthrough], r1, r2]
            }
            .mix(ch_routed.keep.map { meta, r1, r2, _do_trim, assay_of ->
                def key = meta.assay ?: assay_of[meta.id]
                [meta + [plate: plateFor(meta, r1, key)], r1, r2]
            })
    }

    // A group too small to fit an error model is pooled rather than fitted alone.
    // DADA2 fits a parametric model over quality bins; below a few samples most
    // bins are noise, and a noisy model is worse than a slightly mismatched one
    // shared with neighbours. Pool and say so, rather than fit in silence (#7).
    ch_trimmed = ch_trimmed
        .map { meta, r1, r2 -> [meta.plate, meta, r1, r2] }
        .groupTuple(by: 0)
        .flatMap { plate, metas, r1s, r2s ->
            def pooled = metas.size() < params.min_group_samples
            if (pooled) {
                log.warn "Group '${plate}' has only ${metas.size()} sample(s) — " +
                         "pooling it for truncation and error learning " +
                         "(--min_group_samples ${params.min_group_samples})"
            }
            def key = pooled ? 'pooled' : plate
            (0..<metas.size()).collect { i -> [metas[i] + [plate: key], r1s[i], r2s[i]] }
        }

    // 4a. Auto-detect truncation lengths (or use explicit params)
    if (params.auto_trim && params.truncLen_fwd == 0 && params.truncLen_rev == 0) {
        AUTO_TRIM(ch_trimmed)

        // Collapse each group's per-sample values by --trunc_policy.
        // Read lengths ride along so TRUNC_POLICY can cap the floor at the reads
        // that exist: a floor above the read length zeroes every sample (issue #4).
        ch_trunc_policy_in = AUTO_TRIM.out.trim_params
            .map { meta, trunc_fwd, trunc_rev, read_fwd, read_rev ->
                [meta.plate, meta.id, trunc_fwd as Integer, trunc_rev as Integer,
                 read_fwd as Integer, read_rev as Integer]
            }
            .groupTuple(by: 0)

        // Primer sequences let TRUNC_POLICY resolve the expected fragment length
        // from the primer database. Only the explicit --primers_* path can supply
        // them here; without them the overlap check falls back to the structural
        // floor and says it is unchecked.
        ch_trunc_primers = (params.primers_fwd && params.primers_rev)
            ? Channel.fromPath([params.primers_fwd, params.primers_rev]).collect()
            : Channel.value([])

        TRUNC_POLICY(ch_trunc_policy_in, ch_trunc_primers)

        // Join trim params back to individual samples by plate
        ch_filter_input = ch_trimmed
            .map { meta, r1, r2 -> [meta.plate, meta, r1, r2] }
            .combine(TRUNC_POLICY.out.trim_params, by: 0)
            .map { plate, meta, r1, r2, trunc_fwd, trunc_rev ->
                [meta, r1, r2, trunc_fwd, trunc_rev]
            }

        FILTER_TRIM(ch_filter_input)
    } else {
        // Use explicit params — add them to each sample tuple
        ch_filter_input = ch_trimmed.map { meta, r1, r2 ->
            [meta, r1, r2, params.truncLen_fwd, params.truncLen_rev]
        }
        FILTER_TRIM(ch_filter_input)
    }

    // 4b. Group filtered reads by plate
    ch_by_plate = FILTER_TRIM.out.reads
        .filter { meta, r1, r2 -> r1.size() > 0 && r2.size() > 0 }
        .map { meta, r1, r2 -> [meta.plate, r1, r2] }
        .groupTuple(by: 0)
        .map { plate, r1s, r2s ->
            [[id: plate, plate: plate], r1s, r2s]
        }

    // 4c. Learn error rates per-plate
    LEARN_ERRORS(ch_by_plate)

    // 4d. Denoise per-plate using learned error rates
    //     Join filtered reads with error models by plate name
    ch_plate_reads = ch_by_plate
        .map { meta, r1s, r2s -> [meta.plate, meta, r1s, r2s] }

    ch_plate_errors = LEARN_ERRORS.out.error_models
        .map { plate, meta, errF, errR -> [plate, errF, errR] }

    ch_denoise_input = ch_plate_reads
        .join(ch_plate_errors, by: 0)
        .map { plate, meta, r1s, r2s, errF, errR ->
            [meta, r1s, r2s, errF, errR]
        }

    DENOISE(ch_denoise_input)


    // One row per sample: which primer actually matched, and how many reads.
    // Logs may be absent entirely: a run whose reads arrived trimmed never calls
    // cutadapt, and the coordinates are then the only record of the assay.
    PRIMER_ASSIGNMENT(ch_cutadapt_logs.collect().ifEmpty([]), ch_positions)
    // A value channel, because two processes read it: the ordination, to keep
    // assays that share no sequences out of one embedding, and the viz build.
    // A queue channel would deliver its one item to whichever asked first.
    ch_primer_assignment = PRIMER_ASSIGNMENT.out.tsv.first()

    // 5. Merge all sequence tables and remove chimeras
    ch_all_seqtabs = DENOISE.out.seqtab.map { meta, rds -> rds }.collect()

    MERGE_SEQTABS(ch_all_seqtabs)

    // Per-plate chimera removal already happens in DENOISE; the post-merge pass
    // catches cross-plate chimeras.
    REMOVE_CHIMERAS(MERGE_SEQTABS.out.seqtab)
    FILTER_SEQTAB(REMOVE_CHIMERAS.out.seqtab)

    // ======================================================================
    // Stage B: Taxonomy, phylogeny, renormalization
    // ======================================================================

    // 6. Assign taxonomy — one task per reference database (parallel)
    //    Build a channel of (db_name, db_path, tax_levels) tuples from params
    if (params.ref_databases) {
        def db_entries = params.ref_databases.tokenize(';')
        ch_databases = Channel.from(db_entries).map { entry ->
            // Format: "name:path:Level1,Level2,..." or "name:path" (no levels)
            def parts = entry.tokenize(':')
            def db_name = parts[0].trim()
            def db_path = file(parts[1].trim())
            def tax_levels = parts.size() > 2 ? parts[2].trim() : null
            [db_name, db_path, tax_levels]
        }
        // An rRNA database has nothing to say about a marker that is not rRNA,
        // but it answers anyway: PRJNA1287210 amplifies a denitrification gene,
        // and SILVA assigned 1047 of its 1053 ASVs to Eukaryota in a study of
        // bacteria. Wrong labels that carry confidence are worse than none, so
        // where the primers match neither SSU reference, skip taxonomy and leave
        // the ASV table to stand on its own.
        .combine(ch_ribosomal)
        .branch { _n, _p, _l, ribosomal ->
            assign: ribosomal
            skip:   true
        }

        ch_databases.skip.view { n, _p, _l, _r ->
            "[WARN] skipping taxonomy against ${n}: the detected primers match " +
            "neither the 16S nor the 18S reference, so this is not a ribosomal " +
            "assay and an rRNA database would label it confidently and wrongly"
        }

        ASSIGN_TAXONOMY(ch_databases.assign.map { n, p, l, _r -> [n, p, l] },
                        FILTER_SEQTAB.out.seqtab)

        // 9. Renormalize using the primary taxonomy database: the first one named
        //    in --ref_databases, selected by that name. Taking whichever task
        //    emitted first would work only while the process emits in input
        //    order, which is a scheduler directive set in nextflow.config — so
        //    which database classified the groups depended on a setting three
        //    files away, and would silently change to whichever of SILVA or PR2
        //    finished first without it.
        def primary_db = db_entries[0].tokenize(':')[0].trim()
        ch_primary_tax = ASSIGN_TAXONOMY.out.taxonomy
            .filter { db_name, _tax, _boot -> db_name == primary_db }
            .first()
        RENORMALIZE(FILTER_SEQTAB.out.seqtab, ch_primary_tax)
    }

    // 7. Build phylogeny (optional)
    if (params.run_phylogeny) {
        BUILD_PHYLOGENY(FILTER_SEQTAB.out.seqtab)
    }

    // ======================================================================
    // Stage C: Metadata, clustering, network, visualization
    // ======================================================================

    // 8. Load metadata (optional — if metadata file provided)
    if (params.metadata) {
        LOAD_METADATA(FILTER_SEQTAB.out.seqtab,
                      file(params.metadata),
                      params.sample_id_column)
        ch_metadata = LOAD_METADATA.out.metadata
    } else {
        ch_metadata = Channel.empty()
    }

    // 10. t-SNE clustering (samples + ASVs)
    CLUSTER_TSNE(FILTER_SEQTAB.out.seqtab, ch_primer_assignment)

    // 11. Co-occurrence network (CLR + Pearson; not SparCC despite the process
    //     name), where there is renormalized data to run it on.
    //     Renormalization is by taxonomic group, so a run with no taxonomy has
    //     no groups and no network — the ASV table is what it has.
    ch_network = Channel.empty()
    if (params.ref_databases) {
        NETWORK_SPARCC(RENORMALIZE.out.merged, params.min_prevalence)
        ch_network = NETWORK_SPARCC.out.correlations
    }

    // 11b. EarthDNA globe placement (optional — needs --earthdna_db)
    ch_globe = Channel.empty()
    if (params.earthdna_db) {
        PLACE_GLOBE(FILTER_SEQTAB.out.seqtab, file(params.earthdna_db, checkIfExists: true))
        ch_globe = PLACE_GLOBE.out.placements
    }

    // 12. Build visualization. This runs whatever else did or did not: an assay
    //     whose primers match neither SSU reference is skipped for taxonomy on
    //     purpose, and skipping its viz too would leave a finished run with
    //     nothing to look at and nothing to deploy (#51). Marine eDNA makes this
    //     ordinary rather than rare — COI metabarcoding is not ribosomal.
    //
    //     Every optional input has a sentinel. build_viz.py treats a NO_* path as
    //     absent and drops the section it would have fed, so the viz loses
    //     taxonomy, groups or edges rather than vanishing.
    ch_tax_files = (params.ref_databases
        ? ASSIGN_TAXONOMY.out.taxonomy.map { _db, tax, boot -> [tax, boot] }
            .flatten().collect()
        : Channel.empty()).ifEmpty(file('NO_TAXONOMY'))

    ch_renorm = (params.ref_databases ? RENORMALIZE.out.merged : Channel.empty())
        .ifEmpty(file('NO_RENORM'))

    BUILD_VIZ(
        FILTER_SEQTAB.out.seqtab,
        ch_renorm,
        ch_tax_files,
        ch_metadata.ifEmpty(file('NO_METADATA')),
        CLUSTER_TSNE.out.sample_tsne.ifEmpty(file('NO_SAMPLE_TSNE')),
        CLUSTER_TSNE.out.seq_tsne.ifEmpty(file('NO_SEQ_TSNE')),
        ch_network.ifEmpty(file('NO_NETWORK')),
        ch_primer_assignment,
        ch_globe.ifEmpty(file('NO_GLOBE'))
    )

    // 13. Optional: bundle static viz site (requires Node.js). The tree goes in
    //     too, or the bundled Phylogeny tab has nothing to show; run_manifest.json
    //     is written by onComplete below, after this process, and is copied into
    //     the published site from there.
    if (params.build_viz_site) {
        ch_tree = (params.run_phylogeny ? BUILD_PHYLOGENY.out.tree : Channel.empty())
            .ifEmpty(file('NO_TREE'))
        BUNDLE_VIZ_SITE(
            BUILD_VIZ.out.json.collect(),
            BUILD_VIZ.out.json_gz.collect(),
            ch_tree
        )
    }

    // ============================================================================
    // Pipeline completion handler
    // ============================================================================

    workflow.onComplete = {
        def msg = """\
            Pipeline completed at : ${workflow.complete}
            Duration              : ${workflow.duration}
            Success               : ${workflow.success}
            Exit status           : ${workflow.exitStatus}
            Output directory      : ${params.outdir}
            """.stripIndent()

        println msg

        // Run manifest — record what was actually run (pipeline version, resolved parameters,
        // per-process tool images, reference databases) so downstream reporting (omc-platform
        // Methods drafting + agents) can state it instead of "not specified in the outputs".
        // Published into viz/ alongside provenance.json.
        try {
            def vizDir = new File("${params.outdir}/viz")
            if (vizDir.exists()) {
                // Provenance that survives the container. workflow.commitId is null for
                // every run launched from the .sif (there is no git repo inside), which is
                // how this pipeline actually runs — so fall back to the SHA baked in at
                // build time. scriptId is the MD5 of main.nf and pins the source even when
                // both of those are missing.
                def sysEnv = System.getenv()
                def bakedSha = sysEnv['DANASEQ_GIT_SHA']
                def toolVersions = null
                try {
                    def probe = new File("${workflow.projectDir}/bin/tool_versions.sh")
                    if (probe.exists()) {
                        def proc = ["bash", probe.absolutePath].execute()
                        def out = new StringBuffer()
                        def err = new StringBuffer()
                        proc.consumeProcessOutput(out, err)
                        proc.waitForOrKill(120000)
                        toolVersions = new groovy.json.JsonSlurper().parseText(out.toString())
                    }
                } catch (Exception e) {
                    println "[WARN] tool version probe failed: ${e.message}"
                }

                def manifest = [
                    pipeline            : "${workflow.manifest.name} v${workflow.manifest.version}",
                    // Null when run from the .sif; bakedSha is then the only real answer.
                    revision            : (workflow.revision ?: workflow.commitId ?: null),
                    commit_id           : (workflow.commitId ?: bakedSha),
                    // Where commit_id came from, as a token rather than a sentence:
                    // this is a field a reader switches on, and 'git-checkout' /
                    // 'container-build' / 'unknown' can be matched without parsing
                    // prose. Absent commit_id, script_id below still pins the source.
                    commit_source       : (workflow.commitId ? 'git-checkout'
                                           : (bakedSha ? 'container-build' : 'unknown')),
                    container_git_ref   : sysEnv['DANASEQ_GIT_REF'],
                    container_built     : sysEnv['DANASEQ_BUILD_DATE'],
                    // MD5 of main.nf — identifies the source even with no git and no build arg.
                    script_id           : workflow.scriptId,
                    // What each tool actually reported, not what the env spec asked for.
                    tool_versions       : toolVersions,
                    nextflow_version    : "${nextflow.version}",
                    command_line        : workflow.commandLine,
                    started             : "${workflow.start}",
                    completed           : "${workflow.complete}",
                    duration            : "${workflow.duration}",
                    success             : workflow.success,
                    // process -> container image; image tags give tool versions
                    containers          : workflow.container,
                    reference_databases : params.ref_databases,
                    taxonomy_seed       : params.taxonomy_seed,
                    denoise             : 'papa2 (DADA2-compatible)',
                    parameters          : [
                        skip_primer_removal  : params.skip_primer_removal,
                        primer_error_rate    : params.primer_error_rate,
                        readthrough_min_overlap : params.readthrough_min_overlap,
                        // added on main while this branch was open — a manifest that omits
                        // a parameter is the same failure as one that reports a stale version
                        primer_detect_reads  : params.primer_detect_reads,
                        min_group_samples    : params.min_group_samples,
                        auto_trim            : params.auto_trim,
                        auto_trim_min_quality: params.auto_trim_min_quality,
                        maxEE                : params.maxEE,
                        truncQ               : params.truncQ,
                        maxN                 : params.maxN,
                        truncLen_fwd         : params.truncLen_fwd,
                        truncLen_rev         : params.truncLen_rev,
                        trunc_policy         : params.trunc_policy,
                        min_overlap          : params.min_overlap,
                        chimera_method       : params.chimera_method,
                        min_seq_length       : params.min_seq_length,
                        min_reads            : params.min_reads,
                        min_samples          : params.min_samples,
                        min_seqs             : params.min_seqs,
                    ],
                ]
                new File(vizDir, 'run_manifest.json').text =
                    groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(manifest))
                println "[INFO] Wrote run manifest: ${params.outdir}/viz/run_manifest.json"
                // The bundled site (--build_viz_site) was built before this handler
                // ran, so hand it the manifest now; its loader reads data/run_manifest.json.
                def siteData = new File("${params.outdir}/site/dist/data")
                if (siteData.isDirectory()) {
                    new File(siteData, 'run_manifest.json').text = new File(vizDir, 'run_manifest.json').text
                    println "[INFO] Copied run manifest into ${params.outdir}/site/dist/data/"
                }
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
