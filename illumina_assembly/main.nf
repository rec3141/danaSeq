#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

// ============================================================================
// Illumina Assembly Pipeline - Nextflow DSL2
// ============================================================================
//
// Illumina paired-end metagenomic assembly pipeline.
// Processes reads through BBTools QC (optical dedup, tile filtering, adapter
// trimming, artifact/PhiX removal, human decontamination), three-phase error
// correction, normalization, read merging, four parallel assemblers (Tadpole,
// Megahit, SPAdes, metaSPAdes), cascade deduplication, mapping, and depth
// calculation.
//
// Produces assembly FASTA + depths.txt + BAMs that can be fed into
// mag_analysis for downstream binning, annotation, taxonomy, etc.
//
// Supports per-sample (default) and co-assembly (--coassembly) modes.
//
// Usage:
//   nextflow run main.nf --input /path/to/reads --human_ref /path/to/ref -resume
//
// ============================================================================

// ============================================================================
// Help message
// ============================================================================

def helpMessage() {
    log.info """
    =========================================
     Illumina Assembly Pipeline
     https://github.com/rec3141/danaSeq
    =========================================

    Usage:
      nextflow run main.nf --input /path/to/reads --human_ref /path/to/ref [options] -resume

    Required:
      --input DIR        Input directory containing paired-end *_R1_*.fastq.gz reads
      --outdir DIR       Output directory [default: results]

    Caching:
      --store_dir DIR    Persistent cache directory (storeDir); completed processes are
                         skipped across runs even after work/ cleanup. Off by default.

    Mode:
      --coassembly       Co-assemble all samples together (default: per-sample assembly)
      --allow_single_end Use a file with no mate as a single-end sample instead of
                         failing. Single-end samples skip bbmerge (ecco, merging) and
                         metaSPAdes, and go to Tadpole, Megahit and SPAdes as single
                         reads. [default: false]

    Preprocessing:
      --min_readlen N    Minimum read length after trimming [default: 70]
      --run_remove_human Remove human reads (removehuman.sh) [default: true]
      --human_ref PATH   Path to BBTools human reference index
      --run_fastqc       Run FastQC on final preprocessed reads [default: true]

    Normalization:
      --run_normalize    Enable bbnorm coverage normalization [default: true]

    Assembly:
      --run_tadpole      Run Tadpole assembler [default: true]
      --run_megahit      Run Megahit assembler [default: true]
      --run_spades       Run SPAdes assembler [default: true]
      --run_metaspades   Run metaSPAdes assembler [default: true]

    Mapping:
      --run_mapping      Map reads back and compute depths [default: true]

    Deduplication:
      --dedupe_identity N  Final deduplication identity threshold [default: 98]
      --min_contig_len N   Minimum contig length after deduplication [default: 500]

    Resources:
      --assembly_cpus N     CPUs for assembly/preprocessing [default: 24]
      --assembly_memory STR Memory for assembly [default: '250 GB']

    Output:
      results/assembly/<sample>/<sample>.dedupe.fasta   Final assembly
      results/mapping/<sample>/<sample>.depths.txt      Depth table (MetaBAT2 format)
      results/mapping/<sample>/<sample>.sorted.bam      Alignments

    These outputs can be passed to mag_analysis:
      mag_analysis/run-mag-analysis.sh \\
          --assembly results/assembly/<sample>/<sample>.dedupe.fasta \\
          --depths results/mapping/<sample>/<sample>.depths.txt \\
          --bam_dir results/mapping/<sample>/
    """.stripIndent()
}

def validateParams() {
    if (params.help) {
        helpMessage()
        System.exit(0)
    }
    if (workflow.profile.tokenize(',').contains('slurm') && !params.slurm_account) {
        log.error "ERROR: -profile slurm requires --slurm_account <account>. There is no default; SLURM rejects jobs submitted without a valid account."
        System.exit(1)
    }
    if (!params.input) {
        log.error "ERROR: --input is required. Provide path to directory containing *_R1_*.fastq.gz files. Run with --help for usage."
        System.exit(1)
    }
    // human_ref has a non-null default, so test that the index is actually
    // there; REMOVE_HUMAN runs under errorStrategy 'ignore' and would
    // otherwise fail quietly for every sample.
    if (params.run_remove_human && !(params.human_ref && file(params.human_ref).exists())) {
        log.error "ERROR: --run_remove_human requires --human_ref (path to BBTools human reference index directory); " +
                  "not found: ${params.human_ref}. Pass --human_ref PATH or --run_remove_human false."
        System.exit(1)
    }
}

// ============================================================================
// Import modules
// ============================================================================

include { CLUMPIFY }               from './modules/preprocess'
include { CLUMPIFY_SE }            from './modules/preprocess'
include { FILTER_BY_TILE }         from './modules/preprocess'
include { BBDUK_TRIM }             from './modules/preprocess'
include { BBDUK_FILTER }           from './modules/preprocess'
include { REMOVE_HUMAN }           from './modules/preprocess'
include { FASTQC }                 from './modules/preprocess'
include { ERROR_CORRECT_ECCO }     from './modules/error_correct'
include { ERROR_CORRECT_ECC }      from './modules/error_correct'
include { ERROR_CORRECT_TADPOLE }  from './modules/error_correct'
include { NORMALIZE_READS }        from './modules/normalize'
include { MERGE_READS }            from './modules/merge_reads'
include { QUALITY_TRIM }           from './modules/merge_reads'
include { ASSEMBLE_TADPOLE }       from './modules/assembly'
include { ASSEMBLE_MEGAHIT }       from './modules/assembly'
include { ASSEMBLE_SPADES }        from './modules/assembly'
include { ASSEMBLE_METASPADES }    from './modules/assembly'
include { DEDUPE_ASSEMBLIES }      from './modules/dedupe'
include { MAP_READS_BBMAP }        from './modules/mapping'
include { CALCULATE_DEPTHS }       from './modules/mapping'

// ============================================================================
// Main workflow
// ============================================================================

// Strip Illumina mate and lane suffixes (e.g. _S1_L001_R1_001.fastq.gz,
// _R1.fastq.gz) while preserving underscores inside the sample name.
def deriveSampleId(String filename) {
    def stem = filename.replaceFirst(/\.f(?:ast)?q(?:\.gz)?$/, '')
    if (stem =~ /_R1(?:_|$)/) {
        return stem.replaceFirst(/(?:_S\d+)?(?:_L\d+)?_R1(?:_(?!.*_R1(?:_|$)).*)?$/, '')
    }
    return stem.replaceFirst(/(?:_S\d+)?(?:_L\d+)?_1$/, '')
}

def discoverReads() {
    def input_dir = file(params.input)
    if (!input_dir.isDirectory()) {
        error "ERROR: --input directory does not exist: ${params.input}\nRun with --help for usage."
    }

    // A mate token is the last _R1/_R2 before the extension; earlier ones are
    // part of the sample name (cohort_R2_sub3_R1_001 is an R1).
    def isR2 = { f -> f.name.toString() =~ /_R2(?:_(?!.*_R[12](?:_|\.|$))[^\/]*)?\.f(?:ast)?q(?:\.gz)?$/ }
    def r1_files = (file("${params.input}/*_R1_*.fastq.gz") +
                    file("${params.input}/*_R1.fastq.gz")).unique().findAll { !isR2(it) }
    def r2_files = (file("${params.input}/*_R2_*.fastq.gz") +
                    file("${params.input}/*_R2.fastq.gz")).unique().findAll { isR2(it) }
    if (!r1_files && !(params.allow_single_end && r2_files)) {
        error "ERROR: No *_R1_*.fastq.gz files found in ${params.input}.\nRun with --help for usage."
    }

    // A file with no mate is an error unless --allow_single_end, which makes it
    // a single-end sample: [id:, single_end: true], reads, null.
    def orphan = { f, mate ->
        if (!params.allow_single_end) {
            error "ERROR: Missing ${mate} mate for ${f}.\n" +
                  "Pass --allow_single_end to assemble unpaired files as single-end samples."
        }
        log.warn "No ${mate} mate for ${f.name}: using it as a single-end sample"
    }

    def samples = []
    def paired_r2 = [] as Set
    r1_files.each { r1 ->
        def name = r1.name.toString()
        def sample_id = deriveSampleId(name)
        def r2_name = (name =~ /_R1_/)
            ? name.replaceFirst(/(.*)_R1_/, '$1_R2_')
            : name.replaceFirst(/_R1(\.fastq\.gz)$/, '_R2$1')
        def r2 = r1.resolveSibling(r2_name)
        if (r2.exists()) {
            samples << [sample_id, r1, r2]
            paired_r2 << r2.name.toString()
        } else {
            orphan(r1, 'R2')
            samples << [sample_id, r1, null]
        }
    }
    r2_files.findAll { !(it.name.toString() in paired_r2) }.each { r2 ->
        orphan(r2, 'R1')
        // Name it as its R1 would be, so both mates of a sample get one ID.
        def name = r2.name.toString()
        def as_r1 = (name =~ /_R2_/)
            ? name.replaceFirst(/(.*)_R2_/, '$1_R1_')
            : name.replaceFirst(/_R2(\.fastq\.gz)$/, '_R1$1')
        samples << [deriveSampleId(as_r1), r2, null]
    }

    def dups = samples.countBy { it[0] }.findAll { k, v -> v > 1 }
    if (dups) {
        error "ERROR: Duplicate sample IDs: ${dups.keySet().join(', ')}"
    }

    return samples.sort { it[0] }.collect { id, r1, r2 ->
        r2 ? [[id: id], r1, r2] : [[id: id, single_end: true], r1, null]
    }
}

workflow {

    main:

    validateParams()

    // 1. Discover input reads — scan for *_R1_*.fastq.gz and auto-derive R2
    def samples = discoverReads()

    def n_se = samples.count { it[0].single_end }
    log.info "Detected ${samples.size() - n_se} paired-end samples" + (n_se ? " and ${n_se} single-end samples" : "")
    log.info "Mode: ${params.coassembly ? 'co-assembly' : 'per-sample assembly'}"

    // [meta, r1, r2] tuples; single-end samples carry meta.single_end and no r2.
    // From clumpify on, a paired sample is one interleaved file and a
    // single-end sample one plain file, so most steps take either; those that
    // need pairs (bbmerge's ecco and merging, metaSPAdes) see paired samples only.
    def isSE = { it[0].single_end as boolean }
    ch_raw_reads = Channel.fromList(samples)

    // ======================================================================
    // 2. Preprocessing (per-sample)
    // ======================================================================

    CLUMPIFY(ch_raw_reads.filter { !isSE(it) })
    CLUMPIFY_SE(ch_raw_reads.filter(isSE).map { meta, r1, r2 -> [meta, r1] })
    FILTER_BY_TILE(CLUMPIFY.out.reads.mix(CLUMPIFY_SE.out.reads))
    BBDUK_TRIM(FILTER_BY_TILE.out.reads)
    BBDUK_FILTER(BBDUK_TRIM.out.reads)

    if (params.run_remove_human) {
        REMOVE_HUMAN(BBDUK_FILTER.out.reads)
        ch_filtered = REMOVE_HUMAN.out.reads
    } else {
        ch_filtered = BBDUK_FILTER.out.reads
    }

    if (params.run_fastqc) {
        FASTQC(ch_filtered)
    }

    // ======================================================================
    // 3. Error correction (per-sample)
    // ======================================================================

    // ecco corrects from pair overlaps; single-end samples skip it.
    ERROR_CORRECT_ECCO(ch_filtered.filter { !isSE(it) })
    ERROR_CORRECT_ECC(ERROR_CORRECT_ECCO.out.reads.mix(ch_filtered.filter(isSE)))
    ERROR_CORRECT_TADPOLE(ERROR_CORRECT_ECC.out.reads)

    ch_corrected = ERROR_CORRECT_TADPOLE.out.reads

    // ======================================================================
    // 4. Normalization (optional, per-sample)
    // ======================================================================

    if (params.run_normalize) {
        NORMALIZE_READS(ch_corrected)
        ch_for_merge = NORMALIZE_READS.out.reads
        ch_normalized = NORMALIZE_READS.out.reads
    } else {
        ch_for_merge = ch_corrected
        ch_normalized = ch_corrected
    }

    // ======================================================================
    // 5. Read merging (per-sample)
    // ======================================================================

    // Single-end samples have nothing to merge: all their reads go straight to
    // quality trimming and on to the assemblers as single reads.
    MERGE_READS(ch_for_merge.filter { !isSE(it) })
    QUALITY_TRIM(MERGE_READS.out.unmerged.mix(ch_for_merge.filter(isSE)))

    ch_merged   = MERGE_READS.out.merged
    ch_qtrimmed = QUALITY_TRIM.out.reads.filter { !isSE(it) }
    ch_se_reads = QUALITY_TRIM.out.reads.filter(isSE)
    ch_pe_normalized = ch_normalized.filter { !isSE(it) }

    // ======================================================================
    // 6. Assembly
    // ======================================================================

    if (params.coassembly) {
        // Co-assembly mode: combine all samples' reads into one assembly.
        // Channel.combine() with value channels holding lists flattens them
        // (we want [coasm_meta, [m1,m2,m3], [q1,q2,q3]], not [coasm_meta, m1, m2, m3, q1, q2, q3]).
        // So we mix tagged emissions and reconstruct the tuple in one closure.
        def coasm_meta = [id: 'coassembly']

        ch_coasm_input = ch_merged.map   { meta, reads -> [reads, 'merged'] }
            .mix(ch_se_reads.map { meta, reads -> [reads, 'merged'] })
            .mix(ch_qtrimmed.map { meta, reads -> [reads, 'qtrimmed'] })
            .toList()
            .map { items ->
                def m = items.findAll { it[1] == 'merged'   }.collect { it[0] }
                def q = items.findAll { it[1] == 'qtrimmed' }.collect { it[0] }
                [coasm_meta, m, q]
            }

        // metaSPAdes takes paired-end reads only; with no paired samples it is skipped.
        ch_coasm_normalized = ch_pe_normalized.map { meta, reads -> reads }.toList()
            .filter { files -> files }
            .map { files -> [coasm_meta, files] }

        ch_assembly_contigs = Channel.empty()

        if (params.run_tadpole) {
            ASSEMBLE_TADPOLE(ch_coasm_input)
            ch_assembly_contigs = ch_assembly_contigs.mix(ASSEMBLE_TADPOLE.out.contigs)
        }
        if (params.run_megahit) {
            ASSEMBLE_MEGAHIT(ch_coasm_input)
            ch_assembly_contigs = ch_assembly_contigs.mix(ASSEMBLE_MEGAHIT.out.contigs)
        }
        if (params.run_spades) {
            ASSEMBLE_SPADES(ch_coasm_input)
            ch_assembly_contigs = ch_assembly_contigs.mix(ASSEMBLE_SPADES.out.contigs)
        }
        if (params.run_metaspades) {
            ASSEMBLE_METASPADES(ch_coasm_normalized)
            ch_assembly_contigs = ch_assembly_contigs.mix(ASSEMBLE_METASPADES.out.contigs)
        }

        ch_for_dedupe = ch_assembly_contigs
            .map { meta, contigs -> contigs }
            .collect()
            .map { contigs_list -> [coasm_meta, contigs_list] }

        DEDUPE_ASSEMBLIES(ch_for_dedupe)

        if (params.run_mapping) {
            // Map each sample back to the co-assembly
            ch_map_input = ch_filtered.combine(DEDUPE_ASSEMBLIES.out.assembly.map { meta, asm -> asm })
                .map { meta, reads, asm -> [meta, reads, asm] }

            MAP_READS_BBMAP(ch_map_input)

            // Bundle BAMs + the assembly with a single mix/toList — same dodge as
            // above to keep .combine from flattening the list-of-bams.
            ch_depth_input = MAP_READS_BBMAP.out.bam.map { meta, bam, bai -> [bam, 'bam'] }
                .mix(DEDUPE_ASSEMBLIES.out.assembly.map { meta, asm -> [asm, 'asm'] })
                .toList()
                .map { items ->
                    def bams = items.findAll { it[1] == 'bam' }.collect { it[0] }
                    def asm  = items.findAll { it[1] == 'asm' }.collect { it[0] }[0]
                    [coasm_meta, bams, asm]
                }

            CALCULATE_DEPTHS(ch_depth_input)
        }

    } else {
        // Per-sample assembly mode (default)

        // A single-end sample's reads go in as single reads, with no paired library.
        ch_assembly_input = ch_merged.join(ch_qtrimmed)
            .map { meta, merged, qtrimmed -> [meta, merged, qtrimmed] }
            .mix(ch_se_reads.map { meta, reads -> [meta, reads, []] })

        ch_assembly_contigs = Channel.empty()

        if (params.run_tadpole) {
            ASSEMBLE_TADPOLE(ch_assembly_input)
            ch_assembly_contigs = ch_assembly_contigs.mix(ASSEMBLE_TADPOLE.out.contigs)
        }
        if (params.run_megahit) {
            ASSEMBLE_MEGAHIT(ch_assembly_input)
            ch_assembly_contigs = ch_assembly_contigs.mix(ASSEMBLE_MEGAHIT.out.contigs)
        }
        if (params.run_spades) {
            ASSEMBLE_SPADES(ch_assembly_input)
            ch_assembly_contigs = ch_assembly_contigs.mix(ASSEMBLE_SPADES.out.contigs)
        }
        if (params.run_metaspades) {
            ASSEMBLE_METASPADES(ch_pe_normalized)
            ch_assembly_contigs = ch_assembly_contigs.mix(ASSEMBLE_METASPADES.out.contigs)
        }

        ch_for_dedupe = ch_assembly_contigs
            .groupTuple()
            .map { meta, contigs_list -> [meta, contigs_list.flatten()] }

        DEDUPE_ASSEMBLIES(ch_for_dedupe)

        if (params.run_mapping) {
            ch_map_input = ch_filtered.join(DEDUPE_ASSEMBLIES.out.assembly)
                .map { meta, reads, asm -> [meta, reads, asm] }

            MAP_READS_BBMAP(ch_map_input)

            ch_depth_input = MAP_READS_BBMAP.out.bam
                .join(DEDUPE_ASSEMBLIES.out.assembly)
                .map { meta, bam, bai, asm -> [meta, [bam], asm] }

            CALCULATE_DEPTHS(ch_depth_input)
        }
    }

    workflow.onComplete = {
        def msg = """\
            Pipeline completed at : ${workflow.complete}
            Duration              : ${workflow.duration}
            Success               : ${workflow.success}
            Exit status           : ${workflow.exitStatus}
            Output directory      : ${params.outdir}

            Next step: run mag_analysis on these outputs:
              --assembly <outdir>/assembly/<sample>/<sample>.dedupe.fasta
              --depths   <outdir>/mapping/<sample>/<sample>.depths.txt
              --bam_dir  <outdir>/mapping/<sample>/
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
