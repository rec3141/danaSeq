// Primer removal with cutadapt, and a record of what it actually matched.
//
// PRIMER_ASSIGNMENT turns cutadapt's own per-adapter counts into one row per
// sample, so which assay a sample really carries is reported rather than
// recomputed downstream from taxonomy. It states only what was observed — the
// primer name and read counts — because a primer FASTA carries nothing else.
//
// Three stages:
//   1. DETECT_PRIMERS: samples reads once and matches their 5' ends against the
//      curated table in bin/primer_db.py, falling back to a de-novo consensus,
//      and reports what it found for that one sample
//   2. RESOLVE_PRIMER_SET: reduces those per-sample reports to the one set the
//      whole run is trimmed with
//   3. REMOVE_PRIMERS: one cutadapt pass, -g for R1 and -G for R2 from separate
//      files, so an end whose primer was stripped before submission is left
//      alone while the other end is still trimmed, with --discard-untrimmed
//
// If metadata provides a primer_pair column, DETECT_PRIMERS is skipped.

process DETECT_PRIMERS {
    tag "${meta.id}"
    label 'process_low'
    conda "${projectDir}/envs/python.yml"
    publishDir "${params.outdir}/trimmed/detected", mode: 'copy', pattern: "*.json"

    input:
    tuple val(meta), path(r1), path(r2)

    output:
    // Evidence only. What a sample is trimmed with comes from RESOLVE_PRIMER_SET,
    // so a sample that yields no consensus reports nothing and still goes on to
    // REMOVE_PRIMERS with the set its assay-mates resolved.
    path("${meta.id}_detected.json"), emit: report, optional: true

    script:
    """
    detect_primers.py "${r1}" "${r2}" \
        -o detected_primers.fa \
        --json "${meta.id}_detected.json" \
        --sample "${meta.id}" \
        -n ${params.primer_detect_reads}
    """
}


// Reduce the per-sample detections to the one set the whole run is trimmed with.
// Handing cutadapt one adapter per sample lets it pick a different winner in each
// one, and plateFor() keys the AUTO_TRIM and LEARN_ERRORS groups on which it
// picked — so a single assay would be split into as many error models as there
// are samples. The set still holds several primers where a run really carries
// several assays; cutadapt chooses per read.
process RESOLVE_PRIMER_SET {
    label 'process_low'
    conda "${projectDir}/envs/python.yml"
    publishDir "${params.outdir}/trimmed", mode: 'copy',
        pattern: "{primer_set.json,assay_positions.tsv}"

    input:
    path(detections)

    output:
    path("primer_set_fwd.fa"),   emit: primers_fwd
    path("primer_set_rev.fa"),   emit: primers_rev
    path("primer_set.json"),     emit: report
    path("assay_positions.tsv"), emit: positions

    script:
    """
    resolve_primer_set.py ${detections} \
        --fwd-out primer_set_fwd.fa \
        --rev-out primer_set_rev.fa \
        --positions assay_positions.tsv \
        --json primer_set.json
    """
}


// Split a bundled pair file into its two ends, so every path into REMOVE_PRIMERS
// hands it one file per end. primers-<FWD>-<REV>.fa holds the forward record
// first and the reverse second, which is the only thing that says which is which
// — the headers carry primer names, not ends.
process SPLIT_PRIMER_PAIR {
    tag "${pair}"
    label 'process_low'
    conda "${projectDir}/envs/python.yml"

    input:
    tuple val(pair), path(primer_file)

    output:
    tuple val(pair), path("${pair}_fwd.fa"), path("${pair}_rev.fa"), emit: ends

    script:
    """
    split_primer_pair.py "${primer_file}" "${pair}_fwd.fa" "${pair}_rev.fa"
    """
}


// One accession is supposed to be one library. Where it holds two — a 16S run
// and an 18S run concatenated — split it, so each assay is denoised with its own
// truncation length and error model, and so chimera detection has a table whose
// samples share an amplicon. A run carrying one assay passes through unchanged
// and keeps its name.
process SPLIT_BY_ASSAY {
    tag "${meta.id}"
    label 'process_low'
    conda "${projectDir}/envs/python.yml"

    input:
    tuple val(meta), path(r1), path(r2)
    path(primer_set)

    output:
    tuple val(meta), path("*_R1.fastq.gz"), path("*_R2.fastq.gz"), emit: reads
    path("${meta.id}_positions.tsv"), emit: positions

    script:
    """
    split_by_assay.py \
        --primer-set ${primer_set} \
        --id "${meta.id}" \
        --r1 ${r1} --r2 ${r2} \
        --min-share ${params.split_min_share} \
        --positions "${meta.id}_positions.tsv"
    """
}


process REMOVE_PRIMERS {
    tag "${meta.id}"
    cpus 1
    conda "${projectDir}/envs/python.yml"
    publishDir "${params.outdir}/trimmed", mode: 'copy', pattern: "*_cutadapt*.log", enabled: !params.store_dir
    storeDir params.store_dir ? "${params.store_dir}/trimmed" : null

    input:
    tuple val(meta), path(r1), path(r2), path(primer_fwd), path(primer_rev)

    output:
    // ASSAY is the adapter cutadapt matched most often — the sample's amplicon,
    // as observed rather than declared. It rides along with the reads so error
    // models and truncation can be grouped per assay without a second pass over
    // the logs (issue #7).
    // READTHROUGH is the share (0-1) of R1 and of R2 reads that ran through into
    // the opposite primer, "fwd,rev". AUTO_TRIM leaves those ends untruncated.
    tuple val(meta), path("${meta.id}_R1.trimmed.fastq.gz"), path("${meta.id}_R2.trimmed.fastq.gz"), env('ASSAY'), env('READTHROUGH'), emit: reads
    path("${meta.id}_cutadapt.log"), emit: log
    path("${meta.id}_cutadapt_3prime.log"), emit: log_3prime

    script:
    """
    # One adapter option per end, and none for an end with nothing to remove:
    # cutadapt given an empty adapter file matches nothing, and with
    # --discard-untrimmed that empties the run.
    # if-blocks, not `[ -s f ] && ...`: the script runs under `bash -ue`, where a
    # test that fails is a command that failed and kills the task.
    ARGS=""
    if [ -s "${primer_fwd}" ]; then ARGS="\$ARGS -g file:${primer_fwd}"; fi
    if [ -s "${primer_rev}" ]; then ARGS="\$ARGS -G file:${primer_rev}"; fi

    # --discard-untrimmed drops a pair when the filter applies to it. With both
    # ends trimmed that reads as "either mate carried no primer". With one end
    # trimmed the other mate never carries one, so requiring both is the only way
    # any pair survives.
    PAIR_FILTER=both
    if [ -s "${primer_fwd}" ] && [ -s "${primer_rev}" ]; then PAIR_FILTER=any; fi

    # --revcomp: a study deposited in mixed orientation carries the forward
    # primer on part of R1 and the reverse on the rest, so neither file is an
    # end and --discard-untrimmed drops whichever half is the other way round.
    # cutadapt tries each pair both ways and keeps the orientation that matches,
    # swapping the mates together so their IDs still pair. On reads that are all
    # one way round it changes nothing — byte-identical output, 0 reads flipped.
    cutadapt \$ARGS \\
        --revcomp \\
        --discard-untrimmed \\
        --pair-filter=\$PAIR_FILTER \\
        -j ${task.cpus} \\
        -e ${params.primer_error_rate} \\
        -o ${meta.id}_R1.5prime.fastq.gz \\
        -p ${meta.id}_R2.5prime.fastq.gz \\
        ${r1} ${r2} \\
        > ${meta.id}_cutadapt.log 2>&1

    # Second pass: primer read-through at the 3' end. An amplicon shorter than
    # the reads leaves each read running on through the opposite primer, the
    # adapter, the index and poly-G. That tail has to go before denoising:
    # mergePairs(trimOverhang) only clips it from the merged sequence, after
    # dada() has already dereplicated whole reads, and a noisy tail makes nearly
    # every read unique and collapses the sample to a handful of ASVs. R1 ends in
    # the reverse primer's reverse complement, R2 in the forward primer's.
    # A separate pass, so the 5' pass, its --discard-untrimmed and the log the
    # assay is read from stay as they are: a 3' match alone never keeps a pair.
    # --minimum-length 1 drops pairs trimmed to nothing (primer dimers), which
    # would otherwise reach FILTER_TRIM and AUTO_TRIM as empty records.
    ARGS3=""
    if [ -s "${primer_rev}" ]; then
        readthrough_adapters.py "${primer_rev}" r1_3prime.fa --min-overlap ${params.readthrough_min_overlap}
        ARGS3="\$ARGS3 -a file:r1_3prime.fa"
    fi
    if [ -s "${primer_fwd}" ]; then
        readthrough_adapters.py "${primer_fwd}" r2_3prime.fa --min-overlap ${params.readthrough_min_overlap}
        ARGS3="\$ARGS3 -A file:r2_3prime.fa"
    fi
    if [ -n "\$ARGS3" ]; then
        cutadapt \$ARGS3 \\
            --minimum-length 1 \\
            -j ${task.cpus} \\
            -e ${params.primer_error_rate} \\
            -o ${meta.id}_R1.trimmed.fastq.gz \\
            -p ${meta.id}_R2.trimmed.fastq.gz \\
            ${meta.id}_R1.5prime.fastq.gz ${meta.id}_R2.5prime.fastq.gz \\
            > ${meta.id}_cutadapt_3prime.log 2>&1
        rm -f ${meta.id}_R1.5prime.fastq.gz ${meta.id}_R2.5prime.fastq.gz
    else
        mv ${meta.id}_R1.5prime.fastq.gz ${meta.id}_R1.trimmed.fastq.gz
        mv ${meta.id}_R2.5prime.fastq.gz ${meta.id}_R2.trimmed.fastq.gz
        echo "no primer on either end to trim as read-through" > ${meta.id}_cutadapt_3prime.log
    fi
    # Share (0-1) of R1 and of R2 reads that ran through into the opposite
    # primer, from cutadapt's own counts; empty for an end it did not trim.
    # `|| true`: grep finding nothing is not a failure, and the script runs -e.
    share() {
        { grep -E "Read \$1 with adapter" ${meta.id}_cutadapt_3prime.log || true; } \\
            | sed -E 's/.*\\(([0-9.]+)%\\).*/\\1/' | awk '{ printf "%.4f", \$1 / 100 }'
    }
    export READTHROUGH="\$(share 1),\$(share 2)"

    # Winning 5' adapter, straight out of cutadapt's own per-adapter counts.
    # "none" when nothing matched — a sample with no assay must not silently
    # join whichever group happens to be first.
    ASSAY=\$(awk '/^=== First read: Adapter/{n=\$5}
                  /Trimmed: [0-9]+ times/{
                      if (match(\$0, /Trimmed: [0-9]+/)) {
                          v = substr(\$0, RSTART+9, RLENGTH-9) + 0
                          if (v > best) { best = v; bn = n }
                      }
                  }
                  END { print (bn == "" ? "none" : bn) }' "${meta.id}_cutadapt.log")
    export ASSAY

    echo "[INFO] ${meta.id}: primer removal complete (\$ARGS), assay=\$ASSAY, 3' read-through R1,R2=\$READTHROUGH" >&2
    """
}

process PRIMER_ASSIGNMENT {
    tag "primer_assignment"
    label 'process_low'
    conda "${projectDir}/envs/python.yml"
    publishDir "${params.outdir}/trimmed", mode: 'copy'

    input:
    path(cutadapt_logs)
    path(positions)

    output:
    path("primer_assignment.tsv"), emit: tsv

    script:
    // A pre-trimmed run produces no cutadapt log, so the coordinates are the
    // whole record. Both inputs are optional in practice and either may be empty.
    def pos_arg = positions.name != 'NO_POSITIONS' ? "--positions ${positions}" : ''
    """
    parse_primer_assignment.py primer_assignment.tsv ${pos_arg} ${cutadapt_logs}
    """
}
