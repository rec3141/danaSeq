// Assembly: Tadpole, Megahit, SPAdes, metaSPAdes

// In co-assembly mode every assembler receives a list of per-sample files
// (one merged + one qtrimmed per sample). A Nextflow path list renders as a
// space-separated string, which none of the tools parse, so each process
// turns it into what its tool accepts: Tadpole and Megahit take comma lists,
// SPAdes takes a YAML dataset in which one library may span several files.
def fileList(f) { (f instanceof List ? f : [f]).collect { it.toString() } }
def csv(f)      { fileList(f).join(',') }
// SPAdes resolves relative YAML paths against the YAML file's directory; the
// staged inputs sit beside it, so bare names are enough.
def yamlList(f) { fileList(f).collect { '"' + it + '"' }.join(', ') }
// A single-end sample (main.nf --allow_single_end) comes with an empty
// paired-read list (qtrimmed); its reads are in the single-read list (merged).
def hasFiles(f) { !fileList(f).isEmpty() }

process ASSEMBLE_TADPOLE {
    tag "${meta.id}"
    label 'process_high'
    conda "${projectDir}/conda-envs/dana-illumina-mag-bbmap"
    publishDir { "${params.outdir}/assembly/${meta.id}" }, mode: 'copy', pattern: '*.fasta'
    storeDir { params.store_dir ? "${params.store_dir}/assembly/${meta.id}" : null }

    input:
    tuple val(meta), path(merged), path(qtrimmed)

    output:
    tuple val(meta), path("${meta.id}.tadpole.fasta"), emit: contigs

    script:
    def xmx = task.memory ? "-Xmx${(task.memory.toGiga() * 0.85).intValue()}g" : ""
    """
    set +e
    tadpole.sh ${xmx} \\
        in="${[csv(merged), csv(qtrimmed)].findAll().join(',')}" \\
        out="${meta.id}.tadpole.fasta" \\
        k=124 \\
        prefilter=2 prepasses=auto \\
        ow=t \\
        t=${task.cpus}
    exit_code=\$?
    set -e

    if [ \$exit_code -ne 0 ] || [ ! -s "${meta.id}.tadpole.fasta" ]; then
        echo "[WARNING] Tadpole assembly failed or produced empty output for ${meta.id}" >&2
        touch "${meta.id}.tadpole.fasta"
    fi
    """
}

process ASSEMBLE_MEGAHIT {
    tag "${meta.id}"
    label 'process_high'
    conda "${projectDir}/conda-envs/dana-illumina-mag-megahit"
    publishDir { "${params.outdir}/assembly/${meta.id}" }, mode: 'copy', pattern: '*.fasta'
    storeDir { params.store_dir ? "${params.store_dir}/assembly/${meta.id}" : null }

    input:
    tuple val(meta), path(merged), path(qtrimmed)

    output:
    tuple val(meta), path("${meta.id}.megahit.fasta"), emit: contigs

    script:
    def mem_bytes = task.memory ? task.memory.toBytes() : 250000000000
    // Megahit -r and --12 take comma-separated lists.
    def read_args = []
    if (hasFiles(merged))   read_args << "-r \"${csv(merged)}\""
    if (hasFiles(qtrimmed)) read_args << "--12 \"${csv(qtrimmed)}\""
    """
    set +e
    megahit \\
        --k-min 45 --k-max 225 --k-step 26 \\
        --min-count 2 \\
        ${read_args.join(' \\\n        ')} \\
        -o megahit_out \\
        -m ${mem_bytes} \\
        -t ${task.cpus}
    exit_code=\$?
    set -e

    if [ \$exit_code -ne 0 ] || [ ! -s megahit_out/final.contigs.fa ]; then
        echo "[WARNING] Megahit assembly failed or produced empty output for ${meta.id}" >&2
        touch "${meta.id}.megahit.fasta"
    else
        cp megahit_out/final.contigs.fa "${meta.id}.megahit.fasta"
    fi

    # Clean up intermediate files to save disk
    rm -rf megahit_out/intermediate_contigs
    """
}

process ASSEMBLE_SPADES {
    tag "${meta.id}"
    label 'process_high'
    conda "${projectDir}/conda-envs/dana-illumina-mag-spades"
    publishDir { "${params.outdir}/assembly/${meta.id}" }, mode: 'copy', pattern: '*.fasta'
    storeDir { params.store_dir ? "${params.store_dir}/assembly/${meta.id}" : null }

    input:
    tuple val(meta), path(merged), path(qtrimmed)

    output:
    tuple val(meta), path("${meta.id}.spades.fasta"), emit: contigs

    script:
    def mem_gb = task.memory ? (task.memory.toGiga()) : 250
    // Single-end samples' reads are in the single-read library; a run with no
    // paired samples has no paired-end library.
    def libs = []
    if (hasFiles(qtrimmed)) libs << "{ orientation: \"fr\", type: \"paired-end\", interlaced reads: [ ${yamlList(qtrimmed)} ] }"
    if (hasFiles(merged))   libs << "{ type: \"single\", single reads: [ ${yamlList(merged)} ] }"
    """
    # One paired-end library (interlaced) plus one single-read library (merged
    # pairs), each spanning every input file.
    cat > dataset.yaml <<YAML
    [
      ${libs.join(',\n      ')}
    ]
    YAML

    set +e
    spades.py \\
        -k 25,55,95,125 \\
        --phred-offset 33 \\
        --dataset dataset.yaml \\
        -o spades_out \\
        --only-assembler \\
        --mem ${mem_gb} \\
        -t ${task.cpus}
    exit_code=\$?
    set -e

    if [ \$exit_code -ne 0 ] || [ ! -s spades_out/contigs.fasta ]; then
        echo "[WARNING] SPAdes assembly failed or produced empty output for ${meta.id}" >&2
        touch "${meta.id}.spades.fasta"
    else
        cp spades_out/contigs.fasta "${meta.id}.spades.fasta"
    fi

    # Clean up intermediate k-mer directories
    rm -rf spades_out/K*
    """
}

process ASSEMBLE_METASPADES {
    tag "${meta.id}"
    label 'process_high'
    conda "${projectDir}/conda-envs/dana-illumina-mag-spades"
    publishDir { "${params.outdir}/assembly/${meta.id}" }, mode: 'copy', pattern: '*.{fasta,gfa.gz,paths.gz}'
    storeDir { params.store_dir ? "${params.store_dir}/assembly/${meta.id}" : null }

    input:
    tuple val(meta), path(normalized)

    output:
    tuple val(meta), path("${meta.id}.metaspades.fasta"), emit: contigs
    // The assembly graph, and the path of each contig through it, for work on repeats and mixed bins.
    tuple val(meta), path("${meta.id}.metaspades.gfa.gz"), path("${meta.id}.metaspades.contigs.paths.gz"), emit: graph, optional: true

    script:
    def mem_gb = task.memory ? (task.memory.toGiga()) : 250
    """
    # metaSPAdes accepts a single paired-end library; one library may still
    # span every input file.
    cat > dataset.yaml <<YAML
    [
      { orientation: "fr", type: "paired-end", interlaced reads: [ ${yamlList(normalized)} ] }
    ]
    YAML

    set +e
    spades.py \\
        -k 25,55,77 \\
        --phred-offset 33 \\
        --dataset dataset.yaml \\
        -o spadesmeta_out \\
        --only-assembler --meta \\
        --mem ${mem_gb} \\
        -t ${task.cpus}
    exit_code=\$?
    set -e

    if [ \$exit_code -ne 0 ] || [ ! -s spadesmeta_out/contigs.fasta ]; then
        echo "[WARNING] metaSPAdes assembly failed or produced empty output for ${meta.id}" >&2
        touch "${meta.id}.metaspades.fasta"
    else
        cp spadesmeta_out/contigs.fasta "${meta.id}.metaspades.fasta"
        if [ -s spadesmeta_out/assembly_graph_with_scaffolds.gfa ] && [ -s spadesmeta_out/contigs.paths ]; then
            gzip -c spadesmeta_out/assembly_graph_with_scaffolds.gfa > "${meta.id}.metaspades.gfa.gz"
            gzip -c spadesmeta_out/contigs.paths > "${meta.id}.metaspades.contigs.paths.gz"
        else
            for f in assembly_graph_with_scaffolds.gfa contigs.paths; do
                [ -s "spadesmeta_out/\$f" ] || echo "[WARNING] metaSPAdes left no \$f for ${meta.id}; graph not kept" >&2
            done
        fi
    fi

    # Clean up intermediate k-mer directories
    rm -rf spadesmeta_out/K*
    """
}
