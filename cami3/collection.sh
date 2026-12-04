#!/bin/bash
# Bin one CAMI III contig collection (one provided assembly) on fir or grex.
# Every collection is its own run: its own mapping, depth table, outputs and
# submission block. Nothing is merged across collections.
#
#   collection.sh STEP COLLECTION [MODE]
#     STEP        prep | map | depths | tnf | gpubin | mag
#     COLLECTION  assembly basename (file name minus .fasta.gz), e.g.
#                 cami3_human_gut_long_read_flye_sample_3
#     MODE        binning (default) or kitchen (mag_analysis --all, with viz)
# submit-collections.sh chains the steps for a list of collections.
#
# Reads mapped for depth:
#   pooled       all 36 samples
#   per-patient  the four samples named in the collection
#   per-sample   the four samples of the same subject (sample_subject_mapping.tsv,
#                which lists each sample twice; lookups take the first row)
# Read type follows the collection: short_read -> short, long_read -> long,
# hybrid -> both, each mapped and summarised with its own recipe (as map-gsa.sh)
# and the two depth tables joined column-wise.
# Layout: $C/coll/<collection>/{assembly,mapping,mag,work}.
# Kitchen mode also needs assembly/tnf.tsv (step tnf): the viz contig explorer is
# built from it, and mag_analysis only stages it when given --tnf.
# gpubin runs the GPU binners (SemiBin2, LorBin, COMEBin, VAMB) on a GPU node with
# --binners_only, into the same mag/ store; mag then reuses those stored results
# and runs MaxBin, consensus and CheckM2 on CPU. mag_analysis keys its store by
# path, so mag must run after gpubin, or its consensus will lack COMEBin.
#SBATCH --account=def-rec3141
#SBATCH --output=logs/%x-%A_%a.out
#SBATCH --error=logs/%x-%A_%a.err
set -euo pipefail
STEP=$1 COLL=$2 MODE=${3:-binning}
. "${SLURM_SUBMIT_DIR:-$(dirname "$0")}/cluster.sh"
C=$BASE/full
D=$C/coll/$COLL
MAPTSV=$C/cami3__human-gut-challenge/sample_subject_mapping.tsv
SIF=$GENICE/danaSeq/nanopore_assembly/.danaseq-nanopore-assembly.sif
case "$MODE" in binning|kitchen) ;; *) echo "mode must be binning or kitchen" >&2; exit 1 ;; esac

case "$COLL" in
    *_gsa*)        FAM=gsa ;;
    *_megahit*)    FAM=megahit_1.2.9 ;;
    *_metaspades*) FAM=metaspades_4.3.0 ;;
    *_flye*)       FAM=flye_2.9.6 ;;
    *) echo "[ERROR] cannot tell the assembler of $COLL" >&2; exit 1 ;;
esac
SRC=$C/$FAM/$COLL.fasta.gz
case "$COLL" in
    *_short_read_*) TYPES="short" ;;
    *_long_read_*)  TYPES="long" ;;
    *_hybrid_*)     TYPES="short long" ;;
    *) echo "[ERROR] cannot tell the read type of $COLL" >&2; exit 1 ;;
esac

samples() {  # sample numbers whose reads map to this collection, one per line
    case "$COLL" in
        *_pooled_*) seq 0 35 ;;
        *_patient_*) echo "$COLL" | sed -E 's/.*_samples_[a-z]+_([0-9_]+)_patient_[0-9]+$/\1/' | tr _ '\n' ;;
        *_sample_*)
            local n=${COLL##*_sample_} subj
            subj=$(awk -F'\t' -v s="sample_$n" '$1==s {print $2; exit}' "$MAPTSV")
            [ -n "$subj" ] || { echo "[ERROR] sample_$n not in $MAPTSV" >&2; exit 1; }
            awk -F'\t' -v t="$subj" '$2==t {sub("sample_","",$1); print $1}' "$MAPTSV" | sort -nu ;;
        *) echo "[ERROR] cannot tell the scope of $COLL" >&2; exit 1 ;;
    esac
}
tasks() {  # one "type sample" line per mapping task; the array index selects a line
    local t s
    for t in $TYPES; do for s in $(samples); do echo "$t $s"; done; done
}

container_setup
T=${SLURM_TMPDIR:-/tmp}
run() { cexec "$SIF" "$@"; }
mkdir -p "$D/assembly" "$D/mapping"
FASTA=$D/assembly/assembly.fasta

case "$STEP" in
prep)
    [ -s "$SRC" ] || { echo "[ERROR] $SRC missing" >&2; exit 1; }
    if [ ! -s "$FASTA" ]; then
        gzip -dc "$SRC" > "$FASTA.part" && mv "$FASTA.part" "$FASTA"
    fi
    tasks > "$D/mapping/tasks.txt"
    echo "$COLL: $(grep -c '^>' "$FASTA") contigs; $(wc -l < "$D/mapping/tasks.txt") mapping tasks:"
    tr '\n' ',' < "$D/mapping/tasks.txt"; echo ;;
map)
    I=${SLURM_ARRAY_TASK_ID:?run as an array job}
    read -r TYPE N < <(sed -n "$((I + 1))p" "$D/mapping/tasks.txt")
    [ -n "${N:-}" ] || { echo "[ERROR] no task $I in tasks.txt" >&2; exit 1; }
    out=$D/mapping/${TYPE}_sample_$N.sorted.bam
    done_mark=$D/mapping/.${TYPE}_sample_$N.done
    if [ -e "$done_mark" ]; then echo "$TYPE sample $N already mapped"; exit 0; fi
    if [ "$TYPE" = long ]; then PRESET=map-ont; reads="$C/input_long/sample_$N.fq.gz"
    else PRESET=sr; reads="$C/input_short/sample_${N}_R1_001.fastq.gz $C/input_short/sample_${N}_R2_001.fastq.gz"; fi
    MM=$(( SLURM_CPUS_PER_TASK - 4 )); [ "$MM" -lt 1 ] && MM=1
    # Same checks as map-gsa.sh: pipefail inside the container, @SQ count equal
    # to the reference, a nonzero alignment count, and a .done marker last.
    run bash -o pipefail -c "minimap2 -a -x $PRESET --secondary=no -t $MM --split-prefix $T/split_$N \
        $FASTA $reads \
        | samtools view -u -F 0x104 - | samtools sort -@ 4 -m 2G -T $T/sort_$N -o $T/s.bam -"
    run samtools index "$T/s.bam"
    REF=$(grep -c '^>' "$FASTA")
    SQ=$(run samtools view -H "$T/s.bam" | grep -c '^@SQ' || true)
    ALN=$(run samtools view -c "$T/s.bam")
    echo "$TYPE sample $N: reference contigs $REF, BAM @SQ $SQ, alignments $ALN"
    if [ "$SQ" -ne "$REF" ] || [ "$ALN" -eq 0 ]; then echo "[ERROR] BAM does not match the reference or is empty" >&2; exit 1; fi
    cp "$T/s.bam" "$out.part"; cp "$T/s.bam.bai" "$out.bai.part"
    run samtools quickcheck "$out.part"
    mv "$out.part" "$out"; mv "$out.bai.part" "$out.bai"
    touch "$done_mark" ;;
depths)
    while read -r t n; do
        [ -e "$D/mapping/.${t}_sample_$n.done" ] || { echo "[ERROR] $t sample $n is not mapped" >&2; exit 1; }
    done < "$D/mapping/tasks.txt"
    for t in $TYPES; do
        # BAMs in tasks.txt order (numeric sample order); stray BAMs are ignored.
        bams=$(awk -v t="$t" -v d="$D/mapping" '$1==t {printf "%s/%s_sample_%s.sorted.bam ", d, t, $2}' "$D/mapping/tasks.txt")
        if [ "$t" = long ]; then
            run bash -o pipefail -c "coverm contig -b $bams --methods length mean variance \
                --min-read-percent-identity 80 --min-read-aligned-percent 0 --min-covered-fraction 0 \
                --contig-end-exclusion 75 --threads $SLURM_CPUS_PER_TASK | /pipeline/bin/jgi_depth_table.awk" \
                > "$D/mapping/depths_long.txt"
        else
            run jgi_summarize_bam_contig_depths --outputDepth "$D/mapping/depths_short.raw" $bams
            # jgi names columns <bam>.sorted / .sorted-var; the viz preprocessor
            # (and jgi_depth_table.awk) use .sorted.bam / .sorted.bam-var.
            awk -F'\t' -v OFS='\t' 'NR==1 { for (i = 4; i <= NF; i++) { sub(/\.sorted$/, ".sorted.bam", $i); sub(/\.sorted-var$/, ".sorted.bam-var", $i) } } 1' \
                "$D/mapping/depths_short.raw" > "$D/mapping/depths_short.txt"
            rm -f "$D/mapping/depths_short.raw"
        fi
    done
    if [ "$TYPES" = "short long" ]; then
        # Join on contig name (both tables list contigs in assembly order).
        # jgi's totalAvgDepth is a sum over samples and jgi_depth_table.awk's a
        # mean, so the joined total is recomputed as the mean of every
        # per-sample depth column, short and long, on one scale.
        paste "$D/mapping/depths_short.txt" <(cut -f1,3- "$D/mapping/depths_long.txt") | awk -F'\t' -v OFS='\t' '
            NR==1 { for (i = 4; i <= NF; i++) if ($i == "contigName") { split_at = i; break } }
            { if ($1 != $split_at) { print "[ERROR] row " NR ": " $1 " vs " $split_at > "/dev/stderr"; exit 3 }
              sum = 0; n = 0; rest = ""
              for (i = 4; i < split_at; i++) { rest = rest OFS $i; if ((i - 4) % 2 == 0) { sum += $i; n++ } }
              for (i = split_at + 2; i <= NF; i++) { rest = rest OFS $i; if ((i - split_at - 2) % 2 == 0) { sum += $i; n++ } }
              tot = (NR == 1) ? "totalAvgDepth" : sum / n
              print $1 OFS $2 OFS tot rest }' > "$D/mapping/depths.txt.part"
    else
        cp "$D/mapping/depths_$TYPES.txt" "$D/mapping/depths.txt.part"
    fi
    COLS=$(head -1 "$D/mapping/depths.txt.part" | tr '\t' '\n' | grep -cE 'sorted(\.bam)?$' || true)
    WANT=$(wc -l < "$D/mapping/tasks.txt")
    if [ "$COLS" -ne "$WANT" ]; then echo "[ERROR] depths has $COLS sample columns, expected $WANT" >&2; exit 1; fi
    ROWS=$(( $(wc -l < "$D/mapping/depths.txt.part") - 1 ))
    if [ "$ROWS" -ne "$(grep -c '^>' "$FASTA")" ]; then echo "[ERROR] depths has $ROWS contigs, assembly has $(grep -c '^>' "$FASTA")" >&2; exit 1; fi
    mv "$D/mapping/depths.txt.part" "$D/mapping/depths.txt"
    echo "depths: $COLS sample columns, $ROWS contigs" ;;
tnf)
    # Same table as nanopore_assembly's CALCULATE_TNF.
    [ -s "$FASTA" ] || { echo "[ERROR] $FASTA missing" >&2; exit 1; }
    # /pipeline/bin is on PATH only under Nextflow, not under a plain singularity exec.
    run /pipeline/bin/tetramer_freqs -f "$FASTA" -min 0 -max 999999999 -o "$D/assembly/tnf.tsv.part"
    [ -s "$D/assembly/tnf.tsv.part" ] || { echo "[ERROR] tetramer_freqs produced empty output" >&2; exit 1; }
    mv "$D/assembly/tnf.tsv.part" "$D/assembly/tnf.tsv"
    echo "tnf: $(wc -l < "$D/assembly/tnf.tsv") rows" ;;
gpubin)
    [ -s "$D/mapping/depths.txt" ] || { echo "[ERROR] depths.txt missing" >&2; exit 1; }
    nvidia-smi -L >/dev/null 2>&1 || { echo "[ERROR] gpubin needs a visible GPU" >&2; exit 1; }
    export NXF_SYNTAX_PARSER=v1
    WORKDIR=(); [ "$CLUSTER" = grex ] && WORKDIR=(--workdir "$D/work")
    CPUS=${SLURM_CPUS_PER_TASK:-8}
    MEMGB=$(( ${SLURM_MEM_PER_NODE:-49152} / 1024 * 9 / 10 ))
    # The store is keyed by path: a stored CPU result of a GPU binner would be
    # reused instead of rerun, and a stored consensus or CheckM2 would never see
    # COMEBin. Move both aside (not deleted) so this run and the next mag redo them.
    # A kitchen-sink store also holds outputs built from the old bins (taxonomy,
    # annotation, viz, ...); those need their own invalidation, so refuse here.
    for x in taxonomy annotation metabolism viz; do
        [ -e "$D/mag/$x" ] && { echo "[ERROR] $D/mag/$x exists: invalidate the kitchen-sink outputs before gpubin" >&2; exit 5; }
    done
    aside=$D/mag/binning-pre-gpubin/$(date +%Y%m%d-%H%M%S)
    for b in semibin lorbin comebin vamb dastool binette magscot checkm2 derep; do
        [ -e "$D/mag/binning/$b" ] && { mkdir -p "$aside"; mv "$D/mag/binning/$b" "$aside/"; }
    done
    [ -d "$aside" ] && echo "[INFO] moved stale binner and consensus results to $aside"
    stamp=$D/launch/gpubin.start; mkdir -p "$D/launch"; touch "$stamp"
    cd "$D/launch"
    # MetaBAT2 has no switch and runs here too; MaxBin is CPU-only and runs in mag.
    "$GENICE/danaSeq/mag_analysis/run-mag-analysis.sh" --container \
        --assembly "$FASTA" --depths "$D/mapping/depths.txt" --bam_dir "$D/mapping/" \
        --outdir "$D/mag" --db_dir "$DB" "${WORKDIR[@]}" --binners_only --gpu true \
        --annotator none --run_ecossdb false \
        --run_semibin true --run_lorbin true --run_comebin true --run_vamb true \
        --run_maxbin false --run_binette false --run_magscot false \
        --binning_cpus "$CPUS" --binning_memory "$MEMGB GB" && rc=0 || rc=$?
    # COMEBin is skipped, not failed, without a GPU, and the other binners fall
    # back to CPU, so require fresh tables and torch_device.sh's GPU line for each.
    for t in semibin/semibin_bins.tsv lorbin/lorbin_bins.tsv comebin/comebin_bins.tsv vamb/vamb_bins.tsv; do
        [ -s "$D/mag/binning/$t" ] && [ "$D/mag/binning/$t" -nt "$stamp" ] \
            || { echo "[ERROR] no fresh $t from this run" >&2; exit 4; }
    done
    # Each binner needs a COMPLETED task in this run's trace (overwritten per run)
    # whose own .command.err carries torch_device.sh's GPU line for its env.
    W=${WORKDIR[1]:-${SLURM_TMPDIR:-/tmp}/mag_analysis_work}  # run-mag-analysis.sh's default
    trace=$D/mag/pipeline_info/trace.txt
    [ -s "$trace" ] && [ "$trace" -nt "$stamp" ] || { echo "[ERROR] no trace from this run" >&2; exit 4; }
    for pe in BIN_SEMIBIN2:binning BIN_LORBIN:binning BIN_COMEBIN:comebin BIN_VAMB:vamb; do
        p=${pe%:*} env=${pe#*:} ok=0
        for h in $(awk -F'\t' -v p="$p" 'NR>1 && $4==p && $7=="COMPLETED" {print $2}' "$trace"); do
            for e in "$W/${h%%/*}/${h#*/}"*/.command.err; do
                [ -f "$e" ] || continue
                if grep -q "dana-mag-$env: training on GPU" "$e" && ! grep -q "GPU requested but not usable" "$e"; then ok=1; fi
            done
        done
        [ "$ok" = 1 ] || { echo "[ERROR] $p: no completed task trained on GPU in this run" >&2; exit 4; }
        echo "[INFO] $p: completed on GPU"
    done
    exit "$rc" ;;
mag)
    [ -s "$D/mapping/depths.txt" ] || { echo "[ERROR] depths.txt missing" >&2; exit 1; }
    export NXF_SYNTAX_PARSER=v1 OPENBLAS_NUM_THREADS=64
    WORKDIR=(); [ "$CLUSTER" = grex ] && WORKDIR=(--workdir "$D/work")
    if [ "$MODE" = kitchen ]; then
        [ -s "$D/assembly/tnf.tsv" ] || { echo "[ERROR] kitchen mode needs assembly/tnf.tsv (run step tnf)" >&2; exit 1; }
        FLAGS=(--all --run_integronfinder false --tnf "$D/assembly/tnf.tsv"
               --bakta_cpus 64 --bakta_memory "300 GB" --medium_cpus 32 --medium_memory "96 GB")
    else
        # Binning, consensus and CheckM2 only (Eric, 254323758106087424).
        FLAGS=(--annotator none --run_ecossdb false
               --run_semibin true --run_maxbin true --run_lorbin true --run_comebin true
               --run_vamb true --run_binette true --run_magscot true
               --medium_cpus 32 --medium_memory "96 GB")
    fi
    mkdir -p "$D/launch" && cd "$D/launch"
    "$GENICE/danaSeq/mag_analysis/run-mag-analysis.sh" --container \
        --assembly "$FASTA" --depths "$D/mapping/depths.txt" --bam_dir "$D/mapping/" \
        --outdir "$D/mag" --db_dir "$DB" "${WORKDIR[@]}" \
        --binning_cpus 32 --binning_memory "160 GB" "${FLAGS[@]}" && rc=0 || rc=$?
    # A finished binning-only run keeps its outputs and drops the Nextflow work
    # dir, which holds most of its files (grex /project inode quota). Tasks that
    # fail are ignored by the pipeline (errorStrategy ignore), so the work dir is
    # kept whenever the trace records any failed task, for its .command.err files.
    failed=$(cat "$D"/mag/pipeline_info/trace*.txt 2>/dev/null | grep -c -w FAILED || true)
    echo "[INFO] failed tasks in trace: $failed"
    if [ "$rc" -eq 0 ] && [ "$failed" -eq 0 ] && [ "$MODE" = binning ] && [ "$CLUSTER" = grex ]; then rm -rf "$D/work"; fi
    exit "$rc" ;;
*) echo "step must be prep, map, depths, tnf, gpubin or mag" >&2; exit 1 ;;
esac
