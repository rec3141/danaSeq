#!/bin/bash
# Submit the per-collection chain prep -> map (array) -> depths -> mag for each
# named CAMI III contig collection of the full dataset (see collection.sh).
#   ./submit-collections.sh MODE COLLECTION...      MODE: binning | kitchen
#   ./submit-collections.sh MODE @list.txt          one collection name per line
# Needs the reads staged by prep-reads.sh full (input_long/, input_short/). Set
# AFTER=<jobid> to make each chain's map step wait for that job (e.g. the staging array).
# Prints one line per collection with its job IDs and appends it to logs/collections.tsv.
set -euo pipefail
MODE=$1; shift
. "$(dirname "$0")/cluster.sh"
cd "$BASE"
mkdir -p logs
case "$MODE" in binning|kitchen) ;; *) echo "mode must be binning or kitchen" >&2; exit 1 ;; esac
names=()
for a in "$@"; do
    if [[ "$a" == @* ]]; then mapfile -t -O "${#names[@]}" names < <(grep -v '^\s*$' "${a#@}"); else names+=("$a"); fi
done
BIG=(); [ -n "$BIG_PARTITION" ] && BIG=(--partition="$BIG_PARTITION")
for coll in "${names[@]}"; do
    case "$coll" in *_pooled_*) ns=36 ;; *_patient_*|*_sample_*) ns=4 ;; *) echo "skip $coll: unknown scope" >&2; continue ;; esac
    case "$coll" in *_hybrid_*) nt=2 ;; *) nt=1 ;; esac
    last=$(( ns * nt - 1 ))
    p=$(sbatch --parsable --job-name="cprep-$coll" --time=0-02:00:00 --cpus-per-task=1 --mem=16G \
        collection.sh prep "$coll" "$MODE")
    m=$(sbatch --parsable --job-name="cmap-$coll" --time=0-12:00:00 --cpus-per-task=32 --mem=64G \
        --array=0-$last --dependency=afterok:$p${AFTER:+:$AFTER} collection.sh map "$coll" "$MODE")
    d=$(sbatch --parsable --job-name="cdep-$coll" --time=0-12:00:00 --cpus-per-task=32 --mem=64G \
        --dependency=afterok:$m collection.sh depths "$coll" "$MODE")
    if [ "$MODE" = kitchen ]; then
        # The tetranucleotide table for the viz contig explorer runs beside the mapping.
        f=$(sbatch --parsable --job-name="ctnf-$coll" --time=0-12:00:00 --cpus-per-task=2 --mem=32G \
            --dependency=afterok:$p collection.sh tnf "$coll" "$MODE")
        g=$(sbatch --parsable --job-name="cmag-$coll" --time=3-00:00:00 --nodes=1 --ntasks=1 \
            --cpus-per-task=192 --mem=0 "${BIG[@]}" --dependency=afterok:$d:$f collection.sh mag "$coll" "$MODE")
        d="$d+tnf:$f"
    else
        # 64 cores exceed grex's default partitions, so binning also goes to the big nodes.
        g=$(sbatch --parsable --job-name="cmag-$coll" --time=2-00:00:00 --cpus-per-task=64 --mem=250G \
            "${BIG[@]}" --dependency=afterok:$d collection.sh mag "$coll" "$MODE")
    fi
    line=$(printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$(date '+%F %T')" "$coll" "$MODE" "$p" "$m" "$d" "$g" "$CLUSTER")
    echo "$line" | tee -a logs/collections.tsv
done
