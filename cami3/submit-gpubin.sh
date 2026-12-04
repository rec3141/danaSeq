#!/bin/bash
# Put the GPU binners (collection.sh gpubin) in front of each collection's CPU
# mag job, using the job IDs that submit-collections.sh logged in
# logs/collections.tsv (the last line for each collection).
#   ./submit-gpubin.sh COLLECTION...      or   ./submit-gpubin.sh @list.txt
# What happens depends on the state of the collection's mag job:
#   PENDING and held (JobHeldUser)
#         gpubin waits for depths; the mag job's dependency becomes afterok on its
#         existing dependencies (depths, and tnf in kitchen mode) plus gpubin, and
#         it is released only after the new dependency is read back.
#   RUNNING
#         gpubin waits for that mag job to end (afterany), so the two never share
#         the mag/ store or the work dir at once.
#   COMPLETED, FAILED, CANCELLED, TIMEOUT, OUT_OF_MEMORY, NODE_FAIL
#         gpubin runs once depths has completed.
# Any other state (PENDING without a hold, COMPLETING, unknown, ...) skips the
# collection: rerun once it settles. A kitchen-mode collection whose mag job has
# already run is skipped too: its downstream outputs need their own invalidation.
# For RUNNING and finished mag jobs, gpubin moves the stored consensus and
# CheckM2 aside, so the collection is marked RESET and its mag step has to be
# submitted again once gpubin succeeds.
# Journal: logs/gpubin.tsv gets "<time> <coll> <gpubin id> <mag id> <mag state>
# <event>" right after sbatch (event "submitted"), then "wired", "wire-failed" or
# "RESET". A rerun reuses a journalled gpubin job that is still queued, running
# or COMPLETED instead of submitting a second one on the same store.
set -euo pipefail
. "$(dirname "$0")/cluster.sh"
cd "$BASE"
J=logs/gpubin.tsv
touch "$J"
# One submitter at a time: the journal lookup and the sbatch that follows it must
# not interleave with another run's.
exec 9>>"$J"
flock -n 9 || { echo "another submit-gpubin.sh holds $J" >&2; exit 1; }

# Slurm forgets finished jobs after a few minutes, and a dependency on one it no
# longer knows is refused, so dependencies list only jobs still queued or running;
# a finished one must have COMPLETED.
live() {  # print the IDs among $@ still in the queue, ":"-joined; fail if one ended badly
    local j st out=()
    for j in "$@"; do
        st=$(squeue -h -j "$j" -o %T 2>/dev/null || true)
        if [ -n "$st" ]; then out+=("$j"); continue; fi
        st=$(sacct -n -X -P -j "$j" -o State 2>/dev/null | head -1)
        [ "$st" = COMPLETED ] || { echo "job $j ended '$st'" >&2; return 1; }
    done
    (IFS=:; echo "${out[*]}")
}
state_of() {  # queue state, else accounting state, else empty
    local st
    st=$(squeue -h -j "$1" -o %T 2>/dev/null || true)
    [ -n "$st" ] || st=$(sacct -n -X -P -j "$1" -o State 2>/dev/null | head -1 | cut -d' ' -f1)
    echo "$st"
}
journal() { printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$(date '+%F %T')" "$1" "$2" "$3" "$4" "$5" | tee -a "$J"; }
deps_of() {  # print the job's Dependency field; fail if scontrol fails or prints none
    local out
    out=$(scontrol show job -o "$1" 2>/dev/null) || return 1
    echo "$out" | grep -qE '(^| )Dependency=' || return 1
    echo "$out" | grep -oE '(^| )Dependency=[^ ]*' | sed 's/^ *Dependency=//'
}
afterok_ids() {  # IDs under afterok in a Dependency string; slurm joins required edges with ","
    echo "$1" | tr ',' '\n' | awk -F: '$1=="afterok" {for (i = 2; i <= NF; i++) {sub(/\(.*/, "", $i); print $i}}'
}
reason_of() { squeue -h -j "$1" -o %r 2>/dev/null || true; }

fails=0
names=()
for a in "$@"; do
    if [[ "$a" == @* ]]; then mapfile -t -O "${#names[@]}" names < <(grep -v '^\s*$' "${a#@}"); else names+=("$a"); fi
done
for coll in "${names[@]}"; do
    row=$(awk -F'\t' -v c="$coll" '$2==c' logs/collections.tsv | tail -1)
    [ -n "$row" ] || { echo "skip $coll: not in logs/collections.tsv" >&2; fails=$((fails+1)); continue; }
    mode=$(echo "$row" | cut -f3)
    # Two row layouts: submit-collections.sh writes "<prep> <map> <depths> <mag>"
    # (fields 4-7, with field 6 "<depths>+tnf:<tnf>" in kitchen mode); hand-written
    # replacement rows label their fields: "tnf <id>", "depths <id>", "mag <id>".
    if echo "$row" | cut -f4- | grep -qE '(^|\t)(depths|mag|tnf) '; then
        lab() { echo "$row" | tr '\t' '\n' | awk -v k="$1" '$1==k && NF==2 {print $2}' | tail -1; }
        d=$(lab depths) t=$(lab tnf) mag=$(lab mag)
    else
        d=$(echo "$row" | cut -f6 | cut -d+ -f1)
        t=$(echo "$row" | cut -f6 | sed -n 's/^[0-9]*+tnf://p')
        mag=$(echo "$row" | cut -f7)
    fi
    num() { [[ "$1" =~ ^[0-9]+$ ]]; }
    if ! num "$d" || ! num "$mag" || { [ -n "$t" ] && ! num "$t"; } || { [ "$mode" = kitchen ] && ! num "$t"; }; then
        echo "skip $coll: cannot read depths/tnf/mag IDs from its row (depths='$d' tnf='$t' mag='$mag')" >&2; fails=$((fails+1)); continue
    fi
    # The mag job keeps every dependency it had (depths, and tnf in kitchen mode)
    # and gains gpubin; gpubin itself waits only for depths.
    dep=$(live "$d") || { echo "skip $coll: its depths job did not complete" >&2; fails=$((fails+1)); continue; }
    magdeps=$(live "$d" ${t:+"$t"}) || { echo "skip $coll: a job its mag step needs did not complete" >&2; fails=$((fails+1)); continue; }
    state=$(state_of "$mag")
    case "$state" in
        PENDING)
            [ "$(reason_of "$mag")" = JobHeldUser ] \
                || { echo "skip $coll: mag $mag is PENDING but not held; hold it first" >&2; fails=$((fails+1)); continue; } ;;
        RUNNING|COMPLETED|FAILED|CANCELLED|TIMEOUT|OUT_OF_MEMORY|NODE_FAIL)
            if [ "$mode" = kitchen ]; then
                echo "skip $coll: kitchen mag $mag is $state; invalidate its downstream outputs first" >&2; fails=$((fails+1)); continue
            fi ;;
        *)  echo "skip $coll: mag $mag is in state '$state'; rerun once it settles" >&2; fails=$((fails+1)); continue ;;
    esac

    # Only the newest journalled gpubin job for this collection counts: an older
    # one's outputs may since have been moved aside by a newer run. Reuse it if it
    # is queued, running or COMPLETED (from accounting once Slurm has forgotten
    # it); replace it if it ended badly; skip the collection in any other state
    # (COMPLETING, CONFIGURING, SUSPENDED, unknown, ...) rather than risk a
    # second writer on the same store.
    g="" gstate="" older_live=""
    # An older journalled job that has not ended would be a second writer.
    for o in $(awk -F'\t' -v c="$coll" '$2==c && $6=="submitted" {print $3}' "$J" | head -n -1); do
        case "$(state_of "$o")" in
            COMPLETED|FAILED|CANCELLED|TIMEOUT|OUT_OF_MEMORY|NODE_FAIL|BOOT_FAIL|DEADLINE|PREEMPTED) ;;
            *) older_live="$older_live $o" ;;
        esac
    done
    if [ -n "$older_live" ]; then
        echo "skip $coll: older journalled gpubin job(s)$older_live have not ended" >&2; fails=$((fails+1)); continue
    fi
    prev=$(awk -F'\t' -v c="$coll" '$2==c && $6=="submitted" {print $3}' "$J" | tail -1)
    if [ -n "$prev" ]; then
        ps=$(state_of "$prev")
        case "$ps" in
            PENDING|RUNNING|COMPLETED) g=$prev gstate=$ps ;;
            FAILED|CANCELLED|TIMEOUT|OUT_OF_MEMORY|NODE_FAIL|BOOT_FAIL|DEADLINE|PREEMPTED) ;;
            *) echo "skip $coll: journalled gpubin job $prev is '$ps', not settled" >&2; fails=$((fails+1)); continue ;;
        esac
    fi
    if [ -z "$g" ]; then
        # Co-assemblies of all 36 samples need far more memory for VAMB and COMEBin.
        case "$coll" in
            *_pooled_*) R=(--partition=agpu,lgpu --cpus-per-task=24 --mem=230G --time=3-00:00:00) ;;
            *)          R=(--partition=gpu,agpu,lgpu --cpus-per-task=8 --mem=46G --time=0-12:00:00) ;;
        esac
        after=()
        case "$state" in
            RUNNING) after=(--dependency=afterany:$mag${dep:+,afterok:$dep}) ;;
            *)       if [ -n "$dep" ]; then after=(--dependency=afterok:$dep); fi ;;
        esac
        g=$(sbatch --parsable --job-name="cgpu-$coll" --gres=gpu:1 "${R[@]}" "${after[@]}" \
            collection.sh gpubin "$coll")
        journal "$coll" "$g" "$mag" "$state" submitted
        gstate=PENDING
    else
        echo "[INFO] $coll: reusing journalled gpubin job $g"
    fi

    if [ "$state" = PENDING ]; then
        # Every edge still live must be on the mag job: depths and tnf if queued,
        # and gpubin unless it has already COMPLETED (Slurm drops finished edges).
        req=$(echo "$magdeps" | tr ':' ' ')
        [ "$gstate" = COMPLETED ] || req="$req $g"
        req=$(echo $req)
        upd=0
        if [ -n "$req" ]; then
            scontrol update JobId="$mag" Dependency="afterok:${req// /:}" || upd=$?
        else
            scontrol update JobId="$mag" Dependency="" || upd=$?
        fi
        got="" shown=0
        got=$(deps_of "$mag") || shown=$?
        # scontrol prints e.g. "afterok:8214605(unfulfilled),afterok:8215601(unfulfilled)";
        # "?" would make the edges alternatives, so it is refused.
        missing=""
        for r in $req; do afterok_ids "$got" | grep -qx "$r" || missing="$missing $r"; done
        bad=""
        [ "$upd" -eq 0 ] || bad="update rc=$upd"
        [ "$shown" -eq 0 ] || bad="$bad show failed"
        [ -z "$missing" ] || bad="$bad missing afterok$missing"
        [[ "$got" != *"?"* ]] || bad="$bad alternative edges"
        if [ -z "$req" ] && [ "$shown" -eq 0 ] && [ -n "$got" ] && [ "$got" != "(null)" ]; then bad="$bad not cleared"; fi
        if [ -n "$bad" ]; then
            echo "[ERROR] $coll: mag $mag dependency reads '$got' ($bad); left held" >&2
            journal "$coll" "$g" "$mag" "$state" wire-failed; fails=$((fails+1)); continue
        fi
        # Release must be confirmed positively: the command succeeds and the job
        # is then seen queued without the user hold, or already running.
        rel=0; scontrol release "$mag" || rel=$?
        st=$(squeue -h -j "$mag" -o %T 2>/dev/null || true); rs=$(reason_of "$mag")
        if [ "$rel" -ne 0 ] || ! { [ "$st" = RUNNING ] || { [ "$st" = PENDING ] && [ -n "$rs" ] && [ "$rs" != JobHeldUser ]; }; }; then
            echo "[ERROR] $coll: release of mag $mag not confirmed (rc=$rel state='$st' reason='$rs')" >&2
            journal "$coll" "$g" "$mag" "$state" wire-failed; fails=$((fails+1)); continue
        fi
        journal "$coll" "$g" "$mag" "$state" wired
    else
        journal "$coll" "$g" "$mag" "$state" RESET
    fi
done
# Exit 2 when any collection was skipped or left unwired, so a partial run is visible.
[ "$fails" -eq 0 ] || { echo "$fails collection(s) skipped or not wired" >&2; exit 2; }
