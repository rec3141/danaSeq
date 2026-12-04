#!/bin/bash
# Add the taxonomy-guided VAMB step (collection.sh gputax, on a GPU node) in front of
# each collection's mag job, and replace that pending mag job with one submitted
# from the current collection.sh, which passes the TaxVAMB flags to consensus.
# Slurm runs the copy of the batch script it took at sbatch time, so a queued mag
# job only gets the new flags through a new submission.
#   ./submit-taxvamb.sh COLLECTION...      or   ./submit-taxvamb.sh @list.txt
# Per collection, with the mag job ID from the last logs/collections.tsv row:
#   1. the old mag job must be PENDING; it is held and the hold read back; its
#      Dependency must be afterok edges only, and only edges still queued or running
#      are carried over (a finished one must have COMPLETED);
#   2. gputax is submitted after those edges (it waits for gpubin);
#   3. the new mag job is submitted HELD, after those edges plus gputax; its
#      Dependency and hold are read back;
#   4. a "verified" journal record names the old, new and gputax IDs and the edges;
#      only then is the old job cancelled and CANCELLED confirmed (sacct can lag, so
#      polled);
#   5. a logs/collections.tsv row records the new mag ID;
#   6. the new job is released and the release confirmed.
# Every submission is journalled at once. A rerun reconciles from the journal: a
# ledger row that already names a journalled replacement is finished (released if
# still held) rather than replaced again; a journalled gputax or replacement that is
# still usable is reused; a cancelled or failed one is replaced; a cancelled old job
# is finished only from its "verified" record, with a viable gputax and the record's
# live edges read back on the held replacement. Any failure leaves
# the old job held (or, after step 4, the new job held) and makes the script exit 2.
# Journal: logs/taxvamb.tsv, "<time> <coll> <old mag> <job> <event> [detail]", events
# tax-submitted, submitted, verify-failed, verified (with "gputax=<id> edges=<ids>"),
# cancel-unconfirmed, ledgered, release-failed, replaced.
set -euo pipefail
. "$(dirname "$0")/cluster.sh"
cd "$BASE"
J=logs/taxvamb.tsv
touch "$J"
exec 9>>"$J"
flock -n 9 || { echo "another submit-taxvamb.sh holds $J" >&2; exit 1; }

state_of() {  # queue state, else accounting state, else empty
    local st
    st=$(squeue -h -j "$1" -o %T 2>/dev/null || true)
    [ -n "$st" ] || st=$(sacct -n -X -P -j "$1" -o State 2>/dev/null | head -1 | cut -d' ' -f1)
    echo "$st"
}
reason_of() { squeue -h -j "$1" -o %r 2>/dev/null || true; }
deps_of() {  # print the job's Dependency field; fail if scontrol fails or prints none
    local out
    out=$(scontrol show job -o "$1" 2>/dev/null) || return 1
    echo "$out" | grep -qE '(^| )Dependency=' || return 1
    echo "$out" | grep -oE '(^| )Dependency=[^ ]*' | sed 's/^ *Dependency=//'
}
afterok_ids() {  # IDs under afterok in a Dependency string; slurm joins required edges with ","
    echo "$1" | tr ',' '\n' | awk -F: '$1=="afterok" {for (i = 2; i <= NF; i++) {sub(/\(.*/, "", $i); print $i}}'
}
only_afterok() {  # true when every edge is afterok and none are alternatives ("?")
    { [ -z "$1" ] || [ "$1" = "(null)" ]; } && return 0
    [[ "$1" != *"?"* ]] || return 1
    ! echo "$1" | tr ',' '\n' | grep -vqE '^afterok:'
}
held() { [ "$(state_of "$1")" = PENDING ] && [ "$(reason_of "$1")" = JobHeldUser ]; }
released() {  # queued without the user hold, or already running; polled a few times
    local i st rs
    for i in 1 2 3 4 5; do
        st=$(state_of "$1"); rs=$(reason_of "$1")
        if [ "$st" = RUNNING ] || { [ "$st" = PENDING ] && [ -n "$rs" ] && [ "$rs" != JobHeldUser ]; }; then return 0; fi
        sleep 2
    done
    return 1
}
cancelled() {  # squeue drops a cancelled job before sacct shows CANCELLED; polled
    local i
    for i in 1 2 3 4 5 6; do [ "$(state_of "$1")" = CANCELLED ] && return 0; sleep 2; done
    return 1
}
journal() { printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$(date '+%F %T')" "$1" "$2" "$3" "$4" "${5:-}" | tee -a "$J"; }
jlast() {  # last job ID journalled for (coll, old mag, event)
    awk -F'\t' -v c="$1" -v o="$2" -v e="$3" '$2==c && $3==o && $5==e {print $4}' "$J" | tail -1
}
num() { [[ "$1" =~ ^[0-9]+$ ]]; }
gpu_res() {
    case "$1" in
        *_pooled_*) echo --partition=agpu,lgpu --cpus-per-task=24 --mem=230G --time=2-00:00:00 ;;
        *)          echo --partition=gpu,agpu,lgpu --cpus-per-task=8 --mem=46G --time=0-12:00:00 ;;
    esac
}

finish() {  # steps 5-6 for the current collection: ledger row, then release and confirm
    local f6=$d
    [ -n "$t" ] && f6="$d+tnf:$t"
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\tmag %s replaced by %s after gputax %s\n' \
        "$(date '+%F %T')" "$coll" "$mode" "$prep" "$map" "$f6" "$new" "$CLUSTER" "$mag" "$new" "${g:-?}" >> logs/collections.tsv
    journal "$coll" "$mag" "$new" ledgered
    scontrol release "$new" || true
    if released "$new"; then journal "$coll" "$mag" "$new" replaced
    else journal "$coll" "$mag" "$new" release-failed; fails=$((fails+1)); fi
}

BIG=(); [ -n "${BIG_PARTITION:-}" ] && BIG=(--partition="$BIG_PARTITION")
fails=0
fail() { echo "$*" >&2; fails=$((fails+1)); }
names=()
for a in "$@"; do
    if [[ "$a" == @* ]]; then mapfile -t -O "${#names[@]}" names < <(grep -v '^\s*$' "${a#@}"); else names+=("$a"); fi
done
for coll in "${names[@]}"; do
    row=$(awk -F'\t' -v c="$coll" '$2==c' logs/collections.tsv | tail -1)
    [ -n "$row" ] || { fail "skip $coll: not in logs/collections.tsv"; continue; }
    mode=$(echo "$row" | cut -f3)
    # Two row layouts, as in submit-gpubin.sh: plain "<prep> <map> <depths>[+tnf:<tnf>] <mag>"
    # in fields 4-7, or labelled fields "tnf <id>", "depths <id>", "mag <id>".
    if echo "$row" | cut -f4- | grep -qE '(^|\t)(depths|mag|tnf) '; then
        lab() { echo "$row" | tr '\t' '\n' | awk -v k="$1" '$1==k && NF==2 {print $2}' | tail -1; }
        prep=- map=- d=$(lab depths) t=$(lab tnf) mag=$(lab mag)
    else
        prep=$(echo "$row" | cut -f4) map=$(echo "$row" | cut -f5)
        d=$(echo "$row" | cut -f6 | cut -d+ -f1)
        t=$(echo "$row" | cut -f6 | sed -n 's/^[0-9]*+tnf://p')
        mag=$(echo "$row" | cut -f7)
    fi
    if ! num "$d" || ! num "$mag" || { [ -n "$t" ] && ! num "$t"; } || { [ "$mode" = kitchen ] && ! num "$t"; } \
       || { [ "$mode" != kitchen ] && [ "$mode" != binning ]; }; then
        fail "skip $coll: cannot read mode/depths/tnf/mag from its row (mode='$mode' depths='$d' tnf='$t' mag='$mag')"; continue
    fi

    # The ledger already names a journalled replacement: finish it, never replace it.
    prev_old=$(awk -F'\t' -v c="$coll" -v n="$mag" '$2==c && $4==n && $5=="submitted" {print $3}' "$J" | tail -1)
    if [ -n "$prev_old" ]; then
        if awk -F'\t' -v c="$coll" -v n="$mag" '$2==c && $4==n && $5=="replaced"' "$J" | grep -q .; then
            echo "skip $coll: mag $mag already replaced $prev_old"; continue
        fi
        # "replaced" needs affirmative evidence: released (queued without the hold,
        # or running) or COMPLETED. A failed lookup stays retryable.
        if held "$mag"; then scontrol release "$mag" || true; fi
        if released "$mag" || [ "$(state_of "$mag")" = COMPLETED ]; then
            journal "$coll" "$prev_old" "$mag" replaced
        else
            journal "$coll" "$prev_old" "$mag" release-failed
            fail "skip $coll: replacement mag $mag not confirmed released (state '$(state_of "$mag")', reason '$(reason_of "$mag")'); rerun"
        fi
        continue
    fi

    # Work journalled against this old mag job by an earlier run. Only the newest
    # entry of each kind is reused; an older one that has not ended (for example
    # after verify-failed-uncancelled) would be a second writer, so it blocks.
    busy=""
    for ev in submitted tax-submitted; do
        for o in $(awk -F'\t' -v c="$coll" -v m="$mag" -v e="$ev" '$2==c && $3==m && $5==e {print $4}' "$J" | head -n -1); do
            case "$(state_of "$o")" in
                COMPLETED|FAILED|CANCELLED|TIMEOUT|OUT_OF_MEMORY|NODE_FAIL|BOOT_FAIL|DEADLINE|PREEMPTED) ;;
                *) busy="$busy $o" ;;
            esac
        done
    done
    [ -z "$busy" ] || { fail "skip $coll: older journalled job(s)$busy have not ended"; continue; }
    new=$(jlast "$coll" "$mag" submitted) g=$(jlast "$coll" "$mag" tax-submitted)
    if [ -n "$new" ]; then
        case "$(state_of "$new")" in
            PENDING) held "$new" || { fail "skip $coll: journalled replacement $new is not held; check by hand"; continue; } ;;
            CANCELLED|FAILED|TIMEOUT|OUT_OF_MEMORY|NODE_FAIL|BOOT_FAIL|DEADLINE|PREEMPTED) new="" ;;
            *) fail "skip $coll: journalled replacement $new is '$(state_of "$new")'; check by hand"; continue ;;
        esac
    fi
    gstate=""
    if [ -n "$g" ]; then
        gstate=$(state_of "$g")
        case "$gstate" in
            PENDING|RUNNING|COMPLETED) ;;
            FAILED|CANCELLED|TIMEOUT|OUT_OF_MEMORY|NODE_FAIL|BOOT_FAIL|DEADLINE|PREEMPTED) g="" gstate="" ;;
            *) fail "skip $coll: journalled gputax $g is '$gstate', not settled"; continue ;;
        esac
    fi

    st=$(state_of "$mag")
    # The old job is cancelled only after its replacement verified, so a cancelled
    # old job with a held journalled replacement only lacks steps 5-6.
    if [ -n "$new" ] && [ "$st" = CANCELLED ]; then
        # Finish only a handoff this script verified: its "verified" record, a GPU job
        # that can still deliver, the replacement still held, and every edge in the
        # record that is still live read back on the replacement.
        vrec=$(awk -F'\t' -v c="$coll" -v o="$mag" -v n="$new" '$2==c && $3==o && $4==n && $5=="verified" {print $6}' "$J" | tail -1)
        vg=$(echo "$vrec" | sed -n 's/^gputax=\([0-9]*\) .*/\1/p')
        vedges=$(echo "$vrec" | sed -n 's/.* edges=\(.*\)$/\1/p' | tr ',' ' ')
        if [ -z "$vrec" ] || ! num "$vg"; then
            fail "skip $coll: old mag $mag is cancelled but replacement $new has no verified record; reconcile by hand"; continue
        fi
        case "$(state_of "$vg")" in PENDING|RUNNING|COMPLETED) ;;
            *) fail "skip $coll: gputax $vg of replacement $new is '$(state_of "$vg")'; reconcile by hand"; continue ;;
        esac
        held "$new" || { fail "skip $coll: replacement $new is not held; reconcile by hand"; continue; }
        got=""; got=$(deps_of "$new") || { fail "skip $coll: cannot read replacement $new's dependency"; continue; }
        missing=""
        for r in $vedges; do
            case "$(state_of "$r")" in
                PENDING|RUNNING) afterok_ids "$got" | grep -qx "$r" || missing="$missing $r" ;;
                COMPLETED) ;;
                *) missing="$missing $r:$(state_of "$r")" ;;
            esac
        done
        { [ -z "$missing" ] && only_afterok "$got"; } \
            || { fail "skip $coll: replacement $new dependency '$got' lacks$missing; reconcile by hand"; continue; }
        echo "[INFO] $coll: old mag $mag already cancelled; finishing verified replacement $new"
        g=$vg; finish; continue
    fi
    [ "$st" = PENDING ] || { fail "skip $coll: mag $mag is '$st', not PENDING"; continue; }
    if [ "$(reason_of "$mag")" != JobHeldUser ]; then
        scontrol hold "$mag" || true
        held "$mag" || { fail "skip $coll: could not confirm a hold on mag $mag"; continue; }
    fi
    old=$(deps_of "$mag") || { fail "skip $coll: cannot read mag $mag's dependency; left held"; continue; }
    only_afterok "$old" || { fail "skip $coll: mag $mag dependency '$old' is not afterok-only; left held"; continue; }
    req="" bad=""
    for r in $(afterok_ids "$old"); do
        [ "$r" = "$g" ] && continue
        case "$(state_of "$r")" in
            PENDING|RUNNING) req="$req $r" ;;
            COMPLETED) ;;
            *) bad="$bad $r:$(state_of "$r")" ;;
        esac
    done
    req=$(echo $req)
    [ -z "$bad" ] || { fail "skip $coll: mag $mag depends on jobs that did not complete:$bad; left held"; continue; }

    if [ -z "$g" ]; then
        after=(); [ -n "$req" ] && after=(--dependency="afterok:${req// /:}")
        # shellcheck disable=SC2046
        g=$(sbatch --parsable --job-name="ctax-$coll" --gres=gpu:1 $(gpu_res "$coll") "${after[@]}" \
            collection.sh gputax "$coll" "$mode") || { fail "skip $coll: sbatch gputax failed; mag $mag left held"; continue; }
        num "$g" || { fail "skip $coll: sbatch gputax returned '$g'; mag $mag left held"; continue; }
        journal "$coll" "$mag" "$g" tax-submitted
        gstate=PENDING
    fi
    newreq=$req; [ "$gstate" = COMPLETED ] || newreq=$(echo $req $g)  # unquoted: no stray separator

    if [ -z "$new" ]; then
        if [ "$mode" = kitchen ]; then
            R=(--time=3-00:00:00 --nodes=1 --ntasks=1 --cpus-per-task=192 --mem=0)
        else
            R=(--time=2-00:00:00 --cpus-per-task=64 --mem=250G)
        fi
        after=(); [ -n "$newreq" ] && after=(--dependency="afterok:${newreq// /:}")
        new=$(sbatch --parsable --hold --job-name="cmag-$coll" "${R[@]}" "${BIG[@]}" "${after[@]}" \
            collection.sh mag "$coll" "$mode") || { fail "skip $coll: sbatch mag failed; mag $mag left held"; continue; }
        num "$new" || { fail "skip $coll: sbatch mag returned '$new'; mag $mag left held"; continue; }
        journal "$coll" "$mag" "$new" submitted
    fi

    got=""; got=$(deps_of "$new") || got="<unreadable>"
    missing=""
    for r in $newreq; do afterok_ids "$got" | grep -qx "$r" || missing="$missing $r"; done
    if [ -n "$missing" ] || ! only_afterok "$got" || ! held "$new"; then
        echo "[ERROR] $coll: new mag $new dependency '$got' (missing$missing), held=$(held "$new" && echo yes || echo no); cancelling it, $mag left held" >&2
        scancel "$new" || true
        if cancelled "$new"; then journal "$coll" "$mag" "$new" verify-failed
        else journal "$coll" "$mag" "$new" verify-failed-uncancelled; fi
        fails=$((fails+1)); continue
    fi

    # Durable record of the verified handoff: the old job is cancelled only after it.
    journal "$coll" "$mag" "$new" verified "gputax=$g edges=${newreq// /,}"
    scancel "$mag" || true
    if ! cancelled "$mag"; then
        journal "$coll" "$mag" "$new" cancel-unconfirmed
        fail "[ERROR] $coll: old mag $mag is '$(state_of "$mag")' after scancel; new $new left held"; continue
    fi
    finish
done
[ "$fails" -eq 0 ] || { echo "$fails collection(s) skipped or not finished" >&2; exit 2; }
