#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
LOCK_FILE="${ROOT_DIR}/.solver.lock"

MODE="vmem"
TIMEOUT_SEC=85
MEM_MB=512

usage() {
    cat >&2 <<'EOF'
Usage: run_guarded.sh [--mode vmem|rss] [--timeout <sec, 1..90>] [--mem-mb <mb, 1..512>] -- <command...>
EOF
    exit 2
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --mode)
            [[ $# -ge 2 ]] || usage
            MODE="$2"
            shift 2
            ;;
        --timeout)
            [[ $# -ge 2 ]] || usage
            TIMEOUT_SEC="$2"
            shift 2
            ;;
        --mem-mb)
            [[ $# -ge 2 ]] || usage
            MEM_MB="$2"
            shift 2
            ;;
        --)
            shift
            break
            ;;
        -h|--help)
            usage
            ;;
        *)
            echo "Unknown option: $1" >&2
            usage
            ;;
    esac
done

if [[ $# -eq 0 ]]; then
    echo "Error: missing command after --" >&2
    usage
fi

if [[ "$MODE" != "vmem" && "$MODE" != "rss" ]]; then
    echo "Error: --mode must be 'vmem' or 'rss', got '$MODE'" >&2
    exit 2
fi

if ! [[ "$TIMEOUT_SEC" =~ ^[0-9]+$ ]] || (( TIMEOUT_SEC < 1 || TIMEOUT_SEC > 90 )); then
    echo "Error: --timeout must be integer in [1, 90], got '$TIMEOUT_SEC'" >&2
    exit 2
fi

if ! [[ "$MEM_MB" =~ ^[0-9]+$ ]] || (( MEM_MB < 1 || MEM_MB > 512 )); then
    echo "Error: --mem-mb must be integer in [1, 512], got '$MEM_MB'" >&2
    exit 2
fi

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export MALLOC_ARENA_MAX=1

MEM_KB=$(( MEM_MB * 1024 ))

if command -v flock >/dev/null 2>&1; then
    exec 9>"$LOCK_FILE"
    flock -x 9
fi

TIMEOUT_BIN=""
if command -v timeout >/dev/null 2>&1; then
    TIMEOUT_BIN="timeout"
elif command -v gtimeout >/dev/null 2>&1; then
    TIMEOUT_BIN="gtimeout"
fi

if [[ "$MODE" == "vmem" ]]; then
    set +e
    (
        if [[ "$(uname -s)" == "Linux" ]]; then
            ulimit -v "$MEM_KB"
        fi
        if [[ -n "$TIMEOUT_BIN" ]]; then
            exec nice -n 15 "$TIMEOUT_BIN" --kill-after=3s "${TIMEOUT_SEC}s" "$@"
        else
            exec nice -n 15 "$@"
        fi
    )
    rc=$?
    set -e
    exit "$rc"
else
    # rss mode: launch in a dedicated session/process group and enforce total VmRSS <= MEM_KB
    PGID=""
    cleanup_rss() {
        if [[ -n "$PGID" ]]; then
            kill -KILL -"$PGID" 2>/dev/null
        fi
    }
    trap cleanup_rss INT TERM

    SETSID_BIN=""
    if command -v setsid >/dev/null 2>&1; then
        SETSID_BIN="setsid"
    fi

    if [[ -n "$SETSID_BIN" && -n "$TIMEOUT_BIN" ]]; then
        "$SETSID_BIN" nice -n 15 "$TIMEOUT_BIN" --foreground --kill-after=3s "${TIMEOUT_SEC}s" "$@" &
    elif [[ -n "$SETSID_BIN" ]]; then
        "$SETSID_BIN" nice -n 15 "$@" &
    elif [[ -n "$TIMEOUT_BIN" ]]; then
        nice -n 15 "$TIMEOUT_BIN" --foreground --kill-after=3s "${TIMEOUT_SEC}s" "$@" &
    else
        nice -n 15 "$@" &
    fi
    CHILD_PID=$!
    PGID="$CHILD_PID"

    RSS_EXCEEDED=0
    while kill -0 "$CHILD_PID" 2>/dev/null; do
        TOTAL_RSS_KB=0
        if ps_out=$(ps -o rss= -g "$PGID" 2>/dev/null); then
            TOTAL_RSS_KB=$(awk '{s+=$1} END {print s+0}' <<<"$ps_out")
        fi
        if [[ -n "$TOTAL_RSS_KB" ]] && (( TOTAL_RSS_KB > MEM_KB )); then
            RSS_EXCEEDED=1
            echo "run_guarded.sh: VmRSS limit exceeded (${TOTAL_RSS_KB} KiB > ${MEM_KB} KiB), killing PGID ${PGID}" >&2
            kill -KILL -"$PGID" 2>/dev/null
            break
        fi
        sleep 0.15
    done

    set +e
    wait "$CHILD_PID"
    rc=$?
    set -e
    # Ensure no surviving grandchild in that process group
    if pgrep -g "$PGID" >/dev/null 2>&1; then
        kill -KILL -"$PGID" 2>/dev/null
    fi
    trap - INT TERM

    if (( RSS_EXCEEDED == 1 )); then
        exit 137
    fi
    exit "$rc"
fi
