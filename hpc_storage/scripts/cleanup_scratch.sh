#!/usr/bin/env bash
# cleanup_scratch.sh
# ~~~~~~~~~~~~~~~~~~
# Purge contents of processing/scratch/ and processing/staging/.
# Defaults to DRY-RUN.  Pass --force to perform actual deletion.
#
# Usage:
#   bash cleanup_scratch.sh --processing-dir /path/to/processing
#   bash cleanup_scratch.sh --processing-dir /path/to/processing --force
#   bash cleanup_scratch.sh --processing-dir /path/to/processing --days 3 --force
#
# Safety rules:
#   - Never deletes anything outside PROCESSING_DIR.
#   - Skips items that contain a file named PROTECTED.
#   - Default: dry-run (prints what would be deleted).
#   - --force required for actual deletion.

set -euo pipefail

# ── Defaults ──────────────────────────────────────────────────────────────────
PROCESSING_DIR=""
FORCE=0
DRY_RUN=1
MIN_AGE_DAYS=0   # 0 = delete everything (no age filter for scratch)

SCRATCH_SUBDIRS=("scratch" "staging")
PROTECTED_SENTINEL="PROTECTED"

# ── Argument parsing ──────────────────────────────────────────────────────────
while [[ $# -gt 0 ]]; do
    case "$1" in
        --processing-dir)
            PROCESSING_DIR="$2"
            shift 2
            ;;
        --days)
            MIN_AGE_DAYS="$2"
            shift 2
            ;;
        --force)
            FORCE=1
            DRY_RUN=0
            shift
            ;;
        -h|--help)
            # Print the comment block at the top of the script (first 24 comment lines)
            grep '^#' "$0" | head -24 | sed 's/^# \{0,2\}//'
            exit 0
            ;;
        *)
            echo "Unknown argument: $1" >&2
            exit 1
            ;;
    esac
done

if [[ -z "$PROCESSING_DIR" ]]; then
    echo "ERROR: --processing-dir is required." >&2
    exit 1
fi

# Resolve to absolute path
PROCESSING_DIR="$(cd "$PROCESSING_DIR" && pwd)"

if [[ ! -d "$PROCESSING_DIR" ]]; then
    echo "ERROR: '$PROCESSING_DIR' is not a directory." >&2
    exit 1
fi

# ── Safety: ensure target is under PROCESSING_DIR ────────────────────────────
is_under() {
    local target child_real parent_real
    target="$1"
    child_real="$(realpath "$target" 2>/dev/null || echo "$target")"
    parent_real="$PROCESSING_DIR"
    [[ "$child_real" == "$parent_real"* ]]
}

# ── Is item protected? ────────────────────────────────────────────────────────
is_protected() {
    local item="$1"
    [[ -f "${item}/${PROTECTED_SENTINEL}" ]]
}

# ── Delete one item ───────────────────────────────────────────────────────────
delete_item() {
    local item="$1"

    if ! is_under "$item"; then
        echo "  [SAFETY] Refusing to delete $item — outside PROCESSING_DIR!"
        return 1
    fi

    if is_protected "$item"; then
        echo "  [PROTECTED] $item — skipping"
        return 0
    fi

    if [[ $DRY_RUN -eq 1 ]]; then
        echo "  [DRY-RUN] Would remove: $item"
    else
        rm -rf -- "$item"
        echo "  [DELETED] $item"
    fi
}

# ── Age filter ────────────────────────────────────────────────────────────────
is_old_enough() {
    local item="$1"
    if [[ $MIN_AGE_DAYS -eq 0 ]]; then
        return 0  # No age filter
    fi
    # Use find to check mtime
    if find "$item" -maxdepth 0 -mtime +"$((MIN_AGE_DAYS - 1))" | grep -q .; then
        return 0
    fi
    return 1
}

# ── Main ──────────────────────────────────────────────────────────────────────
if [[ $DRY_RUN -eq 1 ]]; then
    echo "DRY-RUN mode — pass --force to perform actual deletion."
fi
echo "Processing dir: $PROCESSING_DIR"
echo "Min age (days): $MIN_AGE_DAYS"
echo ""

DELETED=0
SKIPPED=0

for subdir in "${SCRATCH_SUBDIRS[@]}"; do
    base="${PROCESSING_DIR}/${subdir}"
    if [[ ! -d "$base" ]]; then
        echo "Sub-directory not found, skipping: $base"
        continue
    fi
    echo "=== Scanning: $base ==="
    shopt -s nullglob
    for item in "$base"/*; do
        if is_old_enough "$item"; then
            delete_item "$item" && (( DELETED++ )) || (( SKIPPED++ ))
        else
            echo "  [TOO RECENT] $item — skipping"
            (( SKIPPED++ ))
        fi
    done
    shopt -u nullglob
done

echo ""
echo "Done. Deleted/would-delete: $DELETED | Skipped: $SKIPPED"
