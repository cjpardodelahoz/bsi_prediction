#!/usr/bin/env bash
# HPC helper functions for bsi_prediction project
# Usage: source hpc_helpers.sh
#
# Functions:
#   hpc-submit <local_script.sh>
#       Submits a self-contained SLURM script directly from local disk via stdin.
#       The job runs with --chdir set to the HPC project root.
#       No files are copied to the cluster.
#
#   hpc-sync-submit <local_script.sh> [extra_dir ...]
#       Always syncs code/ (excluding qmds/) and misc_files/ to the HPC project root first,
#       then submits the script via sbatch from its synced location on the cluster.
#       Use when the SLURM script calls helper scripts/files in code/ or reads
#       sample lists from misc_files/.
#       Pass extra_dir (e.g. software/custom/) to also sync additional directories.
#
#   hpc-status
#       Shows current SLURM jobs for pardodc.

HPC_USER="pardodc"
HPC_HOST="islogin01.mskcc.org"
HPC_PROJECT="/data1/xavierj/carlos/bsi_prediction"
LOCAL_PROJECT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Prefer GNU rsync from conda (protocol 31) over macOS openrsync (protocol 29)
# to avoid protocol mismatch with HPC's rsync.
RSYNC_CMD="${HOME}/miniconda3/bin/rsync"
[[ -x "$RSYNC_CMD" ]] || RSYNC_CMD="$(command -v rsync)"

hpc-submit() {
    local script="$1"
    if [[ -z "$script" || ! -f "$script" ]]; then
        echo "Usage: hpc-submit <local_script.sh>"
        return 1
    fi
    echo "Submitting $script to $HPC_HOST (chdir: $HPC_PROJECT)..."
    ssh "${HPC_USER}@${HPC_HOST}" "sbatch --chdir=${HPC_PROJECT}" < "$script"
}

hpc-sync-submit() {
    local script="$1"
    shift
    if [[ -z "$script" ]]; then
        echo "Usage: hpc-sync-submit <script.sh> [extra_dir ...]"
        echo "  script.sh can be relative to project root or an absolute path"
        return 1
    fi

    # Resolve the script to an absolute path (macOS/BSD compatible)
    local abs_script
    abs_script="$(cd "$(dirname "$script")" 2>/dev/null && pwd)/$(basename "$script")" \
        || abs_script="${LOCAL_PROJECT}/${script}"
    if [[ ! -f "$abs_script" ]]; then
        # Try relative to project root
        abs_script="${LOCAL_PROJECT}/${script}"
    fi
    if [[ ! -f "$abs_script" ]]; then
        echo "Error: script not found: $script"
        return 1
    fi

    # Always sync code/ (excluding qmds/) and misc_files/
    echo "Syncing code/ (excluding qmds/) -> ${HPC_PROJECT}/code/"
    "$RSYNC_CMD" -avz --delete \
        --exclude='qmds/' \
        --exclude='.DS_Store' \
        "${LOCAL_PROJECT}/code/" \
        "${HPC_USER}@${HPC_HOST}:${HPC_PROJECT}/code/"

    echo "Syncing misc_files/ -> ${HPC_PROJECT}/misc_files/"
    "$RSYNC_CMD" -avz --delete \
        --exclude='.DS_Store' \
        --exclude='ncbi_ftp_creds.sh' \
        "${LOCAL_PROJECT}/misc_files/" \
        "${HPC_USER}@${HPC_HOST}:${HPC_PROJECT}/misc_files/"

    # Sync any extra directories provided
    for dir in "$@"; do
        local abs_dir
        abs_dir="$(cd "$dir" 2>/dev/null && pwd)" || abs_dir="${LOCAL_PROJECT}/${dir}"
        if [[ -d "$abs_dir" ]]; then
            local rel_dir="${abs_dir#${LOCAL_PROJECT}/}"
            echo "Syncing ${rel_dir}/ -> ${HPC_PROJECT}/${rel_dir}/"
            "$RSYNC_CMD" -avz --delete \
                --exclude='.DS_Store' \
                "${abs_dir}/" \
                "${HPC_USER}@${HPC_HOST}:${HPC_PROJECT}/${rel_dir}/"
        else
            echo "Warning: '$dir' is not a directory, skipping."
        fi
    done

    # Submit the synced script via sbatch on the login node.
    # (Scripts are plain #SBATCH-header SLURM scripts, not self-submitting wrappers.)
    local rel_script="${abs_script#${LOCAL_PROJECT}/}"
    local remote_script="${HPC_PROJECT}/${rel_script}"
    echo "Submitting ${remote_script} on ${HPC_HOST} (chdir: ${HPC_PROJECT})..."
    ssh "${HPC_USER}@${HPC_HOST}" "sbatch --chdir=${HPC_PROJECT} ${remote_script}"
}

hpc-status() {
    ssh "${HPC_USER}@${HPC_HOST}" "squeue -u ${HPC_USER}"
}

echo "HPC helpers loaded. Available commands: hpc-submit, hpc-sync-submit, hpc-status"
echo "  HPC project root: ${HPC_PROJECT}"
echo "  Local project root: ${LOCAL_PROJECT}"
