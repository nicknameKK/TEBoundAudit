# Common compute-node preflight. Source only from a Phase 2 LSF job.
set -eo pipefail
umask 027
root=/gss1/home/radishlab6014/workstation/TEBoundAudit
cd -- "${LS_SUBCWD:?submit with bsub}"
[[ "$PWD" == "$root"/runs/p2.* && "$LSB_QUEUE" == normal && "$LSB_JOBNAME" == tebound_p2_* ]]
key=${LSB_JOBNAME#tebound_p2_}
[[ "$key" =~ ^(scan|part[0-9]{3}|merge|assets|pack|review)$ ]]
log="logs/$key.$LSB_JOBID"
exec 3>&1
finish() {
    local rc=$?
    trap - EXIT
    echo "finish $(date -Is) rc=$rc"
    echo "$rc" > "$log.exit"
    printf 'job=%s stage=%s host=%s rc=%s dir=%s\n' "$LSB_JOBID" "$key" "$(hostname)" "$rc" "$PWD" >&3
    exit "$rc"
}
trap finish EXIT
exec >"$log.log" 2>&1
echo "start $(date -Is) job=$LSB_JOBID host=$(hostname) task=$key slots=$LSB_DJOB_NUMPROC"
source "$HOME/anaconda3/etc/profile.d/conda.sh"
conda activate "$HOME/anaconda3/envs/liftoff_lb"
set -u
[[ "$CONDA_PREFIX" == "$HOME/anaconda3/envs/liftoff_lb" ]]
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 PYTHONUTF8=1 PYTHONHASHSEED=0
export PYTHONPATH="$PWD/src:$PWD" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
sha256sum -c config/PHASE1_FREEZE.sha256
cli() { python -u -m teboundaudit "$@"; }
