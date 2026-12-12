set -eo pipefail
umask 027
root=/gss1/home/radishlab6014/workstation/TEBoundAudit
cd -- "${LS_SUBCWD:?}"
[[ "$PWD" == "$root"/runs/a5.* && "$LSB_QUEUE" == normal ]]
key=${LSB_JOBNAME#tebound_a5_}
[[ "$key" =~ ^(regression|Chr[1-9]|report|recount|seal|smoke|postcheck)$ ]]
log="logs/$key.$LSB_JOBID"
exec 3>&1
finish() {
    local rc=$?
    trap - EXIT
    echo "finish $(date -Is) rc=$rc"
    echo "$rc" > "$log.exit"
    printf 'job=%s stage=%s node=%s rc=%s dir=%s\n' "$LSB_JOBID" "$key" "$(hostname)" "$rc" "$PWD" >&3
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
sha256sum -c config/PHASE1_FREEZE.sha256 config/A3_FREEZE.sha256 config/A4_FREEZE.sha256
cli() { python -u -m teboundaudit "$@"; }
pilot="$root/runs/p2.Xh5vAWXU"
prior="$root/runs/a4.Xs0N4KKD"
run="$PWD"
rg="$HOME/workstation/changeT2Tgenome/RG_T2T_reference"
repeats="$HOME/workstation/T2T/7_Annotation/1_Repeat/LB.fa.out"
mp="$HOME/BrassiTrace/tools/miniprot-0.18/miniprot"
prep="$root/runs/p1.mdARXBWJ/prep"
sha256sum --quiet -c FROZEN.sha256
