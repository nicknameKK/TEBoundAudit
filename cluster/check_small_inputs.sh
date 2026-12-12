#!/usr/bin/env bash
# Metadata and small-file checks only. No traversal, biological processing or new job.
set -euo pipefail
umask 027
root=/gss1/home/radishlab6014/workstation/TEBoundAudit
[[ $# == 1 && $1 =~ ^p0\.[A-Za-z0-9]+$ ]]
base="$root/runs/$1"
[[ -d "$base" && "$(cat "$base/EXIT_CODE")" == 0 ]]
(cd "$base" && sha256sum --quiet -c SHA256SUMS.txt)
dir=$(mktemp -d "$root/runs/review.XXXXXXXX")
printf 'review_dir=%s\n' "$dir"
cd -- "$dir"
cp "$root/cluster/check_small_inputs.sh" .
cp "$base/INPUT_MANIFEST.tsv" INPUT_MANIFEST.tsv
# The original run used a single separator. Normalize to sha256sum text mode.
sed -E 's/^([[:xdigit:]]{64}) ([^ ])/\1  \2/' "$base/INPUT_SHA256SUMS.txt" > INPUT_SHA256SUMS.txt
cp "$base/SHA256SUMS.txt" JOB_SHA256SUMS.txt
cp "$base/PARAMETERS.json" JOB_PARAMETERS.json
cp "$base/ENVIRONMENT.tsv" ENVIRONMENT.tsv
printf '{"phase":0,"kind":"small_file_metadata_check","parent_run":"%s","time":"%s","host":"%s","max_bytes_each":5242880,"parent_config":"JOB_PARAMETERS.json","commands":"check_small_inputs.sh"}\n' \
    "$base" "$(date -Is)" "$(hostname)" > PARAMETERS.json
bt=/gss1/home/radishlab6014/BrassiTrace
tv="$bt/results/transcript_validation"
rev="$tv/chiifu_13_model_review"
check() {
    local role=$1 f=$2 size digest before after mt
    if [[ ! -f "$f" || ! -r "$f" ]]; then
        printf 'unavailable\t%s\n' "$f" >> notices.tsv
        return
    fi
    before=$(stat -Lc '%s %y %i' "$f")
    size=$(stat -Lc '%s' "$f")
    if (( size > 5242880 || size == 0 )); then
        printf 'size_excluded\t%s\n' "$f" >> notices.tsv
        return
    fi
    mt=$(date -d "$(stat -Lc '%y' "$f")" +%s%N)
    digest=$(sha256sum "$f")
    after=$(stat -Lc '%s %y %i' "$f")
    [[ "$after" == "$before" ]]
    if grep -Fxq "$digest" INPUT_SHA256SUMS.txt; then
        case "$role" in
            star_log) grep -m1 '^genomeDir ' "$f" | sed "s!^!$f  !" >> STAR_INDEX.txt || true ;;
            metadata_only) cp -- "$f" "$3" ;;
        esac
        return
    fi
    printf 'Chiifu\t%s\t%s\t%s\t%s\t%s\t%s\t.\tHASHED_SMALL\n' "$role" "$f" "$(readlink -f "$f")" "$size" "$mt" "${digest%% *}" >> INPUT_MANIFEST.tsv
    printf '%s\n' "$digest" >> INPUT_SHA256SUMS.txt
    case "$role" in
        star_log) grep -m1 '^genomeDir ' "$f" | sed "s!^!$f  !" >> STAR_INDEX.txt || true ;;
        metadata_only) cp -- "$f" "$3" ;;
    esac
}
printf 'note\tpath\n' > notices.tsv
for sample in CRR589120 CRR589126 CRR589121 CRR589127; do
    sub=chiifu_cra008542_prefix750000
    case "$sample" in CRR589121|CRR589127) sub=chiifu_cra008542_rep2_round4;; esac
    check star_sj "$tv/$sub/$sample/SJ.out.tab"
    check star_log "$tv/$sub/$sample/Log.out"
done
for sample in CRR589120 CRR589126; do
    check star_sj_review_copy "$rev/5prime_read_alignments/$sample/SJ.out.tab"
done
for sample in SRR17023434 SRR17023435; do
    check raw_subread_prefix "$rev/raw_subreads/${sample}_prefix.fastq.gz"
done
check metadata_only "$rev/raw_subreads/source_manifest.json" SUBREAD_SOURCE.json
check metadata_only "$rev/step6_refined_review/pacbio_archive_status.json" PACBIO_STATUS.json
check metadata_only "$bt/work/transcript_validation/chiifu_cra008542_rep2_round4/source_manifest.json" RNA_REP2.json
cp -- "$bt/data/validation/Chiifu_RNAseq/CRA008542_prefix750000/source_manifest.json" RNA_REP1.json
grep -F "$(sha256sum RNA_REP1.json | cut -d' ' -f1)  $bt/data/validation/Chiifu_RNAseq/CRA008542_prefix750000/source_manifest.json" INPUT_SHA256SUMS.txt >/dev/null
sha256sum -- "$base"/*.out "$base"/*.err "$base/SHA256SUMS.txt" > JOB_LOG_SHA256SUMS.txt
LC_ALL=C sha256sum -- * > SHA256SUMS.txt
sha256sum --quiet -c SHA256SUMS.txt
wc -l INPUT_MANIFEST.tsv notices.tsv
