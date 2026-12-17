#!/usr/bin/env bash
# Run from the data directory. Job names are the old runmixer_*.sh stems.
# bash run_mixer.sh fit1 bmi
# bash run_mixer.sh fit2 bmi_depression 1 20
set -euo pipefail

# 1. Select a job from the univariate or bivariate table
usage() {
    echo "Usage: bash run_mixer.sh [--dry-run] fit1|fit2 --list|JOB [FIRST [LAST]]" >&2
    exit 2
}
dry=false
if [[ ${1:-} == --dry-run ]]; then dry=true; shift; fi
(( $# >= 2 && $# <= 4 )) || usage
here=$(cd -- "$(dirname -- "$0")" && pwd)
model=$1
job=$2
case $model in
    fit1) table=$here/univariate.tsv ;;
    fit2) table=$here/bivariate.tsv ;;
    *) usage ;;
esac
if [[ $job == --list ]]; then
    tail -n +2 "$table" | cut -f1
    exit 0
fi
row=$(awk -F '\t' -v job="$job" 'NR>1 && $1==job {print; n++} END {exit(n!=1)}' "$table") ||
    { echo "Unknown or duplicate job: $job" >&2; exit 2; }

# 2. Keep the original filenames, reference paths and restart points
if [[ $model == fit1 ]]; then
    IFS=$'\t' read -r id input1 ref start <<< "$row"
    out=result_uni
    prefix=${input1##*/}
    prefix=${prefix%.csv.gz}
else
    IFS=$'\t' read -r id input1 input2 prefix <<< "$row"
    ref=1000G_EUR_Phase3_plink
    start=1
    out=results_biv
fi
first=${3:-$start}
last=${4:-20}
[[ $first =~ ^[1-9][0-9]?$ && $last =~ ^[1-9][0-9]?$ ]] || usage
(( first <= last && last <= 20 )) || usage
ref=${MIXER_REF_DIR:-$ref}/1000G.EUR.QC
mixer=${MIXER_HOME:-~/mixer}

if ! $dry; then
    if type module >/dev/null 2>&1; then
        module load cmake
        module load boost
    fi
    mkdir -p "$out"
fi

# 3. Fit each replicate using the corresponding univariate estimates
for ((rep=first; rep<=last; rep++)); do
    args=(--trait1-file "$input1")
    if [[ $model == fit2 ]]; then
        trait1=${input1##*/}
        trait2=${input2##*/}
        args+=(--trait2-file "$input2"
               --trait1-params-file "result_uni/${trait1%.csv.gz}.fit.rep$rep.json"
               --trait2-params-file "result_uni/${trait2%.csv.gz}.fit.rep$rep.json")
    fi
    cmd=(python3 "$mixer/precimed/mixer.py" "$model" "${args[@]}"
         --out "$out/$prefix.fit.rep$rep"
         --extract "$ref.prune_maf0p05_rand2M_r2p8.rep$rep.snps"
         --bim-file "$ref.@.bim"
         --ld-file "$ref.@.run4.ld"
         --lib "$mixer/src/build/lib/libbgmg.so")
    if $dry; then
        printf '%q ' "${cmd[@]}"
        printf '\n'
    else
        "${cmd[@]}"
    fi
done
