#!/usr/bin/env bash
set -euo pipefail

# 1. Set input and output paths
here=$(cd -- "$(dirname -- "$0")" && pwd)
mode=${1:---check}
input=${2:-"$here/../../30_trait_summstats/formatted_all"}
output=${3:-"$here/munged_S4"}
hm3=${HM3:-"$input/eur_w_ld_chr/w_hm3.snplist"}
munge=${MUNGE:-munge_sumstats.py}
reuse=${REUSE_DIR:-}
die() { echo "$*" >&2; exit 1; }
[[ $# -le 3 && ( $mode == --check || $mode == --run ) ]] ||
    die "Usage: $0 [--check|--run] [formatted_dir] [new_output_dir]"
[[ -z $reuse || -d $reuse ]] || die "Invalid REUSE_DIR: $reuse"
[[ $output = /* ]] || output=$PWD/$output
if [[ -n ${LDSC_PYTHON:-} ]]; then
    runner=("$LDSC_PYTHON" "$munge")
else
    runner=("$munge")
fi

# 2. Define the traits and their corresponding files
# code | formatted basename | S4 Excel row | PheCode | total N | phenotype
traits() {
    cat <<'S4'
abpain|abdominal_pain_format_noMHC.csv.gz|4|785|157529|Abdominal pain
alcoholism|alcoholism_format_noMHC.csv.gz|5|317.1|537349|Alcoholism
anemia|anemia_format_noMHC.csv.gz|20|285|375919|Other anemias
anx|anxiety_format_noMHC.csv.gz|7|300.1|475216|Anxiety disorder
asthma|asthma_format_noMHC.csv.gz|8|495|127669|Asthma
backpain|backpain_format_noMHC.csv.gz|9|760|193303|Back pain
bipolar|bipolar_format_noMHC.csv.gz|10|296.1|413466|Bipolar
bmi|bmi_format_noMHC.csv.gz|18|278.1|694649|Obesity
chestpain|chest_pain_format_noMHC.csv.gz|17|418|382525|Nonspecific chest pain
chronic|chronic_airway_obstruction_format_noMHC.csv.gz|11|496|321047|Chronic airway obstruction
constipation|constipation_format_noMHC.csv.gz|12|563|167875|Constipation
dep|depression_pgc_format_eaf_noMHC.csv.gz|26|296.22|1639572|Major depressive disorder
fibromyalgia|fibromyalgia_format_noMHC.csv.gz|15|770|277526|Myalgia and myositis unspecified
gerd|GERD_format_noMHC.csv.gz|13|530.11|385276|GERD
headache|headache_format_noMHC.csv.gz|21|339|224073|Other headache syndromes
hypovolemia|hypovolemia_format_noMHC_BP37.csv.gz|14|276.5|326826|Hypovolemia
mental_status|mental_status_format_noMHC_BP37.csv.gz|6|292.4|360321|Altered mental status
ost|osteoarthrosis_format_noMHC.csv.gz|19|740.9|50508|Osteoarthrosis NOS
sleepapno_useful|sleepapno_format_noMHC_BP37.csv.gz|22|327.3|375657|Sleep apnea
spondylosis_useful|spondylosis_format_noMHC_BP37.csv.gz|23|721.1|290856|Spondylosis without myelopathy
tobacco|tobacco_use_format_noMHC_BP37.csv.gz|24|318|183196|Tobacco use disorder
urinary_tract_infection|urinary_tract_infection_format_noMHC.csv.gz|25|591|392427|Urinary tract infection
vomitting|vomitting_format_noMHC.csv.gz|16|789|182260|Nausea and vomiting
Acute_renal_failure|Acute_renal_failure_format_noMHC.csv.gz|30|585.1|369085|Acute renal failure
Essential_hypertension|Essential_hypertension_format_noMHC_BP37.csv.gz|31|401.1|358088|Essential hypertension
Hyperlipidemia|Hyperlipidemia_format_noMHC.csv.gz|32|272.1|408878|Hyperlipidemia
IBS|IBS_format_noMHC.csv.gz|33|564.1|486601|Irritable Bowel Syndrome
Symptoms_nevous_system|Symptoms_nevous_system_format_noMHC.csv.gz|29|781|408961|Symptoms involving nervous and musculoskeletal systems
T2D|T2D_format_noMHC.csv.gz|27|250.2|659316|Type 2 diabetes
Urinary_incontinence|Urinary_incontinence_format_noMHC.csv.gz|28|599.4|393786|Urinary incontinence
S4
}

has_columns() {
    local file=$1 header col
    shift
    IFS= read -r header < <(gzip -cd -- "$file" 2>/dev/null) || return 1
    for col in "$@"; do
        [[ " $header " =~ [[:space:]]$col[[:space:]] ]] || return 1
    done
}

# 3. Check the input files for all 30 traits
declare -a codes=() sources=() actions=()
missing=0
jobs=0
while IFS='|' read -r code filename row phe n trait; do
    src=$input/$filename
    action=munge
    if [[ -n $reuse && -f $reuse/$code.sumstats.gz ]]; then
        src=$reuse/$code.sumstats.gz
        action=reuse
        has_columns "$src" SNP A1 A2 Z N || action=invalid
    elif [[ ! -s $src ]]; then
        action=missing
    elif has_columns "$src" SNP A1 A2 Z N PVAL; then
        jobs=$((jobs+1))
    else
        action=invalid
    fi
    printf '%-8s %-26s %s\n' "$action" "$code" "$src"
    case $action in missing|invalid) missing=$((missing+1));; esac
    codes+=("$code")
    sources+=("$src")
    actions+=("$action")
done < <(traits)
[[ ${#codes[@]} == 30 ]] || die "Expected 30 S4 traits"
echo "S4: $jobs to munge, $((30-jobs-missing)) to reuse, $missing missing/invalid"
if (( jobs )); then
    [[ -s $hm3 ]] || die "Set HM3 to a HapMap3 SNP/A1/A2 file"
    if [[ -n ${LDSC_PYTHON:-} ]]; then
        [[ -f $munge ]] || die "Set MUNGE to the Python script path"
    fi
    command -v "${runner[0]}" >/dev/null || die "Not found: ${runner[0]}"
fi
(( missing == 0 )) || die "Resolve the listed inputs first."
[[ $mode == --run ]] || exit 0
mkdir -- "$output" || die "Choose a new output directory; refusing to overwrite."
manifest=$output/list.txt.partial
printf 'name\ttrait_code\n' > "$manifest"

# 4. Munge the summary statistics for each trait
for i in "${!codes[@]}"; do
    code=${codes[i]}
    src=${sources[i]}
    prefix=$output/$code
    file=$prefix.sumstats.gz

    if [[ ${actions[i]} == reuse ]]; then
        cp -- "$src" "$file"
    else
        # Use Z for direction, as some files also contain BETA or OR.
        # Keep the N column from the formatted GWAS.
        "${runner[@]}" \
            --sumstats "$src" \
            --merge-alleles "$hm3" \
            --chunksize 500000 \
            --signed-sumstats Z,0 \
            --out "$prefix" </dev/null
    fi

    # 5. Check the munged file and add it to the list for 2_ldsc.R
    gzip -t -- "$file"
    has_columns "$file" SNP A1 A2 Z N || die "Invalid munged file: $file"
    gzip -cd -- "$file" | awk 'END {exit (NR < 2)}' || die "No SNPs for $code"
    printf '%s\t%s\n' "$file" "$code" >> "$manifest"
done

mv -- "$manifest" "$output/list.txt"
echo "Use $output/list.txt as list.txt in the working directory of 2_ldsc.R."
