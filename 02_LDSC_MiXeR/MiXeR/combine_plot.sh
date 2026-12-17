#!/bin/bash

# List of prefixes (before .fit)
prefixes=(
  Essential_hypertension_format_noMHC_vs_headache_format_eaf_noMHC
  Hyperlipidemia_format_noMHC_vs_alcoholism_format_eaf_noMHC
  Hyperlipidemia_format_noMHC_vs_bipolar_format_eaf_noMHC
  IBS_format_noMHC_vs_alcoholism_format_eaf_noMHC
  IBS_format_noMHC_vs_bmi_format_eaf_noMHC
  IBS_format_noMHC_vs_chronic_airway_obstruction_format_eaf_noMHC
  IBS_format_noMHC_vs_Essential_hypertension_format_eaf_noMHC
  IBS_format_noMHC_vs_T2D_format_eaf_noMHC
  T2D_format_noMHC_vs_alcoholism_format_eaf_noMHC
  T2D_format_noMHC_vs_bipolar_format_eaf_noMHC
  T2D_format_noMHC_vs_headache_format_eaf_noMHC
)

for prefix in "${prefixes[@]}"; do
  echo "Combining $prefix..."
  python3 ~/mixer/precimed/mixer_figures.py combine --json ${prefix}.fit.rep@.json --out ${prefix}.fit
  echo "Running two for $prefix..."
  python3 ~/mixer/precimed/mixer_figures.py two --json ${prefix}.fit.json --out ${prefix}.fit --statistic mean std
done
