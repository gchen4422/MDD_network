#!/bin/bash

#SBATCH --time=01:00:00
#SBATCH --partition=cpu
#SBATCH --qos=normal
#SBATCH --job-name=lava_merge
#SBATCH --mem=16000
#SBATCH --dependency=afterany:39252391
#SBATCH --output=lava_results/logs/merge_%j.out
#SBATCH --error=lava_results/logs/merge_%j.err

# ============================================================
# Post-LAVA merge + validation
# Runs automatically after array job 39252391 completes.
# Uses afterany (not afterok) so we can diagnose failures too.
# ============================================================

cd .

OUTDIR="lava_results"
LOGFILE="${OUTDIR}/lava_merge_validation.log"

exec > >(tee -a "$LOGFILE") 2>&1

echo "========================================================"
echo "LAVA merge & validation log"
echo "Started: $(date)"
echo "========================================================"

# --- 1. Check which array tasks completed ---------------------
echo ""
echo "--- 1. Array job completion status ---"

EXPECTED_TRAITS=(
  abpain alcoholism anemia anx asthma
  backpain bipolar bmi chestpain chronic
  constipation fibromyalgia gerd headache hypovolemia
  mental_status ost sleepapno_useful spondylosis_useful tobacco
  urinary_tract_infection vomitting Acute_renal_failure
  Essential_hypertension Hyperlipidemia IBS
  Symptoms_nevous_system T2D Urinary_incontinence
)

n_found=0
n_missing=0
missing_traits=""
for trait in "${EXPECTED_TRAITS[@]}"; do
  f="${OUTDIR}/lava_dep_vs_${trait}.tsv"
  if [ -f "$f" ]; then
    rows=$(wc -l < "$f")
    rows=$((rows - 1))  # subtract header
    echo "  OK: lava_dep_vs_${trait}.tsv ($rows bivariate tests)"
    n_found=$((n_found + 1))
  else
    echo "  MISSING: lava_dep_vs_${trait}.tsv"
    n_missing=$((n_missing + 1))
    missing_traits="${missing_traits} ${trait}"
  fi
done

echo ""
echo "Found: ${n_found}/29 output files"
echo "Missing: ${n_missing}/29"

if [ "$n_missing" -gt 0 ]; then
  echo "WARNING: Missing traits:${missing_traits}"
  echo ""
  echo "Checking SLURM logs for failed tasks..."
  # Map trait index to task ID
  for id in $(seq 1 29); do
    err="${OUTDIR}/logs/slurm_39252391_${id}.err"
    out="${OUTDIR}/logs/slurm_39252391_${id}.out"
    if [ -f "$err" ]; then
      has_done=$(grep -c "Done:" "$err" 2>/dev/null)
      has_error=$(grep -ci "error\|fatal\|killed\|oom\|exceeded" "$err" 2>/dev/null)
      if [ "$has_done" -eq 0 ]; then
        echo "  Task $id: no 'Done' message in stderr"
        echo "    Last 3 stderr lines:"
        tail -3 "$err" | sed 's/^/      /'
        echo "    Last 3 stdout lines:"
        tail -3 "$out" | sed 's/^/      /'
      fi
    fi
  done
fi

# --- 2. Check for tasks with 0 passing loci -------------------
echo ""
echo "--- 2. Tasks with 0 bivariate tests (no loci passed univariate filter) ---"
zero_traits=0
for id in $(seq 1 29); do
  err="${OUTDIR}/logs/slurm_39252391_${id}.err"
  if [ -f "$err" ]; then
    zero_msg=$(grep "0 loci passed" "$err" 2>/dev/null)
    if [ -n "$zero_msg" ]; then
      echo "  Task $id: $zero_msg"
      zero_traits=$((zero_traits + 1))
    fi
  fi
done
if [ "$zero_traits" -eq 0 ]; then
  echo "  (none — all traits had at least some loci passing the univariate filter)"
fi

# --- 3. Run merge if we have at least some results ------------
if [ "$n_found" -eq 0 ]; then
  echo ""
  echo "FATAL: No output files found. Cannot run merge. Exiting."
  echo "Finished: $(date)"
  exit 1
fi

if [ "$n_found" -lt 29 ]; then
  echo ""
  echo "WARNING: Only ${n_found}/29 files found. Proceeding with merge on available files."
  echo "  (Missing traits will be absent from combined results.)"
fi

echo ""
echo "--- 3. Running merge script: 3_lava_merge_results.R ---"
Rscript 3_lava_merge_results.R
merge_exit=$?

if [ "$merge_exit" -ne 0 ]; then
  echo "ERROR: Merge script exited with code $merge_exit"
  echo "Finished: $(date)"
  exit 1
fi

echo ""
echo "Merge completed successfully."

# --- 4. Validate merged output --------------------------------
echo ""
echo "--- 4. Validating merged output ---"

COMBINED="${OUTDIR}/lava_local_rg_MDD_vs_29traits.tsv"
SUMMARY="${OUTDIR}/lava_per_trait_summary.tsv"

if [ ! -f "$COMBINED" ]; then
  echo "ERROR: Combined output file not found: $COMBINED"
  exit 1
fi

total_rows=$(tail -n +2 "$COMBINED" | wc -l)
echo "Total bivariate tests in combined file: $total_rows"

# Check for expected columns
header=$(head -1 "$COMBINED")
echo "Columns: $header"

# Check for NA/NaN in critical columns
for col in rho p rho_lower rho_upper; do
  na_count=$(awk -F'\t' -v col="$col" 'NR==1{for(i=1;i<=NF;i++) if($i==col) c=i} NR>1 && ($c=="NA" || $c=="NaN" || $c==""){count++} END{print count+0}' "$COMBINED")
  echo "  NA/NaN in '$col': $na_count"
done

# Check rho range (should be -1 to 1)
out_of_range=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="rho") c=i} NR>1 && ($c+0 < -1 || $c+0 > 1){count++} END{print count+0}' "$COMBINED")
echo "  rho values outside [-1,1]: $out_of_range"

# Check p-value range (should be 0 to 1)
bad_p=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="p") c=i} NR>1 && ($c+0 < 0 || $c+0 > 1){count++} END{print count+0}' "$COMBINED")
echo "  p-values outside [0,1]: $bad_p"

# Count significant results (per-trait Bonferroni)
sig_bonf=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="sig_bonferroni") c=i} NR>1 && $c=="TRUE"{count++} END{print count+0}' "$COMBINED")
echo "  Significant (per-trait Bonferroni): $sig_bonf / $total_rows"

# Count positive vs negative rho among Bonferroni-significant
pos_bonf=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="sig_bonferroni") fc=i; if($i=="rho_sign") rc=i}} NR>1 && $fc=="TRUE" && $rc=="positive"{count++} END{print count+0}' "$COMBINED")
neg_bonf=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="sig_bonferroni") fc=i; if($i=="rho_sign") rc=i}} NR>1 && $fc=="TRUE" && $rc=="negative"{count++} END{print count+0}' "$COMBINED")
echo "  Bonferroni-significant concordant (rho>0): $pos_bonf"
echo "  Bonferroni-significant discordant (rho<0): $neg_bonf"

# Number of unique traits in results
n_traits=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="trait2") c=i} NR>1{print $c}' "$COMBINED" | sort -u | wc -l)
echo "  Unique traits in results: $n_traits / 29"

# --- 5. Per-trait summary check --------------------------------
echo ""
echo "--- 5. Per-trait summary ---"
if [ -f "$SUMMARY" ]; then
  echo "  (from $SUMMARY)"
  cat "$SUMMARY" | column -t -s $'\t'
else
  echo "  WARNING: Per-trait summary file not found."
fi

# --- 6. Top 10 most significant loci --------------------------
echo ""
echo "--- 6. Top 10 most significant local rg results ---"
head -1 "$COMBINED"
tail -n +2 "$COMBINED" | head -10
echo ""

# --- 7. Flag potential issues ----------------------------------
echo ""
echo "--- 7. Potential issues ---"
issues=0

if [ "$n_missing" -gt 0 ]; then
  echo "  [!] $n_missing trait(s) missing from results:${missing_traits}"
  issues=$((issues + 1))
fi

if [ "$out_of_range" -gt 0 ]; then
  echo "  [!] $out_of_range rho values outside [-1,1] — possible estimation issue"
  issues=$((issues + 1))
fi

if [ "$bad_p" -gt 0 ]; then
  echo "  [!] $bad_p p-values outside [0,1] — possible bug"
  issues=$((issues + 1))
fi

if [ "$total_rows" -lt 100 ]; then
  echo "  [!] Only $total_rows bivariate tests — unexpectedly low (expected hundreds)"
  issues=$((issues + 1))
fi

if [ "$n_traits" -lt "$n_found" ]; then
  echo "  [!] Only $n_traits unique traits in results despite $n_found output files"
  issues=$((issues + 1))
fi

if [ "$issues" -eq 0 ]; then
  echo "  No issues detected."
fi

echo ""
echo "========================================================"
echo "Finished: $(date)"
echo "Log saved to: $LOGFILE"
echo "========================================================"
