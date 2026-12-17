#!/usr/bin/env python3
"""Node-label permutation test of within-minus-between LDSC correlations.

"""

import argparse
import csv
import hashlib
import json
from collections import Counter
from itertools import combinations
from pathlib import Path

import numpy as np
from openpyxl import load_workbook

from community_labels import BOOK, COMMUNITY, COMMUNITY_NAMES, normalize


def read_pairs(book):
    workbook = load_workbook(book, read_only=True, data_only=True)
    rows = []
    in_section = False
    try:
        sheet = workbook["Supp5_genetic_correlation"]
        for values in sheet.iter_rows(values_only=True):
            if values[:3] == ("Trait1", "Trait2", "rg"):
                in_section = True
                continue
            if not in_section:
                continue
            if not values or values[0] is None:
                if rows:
                    break
                continue
            a, b = normalize(values[0]), normalize(values[1])
            rg, se, z, p = map(float, values[2:6])
            if not np.all(np.isfinite([rg, se, z, p])):
                raise ValueError(f"Nonfinite estimate: {a}, {b}")
            rows.append((a, b, rg, se, z, p))
            if len(rows) == 435:
                break
    finally:
        workbook.close()
    if len(rows) != 435:
        raise ValueError(f"Expected 435 S5A pairs, got {len(rows)}")
    all_keys = [tuple(sorted(r[:2])) for r in rows]
    if len(set(all_keys)) != 435 or any(a == b for a, b in all_keys):
        raise ValueError("Duplicate or self-pair in S5A")
    if sum(r[5] < 0.05 / 435 for r in rows) != 196:
        raise ValueError("Overall Bonferroni-significant count differs from S5")
    rows = [r for r in rows if "Major depressive disorder" not in r[:2]]
    traits = sorted({t for row in rows for t in row[:2]})
    if len(traits) != 29 or len(rows) != 406:
        raise ValueError("Expected 29 non-MDD traits and 406 pairs")
    if {tuple(sorted(r[:2])) for r in rows} != set(combinations(traits, 2)):
        raise ValueError("Non-MDD pair matrix is incomplete")
    if set(traits) != set(COMMUNITY):
        raise ValueError("Trait set differs from existing community mapping")
    return traits, rows


def run_test(labels, i, j, rg, n_permutations, seed):
    within = labels[i] == labels[j]
    n_within, n_between = int(within.sum()), int((~within).sum())
    observed = float(rg[within].mean() - rg[~within].mean())
    rng = np.random.default_rng(seed)
    null = np.empty(n_permutations)
    total = rg.sum()
    for b in range(n_permutations):
        shuffled = rng.permutation(labels)
        mask = shuffled[i] == shuffled[j]
        if mask.sum() != n_within:
            raise ValueError("Permutation changed the number of within pairs")
        within_sum = rg[mask].sum()
        null[b] = within_sum / n_within - (total - within_sum) / n_between
    # Numerical tolerance includes ties despite different summation orders.
    exceed = int(np.count_nonzero(null >= observed - 1e-12))
    p = (exceed + 1) / (n_permutations + 1)
    return within, observed, null, exceed, p


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", type=Path, default=BOOK)
    parser.add_argument("--permutations", type=int, default=100_000)
    parser.add_argument("--seed", type=int, default=20261106)
    parser.add_argument("--outdir", type=Path,
                        default=Path(__file__).resolve().parent /
                        "genetic_community_permutation_20261106")
    args = parser.parse_args()
    if args.permutations < 1:
        parser.error("--permutations must be positive")
    if args.outdir.exists():
        parser.error("Output directory already exists; use a new --outdir")

    traits, rows = read_pairs(args.workbook)
    ids = {t: k for k, t in enumerate(traits)}
    labels = np.array([COMMUNITY[t] for t in traits])
    i = np.array([ids[r[0]] for r in rows])
    j = np.array([ids[r[1]] for r in rows])
    rg = np.array([r[2] for r in rows])
    within, observed, null, exceed, p = run_test(
        labels, i, j, rg, args.permutations, args.seed)
    if (int(within.sum()), int((~within).sum())) != (99, 307):
        raise ValueError("Within/between pair counts differ from original comparison")
    if not np.isclose(rg[within].mean(), 0.2850785454545455, atol=1e-12, rtol=0):
        raise ValueError("Within mean does not reproduce manuscript comparison")
    if not np.isclose(rg[~within].mean(), 0.20368102280130293, atol=1e-12, rtol=0):
        raise ValueError("Between mean does not reproduce manuscript comparison")
    # A constant matrix must give a tied, nonsignificant result.
    _, _, _, check_count, check_p = run_test(labels, i, j, np.ones_like(rg), 20, 1)
    assert check_count == 20 and check_p == 1.0

    absolute_exceed = int(np.count_nonzero(np.abs(null) >= abs(observed) - 1e-12))
    opposite_exceed = int(np.count_nonzero(null <= -abs(observed) + 1e-12))
    p_two_sided = (absolute_exceed + 1) / (args.permutations + 1)
    result = {
        "source_workbook": str(args.workbook.resolve()),
        "source_sha256": hashlib.sha256(args.workbook.read_bytes()).hexdigest(),
        "sheet": "Supp5_genetic_correlation, S5A",
        "n_traits_excluding_MDD": len(traits),
        "community_names": COMMUNITY_NAMES,
        "community_sizes_excluding_MDD": dict(sorted(Counter(labels.tolist()).items())),
        "n_pairs": len(rows), "n_within": int(within.sum()),
        "n_between": int((~within).sum()),
        "mean_rg_within": float(rg[within].mean()),
        "mean_rg_between": float(rg[~within].mean()),
        "observed_difference": observed,
        "n_permutations": args.permutations, "seed": args.seed,
        "rng": "numpy.random.default_rng (PCG64)", "numpy_version": np.__version__,
        "alternative": "greater: observed within-minus-between exceeds random-label expectation",
        "n_permuted_differences_ge_observed": exceed,
        "p_permutation_plus_one": p,
        "p_monte_carlo_standard_error_approx": float(np.sqrt(p * (1-p) / args.permutations)),
        "two_sided_definition": "P(|permuted within-minus-between| >= |observed within-minus-between|); plus-one correction. The exact random-label null expectation is zero for the complete pair matrix.",
        "n_absolute_permuted_differences_ge_absolute_observed": absolute_exceed,
        "n_permuted_differences_le_negative_absolute_observed": opposite_exceed,
        "p_two_sided_absolute_plus_one": p_two_sided,
        "p_two_sided_monte_carlo_standard_error_approx": float(np.sqrt(p_two_sided * (1-p_two_sided) / args.permutations)),
        "null_range": [float(null.min()), float(null.max())],
        "null_mean": float(null.mean()), "null_sd": float(null.std(ddof=1)),
        "null_quantiles": dict(zip(["0.025", "0.5", "0.975"],
                                   np.quantile(null, [0.025, 0.5, 0.975]).tolist())),
        "rg_range": [float(rg.min()), float(rg.max())],
        "analysis": "Signed unweighted rg means; all valid pairs; no significance filtering or clipping.",
        "interpretation": "Exploratory correspondence test conditional on observed LDSC estimates. "
            "Random-label null assumes exchangeability of disease labels and preserves community sizes "
            "and the correlation matrix, but does not propagate LDSC estimation uncertainty or adjust "
            "for differences in GWAS precision, phenotype definitions, or phenotype ascertainment. "
            "Not independent replication of biological mechanisms.",
    }
    args.outdir.mkdir(parents=True)
    (args.outdir / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
    with (args.outdir / "input_pairs.tsv").open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["trait1", "trait2", "community1", "community2", "relation",
                         "rg", "se", "z", "p_raw"])
        for row, is_within in zip(rows, within):
            writer.writerow([row[0], row[1], COMMUNITY[row[0]], COMMUNITY[row[1]],
                             "within" if is_within else "between", *row[2:]])
    np.savetxt(args.outdir / "permuted_differences.tsv", null,
               header="within_minus_between_mean_rg", comments="", fmt="%.17g")
    print(json.dumps(result, indent=2), flush=True)
    print(f"Outputs: {args.outdir}", flush=True)


if __name__ == "__main__":
    main()
