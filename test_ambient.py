#!/usr/bin/env python3
"""Validate ambient-aware calling against simulated contamination.

The simulation reproduces the thing that broke the dominance rule on real data:
every droplet, cell or not, receives UMIs drawn from a shared ambient pool whose
clone distribution is heavily skewed, and real cells add their own clone on top.
Empty droplets outnumber cells by an order of magnitude, as they do in the real
library.

The property being checked is not just accuracy. It is that recall *rises* with
sequencing depth. The dominance rule got this backwards -- it called 34% of
shallow cells and 0.1% of deep ones -- and any replacement that does not fix the
direction has not fixed the problem.

    python test_ambient.py
"""
import sys

import numpy as np
import pandas as pd

from scorer import ambient

FAIL = []


def check(name, ok, detail=""):
    print(f"  {'PASS' if ok else 'FAIL'}  {name}{'  -- ' + detail if detail else ''}")
    if not ok:
        FAIL.append(name)


def simulate(rng, n_cells=4000, n_empty=40000, n_clones=60,
             ambient_frac=0.75, depth_lo=5, depth_hi=400):
    """Cells with a true clone plus ambient, and empty droplets with only ambient."""
    clones = [f"C{i:03d}" for i in range(n_clones)]
    # heavily skewed abundance, like the real library (top clone ~50%)
    w = np.array([0.9 ** i for i in range(n_clones)])
    amb_p = w / w.sum()

    rows, truth = [], {}
    # real cells
    for i in range(n_cells):
        cb = f"CELL{i:05d}"
        true_clone = clones[rng.choice(n_clones, p=amb_p)]
        depth = int(rng.integers(depth_lo, depth_hi))
        n_amb = rng.binomial(depth, ambient_frac)
        counts = {}
        if n_amb:
            for j, c in enumerate(rng.multinomial(n_amb, amb_p)):
                if c:
                    counts[clones[j]] = counts.get(clones[j], 0) + int(c)
        own = depth - n_amb
        if own:
            counts[true_clone] = counts.get(true_clone, 0) + own
        truth[cb] = true_clone
        for c, k in counts.items():
            rows.append((cb, c, k))
    # empty droplets: ambient only
    for i in range(n_empty):
        cb = f"EMPTY{i:05d}"
        depth = int(rng.integers(1, 40))
        for j, c in enumerate(rng.multinomial(depth, amb_p)):
            if c:
                rows.append((cb, clones[j], int(c)))
    pairs = pd.DataFrame(rows, columns=["cell_barcode", "clone_barcode", "n_umi"])
    return pairs, truth, pd.Series(amb_p, index=clones)


def run_caller(pairs, fdr=0.01, min_umi=2):
    totals = pairs.groupby("cell_barcode")["n_umi"].sum()
    prof, thresh, pooled, n_drop = ambient.estimate_ambient(totals, pairs, max_umi=3)
    p_map = ambient.regularise(prof, pairs["clone_barcode"].unique())
    p_all = p_map.reindex(pairs["clone_barcode"]).to_numpy()
    tot_arr = totals.reindex(pairs["cell_barcode"]).to_numpy()

    amb_cells = totals.index[totals.values <= thresh]
    mask = pairs["cell_barcode"].isin(amb_cells).to_numpy()
    theta, _ = ambient.fit_concentration(
        pairs["n_umi"].to_numpy()[mask], tot_arr[mask], p_all[mask])

    _, q = ambient.enrichment_q(pairs["n_umi"].to_numpy(), tot_arr, p_all, theta)
    df = ambient.call_from_q(pairs, q, fdr=fdr, min_umi=min_umi)
    return df, totals, theta, thresh


def main():
    rng = np.random.default_rng(11)
    print("simulating a contaminated library (75% ambient, 60 clones, 10x empties)\n")
    pairs, truth, amb_p = simulate(rng)
    df, totals, theta, thresh = run_caller(pairs)
    print(f"  ambient estimated from droplets <= {thresh} UMIs")
    print(f"  fitted beta-binomial concentration: {theta:,.0f} "
          f"({'near-binomial' if theta > 1e4 else 'overdispersed'})\n")

    sig = df[df["sig"]]
    per_cell = sig.groupby("cell_barcode")["clone_barcode"].agg(list)

    # 1. precision on real cells
    real = {cb: v for cb, v in per_cell.items() if cb.startswith("CELL")}
    single = {cb: v[0] for cb, v in real.items() if len(v) == 1}
    correct = sum(1 for cb, c in single.items() if truth[cb] == c)
    prec = correct / max(len(single), 1)
    print("accuracy")
    check(f"precision on singly-called cells: {correct:,}/{len(single):,}",
          prec >= 0.95, f"{prec:.3f}")

    # 2. specificity on empty droplets
    empties = [cb for cb in per_cell.index if cb.startswith("EMPTY")]
    n_empty_total = pairs[pairs.cell_barcode.str.startswith("EMPTY")].cell_barcode.nunique()
    fpr = len(empties) / max(n_empty_total, 1)
    check(f"empty droplets called: {len(empties):,}/{n_empty_total:,}",
          fpr <= 0.05, f"false-positive rate {fpr:.4f}")

    # 3. THE key property: recall must rise with depth
    print("\nrecall by depth (this is what the dominance rule got backwards)")
    ok_direction = True
    prev = -1
    for lo, hi in [(5, 19), (20, 49), (50, 99), (100, 199), (200, 400)]:
        cells = [cb for cb in truth if lo <= totals.get(cb, 0) <= hi]
        if len(cells) < 30:
            continue
        got = sum(1 for cb in cells if cb in single and single[cb] == truth[cb])
        r = got / len(cells)
        print(f"    depth {lo:>3}-{hi:<3}  {len(cells):5,} cells   recall {r:5.1%}")
        if prev >= 0 and r < prev - 0.10:
            ok_direction = False
        prev = r
    check("recall does not fall as depth grows", ok_direction)

    # 4. minor clones must be recoverable, not just the abundant one
    print("\nminor clones")
    ranks = {c: i for i, c in enumerate(amb_p.sort_values(ascending=False).index)}
    minor = [cb for cb, c in truth.items() if ranks[c] >= 10]
    got_minor = sum(1 for cb in minor if cb in single and single[cb] == truth[cb])
    r_minor = got_minor / max(len(minor), 1)
    check(f"cells whose true clone is outside the top 10: {got_minor:,}/{len(minor):,}",
          r_minor >= 0.5, f"recall {r_minor:.3f}")

    print()
    if FAIL:
        print(f"FAILED: {', '.join(FAIL)}")
        return 1
    print("ALL AMBIENT CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
