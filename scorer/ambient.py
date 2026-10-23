"""Ambient-aware clone calling.

The dominance rule in `assign` asks whether one clone holds most of a cell's
UMIs. That works when a cell's counts come from the cell. It fails badly when
every droplet also contains a soup of free-floating barcode transcript, because
then a cell's profile converges on the ambient profile as you sequence it
deeper: on the real barcode25 library the median share of the dominant clone in
deep cells was 0.484 against an ambient expectation of 0.486, and the fraction
of cells called *fell* from 34% to 0.1% as depth rose. More evidence produced
fewer calls, which is the wrong direction and the clearest sign the question was
wrong rather than the data.

The question that survives contamination is not "does this clone dominate?" but
"is this clone present in more copies than ambient alone would put here?" That
is a test against a null, and it needs three things to be honest:

1. An ambient profile estimated from droplets that are *only* ambient, rather
   than from the whole library, which contains the signal being tested.
2. A null with the right variance. Sampling from ambient is overdispersed
   relative to a binomial -- the ambient profile itself varies between droplets
   -- and a binomial null therefore calls far too much. The dispersion is fit
   from the ambient droplets instead of assumed.
3. Multiple-testing control across every (cell, clone) pair tested, not per cell.
"""
import numpy as np

# --------------------------------------------------------------------------
# ambient profile
# --------------------------------------------------------------------------

def estimate_ambient(cell_totals, pairs, max_umi=3, min_pool=20_000):
    """Ambient clone proportions, pooled over the shallowest droplets.

    Droplets holding only a handful of UMIs are overwhelmingly empty: they carry
    background, not a cell. Pooling them gives a profile that has not been
    contaminated by the cells we are about to test. `max_umi` widens
    automatically if the shallowest droplets do not pool enough UMIs to estimate
    the rarer clones.
    """
    thresh = max_umi
    while True:
        keep = cell_totals.index[cell_totals.values <= thresh]
        sub = pairs[pairs["cell_barcode"].isin(keep)]
        pooled = int(sub["n_umi"].sum())
        if pooled >= min_pool or thresh >= 50:
            break
        thresh += 1
    prof = sub.groupby("clone_barcode")["n_umi"].sum()
    prof = prof / prof.sum()
    return prof, thresh, pooled, len(keep)


def regularise(profile, clones, floor=1e-6):
    """Ambient probability per clone, floored and renormalised.

    `clones` must be the *unique* clone set. Normalising over a per-row array
    instead divides every probability by the number of rows, which makes even a
    single UMI look wildly enriched and calls essentially everything -- map the
    result onto rows afterwards, do not build it from them.
    """
    import pandas as pd
    uniq = pd.Index(pd.unique(pd.Index(clones)))
    p = profile.reindex(uniq).fillna(0.0).astype(float)
    p = p.clip(lower=floor)
    return p / p.sum()


# --------------------------------------------------------------------------
# dispersion
# --------------------------------------------------------------------------

def fit_concentration(counts, totals, p, grid=None):
    """Fit the beta-binomial concentration on droplets known to be ambient.

    A binomial null assumes every droplet draws from an identical ambient
    profile. It does not: the profile drifts, so the observed spread is wider
    than binomial and a binomial test rejects far too often. The beta-binomial
    adds one parameter for that extra spread. Large concentration means close to
    binomial; small means heavily overdispersed.

    Fit by profile likelihood over a log grid -- one parameter, so a grid is
    both sufficient and robust, and it cannot wander off the way an optimiser can
    on a likelihood this flat.
    """
    from scipy.stats import betabinom
    if grid is None:
        grid = np.logspace(0, 5, 26)
    counts = np.asarray(counts, dtype=int)
    totals = np.asarray(totals, dtype=int)
    p = np.asarray(p, dtype=float)
    best, best_ll = None, -np.inf
    for theta in grid:
        a = np.clip(theta * p, 1e-9, None)
        b = np.clip(theta * (1.0 - p), 1e-9, None)
        ll = float(np.sum(betabinom.logpmf(counts, totals, a, b)))
        if np.isfinite(ll) and ll > best_ll:
            best, best_ll = theta, ll
    return float(best), best_ll


# --------------------------------------------------------------------------
# testing
# --------------------------------------------------------------------------

def enrichment_q(counts, totals, p, theta, chunk=500_000):
    """One-sided beta-binomial tail probability per (cell, clone), BH-adjusted.

    BH runs across every pair tested rather than within a cell: the question is
    which (cell, clone) observations are real across the experiment, and
    correcting per cell would let a cell with many clones spend its budget
    differently from one with few.
    """
    from scipy.stats import betabinom
    counts = np.asarray(counts, dtype=int)
    totals = np.asarray(totals, dtype=int)
    p = np.asarray(p, dtype=float)
    a = np.clip(theta * p, 1e-9, None)
    b = np.clip(theta * (1.0 - p), 1e-9, None)

    pv = np.empty(len(counts), dtype=float)
    for s in range(0, len(counts), chunk):
        e = min(s + chunk, len(counts))
        pv[s:e] = betabinom.sf(counts[s:e] - 1, totals[s:e], a[s:e], b[s:e])
    pv = np.clip(pv, 0.0, 1.0)

    m = len(pv)
    order = np.argsort(pv, kind="stable")
    ranked = pv[order] * m / np.arange(1, m + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty(m, dtype=float)
    q[order] = np.clip(ranked, 0.0, 1.0)
    return pv, q


def call_from_q(pairs, q, fdr=0.01, min_umi=2):
    """Turn per-pair significance into one call per cell.

    A cell with exactly one enriched clone is assigned it. Two or more is a
    multiplet -- two integrations, or a doublet -- and is deliberately not
    resolved to whichever is larger, because at these ambient levels the larger
    one is usually just the more abundant background clone.
    """
    df = pairs.copy()
    df["q"] = q
    df["sig"] = (df["q"] < fdr) & (df["n_umi"] >= min_umi)
    return df
