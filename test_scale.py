#!/usr/bin/env python3
"""Scale invariants for the barcode index.

The end-to-end suite runs a few hundred cells. That is the right size for
checking correctness, and structurally incapable of catching a cost that only
bites at 10^5 seeds -- which is exactly how a fixed k-mer size survived every
test and then made a real run take two hours. These checks are cheap and assert
the properties that degrade with scale, without needing a large dataset.
"""
import random
import sys
import time

from scorer.ont import BarcodeCorrector, bounded_edit

FAIL = []


def _sub(s, k, rng):
    s = list(s)
    for i in rng.sample(range(len(s)), k):
        s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
    return "".join(s)


def _dele(s, k, rng):
    s = list(s)
    for i in sorted(rng.sample(range(len(s)), k), reverse=True):
        s.pop(i)
    return "".join(s)


def check(name, ok, detail=""):
    print(f"  {'PASS' if ok else 'FAIL'}  {name}{'  -- ' + detail if detail else ''}")
    if not ok:
        FAIL.append(name)


def main():
    rng = random.Random(7)
    rand = lambda n: "".join(rng.choice("ACGT") for _ in range(n))

    # 1. the filter must be EXACT: a seed within max_dist is always SURFACED as a candidate.
    #
    # The previous index voted on positioned k-mers and kept only the 40 best-voted candidates.
    # That dropped real parents as the reference set grew, because a two-substitution neighbour
    # scores the minimum number of votes and is outranked by coincidental ones. Against a
    # brute-force oracle at 200,000 seeds it recovered 76.4% of two-substitution neighbours and
    # 51.5% of two-deletion neighbours, on data whose dominant error is the indel.
    #
    # This asserts the filter, not the final call: whether the parent reaches bounded_edit at
    # all. A genuine tie may still refuse the correction afterwards, which is correct behaviour
    # and is checked separately below.
    print("filter surfaces every neighbour within max_dist")
    for n in (5_000, 50_000, 200_000):
        seeds = {rand(16): 1 for _ in range(n)}
        c = BarcodeCorrector(seeds, min_count=1, max_dist=2)
        pos = {b: i for i, b in enumerate(c.seeds)}
        pool = c.seeds
        trials, missed = 200, {"sub2": 0, "del2": 0, "subdel": 0}
        for _ in range(trials):
            s = rng.choice(pool)
            for name, q in (("sub2", _sub(s, 2, rng)), ("del2", _dele(s, 2, rng)),
                            ("subdel", _dele(_sub(s, 1, rng), 1, rng))):
                if bounded_edit(q, s, 2) > 2:
                    continue                  # the mutation collided; not a distance-2 pair
                cands, _, _ = c.candidates(q)
                if pos[s] not in cands:
                    missed[name] += 1
        for name, m in missed.items():
            check(f"{n:,} seeds: no {name} neighbour dropped by the filter", m == 0,
                  f"{m} of {trials} dropped")

    # 2. candidate growth must stay proportional to the reference set, never worse.
    #
    # It is NOT bounded, and cannot be: the number of genuine neighbours within two edits grows
    # linearly with the reference set, so every exact method grows with it. What must not happen
    # is super-linear growth, which would mean the key has stopped discriminating.
    print("\nper-query work")
    work = {}
    for n in (5_000, 200_000):
        seeds = {rand(16): 1 for _ in range(n)}
        c = BarcodeCorrector(seeds, min_count=1, max_dist=2)
        qs = [rand(16) for _ in range(200)]
        t0 = time.time()
        for q in qs:
            c.correct(q)
        work[n] = c.candidates_examined / max(c.queries, 1)
        print(f"    {n:,} seeds: {work[n]:,.0f} candidates/query, "
              f"{(time.time() - t0) / len(qs) * 1000:.2f} ms/query")
    grew = work[200_000] / max(work[5_000], 1e-9)
    check("candidate growth is no worse than proportional to the seed set",
          grew <= 48, f"candidates grew {grew:.1f}x for 40x more seeds")

    # 3. correctness is unchanged by the index size: a planted neighbour is found
    print("\ncorrectness at scale")
    for n in (5_000, 200_000):
        seeds = {rand(16): 1 for _ in range(n)}
        target = rand(16)
        seeds[target] = 100
        c = BarcodeCorrector(seeds, min_count=1, max_dist=2)
        q = target[:7] + ("A" if target[7] != "A" else "C") + target[8:]
        got = c.correct(q)
        check(f"{n:,} seeds: 1-substitution neighbour recovered",
              got == target, f"got {got}")

    # 4. a tie must still be refused rather than guessed
    print("\ntie handling")
    base = rand(16)
    a = "A" + base[1:]
    b = "C" + base[1:]
    q = "G" + base[1:]
    c = BarcodeCorrector({a: 5, b: 5}, min_count=1, max_dist=2)
    check("equidistant candidates refused", c.correct(q) is None, f"got {c.correct(q)}")

    print()
    if FAIL:
        print(f"FAILED: {', '.join(FAIL)}")
        return 1
    print("ALL SCALE CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
