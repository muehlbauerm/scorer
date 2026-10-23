#!/usr/bin/env python3
"""Score a pipeline run against simulate.py's ground truth.

    python3 validate.py --truth sim/truth.json --assignment sim/out.clone_assignment.tsv

A cell counts as correct when the called clone is one the cell actually carries.
Cells the simulator gave two integrations are scored separately, since calling
either one is defensible and flagging them as a multiplet is the ideal outcome.
"""
import argparse
import json


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--truth", required=True)
    ap.add_argument("--assignment", required=True)
    ap.add_argument("--min-accuracy", type=float, default=0.98,
                    help="fail below this accuracy on singly-infected cells")
    ap.add_argument("--scan-json",
                    help="a scan report, for the structural gate below")
    ap.add_argument("--construct", default="sCORE")
    ap.add_argument("--min-cb-recovery", type=float,
                    help="fail if fewer than this fraction of clone-barcode reads "
                         "also yield a cell barcode. Guards the strand handling: "
                         "reading the 10x end in the clone barcode's orientation "
                         "sends this to ~0 while accuracy stays high, because the "
                         "few cells that survive are still called correctly.")
    args = ap.parse_args()

    truth = json.load(open(args.truth))["cells"]
    rows = {}
    with open(args.assignment) as fh:
        fh.readline()
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows[f[0]] = {"clone": f[1], "call": f[2]}

    single = [cb for cb, v in truth.items() if len(v) == 1]
    double = [cb for cb, v in truth.items() if len(v) > 1]

    def score(cells):
        n_called = n_right = n_wrong = n_multi = n_missing = 0
        for cb in cells:
            r = rows.get(cb)
            if r is None:
                n_missing += 1
                continue
            if r["call"] == "multiplet":
                n_multi += 1
            elif r["call"] == "assigned":
                n_called += 1
                if r["clone"] in truth[cb]:
                    n_right += 1
                else:
                    n_wrong += 1
        return n_called, n_right, n_wrong, n_multi, n_missing

    print(f"simulated cells                {len(truth):,} "
          f"({len(single):,} single, {len(double):,} double)")
    ok = True
    for label, cells in (("single-integration", single), ("double-integration", double)):
        c, r, w, m, miss = score(cells)
        acc = r / c if c else float("nan")
        print(f"\n{label}  (n={len(cells):,})")
        print(f"  assigned                   {c:,}")
        print(f"    correct                  {r:,}")
        print(f"    WRONG                    {w:,}")
        print(f"  flagged multiplet          {m:,}")
        print(f"  no signal / not called     {miss + len(cells) - c - m:,}")
        print(f"  accuracy among assigned    {acc:.4f}")
        if label.startswith("single") and (acc != acc or acc < args.min_accuracy):
            ok = False

    reasons = [] if ok else [f"accuracy below {args.min_accuracy}"]

    if args.scan_json and args.min_cb_recovery is not None:
        import json as _json
        rep = _json.load(open(args.scan_json))
        st = rep["constructs"][args.construct]
        bc, cbn = st["clone_barcode_reads"], st["with_cell_barcode"]
        frac = cbn / max(bc, 1)
        print(f"\nstructural gate")
        print(f"  clone-barcode reads            {bc:,}")
        print(f"  ...also yielding a cell barcode {cbn:,}  ({frac:.3f})")
        print(f"  floor                          {args.min_cb_recovery}")
        if frac < args.min_cb_recovery:
            ok = False
            reasons.append(f"cell-barcode recovery {frac:.3f} below {args.min_cb_recovery}")

    print("\n" + ("PASS" if ok else "FAIL (" + "; ".join(reasons) + ")"))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
