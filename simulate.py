#!/usr/bin/env python3
"""Generate a synthetic dial-out FASTQ pair with known ground truth.

Used to validate the pipeline end to end before real data exists, and to re-check
it after any change to the extraction or assignment logic. The simulated library
carries the things that actually break these pipelines: sequencing errors in the
anchors, the barcode and the cell barcode; PCR duplicates sharing a UMI; ambient
barcode contamination between cells; off-target reads with no anchor at all; and
a minority of cells with two integrations.

    python3 simulate.py --construct sCORE --out sim/ --cells 2000 --clones 60

To check a construct of your own before you sequence anything, point it at your own
definitions file. The context around the barcode is then random filler either side of
your anchors, so the anchors, the barcode window and the 3' check are all exercised:

    python3 simulate.py --constructs my.json --construct myTag --out sim/
"""
import argparse
import gzip
import json
import os
import random

from scorer.cli import HERE, load_constructs, rc

BASES = "ACGT"
TENX_R1_TAIL = "T" * 30


def load_vectors():
    """The bundled construct flanks: dial-out primer to barcode, the barcode as Ns, 220 nt on.

    Only the stretch a read actually covers is shipped, not the whole plasmid; it is all
    read_template and ont_vector_mid ever take.
    """
    seqs, name = {}, None
    with open(os.path.join(HERE, "refs", "flanks.fa")) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].strip()
                seqs[name] = []
            else:
                seqs[name].append(line.strip().upper())
    return {k: "".join(v) for k, v in seqs.items()}


def synthetic_context(cfg, rng, pad=11, tail_len=200):
    """Context built from the construct's own anchors, for a vector we do not have.

    Real vector sequence is preferred wherever it exists, because then the spacing
    between the primer and the anchors is real rather than an assumption shared by the
    simulator and the parser. Your own construct has no flank in refs/flanks.fa, so
    the filler either side is random and only the anchors and the barcode are yours.

    That is enough for the thing this is for: checking a construct definition before a
    sequencing run. Anchor matching, the barcode window and the 3' check all run against
    your real anchors, so a wrong `barcode_len`, a reversed anchor or an anchor that is
    too short to be specific will show up here rather than on your data.
    """
    up = cfg["up_anchor"]
    dn = cfg.get("down_anchor") or ""
    head = rand_seq(pad, rng) + up
    tail = dn + rand_seq(max(0, tail_len - len(dn)), rng)
    return head, tail


def read_template(cfg, rng):
    """Real vector context around the barcode, as R2 actually sees it.

    R2 starts at the gene-specific dial-out primer and reads downstream, so the
    template is the vector from that primer onward with the barcode blanked out.
    Falls back to synthetic_context for a construct whose vector is not bundled.
    """
    up, gs = cfg["up_anchor"], cfg.get("dialout_gs_primer")
    if gs:
        for _, s in load_vectors().items():
            i, j = s.find(gs), s.find(up)
            if i < 0 or j < 0 or j < i:
                continue
            bc_start = j + len(up)
            return (s[i:bc_start],
                    s[bc_start + cfg["barcode_len"]:bc_start + cfg["barcode_len"] + 200])
    return synthetic_context(cfg, rng)


def mutate(seq, rate, rng, indel_share=0.0):
    """Substitutions, plus optional indels.

    `indel_share` is the fraction of errors that are insertions or deletions
    rather than substitutions. Illumina is effectively 0; Nanopore is roughly
    half, which is why a parser that assumes a fixed barcode offset survives one
    platform and not the other.
    """
    if rate <= 0:
        return seq
    out = []
    for c in seq:
        if rng.random() < rate:
            if indel_share and rng.random() < indel_share:
                if rng.random() < 0.5:
                    out.append(rng.choice(BASES) + c)   # insertion
                # else: deletion, emit nothing
            else:
                out.append(rng.choice([b for b in BASES if b != c]))
        else:
            out.append(c)
    return "".join(out)


def rand_seq(n, rng):
    return "".join(rng.choice(BASES) for _ in range(n))


def ont_error(seq, rng, rate=0.045, indel_share=0.55, homopolymer_boost=2.5,
              min_run=4):
    """Nanopore-like error, with deletions boosted inside homopolymer runs.

    The boost is not decoration. The cell-barcode logic delimits its window with
    a run of >=10 A or T, so a simulator that never shortens a homopolymer never
    stresses that delimiter and stays blind to the most characteristic ONT
    failure mode.
    """
    out = []
    run = 1
    for i, c in enumerate(seq):
        run = run + 1 if i and seq[i - 1] == c else 1
        r = rate * (homopolymer_boost if run >= min_run else 1.0)
        if rng.random() < r:
            if rng.random() < indel_share:
                if rng.random() < 0.45:
                    out.append(rng.choice(BASES) + c)
                # else: deletion
            else:
                out.append(rng.choice([b for b in BASES if b != c]))
        else:
            out.append(c)
    return "".join(out)


READ1 = "TCTTTCCCTACACGACGCTCTTCCGATCT"
P5 = "AATGATACGGCGACCACCGAGATCTACAC"
READ2 = "GTGACTGGAGTTCAGACGTGTGCTCTTCCGAT"


def ont_molecule(head, mid, bc, cb, umi, rng, polya_lo=20, polya_hi=31):
    """One full dial-out molecule as it exists on the sense strand.

        [Read2] head · CLONE BC · mid · polyA · UMIrc · CBrc · Read1rc · P5rc

    The 10x end is reverse-complemented relative to the clone barcode -- the two
    ends of the molecule face opposite ways. Emitting it correctly is the whole
    point of the ONT test arm: a parser that looks for Read1 in the clone
    barcode's orientation finds nothing and scores zero.
    """
    polya = "A" * rng.randint(polya_lo, polya_hi)
    return (READ2 + head + bc + mid + polya
            + rc(cb + umi) + rc(READ1) + rc(P5))


def ont_vector_mid(cfg, rng, length=218):
    """Vector between the clone barcode and the transcript polyA site.

    Falls back to the construct's own 3' anchor plus random filler when the vector is
    not bundled. The 3' anchor has to be there: the long-read parser reads the barcode
    as the span between the two anchors, so a construct without one cannot be simulated
    for this platform any more than it could be extracted.
    """
    up = cfg["up_anchor"]
    for _, s in load_vectors().items():
        j = s.find(up)
        if j < 0:
            continue
        start = j + len(up) + cfg["barcode_len"]
        return s[start:start + length]
    dn = cfg.get("down_anchor")
    if not dn:
        raise SystemExit(
            "--platform ont needs a down_anchor: the long-read parser reads the clone "
            "barcode as the span between the two anchors.")
    return dn + rand_seq(max(0, length - len(dn)), rng)


def _write_truth(args, truth, clones, label, cells):
    with open(os.path.join(args.out, "truth.json"), "w") as fh:
        json.dump({"construct": args.construct,
                   "platform": args.platform,
                   "cells": {cb: [label[b] for b in bs] for cb, bs in truth.items()},
                   "clones": [label[c] for c in clones]}, fh, indent=2)
    with open(os.path.join(args.out, "barcodes.tsv"), "w") as fh:
        for cb in cells:
            fh.write(cb + "-1\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--construct", default="sCORE")
    ap.add_argument("--constructs",
                    help="a constructs.json of your own; --construct names an entry in it. "
                         "Use this to test a construct definition before sequencing.")
    ap.add_argument("--out", required=True, help="output directory")
    ap.add_argument("--cells", type=int, default=2000)
    ap.add_argument("--clones", type=int, default=60,
                    help="ignored for a whitelisted construct")
    ap.add_argument("--umis-per-cell", type=int, default=12)
    ap.add_argument("--reads-per-umi", type=int, default=3)
    ap.add_argument("--error-rate", type=float, default=0.002)
    ap.add_argument("--ambient", type=float, default=0.03,
                    help="fraction of reads carrying another cell's clone barcode")
    ap.add_argument("--offtarget", type=float, default=0.15,
                    help="fraction of reads with no anchor at all")
    ap.add_argument("--doublet", type=float, default=0.05,
                    help="fraction of cells carrying two clone barcodes")
    ap.add_argument("--r2-len", type=int, default=90)
    ap.add_argument("--platform", choices=("illumina", "ont"), default="illumina")
    ap.add_argument("--indel-share", type=float, default=0.5,
                    help="ONT only: fraction of errors that are indels (default 0.5)")
    ap.add_argument("--rev-frac", type=float, default=0.5,
                    help="ONT only: fraction of reads emitted reverse-complemented")
    ap.add_argument("--truncate-frac", type=float, default=0.31,
                    help="ONT only: fraction of reads cut before the 10x end, "
                         "matching the ~69%% that carry a usable cell barcode")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    rng = random.Random(args.seed)
    if args.constructs:
        with open(args.constructs, encoding="utf-8") as fh:
            known = json.load(fh)
        if not isinstance(known, dict) or not known:
            raise SystemExit(f"{args.constructs}: expected a JSON object of "
                             '{"name": {...}}, one entry per construct')
    else:
        known = load_constructs()
    if args.construct not in known:
        raise SystemExit(f"No construct {args.construct!r} in "
                         f"{args.constructs or 'the bundled constructs.json'} "
                         f"(it has: {', '.join(known)})")
    cfg = known[args.construct]
    for field in ("barcode_len", "up_anchor"):
        if not cfg.get(field):
            raise SystemExit(f"construct {args.construct!r} has no {field!r}, which is required")
    bad = set(cfg["up_anchor"] + (cfg.get("down_anchor") or "")) - set(BASES)
    if bad:
        raise SystemExit(f"anchors must be uppercase ACGT; found {''.join(sorted(bad))!r}. "
                         "Lowercase or IUPAC codes match nothing.")
    if cfg.get("whitelist"):
        lengths = {len(v) for v in cfg["whitelist"].values()}
        if any(n < cfg["barcode_len"] for n in lengths):
            raise SystemExit("whitelist entries are shorter than barcode_len")
    os.makedirs(args.out, exist_ok=True)

    if cfg.get("whitelist"):
        clones = list(cfg["whitelist"].values())
        # the pipeline reports whitelist IDs, so the truth table must use them too
        label = {v: k for k, v in cfg["whitelist"].items()}
    else:
        clones = list({rand_seq(cfg["barcode_len"], rng) for _ in range(args.clones * 2)})[:args.clones]
        label = {c: c for c in clones}

    cells = list({rand_seq(16, rng) for _ in range(int(args.cells * 1.1))})[:args.cells]
    truth = {}
    for cb in cells:
        primary = rng.choice(clones)
        if rng.random() < args.doublet:
            other = rng.choice([c for c in clones if c != primary])
            truth[cb] = [primary, other]
        else:
            truth[cb] = [primary]

    head, tail = read_template(cfg, rng)
    bundled = bool(cfg.get("dialout_gs_primer")) and not args.constructs
    print(f"R2 template: {len(head)} nt to the barcode, then the barcode, then {len(tail)} nt "
          + ("of vector" if bundled else "of random filler after your 3' anchor"))
    if not bundled:
        print("  context is synthetic: only your anchors and barcode are real, the rest is "
              "random. That still tests the anchors, the barcode window and the 3' check.")

    def build_r2(bc):
        return (head + bc + tail)[:args.r2_len].ljust(args.r2_len, "A")

    if args.platform == "ont":
        mid = ont_vector_mid(cfg, rng)
        outp = os.path.join(args.out, "sim_ont.fastq.gz")
        n = 0
        with gzip.open(outp, "wt") as fh:
            for cb in cells:
                for _ in range(args.umis_per_cell):
                    umi = rand_seq(12, rng)
                    src = truth[cb]
                    bc = src[0] if len(src) == 1 or rng.random() < 0.75 else src[1]
                    if rng.random() < args.ambient:
                        bc = rng.choice(clones)
                    for _ in range(rng.randint(1, args.reads_per_umi)):
                        n += 1
                        if rng.random() < args.offtarget:
                            mol = rand_seq(rng.randint(200, 700), rng)
                        else:
                            mol = ont_molecule(head, mid, bc, cb, umi, rng)
                            if rng.random() < args.truncate_frac:
                                # the molecule stops before reaching the 10x end,
                                # which is why ~31% of real reads lack a cell barcode
                                keep = rng.randint(len(head) + len(bc) + 40,
                                                   max(len(head) + len(bc) + 41,
                                                       len(mol) - 60))
                                mol = mol[:keep]
                            mol = ont_error(mol, rng, rate=args.error_rate,
                                            indel_share=args.indel_share)
                        if rng.random() < args.rev_frac:
                            mol = rc(mol)
                        fh.write(f"@sim{n}\n{mol}\n+\n{'I' * len(mol)}\n")
        _write_truth(args, truth, clones, label, cells)
        print(f"wrote {n:,} ONT reads for {len(cells):,} cells and {len(clones)} clones")
        print(f"  {outp}")
        return

    r1p = os.path.join(args.out, "sim_S1_L001_R1_001.fastq.gz")
    r2p = os.path.join(args.out, "sim_S1_L001_R2_001.fastq.gz")
    n = 0
    with gzip.open(r1p, "wt") as f1, gzip.open(r2p, "wt") as f2:
        for cb in cells:
            for _ in range(args.umis_per_cell):
                umi = rand_seq(12, rng)
                src = truth[cb]
                bc = src[0] if len(src) == 1 or rng.random() < 0.75 else src[1]
                if rng.random() < args.ambient:
                    bc = rng.choice(clones)
                for _ in range(rng.randint(1, args.reads_per_umi)):
                    n += 1
                    s1 = mutate(cb + umi, args.error_rate, rng) + TENX_R1_TAIL
                    if rng.random() < args.offtarget:
                        s2 = rand_seq(args.r2_len, rng)
                    else:
                        s2 = mutate(build_r2(bc), args.error_rate, rng)
                        if rng.random() < 0.02:
                            s2 = rc(s2)
                    q1, q2 = "I" * len(s1), "I" * len(s2)
                    f1.write(f"@sim{n}\n{s1}\n+\n{q1}\n")
                    f2.write(f"@sim{n}\n{s2}\n+\n{q2}\n")

    _write_truth(args, truth, clones, label, cells)

    print(f"wrote {n:,} read pairs for {len(cells):,} cells and {len(clones)} clones")
    print(f"  {r1p}\n  {r2p}\n  {os.path.join(args.out, 'truth.json')}")


if __name__ == "__main__":
    main()
