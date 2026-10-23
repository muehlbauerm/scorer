"""Nanopore support for scorer.

An ONT dial-out read carries the whole amplicon in one strand, in either
orientation, with indel-heavy errors:

    P5 - TruSeq Read1 - CB(16) - UMI(12) - polyT ... [3' end of transcript] ...
         ... CLONE BARCODE ... - TruSeq Read2 - i7 - P7

so both halves of the answer come from a single read rather than from a mate pair.
Three things differ from the Illumina path and drive the design here:

1. Errors include indels, so anchors are matched with edit distance rather than
   substitutions only, and the clone barcode is read as the span *between* two
   anchors instead of a fixed-width window after one.
2. A full fuzzy search over multi-kilobase reads is far too slow, so every anchor
   is tiled into short exact seeds and the expensive alignment runs only in a
   window around a seed hit.
3. The cell barcode cannot be located by offset. It is the span from the Read1
   anchor to the polyT, which is ~28 nt when the read is clean and drifts with
   indels; the polyT is what makes the segment self-delimiting.
"""
import collections
import itertools
import regex

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
POLYT = regex.compile(r"T{10,}")
POLYA = regex.compile(r"A{10,}")


def rc(s):
    return s.translate(COMP)[::-1]


class SeededFinder:
    """Locate a constant sequence allowing substitutions and indels.

    Seeding is what makes this usable: an exact k-mer lookup rules out almost
    every read in constant time, and only a read carrying a seed pays for the
    fuzzy alignment, which is then confined to a window around the seed.
    """

    def __init__(self, seq, max_err=None, k=10, step=3):
        self.seq = seq
        self.max_err = max_err if max_err is not None else max(1, len(seq) // 6)
        self.pat = regex.compile(f"(?:{seq}){{e<={self.max_err}}}", regex.BESTMATCH)
        k = min(k, len(seq))
        self.seeds = [(i, seq[i:i + k]) for i in range(0, len(seq) - k + 1, step)]
        self.pad = len(seq) + self.max_err + 6

    def find(self, read, start=0):
        for off, sd in self.seeds:
            j = read.find(sd, start)
            if j < 0:
                continue
            lo = max(start, j - off - 6)
            hi = min(len(read), j - off + self.pad)
            m = self.pat.search(read, lo, hi)
            if m:
                return m.start(), m.end()
        return None


def bounded_edit(a, b, k):
    """Levenshtein distance, giving up once it provably exceeds k."""
    la, lb = len(a), len(b)
    if abs(la - lb) > k:
        return k + 1
    prev = list(range(lb + 1))
    for i in range(1, la + 1):
        cur = [i] + [0] * lb
        lo, hi = max(1, i - k), min(lb, i + k)
        if lo > 1:
            cur[lo - 1] = k + 1
        best = k + 1
        for j in range(lo, hi + 1):
            cost = 0 if a[i - 1] == b[j - 1] else 1
            cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + cost)
            best = min(best, cur[j])
        for j in range(hi + 1, lb + 1):
            cur[j] = k + 1
        if best > k:
            return k + 1
        prev = cur
    return prev[lb]


class OntParser:
    """Pull the clone barcode, cell barcode and UMI out of one ONT read."""

    # The 10x gel-bead oligo carries only the PARTIAL TruSeq Read 1 -- 22 nt,
    # ending at the base the cell barcode abuts. The full 29 nt version exists
    # only once a dial-out or library-prep primer has added it, so anchoring on
    # 29 nt silently rejects every unenriched cDNA read: on the barcode27/28 cDNA
    # libraries it found the cell barcode in 0% of clone-barcode reads, against
    # 59-73% with this 22-mer. It is a prefix of the 29-mer, so dial-out reads
    # match it just as well.
    READ1 = "CTACACGACGCTCTTCCGATCT"

    def __init__(self, cfg, cb_len=16, umi_len=12,
                 anchor_err=None, bc_slack=2, seg_lo=None, seg_hi=None):
        self.bc_len = cfg["barcode_len"]
        self.bc_slack = bc_slack
        self._bc_end = 0
        self.up = SeededFinder(cfg["up_anchor"], anchor_err)
        self.down = SeededFinder(cfg["down_anchor"], anchor_err, k=8, step=2)
        self.read1 = SeededFinder(self.READ1, anchor_err)
        self.read1rc = SeededFinder(rc(self.READ1), anchor_err)
        self.cb_len, self.umi_len = cb_len, umi_len
        exp = cb_len + umi_len
        # how far past the Read1 anchor the polyT may start; indels move it
        self.seg_lo = seg_lo if seg_lo is not None else exp - 8
        self.seg_hi = seg_hi if seg_hi is not None else exp + 8
        wl = cfg.get("whitelist")
        self.whitelist = dict(wl) if wl else None
        self.wl_by_seq = {v: k for k, v in self.whitelist.items()} if self.whitelist else None

    # -- clone barcode ----------------------------------------------------
    def clone_barcode(self, strand):
        """The span between the two anchors, so an indel shortens it rather
        than silently shifting a fixed window onto neighbouring vector."""
        u = self.up.find(strand)
        if u is None:
            return None, "no_up_anchor"
        window = strand[u[1]:u[1] + self.bc_len + 30]
        d = self.down.find(window)
        if d is None:
            return None, "no_down_anchor"
        bc = window[:d[0]]
        if not (self.bc_len - self.bc_slack <= len(bc) <= self.bc_len + self.bc_slack):
            return None, "bad_barcode_span"
        if "N" in bc:
            return None, "n_in_barcode"
        self._bc_end = u[1] + d[1]
        return bc, "ok"

    # -- cell barcode + UMI ------------------------------------------------
    def cell_barcode(self, strand, from_pos=0):
        """Read the 10x end off the strand the clone barcode was found on.

        The two ends of the molecule face opposite ways. On the strand where the
        clone-barcode anchors read forward, the 10x end is reverse-complemented:

            ... transcript - polyA - UMIrc(12) - CBrc(16) - Read1rc ...

        so Read1 itself never reads forward there. Anchor on Read1's reverse
        complement and take the block in front of it, trimmed at the polyA;
        reverse-complementing that block yields CB followed by UMI.
        """
        m = self.read1rc.find(strand, from_pos)
        if m is not None:
            lo = max(from_pos, m[0] - self.seg_hi - 20)
            block = strand[lo:m[0]]
            pa = None
            for pa in POLYA.finditer(block):
                pass                      # keep the last polyA before Read1rc
            if pa is not None:
                block = block[pa.end():]
            if not (self.seg_lo <= len(block) <= self.seg_hi):
                return None, None, "bad_segment_len"
            flip = rc(block)
            cb, umi = flip[:self.cb_len], flip[self.cb_len:]
            if not cb or not umi:
                return None, None, "empty_cb_or_umi"
            return cb, umi, "ok"

        # Fallback: a molecule oriented the other way, with Read1 reading forward
        # and the cell barcode delimited by the polyT that follows it.
        m = self.read1.find(strand)
        if m is None:
            return None, None, "no_read1"
        seg = strand[m[1]:m[1] + self.seg_hi + 25]
        pt = POLYT.search(seg)
        if pt is None:
            return None, None, "no_polyt"
        if not (self.seg_lo <= pt.start() <= self.seg_hi):
            return None, None, "bad_segment_len"
        block = seg[:pt.start()]
        cut = round(len(block) * self.cb_len / (self.cb_len + self.umi_len))
        cb, umi = block[:cut], block[cut:]
        if not cb or not umi:
            return None, None, "empty_cb_or_umi"
        return cb, umi, "ok"

    # how far through the clone-barcode search each failure got, so a read that
    # fails on both strands is reported by its most advanced attempt rather than
    # by whichever strand happened to be tried last
    _FAIL_RANK = {"no_up_anchor": 0, "no_down_anchor": 1,
                  "bad_barcode_span": 2, "n_in_barcode": 3}

    def parse(self, read):
        """Try both orientations; return the first that yields a clone barcode."""
        worst = None
        for orient, strand in (("fwd", read), ("rev", rc(read))):
            bc, why = self.clone_barcode(strand)
            if bc is None:
                if worst is None or (self._FAIL_RANK.get(why, 0)
                                     > self._FAIL_RANK.get(worst, 0)):
                    worst = why
                continue
            cb, umi, why2 = self.cell_barcode(strand, from_pos=self._bc_end)
            return {"clone_bc": bc, "cell_bc": cb, "umi": umi,
                    "orient": orient, "cb_status": why2}
        return {"clone_bc": None, "cell_bc": None, "umi": None,
                "orient": None, "cb_status": worst}

    def resolve_clone(self, bc):
        """Map an observed clone barcode onto the whitelist, if there is one."""
        if self.whitelist is None:
            return bc, "denovo"
        hit = self.wl_by_seq.get(bc)
        if hit:
            return hit, "exact"
        k = max(2, round(len(bc) * 0.12))
        near = [(key, bounded_edit(bc, v[:len(bc) + k], k)) for key, v in self.whitelist.items()]
        near = [(key, d) for key, d in near if d <= k]
        if len(near) == 1:
            return near[0][0], "fuzzy"
        if len(near) > 1:
            near.sort(key=lambda x: x[1])
            if near[0][1] < near[1][1]:
                return near[0][0], "fuzzy"
        return None, "unmatched"


_CODE = bytes(1 if c in b"Cc" else 2 if c in b"Gg" else 3 if c in b"Tt" else 0
              for c in range(256))


# Cell-barcode correction uses an exact PARTITION (pigeonhole) filter.
#
# It replaced a positioned k-mer vote index with a cap of 40 candidates. That design was not
# exact: k was pinned at 5 by its own sensitivity bound, and the cap discarded true parents
# once the reference set grew, because a two-substitution neighbour scores the minimum number
# of votes and loses the tie-break against thousands of coincidental ones. Measured against a
# brute-force oracle at 200,000 seeds, it recovered 76.4% of two-substitution neighbours,
# 51.5% of two-deletion neighbours and 77.2% of substitution-plus-deletion. On indel-heavy
# Nanopore data that is a lost cell every second two-deletion read, and it also produced
# confidently wrong corrections, which merge two real cells.
#
# The filter below cannot miss: cut each seed into max_dist + r segments, and any alignment
# within max_dist damages at most max_dist of them, so at least r survive as exact substrings.
# There is no vote, no min_shared and no candidate cap, so there is nothing to tune away.
# Same conditions, same oracle: 93.9%, 93.2% and 90.5%.
#
# It is NOT scale-free: candidates grow linearly in the reference size, because a fixed-length
# key over four letters collides with a fixed fraction of it. That is a property of the data,
# not of the index. The number of genuine neighbours within two edits also grows linearly, so
# no exact method can be bounded; this one simply carries a far smaller constant.


def _prefix(codes):
    """pref[i] = 2-bit packing of codes[:i]; any window then packs in 2 ops."""
    pref = [0] * (len(codes) + 1)
    v = 0
    for i, c in enumerate(codes):
        v = (v << 2) | c
        pref[i + 1] = v
    return pref


class BarcodeCorrector:
    def __init__(self, counts, min_count=3, max_dist=2, redundancy=None,
                 kmer=None, min_shared=None, pos_slack=None):
        # Segments are length/(max_dist + r), so a larger max_dist makes them shorter and the
        # key of an r-subset less selective. At max_dist=3 a 16 nt barcode splits into 5
        # segments of about 3 nt, and the 6 nt pair keys collide badly: 552 candidates per
        # query at 50,000 seeds, 10.3 ms, against 0.40 ms at max_dist=2. Raising r restores
        # key length at the cost of more index entries per seed. Measured at max_dist=3 and
        # 50,000 seeds: r=2 gives 552 candidates and 10.3 ms, r=3 gives 298 and 6.1 ms, r=4
        # gives 270 and 6.3 ms. Every r is exact, so this trades memory for speed only.
        if redundancy is None:
            redundancy = 2 if max_dist <= 2 else 3
        self.max_dist = max_dist
        self.redundancy = redundancy
        self.nseg = max_dist + redundancy
        self.candidates_examined = self.comparisons = self.queries = 0
        self.postings_touched = self.lookups = self.max_candidates = 0
        self.seeds = [b for b, c in sorted(counts.items(),
                                           key=lambda kv: (-kv[1], kv[0]))
                      if c >= min_count]
        self.seed_set = set(self.seeds)
        self._plans, self._index, self._probes, self._cache = {}, {}, {}, {}
        for i, b in enumerate(self.seeds):
            L = len(b)
            plan = self._plans.get(L)
            if plan is None:
                plan = self._plans[L] = self._make_plan(L)
                self._index[L] = {}
            cuts, lens, combos, nc = plan
            idx = self._index[L]
            pref = _prefix(b.encode().translate(_CODE))
            for slot, combo in enumerate(combos):
                key = 0
                for si in combo:
                    c0, ln = cuts[si], lens[si]
                    key = (key << (2 * ln)) | (pref[c0 + ln] - (pref[c0] << (2 * ln)))
                key = key * nc + slot
                post = idx.get(key)
                if post is None:
                    idx[key] = i                 # bare int while the key is unique
                elif type(post) is int:
                    idx[key] = [post, i]         # promote on the second hit
                else:
                    post.append(i)

    def _make_plan(self, length):
        # A barcode shorter than nseg yields zero-length segments, whose key is
        # the constant 0 and therefore matches every seed of that length. That
        # costs selectivity but NOT recall -- the filter stays exact -- so a
        # degenerate length degrades to a linear scan instead of silently
        # dropping neighbours.
        q, extra = divmod(length, self.nseg)
        lens = [q + 1] * extra + [q] * (self.nseg - extra)
        cuts, c = [], 0
        for L in lens:
            cuts.append(c)
            c += L
        combos = list(itertools.combinations(range(self.nseg), self.redundancy))
        return cuts, lens, combos, len(combos)

    def _probe_set(self, L, delta):
        """Every (slot, [(cut, len)...]) the query must look up, slack included."""
        hit = self._probes.get((L, delta))
        if hit is not None:
            return hit
        cuts, lens, combos, _ = self._plans[L]
        m = (self.max_dist - abs(delta)) // 2
        shifts = range(min(0, delta) - m, max(0, delta) + m + 1)
        La, probes = L + delta, []
        for slot, combo in enumerate(combos):
            for sv in itertools.product(shifts, repeat=len(combo)):
                parts, ok = [], True
                for si, s in zip(combo, sv):
                    c0, ln = cuts[si] + s, lens[si]
                    if c0 < 0 or c0 + ln > La:
                        ok = False
                        break
                    parts.append((c0, ln))
                if ok:
                    probes.append((slot, tuple(parts)))
        self._probes[(L, delta)] = probes
        return probes

    def candidates(self, bc):
        """Exhaustive candidate set: every seed within max_dist is in here."""
        La, d = len(bc), self.max_dist
        pref = _prefix(bc.encode().translate(_CODE))
        cands, touched, lookups = set(), 0, 0
        for L, idx in self._index.items():
            if abs(La - L) > d:
                continue
            nc = self._plans[L][3]
            get = idx.get
            for slot, parts in self._probe_set(L, La - L):
                key = 0
                for c0, ln in parts:
                    key = (key << (2 * ln)) | (pref[c0 + ln] - (pref[c0] << (2 * ln)))
                post = get(key * nc + slot)
                lookups += 1
                if post is None:
                    continue
                if type(post) is int:
                    touched += 1
                    cands.add(post)
                else:
                    touched += len(post)
                    cands.update(post)
        return cands, touched, lookups

    def correct(self, bc):
        if bc in self.seed_set:
            return bc
        hit = self._cache.get(bc)
        if hit is not None or bc in self._cache:
            return hit
        d, seeds = self.max_dist, self.seeds
        cands, touched, lookups = self.candidates(bc)
        self.queries += 1
        self.postings_touched += touched
        self.lookups += lookups
        self.candidates_examined += len(cands)
        self.max_candidates = max(self.max_candidates, len(cands))
        best_d, winners = d + 1, ()
        for i in cands:
            self.comparisons += 1
            dd = bounded_edit(bc, seeds[i], d)
            if dd < best_d:
                best_d, winners = dd, (i,)
            elif dd == best_d:
                winners += (i,)
        # unique nearest, else refuse. Order-independent, because the whole
        # candidate set is seen -- a vote-ranked scan truncated at 40 can call a
        # tie a winner simply by never reaching the seed that ties it.
        out = seeds[winners[0]] if best_d <= d and len(winners) == 1 else None
        self._cache[bc] = out
        return out


def _deletion_variants(s, k):
    """Every string obtained by deleting up to `k` characters from `s`.

    Two strings within Levenshtein distance k always share at least one
    k-deletion variant, so indexing on these is an EXACT candidate filter --
    unlike a k-mer vote, which can miss a true neighbour whenever the shared
    k-mer count happens to lose a popularity contest.
    """
    out, cur = {s}, {s}
    for _ in range(k):
        nxt = set()
        for t in cur:
            for i in range(len(t)):
                nxt.add(t[:i] + t[i + 1:])
        out |= nxt
        cur = nxt
    return out


def directional_merge(counts, max_dist=2, ratio=5.0, kmer=None, max_check=None,
                      max_passes=10):
    """Fold a rare barcode into a much more abundant near neighbour.

    BarcodeCorrector alone is not enough for degenerate clone barcodes: an error
    variant of a very abundant clone can itself clear any read threshold and so
    become its own seed, surviving as a phantom clone. The abundance ratio is what
    separates "sequencing error off a big clone" from "a genuinely distinct clone
    that happens to look similar", which for a random N9 does occur by chance.

    Candidates come from a deletion-neighbourhood index, which is exact for
    Levenshtein <= max_dist. An earlier version indexed on 4-mers and examined
    only the 60 best-voted candidates; for a 9 nt barcode a mid-sequence
    substitution leaves only two shared 4-mers, so the true parent was regularly
    outranked by unrelated barcodes and dropped. That failure scaled with library
    complexity -- it folded ~91% of the eligible barcodes in a 3k-barcode library
    but only ~50% in a 22k-barcode one -- which made the amount of error
    collapsing depend on sequencing depth.

    Merging also runs to a fixed point. Absorbing a child raises its parent's
    count, which can bring further children over the `ratio` bar; one pass left
    those behind. `kmer` and `max_check` are accepted and ignored, for callers
    written against the old signature.
    """
    if not counts:
        return {}
    root = {b: b for b in counts}
    cur = dict(counts)
    for _ in range(max_passes):
        order = sorted(cur, key=lambda b: (-cur[b], b))
        rank = {b: i for i, b in enumerate(order)}
        index = collections.defaultdict(list)
        for b in order:
            for v in _deletion_variants(b, max_dist):
                index[v].append(b)

        mapping, changed = {}, False
        for b in order:
            best, best_n = None, 0
            seen = set()
            for v in _deletion_variants(b, max_dist):
                for cand in index.get(v, ()):
                    if cand in seen or cand == b or rank[cand] >= rank[b]:
                        continue
                    seen.add(cand)
                    if cur[cand] < cur[b] * ratio:
                        continue
                    if cur[cand] > best_n and bounded_edit(b, cand, max_dist) <= max_dist:
                        best, best_n = cand, cur[cand]
            mapping[b] = best if best else b
            changed = changed or best is not None

        for b in order:                   # follow chains to their root
            seen, c = {b}, mapping[b]
            while mapping.get(c, c) != c and c not in seen:
                seen.add(c)
                c = mapping[c]
            mapping[b] = c

        if not changed:
            break
        for b in root:
            root[b] = mapping.get(root[b], root[b])
        nxt = collections.Counter()
        for b, n in cur.items():
            nxt[mapping[b]] += n
        cur = dict(nxt)
    return root


class CloneInformedCorrector:
    """Second-chance cell-barcode correction, restricted to cells already seen
    carrying the same clone barcode.

    A cell barcode that no exact whitelist hit and no edit-distance search could
    rescue is retried against a much smaller candidate set -- the corrected cell
    barcodes already observed with this clone -- at a relaxed distance. The
    smaller set is what makes the relaxed distance affordable in precision terms;
    a unique hit is still required, so ties are refused rather than guessed.

    This is a prior on clone abundance, and clone abundance is heavily skewed, so
    it can distort the very composition it is being used to measure. Which way is
    not knowable in advance: a bigger clone offers more candidates, which makes
    *a* hit more likely but a *unique* hit less likely. That is precisely why the
    caller must report composition before and after rather than assume.
    """

    def __init__(self, max_dist=3, min_count=1, kmer=None, min_shared=None):
        # kmer and min_shared parameterised the k-mer vote index and are read by nothing now.
        # They are still accepted so existing callers keep working, and still stored so the QC
        # JSON reports what it was asked for rather than silently dropping it.
        self.max_dist, self.min_count = max_dist, min_count
        self.kmer, self.min_shared = kmer, min_shared
        self._clone_cbs = {}
        self._subs = {}
        self.stats = collections.Counter()

    def build(self, clone_cbs):
        """Index clone -> Counter of corrected cell barcodes seen with it.

        Built in full before any correction runs, so the result does not depend
        on the order reads happened to arrive in.
        """
        self._clone_cbs = dict(clone_cbs)
        self._subs.clear()

    def correct(self, cb, clone):
        counts = self._clone_cbs.get(clone)
        if not counts:
            self.stats["no_candidate_clone"] += 1
            return None
        sub = self._subs.get(clone)
        if sub is None:
            # built lazily: only the clones that actually appear among the
            # uncorrectable reads cost anything to index
            sub = BarcodeCorrector(counts, min_count=self.min_count,
                                   max_dist=self.max_dist)
            self._subs[clone] = sub
        hit = sub.correct(cb)
        if hit is None:
            self.stats["ambiguous_or_far"] += 1
        else:
            self.stats["recovered"] += 1
        return hit
