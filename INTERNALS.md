# scorer internals

How the parts that are easy to get wrong actually work, and what they were measured at. None of
this is needed to run the tool; the README is. It is kept because each section records a decision
that cost something to get right, and the number that justified it.

---

## Error correction

- **Cell barcode**: exact match to the whitelist passed with `--cell-whitelist`, else the
  *unique* Hamming-1 neighbour in it. Ambiguous cases are dropped rather than guessed.
  Without a whitelist the barcode is taken as read, uncorrected.
- **UMI**: within one (cell, clone) pair, a UMI 1 substitution from a strictly more
  abundant UMI is treated as an error off it. Counting both would inflate the evidence.
  `--no-collapse-umis` turns this off.
- **Clone barcode, degenerate constructs**: a rare barcode is folded into a Hamming-1
  neighbour that is `--merge-ratio` (default 5x) more abundant. With a random 9-mer one
  sequencing error produces something that looks like a legitimate new clone, and the
  abundance ratio is what separates an error from a real clone. The short-read merge is
  skipped for barcodes longer than 32 nt.
- **Clone barcode, whitelisted constructs**: no merge. Each observed barcode is matched
  against the whitelist: exact, then a unique prefix (so a read that stops inside the
  barcode still resolves), then a unique near match within about 6% of the
  barcode length that was read, in substitutions.
- **Anchors**: up to `--anchor-mismatch` substitutions (default 2), no indels. Allowing
  indels would let a match slide the barcode window by a base. A short anchor matched this
  loosely also hits random sequence and invents clones out of it, which sets a floor on how
  rare a barcode can be and still be found: see [Using your own construct](#using-your-own-construct).

The long-read path tolerates indels throughout. Anchors are found by seeded fuzzy
alignment, the whitelist near match allows about 12% of the barcode length in edits and
takes the strictly closest hit, and the degenerate merge works on edit distance up to
`--clone-max-dist` (default 1), repeating until nothing more folds.

---


## Validation

`simulate.py` writes a synthetic library with known ground truth, built from the bundled
construct flanks in `scorer/refs/flanks.fa`. It carries the things that break these
pipelines: sequencing error in the anchors, the barcode and the cell barcode (with indels
on the long-read arm), PCR duplicates sharing a UMI, ambient barcode contamination between
cells, off-target reads with no anchor at all, and a minority of cells with two
integrations. `validate.py` scores a run against the truth table.

`simulate.py --constructs my.json --construct myTag` builds the library from your own
definition instead. There is no vector for it here, so the sequence either side of the
barcode is random filler around your anchors: the anchors, the barcode window and the 3′
check are real, the vector context is not. The numbers below come from the bundled
constructs and characterise the algorithm, not your construct.

```bash
./test_all.sh
```

That runs nine end-to-end cases, then the scale and ambient-caller invariants
(`test_scale.py`, `test_ambient.py`). `python3 tests/test_suite.py` runs the same
invariants without bash, for CI and Windows, plus a short end-to-end run and the error
paths for truncated and missing input files.

Short-read cases: 1,000 cells, 40 clones, 90 nt R2 unless stated. `assigned` is the share
of cells with any clone signal; `accuracy` is over the single-integration cells that got a
call, which is what the suite gates on.

| scenario | error | ambient | UMIs/cell | assigned | accuracy |
|---|---|---|---|---|---|
| degenerate 9-mer, clean | 0.2% | 3% | 12 | 97.0% | **1.0000** |
| degenerate 9-mer, noisy | 1% | 15% | 6 | 79.7% | **1.0000** |
| degenerate 9-mer, harsh | 2% | 30% | 3 | 36.1% | **0.9915** |
| whitelist of 12, 90 nt R2 | 0.2% | 3% | 12 | 96.5% | **1.0000** |
| whitelist of 12, 150 nt R2 | 0.2% | 3% | 12 | 96.6% | **1.0000** |

Long-read cases: 250 cells, 20 clones, 4 UMIs/cell, 3% ambient.

| scenario | read error | assigned | accuracy |
|---|---|---|---|
| both orientations | 2.5% | 92.2% | **0.9949** |
| both orientations | 4.5% | 96.4% | **1.0000** |
| forward reads only | 3% | 94.4% | **0.9890** |
| reverse reads only | 3% | 93.5% | **0.9944** |

The 4.5%-error case assigns a higher share because fewer cells have any signal at all (139
of 250, against 217 in the 2.5% case). Forward-only and reverse-only are separate cases,
and each one also asserts a floor on the fraction of clone-barcode reads that yield a cell
barcode as well. Reading the 10x end on the same strand as the clone barcode takes that
fraction to zero while accuracy stays high, so accuracy alone would not catch it.

The clean runs recover exactly the right number of clones (40/40 and 12/12). As quality
drops the pipeline withholds calls rather than making wrong ones: the unassigned fraction
rises while precision holds.

The short-read path runs at about **240,000 read pairs/s** on an Apple M-series laptop
(360k simulated pairs with a 90 nt R2 in 1.5 s), so a 100M-read library takes under 10
minutes. Extraction is single-threaded; only the gzip decompression runs in a second
process.

The long-read path is much slower per read, about **12,500 reads/s**, because it does
seeded fuzzy alignment over ~430 nt reads rather than a fixed-offset lookup. A 10.85 GB
run of ~23M reads took **31 minutes**.

`ont-extract` holds one `(clone, cell, umi)` tuple per usable read in RAM between its two
passes, roughly 350 bytes per usable read. On that run it peaked near **4.2 GB** at ~12M
usable reads. It scales linearly with depth, so on a small machine or a much deeper library
the fix is to spill the first pass to a temporary file.

---


### How cell barcode correction is indexed

Correction has to find, for a noisy 16 nt barcode, every reference barcode within a small
edit distance, and it has to do that without comparing the query against the whole
reference set.

**The filter is exact.** Each seed is cut into `max_dist + 2` segments and indexed by every
pair of them at their own cut positions. An alignment within `max_dist` spends at most that
many operations, and each operation damages at most one segment, so at least two segments
survive untouched and appear in the query as exact substrings. Probing every pair of query
segments therefore cannot miss a seed in range. There is no vote, no shared-k-mer minimum
and no candidate cap, so there is no tuning that can lose a neighbour: only a genuine tie
refuses a correction.

The offsets to probe are derived rather than guessed. A surviving segment sits at a shift of
`deletions - insertions` before it, so for `--cb-max-dist 2` the query is probed at shifts
-1, 0 and +1 for a 16 nt read and 0, +1, +2 for an 18 nt one. Two deletions before the
surviving segment need a shift of +2, which a fixed one-position slack cannot reach.

**This replaced a positioned k-mer vote index, which was losing cells.** That design kept
only the 40 best-voted candidates, and a two-substitution neighbour scores the minimum
number of votes, so it was outranked by coincidental ones as the reference set grew.
Measured against a brute-force oracle on random 16-mers:

| at 200,000 seeds | 2 substitutions | 2 deletions | substitution + deletion |
|---|---|---|---|
| positioned k-mer vote, cap 40 | 76.4% | **51.5%** | 77.2% |
| **partition filter** | **93.9%** | **93.2%** | **90.5%** |

The residual misses are genuine ambiguity, where another seed is equally close and the
correction is refused rather than guessed. The old index also made confidently wrong
corrections, which merge two real cells and are worse than a refusal.

**It is not scale-free, and nothing can be.** Candidates grow in proportion to the
reference set, because a fixed-length key over four letters collides with a fixed fraction
of it. The number of genuine neighbours within two edits also grows in proportion, so no
exact method can be bounded. The partition filter simply carries a far smaller constant:
about 110 candidates per query at 200,000 seeds against about 5,100 for the old index.


### Guarding against false-positive barcodes

`ont-extract` reports `clone_entropy_normalised` (the flatness of the clone distribution)
and warns above 0.7. A real clonal population is skewed: a handful of clones take most of
the UMIs. Random sequence slipping past the anchors is uniform, so its normalised entropy
approaches 1.

| library | UMIs | clones | UMI/clone | top clone | entropy |
|---|---|---|---|---|---|
| 30-cycle amplicon | 3,741,941 | 21,725 | 172 | 48.6% | **0.301** |
| 10-cycle amplicon | 320,652 | 2,977 | 108 | 68.8% | **0.215** |
| unenriched cDNA | 5,261 | 292 | 18 | 71.0% | **0.278** |
| *simulated pure noise* | 2,019 | 2,009 | 1 | 0.1% | *1.000* |

If your run's `clone_entropy_normalised` sits near 1 while real clonal structure sits around
0.2-0.3, read the calls as mostly false positives rather than as a flat clone distribution.
Two cross-checks: the cell-barcode whitelist hit rate, which is 85-87% for the three libraries
above, and, if you have a second library off the same material, the clone-abundance correlation
between them, which is 0.72-0.90 (Spearman) among the three above.

An earlier version of this section used a fourth Nanopore library from the same run as its
example of a failed library: high entropy (0.906), a 56% whitelist hit rate and a correlation of
0.17-0.27 with the others. That library is a different sample, not a second preparation of this
cDNA: only 6 of the 7,281 cell barcodes called in this GEM well occur in it, 1.7-fold over chance.
Its low correlation and low hit rate are what an unrelated sample looks like, so it shows nothing
about failure, and the argument built on it, that rare targets set a measured floor on what the
tool can find, is withdrawn. The entropy guard itself stands on the simulated-noise reference.


### Technical replication

Two independent PCRs off the same cDNA test the whole pipeline end to end: extraction,
cell-barcode correction, clone collapsing and calling.

| | cells assigned in both | concordance | chance | ratio |
|---|---|---|---|---|
| `--method dominance` | 630 | 100.0% | **91.6%** | 1.1x |
| `--method ambient` | 1,019 | **98.9%** | **5.0%** | **19.8x** |

Dominance's 100% is not informative:
both libraries assign nearly everything to the same dominant ambient clone, so agreement is
near-certain. The ambient method gives 98.9% against a 5.0% baseline.

Concordance was flat across depth (98.4% / 99.5% / 97.4% at 3-9, 10-29 and 30-99 UMIs per
cell), and every clone called in the smaller library was among the larger library's calls.
Of the 11 discordant cells one pair was `TTTCAAGTT` vs `TTTCAACTT` (a single-nucleotide
variant that collapsing spared because neither is 5x the other), so true discordance is
about 1%.


### Scale invariants

`test_all.sh` runs a few hundred cells. That size checks correctness but cannot catch a cost
or a sensitivity loss that only appears at 10^5 reference barcodes. `test_scale.py`
asserts the properties that degrade with scale:

```bash
python test_scale.py
```

- k stays at or below the sensitivity ceiling for the configured `max_dist`
- edit-distance comparisons per query stay bounded as the reference set grows 40x, and
  candidate growth stays proportional to it rather than worse
- a planted 1-substitution neighbour is still recovered at 200,000 seeds
- equidistant candidates are still refused rather than guessed


### Collapsing clone barcodes

Keep `--clone-max-dist` at **1** for a short degenerate barcode. For a random 9-mer, two
genuinely distinct clones sit two edits apart often enough to matter: at distance 2 a clone
reproducible at 11-14% in both replicate libraries was absorbed into another. Distance 1
still collapses the real error variants, including single deletions, while leaving distinct
clones alone.

Collapsing is directional and abundance-weighted: a barcode is folded into a neighbour at
least `--merge-ratio` (default 5) times more abundant. A plain nearest-neighbour rule is
not enough, because an error variant of a very abundant clone can itself clear any read
threshold and survive as a phantom clone. Collapsing runs only for a degenerate construct;
with a whitelist, barcodes are resolved against the list instead.


### Designing the enrichment PCR

An enrichment (dial-out) PCR puts one primer in the 10x adapter and one in your vector.
The 10x primer binds every cDNA molecule in the tube, so only the vector primer gives
specificity, and part of that background carries the 10x adapter at both ends and so
amplifies exponentially from the single primer. The specific product plateaus once the
vector primer is consumed, so past roughly cycle 15-20 more cycles add little specific
product while the background keeps doubling. Choose a cycle number by the fraction of
cells you can assign a clone to at matched sequencing depth, not by the fraction of reads
carrying a clone barcode: the two can point in opposite directions, because more cycles
also amplify ambient barcode into every droplet and can form chimeric molecules that join
a clone barcode to the wrong cell barcode. For more specific product, run a nested second
PCR from diluted first-round product with an inner vector primer instead of adding
cycles. Size selection only helps if the background and the product differ in length, and
which one is longer depends on cycle number, so check your own trace. Skipping the
enrichment works in principle: in plain 10x cDNA the clone barcode is orders of magnitude
rarer, but the reads that do carry it carry a usable cell barcode about as often, so
enrichment buys abundance rather than linkage quality. Abundance is what decides whether
any cell reaches the UMI count that calling needs.


### Orientation

The two ends of the molecule face opposite ways. On the strand where the clone-barcode
anchors read forward, the 10x end is reverse-complemented:

```
... transcript - polyA - UMIrc(12) - CBrc(16) - Read1rc ...
```

TruSeq Read 1 never reads forward on that strand, so searching for it in the same
orientation as the clone barcode finds almost nothing. That can be mistaken for a library
whose molecules stop before the cell barcode. `ont.py` anchors on the reverse complement
of Read 1, takes the block in front of it, trims that block at the polyA and
reverse-complements it, which gives the cell barcode followed by the UMI. The block is
accepted only if its length is within 8 nt of `--cb-len` plus `--umi-len`.

Anchor on the 22 nt partial TruSeq Read 1, not on a longer form of the site. The 10x
gel-bead oligo carries only the partial sequence; the rest is added by an enrichment or
library-prep primer, so a longer anchor rejects every unenriched cDNA read for lacking a
sequence it never had. The 22-mer is the 3′ end of the longer form, so it still matches
enriched reads.

---


## Clone-informed cell barcode correction: off by default

`ont-extract --clone-informed-cb` retries a cell barcode that no exact whitelist
hit and no edit-distance search could rescue. The retry runs at a relaxed distance
(`--clone-informed-dist`, default 3) against a much smaller candidate set: the cell
barcodes already seen carrying the same clone barcode. The small candidate set is
what makes the relaxed distance affordable. A unique hit is still required, so ties
are refused rather than guessed.

The cost is that it uses clone abundance as a prior on the composition it is being
used to measure. Which way the bias runs is not knowable in advance: a bigger clone
offers more candidate cell barcodes, making *a* hit more likely but a *unique* hit
less likely.

**Its stated premise does not hold on an ambient-heavy library.** The candidate set is only
small when a clone is attached to few cells. Measured on the 30-cycle test library, ambient tag
places the most abundant clone in 123,185 of the 128,315 cell barcodes carrying any clone signal,
and a read entering the pass is retried against a size-weighted mean of 37,896 candidates. The
relaxed distance of 3 is then applied against most of the reference set, which costs both
precision and time: a re-measurement was stopped after 6.2 hours in this stage. That also
explains the skew reported below, since the clone offering 123,185 candidates is the one a
relaxed match most often lands on.

**Re-measured under the exact index, on the depth-matched subsample of that library**
(2.4M reads): the pass recovered 16,867 of 78,896 uncorrectable reads, and every one joined a
(cell, clone) pair that already existed. No new cells, 3 fewer rows, no call changed among
1,740 cells assigned in both runs, enrichment of the top clone 0.97 (no skew). Assignments fell
from 1,879 to 1,864, because the extra UMIs mostly belong to the dominant ambient clone and raise
the ambient caller's background. It adds reads, not information. Leave it off.

So the pass reports its own effect. `ont-extract` writes `clone_informed` into the
QC JSON with the clone composition before and after, and `report` draws both.
`clone_informed.enrichment_vs_baseline` reports the skew: 1.0 means the pass added
none. On our long-read test data it recovered 213 of 2,122 uncorrectable reads,
added no new cells and no new (cell, clone) pairs, changed 3 calls in 11,389, and
fed the dominant clone 37.5% more reads than its existing abundance.

The figures above were measured under the superseded k-mer index, which could not reach three-deletion neighbours at this pass's distance; the re-measurement above replaces them.
