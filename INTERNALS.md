# scorer internals

How the parts that are easy to get wrong actually work, and what they were measured at. None of
this is needed to run the tool; the README is. It is kept because each section records a decision
that cost something to get right, and the number that justified it.

---

## Where the code lives

| | |
|---|---|
| `scorer/cli.py` | all nine subcommands: `scan`, `extract`, `assign`, `report`, `spatial`, `attach`, `app`, `ont-scan`, `ont-extract`. `scan` and `extract` take either a FASTQ pair or a Cell Ranger BAM |
| `scorer/ont.py` | long-read parsing: seeded indel-tolerant anchors, edit-distance barcode correction |
| `scorer/ambient.py` | the beta-binomial ambient model behind `assign --method ambient` |
| `scorer/spatial.py` | Visium spot mapping and its three statistical tests |
| `scorer/plots.py` | every figure drawn by `report`, `spatial` and the app |
| `scorer/app.py`, `scorer/jobs.py` | the app, and the subprocess job runner behind it |
| `scorer/constructs.json` | the construct definitions: anchors, barcode length and optional whitelist, one entry per construct. Plain JSON, so you can write your own and pass it with `--constructs` (see [Using your own construct](README.md#using-your-own-construct)) |
| `scorer/refs/flanks.fa` | the sequence around each bundled construct's barcode (dial-out primer to 220 nt past the barcode, barcode masked as N), read by `simulate.py` |
| `simulate.py`, `validate.py`, `test_all.sh` | end-to-end validation; `simulate.py` takes `--constructs` so you can test your own |
| `test_scale.py`, `test_ambient.py`, `tests/test_suite.py` | invariants that only break at scale, the ambient caller, and the bash-free runner for CI and Windows |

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
  rare a barcode can be and still be found: see [Using your own construct](README.md#using-your-own-construct).

The long-read path tolerates indels throughout. Anchors are found by seeded fuzzy
alignment, the whitelist near match allows about 12% of the barcode length in edits and
takes the strictly closest hit, and the degenerate merge works on edit distance up to
`--clone-max-dist` (default 1), repeating until nothing more folds.


### What extraction counts as a failure

Every read that does not reach the counts table is booked under the first step it failed, and
the counters in `*.extract_qc.json` sum to the reads read.

| failure | the read |
|---|---|
| `no_up_anchor` | holds no clone-barcode site (off-target product, primer dimer or plain cDNA) |
| `no_down_anchor`, `bad_3p_anchor` | lacks the down-anchor after the barcode |
| `bad_barcode_span`, `read_too_short` | has a clone barcode of the wrong length, or ends inside it |
| `n_in_barcode`, `n_in_umi` | has an N in the clone barcode or UMI |
| `no_read1`, `no_polyt`, `bad_segment_len`, `r1_too_short` | lacks a complete cell barcode and UMI |
| `cell_bc_not_in_whitelist`, `cell_bc_uncorrectable` | has a cell barcode that matches no 10x barcode after correction |
| `clone_bc_unmatched` | has a clone barcode absent from the construct's whitelist (whitelisted constructs only) |
| `bam_no_corrected_cell_barcode`, `bam_no_corrected_umi` | carries no `CB` or no `UB` tag, so Cell Ranger declined to correct it (`--bam` only) |

On the 10-cycle sCORE Nanopore library, 407,200 of 1,969,426 reads (20.7%) carried both
barcodes; 1,429,045 (72.6%) lacked the up-anchor and 24,289 (1.2%) had an uncorrectable cell
barcode.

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


## The two bundled constructs

They are bundled because they are the two kinds the code distinguishes, a degenerate barcode
and a known set given as a whitelist, and because `simulate.py` builds its test libraries
from their flanks.

| | sCORE | FlexTrack |
|---|---|---|
| barcode | random **N9**, 262,144 possible | **150 nt**, one per plasmid |
| whitelist | none, discovered de novo | 12 entries |
| 5′ anchor | `GATCCGTCGAGGGCCGCAGC` | `CGCCCCACGACCCGCAGGGCCCAGC` |
| 3′ anchor | `ACCTTTAAGACC` | `TGCATCGATAAAATAAAAGATTTTA` |
| barcode start in R2 | nt **31** | nt **63** |

sCORE's flanks are identical in its GFP and tdTomato vectors, so one parser covers clones
from either. Both of its anchors are single-copy in those vectors and absent from the
FlexTrack vectors, so the two constructs can be scanned together, and both are required,
which pins the 9 nt window exactly (a 1 nt slip in a 9-mer is silent).

FlexTrack's tag is longer than a read. With a 90 nt R2 only 28 of the 150 nt are readable,
and 5 nt already separate the 12 entries, so 28 is enough and the pipeline matches on the
prefix; a 150 nt R2 gives 88 nt. `scan` reports how much is readable and the offsets it finds
in your own reads.

---


## Ambient against dominance on a real library

Both tests were run on the same 30-cycle enrichment PCR sequenced on Nanopore. The
assignment rate against cell depth is what separates them:

| depth (UMIs) | cells | `dominance` | `ambient` |
|---|---|---|---|
| 3-4 | 13,922 | 34.3% | 0.9% |
| 5-9 | 15,721 | 24.4% | 5.8% |
| 10-29 | 35,906 | 8.7% | 10.5% |
| 30-99 | 33,538 | 1.2% | 17.5% |
| ≥100 | 4,517 | **0.1%** | **25.7%** |

Dominance falls as cells get deeper because every droplet carries free-floating barcode
transcript, so a cell's profile converges on the ambient profile the more it is sequenced.
The two methods called a similar number of cells (12,136 against 11,824) and largely
*different* cells. Dominance gave 76 distinct clones, with 96.2% of its calls going to the
single most abundant ambient clone, at a median called depth of 6 UMIs; ambient gave 560
distinct clones, the top one taking 8.9% of calls, at a median called depth of 34.

Majority is worse still on a library like this one. It called 575 of 1,403 mouse host cells
(41%), which cannot carry the barcode, and 19,745 of its 25,660 calls (77%) fell on barcodes
that are not cells; ambient called 33 of 1,403 mouse cells (2.4%).

**How the ambient test works.** The background profile is pooled from droplets at or below
`--ambient-max-umi` UMIs (default 3, widened automatically if they hold too few UMIs to
estimate the rarer clones), which keeps the cells under test out of their own null. Each
(cell, clone) pair then gets a one-sided beta-binomial tail probability, with the dispersion
fit on those same shallow droplets, and the p-values are BH-adjusted across every pair in the
library. A pair counts as enriched only if it clears both `--fdr` (default 0.01) and
`--min-umi` (default 3). A `top_q` column carries the best q-value per cell.

**Its limitation.** A clone that makes up most of the ambient pool needs a large excess
before it can be called. In the library above, one clone was 64% of the ambient pool, so
cells carrying it were harder to detect than cells carrying a rare clone. `assign` warns when
one clone is 50% or more of the background; such a clone can rise at most 1/share times above
it, so dominance or majority calls of it are indistinguishable from droplets holding only
background.

---


## Spatial maps and their nulls

**`assign` is not part of the Visium path.** Its enrichment test needs counts, and in an
unenriched Visium library nearly every detected spot holds exactly one UMI. For
`count == total == 1` the beta-binomial tail is `P(X >= 1) = p` exactly, for any dispersion:
the p-value collapses to the clone's ambient frequency, identical at every spot carrying that
clone. `scorer spatial` therefore reads the counts table directly.

Spots vary ~25-fold in sequencing depth, so detections concentrate in deep spots for
technical reasons, and all three tests in `<out>.spatial_qc.json` exist to separate that from
biology.

- **`intissue_enrichment`**: detections in- against off-tissue, tested against a spot-count
  null. That null is anticonservative, because off-tissue spots capture less RNA, so
  *failing* it is decisive and *passing* it is weak.
- **`depth_glm`**: Poisson slope of detections on log depth. If the CI covers 1, the map is
  consistent with being a redraw of the depth map, and the command says so in its output.
  Check this before using the maps for anything.
- **`clone_clustering`**: mean pairwise distance per clone against a null that permutes clone
  labels across the *detected* spots, with BH q-values across the clones tested. Conditioning
  on the observed detection pattern absorbs depth bias and tissue geometry into the null.
  Clones below `--min-clone-spots` (default 5) are not tested.

Figures: detection map, clone map (clones below `--min-clone-spots` pooled as `other`),
detection against depth, a depth-normalised binned density, and the clustering result. The
density is binned rather than a KDE, because at a few hundred points the shape follows the
bandwidth; it needs pixel coordinates, so it appears only on the `--h5ad` route.

A 55 µm spot covers 1-10 cells, so two clones at one spot is expected and is not called a
multiplet.

---


## The gene-expression BAM as a third input

`extract --bam` reads the unplaced section of `possorted_genome_bam.bam` instead of a
FASTQ pair. The reasoning, and the measurements that bound what it is worth, are below.

### Why the reads are there at all

A lentiviral barcode cassette is in no reference genome, so `cellranger count` cannot
place its reads. It keeps them anyway, unplaced at the end of the coordinate-sorted BAM,
with `CB` and `UB` already corrected against the 10x whitelist and the base qualities.
`samtools view <bam> '*'` streams exactly that section from the index, so the cost is one
pass over a few percent of the file rather than over the genome.

Three details decide whether the resulting table is sound.

- **The corrected tags, not the raw ones.** `CR`/`UR` hold what the instrument read;
  `CB`/`UB` hold what Cell Ranger was willing to stand behind, and it declines on some
  reads. Those reads are dropped and counted (`bam_no_corrected_cell_barcode`,
  `bam_no_corrected_umi`), which on the test library was 5,230,874 and 887,387 of
  23,236,922 records, 26% between them. Accepting `CR`/`UR` in their place would put
  uncorrected barcodes into the table and inflate the cell count with error copies.
- **Lengths from the tags.** UMI length is 10 nt on 3′ v2 and 12 on v3 and 5′, and Cell
  Ranger writes whichever it detected. `--cb-len` and `--umi-len` are therefore ignored on
  this path: a UMI read two bases short merges distinct molecules, and one read two bases
  long splits one molecule across rows. Both corrupt the per-cell counts in a way nothing
  downstream can detect.
- **One record per read.** `--bam-all-reads` passes `-F 0x900`, so a secondary or
  supplementary alignment of a read already counted is not counted again.

### What the unplaced section misses

A barcode read that happens to align somewhere is not unplaced, and the default pass does
not see it. Measured by counting the sCORE 5′ anchor among mapped reads on the test
library: 10 of 182,257 anchor-bearing reads were mapped, 0.005%, of which 6 fell in
*GAPDH*, 2 in *RUVBL2* and 2 in no annotated gene. The default therefore loses nothing
worth a full pass over a 23 GB BAM, and `--bam-all-reads` exists for libraries where that
does not hold.

The other way to miss them is to read the wrong file. In a sample-multiplexed
`cellranger multi` run these reads are in `unassigned_alignments.bam`, not in
`possorted_genome_bam.bam`. Extraction stops with that message when no record carries both
tags, rather than writing an empty table.

Two things that message must not be used for. It is not the right answer for a BAM
samtools could not read: an unindexed or unreadable file sent the user to re-run cellranger
when `samtools index` was the fix, so the length probe now checks samtools' exit status and
reports that cause separately. And it is not a verdict on a prefix of the file: the probe
keeps reading until it has seen tagged records rather than sampling the first 2,000, because
the head of an unplaced section can be untagged for a long stretch.

### How good the readout is, against an enrichment library

Scored on the same cells as a 10-cycle dial-out enrichment of the same wells:

| | GEX BAM | 10-cycle dial-out |
|---|---|---|
| tumour cells called | 439 | 1,418 |
| cells co-called / same clone | 402 | 401 of 402 |
| cells called only by this readout | 37 | 1,016 |
| clones seen (of 194) | 92 | 194 |
| false positives in 1,064 clean mouse cells | 0 | 0 |
| median barcode UMIs per called cell | 4 | 17 |
| clones reaching 5 cells | 9 | 14 |

The readouts agree on what they both see and disagree on how much they see. Clone sizes
correlated at Spearman 0.66 and clone-by-cluster composition at cosine 0.992 with the same
top cluster, so the structure is the same structure. But 1,016 of the enrichment's 1,418
cells went uncalled by the BAM, and 102 of the 194 clones were not seen at all: a 31%
sample of the cells, biased toward the abundant clones.

The gap is molecules rather than calling. Call rate per UMI matched the enrichment at
every depth, and 137,157 of 483,552,088 reads in the run carried the barcode, 0.028%.
`extract --bam` is a free cross-check and a free first look, not a substitute for
enrichment: a third of the cells and half the clones is a different experiment.

### Saturation, and why extract reports it

If reads per molecule are Poisson(λ), a molecule is observed with probability 1 − e^−λ and
the mean reads per *observed* molecule is λ / (1 − e^−λ). Solving that for λ gives the
share of molecules already seen, and so the most that sequencing the same library deeper
could add. `saturation()` solves it by bisection and reports it in
`*.extract_qc.json`.

It is reported because it answers the question the comparison above raises, and it answers
it against intuition. The free BAM readout sat at 1.86 reads per molecule, 75% of molecules
seen, 1.33× left; the enrichment library it was being compared against sat at 1.19, 31%
seen, 3.26× left. The exhausted library was the free one. Sequencing the BAM deeper could
not have closed the gap, and the headroom it does have bounds molecules, not calls, because
a cell still needs enough molecules to clear the caller.

The single-λ fit is the model's one real weakness, and it errs in a knowable direction.
λ/(1 − e^−λ) is convex, so uneven per-molecule coverage — which is what PCR produces —
pushes reads per observed molecule above what a Poisson library of the same mean would
give. The fit then returns too large a λ, too high a detected fraction and too low a
headroom. On a Gamma(shape 0.5) mixture with the same mean, a library 48.7% detected with
2.05× left reports as 93.1% detected with 1.07× left; a two-rate mixture (half at 0.2,
half at 5.0) that is 58.7% detected reports as 98.7%. The estimator itself is not at
fault: on 2M molecules at a constant rate of 1.4 it recovers 0.7534 against a true 0.7535.
So the reported headroom is a FLOOR:
a low figure is evidence that deeper sequencing is wasted, a high one is a lower bound, and
`dispersion_caveat` in the JSON says so. Nothing in a single library's read counts
distinguishes a Poisson library from an overdispersed one with the same mean, so the fit
cannot be made to detect this; stating the direction is the honest alternative.

Near one read per molecule the estimate is degenerate: every molecule seen exactly once is
consistent with any number unseen. That case is reported as unbounded, with a note to
sequence deeper, rather than as a large number.

A related trap is worth stating, because it cost a day. Simulated depth *above* what was
sequenced cannot be used to extrapolate calls. Adding molecules to the table collapses the
ambient caller's beta-binomial concentration, 39.8 → 2.5 on this library and 1.6 with
noise-free input, because 77% of (cell, clone) rows hold a single molecule; calls then fall
as simulated depth rises. Thinning below the real depth is sound and is anchored on the
observed table; anything above it is not.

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
