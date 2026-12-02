<p align="center">
  <img src="docs/scorer_logo.svg" alt="scorer" width="640">
</p>

# scorer: fastqs → clone barcodes → 10x cell barcodes

Reads a clone or lineage barcode out of a 10x single-cell library and assigns one
clone per cell barcode. (10x calls the droplet a GEM, so one cell barcode is one GEM.)

The clone barcode can be a random N-mer or one of a known set. You describe it to scorer
with its length and the two constant sequences that flank it, so any construct with
that layout works: see [Using your own construct](#using-your-own-construct). Two are
bundled as worked examples. sCORE is a lentiviral vector carrying a random 9-mer;
FlexTrack is a set of 12 plasmids, each carrying its own 150 nt tag.

The library can be whole 10x cDNA, or a PCR off it.

---

## What scorer needs from your library

1. The barcode sits in the part of the molecule 10x captures, between the polyA and
   wherever your enrichment primer sits. Otherwise the amplicon carries the primer
   but not the barcode, or the barcode but not the cell barcode.
2. Constant sequence flanks the barcode on both sides, long enough to anchor on.
3. R1 still carries the 10x cell barcode and UMI.

The two reads then split the answer:

```
R1 : [ 10x cell barcode 16 ][ UMI 12 (10 for 3' v2) ][ polyT … ]
R2 : [ constant ][ CLONE BARCODE ][ constant … ]
```

One read pair is one observation of *this droplet contained this clone barcode*. If
one long read carries the whole amplicon instead, use the Nanopore path below.

### Two worked examples

Two constructs are bundled, and they are the only two kinds scorer distinguishes: a
degenerate barcode, and a known set given as a whitelist.

| | sCORE | FlexTrack |
|---|---|---|
| barcode | random **N9**, 262,144 possible | **150 nt**, one per plasmid |
| whitelist | none, discovered de novo | 12 entries |
| 5′ anchor | `GATCCGTCGAGGGCCGCAGC` | `CGCCCCACGACCCGCAGGGCCCAGC` |
| 3′ anchor | `ACCTTTAAGACC` | `TGCATCGATAAAATAAAAGATTTTA` |
| barcode start in R2 | nt **31** | nt **63** |

sCORE's flanks are identical in its GFP and tdTomato vectors, so one parser covers
clones from either. Both anchors are single-copy in those vectors and absent from the
FlexTrack vectors, so the two constructs can be scanned together. Both anchors are
required, which pins the 9 nt window exactly (a 1 nt slip in a 9-mer is silent).

FlexTrack's tag is longer than a read. With a 90 nt R2 only 28 of the 150 nt are
readable; 5 nt already separate the 12 entries, so 28 is enough, and the pipeline
matches on the prefix. With a 150 nt R2 you get 88 nt. `scan` reports how much is
readable, and the offsets it finds in your own reads.

## Using your own construct

A construct is one JSON object keyed by its name:

```json
{
  "myTag": {
    "barcode_len": 12,
    "up_anchor": "<20-25 nt immediately 5′ of your barcode>",
    "down_anchor": "<20-25 nt immediately 3′ of it>",
    "whitelist": null
  }
}
```

| field | |
|---|---|
| `barcode_len` | barcode length in nt |
| `up_anchor` | the constant sequence immediately 5′ of the barcode |
| `down_anchor` | the constant sequence immediately 3′ of it. Optional for `extract`, required for `ont-extract` |
| `whitelist` | `null` for a degenerate barcode, or a JSON object of `{"label": "sequence"}` for a known set |

Save it, check that `scan` finds the construct, then pass both flags to each later
command:

```bash
scorer scan --fastq-dir /path/to/fastqs --constructs my.json
scorer extract --fastq-dir /path/to/fastqs --constructs my.json --construct myTag \
    --cell-whitelist /path/to/filtered_feature_bc_matrix/barcodes.tsv.gz \
    --out results/sample1
```

`--constructs` works on `scan`, `extract`, `ont-scan` and `ont-extract`. `--construct`,
which picks one entry by name, works on all of those except `scan`: `scan` always tests
every entry in the file it is given. The file replaces the bundled one rather than adding
to it, so a file holding only your entry means `scan` tests only that entry. After
extraction the only command that reads a construct definition is `report --construct`,
and only when you also pass `--scan`.

**Anchors are literal uppercase ACGT, and single-copy in your vector.** `N` and the
other IUPAC codes match only themselves, and a lowercase anchor matches nothing. A
repeated anchor takes the wrong window; a short one matches random cDNA by chance. 20
to 25 nt suits both paths: short reads match an anchor with up to `--anchor-mismatch`
substitutions, where a short anchor false-hits often, and the long-read finder seeds
on exact k-mers of the anchor, so a short anchor leaves it one seed to hit. If you
scan two constructs together, each one's anchors should be absent from the other's
vector.

**Get `barcode_len` right.** `extract` takes a fixed window after the 5′ anchor and
then requires the 3′ anchor immediately after it, so a wrong length fails as
`bad_3p_anchor`. Do not use `--no-3p-check` to cover a length guess: without that
check a wrong length is accepted silently. A barcode whose length varies between
clones is not supported.

**Only the span between your two anchors is read.** If your construct has more than
one variable region, check which one your amplicon covers.

The whitelist decides which correction runs. A degenerate barcode is discovered de
novo, then folded into a Hamming-1 neighbour at least `--merge-ratio` times more
abundant (a no-op above 32 nt). A whitelisted barcode is matched instead: exact, then
unique prefix, then the nearest entry when only one is close, so a truncated read
still identifies a clone. The clone column then holds the whitelist key itself, for example `3` or `12`, not the
sequence.

### Check it before you sequence

Build a synthetic library from your own definition and run it through:

```bash
python3 simulate.py --constructs my.json --construct myTag --out sim/ --cells 300
scorer scan    --fastq-dir sim/ --constructs my.json
scorer extract --fastq-dir sim/ --constructs my.json --construct myTag \
    --cell-whitelist sim/barcodes.tsv --out sim/out
scorer assign  --counts sim/out.cb_clone_umi.tsv --out sim/out
python3 validate.py --truth sim/truth.json --assignment sim/out.clone_assignment.tsv
```

`validate.py` scores the calls against the truth table the simulator wrote. On a clean
run it should report an accuracy of 1.0 and recover every clone.

The mistakes this catches:

| symptom | cause |
|---|---|
| `scan` finds nothing | anchor reversed, or not present as written |
| `Nothing was extracted`, `bad_3p_anchor` dominant | `barcode_len` is not the real length |
| anchors rejected before anything runs | lowercase, or a non-ACGT character |
| fewer clones than you put in | anchors too short, so they match elsewhere too |

Add `--platform ont` for the long-read arm, which needs a `down_anchor`.

Copy either bundled entry in `scorer/constructs.json` as a template. They carry extra
keys (`fixed_length`, `vector_positions`, `dialout_i7_index`) that no code reads. The
file is not validated: a missing `barcode_len` or `down_anchor` raises a bare
`KeyError`. The app's Custom construct form writes a degenerate construct only, with anchors of at
least 10 nt (5′) and 8 nt (3′); a whitelist has to be written as a file.

---

## Install

`scorer` is Python-based.

**Requirements:** Python 3.10 or newer, on macOS, Linux or Windows.

### Step by step

```bash
git clone https://github.com/muehlbauerm/scorer.git
cd scorer
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install .
```

Use `pip install -e .` instead if you intend to edit the code. To get everything at once,
including the browser interface and the figures, use `pip install '.[all]'`.


### Check the install

```bash
scorer --version
python tests/test_suite.py
```

The suite takes about half a minute, builds its own test libraries with `simulate.py`, and
needs no data of your own and no optional group. If it passes, the pipeline works end to end on
this machine.

### Caveats

**A 10x barcode whitelist is not included.** It is included in Cell Ranger and depends on the
chemistry, so you point at your own copy. `--cell-whitelist` is optional but strongly
recommended: without it every observed cell barcode is kept, with no error correction. For
3′ v3 and v3.1 it is

```
<cellranger>/lib/python/cellranger/barcodes/3M-february-2018_TRU.txt.gz
```

If you do not know which one matches your reads, run `scan`, or look at the scan tab in the app:
it reports the fraction of cell barcodes hitting each candidate list, and the right one is 
obvious.

**`samtools` on PATH** is needed only by `--bam`, and only then. Install it from bioconda
(`conda install -c bioconda samtools`) or Homebrew. Everything else in scorer runs without it.

**`pigz` or `gzip` on PATH** makes reading gzipped FASTQs several times faster. Neither is
required; without them a slower pure-Python path is used automatically. macOS and most Linux
images already have `gzip`. On Windows, install `pigz` from conda-forge or MSYS2 if you are
processing large runs.

### If you prefer conda

```bash
conda env create -f environment.yml
conda activate scorer
pip install -e .
```

`environment.yml` holds the full set, including the app, the figures and `pigz`. A dedicated
environment is worth it: the app pulls in Streamlit's dependency tree, which sits badly beside
a scanpy or anndata stack you rely on.

## The app

```bash
pip install 'scorer[app]'      # from a clone: pip install '.[app]'
scorer app
```

Four tabs: Input, Scan, Run, Merge. Point it at a FASTQ file or directory (the reads field
offers a Folder and a File button, because no operating system has one dialog for both; files are
read in place, not uploaded), pick or define a construct, scan a 50k-read subsample
(which also reports which 10x whitelist the cell barcodes match), then launch the full
extraction as a background job with a progress readout and a stop button. The last tab
previews how many `obs_names` match before writing anything into an `.h5ad`.

The app handles both platforms. It detects them from the files: a folder holding one `_R1`
and one `_R2` FASTQ is read as Illumina and run through `scan` and `extract`; anything else
is read as Nanopore and run through `ont-scan` and `ont-extract`. The detected platform is
shown and can be changed, since the two use different error correction.

Error correction sits in a collapsed panel on the Run tab, set to the recommended values for
the detected platform. Each setting's help text gives the measurement behind its default, and
a setting only reaches the command when you change it. After the extraction finishes, the Run
tab calls one clone per cell and hands the result to the Merge tab. You choose ambient,
dominance or majority; the app pre-selects one by the `assign --method auto` rule, shows why,
and warns when one clone dominates the background.

Construct on the Input tab lists the bundled constructs plus Custom, which asks for a
name, the 5′ anchor (at least 10 nt), the 3′ anchor (at least 8 nt) and the barcode
length, then writes a temporary construct file for the run. Custom defines degenerate
barcodes only. A construct with a whitelist of known barcodes has to be written as a
JSON file and passed to the CLI with `--constructs` (see [Using your own construct](#using-your-own-construct)).

Every action runs a CLI command you could type yourself. The Run tab prints it, shortened
in the middle.

## Usage

### A complete run you can do right now

This uses no data of your own: `simulate.py` writes a library with a known answer, so every
command below runs on a fresh clone and the last one tells you whether the pipeline got it
right. It takes about a minute.

```bash
python3 simulate.py --construct sCORE --out demo/ --cells 500 --clones 12 --umis-per-cell 10
```

```
wrote 10,011 read pairs for 500 cells and 12 clones
  demo/sim_S1_L001_R1_001.fastq.gz
  demo/sim_S1_L001_R2_001.fastq.gz
  demo/truth.json
```

**Step 1, scan.** Always first. It samples reads and tells you which construct is present, how
the reads are laid out and how much of the barcode is readable.

```bash
scorer scan --fastq-dir demo/
```

```
--- sCORE -----------------------------------------------------
  up anchor              GATCCGTCGAGGGCCGCAGC
  barcode length         9 nt   (degenerate)
  anchor in R2 forward        8,325  (83.16% of pairs)
  ...
VERDICT: sCORE detected in 83.25% of read pairs.
```

A verdict below a few per cent means the construct, the orientation or the read layout is not
what you think. Fix that before extracting: everything downstream inherits it.

**Step 2, extract.** Streams the whole pair into per-(cell, clone) UMI counts. Pass the
`barcodes.tsv.gz` of the matching gene-expression library so cell barcodes are error-corrected
and restricted to real cells. The simulator writes its own `barcodes.tsv` to stand in for one.

```bash
scorer extract --fastq-dir demo/ --construct sCORE \
    --cell-whitelist demo/barcodes.tsv --out demo/out
```

Writes `demo/out.cb_clone_umi.tsv`, one row per (cell, clone) pair, and
`demo/out.extract_qc.json` with the parameters and the failure counts:

```
cell_barcode      clone_barcode   n_umi   n_read
AAAACCTATTGCCGCT  CGACCCCTA       1       1
AAAACCTATTGCCGCT  GGTCATAAT       9       16
```

**Step 3, assign.** Separate from extraction, so thresholds can be retuned without re-reading
the FASTQs.

```bash
scorer assign --counts demo/out.cb_clone_umi.tsv --out demo/out --matrix
```

Writes `demo/out.clone_assignment.tsv`, one row per cell carrying the full evidence rather than
just the verdict, so a threshold can be revisited:

```
cell_barcode      clone      call      top_barcode  top_umi  second_barcode  second_umi  total_umi  top_fraction
AAAACCTATTGCCGCT  GGTCATAAT  assigned  GGTCATAAT    9        CGACCCCTA       1          10         0.9
```

**Step 4, check it.** The simulator knows the right answer, so you can score the run:

```bash
python3 validate.py --truth demo/truth.json --assignment demo/out.clone_assignment.tsv
```

```
  accuracy among assigned    1.0000

PASS
```

### The same five steps on your own data

Replace the simulated inputs with real ones. Steps 1 to 3 run on a core install; step 4 needs
`.[h5ad]` and step 5 needs `.[plots]`.

```bash
# 1. what is in there
scorer scan --fastq-dir /path/to/fastqs

# 2. FASTQs -> per-(cell, clone) UMI counts
scorer extract --fastq-dir /path/to/fastqs --construct sCORE \
    --cell-whitelist /path/to/filtered_feature_bc_matrix/barcodes.tsv.gz \
    --out results/sample1

# 3. one clone per cell
scorer assign --counts results/sample1.cb_clone_umi.tsv --out results/sample1

# 4. write the calls into your AnnData object
scorer attach --h5ad gex.h5ad \
    --assignment results/sample1.clone_assignment.tsv --out gex_clones.h5ad

# 5. figures
scorer report --prefix results/sample1 --out figures/
```

With a construct of your own, add `--constructs my.json --construct myTag` to steps 1 and 2
(see [Using your own construct](#using-your-own-construct)).

`attach` handles the `-1` suffix and any `sample_` prefix on `obs_names`, and labels cells with
no clone-barcode signal `no_signal`. `report` writes SVG, PDF and PNG at 600 dpi with text kept
as text; the functions in `scorer/plots.py` are importable if you want to restyle them.

If your library was sequenced as single long reads, use `ont-scan` and `ont-extract` in place of
steps 1 and 2. They write the same counts table, so steps 3 to 5 are unchanged. See
[Nanopore (long reads)](#nanopore-long-reads).

If you have no enrichment library at all, pass `--bam outs/possorted_genome_bam.bam` to steps 1
and 2 in place of `--fastq-dir`: the transgene reads are sitting unplaced in the gene-expression
BAM. See [Gene-expression BAM](#gene-expression-bam-no-enrichment-library) for what that readout
is worth.

### How extraction finds the three barcodes

Each enriched molecule carries three variable sequences, the cell barcode, the UMI and the
clone barcode, between constant flanks. Extraction locates the flanks and reads the sequence
beside or between them:

```
Read1 (22) | cell barcode (16) | UMI (12) | polyT ... transcript ... | up-anchor | clone | down-anchor | Read2
```

For `sCORE` the up-anchor is `GATCCGTCGAGGGCCGCAGC`, the clone barcode 9 nt and the
down-anchor `ACCTTTAAGACC`.

**Short reads (`extract`).** R1 bases 1-16 are the cell barcode and 17-28 the UMI. The clone
barcode is the `barcode_len` bases after the up-anchor in R2 (exact or ≤ 2 substitutions; R2
forward, then reverse-complemented), and the down-anchor must follow it directly. Indels are
not allowed, because they would shift the window without trace. A cell barcode is kept if it
is on the 10x whitelist or has exactly one whitelisted neighbour one substitution away.

**Long reads (`ont-extract`).** One read holds the whole molecule, in either orientation and
with indels, so every element is found by search. Anchors match with about one edit per six
bases, seeded by exact k-mers; the clone barcode is the span between them (7-11 nt for a 9 nt
barcode). The cell barcode and UMI are the 20-36 nt block between the 22 nt Read1 sequence and
the polyT: the first 16 bases are the cell barcode, the rest the UMI. An exact hit on the 3.7M
10x whitelist is accepted; a miss is corrected to the one exact-hit barcode of the run within
2 edits, or dropped.

**Both paths** fold a clone barcode into a neighbour one edit away and ≥ 5× more abundant
(`--merge-ratio`), and a UMI into a more frequent UMI one error away in the same cell-clone
pair. The output, `*.cb_clone_umi.tsv` (one row per cell-clone pair with its UMI count), is
the only input to `assign`.

`*.extract_qc.json` counts each lost read under the first step it failed:

| failure | the read |
|---|---|
| `no_up_anchor` | holds no clone-barcode site (off-target product, primer dimer or plain cDNA) |
| `no_down_anchor`, `bad_3p_anchor` | lacks the down-anchor after the barcode |
| `bad_barcode_span`, `read_too_short` | has a clone barcode of the wrong length, or ends inside it |
| `n_in_barcode`, `n_in_umi` | has an N in the clone barcode or UMI |
| `no_read1`, `no_polyt`, `bad_segment_len`, `r1_too_short` | lacks a complete cell barcode and UMI |
| `cell_bc_not_in_whitelist`, `cell_bc_uncorrectable` | has a cell barcode that matches no 10x barcode after correction |
| `clone_bc_unmatched` | has a clone barcode absent from the construct's whitelist (whitelisted constructs only) |

On the 10-cycle sCORE Nanopore library, 407,200 of 1,969,426 reads (20.7%) carried both
barcodes; 1,429,045 (72.6%) lacked the up-anchor and 24,289 (1.2%) had an uncorrectable cell
barcode.

### When something looks wrong

| symptom | where to look |
|---|---|
| `scan` reports a few per cent or less | wrong construct, wrong orientation, or the barcode is not in this amplicon |
| `Nothing was extracted` | the 3′ anchor never follows the barcode window: usually `barcode_len` is wrong |
| most reads fail at `cell_bc_not_in_whitelist` | wrong 10x whitelist for the chemistry; `scan` prints which one your reads match |
| almost every cell is `ambiguous` | high ambient load; try `assign --method ambient` |
| far more cells called than you loaded | calls are landing in empty droplets; compare against the cells your GEX run called |

### Spatial (10x Visium)

`scorer spatial` places clone detections on Visium spot coordinates and tests the map
against a sequencing-depth null.

It needs the plotting extra, and the `--h5ad` route needs the anndata extra:
`pip install 'scorer[h5ad,plots]'`. The matplotlib check is the first thing the command
does, so on a core install nothing runs, not even the tests.

```bash
scorer extract --r1 <R1> --r2 <R2> --construct sCORE \
    --cell-whitelist .../barcodes/visium-v1.txt --cb-len 16 --umi-len 12 \
    --out results/sample

scorer spatial --counts results/sample.cb_clone_umi.tsv \
    --h5ad sample.h5ad --coordinates .../visium-v1_coordinates.txt \
    --spot-whitelist .../visium-v1.txt --out results/sample
```

With your own construct, add `--constructs my.json --construct myTag` to the `extract`
call (see [Using your own construct](#using-your-own-construct)). Everything from `spatial` onwards is
construct-independent: it reads the counts table, not the construct definition.

The cell whitelist is the Visium one, not the single-cell one. Run `extract` against each
candidate and keep the version with the lowest `cell_bc_not_in_whitelist` count in
`results/sample.extract_qc.json`.

Pass all three spot arguments. `--spot-whitelist` supplies the full spot array, and the
spots in it that are absent from the object are the off-tissue background. `--h5ad`
carries the per-spot sequencing depth and which spots are in tissue, so both the depth
test and the in-tissue test depend on it. `--coordinates` adds an array position for the
off-tissue spots, which a tissue-filtered object does not hold, so they can be drawn.
With `--coordinates` alone you get maps in array space and neither test.

**`assign` is not part of this path.** Its enrichment test needs counts, and in an
unenriched Visium library nearly every detected spot holds exactly one UMI. For
`count == total == 1` the beta-binomial tail is `P(X >= 1) = p` exactly, for any
dispersion: the p-value collapses to the clone's ambient frequency, identical at every
spot carrying that clone. `scorer spatial` therefore reads the counts table directly.

#### What it reports

Spots vary ~25-fold in depth, so detections concentrate in deep spots for technical
reasons. Three tests land in `<out>.spatial_qc.json`:

- **`intissue_enrichment`**: detections in- vs off-tissue against a spot-count null. That
  null is anticonservative (off-tissue spots capture less RNA), so *failing* it is decisive
  and *passing* it is weak.
- **`depth_glm`**: Poisson slope of detections on log depth. **If the CI covers 1, the map
  is consistent with being a redraw of the depth map** and the command says so in its
  output. Check this before using the maps.
- **`clone_clustering`**: mean pairwise distance per clone against a null that permutes
  clone labels across the *detected* spots, with BH q-values across the clones tested.
  Conditioning on the observed detection pattern absorbs depth bias and tissue geometry
  into the null. Clones below
  `--min-clone-spots` (default 5) are not tested.

Figures: detection map, clone map (clones below `--min-clone-spots` pooled as `other`),
detection-vs-depth, a depth-normalised binned density (binned rather than a KDE, because
at a few hundred points the shape follows the bandwidth), and the clustering result. The
binned density needs pixel coordinates, so it appears only on the `--h5ad` route.

A 55 µm spot covers 1-10 cells, so two clones at one spot is expected and is not called a
"multiplet".

### Outputs

| file | contents |
|---|---|
| `*.cb_clone_umi.tsv` | long table: cell barcode, clone barcode, UMIs, reads |
| `*.clone_assignment.tsv` | one row per cell with the full evidence: top and runner-up barcode, their UMIs, total UMIs, top fraction, call |
| `*.umi_matrix.tsv` | wide cell × clone UMI matrix (`--matrix`), skipped with a message if it would exceed `--max-matrix-bytes` |
| `*.extract_qc.json`, `*.assign_qc.json` | run parameters and QC counters |

### Choosing a calling method

`assign --method dominance` calls the top clone when it holds
`--min-frac` of a cell's UMIs. `--method ambient` instead tests whether a clone is
present in more copies than the background alone would put there. `--method majority`
calls whichever clone has the most UMIs (a plurality; a tie for the top stays uncalled).
`--method auto`, the default, picks ambient when the library has enough near-empty droplets to
estimate the background and dominance otherwise, and records the choice and its reason in
`*.assign_qc.json`. The default was dominance before; pass `--method dominance` to reproduce
older runs.

| method | calls a cell when | use it for |
|---|---|---|
| `ambient` | exactly one clone is enriched over the near-empty-droplet background (FDR) | real 10x libraries; recommended whenever enough near-empty droplets exist |
| `dominance` | the top clone holds ≥ `--min-frac` and no runner-up reaches `--multiplet-frac` | libraries with too few near-empty droplets (filtered or simulated) |
| `majority` | the top clone has more UMIs than the runner-up | libraries with negligible background only: it also calls droplets that hold nothing but background |

On the 10-cycle PDX library, majority called 575 of 1,403 mouse host cells (41%), which cannot
carry the barcode, and 19,745 of its 25,660 calls (77%) fell on barcodes that are not cells;
ambient called 33 of 1,403 mouse cells (2.4%).

**Plot the assignment rate against cell depth.** Bin the cells in
`*.clone_assignment.tsv` by `total_umi` and take the fraction called `assigned` in
each bin. If that fraction *falls* as cells get deeper, dominance is the wrong test:
every droplet carries free-floating barcode transcript (the ambient pool), so a
cell's profile converges on the ambient profile the more you sequence it. On our test
library, a 30-cycle enrichment PCR sequenced on Nanopore:

| depth (UMIs) | cells | `dominance` | `ambient` |
|---|---|---|---|
| 3-4 | 13,922 | 34.3% | 0.9% |
| 5-9 | 15,721 | 24.4% | 5.8% |
| 10-29 | 35,906 | 8.7% | 10.5% |
| 30-99 | 33,538 | 1.2% | 17.5% |
| ≥100 | 4,517 | **0.1%** | **25.7%** |

Both methods called a similar number of cells there (12,136 vs 11,824), and largely
*different* cells. Dominance gave 76 distinct clones, 96.2% of its calls going to the
single most abundant ambient clone, at a median called depth of 6 UMIs. Ambient gave
560 distinct clones, the top one taking 8.9% of calls, at a median called depth of 34.

The ambient profile is pooled from droplets at or below `--ambient-max-umi` UMIs
(default 3, widened automatically if they hold too few UMIs to estimate the rarer
clones), which keeps the cells under test out of their own null. Each (cell, clone)
pair then gets a one-sided beta-binomial tail probability, with the dispersion fit on
those same shallow droplets, and the p-values are BH-adjusted across every pair in the
library. A pair counts as enriched only if it clears both `--fdr` (default 0.01) and
`--min-umi` (default 3). Calls are `assigned`, `multiplet` (more than one
clone enriched) and `not_enriched`. A `top_q` column carries the best q-value per cell.

**Limitation:** a clone that makes up most of the ambient pool needs a large excess
before it can be called. In the library above, one clone was 64% of the ambient pool,
so cells carrying it were harder to detect than cells carrying a rare clone. `assign`
warns when one clone is 50% or more of the background; such a clone can rise at most
1/share times above it, so dominance or majority calls of it are indistinguishable from
droplets holding only background.

### Calls

Dominance calls: `assigned` · `multiplet` (a runner-up holding at least `--min-umi`
UMIs and at or above `--multiplet-frac` of the cell, so two integrations or a doublet) ·
`ambiguous` (no barcode reaches `--min-frac`) · `low_umi` (the top barcode is below
`--min-umi`). Defaults are `--min-umi 3 --min-frac 0.7 --multiplet-frac 0.2`.
Majority calls: `assigned` · `tie` (two clones share the top count) · `low_umi`. The
assignment table keeps the runner-up and the fractions, so thresholds can be revisited
without re-running.

---

## Nanopore (long reads)

The second parsing path is for a library sequenced as single long reads instead of read
pairs. One read carries the whole amplicon, in either orientation, with indel-heavy
errors:

```
P5 - TruSeq Read1 - CB(16) - UMI(12) - polyT ... CLONE BARCODE ... Read2 - i7 - P7
```

Use `ont-scan` and `ont-extract` in place of `scan` and `extract`. `assign`, `report` and
`attach` are shared with the short-read path and need no changes.

ONT writes one `barcodeNN` directory per sample into `fastq_pass`. That is the sequencer's
own sample index and has nothing to do with the clone barcode or the 10x cell barcode.
Point `ont-scan` at one sample's directory.

```bash
scorer ont-scan  /path/to/fastq_pass/barcode01 --construct sCORE
scorer ont-extract /path/to/fastq_pass/barcode01 --construct sCORE \
    --cell-whitelist 3M-february-2018_TRU.txt.gz --out results/sample1
scorer assign --counts results/sample1.cb_clone_umi.tsv --out results/sample1
```

Your own construct goes in with the same two flags on both commands:
`--constructs my_construct.json --construct myTag`. `down_anchor` is required here,
because the clone barcode is read as the span between the two anchors.

Five things differ from the short-read path:

- **Anchors are matched by edit distance** (`--anchor-error`, default anchor length / 6),
  not substitutions only, and the clone barcode is the span *between* the anchors. An
  indel then shortens the span, which is detectable, instead of sliding a fixed window
  onto adjacent vector. A span is accepted within 2 nt of the declared `barcode_len`.
- **Anchors are seeded.** A full fuzzy search over multi-kilobase reads is too slow, so
  each anchor is tiled into exact k-mers and the alignment runs only in a window around a
  seed hit. The seeds are 10 nt for the 5' anchor and 8 nt for the 3', so an anchor at or
  near the seed length yields a single seed that has to match exactly, and reads with an
  error in it are lost. 20-25 nt anchors hold up at ONT error rates.
- **The cell barcode is delimited by a homopolymer**, not by offset. Both orientations are
  tried. On the strand where the clone-barcode anchors read forward, the 10x end is
  reverse-complemented, so the Read1 sequence never reads forward there: the parser
  anchors on its reverse complement and takes the block in front of it, trimmed at the
  last polyA. The block is accepted within 8 nt of `--cb-len` + `--umi-len`, so an indel
  costs at most a base at the CB/UMI boundary.
- **UMIs are collapsed by edit distance**, not by substitutions only. A UMI within one edit
  of a more abundant UMI in the same (cell, clone) pair is counted as an error copy of it.
  On the 10-cycle test library this folded 0.82% of UMIs, against 0.0004% when UMIs were
  shuffled between groups, and raised assigned tumour cells from 1,359 to 1,468; the cells
  it dropped were mostly empty droplets. `--no-collapse-umis` turns it off.
- **The Read1 anchor is the 22 nt partial TruSeq Read 1** carried by the 10x gel-bead
  oligo, not the full 29-mer. The full site exists only once an enrichment or library-prep
  primer has added it, so anchoring on the 29-mer silently rejects every unenriched cDNA
  read. The 22-mer is a prefix of the 29-mer and matches enriched reads just as well. If
  you write your own parser, anchor on the 22-mer.

### Cell barcode correction against the 10x whitelist

Nanopore indels mean a minority of cell barcodes do not come off the instrument at exactly
16 nt, so correction must tolerate edit distance rather than substitutions only.

Correction runs in two stages. An exact hit against the 3.7M whitelist is already decisive
(a random 16-mer lands there about 0.09% of the time), so exact matches are trusted and
become the reference set. Only the reads that miss get the expensive edit-distance search,
and they are matched against the few thousand barcodes observed in the run rather than all
3.7M. That is cheaper, and it cannot correct a barcode onto one that was never in the
experiment.

The whitelist ships with Cell Ranger under `lib/python/cellranger/barcodes/`. Pick the one
matching the chemistry; if unsure, run `ont-extract` against a candidate and look at
`cb_whitelist_exact_fraction` in the QC JSON:

| whitelist | chemistry | exact hits on our ONT test library |
|---|---|---|
| **`3M-february-2018_TRU.txt.gz`** | **3' v3 / v3.1** | **89.0%** |
| `3M-3pgex-may-2023_TRU.txt.gz` | 3' v4 / GEM-X | 0.4% |
| `3M-5pgex-jan-2023.txt.gz` | 5' v3 | 0.3% |
| `737K-august-2016.txt` | 3' v2 | 1.2% |

`--no-cb-correct` keeps raw barcodes. De novo clustering is the fallback when no whitelist
is available, but it needs several reads per cell to have anything to correct against, and
`ont-extract` warns when the singleton fraction is too high for it to work.

## Gene-expression BAM (no enrichment library)

The third input is the gene-expression BAM you already have. A transgene is in no reference
genome, so `cellranger count` cannot place its reads: they end up unplaced at the end of
`possorted_genome_bam.bam`, still carrying the cell barcode and UMI that Cell Ranger corrected
against its own whitelist. `samtools view <bam> '*'` streams exactly those reads from the index,
which makes the unplaced section a barcode readout that costs no sequencing and no library.

```bash
scorer scan    --bam outs/possorted_genome_bam.bam
scorer extract --bam outs/possorted_genome_bam.bam --construct sCORE \
    --cell-whitelist 3M-february-2018_TRU.txt.gz --out results/from_gex
scorer assign --counts results/from_gex.cb_clone_umi.tsv --out results/from_gex
```

It needs `samtools` on the PATH and the `.bai` beside the BAM; nothing else in scorer does.
`assign`, `attach` and `report` are unchanged, because the counts table is the same table.

Three things to know before trusting it.

- **The BAM must be from `cellranger count`.** A sample-multiplexed `cellranger multi` run keeps
  these reads in `unassigned_alignments.bam` instead, so point `--bam` at that file. If no record
  carries both `CB` and `UB`, extraction stops and says so rather than writing an empty table;
  an unreadable or unindexed BAM is reported as that, not as the wrong input.
- **Only the unplaced section is read by default.** A barcode read that happens to align
  somewhere is missed. On the library this was built for, 10 of 182,257 anchor-bearing reads were
  mapped, 0.005%, so the default loses nothing worth the pass; `--bam-all-reads` scans every
  alignment for the cases where it does, at the cost of reading the whole BAM.
- **Lengths come from the tags, not from the flags.** Cell Ranger writes `CB` and `UB` at the
  lengths of the chemistry it detected, and `--cb-len`/`--umi-len` are ignored here. A UMI cut
  short would merge distinct molecules; one padded out would split one molecule across rows.

### What it is worth, and what it is not

Scored against a dial-out enrichment library on the same cells, the BAM readout called 439 of
the tumour cells the enrichment called 1,418, with no false positive in 1,064 clean mouse cells.
It is right about the cells it does call and wrong about how many there are. The two readouts
co-called 402 cells and agreed on the clone for 401 of them; clone sizes correlated at Spearman
0.66 and clone-by-cluster composition at cosine 0.992 with the same top cluster, so the picture
of which clones sit where is the same picture.

What it misses is most of the library. 1,016 of the enrichment's 1,418 cells went uncalled, and
102 of the 194 clones the enrichment saw were not seen at all; 9 clones reached 5 cells against
14. So the BAM recovers a 31% sample of the cells, biased toward the abundant clones, and the
rare clones are exactly what it drops.

The gap is molecules, not calling. Call rate per UMI matched the enrichment at every depth; the
median called cell carried 4 barcode UMIs from the BAM against 17 from the enrichment, and the
barcode reads were 137,157 of 483,552,088, 0.028% of the run.

So `extract --bam` is a free cross-check on an enrichment you already have, and a free first
look at a library you have not enriched yet, but it is not a replacement for enrichment: a third
of the cells and half the clones is not the same experiment. Where it is decisive is in telling
you which of the two to spend on, which is why extraction reports the library's saturation:

```
barcode library: 1.86 reads per molecule, 75% of molecules seen, 1.33x left in it at infinite depth
```

That is what sequencing the *same* library deeper could add, solved from reads per observed
molecule under a Poisson model (it appears as `saturation` in `*.extract_qc.json`, and near one
read per molecule it reports the library as unbounded rather than guessing). It points the
opposite way to intuition often enough to be worth printing: the free BAM readout above was the
exhausted one, while the enrichment library it was being compared against sat at 1.19 reads per
molecule, 31% seen, with 3.3x still in it. Sequencing the BAM deeper was never going to close
the gap; sequencing the enrichment deeper would.

Read the headroom as a floor. The fit assumes one read rate for every molecule, and a
PCR-amplified library is more uneven than that, which biases the detected fraction up and the
headroom down; the figure reported therefore understates what is left, never overstates it. A
low headroom is evidence that deeper sequencing is wasted, while a high one is a lower bound.
`dispersion_caveat` in the JSON says the same. With `--max-reads` the estimate describes the
subsample, not the library, and is flagged `subsample`.

## Going deeper

[INTERNALS.md](INTERNALS.md) covers the parts that are easy to get wrong and what they were
measured at: the error-correction rules, the validation suite and its numbers, how the cell
barcode index works and why it is exact, the entropy guard against false-positive barcodes,
clone-barcode collapsing, designing the enrichment PCR, read orientation, what the
gene-expression BAM readout is and is not worth, and the clone-informed correction pass. None of it is needed to run the tool.

## Files

| | |
|---|---|
| `scorer/cli.py` | all nine subcommands: `scan`, `extract`, `assign`, `report`, `spatial`, `attach`, `app`, `ont-scan`, `ont-extract`. `scan` and `extract` take either a FASTQ pair or a Cell Ranger BAM |
| `scorer/ont.py` | long-read parsing: seeded indel-tolerant anchors, edit-distance barcode correction |
| `scorer/ambient.py` | the beta-binomial ambient model behind `assign --method ambient` |
| `scorer/spatial.py` | Visium spot mapping and its three statistical tests |
| `scorer/plots.py` | every figure drawn by `report` and `spatial` |
| `scorer/app.py`, `scorer/jobs.py` | the app, and the subprocess job runner behind it |
| `scorer/constructs.json` | the construct definitions: anchors, barcode length and optional whitelist, one entry per construct. The two bundled entries are generated from the vector maps, but the format is plain JSON, so you can write your own and pass it with `--constructs`. See [Using your own construct](#using-your-own-construct). |
| `scorer/refs/flanks.fa` | the sequence around each bundled construct's barcode (dial-out primer to 220 nt past the barcode, barcode masked as N), read by `simulate.py` |
| `simulate.py`, `validate.py`, `test_all.sh` | end-to-end validation; `simulate.py` takes `--constructs` so you can test your own |
| `INTERNALS.md` | design decisions and the measurements behind them |
| `test_scale.py`, `test_ambient.py`, `tests/test_suite.py` | invariants that only break at scale, the ambient caller, and the bash-free runner for CI and Windows |

---
