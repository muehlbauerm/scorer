<p align="center">
  <img src="docs/scorer_logo.svg" alt="scorer" width="640">
</p>

# scorer: fastqs → clone barcodes → 10x cell barcodes

Reads a clone or lineage barcode out of a 10x single-cell library and assigns one clone per
cell barcode. (10x calls the droplet a GEM, so one cell barcode is one GEM.)

The barcode can be a random N-mer or one of a known set. You describe it with its length and
the two constant sequences that flank it, so any construct with that layout works: see
[Using your own construct](#using-your-own-construct). Two are bundled as worked examples.
sCORE is a lentiviral vector carrying a random 9-mer; FlexTrack is 12 plasmids, each with
its own 150 nt tag.

Three kinds of input are read, and all three write the same counts table, so everything
after extraction is shared: paired Illumina reads, [Nanopore long reads](#nanopore-long-reads),
and the [gene-expression BAM](#gene-expression-bam-no-enrichment-library) from
`cellranger count` when there is no enrichment library at all.

[INTERNALS.md](INTERNALS.md) holds the rest: why each rule is what it is, and the numbers it
was set by.

---

## What your library has to satisfy

1. The barcode sits in the part of the molecule 10x captures, between the polyA and your
   enrichment primer. Otherwise the amplicon carries the primer but not the barcode, or the
   barcode but not the cell barcode.
2. Constant sequence flanks the barcode on both sides, long enough to anchor on.
3. R1 still carries the 10x cell barcode and UMI.

```
R1 : [ 10x cell barcode 16 ][ UMI 12 (10 for 3' v2) ][ polyT … ]
R2 : [ constant ][ CLONE BARCODE ][ constant … ]
```

One read pair is one observation of *this droplet contained this clone barcode*. The library
can be whole 10x cDNA, or a PCR off it. If one long read carries the whole amplicon instead,
use the Nanopore path.

## Install

Python 3.10 or newer, on macOS, Linux or Windows.

```bash
git clone https://github.com/muehlbauerm/scorer.git
cd scorer
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install '.[all]'               # core only: pip install .
scorer --version
python tests/test_suite.py         # ~30 s, builds its own test libraries, needs no data
```

Use `pip install -e .` if you intend to edit the code. The extras are `h5ad` (anndata, for
`attach`), `plots` (matplotlib, for `report` and `spatial`), `app`, and `all`. With conda,
`conda env create -f environment.yml && conda activate scorer && pip install -e .`; a
dedicated environment is worth it, because the app pulls in Streamlit's dependency tree,
which sits badly beside a scanpy or anndata stack you rely on.

Not bundled: a **10x barcode whitelist**, which ships with Cell Ranger and depends on the
chemistry, so `--cell-whitelist` points at your own copy (for 3′ v3 and v3.1,
`<cellranger>/lib/python/cellranger/barcodes/3M-february-2018_TRU.txt.gz`); **`samtools`**,
needed by `--bam` and nothing else (bioconda or Homebrew); and **`pigz` or `gzip`**, which
makes gzipped FASTQs several times faster to read and otherwise falls back to a slower
pure-Python path. The whitelist flag is optional and strongly recommended, because without it
every observed cell barcode is kept with no error correction. To find which list matches your
reads, give the app your Cell Ranger `barcodes/` directory and press **Detect chemistry** on
its Scan tab, or from the CLI run `extract` against each candidate and compare
`cell_bc_not_in_whitelist` (`cb_whitelist_exact_fraction` on the Nanopore path) in the QC JSON.

## A run you can do right now

`simulate.py` writes a library with a known answer, so this run scores itself. No data of
your own, about a minute.

```bash
python3 simulate.py --construct sCORE --out demo/ --cells 500 --clones 12 --umis-per-cell 10
scorer scan    --fastq-dir demo/
scorer extract --fastq-dir demo/ --construct sCORE --cell-whitelist demo/barcodes.tsv \
    --out demo/out
scorer assign  --counts demo/out.cb_clone_umi.tsv --out demo/out --matrix
python3 validate.py --truth demo/truth.json --assignment demo/out.clone_assignment.tsv
```

`validate.py` scores the calls against the truth table the simulator wrote; on a clean run
it reports an accuracy of 1.0 and recovers every clone.

**Run `scan` first, always.** It samples reads and reports which construct is present, how
the reads are laid out and how much of the barcode is readable. A verdict below a few per cent
means the construct, the orientation or the read layout is not what you think, and everything
downstream inherits that.

## The same five steps on your own data

Steps 1 to 3 run on a core install; step 4 needs `.[h5ad]` and step 5 `.[plots]`.

```bash
# 1. what is in there
scorer scan --fastq-dir /path/to/fastqs

# 2. reads -> per-(cell, clone) UMI counts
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

Calling is its own command, so thresholds can be retuned without re-reading the reads.
`attach` handles the `-1` suffix and any `sample_` prefix on `obs_names`, and labels cells
with no clone-barcode signal `no_signal`. `report` writes SVG, PDF and PNG at 600 dpi with
text kept as text; the functions in `scorer/plots.py` are importable if you want to restyle
them. With a construct of your own, add `--constructs my.json --construct myTag` to steps 1
and 2.

| file | contents |
|---|---|
| `*.cb_clone_umi.tsv` | one row per (cell, clone): `cell_barcode`, `clone_barcode`, `n_umi`, `n_read`. The only input `assign` reads |
| `*.clone_assignment.tsv` | one row per cell, with the full evidence rather than the verdict alone: `clone`, `call`, `top_barcode`, `top_umi`, `second_barcode`, `second_umi`, `total_umi`, `top_fraction`, `n_barcodes`, and `top_q` on the ambient path |
| `*.umi_matrix.tsv` | wide cell × clone UMI matrix (`--matrix`), skipped with a message past `--max-matrix-bytes` |
| `*.spatial_spots.tsv`, `*.spatial_qc.json` | the per-spot table and the three depth and tissue tests, from `spatial` |
| `*.extract_qc.json`, `*.assign_qc.json` | run parameters and QC counters |

Four counters account for most lost reads: `no_up_anchor` (no clone-barcode site in the read
at all: off-target product, primer dimer or plain cDNA), `bad_3p_anchor` and `no_down_anchor`
(no down-anchor after the barcode window, usually a wrong `barcode_len`),
`cell_bc_not_in_whitelist` and `cell_bc_uncorrectable` (a cell barcode matching no 10x
barcode after correction), and `clone_bc_unmatched` (a clone barcode absent from the
construct's whitelist). Every read is booked under the first step it failed and the counts sum
to the reads read ([the full list](INTERNALS.md#what-extraction-counts-as-a-failure)).

### Choosing a calling method

| `--method` | calls a cell when | use it for |
|---|---|---|
| `ambient` | exactly one clone is enriched over the near-empty-droplet background (FDR) | real 10x libraries; recommended whenever enough near-empty droplets exist |
| `dominance` | the top clone holds ≥ `--min-frac` and no runner-up reaches both `--min-umi` UMIs and `--multiplet-frac` | libraries with too few near-empty droplets (filtered or simulated) |
| `majority` | the top clone has more UMIs than the runner-up | negligible background only: it also calls droplets holding nothing but background |

`--method auto` is the default: ambient when the library has enough near-empty droplets to
estimate the background, dominance otherwise, with the choice and its reason in
`*.assign_qc.json`. Dominance was the default before, so pass `--method dominance` to
reproduce older runs; `scorer assign --help` lists every threshold and its default. The `call`
column reads `assigned`, `multiplet` (more than one clone enriched, or a runner-up over
`--multiplet-frac`), `not_enriched` (ambient), `ambiguous` (dominance: nothing reached
`--min-frac`), `low_umi` (the top barcode is below `--min-umi`) or `tie` (majority: two clones
share the top count).

**Plot the assignment rate against cell depth** before trusting dominance: bin
`*.clone_assignment.tsv` by `total_umi` and take the fraction called `assigned` in each bin.
If that fraction *falls* as cells get deeper, dominance is the wrong test, because every
droplet carries free-floating barcode transcript and a cell's profile converges on the ambient
profile the more you sequence it
([what that looked like on our libraries](INTERNALS.md#ambient-against-dominance-on-a-real-library)).
`assign` also warns when one clone holds 50% or more of the background, because such a clone
can rise at most 1/share times above it.

## Using your own construct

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

`down_anchor` is optional for `extract`, required for `ont-extract`. `whitelist` is `null`
for a degenerate barcode, or `{"label": "sequence"}` for a known set, in which case the clone
column holds the key itself, for example `3`, not the sequence; it also decides which
clone-barcode correction runs ([which](INTERNALS.md#error-correction)).

```bash
scorer scan --fastq-dir /path/to/fastqs --constructs my.json
scorer extract --fastq-dir /path/to/fastqs --constructs my.json --construct myTag \
    --cell-whitelist .../barcodes.tsv.gz --out results/sample1
```

`--constructs` works on `scan`, `extract`, `ont-scan`, `ont-extract` and `simulate.py`, and
replaces the bundled file rather than adding to it. `--construct` picks one entry and works on
all of those except `scan`, which always tests every entry it is given. After extraction the
only command that reads a construct definition is `report --construct`, and only when you pass
`--scan` with it.

- **Anchors are literal uppercase ACGT, and single-copy in your vector.** `N` and the other
  IUPAC codes match only themselves; a lowercase anchor matches nothing. A repeated anchor
  takes the wrong window, a short one matches random cDNA by chance, and if you scan two
  constructs together each one's anchors should be absent from the other's vector. 20 to 25 nt
  suits both paths.
- **`barcode_len` has to be exact.** `extract` takes a fixed window after the 5′ anchor and
  requires the 3′ anchor immediately after it, so a wrong length fails as `bad_3p_anchor`.
  Do not paper over a guess with `--no-3p-check`, which accepts a wrong length silently. A
  length that varies between clones is not supported.
- **Only the span between the two anchors is read.** If your construct has more than one
  variable region, check which one your amplicon covers.

**Check it before you sequence.** `simulate.py --constructs my.json --construct myTag --out
sim/` builds a synthetic library from your own definition; run it through `scan`, `extract`,
`assign` and `validate.py` as in the demo above. Add `--platform ont` for the long-read arm,
which writes one single-end FASTQ and so needs `ont-scan` and `ont-extract` in place of `scan`
and `extract`. [When something looks wrong](#when-something-looks-wrong) maps what you see to
the cause.

Copy either bundled entry in `scorer/constructs.json` as a template
([their anchors, lengths and read offsets](INTERNALS.md#the-two-bundled-constructs)); the extra
keys in them (`fixed_length`, `vector_positions`, `dialout_i7_index`) are read by no code. The
file is not validated, so a missing `barcode_len` or `up_anchor` raises a bare `KeyError`, and
a missing `down_anchor` does so on the `ont-` commands. The app's Custom form writes
degenerate constructs only, with anchors of at least 10 nt (5′) and 8 nt (3′); a whitelist has
to be a file.

## Nanopore (long reads)

One read carries the whole amplicon, in either orientation, with indel-heavy errors:

```
P5 - TruSeq Read1 - CB(16) - UMI(12) - polyT ... CLONE BARCODE ... Read2 - i7 - P7
```

Use `ont-scan` and `ont-extract` in place of `scan` and `extract`; `assign`, `report` and
`attach` are shared and need no changes. ONT writes one `barcodeNN` directory per sample into
`fastq_pass`, which is the sequencer's own sample index and has nothing to do with the clone
or cell barcode. Point `ont-scan` at one sample's directory.

```bash
scorer ont-scan    /path/to/fastq_pass/barcode01 --construct sCORE
scorer ont-extract /path/to/fastq_pass/barcode01 --construct sCORE \
    --cell-whitelist 3M-february-2018_TRU.txt.gz --out results/sample1
```

Everything here tolerates indels, which is the whole difference from the short-read path:
anchors match by edit distance (`--anchor-error`, default anchor length / 6) and are seeded on
exact k-mers, so 20 to 25 nt anchors are not optional; the clone barcode is the span *between*
them rather than a fixed window; the cell barcode is found by its polyT in whichever
orientation the read came off; UMIs are collapsed by edit distance. `down_anchor` is required
([the details](INTERNALS.md#error-correction)).

Cell barcodes are corrected against the whitelist in two stages, exact hits first and an
edit-distance search only for the reads that miss, which cannot correct a barcode onto one
that was never in the experiment ([how it is indexed](INTERNALS.md#how-cell-barcode-correction-is-indexed)).
`--no-cb-correct` keeps raw barcodes. With no whitelist at all, the fallback is de novo
clustering of the observed barcodes, which needs several reads per cell to have anything to
correct against; `ont-extract` warns when too many barcodes are singletons for it to work. To
pick the list, run `ont-extract` against a candidate and read `cb_whitelist_exact_fraction` in
the QC JSON; on our ONT test library:

| whitelist | chemistry | exact hits |
|---|---|---|
| **`3M-february-2018_TRU.txt.gz`** | **3′ v3 / v3.1** | **89.0%** |
| `3M-3pgex-may-2023_TRU.txt.gz` | 3′ v4 / GEM-X | 0.4% |
| `3M-5pgex-jan-2023.txt.gz` | 5′ v3 | 0.3% |
| `737K-august-2016.txt` | 3′ v2 | 1.2% |

## Gene-expression BAM (no enrichment library)

A transgene is in no reference genome, so `cellranger count` cannot place its reads: they end
up unplaced at the end of `possorted_genome_bam.bam`, still carrying the cell barcode and UMI
Cell Ranger corrected. `samtools view <bam> '*'` streams exactly those reads from the index,
which makes the unplaced section a barcode readout that costs no sequencing and no library.

```bash
scorer scan    --bam outs/possorted_genome_bam.bam
scorer extract --bam outs/possorted_genome_bam.bam --construct sCORE \
    --cell-whitelist 3M-february-2018_TRU.txt.gz --out results/from_gex
```

It needs `samtools` on the PATH and the `.bai` beside the BAM. Three things to know:

- **The BAM must be from `cellranger count`.** A sample-multiplexed `cellranger multi` run
  keeps these reads in `unassigned_alignments.bam`, so point `--bam` there instead. If no
  record carries both `CB` and `UB`, extraction stops and says so rather than writing an
  empty table; an unreadable or unindexed BAM is reported as that, not as the wrong input.
- **Only the unplaced section is read by default.** A barcode read that happens to align
  somewhere is missed, which on the library this was built for cost 10 of 182,257
  anchor-bearing reads (0.005%). `--bam-all-reads` scans every alignment, at the cost of
  reading the whole BAM.
- **Lengths come from the tags.** `--cb-len` and `--umi-len` are ignored here, because Cell
  Ranger writes `CB` and `UB` at the lengths of the chemistry it detected; a UMI cut short
  merges distinct molecules, one padded out splits a molecule across rows.

It is right about the cells it calls and misses most of the library: against a dial-out
enrichment of the same cells it called about a third of the cells and half the clones, biased
toward the abundant ones, and agreed on the clone wherever both readouts called one. Treat it
as a free cross-check on an enrichment, or a free first look at a library you have not
enriched, not as a replacement
([the full comparison](INTERNALS.md#how-good-the-readout-is-against-an-enrichment-library)).

Extraction also reports what sequencing the *same* library deeper could add:

```
barcode library: 1.86 reads per molecule, 75% of molecules seen, 1.33x left in it at infinite depth
```

Read the headroom as a floor, since the Poisson fit biases it down on a PCR-amplified library,
as `dispersion_caveat` in the JSON says; with `--max-reads` it describes the subsample rather
than the library and is flagged `subsample`. It often points the opposite way to intuition: the
free readout above was the more exhausted of the two libraries compared there
([the model](INTERNALS.md#saturation-and-why-extract-reports-it)).

## Spatial (10x Visium)

`scorer spatial` places clone detections on Visium spot coordinates and tests the map against
a sequencing-depth null. It needs `pip install 'scorer[h5ad,plots]'`.

```bash
scorer extract --r1 <R1> --r2 <R2> --construct sCORE \
    --cell-whitelist .../barcodes/visium-v1.txt --cb-len 16 --umi-len 12 \
    --out results/sample

scorer spatial --counts results/sample.cb_clone_umi.tsv \
    --h5ad sample.h5ad --coordinates .../visium-v1_coordinates.txt \
    --spot-whitelist .../visium-v1.txt --out results/sample
```

The cell whitelist is the Visium one, not the single-cell one; run `extract` against each
candidate and keep the version with the lowest `cell_bc_not_in_whitelist`. Pass all three
spot arguments: `--spot-whitelist` supplies the full array, so the spots missing from the
object are the off-tissue background; `--h5ad` carries per-spot depth and which spots are in
tissue, so both tests depend on it; `--coordinates` places the off-tissue spots, which a
tissue-filtered object does not hold. With `--coordinates` alone you get maps in array space
and neither test.

Spots vary ~25-fold in depth, so detections concentrate in deep spots for technical reasons.
`<out>.spatial_qc.json` carries three tests against that, `intissue_enrichment`, `depth_glm`
and `clone_clustering`. **Read `depth_glm` first: if its CI covers 1, the map is consistent
with being a redraw of the depth map**, and the command says so. `assign` is not part of this
path ([why, and what each test is worth](INTERNALS.md#spatial-maps-and-their-nulls)).

## The app

```bash
pip install 'scorer[app]'      # from a clone: pip install '.[app]'
scorer app
```

Four tabs: Input, Scan, Run, Merge. Point it at a FASTQ file or directory, a Nanopore
directory, or a BAM. A folder holding one `_R1` and one `_R2` FASTQ is read as Illumina and
anything else as Nanopore, and the detected platform is shown and can be changed, since the
three use different error correction. Pick or define a construct (Custom asks for a name, two
anchors and the barcode length), scan a subsample (50k reads by default), then launch the extraction as a
background job with a progress readout and a stop button. Give the Input tab your Cell Ranger
`barcodes/` directory and the Scan tab offers **Detect chemistry**, which reports the
exact-match fraction per candidate whitelist. The Run tab calls one clone per cell when
extraction finishes, pre-selecting a method by the `--method auto` rule and showing why; the
Merge tab previews how many `obs_names` match before writing an `.h5ad`. Error correction sits
in a collapsed panel at the recommended values for the detected platform, and a setting only
reaches the command when you change it. Every action runs a CLI command you could type
yourself, which the Run tab prints, shortened in the middle.

## When something looks wrong

| symptom | where to look |
|---|---|
| `scan` reports a few per cent or less | wrong construct, wrong orientation, or the barcode is not in this amplicon |
| anchors rejected before anything runs | an anchor is lowercase, or holds a non-ACGT character |
| `Nothing was extracted`, or `bad_3p_anchor` dominant | the 3′ anchor never follows the barcode window: usually `barcode_len` is wrong |
| fewer clones than you put in | anchors too short, so they match elsewhere too |
| most reads fail at `cell_bc_not_in_whitelist` | wrong 10x whitelist for the chemistry; compare candidates by `cell_bc_not_in_whitelist`, or by `cb_whitelist_exact_fraction` on the Nanopore path |
| almost every cell is `ambiguous` | high ambient load; try `assign --method ambient` |
| far more cells called than you loaded | calls are landing in empty droplets; compare against the cells your GEX run called |
| the assignment rate falls as cells get deeper | dominance on an ambient-heavy library; use `--method ambient` |
