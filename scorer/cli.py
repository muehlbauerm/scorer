#!/usr/bin/env python3
"""scorer -- assign lentiviral clone barcodes (sCORE N9 / FlexTrack) to 10x cell barcodes.

The dial-out PCR turns 10x cDNA into an amplicon whose two reads carry the two
halves of the answer:

    R1 : [ 10x cell barcode 16 nt ][ UMI 10-12 nt ][ polyT ... ]
    R2 : [ gene-specific primer 20 nt ][ constant ][ CLONE BARCODE ][ constant ... ]

so a read pair is one observation of "this GEM contained this clone barcode".
Counting distinct UMIs per (cell barcode, clone barcode) pair and taking the
dominant barcode per cell gives the clone assignment.

Subcommands
    scan     diagnose a FASTQ pair: which construct, where the anchors sit,
             read layout, orientation, barcode diversity. Run this first.
    extract  stream the full FASTQ pair into per-(cell, clone) UMI counts.
    assign   call one clone per cell from those counts, with QC.
    attach   write the assignment into an existing .h5ad as obs columns.

Positions are never hardcoded: the clone barcode is found by its flanking
anchors, so a primer that starts a base early or late does not silently shift
the extracted sequence.
"""
import argparse
import collections
import gzip
import io
import json
import math
import os
import re
import shutil
import threading
import subprocess
import sys
import webbrowser
import time

try:
    import regex  # fuzzy anchor matching
except ImportError:
    regex = None

from .ont import (BarcodeCorrector, CloneInformedCorrector,  # noqa: F401
                  OntParser, bounded_edit, directional_merge)

from scorer import __version__

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
BASES = "ACGT"


def rc(s):
    return s.translate(COMP)[::-1]


def log(msg):
    print(msg, file=sys.stderr, flush=True)


# --------------------------------------------------------------------------
# IO
# --------------------------------------------------------------------------

class InputBytes:
    """How far a reader has got through its input files, measured in bytes of the files.

    Counting reads up front would answer the same question only after a full extra pass over the
    input, which for a Nanopore run means decompressing tens of GB twice before any work starts.
    The offset in the (compressed) file is free: the decompressor reads its input from a
    descriptor this process opened, and a descriptor inherited by a child shares its offset, so
    lseek here reports where pigz has got to. The fraction tracks bytes, not reads; for long-read
    chunks of mixed length the two differ by the spread of read lengths, which evens out over a
    run.
    """

    def __init__(self):
        self.total = 0
        self._done = 0
        self._live = {}                # path -> (fd, size)

    def add(self, paths):
        self.total += sum(os.path.getsize(f) for f in paths)

    def opened(self, path, fd):
        self._live[path] = (fd, os.path.getsize(path))

    def closed(self, path):
        # called before the descriptor is closed, so it is never read after it could be reused
        fd_size = self._live.pop(path, None)
        if fd_size:
            self._done += fd_size[1]

    def fraction(self):
        if not self.total:
            return None
        pos = self._done
        for fd, size in self._live.values():
            try:
                pos += min(os.lseek(fd, 0, os.SEEK_CUR), size)
            except OSError:
                pass
        return min(pos / self.total, 1.0)


def open_reads(path, track=None):
    """Line iterator over a plain or gzipped FASTQ.

    Shelling out to `gzip -cd` is several times faster than the gzip module for
    the read volumes a dial-out library produces.
    """
    if not os.path.isfile(path):
        # A shell glob that matches nothing is passed through unexpanded, so the pattern itself
        # arrives here as a path. Without this the decompressor fails to stat it and the
        # truncation check below reports a corrupt file, sending the user after a transfer
        # problem that does not exist.
        raise SystemExit(
            f"{path}: no such file.\n"
            "If this looks like a glob rather than a filename, it matched nothing -- check the "
            "directory and the extension (.fastq.gz, .fastq).")
    try:
        raw = open(path, "rb")
    except OSError as e:
        raise SystemExit(f"{path} could not be read: {e}")
    if track is not None:
        track.opened(path, raw.fileno())
    if not path.lower().endswith((".gz", ".bgz")):
        return io.TextIOWrapper(raw, encoding="utf-8", errors="replace"), None
    for exe in ("pigz", "gzip"):
        if _which(exe):
            # The file goes in as stdin rather than by name, so its offset stays visible to
            # InputBytes. stderr is captured so a decompression failure can be reported to the
            # user: the message is one line, far below the pipe buffer, so reading it after
            # wait() is safe.
            p = subprocess.Popen([exe, "-cd"], stdin=raw, stdout=subprocess.PIPE,
                                 stderr=subprocess.PIPE)
            p._scorer_raw = raw        # closed with the reader, after the child has finished
            return io.TextIOWrapper(p.stdout, encoding="ascii", errors="replace"), p
    return io.TextIOWrapper(gzip.GzipFile(fileobj=raw), encoding="utf-8"), None


def close_reads(fh, proc, path, exhausted):
    """Close a reader and, if it ran to the end, insist the decompressor succeeded.

    A truncated .gz is the quiet failure that matters here. `gzip -cd` writes "unexpected end of
    file" to stderr and exits non-zero, but the reader simply sees the stream stop: before this
    check, a file cut off at 57% produced 57% of the reads, a normal-looking summary and exit 0.
    Half a run silently becoming the whole run is worse than a crash.

    `exhausted` distinguishes "the file ended" from "we stopped early", because --max-reads closes
    the pipe deliberately and the SIGPIPE that follows is not an error.
    """
    try:
        fh.close()
    except Exception:
        pass
    if proc is None:
        return
    raw = getattr(proc, "_scorer_raw", None)
    if raw is not None:
        try:
            raw.close()
        except Exception:
            pass
    if not exhausted:
        proc.terminate()
        try:
            proc.wait(timeout=5)
        except Exception:
            proc.kill()
        return
    err = b""
    try:
        if proc.stderr is not None:
            err = proc.stderr.read() or b""
    except Exception:
        pass
    code = proc.wait()
    for stream in (proc.stderr,):
        try:
            if stream is not None:
                stream.close()
        except Exception:
            pass
    if code in (0, 2):          # 2 is gzip's warning status (e.g. trailing garbage)
        return
    msg = err.decode("utf-8", "replace").strip() or f"decompressor exited {code}"
    if any(s in msg.lower() for s in ("no such file", "can't stat", "cannot stat",
                                      "permission denied", "is a directory")):
        # Not a damaged file: it was never opened. Saying "truncated" here would be a wrong
        # diagnosis, which is worse than no diagnosis.
        raise SystemExit(f"{path} could not be read: {msg}")
    raise SystemExit(
        f"{path} could not be read to the end: {msg}\n"
        "The file is truncated or corrupt. Any counts from a partial read would be silently "
        "incomplete, so nothing was written. Re-download or re-transfer it and run again.")


def _which(exe):
    # shutil.which, not a hand-rolled PATH walk: it applies PATHEXT, so `pigz`/`gzip` resolve to
    # pigz.exe/gzip.exe on Windows instead of silently falling through to the slow gzip module.
    return shutil.which(exe)


# diagnosis for the one outcome that looks like success but is not: nothing was found
_EMPTY_CAUSES = {
    "no_up_anchor": "the upstream anchor never matched -- usually the wrong --construct, or the "
                    "barcode is not in these reads at all",
    "no_down_anchor": "the upstream anchor matched but the downstream one did not -- check the "
                      "construct's barcode length and that the reads are long enough",
    "no_cell_barcode": "the clone barcode was found but no 10x cell barcode -- check --cb-len/"
                       "--umi-len and that R1 is really the barcode read",
    "bad_bc_len": "the span between the anchors was the wrong length -- wrong construct, or "
                  "indels in these reads",
}


def finish_extract(out_prefix, long_path, qc, rows, usable_fraction, failures, bam=None):
    """Print the QC, and refuse to call an empty extraction a success.

    Zero usable reads used to write a header-only table, print "Next: scorer assign" and exit 0.
    The user then ran assign on an empty file and got an empty result, with nothing anywhere saying
    the extraction had found nothing. The most common cause is simply the wrong --construct.
    """
    print(json.dumps(qc, indent=2))
    if rows == 0:
        try:
            os.remove(long_path)        # a header-only file reads like a result; do not leave one
        except OSError:
            pass
        top = max(failures.items(), key=lambda kv: kv[1])[0] if failures else None
        print(f"\nNothing was extracted: no read yielded both a clone barcode and a cell barcode.")
        if top:
            why = _EMPTY_CAUSES.get(top, "see the failure counts above")
            print(f"  Most reads failed at: {top} -- {why}.")
        how = (f"`scorer scan --bam {bam}`" if bam else
               "`scorer scan` (Illumina) or `scorer ont-scan` (Nanopore)")
        print(f"  Check with {how}, which reports "
              "what fraction of reads carry each anchor, before re-running extract.")
        print(f"  No counts file was written. The QC above is in {out_prefix}.extract_qc.json")
        return 1
    print(f"\nwrote {long_path}")
    print(f"      {out_prefix}.extract_qc.json")
    if usable_fraction < 0.001:
        print(f"  NOTE: only {usable_fraction:.4%} of reads were usable. That is the range an "
              "unenriched library sits in; if this was meant to be an enriched/dial-out library, "
              "check --construct and the scan output before trusting the result.")
    print(f"\nNext:  scorer assign --counts {long_path} --out {out_prefix}")
    return 0


BAM_UNPLACED = "*"          # samtools' name for the unplaced section at the end of a BAM


def require_samtools():
    """Fail with the install line, not a traceback, when --bam has no samtools to run.

    This has to be checked before the first Popen rather than caught around it: the readers are
    generators, so a FileNotFoundError raised inside one surfaces at the first `next()`, far from
    the call that could have explained it.
    """
    if shutil.which("samtools") is None:
        raise SystemExit(
            "--bam needs samtools on the PATH (conda install -c bioconda samtools, or "
            "brew install samtools). Nothing else in scorer requires it.")


def _bam_view(bam_path, all_reads, threads=1):
    """The samtools argv for one pass over a BAM's barcode reads.

    -F 0x900 on BOTH passes, not only the whole-file one: a region query returns every record at
    a position, secondary and supplementary alignments included, so a multi-mapped read in the
    unplaced section would otherwise be counted once per alignment.
    """
    view = ["view", "-@", str(max(1, threads - 1)), "-F", "0x900", bam_path]
    return view if all_reads else view + [BAM_UNPLACED]


def _bam_failed(bam_path, rc, err, all_reads):
    """The SystemExit for a samtools pass that did not succeed, with the cause named.

    The index case is worth separating because it is the common one and the fix is one command.
    Everything else is reported verbatim: a wrong guess here used to send users to re-run
    cellranger when all they needed was `samtools index`.
    """
    hint = ""
    low = err.lower()
    if not all_reads and ("index" in low or "specify region" in low or "random alignment" in low):
        hint = (f"\n  Reading only the unplaced section needs the BAM index; expected "
                f"{bam_path}.bai or {bam_path[:-4] + '.bai' if bam_path.endswith('.bam') else '<bam>.bai'}"
                f".\n  Run `samtools index {bam_path}`, or pass --bam-all-reads to stream the "
                "whole file instead.")
    return SystemExit(f"samtools view failed on {bam_path} (exit {rc}): "
                      f"{err or '(no message)'}{hint}")


def bam_unplaced_count(bam_path):
    """Reads in the unplaced section, from the index. Exact, and free: no pass over the file."""
    r = subprocess.run(["samtools", "idxstats", bam_path], capture_output=True, text=True)
    if r.returncode != 0:
        return None
    for line in r.stdout.splitlines():
        f = line.split("\t")
        if f and f[0] == BAM_UNPLACED and len(f) >= 4:
            return int(f[3])
    return None


def bam_records(bam_path, limit=None, all_reads=False, threads=4, fail=None):
    """Yield (name, cb+umi, seq) for a Cell Ranger BAM, so extract reads it like a FASTQ pair.

    A transgene is in no reference genome, so `cellranger count` cannot place its reads: they end
    up UNPLACED at the end of possorted_genome_bam.bam, still carrying the cell barcode (CB) and
    UMI (UB) that Cell Ranger has already corrected against its own whitelist and base qualities.
    `samtools view <bam> '*'` streams exactly those reads from the index, which makes the unplaced
    section the barcode library -- no realignment, no extra sequencing, no second library.

    Reads lacking either corrected tag are dropped and counted. CR/UR hold the raw barcode and
    Cell Ranger declines to correct some of them; a read it would not trust is not one to keep.

    Two limits worth knowing. A read that happens to align somewhere is not in the unplaced
    section, so --bam-all-reads scans every alignment instead; on the PDX library this moved 10
    reads out of 182,257 carrying the anchor (0.005%), so the default is almost always right. And
    in a sample-multiplexed `cellranger multi` run the reads are in unassigned_alignments.bam, not
    in possorted_genome_bam.bam, so point --bam at that file.
    """
    if fail is None:
        fail = collections.Counter()
    require_samtools()
    p = subprocess.Popen(["samtools", *_bam_view(bam_path, all_reads, threads)],
                         stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                         text=True, bufsize=1 << 20)
    # samtools' stderr has to be drained WHILE stdout is being read. htslib emits a warning per
    # malformed record, and on a pipe nobody is reading, the child blocks in write() once 64 KiB
    # have accumulated -- it then stops producing stdout and both sides wait on each other, with
    # no timeout. A thread reading it to a list costs nothing and cannot deadlock.
    errbuf = []
    draino = threading.Thread(target=lambda: errbuf.append(p.stderr.read()), daemon=True)
    draino.start()
    n = seen = 0
    stopped_early = False
    try:
        for line in p.stdout:
            if line.startswith("@"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 11:
                continue
            # the limit counts records READ, as it counts pairs read on the FASTQ path. Counting
            # only the records that survive the tag check would let read_pairs overshoot the cap
            # by however many untagged reads were skipped.
            seen += 1
            cb = ub = None
            for tag in f[11:]:
                if tag.startswith("CB:Z:"):
                    cb = tag[5:]
                elif tag.startswith("UB:Z:"):
                    ub = tag[5:]
                if cb and ub:
                    break
            if cb is None or ub is None:
                fail["bam_no_corrected_cell_barcode" if cb is None
                     else "bam_no_corrected_umi"] += 1
                if limit and seen >= limit:
                    stopped_early = True
                    break
                continue
            n += 1
            # Cell Ranger suffixes the GEM well ("-1"); the whitelist carries bare barcodes
            yield f"r{n}", cb.split("-")[0] + ub, f[9].upper()
            if limit and seen >= limit:
                stopped_early = True
                break
    except GeneratorExit:
        # the consumer stopped iterating; killing the child is the only way to end its write
        stopped_early = True
        p.kill()
        raise
    finally:
        if stopped_early:
            p.kill()
        if p.stdout:
            p.stdout.close()
        draino.join(timeout=5)
        err = (errbuf[0] or "").strip() if errbuf else ""
        if p.stderr:
            p.stderr.close()
        rc = p.wait()
        # a stream we stopped ourselves ends in SIGPIPE or SIGKILL; that is us, not a failure
        if rc != 0 and not stopped_early:
            raise _bam_failed(bam_path, rc, err, all_reads)


def bam_tag_lengths(bam_path, all_reads=False, sample=2000, scan_cap=5_000_000):
    """Cell barcode and UMI lengths, read off the tags rather than assumed.

    10x chemistries differ in UMI length (10 nt on 3' v2, 12 on v3 and 5'), and Cell Ranger
    writes whichever it detected. Guessing here is not a rounding error: a UMI cut short merges
    distinct molecules, and one padded out splits one molecule across several rows.

    It keeps reading until `sample` tagged records have been seen rather than sampling a fixed
    prefix: the head of an unplaced section can be untagged for a long stretch, and a prefix rule
    rejected libraries that were full of tagged reads a few thousand records further in.
    `scan_cap` bounds the search so a genuinely untagged file still ends in an error.
    """
    require_samtools()
    cb = collections.Counter()
    ub = collections.Counter()
    # bam_records concatenates the two tags, so read them here rather than through it
    pr = subprocess.Popen(["samtools", *_bam_view(bam_path, all_reads)],
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                          text=True, bufsize=1 << 20)
    errbuf = []
    draino = threading.Thread(target=lambda: errbuf.append(pr.stderr.read()), daemon=True)
    draino.start()
    seen = both = 0
    try:
        for line in pr.stdout:
            if line.startswith("@"):
                continue
            seen += 1
            c = u = None
            for tag in line.rstrip("\n").split("\t")[11:]:
                if tag.startswith("CB:Z:"):
                    c = len(tag[5:].split("-")[0])
                elif tag.startswith("UB:Z:"):
                    u = len(tag[5:])
            if c is not None and u is not None:
                cb[c] += 1
                ub[u] += 1
                both += 1
                if both >= sample:
                    break
            if seen >= scan_cap:
                break
    finally:
        pr.kill()                      # we always stop this pass early; do not wait on the child
        if pr.stdout:
            pr.stdout.close()
        draino.join(timeout=5)
        err = (errbuf[0] or "").strip() if errbuf else ""
        if pr.stderr:
            pr.stderr.close()
        rc = pr.wait()
    if not both:
        # distinguish "samtools could not read it" from "it holds no tagged reads". Reporting the
        # second for the first used to send users to re-run cellranger over `samtools index`.
        if rc not in (0, -9, -13) or err:
            raise _bam_failed(bam_path, rc, err, all_reads)
        where = "the file" if all_reads else "its unplaced section"
        extra = "" if all_reads else (" If the barcode reads align somewhere in this library, "
                                      "pass --bam-all-reads to scan every alignment.")
        raise SystemExit(
            f"{bam_path}: no record in {where} carries both CB and UB "
            f"(looked at {seen:,}). Either this is not Cell Ranger output, or the transgene "
            f"reads are elsewhere: a `cellranger multi` run keeps them in "
            f"unassigned_alignments.bam.{extra}")
    return cb.most_common(1)[0][0], ub.most_common(1)[0][0]


def saturation(total_reads, total_umis, subsample=False):
    """What a barcode library has left, from its reads per observed molecule.

    If reads per molecule are Poisson(lambda), a molecule is seen with probability 1 - exp(-lambda)
    and the mean reads per OBSERVED molecule is lambda / (1 - exp(-lambda)). Solving that for
    lambda gives the share of molecules already seen, and so how much sequencing the SAME library
    deeper could add. It is the number that decides deeper-vs-enrich, and it points the opposite
    way to intuition often enough to be worth printing: a gene-expression BAM read for barcodes
    sat at 1.86 reads per molecule, 75% seen and only 1.33x left, while the dial-out library it
    was being compared against sat at 1.19, 31% seen and 3.3x left. The free readout was the
    exhausted one.

    Read the headroom as a FLOOR, not a ceiling. The single-lambda fit assumes every molecule is
    sequenced at the same rate, and a PCR-amplified library is overdispersed. Because
    lambda/(1-exp(-lambda)) is convex, uneven coverage pushes reads per observed molecule up, so
    the fit returns too large a lambda and too high a detected fraction: on a Gamma(0.5) mixture
    with the same mean, a library 49% detected (2.05x left) reports as 93% detected (1.07x left).
    The error runs one way, toward calling a library more exhausted than it is, which is the safe
    direction for a decision to sequence deeper but means a low headroom here is evidence and a
    high one is a lower bound. `dispersion_caveat` in the output says so.

    Returns None when there is nothing to solve. Near 1 read per molecule the fit is degenerate
    (every molecule seen once is consistent with any number unseen), so that is reported as
    unbounded rather than as a large number.
    """
    if total_umis <= 0 or total_reads < total_umis:
        return None
    m = total_reads / total_umis
    out = {"reads_per_observed_umi": round(m, 3)}
    if subsample:
        out["subsample"] = True
        out["subsample_note"] = ("computed on the reads --max-reads allowed through, not on the "
                                 "library: reads per molecule fall toward 1 as depth falls, so "
                                 "this overstates what is left. Re-run without --max-reads.")
    if m < 1.02:
        out.update(detected_fraction=None, headroom_x=None,
                   note="about one read per molecule: the library is barely sampled and what it "
                        "still holds cannot be estimated from this. Sequence it deeper.")
        return out
    # bisect lambda/(1-exp(-lambda)) = m. The function is increasing and approaches lambda from
    # above, so lambda < m always: m itself is a valid upper bracket at any depth. A fixed cap
    # here used to clamp lambda silently on a deeply sequenced library.
    lo, hi = 1e-9, max(2.0, m)
    for _ in range(200):
        mid = (lo + hi) / 2
        if mid > 700:                                  # exp(-mid) is 0 to machine precision
            hi = mid
            continue
        if mid / (1 - math.exp(-mid)) < m:
            lo = mid
        else:
            hi = mid
    lam = (lo + hi) / 2
    p1 = 1 - math.exp(-lam) if lam < 700 else 1.0
    out.update(lambda_reads_per_molecule=round(lam, 4),
               detected_fraction=round(p1, 4),
               umis_at_infinite_depth=int(round(total_umis / p1)),
               headroom_x=round(1 / p1, 2),
               dispersion_caveat="a Poisson fit, so this is a FLOOR on what is left: uneven "
                                 "per-molecule coverage biases the detected fraction up and the "
                                 "headroom down",
               note="what sequencing THIS library deeper could add; a cell still needs enough "
                    "molecules to be called, so the gain in called cells is smaller")
    return out


def fastq_pairs(r1_path, r2_path, limit=None, track=None):
    """Yield (name, seq1, seq2) for each read pair."""
    if track is not None:
        track.add([r1_path, r2_path])
    f1, p1 = open_reads(r1_path, track)
    f2, p2 = open_reads(r2_path, track)
    try:
        n = 0
        exhausted = False
        while True:
            h1 = f1.readline()
            if not h1:
                exhausted = True
                break
            s1 = f1.readline().strip().upper()
            plus1, q1 = f1.readline(), f1.readline()
            h2 = f2.readline()
            if not h2:
                raise SystemExit("R2 ended before R1 -- the files are not a matched pair.")
            s2 = f2.readline().strip().upper()
            plus2, q2 = f2.readline(), f2.readline()
            # a record is 4 lines; a missing 4th means the file stops mid-record, which a plain
            # (uncompressed) truncation produces and no decompressor exit code would catch
            if not q1 or not q2:
                raise SystemExit(
                    f"{r1_path if not q1 else r2_path} ends in the middle of a read "
                    f"(record {n + 1} is incomplete). The file is truncated; nothing was written.")
            yield h1[1:].split()[0], s1, s2
            n += 1
            if limit and n >= limit:
                break
    finally:
        if track is not None:
            track.closed(r1_path)
            track.closed(r2_path)
        close_reads(f1, p1, r1_path, exhausted)
        close_reads(f2, p2, r2_path, exhausted)


def find_fastqs(path, r1_hint=None, r2_hint=None):
    """Resolve a directory of Illumina FASTQs into an (R1, R2) pair."""
    if r1_hint and r2_hint:
        return r1_hint, r2_hint
    if os.path.isfile(path):
        raise SystemExit("Pass the directory holding the FASTQs, or both --r1 and --r2.")
    files = sorted(os.listdir(path))
    # Match on the extension, not on ".fastq" appearing anywhere: a delivery that
    # ships `..._R1.fastq.gz.md5sum` alongside the reads otherwise looks like two
    # R1 files and this raises instead of resolving.
    def _is_fastq(f):
        return f.lower().endswith((".fastq", ".fq", ".fastq.gz", ".fq.gz"))

    r1 = [f for f in files if re.search(r"_R1[._]", f) and _is_fastq(f)]
    r2 = [f for f in files if re.search(r"_R2[._]", f) and _is_fastq(f)]
    if len(r1) != 1 or len(r2) != 1:
        raise SystemExit(
            f"Expected exactly one R1 and one R2 in {path}; found R1={r1} R2={r2}. "
            "Pass --r1/--r2 explicitly, or concatenate lanes first."
        )
    return os.path.join(path, r1[0]), os.path.join(path, r2[0])


def _read_composition(reads_per):
    """Share of reads per clone. Keys may be (cell, clone) tuples or bare clones."""
    tot = collections.Counter()
    for k, v in reads_per.items():
        tot[k[1] if isinstance(k, tuple) else k] += v
    n = sum(tot.values()) or 1
    return {c: v / n for c, v in tot.items()}


def _topn(comp, n=20):
    return sorted(comp.items(), key=lambda kv: -kv[1])[:n]


def _write_json(obj, path):
    """Persist a report next to the human-readable output.

    The scan commands print everything they know; without this the numbers can
    only be recovered by re-parsing stdout, which the GUI would otherwise have
    to do to draw its plots.
    """
    os.makedirs(os.path.dirname(os.path.abspath(path)) or ".", exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=2)
    log(f"wrote {path}")


def load_constructs(path=None):
    with open(path or os.path.join(HERE, "constructs.json"), encoding="utf-8") as fh:
        return json.load(fh)


# --------------------------------------------------------------------------
# Anchor matching
# --------------------------------------------------------------------------

class Anchor:
    """Locate a constant flank, exactly where possible and fuzzily when not.

    Only substitutions are allowed. Illumina errors are overwhelmingly
    substitutions, and permitting indels here would let a match slide the
    barcode window by a base, which is silent and unrecoverable downstream.
    """

    def __init__(self, seq, max_mismatch=2):
        self.seq = seq
        self.max_mismatch = max_mismatch
        self._fuzzy = None
        self._blocks = ()
        if max_mismatch > 0:
            if regex is None:
                raise SystemExit(
                    "Fuzzy anchor matching needs the `regex` package "
                    "(pip install regex), or run with --anchor-mismatch 0."
                )
            self._fuzzy = regex.compile(f"(?:{seq}){{s<={max_mismatch}}}", regex.BESTMATCH)
            # Pigeonhole prefilter. Split the anchor into max_mismatch+1 disjoint
            # blocks: with at most that many substitutions, one block must survive
            # intact, so a read where none appears cannot match and never needs the
            # regex. This is exact -- it discards only reads the regex would also
            # reject -- and it is what makes a real library tractable. On a target
            # this rare essentially every read misses, so without the gate every
            # read pays for a full fuzzy scan in each orientation: 40k reads/s
            # against 239k with it.
            n = max_mismatch + 1
            step = len(seq) // n
            self._blocks = tuple(
                seq[i * step:(i + 1) * step if i < n - 1 else len(seq)]
                for i in range(n)
            )

    def find(self, read):
        i = read.find(self.seq)
        if i >= 0:
            return i, i + len(self.seq), 0
        if self._fuzzy is None:
            return None
        if self._blocks and not any(b in read for b in self._blocks):
            return None
        m = self._fuzzy.search(read)
        if not m:
            return None
        return m.start(), m.end(), sum(m.fuzzy_counts)


def hamming_le(a, b, k):
    if len(a) != len(b):
        return False
    d = 0
    for x, y in zip(a, b):
        if x != y:
            d += 1
            if d > k:
                return False
    return True


# --------------------------------------------------------------------------
# Extraction
# --------------------------------------------------------------------------

class Extractor:
    """Pull the clone barcode out of one read."""

    def __init__(self, name, cfg, anchor_mismatch=2, require_3p=True, min_bc_len=None):
        self.name = name
        self.bc_len = cfg["barcode_len"]
        self.up = Anchor(cfg["up_anchor"], anchor_mismatch)
        self.down = Anchor(cfg["down_anchor"], anchor_mismatch) if cfg.get("down_anchor") else None
        self.require_3p = require_3p and self.down is not None
        wl = cfg.get("whitelist")
        self.whitelist = dict(wl) if wl else None
        self.wl_by_seq = {v: k for k, v in self.whitelist.items()} if self.whitelist else None
        # A degenerate barcode is only meaningful at full length. A whitelisted one
        # can be identified from a prefix, which matters because R2 is routinely
        # shorter than the variable block it reads into: the shortest prefix that
        # separates every whitelist entry, plus margin for sequencing error.
        self.unique_prefix = self._unique_prefix_len() if self.whitelist else None
        default_min = (min(self.bc_len, self.unique_prefix + 8) if self.whitelist
                       else self.bc_len)
        self.min_bc_len = min_bc_len or default_min

    def _unique_prefix_len(self):
        vals = list(self.whitelist.values())
        for n in range(1, min(len(v) for v in vals) + 1):
            if len({v[:n] for v in vals}) == len(vals):
                return n
        return self.bc_len

    def from_read(self, read):
        """Return (barcode, status). status is 'ok' or a reason for failure."""
        hit = self.up.find(read)
        if hit is None:
            return None, "no_up_anchor"
        _, up_end, _ = hit
        bc = read[up_end:up_end + self.bc_len]
        if len(bc) < self.min_bc_len:
            return None, "read_too_short"
        if "N" in bc:
            return None, "n_in_barcode"
        if self.require_3p and len(bc) == self.bc_len:
            tail = read[up_end + self.bc_len:]
            d = self.down.find(tail[:len(self.down.seq) + 4])
            if d is None or d[0] != 0:
                return None, "bad_3p_anchor"
        return bc, "ok"

    def search(self, r2, both_orientations=True):
        """Try R2 forward, then its reverse complement."""
        bc, status = self.from_read(r2)
        if bc:
            return bc, "fwd", status
        if both_orientations:
            bc2, status2 = self.from_read(rc(r2))
            if bc2:
                return bc2, "rev", status2
        return None, None, status

    def resolve(self, bc):
        """Map an observed barcode onto the whitelist, if there is one."""
        if self.whitelist is None:
            return bc, "denovo"
        if len(bc) == self.bc_len:
            hit = self.wl_by_seq.get(bc)
            if hit:
                return hit, "exact"
        # partial read: a prefix is enough when the set is small and distinct
        cands = [k for k, v in self.whitelist.items() if v.startswith(bc)]
        if len(cands) == 1:
            return cands[0], "prefix"
        # Tolerate sequencing error in proportion to how much barcode was read.
        # Whitelist entries differ at roughly three quarters of their positions,
        # so a generous threshold is still safe as long as the hit is unique.
        k = max(1, round(len(bc) * 0.06))
        near = [key for key, v in self.whitelist.items()
                if hamming_le(bc, v[:len(bc)], k)]
        if len(near) == 1:
            return near[0], "fuzzy"
        return None, "unmatched"


# --------------------------------------------------------------------------
# Cell barcode handling
# --------------------------------------------------------------------------

def _bare_barcode(x):
    """Strip a 10x/Visium `-1` suffix and any `sample_` prefix.

    Three call sites need this to agree exactly -- the whitelist loader, `attach`, and
    `spatial` -- so it lives in one place rather than being re-derived at each.
    """
    return str(x).split("-")[0].split("_")[-1]


def load_cell_whitelist(path):
    """Read a Cell Ranger barcodes.tsv(.gz), stripping the -1 GEM-well suffix."""
    if path is None:
        return None
    fh, p = open_reads(path)
    try:
        out = set()
        for line in fh:
            b = line.split()[0].split("-")[0] if line.strip() else ""
            if b:
                out.add(b)
    finally:
        fh.close()
        if p:
            p.terminate()
    return out


def correct_cb(cb, whitelist, cache):
    """Exact match, else the unique Hamming-1 neighbour in the whitelist.

    Cell Ranger weights candidates by base quality and prior abundance; requiring
    the 1-mismatch neighbour to be unique is the standard approximation and
    discards the rare ambiguous case rather than guessing.
    """
    if whitelist is None:
        return cb
    if cb in whitelist:
        return cb
    hit = cache.get(cb, False)
    if hit is not False:
        return hit
    found = None
    for i, orig in enumerate(cb):
        for b in BASES:
            if b == orig:
                continue
            cand = cb[:i] + b + cb[i + 1:]
            if cand in whitelist:
                if found is not None and found != cand:
                    cache[cb] = None
                    return None
                found = cand
    cache[cb] = found
    return found


# --------------------------------------------------------------------------
# scan
# --------------------------------------------------------------------------

def cmd_scan(args):
    bam_path = getattr(args, "bam", None)
    r1_path = r2_path = None
    if bam_path:
        if args.r1 or args.r2:
            raise SystemExit("--bam reads one file; pass either --bam or --r1/--r2, not both.")
        if not os.path.exists(bam_path):
            raise SystemExit(f"--bam: no such file {bam_path}")
        log(f"BAM: {bam_path}\nsampling {args.n:,} reads from "
            + ("every alignment" if args.bam_all_reads else "the unplaced section") + "\n")
    else:
        r1_path, r2_path = find_fastqs(args.fastq_dir, args.r1, args.r2)
        log(f"R1: {r1_path}\nR2: {r2_path}\nsampling {args.n:,} read pairs\n")
    constructs = load_constructs(args.constructs)

    len1 = collections.Counter()
    len2 = collections.Counter()
    stats = {}
    for name, cfg in constructs.items():
        stats[name] = dict(
            ex=Extractor(name, cfg, args.anchor_mismatch, require_3p=False),
            r2_fwd=0, r2_rev=0, r1_any=0, offsets=collections.Counter(),
            bcs=collections.Counter(), tail_ok=0, tail_bad=0, reasons=collections.Counter())

    n = 0
    source = (bam_records(bam_path, limit=args.n, all_reads=args.bam_all_reads) if bam_path
              else fastq_pairs(r1_path, r2_path, limit=args.n))
    for _, s1, s2 in source:
        n += 1
        len1[len(s1)] += 1
        len2[len(s2)] += 1
        for name, st in stats.items():
            ex = st["ex"]
            hit = ex.up.find(s2)
            if hit:
                st["r2_fwd"] += 1
                st["offsets"][hit[0]] += 1
                bc, why = ex.from_read(s2)
                st["reasons"][why] += 1
                if bc:
                    st["bcs"][bc] += 1
                    if ex.down is not None:
                        tail = s2[hit[1] + ex.bc_len:]
                        d = ex.down.find(tail[:len(ex.down.seq) + 4])
                        st["tail_ok" if (d and d[0] == 0) else "tail_bad"] += 1
                continue
            if ex.up.find(rc(s2)):
                st["r2_rev"] += 1
                continue
            if ex.up.find(s1) or ex.up.find(rc(s1)):
                st["r1_any"] += 1

    if n == 0:
        raise SystemExit("No reads found.")

    print(f"{'reads sampled' if bam_path else 'read pairs sampled':<24} {n:,}")
    print(f"R1 length (modal)        {len1.most_common(1)[0][0]} nt   {dict(len1.most_common(3))}")
    print(f"R2 length (modal)        {len2.most_common(1)[0][0]} nt   {dict(len2.most_common(3))}")
    r1len = len1.most_common(1)[0][0]
    chem = {28: "10x v3 / 5' v2  (CB 16 + UMI 12)", 26: "10x 3' v2  (CB 16 + UMI 10)"}
    guess = next((v for k, v in chem.items() if r1len >= k), None)
    print(f"inferred R1 layout       {guess or 'UNRECOGNISED -- set --cb-len/--umi-len by hand'}")
    print()

    verdict = []
    for name, st in stats.items():
        ex = st["ex"]
        tot = st["r2_fwd"] + st["r2_rev"] + st["r1_any"]
        pct = 100.0 * st["r2_fwd"] / n
        print(f"--- {name} " + "-" * (58 - len(name)))
        print(f"  up anchor              {ex.up.seq}")
        print(f"  barcode length         {ex.bc_len} nt"
              f"{'   (whitelist of %d)' % len(ex.whitelist) if ex.whitelist else '   (degenerate)'}")
        print(f"  anchor in R2 forward   {st['r2_fwd']:>9,}  ({pct:5.2f}% of pairs)")
        print(f"  anchor in R2 revcomp   {st['r2_rev']:>9,}")
        print(f"  anchor in R1 (either)  {st['r1_any']:>9,}"
              + ("   <-- R1/R2 may be swapped" if st["r1_any"] > st["r2_fwd"] and tot else ""))
        if st["r2_fwd"]:
            off = st["offsets"].most_common(3)
            print(f"  anchor start in R2     {', '.join(f'{k} nt: {v:,}' for k, v in off)}")
            avail = len2.most_common(1)[0][0] - (off[0][0] + len(ex.up.seq))
            note = ""
            if avail < ex.bc_len:
                note = (f"   <-- R2 truncates the barcode; "
                        + (f"{ex.unique_prefix} nt separates the whitelist, so this is enough"
                           if ex.whitelist and avail >= ex.unique_prefix
                           else "TOO SHORT, sequence R2 longer"))
            print(f"  barcode nt readable    {max(avail, 0)} of {ex.bc_len}{note}")
            ok, bad = st["tail_ok"], st["tail_bad"]
            if ex.down is not None and avail >= ex.bc_len and ok + bad:
                print(f"  3' anchor confirms     {ok:,} / {ok + bad:,} "
                      f"({100.0 * ok / (ok + bad):.1f}%)")
            print(f"  parse outcome          {dict(st['reasons'].most_common())}")
            uniq = len(st["bcs"])
            top = st["bcs"].most_common(args.top)
            print(f"  distinct barcodes      {uniq:,}")
            print(f"  top {len(top)}:")
            for b, c in top:
                lbl = ""
                if ex.whitelist:
                    hit, how = ex.resolve(b)
                    lbl = f"   -> {name}-{hit} ({how})" if hit else "   -> unmatched"
                print(f"      {c:>8,}  {100.0*c/sum(st['bcs'].values()):5.2f}%  "
                      f"{b[:60]}{'...' if len(b) > 60 else ''}{lbl}")
        print()
        if pct >= args.min_pct:
            verdict.append((name, pct))

    print("=" * 68)
    if not verdict:
        why = ("Either this library carries no such transgene, the barcode reads align "
               "somewhere (try --bam-all-reads), or the construct is not in constructs.json."
               if bam_path else
               "Either this is not a dial-out library, R1/R2 are swapped, or the construct is "
               "not in constructs.json.")
        print(f"VERDICT: no construct detected above {args.min_pct}% of reads. {why}")
    else:
        unit = "reads" if bam_path else "read pairs"
        for name, pct in sorted(verdict, key=lambda x: -x[1]):
            print(f"VERDICT: {name} detected in {pct:.2f}% of {unit}.")
        where = (f"--bam {bam_path}" if bam_path else f"--fastq-dir {args.fastq_dir}")
        print(f"\nNext:  scorer extract {where} "
              f"--construct {verdict[0][0]} --out <prefix>")

    if args.json:
        report = {
            # read_pairs_scanned keeps its name on every path: the app and report read it, and
            # a BAM record carries both ends of the molecule just as a pair does
            "platform": "bam" if bam_path else "illumina",
            "r1": r1_path, "r2": r2_path, "bam": bam_path,
            "read_pairs_scanned": n,
            "r1_length_bins": {str(k): v for k, v in sorted(len1.items())},
            "r2_length_bins": {str(k): v for k, v in sorted(len2.items())},
            "constructs": {
                name: {
                    "barcode_len": st["ex"].bc_len,
                    "anchor_r2_forward": st["r2_fwd"],
                    "anchor_r2_revcomp": st["r2_rev"],
                    "anchor_in_r1": st["r1_any"],
                    "anchor_offsets": {str(k): v for k, v in sorted(st["offsets"].items())},
                    "failures": dict(st["reasons"].most_common()),
                    "distinct_clone_barcodes": len(st["bcs"]),
                    "top_clone_barcodes": st["bcs"].most_common(args.top),
                }
                for name, st in stats.items()
            },
            "verdict": {name: round(pct, 4) for name, pct in verdict},
        }
        _write_json(report, args.json)
    return 0


# --------------------------------------------------------------------------
# extract
# --------------------------------------------------------------------------

def collapse_umis(umis):
    """Adjacency-collapse UMIs within one (cell, clone) group.

    A UMI one substitution away from a strictly more abundant UMI in the same
    group is almost always a sequencing error off that UMI, not an independent
    capture, and counting both inflates the evidence for the clone.
    """
    if len(umis) < 2:
        return len(umis)
    order = sorted(umis, key=lambda u: (-umis[u], u))
    absorbed = set()
    for i, u in enumerate(order):
        if u in absorbed:
            continue
        for v in order[i + 1:]:
            if v in absorbed or umis[v] >= umis[u]:
                continue
            if hamming_le(u, v, 1):
                absorbed.add(v)
    return len(order) - len(absorbed)


AMBIENT_RELIABLE_MAX_UMI = 10
# A clone above this share of the background cannot rise far above it: its cells are rarely called
# by the ambient test, and dominance / majority call it in droplets that hold only background.
BACKGROUND_DOMINANT_SHARE = 0.5
METHODS = ("dominance", "ambient", "majority")


def collapse_umis_edit(umis, max_dist=1):
    """Adjacency-collapse UMIs within one (cell, clone) group, tolerating indels.

    The Nanopore counterpart of collapse_umis. Nanopore errors are mostly insertions and
    deletions, and the UMI here is whatever follows the first cb_len bases of the
    cell-barcode block, so its length varies; Hamming distance cannot compare 11 nt with
    12 nt. The rule is otherwise the same: a UMI within max_dist edits of a strictly more
    abundant UMI in the same group is folded into it. Two UMIs seen equally often are
    both kept, because nothing says which one is the error.
    """
    if len(umis) < 2:
        return len(umis)
    order = sorted(umis, key=lambda u: (-umis[u], u))
    absorbed = set()
    for i, u in enumerate(order):
        if u in absorbed:
            continue
        cu, lu = umis[u], len(u)
        for v in order[i + 1:]:
            if v in absorbed or umis[v] >= cu or abs(len(v) - lu) > max_dist:
                continue
            if bounded_edit(u, v, max_dist) <= max_dist:
                absorbed.add(v)
    return len(order) - len(absorbed)


def merge_clone_barcodes(counts, ratio, max_len=32):
    """Fold a rare barcode into a much more abundant Hamming-1 neighbour.

    Only for de novo (degenerate) barcodes: with an N9 there are 262,144
    possibilities, so a one-base sequencing error lands on a sequence that
    looks like a legitimate new clone. Requiring the neighbour to be `ratio`
    times more abundant keeps genuinely distinct clones apart.
    """
    if not counts:
        return {}
    lengths = {len(b) for b in counts}
    if len(lengths) != 1 or lengths.pop() > max_len:
        return {b: b for b in counts}
    order = sorted(counts, key=lambda b: (-counts[b], b))
    rank = {b: i for i, b in enumerate(order)}
    mapping = {}
    for b in reversed(order):
        best, best_n = None, 0
        for i, orig in enumerate(b):
            for x in BASES:
                if x == orig:
                    continue
                cand = b[:i] + x + b[i + 1:]
                n = counts.get(cand)
                if n and n >= counts[b] * ratio and rank[cand] < rank[b] and n > best_n:
                    best, best_n = cand, n
        mapping[b] = best if best else b
    # follow chains to their root
    for b in order:
        seen, cur = {b}, mapping[b]
        while mapping.get(cur, cur) != cur and cur not in seen:
            seen.add(cur)
            cur = mapping[cur]
        mapping[b] = cur
    return mapping


def cmd_extract(args):
    bam_path = getattr(args, "bam", None)
    r1_path = r2_path = None
    if bam_path:
        if args.r1 or args.r2:
            raise SystemExit("--bam reads one file; pass either --bam or --r1/--r2, not both.")
        if not os.path.exists(bam_path):
            raise SystemExit(f"--bam: no such file {bam_path}")
    else:
        if getattr(args, "bam_all_reads", False):
            raise SystemExit("--bam-all-reads only means anything with --bam.")
        r1_path, r2_path = find_fastqs(args.fastq_dir, args.r1, args.r2)
    constructs = load_constructs(args.constructs)
    if args.construct not in constructs:
        raise SystemExit(f"Unknown construct {args.construct!r}. "
                         f"Known: {', '.join(constructs)}")
    cfg = constructs[args.construct]
    ex = Extractor(args.construct, cfg, args.anchor_mismatch,
                   require_3p=not args.no_3p_check, min_bc_len=args.min_bc_len)
    whitelist = load_cell_whitelist(args.cell_whitelist)
    if whitelist:
        log(f"cell whitelist: {len(whitelist):,} barcodes")
    else:
        log("cell whitelist: none -- every observed cell barcode is kept "
            "(pass --cell-whitelist for real-cell filtering and error correction)")

    cb_len, umi_len = args.cb_len, args.umi_len
    bam_total = None
    if bam_path:
        # The tags are the truth here. Cell Ranger writes CB and UB at the lengths of the
        # chemistry it detected, so a --umi-len left at the v3 default would silently cut two
        # bases off a v2 UMI and split one molecule into several.
        cb_len, umi_len = bam_tag_lengths(bam_path, all_reads=args.bam_all_reads)
        if (cb_len, umi_len) != (args.cb_len, args.umi_len):
            log(f"BAM tags give a {cb_len} nt cell barcode and a {umi_len} nt UMI; using those "
                f"rather than --cb-len {args.cb_len} --umi-len {args.umi_len}")
        # with --max-reads the cap counts yielded reads while the section count counts records,
        # so neither is a total for the other: report no total rather than one the bar overshoots
        bam_total = (None if (args.bam_all_reads or args.max_reads)
                     else bam_unplaced_count(bam_path))
        where = "every alignment" if args.bam_all_reads else "the unplaced section"
        log(f"BAM: reading {where} of {os.path.basename(bam_path)}"
            + (f" ({bam_total:,} reads)" if bam_total else ""))
    counter = collections.defaultdict(collections.Counter)   # (cb, bc) -> UMI counts
    reads = collections.Counter()                            # (cb, bc) -> reads
    n = kept = 0
    next_log = 2_000_000
    fail = collections.Counter()
    orient_n = collections.Counter()
    cb_cache = {}
    t0 = time.time()
    # The app runs extraction as a background job and reads its progress from this file, the
    # same way it does for ont-extract; without it the Run tab cannot drive a short-read run.
    status = None
    if getattr(args, "progress_file", None):
        from .jobs import StatusWriter
        status = StatusWriter(args.progress_file)
        status("parse", 0, force=True)

    track = None
    if bam_path:
        source = bam_records(bam_path, limit=args.max_reads,
                             all_reads=args.bam_all_reads, fail=fail)
        unit = "reads"
    else:
        track = InputBytes() if status is not None else None
        source = fastq_pairs(r1_path, r2_path, limit=args.max_reads, track=track)
        unit = "pairs"
    for _, s1, s2 in source:
        n += 1
        # bam_records drops untagged reads before yielding them, so n counts only what reached
        # the parser. Progress has to be measured against records SEEN, or both the log line and
        # the bar stop a quarter short of the total the header announced and look stuck.
        seen = (n + fail["bam_no_corrected_cell_barcode"] + fail["bam_no_corrected_umi"]
                if bam_path else n)
        if seen >= next_log:
            # a threshold, not a modulus: seen can jump by more than one per iteration, because
            # the untagged reads between two yielded ones all land in the same step
            next_log += 2_000_000
            log(f"  {seen:,} {unit}  ({seen / max(time.time() - t0, 1e-9):,.0f}/s)  "
                f"kept {kept:,}")
        if status is not None and n % 50_000 == 0:
            status("parse", seen, kept=kept,
                   **_parse_progress(seen, track, args.max_reads, total=bam_total))
        if len(s1) < cb_len + umi_len:
            fail["r1_too_short"] += 1
            continue
        bc, orient, why = ex.search(s2, both_orientations=not args.forward_only)
        if bc is None:
            fail[why] += 1
            continue
        label, how = ex.resolve(bc)
        if label is None:
            fail["clone_bc_unmatched"] += 1
            continue
        cb = correct_cb(s1[:cb_len], whitelist, cb_cache)
        if cb is None:
            fail["cell_bc_not_in_whitelist"] += 1
            continue
        umi = s1[cb_len:cb_len + umi_len]
        if "N" in umi:
            fail["n_in_umi"] += 1
            continue
        counter[(cb, label)][umi] += 1
        reads[(cb, label)] += 1
        orient_n[orient] += 1
        kept += 1

    if bam_path:
        # bam_records drops untagged reads before yielding, so they never reached n; add them
        # back, or the failure counts no longer sum to the reads read
        n += fail["bam_no_corrected_cell_barcode"] + fail["bam_no_corrected_umi"]
    log(f"parsed {n:,} {unit} in {time.time() - t0:.0f}s; {kept:,} usable "
        f"({100.0 * kept / max(n, 1):.2f}%)")

    # de novo barcodes carry sequencing error; whitelisted ones are already resolved
    if ex.whitelist is None and args.merge_ratio > 0:
        if status is not None:
            status("merge", 0, force=True)
        tot = collections.Counter()
        for (cb, b), umis in counter.items():
            tot[b] += len(umis)
        mapping = merge_clone_barcodes(tot, args.merge_ratio)
        n_merged = sum(1 for b, t in mapping.items() if t != b)
        if n_merged:
            log(f"collapsed {n_merged:,} of {len(tot):,} raw clone barcodes into "
                f"more abundant 1-mismatch neighbours")
            merged = collections.defaultdict(collections.Counter)
            mreads = collections.Counter()
            for (cb, b), umis in counter.items():
                t = mapping.get(b, b)
                merged[(cb, t)].update(umis)
                mreads[(cb, t)] += reads[(cb, b)]
            counter, reads = merged, mreads

    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    long_path = args.out + ".cb_clone_umi.tsv"
    rows = tot_umi = tot_read = 0
    with open(long_path, "w", encoding="utf-8") as fh:
        fh.write("cell_barcode\tclone_barcode\tn_umi\tn_read\n")
        for k, ((cb, b), umis) in enumerate(sorted(counter.items(),
                                                   key=lambda kv: (kv[0][0], kv[0][1]))):
            if status is not None and k % 5_000 == 0:
                status("collapse", k, total=len(counter), force=k == 0)
            nu = collapse_umis(umis) if args.collapse_umis else len(umis)
            if nu < args.min_umi_per_pair:
                continue
            fh.write(f"{cb}\t{b}\t{nu}\t{reads[(cb, b)]}\n")
            rows += 1
            # molecules and reads as written, after collapsing and after the min-UMI filter:
            # saturation is a property of the table the user goes on to use
            tot_umi += nu
            tot_read += reads[(cb, b)]

    sat = saturation(tot_read, tot_umi, subsample=bool(args.max_reads))
    if sat and sat.get("headroom_x"):
        log(f"barcode library: {sat['reads_per_observed_umi']:.2f} reads per molecule, "
            f"{100 * sat['detected_fraction']:.0f}% of molecules seen, {sat['headroom_x']:.2f}x "
            f"left in it at infinite depth")
    elif sat:
        log(f"barcode library: {sat['reads_per_observed_umi']:.2f} reads per molecule -- "
            f"{sat['note']}")
    qc = {
        "construct": args.construct,
        "r1": r1_path, "r2": r2_path,
        "bam": bam_path,
        "read_pairs": n, "usable_pairs": kept,
        "usable_fraction": round(kept / max(n, 1), 5),
        "failures": dict(fail.most_common()),
        "r2_orientation": dict(orient_n),
        "cells_with_signal": len({cb for cb, _ in counter}),
        "distinct_clone_barcodes": len({b for _, b in counter}),
        "rows_written": rows,
        "saturation": sat,
        "params": dict({k: getattr(args, k) for k in
                        ("anchor_mismatch", "no_3p_check", "merge_ratio", "collapse_umis",
                         "min_umi_per_pair", "max_reads")},
                       cb_len=cb_len, umi_len=umi_len,
                       bam_all_reads=bool(getattr(args, "bam_all_reads", False))),
    }
    with open(args.out + ".extract_qc.json", "w", encoding="utf-8") as fh:
        json.dump(qc, fh, indent=2)
    if status is not None:
        status.finish(state="done", reads=n, rows=rows,
                      cells=qc.get("cells_with_signal"), counts_path=long_path)

    return finish_extract(args.out, long_path, qc, rows,
                          qc["usable_fraction"], qc["failures"], bam=bam_path)


# --------------------------------------------------------------------------
# assign
# --------------------------------------------------------------------------

def _assign_ambient(args, per_cell):
    """Call clones by enrichment over ambient rather than by dominance.

    Returns the same rows cmd_assign writes, so `attach` and `report` are
    unaffected by which method produced them.
    """
    import numpy as np
    import pandas as pd
    from . import ambient as amb

    rows = [(cb, b, n) for cb, d in per_cell.items() for b, n in d.items()]
    pairs = pd.DataFrame(rows, columns=["cell_barcode", "clone_barcode", "n_umi"])
    totals = pairs.groupby("cell_barcode")["n_umi"].sum()

    prof, thresh, pooled, n_drop = amb.estimate_ambient(
        totals, pairs, max_umi=args.ambient_max_umi)
    log(f"ambient profile from {n_drop:,} droplets with <= {thresh} UMIs "
        f"({pooled:,} UMIs pooled, {len(prof):,} clones)")
    if thresh > AMBIENT_RELIABLE_MAX_UMI:
        # The pool widens until it holds enough UMIs. When the shallow droplets are too few, it
        # ends up pooling droplets that hold real cells, and a clone cannot be enriched over a
        # background made of the cells being tested. Seen on a simulated library with no empty
        # droplets and on unenriched cDNA: 0 calls, where dominance assigned most cells.
        log(f"  WARNING: the background had to be estimated from droplets with up to {thresh} "
            "UMIs, which include real cells, so ambient calls are unreliable here. This library "
            "has too few empty droplets for the ambient method; use --method dominance.")
    top_amb = prof.sort_values(ascending=False).head(3)
    log("  dominant ambient clones: "
        + ", ".join(f"{b} {100 * p:.1f}%" for b, p in top_amb.items()))

    p_map = amb.regularise(prof, pairs["clone_barcode"].unique())
    p_all = p_map.reindex(pairs["clone_barcode"]).to_numpy()
    tot_arr = totals.reindex(pairs["cell_barcode"]).to_numpy()

    amb_cells = totals.index[totals.values <= thresh]
    mask = pairs["cell_barcode"].isin(amb_cells).to_numpy()
    theta, _ = amb.fit_concentration(pairs["n_umi"].to_numpy()[mask],
                                     tot_arr[mask], p_all[mask])
    log(f"  beta-binomial concentration {theta:,.0f} "
        f"({'near-binomial' if theta > 1e4 else 'overdispersed vs binomial'})")

    _, q = amb.enrichment_q(pairs["n_umi"].to_numpy(), tot_arr, p_all, theta)
    pairs["q"] = q
    pairs["sig"] = (pairs["q"] < args.fdr) & (pairs["n_umi"] >= args.min_umi)
    log(f"  {int(pairs['sig'].sum()):,} of {len(pairs):,} (cell, clone) pairs "
        f"enriched at FDR {args.fdr}")

    out, calls = [], collections.Counter()
    pairs = pairs.sort_values(["cell_barcode", "n_umi"], ascending=[True, False])
    for cb, g in pairs.groupby("cell_barcode", sort=True):
        total = int(g["n_umi"].sum())
        sig = g[g["sig"]]
        top, ntop = g.iloc[0]["clone_barcode"], int(g.iloc[0]["n_umi"])
        second, nsecond = ("", 0)
        if len(g) > 1:
            second, nsecond = g.iloc[1]["clone_barcode"], int(g.iloc[1]["n_umi"])
        if len(sig) == 1:
            call, assigned = "assigned", sig.iloc[0]["clone_barcode"]
        elif len(sig) > 1:
            call, assigned = "multiplet", ""
        else:
            call, assigned = "not_enriched", ""
        calls[call] += 1
        best_q = float(g["q"].min())
        out.append((cb, assigned, call, top, ntop, second, nsecond, total,
                    round(ntop / total, 4), len(g), f"{best_q:.3g}"))
    return out, calls, {"method": "ambient", "ambient_threshold_umi": int(thresh),
                        "ambient_pool_reliable": bool(thresh <= AMBIENT_RELIABLE_MAX_UMI),
                        "ambient_droplets": int(n_drop), "ambient_umis": int(pooled),
                        "concentration": float(theta), "fdr": args.fdr}


def recommend_method(pairs, ambient_max_umi=3, min_bc_total_umi=0):
    """Pick a calling method from the data: the rule the app shows and `--method auto` applies.

    The ambient test needs a background made only of empty droplets. `estimate_ambient` widens
    its pool until it holds enough UMIs; once it passes AMBIENT_RELIABLE_MAX_UMI the pool holds
    real cells, the test has no clean null and calls almost nothing, so dominance is recommended.
    Majority is never recommended: it calls the most abundant clone of every droplet, soup-only
    droplets included, and is offered for libraries whose background is known to be negligible.

    `pairs` is a (cell_barcode, clone_barcode, n_umi) DataFrame. Returns a dict with the method,
    the reason in words, warnings, and the background pool the decision was made on.
    """
    from . import ambient as amb
    if min_bc_total_umi > 0:
        bt = pairs.groupby("clone_barcode")["n_umi"].transform("sum")
        pairs = pairs[bt >= min_bc_total_umi]
    totals = pairs.groupby("cell_barcode")["n_umi"].sum()
    prof, thresh, pooled, n_drop = amb.estimate_ambient(totals, pairs, max_umi=ambient_max_umi)
    ok = thresh <= AMBIENT_RELIABLE_MAX_UMI and pooled > 0
    top = prof.sort_values(ascending=False) if len(prof) else prof
    top_clone = str(top.index[0]) if len(top) else ""
    top_share = float(top.iloc[0]) if len(top) else 0.0
    if ok:
        reason = (f"{n_drop:,} near-empty droplets (at most {thresh} clone UMIs, {pooled:,} UMIs) "
                  "give the ambient test a clean background.")
    else:
        reason = (f"Too few near-empty droplets: the background would have to come from droplets "
                  f"with up to {thresh} clone UMIs, which include real cells, so the ambient test "
                  "would call almost nothing.")
    warnings = []
    if top_share >= BACKGROUND_DOMINANT_SHARE:
        warnings.append(
            f"{top_clone} makes up {100 * top_share:.0f}% of the background. A cell of this clone "
            f"can rise at most {1 / top_share:.1f} times above it, so the ambient test rarely "
            "calls its cells, and dominance and majority calls of it cannot be told apart from "
            "droplets that hold only background.")
    return {"method": "ambient" if ok else "dominance", "reason": reason, "warnings": warnings,
            "ambient_threshold_umi": int(thresh), "ambient_droplets": int(n_drop),
            "ambient_umis": int(pooled), "top_background_clone": top_clone,
            "top_background_share": round(top_share, 4)}


def cmd_assign(args):
    per_cell = collections.defaultdict(dict)
    with open(args.counts, encoding="utf-8") as fh:
        header = fh.readline()
        if not header.startswith("cell_barcode"):
            raise SystemExit(f"{args.counts} does not look like a scorer counts table.")
        cols = header.rstrip("\n").split("\t")
        i_cb, i_bc, i_umi = (cols.index("cell_barcode"), cols.index("clone_barcode"),
                             cols.index("n_umi"))
        for line in fh:
            f = line.rstrip("\n").split("\t")
            per_cell[f[i_cb]][f[i_bc]] = int(f[i_umi])

    if args.min_bc_total_umi > 0:
        tot = collections.Counter()
        for d in per_cell.values():
            for b, v in d.items():
                tot[b] += v
        drop = {b for b, v in tot.items() if v < args.min_bc_total_umi}
        if drop:
            for cb in list(per_cell):
                for b in drop & set(per_cell[cb]):
                    del per_cell[cb][b]
                if not per_cell[cb]:
                    del per_cell[cb]
            log(f"dropped {len(drop):,} clone barcodes seen with "
                f"< {args.min_bc_total_umi} UMIs library-wide")

    requested = args.method
    rec = None
    if per_cell:
        import pandas as pd
        pairs = pd.DataFrame([(cb, b, n) for cb, d in per_cell.items() for b, n in d.items()],
                             columns=["cell_barcode", "clone_barcode", "n_umi"])
        rec = recommend_method(pairs, ambient_max_umi=args.ambient_max_umi)
        del pairs
    if requested == "auto":
        if rec is None:
            raise SystemExit(f"{args.counts} holds no clone UMIs; nothing to call.")
        args.method = rec["method"]
        log(f"--method auto: {args.method}. {rec['reason']}")
    for w in (rec or {}).get("warnings", []):
        log(f"  WARNING: {w}")

    extra_qc = None
    if args.method == "ambient":
        rows, calls, extra_qc = _assign_ambient(args, per_cell)
    else:
        rows, calls = [], collections.Counter()
        for cb, d in per_cell.items():
            ranked = sorted(d.items(), key=lambda kv: (-kv[1], kv[0]))
            total = sum(d.values())
            top, ntop = ranked[0]
            second, nsecond = (ranked[1] if len(ranked) > 1 else ("", 0))
            frac = ntop / total
            if ntop < args.min_umi:
                call, assigned = "low_umi", ""
            elif args.method == "majority":
                # plurality: the clone with the most UMIs wins, whatever its share; a tie for the
                # top stays uncalled rather than being broken by barcode order
                call, assigned = ("tie", "") if nsecond == ntop else ("assigned", top)
            elif nsecond >= args.min_umi and nsecond / total >= args.multiplet_frac:
                call, assigned = "multiplet", ""
            elif frac < args.min_frac:
                call, assigned = "ambiguous", ""
            else:
                call, assigned = "assigned", top
            calls[call] += 1
            rows.append((cb, assigned, call, top, ntop, second, nsecond, total,
                         round(frac, 4), len(d)))

    rows.sort(key=lambda r: r[0])
    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    out = args.out + ".clone_assignment.tsv"
    header = ("cell_barcode\tclone\tcall\ttop_barcode\ttop_umi\tsecond_barcode\t"
              "second_umi\ttotal_umi\ttop_fraction\tn_barcodes")
    header += "\ttop_q\n" if extra_qc else "\n"
    with open(out, "w", encoding="utf-8") as fh:
        fh.write(header)
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")

    clones = collections.Counter(r[1] for r in rows if r[2] == "assigned")
    matrix_path = None
    if args.matrix:
        bcs = sorted({b for d in per_cell.values() for b in d})
        # The wide matrix is cells x clones and almost entirely zeros. At full
        # depth that multiplies out fast, and silently writing a multi-gigabyte
        # TSV of mostly zeros helps nobody -- the long table above holds the same
        # information.
        cells_n = len(per_cell)
        est_bytes = cells_n * len(bcs) * 2 + cells_n * 17
        if est_bytes > args.max_matrix_bytes:
            size = (f"{est_bytes / 1e9:.1f} GB" if est_bytes >= 1e9
                    else f"{est_bytes / 1e6:.0f} MB")
            log(f"skipping --matrix: {cells_n:,} cells x {len(bcs):,} clones would be "
                f"about {size} of mostly zeros. {args.counts} already holds every "
                f"non-zero entry. Raise --max-matrix-bytes to override.")
            bcs = None
        matrix_path = args.out + ".umi_matrix.tsv" if bcs is not None else None
    if matrix_path:
        with open(matrix_path, "w", encoding="utf-8") as fh:
            fh.write("cell_barcode\t" + "\t".join(bcs) + "\n")
            for cb in sorted(per_cell):
                d = per_cell[cb]
                fh.write(cb + "\t" + "\t".join(str(d.get(b, 0)) for b in bcs) + "\n")

    n = len(rows)
    print(f"cells with any clone signal   {n:,}")
    for k, v in calls.most_common():
        print(f"  {k:<14s} {v:>9,}  ({100.0 * v / max(n, 1):5.1f}%)")
    print(f"\ndistinct clones assigned      {len(clones):,}")
    print("largest clones:")
    for b, c in clones.most_common(args.top):
        print(f"   {c:>8,} cells   {b[:60]}{'...' if len(b) > 60 else ''}")
    print(f"\nwrote {out}")
    if matrix_path:
        print(f"      {matrix_path}")

    with open(args.out + ".assign_qc.json", "w", encoding="utf-8") as fh:
        json.dump({"method": args.method, "method_requested": requested,
                   "recommendation": rec, "ambient": extra_qc,
                   "cells_with_signal": n, "calls": dict(calls),
                   "distinct_clones": len(clones),
                   "clone_sizes": dict(clones.most_common(200)),
                   "params": {k: getattr(args, k) for k in
                              ("min_umi", "min_frac", "multiplet_frac",
                               "min_bc_total_umi")}}, fh, indent=2)
    return 0


# --------------------------------------------------------------------------
# attach
# --------------------------------------------------------------------------

def _need(module, extra):
    """Import an optional dependency, or explain which extra provides it."""
    import importlib
    try:
        return importlib.import_module(module)
    except ModuleNotFoundError:
        raise SystemExit(
            f"This command needs `{module}`, which is not installed.\n"
            f"  pip install 'scorer[{extra}]'\n"
            f"  pip install '.[{extra}]'      (if you installed from a clone)")


def cmd_attach(args):
    ad = _need("anndata", "h5ad")
    import pandas as pd

    adata = ad.read_h5ad(args.h5ad)
    df = pd.read_csv(args.assignment, sep="\t", dtype=str)
    df["top_umi"] = df["top_umi"].astype(int)
    df["total_umi"] = df["total_umi"].astype(int)
    df["top_fraction"] = df["top_fraction"].astype(float)
    df = df.set_index("cell_barcode")

    # obs_names usually carry the -1 GEM-well suffix, and may carry a sample prefix
    idx = pd.Index([_bare_barcode(x) for x in adata.obs_names])
    hit = idx.isin(df.index)
    if hit.sum() == 0:
        raise SystemExit(
            "No obs_names matched the assignment table after stripping the "
            "'-1' suffix and any 'sample_' prefix. Check that this .h5ad is the "
            "GEX library the dial-out was made from."
        )
    sub = df.reindex(idx)
    pref = args.prefix
    adata.obs[f"{pref}clone"] = pd.Categorical(sub["clone"].fillna("").values)
    adata.obs[f"{pref}call"] = pd.Categorical(sub["call"].fillna("no_signal").values)
    adata.obs[f"{pref}top_umi"] = sub["top_umi"].fillna(0).astype(int).values
    adata.obs[f"{pref}total_umi"] = sub["total_umi"].fillna(0).astype(int).values
    adata.obs[f"{pref}top_fraction"] = sub["top_fraction"].fillna(0.0).values

    n_ass = int((adata.obs[f"{pref}call"] == "assigned").sum())
    print(f"matched {hit.sum():,} / {adata.n_obs:,} cells in the object")
    print(f"assigned a clone to {n_ass:,} ({100.0 * n_ass / adata.n_obs:.1f}%)")
    print(adata.obs[f"{pref}call"].value_counts().to_string())
    out = args.out or args.h5ad
    # Write to a sibling temp file and rename: writing in place (the default, when --out is
    # omitted) truncates the input first, so an interruption destroyed the only copy of the object.
    tmp = out + ".tmp.h5ad"
    adata.write_h5ad(tmp)
    os.replace(tmp, out)
    print(f"\nwrote {out}")
    return 0



# --------------------------------------------------------------------------
# Nanopore
# --------------------------------------------------------------------------

def iter_ont_reads(paths, limit=None, track=None):
    """Stream single-end reads from FASTQ files, directories, or a mix."""
    files = []
    for p in paths:
        if os.path.isdir(p):
            for root, _, names in os.walk(p):
                files += [os.path.join(root, f) for f in sorted(names)
                          if ".fastq" in f or ".fq" in f]
        else:
            files.append(p)
    if not files:
        raise SystemExit(f"No FASTQ files found under {paths}")
    if track is not None:
        track.add(files)
    n = 0
    for f in files:
        fh, proc = open_reads(f, track)
        exhausted = False
        try:
            while True:
                h = fh.readline()
                if not h:
                    exhausted = True
                    break
                s = fh.readline().rstrip("\n")
                plus, q = fh.readline(), fh.readline()
                if not q:
                    raise SystemExit(
                        f"{f} ends in the middle of a read (record {n + 1} is incomplete). "
                        "The file is truncated; nothing was written.")
                yield s.upper()
                n += 1
                if limit and n >= limit:
                    return
        finally:
            # a run is often hundreds of chunk files; one truncated chunk would otherwise drop its
            # share of the reads and leave the totals looking merely low rather than wrong
            if track is not None:
                track.closed(f)
            close_reads(fh, proc, f, exhausted)


def _parse_progress(n, track, limit, total=None):
    """Progress fields for the parse stage: the share of the input read and the implied total.

    The total is an estimate (reads so far divided by the share of bytes consumed) and is
    reported as one, so the app can say "about"; a --max-reads cap below it is the exact total.
    A BAM passes `total` instead: the index knows the record count exactly, and the byte trick
    cannot see it anyway, because samtools reads the file on a descriptor this process never
    opened.
    """
    if total:
        out = {"input_fraction": round(min(n / total, 1.0), 4),
               "total": min(limit, total) if limit else total}
        return out
    frac = track.fraction() if track is not None else None
    out = {"input_fraction": round(frac, 4) if frac is not None else None}
    est = round(n / frac) if frac else None
    if limit and (est is None or limit <= est):
        out["total"] = limit
    elif est:
        out["total"] = est
        out["total_estimated"] = True
    return out


def _ont_parser(args, cfg):
    return OntParser(cfg, cb_len=args.cb_len, umi_len=args.umi_len,
                     anchor_err=args.anchor_error)


def cmd_ont_scan(args):
    constructs = load_constructs(args.constructs)
    names = [args.construct] if args.construct else list(constructs)
    parsers = {n: _ont_parser(args, constructs[n]) for n in names}
    lens, stats = collections.Counter(), {}
    for n in names:
        stats[n] = dict(bc=0, cb=0, both=0, orient=collections.Counter(),
                        why=collections.Counter(), bcs=collections.Counter(),
                        span=collections.Counter())
    total = 0
    for read in iter_ont_reads(args.reads, args.n):
        total += 1
        lens[len(read) // 100 * 100] += 1
        for n, p in parsers.items():
            r = p.parse(read)
            if r["clone_bc"] is None:
                stats[n]["why"][r["cb_status"]] += 1
                continue
            st = stats[n]
            st["bc"] += 1
            st["orient"][r["orient"]] += 1
            st["bcs"][r["clone_bc"]] += 1
            st["span"][len(r["clone_bc"])] += 1
            if r["cell_bc"]:
                st["cb"] += 1
                st["both"] += 1
            else:
                st["why"][r["cb_status"]] += 1
    if not total:
        raise SystemExit("No reads found.")

    ordered = sorted(lens.items())
    med = None
    acc = 0
    for k, v in ordered:
        acc += v
        if med is None and acc >= total / 2:
            med = k
    print(f"reads scanned              {total:,}")
    print(f"read length (100nt bins)   median ~{med}, "
          f"{dict(sorted(lens.items(), key=lambda x: -x[1])[:4])}")
    print()
    for n in names:
        st = stats[n]
        print(f"--- {n} " + "-" * (58 - len(n)))
        print(f"  clone barcode recovered   {st['bc']:8,}  ({100.0 * st['bc'] / total:6.3f}% of reads)")
        if st["bc"]:
            print(f"  orientation               {dict(st['orient'])}")
            print(f"  barcode span lengths      {dict(sorted(st['span'].items()))}")
            print(f"  + cell barcode & UMI      {st['both']:8,}  "
                  f"({100.0 * st['both'] / st['bc']:5.1f}% of barcode reads, "
                  f"{100.0 * st['both'] / total:6.3f}% of all reads)")
            print(f"  why no cell barcode       {dict(st['why'].most_common(4))}")
            top = st["bcs"].most_common(args.top)
            tot_bc = sum(st["bcs"].values())
            print(f"  distinct clone barcodes   {len(st['bcs']):,}")
            for b, c in top:
                lbl = ""
                if parsers[n].whitelist:
                    hit, how = parsers[n].resolve_clone(b)
                    lbl = f"   -> {n}-{hit} ({how})" if hit else "   -> unmatched"
                print(f"      {c:>8,}  {100.0 * c / tot_bc:5.2f}%  "
                      f"{b[:60]}{'...' if len(b) > 60 else ''}{lbl}")
        print()

    if args.json:
        report = {
            "platform": "nanopore",
            "reads_scanned": total,
            "read_length_bins": {str(k): v for k, v in sorted(lens.items())},
            "read_length_median_bin": med,
            "constructs": {
                n: {
                    "barcode_len": parsers[n].bc_len,
                    "clone_barcode_reads": stats[n]["bc"],
                    "with_cell_barcode": stats[n]["both"],
                    "orientation": dict(stats[n]["orient"]),
                    "barcode_span_lengths": {str(k): v for k, v in sorted(stats[n]["span"].items())},
                    "failures": dict(stats[n]["why"].most_common()),
                    "distinct_clone_barcodes": len(stats[n]["bcs"]),
                    "top_clone_barcodes": stats[n]["bcs"].most_common(args.top),
                }
                for n in names
            },
        }
        _write_json(report, args.json)
    return 0


def cmd_ont_extract(args):
    constructs = load_constructs(args.constructs)
    if args.construct not in constructs:
        raise SystemExit(f"Unknown construct {args.construct!r}. Known: {', '.join(constructs)}")
    p = _ont_parser(args, constructs[args.construct])
    whitelist = load_cell_whitelist(args.cell_whitelist)

    status = None
    if getattr(args, "progress_file", None):
        from .jobs import StatusWriter
        status = StatusWriter(args.progress_file)
        status("parse", 0, force=True)

    obs = []                       # (clone_bc, cell_bc, umi)
    cb_counts = collections.Counter()
    fail = collections.Counter()
    n = 0
    t0 = time.time()
    track = InputBytes() if status is not None else None
    for read in iter_ont_reads(args.reads, args.max_reads, track=track):
        n += 1
        if n % 500_000 == 0:
            log(f"  {n:,} reads  ({n / max(time.time() - t0, 1e-9):,.0f}/s)  kept {len(obs):,}")
        if status is not None and n % 20_000 == 0:
            status("parse", n, kept=len(obs), **_parse_progress(n, track, args.max_reads))
        r = p.parse(read)
        if r["clone_bc"] is None:
            fail[r["cb_status"]] += 1
            continue
        if r["cell_bc"] is None:
            fail[r["cb_status"]] += 1
            continue
        obs.append((r["clone_bc"], r["cell_bc"], r["umi"]))
        cb_counts[r["cell_bc"]] += 1
    log(f"parsed {n:,} reads in {time.time() - t0:.0f}s; {len(obs):,} carry both barcodes")
    if status is not None:
        status("correct", 0, total=len(obs), force=True)

    # cell barcode correction
    singleton_frac = (sum(1 for c in cb_counts.values() if c == 1) / max(len(cb_counts), 1))
    exact_frac = None
    if args.no_cb_correct:
        log("cell barcode correction disabled: barcodes are used exactly as read")
        mapper = lambda b: b
        cb_mode = "none"
    elif whitelist:
        # Two stage, as ONT 10x tools do it. An exact hit against the 3.7M list is
        # already decisive -- a random 16mer lands there ~0.09% of the time -- so
        # exact matches are trusted and become the reference set. Only the reads
        # that miss get the expensive edit-distance search, and they are matched
        # against the few thousand barcodes actually seen rather than all 3.7M,
        # which is both far cheaper and far less likely to correct onto a barcode
        # that was never in this experiment.
        exact = {b: c for b, c in cb_counts.items() if b in whitelist}
        n_reads = sum(cb_counts.values())
        n_exact = sum(exact.values())
        log(f"cell barcodes: {n_exact:,} / {n_reads:,} reads are an exact hit against "
            f"the {len(whitelist):,}-barcode 10x whitelist ({100.0 * n_exact / max(n_reads, 1):.1f}%)")
        if not exact:
            raise SystemExit(
                "No cell barcode matched the whitelist exactly. Wrong whitelist for this "
                "chemistry, or the barcode is not being read correctly -- run ont-scan.")
        log(f"  reference set: {len(exact):,} distinct whitelisted barcodes; "
            f"correcting the remaining {len(cb_counts) - len(exact):,} against it")
        corr = BarcodeCorrector(exact, min_count=1, max_dist=args.cb_max_dist)
        wl = whitelist

        def mapper(b, _wl=wl, _c=corr):
            return b if b in _wl else _c.correct(b)

        cb_mode = "whitelist"
        exact_frac = round(n_exact / max(n_reads, 1), 4)
    else:
        log(f"no cell whitelist: clustering {len(cb_counts):,} observed cell barcodes de novo "
            f"(seeds need >= {args.cb_min_count} reads)")
        corr = BarcodeCorrector(cb_counts, min_count=args.cb_min_count,
                                max_dist=args.cb_max_dist)
        log(f"  {len(corr.seeds):,} seed barcodes")
        mapper = corr.correct
        cb_mode = "denovo"
        if singleton_frac > 0.8:
            log("")
            log("  WARNING: %.0f%% of cell barcodes were seen exactly once, so de novo" % (100 * singleton_frac))
            log("  clustering has no redundancy to correct against and will discard almost")
            log("  everything. Nanopore reads carry indels, so an uncorrected 16 nt barcode")
            log("  is wrong about half the time. Supply the 10x barcode whitelist with")
            log("  --cell-whitelist -- it is the manufacturer's fixed list of valid barcodes")
            log("  and does not depend on having a matched GEX library. Cell Ranger ships it")
            log("  at lib/python/cellranger/barcodes/ (3M-february-2018.txt.gz for v3,")
            log("  737K-august-2016.txt for v2). Or pass --no-cb-correct to keep raw barcodes.")
            log("")

    informed = None
    if args.clone_informed_cb:
        if args.no_cb_correct:
            raise SystemExit("--clone-informed-cb has nothing to do alongside "
                             "--no-cb-correct: no barcode is ever uncorrectable there.")
        informed = CloneInformedCorrector(max_dist=args.clone_informed_dist)
        cb_mode += "+clone_informed"

    counter = collections.defaultdict(collections.Counter)
    reads_per = collections.Counter()
    clone_cbs = collections.defaultdict(collections.Counter)
    pending = []
    log(f"correcting {len(obs):,} observations")
    _MISS = object()
    resolve_cache = {}

    # The clone label is resolved before the cell barcode so that a read which
    # fails both is attributed to the clone stage, and so the clone-informed
    # fallback has a label to key on.
    t1 = time.time()
    for i, (clone, cb, umi) in enumerate(obs):
        if i and i % 250_000 == 0:
            log(f"  correcting {i:,}/{len(obs):,} "
                f"({i / max(time.time() - t1, 1e-9):,.0f}/s)")
        # the app's bar; StatusWriter throttles the writes, so a fine step costs nothing
        if status is not None and i and i % 10_000 == 0:
            status("correct", i, total=len(obs))
        label = resolve_cache.get(clone, _MISS)
        if label is _MISS:
            label = p.resolve_clone(clone)[0]
            resolve_cache[clone] = label
        if label is None:
            fail["clone_bc_unmatched"] += 1
            continue
        c = mapper(cb)
        if c is None:
            if informed is not None:
                pending.append((label, cb, umi))
            else:
                fail["cell_bc_uncorrectable"] += 1
            continue
        counter[(c, label)][umi] += 1
        reads_per[(c, label)] += 1
        clone_cbs[label][c] += 1

    clone_informed_qc = None
    if informed is not None:
        informed.build(clone_cbs)
        before = _read_composition(reads_per)
        n_pending = len(pending)
        gained = collections.Counter()
        if status is not None:
            status("rescue", 0, total=n_pending, force=True)
        for j, (label, cb, umi) in enumerate(pending):
            # each lookup searches the clone's own barcodes at a wider distance, a few hundred
            # per second, so the step is small
            if status is not None and j and j % 250 == 0:
                status("rescue", j, total=n_pending)
            c = informed.correct(cb, label)
            if c is None:
                fail["cell_bc_uncorrectable"] += 1
                continue
            counter[(c, label)][umi] += 1
            reads_per[(c, label)] += 1
            gained[label] += 1
        after = _read_composition(reads_per)
        recovered = _read_composition(gained)
        top = max(before, key=before.get) if before else None
        clone_informed_qc = {
            "enabled": True,
            "base_max_dist": args.cb_max_dist,
            "max_dist": args.clone_informed_dist,
            "reads_uncorrectable_before": n_pending,
            "recovered": informed.stats["recovered"],
            "recovered_fraction": round(informed.stats["recovered"] / max(n_pending, 1), 4),
            "ambiguous_or_far": informed.stats["ambiguous_or_far"],
            "no_candidate_clone": informed.stats["no_candidate_clone"],
            "composition_before": {k: round(v, 5) for k, v in _topn(before)},
            "composition_after": {k: round(v, 5) for k, v in _topn(after)},
            "composition_recovered": {k: round(v, 5) for k, v in _topn(recovered)},
            "top_clone": top,
            "top_clone_before": round(before.get(top, 0), 5) if top else None,
            "top_clone_after": round(after.get(top, 0), 5) if top else None,
            "top_clone_delta_pp": round(100 * (after.get(top, 0) - before.get(top, 0)), 3)
                                  if top else None,
            # 1.0 means the pass recovered reads in proportion to existing clone
            # abundance and added no skew; above 1.0 it preferentially fed the
            # biggest clone, which is the failure mode this flag risks.
            "enrichment_vs_baseline": (round(recovered.get(top, 0) / before[top], 3)
                                       if top and before.get(top) else None),
        }
        log(f"clone-informed correction: recovered {informed.stats['recovered']:,} of "
            f"{n_pending:,} uncorrectable reads "
            f"({100 * informed.stats['recovered'] / max(n_pending, 1):.1f}%); "
            f"top clone {clone_informed_qc['top_clone_before']:.4f} -> "
            f"{clone_informed_qc['top_clone_after']:.4f} "
            f"(enrichment {clone_informed_qc['enrichment_vs_baseline']})")

    # collapse clone barcodes that differ by sequencing error
    if p.whitelist is None and args.merge_ratio > 0:
        if status is not None:
            status("merge", 0, force=True)
        tot = collections.Counter()
        for (cb, b), umis in counter.items():
            tot[b] += len(umis)
        mapping = directional_merge(tot, max_dist=args.clone_max_dist,
                                    ratio=args.merge_ratio)
        nm = sum(1 for b, t in mapping.items() if t != b)
        if nm:
            log(f"collapsed {nm:,} of {len(tot):,} clone barcodes into "
                f"neighbours at least {args.merge_ratio:g}x more abundant")
            merged = collections.defaultdict(collections.Counter)
            mreads = collections.Counter()
            for (cb, b), umis in counter.items():
                t = mapping.get(b, b)
                merged[(cb, t)].update(umis)
                mreads[(cb, t)] += reads_per[(cb, b)]
            counter, reads_per = merged, mreads

    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    long_path = args.out + ".cb_clone_umi.tsv"
    rows = 0
    umi_raw = umi_kept = 0
    with open(long_path, "w", encoding="utf-8") as fh:
        fh.write("cell_barcode\tclone_barcode\tn_umi\tn_read\n")
        for k, ((cb, b), umis) in enumerate(sorted(counter.items())):
            if status is not None and k % 5_000 == 0:
                status("collapse", k, total=len(counter), force=k == 0)
            nu = (collapse_umis_edit(umis, args.umi_max_dist) if args.collapse_umis
                  else len(umis))
            umi_raw += len(umis)
            umi_kept += nu
            if nu < args.min_umi_per_pair:
                continue
            fh.write(f"{cb}\t{b}\t{nu}\t{reads_per[(cb, b)]}\n")
            rows += 1

    # Flatness of the clone distribution, as a guard against false-positive
    # anchor hits. A real clonal population is skewed -- a handful of clones take
    # most of the UMIs. Random 9-mers slipping past the anchors are uniform, so
    # normalised entropy approaches 1. The libraries with genuine signal score 0.22-0.30 and
    # simulated pure noise 1.0.
    import math
    _tot = collections.Counter()
    for (_cb, _b), _umis in counter.items():
        _tot[_b] += len(_umis)
    _n = sum(_tot.values())
    if _n and len(_tot) > 1:
        _p = [v / _n for v in _tot.values()]
        _H = -sum(x * math.log(x) for x in _p if x > 0)
        clone_entropy = round(_H / math.log(len(_tot)), 4)
        top_share = round(max(_p), 4)
    else:
        clone_entropy, top_share = None, None
    if clone_entropy is not None and clone_entropy > 0.7:
        log("")
        log(f"  WARNING: the clone distribution is nearly flat "
            f"(normalised entropy {clone_entropy:.3f}, top clone {100*top_share:.2f}%).")
        log("  A real clonal population is skewed; a flat one is what random k-mers")
        log("  slipping past the anchors look like. Expect most of these calls to be")
        log("  false positives -- check the clone-barcode rate in `ont-scan` first.")
        log("")

    qc = {"platform": "nanopore", "construct": args.construct, "reads": n,
          "clone_entropy_normalised": clone_entropy, "clone_top_share": top_share,
          "reads_with_both_barcodes": len(obs),
          "usable_fraction": round(len(obs) / max(n, 1), 6),
          "failures": dict(fail.most_common()),
          "cells_with_signal": len({cb for cb, _ in counter}),
          "distinct_clone_barcodes": len({b for _, b in counter}),
          "rows_written": rows,
          "umi_collapse": {"enabled": bool(args.collapse_umis), "max_dist": args.umi_max_dist,
                           "umis_before": umi_raw, "umis_after": umi_kept},
          "cell_whitelist": args.cell_whitelist,
          "cb_correction_mode": cb_mode,
          "cb_whitelist_exact_fraction": exact_frac,
          "clone_informed": clone_informed_qc,
          "cb_singleton_fraction": round(singleton_frac, 4),
          "params": {k: getattr(args, k) for k in
                     ("cb_len", "umi_len", "anchor_error", "cb_max_dist",
                      "cb_min_count", "clone_max_dist", "clone_informed_cb",
                      "clone_informed_dist")}}
    with open(args.out + ".extract_qc.json", "w", encoding="utf-8") as fh:
        json.dump(qc, fh, indent=2)
    if status is not None:
        status.finish(state="done", reads=n, rows=rows,
                      cells=qc["cells_with_signal"], counts_path=long_path)
    return finish_extract(args.out, long_path, qc, rows,
                          qc.get("usable_fraction", 1.0), qc.get("failures", {}))


# --------------------------------------------------------------------------


def cmd_spatial(args):
    """Place clone detections on Visium spot coordinates and test what they mean."""
    _need("matplotlib", "plots")        # plots imports it at module level
    import numpy as np
    import pandas as pd
    from . import plots, spatial as sp

    counts = sp.load_counts(args.counts)
    image, scale, lib = None, {}, None

    if args.h5ad:
        spots, images, scale, lib = sp.load_h5ad_spatial(args.h5ad, args.library_id)
        log(f"h5ad library {lib!r}: {len(spots):,} spots with coordinates")
        if args.image != "none":
            image = images.get(args.image)
            if image is None:
                log(f"  no {args.image} image in the object; drawing without it")
    elif args.coordinates:
        spots = sp.load_coordinates_txt(args.coordinates)
        spots["x_fullres"] = np.nan
        spots["y_fullres"] = np.nan
        spots["gex_total_umi"] = np.nan
        log(f"coordinates file: {len(spots):,} spots (array space only)")
        log("  no image and no pixel coordinates -- axes are array indices, and the "
            "array axes need not align with the section as imaged")
    else:
        raise SystemExit("Pass --h5ad (preferred) or --coordinates.")

    # A tissue-filtered h5ad has no record of off-tissue spots at all -- not even their
    # array position -- so the whitelist alone cannot place them. The coordinates file
    # supplies that, and is therefore useful alongside --h5ad, not only as a fallback.
    in_tissue_set = set(spots.index)   # capture BEFORE augmenting with off-tissue spots
    if args.h5ad and args.coordinates:
        extra = sp.load_coordinates_txt(args.coordinates)
        missing = extra.index.difference(spots.index)
        if len(missing):
            add = extra.loc[missing].copy()
            add["x_fullres"] = np.nan
            add["y_fullres"] = np.nan
            add["gex_total_umi"] = np.nan
            add["in_tissue"] = False
            spots = pd.concat([spots, add])
            log(f"coordinates file added array positions for {len(missing):,} "
                f"spots absent from the object")

    whitelist = load_cell_whitelist(args.spot_whitelist) if args.spot_whitelist else None
    if whitelist:
        log(f"spot whitelist: {len(whitelist):,}; "
            f"{len(whitelist - set(spots.index)):,} not in the object -> off tissue")

    tbl = sp.join_detections(counts, spots, whitelist, args.min_clone_umi,
                             in_tissue=in_tissue_set)

    # off-tissue spots carry no coordinates in a tissue-filtered object; place them
    # from the fitted array->pixel map so they can be drawn as context
    affine = {}
    if args.h5ad and tbl["x_fullres"].isna().any() and "array_row" in spots.columns:
        predict, affine = sp.fit_array_to_pixel_affine(
            tbl.dropna(subset=["array_row", "array_col", "x_fullres", "y_fullres"]))
        if predict is not None:
            miss = tbl["x_fullres"].isna() & tbl["array_row"].notna()
            if miss.any():
                x, y = predict(tbl.loc[miss, "array_row"], tbl.loc[miss, "array_col"])
                tbl.loc[miss, "x_fullres"] = x
                tbl.loc[miss, "y_fullres"] = y
                log(f"  imputed pixel coordinates for {int(miss.sum()):,} off-tissue spots "
                    f"(max residual {affine.get('max_abs_residual_y_px', float('nan')):.0f} px "
                    f"-- context only, not precise overlay)")

    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    tbl_path = args.out + ".spatial_spots.tsv"
    tbl.to_csv(tbl_path, sep="\t")

    det = int((tbl["n_clone_umi"] > 0).sum())
    qc = {"library_id": lib, "counts": args.counts,
          "spots_total": int(len(tbl)), "spots_in_tissue": int(tbl["in_tissue"].sum()),
          "spots_with_detection": det,
          "clone_umi_total": int(tbl["n_clone_umi"].sum()),
          "distinct_clones": int(counts["clone_barcode"].nunique()),
          "array_to_pixel_affine": affine or None}
    print(f"spots {qc['spots_total']:,} ({qc['spots_in_tissue']:,} in tissue); "
          f"{det:,} carry a detection, {qc['clone_umi_total']:,} clone UMI total")

    if not args.no_stats:
        qc["intissue_enrichment"] = sp.intissue_enrichment(tbl)
        qc["depth_glm"] = sp.depth_glm(tbl)
        qc["clone_clustering"] = sp.clone_clustering_permutation(
            tbl, min_spots=args.min_clone_spots,
            n_perm=args.permutations, seed=args.seed)
        e, g = qc["intissue_enrichment"], qc["depth_glm"]
        if "observed_in_tissue_fraction" in e:
            print(f"  in tissue: {e['detected_in_tissue']}/{e['detected_spots']} = "
                  f"{100*e['observed_in_tissue_fraction']:.1f}% vs "
                  f"{100*e['null_in_tissue_fraction']:.1f}% expected  (p={e['p_greater']:.3g})")
        if "slope_log_depth" in g:
            print(f"  depth slope {g['slope_log_depth']:.2f} "
                  f"CI {g['ci95']}  -> {g['interpretation']}")
            if g["ci_covers_one"]:
                print("  NOTE: the depth CI covers 1, so this map is consistent with "
                      "being a redraw of the sequencing-depth map. Do not present it "
                      "as spatial structure on its own.")

    with open(args.out + ".spatial_qc.json", "w", encoding="utf-8") as fh:
        json.dump(qc, fh, indent=2)

    figdir = args.out + "_figures"
    plots.apply_style()
    plot_tbl = tbl.copy()
    if args.h5ad and plot_tbl["x_fullres"].notna().any():
        sf = scale.get(f"tissue_{args.image}_scalef", 1.0) if image is not None else 1.0
        plot_tbl["x_plot"] = plot_tbl["x_fullres"] * sf
        plot_tbl["y_plot"] = plot_tbl["y_fullres"] * sf
        diameter = float(scale.get("spot_diameter_fullres", 100.0)) * sf
    else:
        plot_tbl["x_plot"] = plot_tbl["array_col"]
        plot_tbl["y_plot"] = plot_tbl["array_row"]
        diameter = 0.9
    made = [("spatial_detections", plots.spatial_detection_map(plot_tbl, image, diameter)),
            ("spatial_clones", plots.spatial_clone_map(plot_tbl, image, diameter,
                                                       min_spots=args.min_clone_spots)),
            ("detection_vs_depth", plots.detection_vs_depth(tbl))]
    binned = sp.bin_array(tbl, args.bin_size)
    if not binned.empty and binned["x"].notna().any():
        sf = scale.get(f"tissue_{args.image}_scalef", 1.0) if image is not None else 1.0
        b = binned.copy()
        b["x"] = b["x"] * sf
        b["y"] = b["y"] * sf
        made.append(("binned_density",
                     plots.spatial_binned_density(b, diameter * args.bin_size * 0.9)))
    if not args.no_stats:
        made.append(("clone_clustering",
                     plots.clone_clustering_plot(qc.get("clone_clustering"))))
    fmts = tuple(args.formats.split(","))
    for name, fig in made:
        plots.save_figure(fig, os.path.join(figdir, name), fmts)
    print(f"\nwrote {tbl_path}")
    print(f"      {args.out}.spatial_qc.json")
    print(f"      {len(made)} figures in {figdir}/")
    return 0


def cmd_report(args):
    """Draw every figure for a finished run.

    The figures are otherwise only reachable from the app or a notebook, which
    makes them awkward to regenerate and impossible to cite in a methods
    section. This renders the same functions from a shell.
    """
    _need("matplotlib", "plots")        # plots imports it at module level
    from . import plots
    plots.apply_style()
    pre, out = args.prefix, args.out
    os.makedirs(out, exist_ok=True)

    def maybe(path):
        return plots.load_json(path) if os.path.exists(path) else None

    scan = maybe(args.scan) if args.scan else None
    eqc = maybe(pre + ".extract_qc.json")
    aqc = maybe(pre + ".assign_qc.json")
    asg = (plots.load_assignment(pre + ".clone_assignment.tsv")
           if os.path.exists(pre + ".clone_assignment.tsv") else None)

    made = []
    if scan:
        made.append(("read_length", plots.read_length_hist(scan)))
        in_scan = scan.get("constructs") or {}
        # --construct defaults to one of the bundled names, which is wrong for anyone else's
        # construct. A scan holding exactly one construct names itself.
        name = args.construct
        if name not in in_scan and len(in_scan) == 1:
            name = next(iter(in_scan))
            print(f"  --scan: using construct {name!r} from the scan report")
        if name not in in_scan:
            print(f"  --scan: no construct {args.construct!r} in that scan report "
                  f"(it has: {', '.join(in_scan) or 'none'}); skipping the barcode-span figure")
        elif "barcode_span_lengths" not in in_scan[name]:
            print("  --scan: a short-read scan records no barcode-span lengths, because the "
                  "parser takes a fixed window there; skipping that figure")
        else:
            made.append(("barcode_span", plots.barcode_span_hist(scan, name)))
    if eqc:
        made.append(("recovery_funnel", plots.recovery_funnel(extract_qc=eqc)))
        if eqc.get("clone_informed"):
            made.append(("clone_informed",
                         plots.clone_composition_before_after(
                             {"clone_composition_before": eqc["clone_informed"]["composition_before"],
                              "clone_composition_after": eqc["clone_informed"]["composition_after"]})))
    if aqc:
        made += [("clone_sizes", plots.clone_abundance_rank(aqc)),
                 ("calls", plots.call_breakdown(aqc))]
    if asg is not None:
        made += [("umi_knee", plots.umi_knee(asg)),
                 ("top_fraction", plots.top_fraction_hist(asg, min_frac=args.min_frac))]
    if not made:
        raise SystemExit(f"Nothing to draw from prefix {pre!r} -- run extract and "
                         "assign first, and pass --scan for the scan figures.")
    for name, fig in made:
        paths = plots.save_figure(fig, os.path.join(out, name), tuple(args.formats.split(",")))
        print(f"  {name:18s} {' '.join(os.path.basename(p) for p in paths)}")
    print(f"\nwrote {len(made)} figures to {out}")
    return 0


def _app_command(app, port):
    """The streamlit invocation, separated out so a test can assert it stays headless.

    `sys.executable -m streamlit`, not a bare `streamlit`: a PATH lookup finds whichever
    streamlit happens to be first, which may be in a different environment from this package.
    Bound to localhost because the default serves the UI, and the user's data paths, on every
    interface. Always `--server.headless true`: without it, Streamlit's first run on a machine
    with no ~/.streamlit/credentials.toml stops at an interactive "Email:" prompt on stdin, so
    `scorer app` hangs with no output and no indication of what it is waiting for.
    """
    return [sys.executable, "-m", "streamlit", "run", app,
            "--server.port", str(port), "--server.address", "127.0.0.1",
            "--server.headless", "true",
            # No telemetry: this UI is pointed at unpublished sequencing data, and the file
            # paths alone can name a project, a collaborator or a patient cohort.
            "--browser.gatherUsageStats", "false"]


def cmd_app(args):
    """Launch the Streamlit app without the user needing to know its path."""
    app = os.path.join(HERE, "app.py")
    # `sys.executable -m streamlit`, not a bare `streamlit`: a PATH lookup finds whichever
    # streamlit happens to be first, which may be in a different environment from this package.
    # Bind to localhost -- the default serves the UI, and the user's data paths, on every interface.
    _need("streamlit", "app")          # else this prints a URL and then dies on the import
    cmd = _app_command(app, args.port)
    url = f"http://127.0.0.1:{args.port}"
    print(f"scorer app  ->  {url}\n(ctrl-C to stop)")
    if not args.headless:
        # Streamlit's own browser-opening is tied to non-headless mode, which is what triggers
        # the email prompt, so open it here instead once the server has had time to bind.
        threading.Timer(2.0, lambda: webbrowser.open(url)).start()
    try:
        return subprocess.call(cmd)
    except FileNotFoundError:
        raise SystemExit(
            "streamlit is not installed in this environment.\n"
            "  conda create -n scorer -c conda-forge python=3.12 streamlit \\\n"
            "      matplotlib pandas numpy anndata h5py regex watchdog pigz\n"
            "  conda activate scorer && pip install -e .")


def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--version", action="version", version=f"scorer {__version__}")
    sub = p.add_subparsers(dest="cmd", required=True)

    def io_args(s):
        s.add_argument("--fastq-dir", default=".", help="directory holding the FASTQ pair")
        s.add_argument("--r1", help="R1 FASTQ (overrides --fastq-dir)")
        s.add_argument("--r2", help="R2 FASTQ (overrides --fastq-dir)")
        s.add_argument("--constructs", help="constructs.json (default: alongside this script)")
        s.add_argument("--anchor-mismatch", type=int, default=2,
                       help="substitutions tolerated in a constant anchor (default 2)")

    s = sub.add_parser("scan",
                       help="diagnose a FASTQ pair or Cell Ranger BAM before the pipeline")
    io_args(s)
    s.add_argument("--bam", help="scan a Cell Ranger BAM instead of a FASTQ pair (see "
                                 "`scorer extract --bam`)")
    s.add_argument("--bam-all-reads", action="store_true",
                   help="with --bam, scan every alignment rather than the unplaced section only")
    s.add_argument("-n", type=int, default=200_000, help="read pairs to sample (default 200k)")
    s.add_argument("--top", type=int, default=15, help="top barcodes to list (default 15)")
    s.add_argument("--min-pct", type=float, default=1.0,
                   help="%% of reads a construct must hit to be called present (default 1)")
    s.add_argument("--json", help="also write the scan report as JSON to this path")
    s.set_defaults(func=cmd_scan)

    s = sub.add_parser("extract",
                       help="FASTQ pair or Cell Ranger BAM -> per-(cell, clone) UMI counts")
    io_args(s)
    s.add_argument("--bam",
                   help="read a Cell Ranger possorted_genome_bam.bam instead of a FASTQ pair: "
                        "transgene reads align to no reference, so they sit unplaced in the GEX "
                        "BAM with CB/UB already corrected. Needs samtools and the .bai. For a "
                        "multiplexed `cellranger multi` run point this at "
                        "unassigned_alignments.bam instead")
    s.add_argument("--bam-all-reads", action="store_true",
                   help="with --bam, scan every alignment rather than only the unplaced "
                        "section, for the few barcode reads that happen to align somewhere "
                        "(0.005%% of them in the library this was measured on). Slower by the "
                        "size of the BAM, and needs no index")
    s.add_argument("--construct", required=True, help="sCORE or FlexTrack")
    s.add_argument("--out", required=True, help="output prefix")
    s.add_argument("--cell-whitelist",
                   help="Cell Ranger barcodes.tsv(.gz) for the matching GEX library")
    s.add_argument("--cb-len", type=int, default=16, help="cell barcode length (default 16)")
    s.add_argument("--umi-len", type=int, default=12,
                   help="UMI length: 12 for 10x v3/5', 10 for 3' v2 (default 12)")
    s.add_argument("--max-reads", type=int,
                   help="stop after N read pairs, or N BAM records with --bam (testing)")
    s.add_argument("--min-bc-len", type=int,
                   help="accept a truncated clone barcode down to this length")
    s.add_argument("--no-3p-check", action="store_true",
                   help="do not require the 3' anchor to sit flush against the barcode")
    s.add_argument("--progress-file",
                   help="write machine-readable progress here (used by the app)")
    s.add_argument("--forward-only", action="store_true",
                   help="do not also search the reverse complement of R2")
    s.add_argument("--merge-ratio", type=float, default=5.0,
                   help="fold a de novo barcode into a 1-mismatch neighbour this many "
                        "times more abundant; 0 disables (default 5)")
    s.add_argument("--collapse-umis", action="store_true", default=True,
                   help="adjacency-collapse 1-mismatch UMIs within a pair (default on)")
    s.add_argument("--no-collapse-umis", dest="collapse_umis", action="store_false")
    s.add_argument("--min-umi-per-pair", type=int, default=1,
                   help="drop (cell, clone) pairs below this many UMIs (default 1)")
    s.set_defaults(func=cmd_extract)

    s = sub.add_parser("assign", help="call one clone per cell from the counts table")
    s.add_argument("--counts", required=True, help="*.cb_clone_umi.tsv from extract")
    s.add_argument("--out", required=True, help="output prefix")
    s.add_argument("--method", choices=METHODS + ("auto",), default="auto",
                   help="auto (default): ambient when the library has enough near-empty "
                        "droplets to estimate the background, otherwise dominance (the rule the "
                        "app recommends; the choice and reason are logged and kept in "
                        "*.assign_qc.json). "
                        "dominance: the top clone must hold --min-frac of the cell. "
                        "ambient: the clone must be enriched over the ambient profile. "
                        "majority: the clone with the most UMIs wins (a plurality; a tie for "
                        "the top stays uncalled); it also calls droplets that hold only "
                        "background. Use ambient when the assignment rate falls as "
                        "cells get deeper -- that is contamination, not weak data.")
    s.add_argument("--fdr", type=float, default=0.01,
                   help="ambient method: FDR across all (cell, clone) tests (default 0.01)")
    s.add_argument("--ambient-max-umi", type=int, default=3,
                   help="ambient method: droplets at or below this depth estimate the "
                        "background profile (default 3, widened automatically if thin)")
    s.add_argument("--min-umi", type=int, default=3,
                   help="UMIs the top barcode needs to be callable (default 3)")
    s.add_argument("--min-frac", type=float, default=0.7,
                   help="share of the cell's UMIs the top barcode needs (default 0.7)")
    s.add_argument("--multiplet-frac", type=float, default=0.2,
                   help="a runner-up above this share flags a multiplet (default 0.2)")
    s.add_argument("--min-bc-total-umi", type=int, default=3,
                   help="drop clone barcodes below this many UMIs library-wide (default 3)")
    s.add_argument("--matrix", action="store_true", help="also write the wide cell x clone matrix")
    s.add_argument("--max-matrix-bytes", type=float, default=5e8,
                   help="skip the wide matrix above this estimated size (default 500 MB)")
    s.add_argument("--top", type=int, default=15)
    s.set_defaults(func=cmd_assign)

    s = sub.add_parser("report", help="draw every figure for a finished run")
    s.add_argument("--prefix", required=True,
                   help="the --out prefix used for extract and assign")
    s.add_argument("--out", required=True, help="directory to write figures into")
    s.add_argument("--scan", help="a scan JSON, for the scan-stage figures")
    s.add_argument("--construct", default="sCORE",
                   help="which construct in the --scan report to draw; "
                        "ignored if that report holds exactly one")
    s.add_argument("--formats", default="svg,pdf,png")
    s.add_argument("--min-frac", type=float, default=0.7,
                   help="draw the assign threshold on the confidence histogram")
    s.set_defaults(func=cmd_report)

    s = sub.add_parser("app", help="launch the Streamlit interface")
    s.add_argument("--port", type=int, default=8501)
    s.add_argument("--headless", action="store_true")
    s.set_defaults(func=cmd_app)

    s = sub.add_parser("spatial", help="map clone detections onto Visium spot coordinates")
    s.add_argument("--counts", required=True, help="*.cb_clone_umi.tsv from extract")
    s.add_argument("--out", required=True, help="output prefix")
    s.add_argument("--h5ad", help="spatial .h5ad: coordinates, H&E image and per-spot depth")
    s.add_argument("--library-id", help="key under uns['spatial'] (default: the only one)")
    s.add_argument("--coordinates",
                   help="fallback: visium-vN_coordinates.txt (array space, no image)")
    s.add_argument("--spot-whitelist",
                   help="visium-vN.txt; spots here but absent from --h5ad are off-tissue "
                        "and act as the background comparison")
    s.add_argument("--image", choices=("hires", "lowres", "none"), default="hires")
    s.add_argument("--assignment", help="optional *.clone_assignment.tsv")
    s.add_argument("--min-clone-umi", type=int, default=1,
                   help="drop clone barcodes below this many UMIs library-wide (default 1)")
    s.add_argument("--min-clone-spots", type=int, default=5,
                   help="clones below this many detected spots are pooled as 'other', and "
                        "are not tested for clustering (default 5)")
    s.add_argument("--bin-size", type=int, default=5,
                   help="array bins for the density map (default 5)")
    s.add_argument("--permutations", type=int, default=10_000)
    s.add_argument("--seed", type=int, default=0)
    s.add_argument("--formats", default="svg,pdf,png")
    s.add_argument("--no-stats", action="store_true", help="draw the maps, skip the tests")
    s.set_defaults(func=cmd_spatial)

    s = sub.add_parser("attach", help="write the assignment into an .h5ad")
    s.add_argument("--h5ad", required=True)
    s.add_argument("--assignment", required=True, help="*.clone_assignment.tsv from assign")
    s.add_argument("--out", help="output .h5ad (default: overwrite input)")
    s.add_argument("--prefix", default="clone_", help="obs column prefix (default clone_)")
    s.set_defaults(func=cmd_attach)

    def ont_common(s):
        s.add_argument("reads", nargs="+",
                       help="FASTQ file(s) or directory/directories of them")
        s.add_argument("--constructs")
        s.add_argument("--construct", help="restrict to one construct")
        s.add_argument("--cb-len", type=int, default=16)
        s.add_argument("--umi-len", type=int, default=12)
        s.add_argument("--anchor-error", type=int,
                       help="edit distance allowed in an anchor (default: len/6)")

    s = sub.add_parser("ont-scan", help="diagnose Nanopore reads (single-end, both strands)")
    ont_common(s)
    s.add_argument("-n", type=int, default=100_000, help="reads to sample (default 100k)")
    s.add_argument("--top", type=int, default=15)
    s.add_argument("--json", help="also write the scan report as JSON to this path")
    s.set_defaults(func=cmd_ont_scan)

    s = sub.add_parser("ont-extract", help="Nanopore reads -> per-(cell, clone) UMI counts")
    ont_common(s)
    s.add_argument("--out", required=True)
    s.add_argument("--cell-whitelist", help="10x barcode whitelist, if you have one")
    s.add_argument("--max-reads", type=int)
    s.add_argument("--cb-max-dist", type=int, default=2,
                   help="edit distance for cell barcode correction (default 2)")
    s.add_argument("--cb-min-count", type=int, default=3,
                   help="reads needed for a cell barcode to seed a cluster (default 3)")
    s.add_argument("--no-cb-correct", action="store_true",
                   help="use cell barcodes exactly as read, with no correction")
    s.add_argument("--clone-max-dist", type=int, default=1,
                   help="edit distance for collapsing clone barcodes (default 1). "
                        "Keep this at 1 for a short degenerate barcode: for a random "
                        "N9, two genuinely distinct clones sit 2 edits apart often "
                        "enough that distance 2 merges real clones together.")
    s.add_argument("--clone-informed-cb", action="store_true",
                   help="second-chance cell barcode correction against the cells "
                        "already seen with the same clone, at a relaxed edit "
                        "distance. OFF by default: it is a prior on clone "
                        "abundance and can distort clone composition, so check "
                        "clone_informed.enrichment_vs_baseline in the QC before "
                        "trusting a run that used it.")
    s.add_argument("--clone-informed-dist", type=int, default=3,
                   help="edit distance for the clone-informed retry (default 3)")
    s.add_argument("--progress-file",
                   help="write machine-readable progress here (used by the app)")
    s.add_argument("--merge-ratio", type=float, default=5.0,
                   help="fold a clone barcode into a near neighbour this many times "
                        "more abundant; 0 disables (default 5)")
    s.add_argument("--min-umi-per-pair", type=int, default=1)
    s.add_argument("--no-collapse-umis", dest="collapse_umis", action="store_false",
                   help="count every distinct UMI string as a molecule, instead of folding "
                        "a UMI within --umi-max-dist edits of a more abundant one in the "
                        "same (cell, clone) into it")
    s.add_argument("--umi-max-dist", type=int, default=1,
                   help="edit distance for UMI collapsing (default 1)")
    s.set_defaults(func=cmd_ont_extract)

    args = p.parse_args()
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
