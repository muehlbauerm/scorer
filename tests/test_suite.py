"""Cross-platform regression suite.

The checks live in simulate.py / test_scale.py / test_ambient.py at the repo root and were driven by
test_all.sh, which needs bash and so cannot run on Windows or in a CI matrix that includes it.

Runs two ways, so neither CI nor a user with a bare interpreter is blocked:
    pytest -q                 (CI; the matrix installs pytest)
    python tests/test_suite.py  (no pytest required)
"""
import ast
import io
import json
import pathlib
import subprocess
import sys
import tempfile
import tokenize

ROOT = pathlib.Path(__file__).resolve().parent.parent
SCRIPTS = ["test_scale.py", "test_ambient.py"]


def _run(script, *args):
    return subprocess.run([sys.executable, str(ROOT / script), *args],
                          capture_output=True, text=True, cwd=ROOT)


def _check_invariants(script):
    r = _run(script)
    assert r.returncode == 0, f"{script} failed:\n{r.stdout[-3000:]}\n{r.stderr[-2000:]}"


def _check_end_to_end(tmp):
    """simulate -> extract -> assign, on a library whose ground truth the simulator wrote."""
    tmp = pathlib.Path(tmp)
    out = tmp / "sim"
    r = _run("simulate.py", "--construct", "sCORE", "--out", str(out),
             "--cells", "300", "--clones", "12", "--umis-per-cell", "20")
    assert r.returncode == 0, r.stderr[-2000:]
    r1 = out / "sim_S1_L001_R1_001.fastq.gz"
    r2 = out / "sim_S1_L001_R2_001.fastq.gz"
    assert r1.exists() and r2.exists(), f"simulate.py wrote no FASTQ pair into {out}"
    # through the CLI as a subprocess: that is how users invoke it, and it exercises the console
    # entry point rather than an internal function
    def cli(*args):
        return subprocess.run([sys.executable, "-m", "scorer.cli", *args],
                              capture_output=True, text=True, cwd=ROOT)

    # --fastq-dir also exercises the R1/R2 discovery that the uppercase-extension fix touched
    r = cli("extract", "--fastq-dir", str(out), "--construct", "sCORE",
            "--cell-whitelist", str(out / "barcodes.tsv"), "--out", str(tmp / "x"))
    assert r.returncode == 0, r.stderr[-2000:]
    counts = tmp / "x.cb_clone_umi.tsv"
    assert counts.exists() and counts.read_text().count("\n") > 1, "no usable reads recovered"
    # into a directory that does not exist yet: assign used to crash here after doing all the work
    r = cli("assign", "--counts", str(counts), "--out", str(tmp / "sub" / "a"))
    assert r.returncode == 0, r.stderr[-2000:]
    assert (tmp / "sub" / "a.clone_assignment.tsv").exists(), "assign did not create its output dir"


# Anchors that appear in neither bundled vector, so this really is someone else's construct.
_OWN_CONSTRUCT = {
    "myTag": {
        "barcode_len": 14,
        "up_anchor": "TTCAGGACGCATTGACCTGAG",
        "down_anchor": "GCAAGTTCACGTATCCGATAC",
        "whitelist": None,
    }
}


def _check_clone_informed_distance(tmp):
    """The clone-informed path runs at max_dist=3 and must be exact there too.

    It reuses BarcodeCorrector against one clone's own cell barcodes, so it inherits whatever
    that index can reach. The positioned k-mer index could not reach three deletions at ANY
    candidate-set size: three deletions shift a surviving segment by three and its slack was
    fixed at one position. Measured on the same planted queries it recovered 50.3% of
    three-deletion neighbours at 50 candidates and 47.7% at 5,000. The partition filter derives
    its probe shifts from max_dist, so it reaches them.
    """
    import random
    from scorer.ont import BarcodeCorrector, bounded_edit
    rnd = random.Random(1)
    rand = lambda: "".join(rnd.choice("ACGT") for _ in range(16))

    def mut(s, nsub=0, ndel=0, nins=0):
        s = list(s)
        for i in rnd.sample(range(len(s)), nsub):
            s[i] = rnd.choice([b for b in "ACGT" if b != s[i]])
        for i in sorted(rnd.sample(range(len(s)), ndel), reverse=True):
            s.pop(i)
        for _ in range(nins):
            s.insert(rnd.randrange(len(s) + 1), rnd.choice("ACGT"))
        return "".join(s)

    for n in (50, 5_000):
        seeds = {rand(): 5 for _ in range(n)}
        c = BarcodeCorrector(seeds, min_count=1, max_dist=3)
        pos = {b: i for i, b in enumerate(c.seeds)}
        for name, a, b, ins in (("sub3", 3, 0, 0), ("del3", 0, 3, 0),
                                ("sub2+del1", 2, 1, 0), ("del2+ins1", 0, 2, 1)):
            missed = tot = 0
            for _ in range(120):
                s = rnd.choice(c.seeds)
                q = mut(s, a, b, ins)
                if bounded_edit(q, s, 3) > 3:
                    continue
                tot += 1
                cands, _, _ = c.candidates(q)
                missed += pos[s] not in cands
            assert missed == 0, (f"max_dist=3, {n} candidates, {name}: filter dropped "
                                 f"{missed} of {tot} true neighbours")


def _check_own_construct(tmp):
    """A construct with no vector here must simulate, extract and assign.

    This is what a new user does before spending a sequencing run: write the JSON, make a
    synthetic library from it, and see whether the definition actually parses their reads.
    It only works if simulate.py builds the context from the construct's own anchors
    instead of looking the construct up in refs/flanks.fa.
    """
    tmp = pathlib.Path(tmp)
    cj = tmp / "my.json"
    cj.write_text(json.dumps(_OWN_CONSTRUCT), encoding="utf-8")
    out = tmp / "sim"

    r = _run("simulate.py", "--constructs", str(cj), "--construct", "myTag",
             "--out", str(out), "--cells", "120", "--clones", "6", "--umis-per-cell", "8")
    assert r.returncode == 0, r.stderr[-2000:]
    assert (out / "sim_S1_L001_R2_001.fastq.gz").exists(), "no FASTQ pair written"

    def cli(*args):
        return subprocess.run([sys.executable, "-m", "scorer.cli", *args],
                              capture_output=True, text=True, cwd=ROOT)

    r = cli("scan", "--fastq-dir", str(out), "--constructs", str(cj))
    assert r.returncode == 0, r.stderr[-2000:]
    assert "myTag detected" in r.stdout, f"scan did not find the construct:\n{r.stdout[-800:]}"

    r = cli("extract", "--fastq-dir", str(out), "--constructs", str(cj), "--construct", "myTag",
            "--cell-whitelist", str(out / "barcodes.tsv"), "--out", str(tmp / "x"))
    assert r.returncode == 0, r.stderr[-2000:]
    r = cli("assign", "--counts", str(tmp / "x.cb_clone_umi.tsv"), "--out", str(tmp / "x"))
    assert r.returncode == 0, r.stderr[-2000:]
    calls = (tmp / "x.clone_assignment.tsv").read_text().splitlines()
    assigned = sum(1 for l in calls[1:] if "\tassigned" in l)
    assert assigned > 60, f"only {assigned} of ~120 cells assigned on a clean simulation"

    # the mistake this exists to catch: a declared length that is not the real one
    wrong = json.loads(json.dumps(_OWN_CONSTRUCT))
    wrong["myTag"]["barcode_len"] = 11
    wj = tmp / "wrong.json"
    wj.write_text(json.dumps(wrong), encoding="utf-8")
    r = cli("extract", "--fastq-dir", str(out), "--constructs", str(wj), "--construct", "myTag",
            "--out", str(tmp / "w"))
    both = r.stdout + r.stderr
    assert r.returncode != 0, "a wrong barcode_len silently produced a result"
    assert "bad_3p_anchor" in both, f"wrong length not diagnosed:\n{both[-800:]}"

    # anchors that cannot match anything should be refused before a library is built
    low = json.loads(json.dumps(_OWN_CONSTRUCT))
    low["myTag"]["up_anchor"] = low["myTag"]["up_anchor"].lower()
    lj = tmp / "low.json"
    lj.write_text(json.dumps(low), encoding="utf-8")
    r = _run("simulate.py", "--constructs", str(lj), "--construct", "myTag",
             "--out", str(tmp / "low"))
    assert r.returncode != 0 and "uppercase ACGT" in (r.stdout + r.stderr), \
        "a lowercase anchor was accepted"


def _check_report_scan(tmp):
    """`report --scan` must survive a short-read scan report.

    The two scan reports do not carry the same keys: only `ont-scan` measures the clone-barcode
    span, because the short-read parser takes a fixed window after the 5' anchor. `report` drew
    the span figure unconditionally, so the documented command died with
    KeyError: 'barcode_span_lengths' after the other figures had already been written.

    Needs matplotlib; skipped when the plots extra is absent.
    """
    try:
        import matplotlib  # noqa: F401
    except ImportError:
        return
    tmp = pathlib.Path(tmp)
    out = tmp / "sim"
    r = _run("simulate.py", "--construct", "sCORE", "--out", str(out),
             "--cells", "120", "--clones", "6", "--umis-per-cell", "8")
    assert r.returncode == 0, r.stderr[-2000:]

    def cli(*args):
        return subprocess.run([sys.executable, "-m", "scorer.cli", *args],
                              capture_output=True, text=True, cwd=ROOT)

    scan = tmp / "illumina.scan.json"
    r = cli("scan", "--fastq-dir", str(out), "--json", str(scan))
    assert r.returncode == 0, r.stderr[-2000:]
    r = cli("extract", "--fastq-dir", str(out), "--construct", "sCORE", "--out", str(tmp / "x"))
    assert r.returncode == 0, r.stderr[-2000:]
    r = cli("assign", "--counts", str(tmp / "x.cb_clone_umi.tsv"), "--out", str(tmp / "x"))
    assert r.returncode == 0, r.stderr[-2000:]

    figs = tmp / "figs"
    r = cli("report", "--prefix", str(tmp / "x"), "--scan", str(scan), "--out", str(figs))
    both = r.stdout + r.stderr
    assert r.returncode == 0, f"report --scan failed on a short-read scan:\n{both[-1500:]}"
    assert "barcode_span_lengths" not in both, f"leaked a KeyError:\n{both[-800:]}"
    assert "skipping that figure" in both, f"skipped the span figure without saying why:\n{both[-800:]}"
    assert (figs / "read_length.svg").exists(), "the figure that does work was not drawn"
    assert not (figs / "barcode_span.svg").exists(), "drew a span figure from data that has none"

    # a construct that is not in the report must be reported, not crashed on
    r = cli("report", "--prefix", str(tmp / "x"), "--scan", str(scan),
            "--construct", "nope", "--out", str(tmp / "figs2"))
    assert r.returncode == 0, (r.stdout + r.stderr)[-1500:]
    assert "no construct 'nope'" in (r.stdout + r.stderr), "unknown construct not reported"


def _check_truncation(tmp):
    """A truncated input must fail loudly, not quietly return a fraction of the reads.

    This is the regression that matters most: `gzip -cd` exits non-zero on a cut stream, but the
    reader only saw the stream stop, so half a run became the whole run with a normal summary and
    exit 0. Both halves are cut here, because cutting one is already caught by the pair-length
    check and so would not exercise the decompressor's exit code.
    """
    tmp = pathlib.Path(tmp)
    out = tmp / "sim"
    assert _run("simulate.py", "--construct", "sCORE", "--out", str(out),
                "--cells", "150", "--clones", "6", "--umis-per-cell", "20").returncode == 0
    for r in ("R1", "R2"):
        src = out / f"sim_S1_L001_{r}_001.fastq.gz"
        (out / f"cut_S1_L001_{r}_001.fastq.gz").write_bytes(src.read_bytes()[: src.stat().st_size // 2])

    def cli(*args):
        return subprocess.run([sys.executable, "-m", "scorer.cli", *args],
                              capture_output=True, text=True, cwd=ROOT)

    r = cli("extract", "--r1", str(out / "cut_S1_L001_R1_001.fastq.gz"),
            "--r2", str(out / "cut_S1_L001_R2_001.fastq.gz"),
            "--construct", "sCORE", "--out", str(tmp / "cut"))
    assert r.returncode != 0, "a truncated .gz was accepted and exited 0"
    assert "truncated" in (r.stdout + r.stderr).lower(), f"unhelpful message:\n{r.stdout}{r.stderr}"
    assert not (tmp / "cut.cb_clone_umi.tsv").exists(), "partial counts were written anyway"

    # the same machinery must not fire on a deliberate early stop
    r = cli("extract", "--r1", str(out / "sim_S1_L001_R1_001.fastq.gz"),
            "--r2", str(out / "sim_S1_L001_R2_001.fastq.gz"), "--max-reads", "50",
            "--construct", "sCORE", "--out", str(tmp / "capped"))
    assert r.returncode == 0, f"--max-reads was mistaken for truncation:\n{r.stderr[-1500:]}"


def _check_missing_input(tmp):
    """A path that is not there must not be diagnosed as a corrupt file.

    An unmatched shell glob arrives as an unexpanded pattern, which the decompressor cannot stat.
    The first version of the truncation check reported that as "truncated or corrupt ...
    re-download", which points the user at a transfer problem that does not exist.
    """
    tmp = pathlib.Path(tmp)
    out = tmp / "out"
    r = subprocess.run([sys.executable, "-m", "scorer.cli", "ont-extract",
                        str(tmp / "nope_*.fastq.gz"), "--construct", "sCORE", "--out", str(out)],
                       capture_output=True, text=True, cwd=ROOT)
    msg = (r.stdout + r.stderr).lower()
    assert r.returncode != 0, "a missing input exited 0"
    assert "no such file" in msg, f"expected a missing-file message, got:\n{msg[-800:]}"
    assert "truncated" not in msg and "corrupt" not in msg, \
        f"a missing file was misdiagnosed as corrupt:\n{msg[-800:]}"
    assert not (tmp / "out.cb_clone_umi.tsv").exists(), "wrote output despite failing"


_FSTRING_START = getattr(tokenize, "FSTRING_START", None)     # 3.12+ splits f-strings up
_FSTRING_MIDDLE = getattr(tokenize, "FSTRING_MIDDLE", None)
_FSTRING_END = getattr(tokenize, "FSTRING_END", None)
_ESCAPES = {"n": "\n", "t": "\t", "r": "\r", "f": "\f", "v": "\v", "0": "\0"}
_NO_SPACE_BEFORE = ")]}.,;:!?'’"
_NO_SPACE_AFTER = "([{-–—/"
_QUOTES = ('"""', "'''", '"', "'")


def _unescape_edge(body, israw):
    """The character a raw literal body really ends with; None when unknowable."""
    if not body:
        return None
    if israw:
        return body[-1]
    run = len(body) - len(body.rstrip("\\"))          # trailing backslashes
    if run % 2:
        return None                                   # ends mid-escape
    if len(body) >= 2 and body[-2] == "\\":
        return _ESCAPES.get(body[-1], body[-1])       # \n, \t, ... -> the real character
    return body[-1]


def _literal_edges(src):
    """(first, last) characters of the string literal written as `src`; None where unknown."""
    i = 0
    while i < len(src) and src[i] not in "\"'":
        i += 1
    prefix, rest = src[:i].lower(), src[i:]
    quote = next((q for q in _QUOTES if rest.startswith(q)), None)
    if quote is None:
        return None, None
    body = rest[len(quote):-len(quote)]
    if not body:
        return None, None
    if "f" not in prefix:
        try:                                          # exact: Python does the unescaping
            value = ast.literal_eval(src)
        except (ValueError, SyntaxError):
            return None, None
        return (value[0], value[-1]) if isinstance(value, str) and value else (None, None)
    israw = "r" in prefix
    first = None if body.startswith("{") and not body.startswith("{{") else body[0]
    last = None if body.endswith("}") and not body.endswith("}}") else _unescape_edge(body, israw)
    return first, last


def _literals(toks):
    """Group a token stream into string literals: (row, first, last, first_idx, last_idx).

    On 3.10/3.11 an f-string is one STRING token; on 3.12+ it arrives as FSTRING_START, its
    pieces, then FSTRING_END, so the edges come from the first and last piece instead. An edge
    that is a placeholder makes it unknown -- the substituted value could end in anything.
    """
    out, i = [], 0
    while i < len(toks):
        t = toks[i]
        if t.type == tokenize.STRING:
            first, last = _literal_edges(t.string)
            out.append((t.start[0], first, last, i, i))
            i += 1
        elif _FSTRING_START is not None and t.type == _FSTRING_START:
            depth, j = 1, i + 1
            while j < len(toks) and depth:
                if toks[j].type == _FSTRING_START:
                    depth += 1
                elif toks[j].type == _FSTRING_END:
                    depth -= 1
                j += 1
            inner = toks[i + 1:j - 1]
            israw = "r" in t.string.lower()
            if not inner:
                first = last = None
            else:
                first = (inner[0].string[0]
                         if inner[0].type == _FSTRING_MIDDLE and inner[0].string else None)
                last = (_unescape_edge(inner[-1].string, israw)
                        if inner[-1].type == _FSTRING_MIDDLE else None)
            out.append((t.start[0], first, last, i, j - 1))
            i = j
        else:
            i += 1
    return out


def _string_join_problems(source, label="<source>"):
    """Joins in `source` where two adjacent literals glue two words together."""
    toks = [tok for tok in tokenize.generate_tokens(io.StringIO(source).readline)
            if tok.type not in (tokenize.NL, tokenize.NEWLINE, tokenize.COMMENT,
                                tokenize.INDENT, tokenize.DEDENT)]
    bad = []
    lits = _literals(toks)
    for (row, _, last, _, end_a), (_, first, _, start_b, _) in zip(lits, lits[1:]):
        if start_b != end_a + 1:              # something between them: not a concatenation
            continue
        if last is None or first is None:     # a placeholder edge; nothing can be concluded
            continue
        if last.isspace() or first.isspace():
            continue
        if last in _NO_SPACE_AFTER or first in _NO_SPACE_BEFORE:
            continue
        bad.append(f"{label}:{row}  ...{last!r} + {first!r}...")
    return bad


_JOIN_CASES = [
    # (should be reported, source, what it pins down)
    (True,  'x = "abc." "Next"',           "plain + plain: the bug this exists for"),
    (True,  'x = f"count {n}." "Next"',    "f-string on the left"),
    (True,  'x = "total:" f"x {n}"',       "f-string on the right"),
    (True,  'x = f"a {n}b." f"More {m}"',  "f-strings on both sides"),
    (True,  'x = r"abc." "Next"',          "raw string"),
    (True,  "x = 'abc.' 'Next'",           "single quotes"),
    (True,  'x = """abc.""" "Next"',       "triple quotes"),
    (True,  'x = "see" "(a)"',             "renders see(a): the space is missing"),
    (False, 'x = "abc. " "Next"',          "space ends the left piece"),
    (False, 'x = "abc." " Next"',          "space starts the right piece"),
    (False, 'x = f"abc {n}" "Next"',       "left edge is a placeholder: unknowable"),
    (False, 'x = "total:" f"{n} cells"',   "right edge is a placeholder: unknowable"),
    (False, 'x = f"{a}" f"{b}"',           "both edges placeholders"),
    (False, 'x = "path/" "file.txt"',      "a slash wants no space"),
    (False, 'x = "done" ")."',             "closing punctuation"),
    (False, 'x = "a-" "b"',                "a hyphen wants no space"),
    (False, r'x = "line1\n" "line2"',      "escaped newline"),
    (False, r'x = f"a {n}\n" "next"',      "escaped newline inside an f-string"),
    (False, 'x = "a" + "b"',               "explicit +: not a concatenation"),
]


def _check_join_detector():
    """The join check must catch what it claims to, and leave correct code alone.

    f-strings tokenise differently before and after 3.12 (one STRING token, versus
    FSTRING_START/MIDDLE/END), so this runs on whichever interpreter the suite runs on and
    pins the behaviour down on both. Without it, the check could quietly degrade to
    "never reports anything" on one version of the matrix and still look green.
    """
    wrong = []
    for should, src, what in _JOIN_CASES:
        got = bool(_string_join_problems(src, "case"))
        if got != should:
            wrong.append(f"{what}: expected {'a report' if should else 'silence'}, "
                         f"got {_string_join_problems(src, 'case') or 'silence'}  [{src}]")
    assert not wrong, "join detector is wrong on:\n  " + "\n  ".join(wrong)


def _check_string_joins():
    """Adjacent string literals must not glue two words together.

    Python concatenates them with nothing in between, so a message wrapped as
        "... a directory (FASTQs)."
        "Nothing will be uploaded."
    reaches the user as "(FASTQs).Nothing". It is invisible in review -- the source looks like
    two ordinary lines -- and shows up only in the rendered UI, which nobody re-reads once a
    caption is written. f-strings are covered too, except where an edge is a placeholder.
    """
    bad = []
    for path in sorted(ROOT.glob("*.py")) + sorted((ROOT / "scorer").glob("*.py")):
        bad += _string_join_problems(path.read_text(encoding="utf-8"),
                                     str(path.relative_to(ROOT)))
    assert not bad, "string join loses a space:\n  " + "\n  ".join(bad)


def _check_ont_umi_collapse():
    """Nanopore UMI errors are mostly indels, so collapsing must use edit distance.

    A UMI one deletion away from a more abundant UMI in the same (cell, clone) is an error
    copy and must fold into it; a Hamming rule cannot even compare the two because their
    lengths differ. Two UMIs seen equally often must both be kept, since nothing says which
    one is the error. Unrelated UMIs must never fold.
    """
    from scorer.cli import collapse_umis_edit
    assert collapse_umis_edit({"ACGTACGTACGT": 5, "ACGTACGACGT": 1}) == 1, "deletion copy not folded"
    assert collapse_umis_edit({"ACGTACGTACGT": 5, "ACGTACGTTACGT": 1}) == 1, "insertion copy not folded"
    assert collapse_umis_edit({"ACGTACGTACGT": 2, "ACGTACGTACGA": 2}) == 2, "equal counts must both stay"
    assert collapse_umis_edit({"ACGTACGTACGT": 5, "TTTTGGGGCCCC": 1}) == 2, "unrelated UMIs folded"


def _check_app_launch_is_noninteractive():
    """`scorer app` must never stop at a prompt, and must not ship telemetry on by default.

    Streamlit asks for an email on stdin the first time it runs on a machine with no
    ~/.streamlit/credentials.toml. Non-headless, that prompt made `scorer app` hang with no
    output at all -- the worst possible first impression, and invisible in a log.
    """
    from scorer.cli import _app_command
    cmd = _app_command("/tmp/app.py", 8501)
    pairs = list(zip(cmd, cmd[1:]))
    assert ("--server.headless", "true") in pairs, f"not headless: {cmd}"
    assert ("--browser.gatherUsageStats", "false") in pairs, f"telemetry not disabled: {cmd}"
    assert ("--server.address", "127.0.0.1") in pairs, f"not bound to localhost: {cmd}"


def _check_empty_extraction(tmp):
    """Finding nothing must be an error, not a header-only file and "Next: scorer assign".

    The usual way to get here is the wrong --construct, which is easy to do and used to produce a
    run that looked successful all the way through assign.
    """
    tmp = pathlib.Path(tmp)
    out = tmp / "sim"
    assert _run("simulate.py", "--construct", "sCORE", "--out", str(out),
                "--cells", "150", "--clones", "6", "--umis-per-cell", "20").returncode == 0

    def cli(*args):
        return subprocess.run([sys.executable, "-m", "scorer.cli", *args],
                              capture_output=True, text=True, cwd=ROOT)

    r1 = out / "sim_S1_L001_R1_001.fastq.gz"
    r2 = out / "sim_S1_L001_R2_001.fastq.gz"
    r = cli("extract", "--r1", str(r1), "--r2", str(r2),
            "--construct", "FlexTrack", "--out", str(tmp / "wrong"))      # wrong construct
    assert r.returncode != 0, "an empty extraction exited 0"
    assert "Nothing was extracted" in r.stdout + r.stderr, f"no diagnosis:\n{r.stdout[-800:]}"
    assert not (tmp / "wrong.cb_clone_umi.tsv").exists(), "a header-only counts file was left behind"
    assert (tmp / "wrong.extract_qc.json").exists(), "the QC needed to diagnose it was not kept"

    r = cli("extract", "--r1", str(r1), "--r2", str(r2),
            "--construct", "sCORE", "--out", str(tmp / "right"))          # right construct
    assert r.returncode == 0, f"a good extraction was rejected:\n{r.stdout[-800:]}"
    assert (tmp / "right.cb_clone_umi.tsv").exists()


def _check_input_progress(tmp):
    """The app's progress bar is the share of input bytes read, and must track the reads.

    Before this the bar wrapped every million reads, so it said nothing about how far a run had
    got. The fraction comes from the offset of the descriptor the decompressor reads from; if
    that offset stopped being shared (a file passed by name again) it would sit at 0 until each
    file closed. Checked mid-run and at the end, for gzipped and for plain chunks (a run is one
    or the other; mixed, bytes per read differ ~3-fold between them).
    """
    import gzip
    import random
    from scorer.cli import InputBytes, iter_ont_reads
    rng = random.Random(0)
    tmp = pathlib.Path(tmp)
    for gz in (True, False):
        files = []
        for i in range(3):
            f = tmp / (f"chunk{i}.fastq" + (".gz" if gz else ""))
            with (gzip.open(f, "wt") if gz else open(f, "w")) as fh:
                for k in range(10_000):
                    s = "".join(rng.choice("ACGT") for _ in range(rng.randint(200, 400)))
                    fh.write(f"@r{i}_{k}\n{s}\n+\n{'I' * len(s)}\n")
            files.append(str(f))
        track = InputBytes()
        n, seen = 0, []
        for _ in iter_ont_reads(files, track=track):
            n += 1
            if n % 5_000 == 0:
                seen.append((n, track.fraction()))
        kind = "gzipped" if gz else "plain"
        assert n == 30_000, n
        assert all(b >= a for (_, a), (_, b) in zip(seen, seen[1:])), \
            f"{kind}: fraction went backwards: {seen}"
        mid_n, mid_f = seen[len(seen) // 2]
        est = mid_n / mid_f
        assert abs(est - n) / n < 0.10, f"{kind}: mid-run estimate {est:,.0f} vs {n:,} reads"
        assert track.fraction() == 1.0, f"{kind}: fraction after the last file: {track.fraction()}"


def _write_counts(path, rows):
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("cell_barcode\tclone_barcode\tn_umi\tn_reads\n")
        for cb, bc, n in rows:
            fh.write(f"{cb}\t{bc}\t{n}\t{n}\n")


def _assign(counts, out, method):
    r = subprocess.run([sys.executable, "-m", "scorer.cli", "assign", "--counts", str(counts),
                        "--out", str(out), "--method", method],
                       capture_output=True, text=True, cwd=ROOT)
    assert r.returncode == 0, f"assign --method {method} failed:\n{r.stderr[-2000:]}"
    calls = {}
    with open(f"{out}.clone_assignment.tsv", encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = dict(zip(head, line.rstrip("\n").split("\t")))
            calls[f["cell_barcode"]] = (f["call"], f["clone"])
    qc = json.loads(pathlib.Path(f"{out}.assign_qc.json").read_text())
    return calls, qc, r.stderr


def _check_calling_methods(tmp):
    """majority = plurality with ties uncalled; auto follows the app's rule; the background warning.

    A hand-built library: 10,000 near-empty droplets of 3 UMIs drawn from a background that is
    80% clone AAA (enough UMIs for the ambient pool at its default depth), 40 cells of a rare clone
    CCC over that background, and three probe cells: a plurality, a tie and a 2-UMI droplet.
    """
    import random
    tmp = pathlib.Path(tmp)
    rnd = random.Random(7)
    bg = ["AAAAAAAAA"] * 80 + ["GGGGGGGGG"] * 15 + ["CCCCCCCCC"] * 5
    rows = []
    for i in range(10_000):
        draw = collections_counter(rnd.choice(bg) for _ in range(3))
        rows += [(f"E{i:06d}", bc, n) for bc, n in draw.items()]
    for i in range(40):
        draw = collections_counter(rnd.choice(bg) for _ in range(10))
        draw["CCCCCCCCC"] = draw.get("CCCCCCCCC", 0) + 30
        rows += [(f"C{i:06d}", bc, n) for bc, n in draw.items()]
    rows += [("PLURALITY", "AAAAAAAAA", 4), ("PLURALITY", "GGGGGGGGG", 3),
             ("PLURALITY", "CCCCCCCCC", 3),
             ("TIE", "AAAAAAAAA", 5), ("TIE", "GGGGGGGGG", 5),
             ("SHALLOW", "GGGGGGGGG", 2)]
    counts = tmp / "lib.cb_clone_umi.tsv"
    _write_counts(counts, rows)

    maj, qm, _ = _assign(counts, tmp / "maj", "majority")
    assert maj["PLURALITY"] == ("assigned", "AAAAAAAAA"), maj["PLURALITY"]
    assert maj["TIE"] == ("tie", ""), maj["TIE"]
    assert maj["SHALLOW"][0] == "low_umi", maj["SHALLOW"]
    assert qm["method"] == "majority" and qm["method_requested"] == "majority"
    # majority calls the background itself: most 3-UMI empty droplets get a clone
    empties = [v for k, v in maj.items() if k.startswith("E")]
    assert sum(c == "assigned" for c, _ in empties) / len(empties) > 0.5

    dom, _, _ = _assign(counts, tmp / "dom", "dominance")
    # dominance refuses the same cell: its runner-up holds 30% (>= --multiplet-frac 0.2)
    assert dom["PLURALITY"] == ("multiplet", ""), dom["PLURALITY"]

    auto, qa, err = _assign(counts, tmp / "auto", "auto")
    assert qa["method"] == "ambient" and qa["method_requested"] == "auto", qa["method"]
    assert qa["recommendation"]["top_background_clone"] == "AAAAAAAAA"
    assert "WARNING" in err and "AAAAAAAAA makes up" in err, err[-1500:]
    called = [v for k, v in auto.items() if k.startswith("C") and v[0] == "assigned"]
    assert len(called) >= 30 and all(c == "CCCCCCCCC" for _, c in called), called[:5]

    # no near-empty droplets at all: auto must fall back to dominance, as the app recommends
    deep = [(cb, bc, n * 10) for cb, bc, n in rows if cb.startswith("C")]
    counts2 = tmp / "deep.cb_clone_umi.tsv"
    _write_counts(counts2, deep)
    _, qd, err2 = _assign(counts2, tmp / "deep", "auto")
    assert qd["method"] == "dominance", (qd["method"], err2[-800:])



def _check_bam_round_trip(tmp):
    """A Cell Ranger BAM must give the same table as the FASTQ pair it was built from.

    The simulator writes a FASTQ pair; this packs the same reads into an unmapped, coordinate-
    sorted, indexed BAM with CB and UB tags, the shape `cellranger count` leaves transgene reads
    in. Extracting from both must agree row for row. Without this check the BAM reader could
    drift from the FASTQ reader -- an off-by-one in the UMI, say -- and nothing would notice,
    because the two paths share no code below the record source.

    Also covers the two failure modes a user actually hits: a BAM whose reads carry no CB/UB, and
    a read missing one of the two tags.
    """
    import gzip
    import shutil
    tmp = pathlib.Path(tmp)
    if shutil.which("samtools") is None:
        return "skipped: samtools not on PATH"
    out = tmp / "sim"
    r = _run("simulate.py", "--construct", "sCORE", "--out", str(out),
             "--cells", "200", "--clones", "8", "--umis-per-cell", "20")
    assert r.returncode == 0, r.stderr[-2000:]

    def reads(path):
        with gzip.open(path, "rt") as fh:
            while True:
                name = fh.readline()
                if not name:
                    return
                seq = fh.readline().strip()
                fh.readline(); fh.readline()
                yield name[1:].split()[0], seq

    pairs = list(zip(reads(out / "sim_S1_L001_R1_001.fastq.gz"),
                     reads(out / "sim_S1_L001_R2_001.fastq.gz")))
    assert pairs, "simulate.py wrote no reads"

    sam = tmp / "in.sam"
    with open(sam, "w", encoding="utf-8") as fh:
        # one real contig, so the BAM looks like a genome alignment with an unplaced tail
        fh.write("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n")
        for i, ((n1, s1), (_, s2)) in enumerate(pairs):
            cb, umi = s1[:16], s1[16:28]
            # flag 4 = unmapped, RNAME * : exactly where a transgene read ends up
            fh.write(f"{n1}\t4\t*\t0\t0\t*\t*\t0\t0\t{s2}\t{'I' * len(s2)}"
                     f"\tCB:Z:{cb}-1\tUB:Z:{umi}\tNH:i:0\n")
            if i == 1:
                # A barcode read that happens to ALIGN. It is not in the unplaced section, so the
                # default pass must miss it and --bam-all-reads must find it. Without a record
                # like this the two passes read the same set and the comparison is a tautology.
                fh.write(f"mapped_bc\t0\tchr1\t100\t60\t{len(s2)}M\t*\t0\t0\t{s2}"
                         f"\t{'I' * len(s2)}\tCB:Z:{cb}-1\tUB:Z:AAACCCGGGTTT\n")
                # ...and a SECONDARY alignment of that same read (0x100). -F 0x900 must drop it on
                # both passes, or one read is counted twice and its UMI support is inflated.
                fh.write(f"mapped_bc\t256\tchr1\t500\t0\t{len(s2)}M\t*\t0\t0\t{s2}"
                         f"\t{'I' * len(s2)}\tCB:Z:{cb}-1\tUB:Z:AAACCCGGGTTT\n")
                # a secondary copy of an UNPLACED read, which a region query also returns
                fh.write(f"{n1}_sec\t260\t*\t0\t0\t*\t*\t0\t0\t{s2}\t{'I' * len(s2)}"
                         f"\tCB:Z:{cb}-1\tUB:Z:{umi}\n")
            if i == 0:
                # two reads Cell Ranger declined to correct: the raw CR/UR survive, the
                # corrected tag the reader requires does not. Both must be counted, not dropped
                # silently, and they are counted separately because they mean different things
                fh.write(f"no_umi\t4\t*\t0\t0\t*\t*\t0\t0\t{s2}\t{'I' * len(s2)}"
                         f"\tCB:Z:{cb}-1\tUR:Z:{umi}\n")
                fh.write(f"no_cb\t4\t*\t0\t0\t*\t*\t0\t0\t{s2}\t{'I' * len(s2)}"
                         f"\tCR:Z:{cb}\tUB:Z:{umi}\n")
    bam = tmp / "in.bam"
    assert subprocess.run(["samtools", "sort", "-o", str(bam), str(sam)],
                          capture_output=True).returncode == 0, "samtools sort failed"
    assert subprocess.run(["samtools", "index", str(bam)],
                          capture_output=True).returncode == 0, "samtools index failed"

    def cli(*args):
        return subprocess.run([sys.executable, "-m", "scorer.cli", *args],
                              capture_output=True, text=True, cwd=ROOT)

    wl = str(out / "barcodes.tsv")
    a = cli("extract", "--fastq-dir", str(out), "--construct", "sCORE",
            "--cell-whitelist", wl, "--out", str(tmp / "fq"))
    assert a.returncode == 0, a.stderr[-2000:]
    b = cli("extract", "--bam", str(bam), "--construct", "sCORE",
            "--cell-whitelist", wl, "--out", str(tmp / "bam"))
    assert b.returncode == 0, b.stderr[-2000:]

    t_fq = (tmp / "fq.cb_clone_umi.tsv").read_text()
    t_bam = (tmp / "bam.cb_clone_umi.tsv").read_text()
    assert t_bam.count("\n") > 1, "BAM extraction recovered nothing"
    assert t_bam == t_fq, ("BAM and FASTQ extraction disagree\n"
                           f"  fastq rows {t_fq.count(chr(10)) - 1}, "
                           f"bam rows {t_bam.count(chr(10)) - 1}")

    qc = json.loads((tmp / "bam.extract_qc.json").read_text())
    assert qc["bam"] == str(bam) and qc["r1"] is None, "QC does not record the BAM as the input"
    assert qc["params"]["umi_len"] == 12, "UMI length not taken from the UB tag"
    assert qc["failures"].get("bam_no_corrected_umi") == 1, \
        "the read with CB but no corrected UMI was not counted as a failure"
    assert qc["failures"].get("bam_no_corrected_cell_barcode") == 1, \
        "the read with UB but no corrected cell barcode was not counted as a failure"
    assert qc["usable_pairs"] + sum(qc["failures"].values()) == qc["read_pairs"], \
        "failure counts no longer sum to the reads read"
    # the simulator gives about one read per molecule, which is the degenerate case: a library
    # sampled that thinly carries no information about what it still holds, and saying so beats
    # printing a confident number
    sat = qc["saturation"]
    assert sat and sat["reads_per_observed_umi"] >= 1, f"implausible saturation {sat}"
    if sat["detected_fraction"] is not None:
        assert 0 < sat["detected_fraction"] <= 1, f"implausible saturation {sat}"
        assert sat["headroom_x"] >= 1, f"headroom below 1 is impossible: {sat}"
    else:
        assert "deeper" in sat["note"], "the degenerate case must say what to do about it"
    from scorer.cli import saturation as _sat
    deep = _sat(1_000_000, 100_000)      # 10 reads per molecule: all but e^-10 of it seen
    assert deep["lambda_reads_per_molecule"] > 9.9 and deep["headroom_x"] < 1.01, deep
    assert _sat(10, 0) is None and _sat(5, 9) is None, "saturation must refuse impossible input"

    # The fixture holds one barcode read that aligns to chr1, so the two passes must NOT agree:
    # the default one reads the unplaced section only, --bam-all-reads reads every alignment.
    # This is what makes the comparison a test rather than a tautology.
    qc_bam = json.loads((tmp / "bam.extract_qc.json").read_text())
    d = cli("extract", "--bam", str(bam), "--bam-all-reads", "--construct", "sCORE",
            "--cell-whitelist", wl, "--out", str(tmp / "all"))
    assert d.returncode == 0, d.stderr[-2000:]
    qc_all = json.loads((tmp / "all.extract_qc.json").read_text())
    assert qc_all["usable_pairs"] == qc_bam["usable_pairs"] + 1, (
        "--bam-all-reads must pick up the one barcode read that aligns and the default pass must "
        f"not: got {qc_all['usable_pairs']} vs {qc_bam['usable_pairs']}")
    assert qc_all["params"]["bam_all_reads"] is True and qc_bam["params"]["bam_all_reads"] is False

    # -F 0x900 on BOTH passes: the fixture carries a secondary alignment of the mapped read and a
    # secondary copy of an unplaced read. Counting either twice inflates reads and UMI support.
    sec = subprocess.run(["samtools", "view", "-c", "-f", "0x100", str(bam)],
                         capture_output=True, text=True)
    assert int(sec.stdout.strip()) == 2, "fixture lost its secondary alignments"
    assert qc_bam["read_pairs"] == len(pairs) + 2, (
        "the default pass must see the unplaced reads plus the two untagged ones, and neither "
        f"secondary copy: got {qc_bam['read_pairs']} for {len(pairs)} reads")

    # An un-indexed BAM must be diagnosed as such. It used to be reported as "not Cell Ranger
    # output ... keeps them in unassigned_alignments.bam", sending the user to re-run cellranger
    # over a one-command fix, because the length probe discarded samtools' exit status.
    noidx = tmp / "noidx.bam"
    noidx.write_bytes(bam.read_bytes())
    e = cli("extract", "--bam", str(noidx), "--construct", "sCORE", "--out", str(tmp / "ni"))
    assert e.returncode != 0, "an un-indexed BAM was accepted"
    msg = e.stdout + e.stderr
    assert "samtools index" in msg, f"the missing index is not named:\n{msg[-800:]}"
    assert "not Cell Ranger output" not in msg, \
        f"a missing index is still misreported as the wrong input:\n{msg[-800:]}"
    # ...and --bam-all-reads reads the same file without an index
    f_ = cli("extract", "--bam", str(noidx), "--bam-all-reads", "--construct", "sCORE",
             "--cell-whitelist", wl, "--out", str(tmp / "nia"))
    assert f_.returncode == 0, f"--bam-all-reads needs no index:\n{f_.stderr[-800:]}"

    # A BAM whose unplaced section OPENS with untagged reads must still be read. The length probe
    # used to sample a fixed 2,000-record prefix and reject the file if that prefix held no tags.
    head = tmp / "head.sam"
    with open(head, "w", encoding="utf-8") as fh:
        fh.write("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n")
        s2 = pairs[0][1][1]
        for i in range(2500):                       # untagged, and more than the old prefix
            fh.write(f"pad{i}\t4\t*\t0\t0\t*\t*\t0\t0\t{s2}\t{'I' * len(s2)}"
                     f"\tCR:Z:{'A' * 16}\tUR:Z:{'C' * 12}\n")
        with open(sam, encoding="utf-8") as src:
            for line in src:
                if not line.startswith("@"):
                    fh.write(line)
    padded = tmp / "head.bam"
    subprocess.run(["samtools", "sort", "-o", str(padded), str(head)], capture_output=True)
    subprocess.run(["samtools", "index", str(padded)], capture_output=True)
    g = cli("extract", "--bam", str(padded), "--construct", "sCORE",
            "--cell-whitelist", wl, "--out", str(tmp / "pad"))
    assert g.returncode == 0, ("a BAM whose unplaced section starts untagged was rejected:\n"
                               + (g.stdout + g.stderr)[-900:])
    qc_pad = json.loads((tmp / "pad.extract_qc.json").read_text())
    assert qc_pad["usable_pairs"] == qc_bam["usable_pairs"], \
        f"padding changed the usable reads: {qc_pad['usable_pairs']} vs {qc_bam['usable_pairs']}"
    assert qc_pad["params"]["umi_len"] == 12, "UMI length lost when the head is untagged"

    # a BAM with no CB/UB at all must say so, not return an empty table
    plain = tmp / "plain.bam"
    subprocess.run(["samtools", "view", "-b", "-o", str(plain), "-x", "CB", "-x", "UB", str(bam)],
                   capture_output=True)
    subprocess.run(["samtools", "index", str(plain)], capture_output=True)
    c = cli("extract", "--bam", str(plain), "--construct", "sCORE", "--out", str(tmp / "p"))
    assert c.returncode != 0, "a BAM without CB/UB was accepted"
    assert "unassigned_alignments" in (c.stdout + c.stderr), \
        "the no-tags error does not point at the `multi` case"
    return None


def collections_counter(it):
    import collections
    return dict(collections.Counter(it))


try:                                    # pytest collects these; plain python skips the decorator
    import pytest

    @pytest.mark.parametrize("script", SCRIPTS)
    def test_invariants(script):
        _check_invariants(script)

    def test_end_to_end(tmp_path):
        _check_end_to_end(tmp_path)

    def test_report_scan_on_short_read_scan(tmp_path):
        _check_report_scan(tmp_path)

    def test_own_construct_round_trip(tmp_path):
        _check_own_construct(tmp_path)

    def test_clone_informed_distance_is_exact(tmp_path):
        _check_clone_informed_distance(tmp_path)

    def test_truncated_input_fails_loudly(tmp_path):
        _check_truncation(tmp_path)

    def test_empty_extraction_fails_loudly(tmp_path):
        _check_empty_extraction(tmp_path)

    def test_missing_input_not_called_corrupt(tmp_path):
        _check_missing_input(tmp_path)

    def test_input_progress_tracks_reads(tmp_path):
        _check_input_progress(tmp_path)

    def test_app_launch_is_noninteractive():
        _check_app_launch_is_noninteractive()

    def test_ont_umi_collapse():
        _check_ont_umi_collapse()

    def test_join_detector_is_correct():
        _check_join_detector()

    def test_string_joins_keep_their_spaces():
        _check_string_joins()

    def test_calling_methods(tmp_path):
        _check_calling_methods(tmp_path)

    def test_bam_round_trip(tmp_path):
        skipped = _check_bam_round_trip(tmp_path)
        if skipped:
            pytest.skip(skipped)
except ImportError:                     # pragma: no cover - only when pytest is absent
    pass


if __name__ == "__main__":
    fails = []
    for s in SCRIPTS:
        try:
            _check_invariants(s); print(f"PASS  {s}")
        except AssertionError as e:
            fails.append(s); print(f"FAIL  {s}\n{e}")
    with tempfile.TemporaryDirectory() as d:
        try:
            _check_end_to_end(d); print("PASS  end-to-end simulate -> extract -> assign")
        except AssertionError as e:
            fails.append("end_to_end"); print(f"FAIL  end-to-end\n{e}")
    with tempfile.TemporaryDirectory() as d:
        try:
            _check_clone_informed_distance(d); print("PASS  clone-informed distance 3 is exact")
        except AssertionError as e:
            fails.append("clone_informed_d3"); print(f"FAIL  clone-informed d=3\n{e}")
    with tempfile.TemporaryDirectory() as d:
        try:
            _check_own_construct(d); print("PASS  a construct of your own round-trips")
        except AssertionError as e:
            fails.append("own_construct"); print(f"FAIL  own construct\n{e}")
    with tempfile.TemporaryDirectory() as d:
        try:
            _check_report_scan(d); print("PASS  report --scan on a short-read scan")
        except AssertionError as e:
            fails.append("report_scan"); print(f"FAIL  report --scan\n{e}")
    with tempfile.TemporaryDirectory() as d:
        try:
            _check_truncation(d); print("PASS  truncated input fails loudly")
        except AssertionError as e:
            fails.append("truncation"); print(f"FAIL  truncation\n{e}")
    with tempfile.TemporaryDirectory() as d:
        try:
            _check_empty_extraction(d); print("PASS  empty extraction fails loudly")
        except AssertionError as e:
            fails.append("empty_extraction"); print(f"FAIL  empty extraction\n{e}")
    with tempfile.TemporaryDirectory() as d:
        try:
            _check_missing_input(d); print("PASS  missing input not called corrupt")
        except AssertionError as e:
            fails.append("missing_input"); print(f"FAIL  missing input\n{e}")
    with tempfile.TemporaryDirectory() as d:
        try:
            _check_input_progress(d); print("PASS  progress follows the input bytes")
        except AssertionError as e:
            fails.append("input_progress"); print(f"FAIL  input progress\n{e}")
    try:
        _check_ont_umi_collapse(); print("PASS  Nanopore UMIs collapse by edit distance")
    except AssertionError as e:
        fails.append("ont_umi_collapse"); print(f"FAIL  ont umi collapse\n{e}")
    try:
        _check_app_launch_is_noninteractive(); print("PASS  app launch is non-interactive")
    except AssertionError as e:
        fails.append("app_launch"); print(f"FAIL  app launch\n{e}")
    try:
        _check_join_detector(); print("PASS  join detector is correct")
    except AssertionError as e:
        fails.append("join_detector"); print(f"FAIL  join detector\n{e}")
    try:
        _check_string_joins(); print("PASS  string joins keep their spaces")
    except AssertionError as e:
        fails.append("string_joins"); print(f"FAIL  string joins\n{e}")
    with tempfile.TemporaryDirectory() as d:
        try:
            _check_calling_methods(d); print("PASS  majority, dominance and auto calling")
        except AssertionError as e:
            fails.append("calling_methods"); print(f"FAIL  calling methods\n{e}")
    with tempfile.TemporaryDirectory() as d:
        try:
            skipped = _check_bam_round_trip(d)
            print(f"SKIP  Cell Ranger BAM round-trip ({skipped})" if skipped
                  else "PASS  Cell Ranger BAM gives the same table as the FASTQ pair")
        except AssertionError as e:
            fails.append("bam_round_trip"); print(f"FAIL  BAM round-trip\n{e}")
    print(("FAILED: " + ", ".join(fails)) if fails else "\nALL TESTS PASSED")
    sys.exit(1 if fails else 0)
