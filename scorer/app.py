"""Streamlit front end for scorer.

Run it with `scorer app`, or:
    streamlit run "$(python -c 'import scorer,os;print(os.path.join(os.path.dirname(scorer.__file__),"app.py"))')"

Everything here drives the CLI through a subprocess and reads the JSON it writes,
rather than calling the pipeline in-process. That costs about a third of a second
per preview and buys two things worth far more: the app cannot silently diverge
from the documented command line, and every action it takes is printable as a
command the user can paste into a terminal or into a methods section.
"""
import glob
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import streamlit as st

# absolute, not relative: `streamlit run app.py` executes this as a script,
# so there is no parent package context for `from . import ...`
from scorer import jobs, plots

APP_DIR = Path(os.environ.get("SCORER_HOME", "~/.scorer")).expanduser()
CLI = [sys.executable, "-m", "scorer.cli"]

st.set_page_config(page_title="scorer", page_icon="🧬", layout="wide")
plots.apply_style()


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------

def cfg():
    return st.session_state.setdefault("cfg", {})


def run_cli(args, timeout=1800):
    """Run the CLI and return (returncode, stdout, stderr)."""
    p = subprocess.run(CLI + args, capture_output=True, text=True, timeout=timeout)
    return p.returncode, p.stdout, p.stderr


def constructs_path():
    return Path(__file__).resolve().parent / "constructs.json"


def load_constructs():
    with open(constructs_path(), encoding="utf-8") as fh:
        return json.load(fh)


def find_fastqs(path):
    """Same discovery the CLI does, so what is previewed is what will be read."""
    p = Path(path).expanduser()
    if p.is_file():
        return [p]
    if not p.is_dir():
        return []
    out = []
    for root, _, names in os.walk(p):
        out += [Path(root) / f for f in sorted(names)
                if ".fastq" in f or ".fq" in f]
    return sorted(out)


_TK_SNIPPET = """
import sys, tkinter as tk
from tkinter import filedialog
r = tk.Tk(); r.withdraw(); r.attributes("-topmost", True)
want, start, name, exts = sys.argv[1], sys.argv[2] or None, sys.argv[3], sys.argv[4]
types = [("supported", " ".join("*" + e for e in exts.split(","))), ("all", "*.*")] if exts else []
if want == "dir":
    p = filedialog.askdirectory(initialdir=start, title="Choose a folder")
elif want == "save":
    p = filedialog.asksaveasfilename(initialdir=start, initialfile=name, filetypes=types)
else:
    p = filedialog.askopenfilename(initialdir=start, filetypes=types)
print(p or "")
"""


def _native_dialog(want, start, name, exts, timeout=300):
    """Open the operating system's own file dialog and return the chosen path.

    The dialog opens on the machine running this server -- which is this machine, because
    `scorer app` binds to 127.0.0.1. Returns None if the user cancels, and raises RuntimeError
    if no dialog could be opened at all (a headless host, or no toolkit), so the caller can
    fall back to browsing in the page.

    Run as a subprocess rather than in-process: a GUI toolkit wants the main thread, which
    Streamlit already owns, and a crash in the dialog would take the server with it.
    """
    start = str(start or "")
    exts = ",".join(exts) if exts else ""
    if sys.platform == "darwin":
        where = f' default location POSIX file "{start}"' if os.path.isdir(start) else ""
        if want == "dir":
            script = f'choose folder with prompt "Choose a folder"{where}'
            post = "POSIX path of "
        elif want == "save":
            script = (f'choose file name with prompt "Save as"'
                      f'{" default name " + json.dumps(name) if name else ""}{where}')
            post = "POSIX path of "
        else:
            kinds = ""
            if exts:
                kinds = " of type {" + ", ".join(json.dumps(e.lstrip("."))
                                                 for e in exts.split(",")) + "}"
            script = f'choose file with prompt "Choose a file"{kinds}{where}'
            post = "POSIX path of "
        cmd = ["osascript", "-e", "tell me to activate", "-e", f"return {post}({script})"]
    elif os.name == "nt":
        ps = {
            "dir": ("Add-Type -AssemblyName System.Windows.Forms; "
                    "$d=New-Object System.Windows.Forms.FolderBrowserDialog; "
                    f"$d.SelectedPath='{start}'; "
                    "if($d.ShowDialog() -eq 'OK'){$d.SelectedPath}"),
            "save": ("Add-Type -AssemblyName System.Windows.Forms; "
                     "$d=New-Object System.Windows.Forms.SaveFileDialog; "
                     f"$d.InitialDirectory='{start}'; $d.FileName='{name}'; "
                     "if($d.ShowDialog() -eq 'OK'){$d.FileName}"),
        }.get(want, ("Add-Type -AssemblyName System.Windows.Forms; "
                     "$d=New-Object System.Windows.Forms.OpenFileDialog; "
                     f"$d.InitialDirectory='{start}'; "
                     "if($d.ShowDialog() -eq 'OK'){$d.FileName}"))
        cmd = ["powershell", "-NoProfile", "-STA", "-Command", ps]
    elif shutil.which("zenity"):
        cmd = ["zenity", "--file-selection"]
        cmd += {"dir": ["--directory"], "save": ["--save", "--filename", str(Path(start) / name)]}\
            .get(want, ["--filename", start + os.sep])
    else:
        cmd = None

    def _run(c):
        p = subprocess.run(c, capture_output=True, text=True, timeout=timeout)
        return p

    def _clean(s):
        # AppleScript returns a folder as "/path/to/dir/"; the in-page browser returns it
        # without the separator. Normalise so the two pickers cannot disagree.
        s = (s or "").strip()
        return str(Path(s)) if s else None

    try:
        if cmd is not None:
            p = _run(cmd)
            if p.returncode == 0:
                return _clean(p.stdout)
            err = (p.stderr + p.stdout).strip()
            # Only a real cancellation is silent. AppleScript signals it as -128, zenity as
            # exit 1 with nothing on stderr. Any other failure must surface: treating it as a
            # cancel makes the button look like it does nothing at all.
            if "-128" in err or "cancel" in err.lower() or (p.returncode == 1 and not err):
                return None
            raise RuntimeError(err.splitlines()[-1] if err else
                               f"the file dialog exited {p.returncode}")
        p = _run([sys.executable, "-c", _TK_SNIPPET, want, start, name or "", exts])
        if p.returncode != 0:
            raise RuntimeError((p.stderr or "no file dialog available").strip().splitlines()[-1])
        return _clean(p.stdout)
    except subprocess.TimeoutExpired:
        return None
    except FileNotFoundError as e:
        raise RuntimeError(str(e))


def _listing(d, exts, show_hidden):
    """(subdirectories, matching files) in `d`, or None if it cannot be read."""
    try:
        entries = sorted(os.scandir(d), key=lambda e: e.name.lower())
    except (PermissionError, FileNotFoundError, NotADirectoryError, OSError):
        return None
    dirs, files = [], []
    for e in entries:
        if not show_hidden and e.name.startswith("."):
            continue
        try:
            if e.is_dir():
                dirs.append(e.name)
            elif exts is not None and any(e.name.lower().endswith(x) for x in exts):
                files.append(e.name)
        except OSError:                      # a broken symlink, a disappearing mount
            continue
    return dirs, files


def path_field(label, cfg_key, want="any", exts=None, caption=None, default=None):
    """A path box with a Browse panel, instead of a box you have to type a path into.

    The panel walks the filesystem of the machine running this server, which is the machine
    holding the data: Streamlit renders in a browser, and a browser cannot hand back a
    server-side path from the operating system's own dialog. Uploading is not an option
    either -- these are FASTQs of tens of gigabytes, and the pipeline reads them in place.

    `want` is "dir", "file", "any", or "save" for a file that does not exist yet: there the
    panel picks the directory and keeps the file name, so the name can still be derived from
    another field. `exts` limits which files are offered (and listed).

    `default` is a value computed from elsewhere in the form. It keeps being applied while the
    box is untouched, so "Write to" follows the chosen .h5ad, and stops the moment the user
    types something of their own.
    """
    c = cfg()
    box, pend = f"pf_{cfg_key}", f"pfpend_{cfg_key}"
    cwd_key, hid_key = f"pfcwd_{cfg_key}", f"pfhid_{cfg_key}"

    # A widget's value cannot be reassigned after it exists, so a pick made last run is
    # applied here, before the box is created.
    if pend in st.session_state:
        st.session_state[box] = st.session_state.pop(pend)
    st.session_state.setdefault(box, c.get(cfg_key, "") or "")
    if default is not None:
        dkey = f"pfdef_{cfg_key}"
        if st.session_state[box] in ("", st.session_state.get(dkey)):
            st.session_state[box] = default
        st.session_state[dkey] = default

    # No operating system offers one dialog that picks either a file or a folder: macOS has
    # `choose file` and `choose folder`, Windows has OpenFileDialog and FolderBrowserDialog,
    # zenity has --file-selection with and without --directory. A field that accepts both
    # therefore needs two buttons. With one, "any" fell through to the file dialog and the
    # FASTQ field could not be pointed at a directory at all, which is its normal input.
    picks = ([("dir", "📁 Folder…"), ("file", "📄 File…")] if want == "any"
             else [(want, "📂 Choose…")])
    row = st.columns([5, 1, 1] if len(picks) == 2 else [5, 1])
    with row[0]:
        value = st.text_input(label, key=box, help=caption)
    c[cfg_key] = value

    fallback = f"pffb_{cfg_key}"
    for col, (mode, caption_btn) in zip(row[1:], picks):
        with col:
            st.markdown("<div style='height:1.85rem'></div>", unsafe_allow_html=True)
            if st.button(caption_btn, key=f"nat_{cfg_key}_{mode}", use_container_width=True):
                st.session_state.pop(fallback, None)   # judge this attempt, not the last one
                start = Path(value).expanduser() if value else Path.home()
                if not start.is_dir():
                    start = start.parent if start.parent.is_dir() else Path.home()
                try:
                    picked = _native_dialog(mode, start,
                                            Path(value).name if value else "",
                                            exts if mode != "dir" else None)
                except RuntimeError as e:
                    # No dialog on this host -- a remote or headless server. Say so once and
                    # leave the in-page browser open instead of failing.
                    st.session_state[fallback] = str(e)
                    picked = None
                if picked:
                    st.session_state[pend] = picked
                    st.rerun()

    if st.session_state.get(fallback):
        st.caption(f"No system file dialog here ({st.session_state[fallback]}) — "
                   "browsing the server's filesystem instead.")

    with st.expander("Browse here instead", expanded=bool(st.session_state.get(fallback))):
        start = Path(value).expanduser() if value else Path.home()
        if not start.is_dir():
            start = start.parent if start.parent.is_dir() else Path.home()
        cwd = Path(st.session_state.setdefault(cwd_key, str(start)))
        if not cwd.is_dir():
            cwd = Path.home()
            st.session_state[cwd_key] = str(cwd)

        st.caption(str(cwd))
        nav = st.columns([1, 1, 1, 2])
        if nav[0].button("⬆ Up", key=f"up_{cfg_key}", disabled=cwd.parent == cwd):
            st.session_state[cwd_key] = str(cwd.parent)
            st.rerun()
        if nav[1].button("🏠 Home", key=f"home_{cfg_key}"):
            st.session_state[cwd_key] = str(Path.home())
            st.rerun()
        if want == "save":
            if nav[2].button("✓ Save here", key=f"use_{cfg_key}", type="primary"):
                name = Path(value).name or (Path(default).name if default else "") or "output"
                st.session_state[pend] = str(cwd / name)
                st.rerun()
        elif want in ("dir", "any") and nav[2].button("✓ Use this", key=f"use_{cfg_key}",
                                                      type="primary"):
            st.session_state[pend] = str(cwd)
            st.rerun()
        show_hidden = nav[3].checkbox("hidden", key=hid_key, value=False)

        got = _listing(cwd, exts if want in ("file", "any", "save") else None, show_hidden)
        if got is None:
            st.warning("Cannot read this directory.")
            return value
        dirs, files = got
        if not dirs and not files:
            st.caption("(nothing here)" if show_hidden else "(nothing here — try 'hidden')")

        CAP = 300                      # a home directory or a flowcell can hold thousands
        for name in dirs[:CAP]:
            if st.button(f"📁 {name}", key=f"d_{cfg_key}_{name}", use_container_width=True):
                st.session_state[cwd_key] = str(cwd / name)
                st.rerun()
        for name in files[:CAP]:
            if st.button(f"📄 {name}", key=f"f_{cfg_key}_{name}", use_container_width=True):
                st.session_state[pend] = str(cwd / name)
                st.rerun()
        if len(dirs) + len(files) > CAP:
            st.caption(f"showing the first {CAP} of {len(dirs) + len(files)} entries — "
                       "type the path above to go straight there")
    return value


def bam_index_of(bam):
    """The index samtools would use for a region query, or None.

    Both layouts htslib looks for, and .csi as well as .bai: a reference with a contig over
    512 Mbp can only be indexed as CSI, and refusing those sent the user to run a command that
    would not have helped.
    """
    stem = bam[:-4] if bam.lower().endswith(".bam") else bam
    for cand in (bam + ".bai", bam + ".csi", stem + ".bai", stem + ".csi"):
        if os.path.exists(cand):
            return cand
    return None


def detect_platform(path):
    """('illumina', (r1, r2)) for a folder holding one _R1 and one _R2 FASTQ, else ('ont', None).

    Uses the CLI's own pairing rule, so what the app detects is exactly what `extract` would
    accept. Anything else, a single file or a folder of chunks, is read as Nanopore.

    A .bam is its own case and has to be caught here, because a single file of any name reads
    as one Nanopore chunk otherwise: the app would hand a Cell Ranger BAM to `ont-extract` and
    report an empty library rather than saying it was the wrong tool.
    """
    p = Path(path).expanduser()
    if p.is_file() and p.suffix.lower() == ".bam":
        return "bam", (str(p),)
    if p.is_dir():
        from scorer.cli import find_fastqs as pair_fastqs
        try:
            return "illumina", tuple(pair_fastqs(str(p)))
        except SystemExit:
            pass
    return "ont", None


PLATFORM_LABEL = {"ont": "Nanopore: single long reads",
                  "illumina": "Illumina: paired R1 and R2",
                  "bam": "Cell Ranger BAM: unplaced transgene reads"}


@st.cache_data(show_spinner=False)
def cached_scan_illumina(pair, mtimes, construct_json, n):
    """Subsample scan of a paired short-read library; same caching rule as the Nanopore one."""
    with tempfile.TemporaryDirectory() as td:
        cpath = Path(td) / "constructs.json"
        cpath.write_text(construct_json)
        out = Path(td) / "scan.json"
        rc, so, se = run_cli(["scan", "--r1", pair[0], "--r2", pair[1],
                              "--constructs", str(cpath), "-n", str(n), "--json", str(out)])
        if rc != 0 or not out.exists():
            return None, se or so
        return json.loads(out.read_text()), so


@st.cache_data(show_spinner=False)
def cached_scan_bam(bam, mtimes, construct_json, n):
    """Subsample scan of a Cell Ranger BAM's unplaced section; same caching rule as the others."""
    with tempfile.TemporaryDirectory() as td:
        cpath = Path(td) / "constructs.json"
        cpath.write_text(construct_json)
        out = Path(td) / "scan.json"
        rc, so, se = run_cli(["scan", "--bam", bam, "--constructs", str(cpath),
                              "-n", str(n), "--json", str(out)])
        if rc != 0 or not out.exists():
            return None, se or so
        return json.loads(out.read_text()), so


@st.cache_data(show_spinner=False)
def cached_scan(paths, mtimes, construct_json, n, cb_len, umi_len):
    """Subsample scan. Keyed on file mtimes as well as paths, so editing an
    input invalidates the cache instead of silently serving a stale report."""
    with tempfile.TemporaryDirectory() as td:
        cpath = Path(td) / "constructs.json"
        cpath.write_text(construct_json)
        out = Path(td) / "scan.json"
        name = json.loads(construct_json)
        name = next(iter(name))
        rc, so, se = run_cli(["ont-scan", *paths, "--construct", name,
                              "--constructs", str(cpath), "-n", str(n),
                              "--cb-len", str(cb_len), "--umi-len", str(umi_len),
                              "--json", str(out)])
        if rc != 0 or not out.exists():
            return None, se or so
        return json.loads(out.read_text()), so


@st.cache_data(show_spinner=False)
def cached_chemistry(paths, mtimes, construct_json, wl_dir, n, platform="ont"):
    """Exact-match fraction per candidate whitelist.

    Whitelists are 3.7M barcodes each; they are loaded and freed one at a time
    rather than held together.
    """
    import gzip
    with tempfile.TemporaryDirectory() as td:
        cpath = Path(td) / "constructs.json"
        cpath.write_text(construct_json)
        name = next(iter(json.loads(construct_json)))
        out = Path(td) / "x"
        if platform == "bam":
            cmd = ["extract", "--bam", paths[0]]
        elif platform == "illumina":
            # no --cell-whitelist: extract then keeps cell barcodes as read, uncorrected
            cmd = ["extract", "--r1", paths[0], "--r2", paths[1]]
        else:
            cmd = ["ont-extract", *paths, "--no-cb-correct"]
        rc, so, se = run_cli(cmd + ["--construct", name, "--constructs", str(cpath),
                                    "--max-reads", str(n), "--out", str(out)])
        counts = Path(str(out) + ".cb_clone_umi.tsv")
        if rc != 0 or not counts.exists():
            return {}, se or so
        obs = {}
        with open(counts, encoding="utf-8") as fh:
            fh.readline()
            for line in fh:
                f = line.split("\t")
                obs[f[0]] = obs.get(f[0], 0) + int(f[3])
    total = sum(obs.values()) or 1
    res = {}
    for wl in sorted(glob.glob(os.path.join(wl_dir, "*.txt"))
                     + glob.glob(os.path.join(wl_dir, "*.txt.gz"))):
        op = gzip.open if wl.endswith(".gz") else open
        try:
            with op(wl, "rt") as fh:
                s = {ln.split()[0] for ln in fh if ln.strip()}
        except Exception:
            continue
        res[os.path.basename(wl)] = sum(v for b, v in obs.items() if b in s) / total
        del s
    return res, ""


# --------------------------------------------------------------------------
# tabs
# --------------------------------------------------------------------------

# what each extraction stage is called on the Run tab, and what its progress counts
STAGES = {
    "parse": ("reading the input", "reads"),
    "correct": ("correcting cell barcodes", "reads with both barcodes"),
    "rescue": ("clone-informed rescue of uncorrected barcodes", "reads"),
    "merge": ("merging clone barcodes that differ by sequencing error", "clone barcodes"),
    "collapse": ("collapsing UMIs and writing the counts", "(cell, clone) pairs"),
}


def _logo_html():
    """The logo as an inline image on a light card.

    The artwork has black barcodes, which nearly vanish on Streamlit's dark theme; a light card
    keeps it as designed in either theme without altering the drawing. Shipped as a 256-colour
    PNG (65 KB) rendered from docs/scorer_logo.svg, whose embedded texture makes the SVG 860 KB.
    """
    import base64
    png = Path(__file__).resolve().parent / "assets" / "logo.png"
    if not png.exists():                      # a source checkout without the asset
        return None
    b64 = base64.b64encode(png.read_bytes()).decode("ascii")
    card = ("background:#f4f5f6; border-radius:10px; padding:10px 14px; display:inline-block; "
            "max-width:620px; width:100%; margin:0.2rem 0 0.4rem 0")
    img = f'<img src="data:image/png;base64,{b64}" alt="scorer" style="width:100%; display:block">'
    return f'<div style="{card}">{img}</div>'


_logo = _logo_html()
if _logo:
    st.markdown(_logo, unsafe_allow_html=True)
else:
    st.title("scorer")
st.caption("clone barcodes → 10x cell barcodes")
tab_in, tab_scan, tab_run, tab_merge = st.tabs(
    ["1 · Input", "2 · Scan", "3 · Run", "4 · Merge"])


with tab_in:
    c = cfg()
    st.subheader("Reads")
    st.caption("Point at a file or a directory (FASTQs), or at a Cell Ranger "
               "possorted_genome_bam.bam. Nothing will be uploaded.")
    c["reads_path"] = path_field(
        "FASTQ file or directory, or a Cell Ranger BAM", "reads_path", want="any",
        exts=(".fastq", ".fq", ".gz", ".bgz", ".bam"),
        caption="A directory is read recursively; a single file is read on its own.")
    if c.get("reads_path") and detect_platform(c["reads_path"])[0] == "bam":
        # The BAM path skips FASTQ discovery entirely: there is one file, and what matters
        # about it is whether samtools can reach its unplaced section.
        bam = str(Path(c["reads_path"]).expanduser())
        c["platform"], c["reads"] = "bam", [bam]
        size = os.path.getsize(bam) / 1e9
        if shutil.which("samtools") is None:
            st.error("A BAM needs samtools on the PATH "
                     "(conda install -c bioconda samtools, or brew install samtools). "
                     "Nothing else in scorer requires it.")
            c.pop("reads", None)
        elif not bam_index_of(bam):
            st.error(f"No index beside this BAM. Run `samtools index {bam}` first: the "
                     "unplaced section is read through the index.")
            c.pop("reads", None)
        else:
            st.success(f"Cell Ranger BAM, {size:.1f} GB")
            st.caption("Transgene reads align to no reference genome, so they sit unplaced at "
                       "the end of this file with the cell barcode and UMI Cell Ranger already "
                       "corrected. Only that section is read. In a multiplexed `cellranger "
                       "multi` run they are in unassigned_alignments.bam instead.")
    elif c.get("reads_path"):
        found = find_fastqs(c["reads_path"])
        if not found:
            st.error("No .fastq/.fq files found there.")
            # and clear the input: without this the previous one stays live, so the Scan and Run
            # tabs keep working on a file the Input tab is no longer showing. Harmless while that
            # could only be an older FASTQ set; now it can be a BAM from another sample.
            c.pop("reads", None)
            c.pop("platform", None)
        else:
            size = sum(f.stat().st_size for f in found)
            st.success(f"{len(found)} file(s), {size / 1e9:.2f} GB")
            st.caption("e.g. " + found[0].name)
            if "CloudStorage" in str(c["reads_path"]):
                st.warning("This path is on a cloud mount. Files may download on "
                           "demand, so the run will be limited by the network "
                           "rather than by CPU.")
            names = {f.parent.name for f in found}
            if len(names) > 3:
                st.warning(f"This spans {len(names)} subdirectories "
                           f"({', '.join(sorted(names)[:4])}…). If you meant one "
                           "sample, point at its barcodeNN directory instead.")
            c["reads"] = [str(f) for f in found]
            detected, pair = detect_platform(c["reads_path"])
            c["platform"] = st.radio(
                "Platform", ["ont", "illumina"], format_func=PLATFORM_LABEL.get,
                index=["ont", "illumina"].index(detected), horizontal=True,
                key="platform_" + str(c["reads_path"]))
            st.caption(f"Detected from the files: {PLATFORM_LABEL[detected]}. "
                       "Change it only if that is wrong: the two platforms use different "
                       "error correction.")
            if c["platform"] == "illumina":
                if pair is None:
                    st.error("Illumina reads need a folder holding exactly one `_R1` and one "
                             "`_R2` FASTQ.")
                    c.pop("reads", None)
                else:
                    c["reads"] = list(pair)
    # The scan starts as soon as reads and a construct are set, but its output lives on the
    # Scan tab; this slot on the Input tab is filled in by that code so the work is visible here.
    scan_note = st.empty()

    st.divider()
    st.subheader("Construct")
    known = load_constructs()
    choice = st.selectbox("Construct", list(known) + ["Custom…"],
                          index=list(known).index(c["construct"])
                          if c.get("construct") in known else 0)
    if choice == "Custom…":
        name = st.text_input("Name", value="custom")
        up = st.text_input("5′ anchor", value="").strip().upper()
        dn = st.text_input("3′ anchor", value="").strip().upper()
        blen = st.number_input("Barcode length (nt)", 1, 500, 9)
        ok = len(up) >= 10 and len(dn) >= 8 and set(up + dn) <= set("ACGT")
        if not ok:
            st.info("Anchors must be ACGT, at least 10 nt (5′) and 8 nt (3′)")
        c["construct"] = name
        c["construct_json"] = json.dumps({name: {
            "barcode_len": int(blen), "up_anchor": up, "down_anchor": dn,
            "whitelist": None}})
        c["construct_ok"] = ok
    else:
        c["construct"] = choice
        c["construct_json"] = json.dumps({choice: known[choice]})
        c["construct_ok"] = True
        k = known[choice]
        st.code(f"5′ anchor  {k['up_anchor']}\n3′ anchor  {k['down_anchor']}\n"
                f"barcode    {k['barcode_len']} nt"
                + (f"\nwhitelist  {len(k['whitelist'])} entries"
                   if k.get("whitelist") else "\nwhitelist  none (degenerate)"))

    st.divider()
    st.subheader("Cell barcode / UMI")
    if c.get("platform") == "bam":
        # extract --bam takes the lengths from the CB and UB tags, so offering a choice here
        # would be offering a control with no effect
        c["cb_len"], c["umi_len"] = 16, 12
        st.caption("Taken from the BAM's own CB and UB tags: Cell Ranger wrote them at the "
                   "lengths of the chemistry it detected, and a guess here could only split or "
                   "merge molecules.")
        chem = "10x v3 / 5′ v2 (16 + 12)"
    else:
        chem = st.radio("Layout", ["10x v3 / 5′ v2 (16 + 12)", "10x 3′ v2 (16 + 10)",
                                   "Custom"], horizontal=True)
    if c.get("platform") == "bam":
        pass
    elif chem.startswith("10x v3"):
        c["cb_len"], c["umi_len"] = 16, 12
    elif chem.startswith("10x 3′ v2"):
        c["cb_len"], c["umi_len"] = 16, 10
    else:
        c["cb_len"] = st.number_input("Cell barcode length", 4, 32, 16)
        c["umi_len"] = st.number_input("UMI length", 4, 32, 12)

    st.divider()
    st.subheader("10x barcode whitelist")
    st.caption("In the Cell Ranger directory under lib/python/cellranger/barcodes/.")
    c["wl_dir"] = path_field(
        "Whitelist directory", "wl_dir", want="dir",
        caption="Cell Ranger: lib/python/cellranger/barcodes/")
    if c.get("wl_dir") and os.path.isdir(c["wl_dir"]):
        cands = sorted(os.path.basename(p) for p in
                       glob.glob(os.path.join(c["wl_dir"], "*.txt"))
                       + glob.glob(os.path.join(c["wl_dir"], "*.txt.gz")))
        c["whitelist"] = st.selectbox("Whitelist", ["(none)"] + cands)


with tab_scan:
    c = cfg()
    if not c.get("reads") or not c.get("construct_ok"):
        st.info("Set a valid read path and construct on the Input tab first.")
    else:
        st.caption("A quick look at the first reads, run automatically whenever the input "
                   "changes: does the construct anchor match, and how many reads carry a "
                   "clone barcode and a cell barcode. Nothing is written.")
        n = st.slider("Reads to sample", 5_000, 200_000, 50_000, step=5_000)
        mt = tuple(os.path.getmtime(p) for p in c["reads"][:20])
        bam = c.get("platform") == "bam"
        # a BAM is read by the short-read parser, so everything below that asks "is this the
        # paired path" has to say yes for it too
        illumina = c.get("platform") in ("illumina", "bam")
        first = os.path.basename(c["reads"][0])
        scan_note.info(f"Scanning the first {n:,} reads of {first}… "
                       "Results appear on the **2 · Scan** tab.", icon="⏳")
        t_scan = time.time()
        with st.status(f"Scanning the first {n:,} reads of {first}…", expanded=False) as box:
            if bam:
                rep, err = cached_scan_bam(c["reads"][0], mt, c["construct_json"], n)
            elif illumina:
                rep, err = cached_scan_illumina(tuple(c["reads"]), mt, c["construct_json"], n)
            else:
                rep, err = cached_scan(tuple(c["reads"]), mt, c["construct_json"],
                                       n, c["cb_len"], c["umi_len"])
            took = time.time() - t_scan
            # a cached result returns at once; say so rather than imply a 0 s scan
            when = "from the last scan" if took < 0.5 else f"in {took:.0f} s"
            if rep is None:
                box.update(label="Scan failed", state="error")
            else:
                got = rep.get("read_pairs_scanned", rep.get("reads_scanned", 0))
                box.update(label=f"Scanned {got:,} reads {when}", state="complete")
        if rep is not None:
            scan_note.success(f"Scanned {got:,} reads {when}. "
                              "Results are on the **2 · Scan** tab.", icon="✅")
        if rep is None:
            scan_note.error("The scan failed. See the **2 · Scan** tab for the error.")
            st.error(err[-2000:] if err else "scan failed")
        elif illumina:
            st.session_state["scan"] = rep
            stt = (rep["constructs"].get(c["construct"])
                   or next(iter(rep["constructs"].values())))
            pairs = rep["read_pairs_scanned"]
            hit = stt["anchor_r2_forward"] + stt["anchor_r2_revcomp"]
            # a BAM record is one read with no R1/R2 split; the CLI says "reads sampled" for the
            # same scan, and labelling these "pairs" overstates the library twofold
            unit = "reads" if bam else "read pairs"
            cdna = "the cDNA read" if bam else "R2"
            a, b, d = st.columns(3)
            a.metric(f"{unit} scanned", f"{pairs:,}")
            b.metric("clone barcode found", f"{100 * hit / max(pairs, 1):.1f}%",
                     help=f"5′ anchor found in {cdna}, in either orientation")
            d.metric("distinct clone barcodes", f"{stt['distinct_clone_barcodes']:,}")
            if stt["anchor_r2_revcomp"] > stt["anchor_r2_forward"]:
                st.warning(
                    "Most anchors were found reverse-complemented. The vector transcript runs "
                    "the other way round in this library; the barcode is still read from the "
                    "anchor, so this is information, not a fault to fix."
                    if bam else
                    "Most anchors were found reverse-complemented in R2. Check the "
                    "read layout: the clone barcode is expected to read forward in R2.")
            g1, g2 = st.columns(2)
            g1.pyplot(plots.read_length_hist(rep))
            offs = sorted(stt.get("anchor_offsets", {}).items(), key=lambda kv: -kv[1])[:5]
            g2.caption(f"Where the 5′ anchor starts in {cdna}. "
                       + ("A spread of positions is normal here: these are gene-expression "
                          "reads, which start wherever the fragment did."
                          if bam else
                          "One dominant position is expected; the barcode is read from the "
                          "anchor, so a shifted primer does not shift the barcode."))
            g2.dataframe({f"position in {cdna}": [int(k) for k, _ in offs],
                          unit: [v for _, v in offs]}, width="stretch")
            st.caption("Top clone barcodes")
            st.dataframe({"barcode": [b for b, _ in stt["top_clone_barcodes"]],
                          "reads": [v for _, v in stt["top_clone_barcodes"]]},
                         width="stretch")
        else:
            st.session_state["scan"] = rep
            stt = rep["constructs"][c["construct"]]
            a, b, d = st.columns(3)
            a.metric("reads scanned", f"{rep['reads_scanned']:,}")
            b.metric("clone barcode",
                     f"{100 * stt['clone_barcode_reads'] / rep['reads_scanned']:.1f}%")
            d.metric("+ cell barcode",
                     f"{100 * stt['with_cell_barcode'] / max(stt['clone_barcode_reads'], 1):.1f}%",
                     help="of the reads that carried a clone barcode")
            g1, g2 = st.columns(2)
            g1.pyplot(plots.read_length_hist(rep))
            g2.pyplot(plots.barcode_span_hist(rep, c["construct"]))
            st.pyplot(plots.recovery_funnel(rep, c["construct"]))
            st.caption("Top clone barcodes")
            st.dataframe({"barcode": [b for b, _ in stt["top_clone_barcodes"]],
                          "reads": [v for _, v in stt["top_clone_barcodes"]]},
                         width="stretch")

        if c.get("wl_dir") and os.path.isdir(c["wl_dir"]):
            st.divider()
            if st.button("Detect chemistry"):
                with st.spinner("matching observed barcodes against each whitelist…"):
                    fr, err = cached_chemistry(tuple(c["reads"]), mt,
                                               c["construct_json"], c["wl_dir"],
                                               min(n, 20_000), c.get("platform", "ont"))
                if fr:
                    st.pyplot(plots.whitelist_match_bar(fr))
                    best = max(fr, key=fr.get)
                    st.success(f"{best} — {100 * fr[best]:.1f}% exact. A random "
                               "16-mer hits a 3.7M list about 0.09% of the time, "
                               "so the winner here is unambiguous.")
                else:
                    st.error(err[-2000:] if err else "no whitelists read")


with tab_run:
    c = cfg()
    if not c.get("reads"):
        st.info("Set a read path on the Input tab first.")
    else:
        out = path_field("Output prefix", "out", want="dir",
                         caption="Pick a directory, then add the stem for the file names.")
        wl = (os.path.join(c["wl_dir"], c["whitelist"])
              if c.get("whitelist") and c["whitelist"] != "(none)" else None)
        bam = c.get("platform") == "bam"
        illumina = c.get("platform") in ("illumina", "bam")
        extra = []            # only settings that differ from the recommended defaults
        with st.expander("Error correction · the defaults are the recommended settings"):
            st.caption("Change these only for a reason. Each one says what was measured "
                       "when its default was chosen.")
            if illumina:
                mm = st.number_input(
                    "Substitutions allowed in the flanking sequences", 0, 4, 2,
                    help="Indels are not allowed: a gap would slide the 9 nt barcode window "
                         "by a base without any error being visible. Raising this lets a "
                         "short flank match random cDNA and invent clones.")
                if mm != 2:
                    extra += ["--anchor-mismatch", str(mm)]
            else:
                cbd = st.number_input(
                    "Cell barcode: edits allowed when correcting to the whitelist", 0, 3, 2,
                    help="Nanopore errors include insertions and deletions, so this is an "
                         "edit distance. The correction index is exact at 2. At 3 it is "
                         "several times slower per read and rarely recovers more, because "
                         "most cell barcodes are exact whitelist hits or one edit away.")
                cmd_ = st.number_input(
                    "Clone barcode: edits allowed when merging sequencing errors", 0, 2, 1,
                    help="For a short random barcode keep this at 1. At 2, a clone that was "
                         "reproducible at 11-14% in both replicate libraries was merged into "
                         "another one.")
                if cbd != 2:
                    extra += ["--cb-max-dist", str(cbd)]
                if cmd_ != 1:
                    extra += ["--clone-max-dist", str(cmd_)]
            ratio = st.number_input(
                "Clone barcode: merge only into a neighbour this many times more abundant",
                0.0, 50.0, 5.0, step=1.0,
                help="An error copy of an abundant clone is always far rarer than its parent. "
                     "Lowering this starts merging genuinely distinct low-abundance clones; "
                     "0 switches merging off.")
            if ratio != 5.0:
                extra += ["--merge-ratio", f"{ratio:g}"]
            collapse = st.checkbox(
                "Count a UMI error copy as the same molecule", value=True,
                help=("A UMI one substitution away from a more abundant UMI in the same cell "
                      "and clone is counted as an error copy of it." if illumina else
                      "A UMI within one edit of a more abundant UMI in the same cell and clone "
                      "is counted as an error copy of it. On the 10-cycle test library this "
                      "folded 0.82% of UMIs (0.0004% after shuffling UMIs between groups), and "
                      "raised assigned tumour cells from 1,359 to 1,468; the cells it dropped "
                      "were mostly empty droplets."))
            if not collapse:
                extra += ["--no-collapse-umis"]
            informed = False if illumina else st.checkbox(
                "Clone-informed cell barcode correction (not recommended)", value=False,
                help="Retries an uncorrectable cell barcode against the cells already seen "
                     "with the same clone. On the 30-cycle test library it recovered 21% of "
                     "otherwise-discarded reads, but every one joined a cell and clone pair "
                     "that already existed: no new cells, no call changed, slightly fewer "
                     "cells assigned. On a library with heavy ambient barcode RNA it is also "
                     "very slow, because the most common clone is seen in almost every cell.")
        # The Scan tab passes --constructs so a Custom definition is understood there. Without
        # the same flag here, the full extraction only ever saw the bundled constructs and a
        # Custom construct failed with "Unknown construct" after the scan had just worked.
        cpath = APP_DIR / "constructs_current.json"
        cpath.parent.mkdir(parents=True, exist_ok=True)
        cpath.write_text(c["construct_json"], encoding="utf-8")
        if bam:
            args = ["extract", "--bam", c["reads"][0]]
        elif illumina:
            args = ["extract", "--r1", c["reads"][0], "--r2", c["reads"][1]]
        else:
            args = ["ont-extract", *c["reads"]]
        args += ["--construct", c["construct"], "--constructs", str(cpath),
                 "--out", out or "out"]
        if not bam:
            # on the BAM path the lengths come from the CB and UB tags, because Cell Ranger
            # wrote them at the lengths of the chemistry it detected; passing these would only
            # be overridden and logged
            args += ["--cb-len", str(c["cb_len"]), "--umi-len", str(c["umi_len"])]
        if wl:
            args += ["--cell-whitelist", wl]
            if bam:
                st.caption("The BAM's cell barcodes are already corrected by Cell Ranger, so "
                           "this whitelist can only keep them, drop them or rewrite them. Use "
                           "the list that matches this run's chemistry, or none: a mismatched "
                           "one discards most reads and renames the survivors, and the counts "
                           "table then no longer lines up with the GEX object.")
        if informed:
            args += ["--clone-informed-cb"]
        args += extra
        st.code("scorer " + " ".join(args[:1] + ["…"] + args[-6:]), language="bash")

        if st.button("Run full extraction", type="primary", disabled=not out):
            jd = APP_DIR / "jobs" / time.strftime("%Y%m%d-%H%M%S")
            job = jobs.launch(CLI + args + ["--progress-file", str(jd / "status.json")], jd)
            st.session_state["job_dir"] = str(jd)
            st.session_state["job_reads"] = c.get("reads_path")

        jd = st.session_state.get("job_dir")
        # a finished job belongs to the reads it ran on; after the input changes it is stale
        if jd and st.session_state.get("job_reads") != c.get("reads_path"):
            jd = None
        if jd:
            job = jobs.load(jd)

            @st.fragment(run_every=2)
            def progress():
                s = job.status()
                state = job.state()
                stage = s.get("stage", "")
                name, unit = STAGES.get(stage, (stage, "items"))
                st.write(f"**{state}** — {name}" if state == "running" else f"**{state}**")
                if state == "running":
                    done, total = s.get("done", 0), s.get("total")
                    line = f"{done:,} {unit} · {s.get('reads_per_s', 0):,}/s"
                    if s.get("kept") is not None:
                        line += f" · kept {s['kept']:,}"
                    if done or stage == "parse":     # a stage with no count yet says only its name
                        st.write(line)
                    if total:
                        # the parse total is estimated from how far through the files the
                        # reader is (bytes), so it firms up as the run goes; later stages
                        # report an exact total
                        about = "about " if s.get("total_estimated") else ""
                        eta = s.get("eta_s")
                        eta_txt = ("" if eta is None
                                   else f" · about {eta:.0f} s left" if eta < 60
                                   else f" · about {eta // 60:.0f} min left" if eta < 3600
                                   else f" · about {eta / 3600:.1f} h left")
                        st.progress(min(done / total, 1.0),
                                    text=f"{100 * min(done / total, 1.0):.0f}% of "
                                         f"{about}{total:,} {unit}{eta_txt}")
                    else:
                        st.progress(0.0, text=f"{name}…")
                elif state == "done":
                    st.success(f"{s.get('reads', 0):,} reads → {s.get('cells', 0):,} "
                               f"cells, {s.get('rows', 0):,} (cell, clone) pairs")
                    # This fragment refreshes on its own; the clone-calling step below it is
                    # only drawn on a full rerun, so trigger one when the job first finishes.
                    seen = f"done_seen_{jd}"
                    if not st.session_state.get(seen):
                        st.session_state[seen] = True
                        st.rerun(scope="app")
                elif state == "crashed":
                    st.error("the job exited without finishing — see the log")
                with st.expander("log"):
                    st.code(job.tail(40) or "(nothing yet)")

            progress()
            if st.button("Stop"):
                job.cancel()

            counts = job.status().get("counts_path")
            if job.state() == "done" and counts and os.path.exists(counts):
                st.divider()
                st.subheader("Call one clone per cell")
                # Recommend from the data, with the rule `assign --method auto` applies
                # (cli.recommend_method): ambient needs a pool of near-empty droplets to estimate
                # the background; past AMBIENT_RELIABLE_MAX_UMI that pool holds real cells.
                import pandas as pd
                from scorer.cli import recommend_method
                pairs = pd.read_csv(counts, sep="\t", usecols=["cell_barcode", "clone_barcode",
                                                               "n_umi"])
                rec = recommend_method(pairs, min_bc_total_umi=3)
                del pairs
                METHOD_HELP = {
                    "ambient": "Tests each clone against the background of near-empty droplets "
                               "(one-sided beta-binomial, FDR 1%). Calls a cell when exactly one "
                               "clone is more abundant than the background predicts. Best for real "
                               "10x libraries; needs many near-empty droplets.",
                    "dominance": "Calls the top clone when it holds at least 70% of the cell's "
                                 "clone UMIs and the runner-up under 20%. Simple, but shallow "
                                 "droplets of background pass it, and deep cells drift towards the "
                                 "background mix and stop being called.",
                    "majority": "Calls whichever clone has the most UMIs (a tie for the top stays "
                                "uncalled). Calls nearly every barcode with at least 3 UMIs, "
                                "including droplets that hold only background; use it only when "
                                "the background is known to be negligible.",
                }
                method = st.radio(
                    "Calling method", ["ambient", "dominance", "majority"], horizontal=True,
                    index=["ambient", "dominance", "majority"].index(rec["method"]),
                    format_func=lambda m: m + (" (recommended)" if m == rec["method"] else ""),
                    help="Every droplet carries some free-floating barcode RNA, the background. "
                         "The three methods differ in how they separate a cell's own clone from "
                         "it. On the 30-cycle test library dominance assigned 0.1% of cells with "
                         "100 or more UMIs, ambient 25.7%.")
                st.caption(f"**Recommended: {rec['method']}.** {rec['reason']}")
                st.caption(f"**{method}:** {METHOD_HELP[method]}")
                if method == "majority":
                    st.warning("Majority calls background-only droplets too. Check the calls "
                               "against cells that cannot carry the barcode before using them.")
                for w in rec["warnings"]:
                    st.warning(w)
                if st.button("Call clones", type="primary"):
                    prefix = counts[: -len(".cb_clone_umi.tsv")]
                    with st.spinner("calling…"):
                        rc, so, se = run_cli(["assign", "--counts", counts,
                                              "--method", method, "--out", prefix])
                    if rc != 0:
                        st.error((se or so)[-2000:])
                    else:
                        q = json.loads(Path(prefix + ".assign_qc.json").read_text())
                        calls = q.get("calls", {})
                        a1, a2, a3 = st.columns(3)
                        a1.metric("cells assigned", f"{calls.get('assigned', 0):,}")
                        if method == "majority":
                            a2.metric("ties for the top", f"{calls.get('tie', 0):,}")
                        else:
                            a2.metric("multiplets", f"{calls.get('multiplet', 0):,}")
                        a3.metric("distinct clones", f"{q.get('distinct_clones', 0):,}")
                        st.success(f"wrote {prefix}.clone_assignment.tsv; it is now filled "
                                   "in on the Merge tab.")
                        st.session_state["pfpend_assignment"] = prefix + ".clone_assignment.tsv"


with tab_merge:
    c = cfg()
    h5 = path_field("AnnData .h5ad", "h5ad", want="file", exts=(".h5ad",))
    asg = path_field("Assignment TSV", "assignment", want="file",
                     exts=(".tsv", ".txt", ".csv"))
    if h5 and asg and os.path.exists(h5) and os.path.exists(asg):
        try:
            import h5py
            import pandas as pd
            with h5py.File(h5, "r") as f:
                idx = f["obs"][f["obs"].attrs.get("_index", "_index")][:]
            obs_names = [x.decode() if isinstance(x, bytes) else str(x) for x in idx]
            df = pd.read_csv(asg, sep="\t", dtype=str)
            keys = {str(x).split("-")[0].split("_")[-1] for x in obs_names}
            hit = len(keys & set(df["cell_barcode"]))
            a, b = st.columns(2)
            a.metric("cells in the object", f"{len(obs_names):,}")
            b.metric("matched", f"{hit:,}",
                     delta=f"{100 * hit / max(len(obs_names), 1):.1f}%")
            if hit == 0:
                st.error("Nothing matched. Compare the two below — a prefix or "
                         "suffix mismatch is the usual cause.")
                st.write("obs_names:", obs_names[:5])
                st.write("assignment:", df["cell_barcode"].head(5).tolist())
        except Exception as e:  # noqa: BLE001 - surfaced to the user, not swallowed
            st.warning(f"could not preview: {e}")

        outp = path_field(
            "Write to", "out_h5ad", want="save", exts=(".h5ad",),
            default=(h5[:-5] + "_clones.h5ad") if h5.endswith(".h5ad") else None,
            caption="Pick a folder to write into; the file name stays. "
                    "Clicking an existing .h5ad overwrites it.")
        if st.button("Merge", type="primary", disabled=not outp):
            with st.spinner("writing…"):
                rc, so, se = run_cli(["attach", "--h5ad", h5, "--assignment", asg,
                                      "--out", outp])
            st.code(so or se)
            if rc == 0:
                st.success(f"wrote {outp}")
    else:
        st.info("Give an existing .h5ad and an assignment TSV.")
