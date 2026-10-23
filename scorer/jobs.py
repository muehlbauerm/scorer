"""Background job model for the scorer app.

A full extraction over a 10 GB library takes tens of minutes, which is far too
long to hold a Streamlit script open for. Jobs therefore run as a *subprocess*
of the `scorer` CLI rather than a thread:

- Streamlit re-executes its whole script on every widget interaction, so a
  thread's lifetime is hard to reason about and a browser refresh loses the
  handle. A subprocess is owned by the OS and survives both.
- The work is CPU-bound pure Python, so a thread would share the GIL with
  Streamlit's own script runner and make the UI sluggish for the whole run.
- `start_new_session=True` puts the child in its own process group, so
  cancelling also kills the `pigz`/`gzip` children the reader spawns. A thread
  cannot be cancelled at all.
- It runs the exact command a user could paste into a terminal, so the GUI
  cannot silently diverge from the documented pipeline.

Progress travels through a small JSON file that the CLI rewrites atomically, so
a reader never sees a half-written file.
"""
import json
import os
import sys
import shlex
import signal
import subprocess
import time
from dataclasses import dataclass
from pathlib import Path


def write_status(path, **fields):
    """Atomically replace the status file. Safe to call very often."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump({"updated": time.time(), **fields}, fh)
    os.replace(tmp, path)


class StatusWriter:
    """Throttled progress callback that the CLI installs when asked for one."""

    def __init__(self, path, every=1.5):
        self.path = path
        self.every = every
        self._last = 0.0
        self.started = time.time()
        self._stage = None
        self._stage_started = self.started
        self._stage_base = 0

    def __call__(self, stage, done=0, total=None, force=False, **extra):
        now = time.time()
        if stage != self._stage:
            # Rate must be measured within the stage. Dividing a stage's counter
            # by the whole run's elapsed time makes a healthy phase look 40x
            # slower than it is, which is exactly how someone kills a good job.
            self._stage = stage
            self._stage_started = now
            self._stage_base = done
            force = True
        if not force and now - self._last < self.every:
            return
        self._last = now
        rate = ((done - self._stage_base)
                / max(now - self._stage_started, 1e-9))
        write_status(self.path, state="running", stage=stage, done=done,
                     total=total, reads_per_s=round(rate),
                     elapsed_s=round(now - self.started, 1),
                     stage_elapsed_s=round(now - self._stage_started, 1),
                     eta_s=(round((total - done) / rate) if total and rate > 0 else None),
                     **extra)

    def finish(self, state="done", **extra):
        write_status(self.path, state=state, stage="done",
                     elapsed_s=round(time.time() - self.started, 1), **extra)


@dataclass
class Job:
    job_dir: Path
    cmd: list

    @property
    def status_path(self):
        return self.job_dir / "status.json"

    @property
    def log_path(self):
        return self.job_dir / "stderr.log"

    @property
    def pid(self):
        p = self.job_dir / "pid"
        return int(p.read_text().strip()) if p.exists() else None

    def status(self):
        try:
            with open(self.status_path, encoding="utf-8") as fh:
                return json.load(fh)
        except (FileNotFoundError, json.JSONDecodeError):
            return {"state": "starting"}

    def is_running(self):
        """Is the worker still alive?

        `os.kill(pid, 0)` is the POSIX idiom but is wrong on Windows, where signal 0 is
        CTRL_C_EVENT -- the "liveness check" would send a real event to the process group.
        On Windows, ask the OS for the handle instead.
        """
        pid = self.pid
        if pid is None:
            return False
        if sys.platform == "win32":
            import ctypes
            SYNCHRONIZE, STILL_ACTIVE = 0x00100000, 259
            h = ctypes.windll.kernel32.OpenProcess(SYNCHRONIZE | 0x400, False, pid)
            if not h:
                return False
            code = ctypes.c_ulong()
            ok = ctypes.windll.kernel32.GetExitCodeProcess(h, ctypes.byref(code))
            ctypes.windll.kernel32.CloseHandle(h)
            return bool(ok) and code.value == STILL_ACTIVE
        try:
            os.kill(pid, 0)
        except OSError:
            return False
        return True

    def tail(self, n=40):
        try:
            return "".join(open(self.log_path, encoding="utf-8").readlines()[-n:])
        except FileNotFoundError:
            return ""

    def state(self):
        """What to show the user, reconciling the file against the real process.

        A status file saying "running" for a process that has gone is a crash,
        not progress -- without this check the UI would spin forever.
        """
        st = self.status()
        if st.get("state") == "running" and not self.is_running():
            return "crashed"
        return st.get("state", "starting")

    def cancel(self, grace=5.0):
        pid = self.pid
        if pid is None:
            return
        if sys.platform == "win32":
            # os.killpg/os.getpgid/SIGKILL do not exist on Windows; taskkill /T ends the tree.
            subprocess.run(["taskkill", "/F", "/T", "/PID", str(pid)],
                           capture_output=True, check=False)
            return
        try:
            os.killpg(os.getpgid(pid), signal.SIGTERM)
        except OSError:
            return
        deadline = time.time() + grace
        while time.time() < deadline and self.is_running():
            time.sleep(0.2)
        if self.is_running():
            try:
                os.killpg(os.getpgid(pid), signal.SIGKILL)
            except OSError:
                pass
        write_status(self.status_path, state="cancelled", stage="cancelled")

    def command_line(self):
        return shlex.join(self.cmd)


def launch(cmd, job_dir):
    """Start a job and return a handle. `cmd` is a list, never a shell string."""
    job_dir = Path(job_dir)
    job_dir.mkdir(parents=True, exist_ok=True)
    (job_dir / "cmd.txt").write_text(shlex.join(cmd) + "\n")
    write_status(job_dir / "status.json", state="starting", stage="starting")
    log = open(job_dir / "stderr.log", "w", encoding="utf-8")
    proc = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT,
                            start_new_session=True)
    (job_dir / "pid").write_text(str(proc.pid))
    return Job(job_dir=job_dir, cmd=cmd)


def load(job_dir):
    job_dir = Path(job_dir)
    cmd_file = job_dir / "cmd.txt"
    cmd = shlex.split(cmd_file.read_text()) if cmd_file.exists() else []
    return Job(job_dir=job_dir, cmd=cmd)


def list_jobs(root):
    root = Path(root)
    if not root.exists():
        return []
    return [load(d) for d in sorted(root.iterdir(), reverse=True) if d.is_dir()]
