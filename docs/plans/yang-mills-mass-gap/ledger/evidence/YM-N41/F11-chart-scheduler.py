#!/usr/bin/env python3
"""Schedule isolated F11 combined charts on at most two local CPU processes."""
import argparse
import fcntl
import hashlib
import itertools
import json
import os
import subprocess
import time
from datetime import datetime, timezone
from pathlib import Path


CHARTS = tuple("".join(x) for x in itertools.product("+-", repeat=3))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def utc():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def append_status(path, line):
    with path.open("a", encoding="utf-8") as stream:
        fcntl.flock(stream, fcntl.LOCK_EX)
        stream.write(f"{utc()} | {line}\n")
        stream.flush()
        fcntl.flock(stream, fcntl.LOCK_UN)


def checkpoint(path, state):
    temp = path.with_suffix(".tmp")
    with temp.open("w", encoding="ascii") as stream:
        json.dump(state, stream, indent=2, sort_keys=True)
        stream.write("\n")
    os.replace(temp, path)


def machine_sample(args, chart_dir):
    result = subprocess.run([str(args.monitor), "-1"], capture_output=True,
                            text=True, timeout=20, check=False)
    (chart_dir/"monitor.txt").write_text(result.stdout+result.stderr, encoding="utf-8")
    require(result.returncode == 0, "fresh resource sample failed")
    summary = " ".join(line.strip() for line in result.stdout.splitlines()
                       if line.startswith(("CPU ", "MEM ", "CHECK ")))
    require(bool(summary), "fresh sample lacks resource lines")
    return summary


def command(args, chart, chart_dir):
    return [
        "/usr/bin/time", "-v", "-o", str(chart_dir/"resources.log"),
        "timeout", "300s", "bash", "-c",
        'ulimit -v 524288; exec nice -n 19 "$@"', "f11-chart",
        str(args.python), "-B", str(args.driver),
        "--fourier", str(args.fourier), "--fourier-sha256", args.fourier_sha256,
        "--conversion", str(args.conversion), "--heldout-moments", str(args.heldout_moments), f"--chart={chart}",
        "--budget", "combined", "--target", "u", "--target", "ell", "--target", "S",
        "--flint-helper", str(args.flint_helper),
        "--flint-helper-sha256", args.flint_helper_sha256,
        "--split-helper",str(args.split_helper),"--split-helper-sha256",args.split_helper_sha256,
        "--witness-policy","leaves",
        "--output-dir", str(chart_dir/"cover"),
    ]


def run(args):
    charts = tuple(args.charts.split(","))
    require(charts and len(set(charts)) == len(charts)
            and set(charts) <= set(CHARTS), "invalid or duplicate chart selection")
    require(1 <= args.workers <= 2 and args.stagger_seconds >= 5.0,
            "registered worker/stagger bound")
    require(subprocess.run(["mountpoint", "-q", str(args.mountpoint)],
                           check=False).returncode == 0, "required data mount unavailable")
    require(args.status_file.is_file(), "missing coordination status file")
    for name in ("python", "driver", "fourier", "conversion", "heldout_moments", "flint_helper", "split_helper", "monitor"):
        require(getattr(args, name).is_absolute() and getattr(args, name).is_file(),
                f"{name} must be an existing absolute file")
    require(args.output_root.is_absolute(), "output root must be absolute")
    args.output_root.mkdir(exist_ok=False)
    progress = args.output_root/"schedule-progress.json"
    state = {"budget": "combined", "targets": ["u", "ell", "S"], "charts": list(charts),
             "workers": args.workers, "stagger_seconds": args.stagger_seconds,
             "runs": {chart: {"status": "PENDING", "exit_code": None,
                               "manifest_sha256": None} for chart in charts},
             "complete": False}
    checkpoint(progress, state)
    pending = list(charts)
    active = {}
    last_launch = -float("inf")

    def finish(chart, process, stdout, stderr, chart_dir, claim):
        rc = process.wait()
        stdout.close()
        stderr.close()
        (chart_dir/"exit.txt").write_text(f"{rc}\n", encoding="ascii")
        entry = state["runs"][chart]
        entry["exit_code"] = rc
        entry["status"] = "EXIT_ZERO" if rc == 0 else "EXIT_NONZERO"
        manifest = chart_dir/"cover"/"manifest.json"
        if manifest.is_file():
            entry["manifest_sha256"] = sha(manifest)
            with manifest.open(encoding="ascii") as stream:
                data = json.load(stream)
            entry["chart_statuses"] = data["statuses"]
            entry["cover_complete"] = data["complete"]
        append_status(args.status_file, f"RELEASE {claim} desktop CPU | exit {rc}; chart output retained.")
        checkpoint(progress, state)
        print(f"{utc()} {chart} finished exit={rc} {entry.get('chart_statuses')}", flush=True)

    try:
        while pending or active:
            for chart, job in list(active.items()):
                if job[0].poll() is not None:
                    finish(chart, *job)
                    del active[chart]
            if pending and len(active) < args.workers and time.monotonic()-last_launch >= args.stagger_seconds:
                chart = pending.pop(0)
                chart_dir = args.output_root/f"run-{chart}"
                chart_dir.mkdir(exist_ok=False)
                entry = state["runs"][chart]
                try:
                    summary = machine_sample(args, chart_dir)
                except (ValueError, subprocess.TimeoutExpired, OSError) as exc:
                    entry["status"] = "NOT_LAUNCHED"
                    (chart_dir/"launch-error.txt").write_text(str(exc), encoding="utf-8")
                    checkpoint(progress, state)
                    print(f"{utc()} {chart} not launched: {exc}", flush=True)
                    continue
                claim = f"{args.session}/{chart}"
                append_status(args.status_file,
                              f"CLAIM {claim} desktop CPU | F11 combined chart {chart}, "
                              f"one nice19 CPU 300s/512MiB, no GPU; {summary}")
                stdout = (chart_dir/"stdout.log").open("wb")
                stderr = (chart_dir/"stderr.log").open("wb")
                try:
                    process = subprocess.Popen(command(args, chart, chart_dir), stdout=stdout, stderr=stderr)
                except OSError as exc:
                    stdout.close()
                    stderr.close()
                    entry["status"] = "NOT_LAUNCHED"
                    (chart_dir/"launch-error.txt").write_text(str(exc), encoding="utf-8")
                    append_status(args.status_file, f"RELEASE {claim} desktop CPU | launch error.")
                    checkpoint(progress, state)
                    continue
                last_launch = time.monotonic()
                active[chart] = (process, stdout, stderr, chart_dir, claim)
                entry["status"] = "RUNNING"
                checkpoint(progress, state)
                print(f"{utc()} {chart} launched; active={len(active)}", flush=True)
            if pending or active:
                time.sleep(1)
    finally:
        # A scheduler interruption does not discard any active chart or
        # silently release a still-running child. Each child retains its
        # original timeout; wait/reap and write its actual exit receipt.
        for chart, job in active.items():
            finish(chart, *job)
    state["complete"] = True
    checkpoint(progress, state)
    print(json.dumps(state, sort_keys=True), flush=True)


def main():
    parser = argparse.ArgumentParser(__doc__)
    for name in ("python", "driver", "fourier", "conversion", "heldout-moments", "flint-helper",
                 "monitor", "split-helper", "status-file", "mountpoint", "output-root"):
        parser.add_argument("--"+name, dest=name.replace("-", "_"), type=Path, required=True)
    parser.add_argument("--fourier-sha256", required=True)
    parser.add_argument("--flint-helper-sha256", required=True)
    parser.add_argument("--split-helper-sha256",required=True)
    parser.add_argument("--session", required=True)
    parser.add_argument("--charts", default=",".join(CHARTS))
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--stagger-seconds", type=float, default=8.0)
    run(parser.parse_args())


if __name__ == "__main__":
    main()
