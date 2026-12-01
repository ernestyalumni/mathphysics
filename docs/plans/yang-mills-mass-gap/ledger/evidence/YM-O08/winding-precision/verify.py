"""Build the instrument on pinned Wilson sources and replay the registered winding checks."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
from controls import decode, verify_controls

HERE = Path(__file__).resolve().parent
CELLS = ((4, 2.4), (2, 2.4), (4, 0.), (6, 2.27), (6, 2.285))


def digest(data):
    return hashlib.sha256(data).hexdigest()


def prepare(source, work, reference):
    build = work / "source"
    build.mkdir()
    pin = reference["revision"]
    has_object = subprocess.run(
        ["git", "-C", source, "cat-file", "-e", pin + "^{commit}"],
        stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    ).returncode == 0
    for name, expected in reference["source_sha256"].items():
        if has_object:
            data = subprocess.check_output(["git", "-C", source, "show", f"{pin}:{name}"])
        else:
            data = (source / name).read_bytes()
        if digest(data) != expected:
            raise ValueError(f"wrong frozen source for {name}")
        (build / Path(name).name).write_bytes(data)

    # Keep the unmodified observer beside the compiled copy. Only controls and
    # the post-measurement hook are added. Registered stdout is left intact.
    observer = (build / "observer.rs").read_text()
    observer = observer.replace("../../../../../../Rust/lattice-gauge/src/", "")
    main = "fn main() {"
    measure = "let bits = winding_bits(&field);"
    if observer.count(main) != 1 or observer.count(measure) != 1:
        raise ValueError("the measurement hooks no longer match")
    observer = observer.replace(main, """mod interval;
fn main() {
    if std::env::args().nth(1).as_deref() == Some("controls") {
        interval::controls();
        return;
    }
    let mut audit = interval::Audit::new();""")
    observer = observer.replace(measure, measure + """
        if sweep % 64 == 0 {
            audit.record(&field, sweep, &bits);
        }""")
    (build / "main.rs").write_text(observer)
    shutil.copyfile(HERE / "interval.rs", build / "interval.rs")
    executable = work / "observer"
    subprocess.run(
        ["rustc", "--edition", "2021", "-O", build / "main.rs", "-o", executable],
        check=True,
    )
    return executable


def verify_signs(chain, n):
    observations = {}
    minimum = None
    classifications = {}
    with (chain / "margins.tsv").open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            key = tuple(int(row[x]) for x in ("sweep", "time", "axis"))
            sweep, time, axis = key
            if sweep not in range(64, 4097, 64) or not 0 <= time < n or not 0 <= axis < 3:
                raise ValueError(f"unexpected audit coordinate {key}")
            if key in observations:
                raise ValueError(f"duplicate audit coordinate {key}")
            lo, hi, direct = [decode(row[x]) for x in ("lower_bits", "upper_bits", "float_bits")]
            if not all(map(math.isfinite, (lo, hi, direct))) or lo > hi:
                raise ValueError(f"invalid interval at {key}")
            sigma = (direct > 0) - (direct < 0)
            strict = 1 if lo > 0 else -1 if hi < 0 else 0
            code = None if row["code_sign"] == "NA" else int(row["code_sign"])
            if code is not None and code != sigma:
                status = "code-mismatch"
            elif not strict:
                status = "unresolved"
            elif strict != sigma:
                status = "sign-mismatch"
            elif code is None:
                status = "slice-tie"
            else:
                status = "certified"
            if status != row["status"] or sigma != int(row["float_sign"]):
                raise ValueError(f"observer and independent classification differ at {key}")
            observations[key] = sigma
            classifications[status] = classifications.get(status, 0) + 1
            if status == "certified":
                margin = max(lo, -hi)
                if minimum is None or margin < minimum["absolute_sum"]:
                    minimum = dict(absolute_sum=margin, sweep=sweep, time=time, axis=axis,
                                   lower=lo, upper=hi, float_sum=direct)
            elif not (chain / f"exception-{sweep}-{time}-{axis}.tsv").is_file():
                raise ValueError(f"missing saved inputs for {status} at {key}")

    if len(observations) != 64 * 3 * n:
        raise ValueError("incomplete audit coverage")
    sweeps = 0
    with (chain / "replay.tsv").open() as stream:
        for sweeps, row in enumerate(csv.DictReader(stream, delimiter="\t"), 1):
            if int(row["sweep"]) != sweeps:
                raise ValueError("missing or unordered sweep")
            if sweeps % 64:
                continue
            labels = []
            for time in range(n):
                signs = [observations[sweeps, time, axis] for axis in range(3)]
                labels.append(None if 0 in signs else sum(1 << k for k, s in enumerate(signs) if s < 0))
            masks = [0] * 8
            ties = 0
            for time, left in enumerate(labels):
                right = labels[(time + n // 2) % n]
                if left is None or right is None:
                    ties += 1
                else:
                    masks[left ^ right] += 1
            if masks != [int(row[f"m{k}"]) for k in range(8)] or ties != int(row["ties"]):
                raise ValueError(f"audited signs disagree with printed XOR histogram at {sweeps}")
    if sweeps != 4096:
        raise ValueError("incomplete chain stdout")
    return dict(coverage=len(observations), classifications=classifications, minimum=minimum)


def replay(work, executable, reference, cell, replica):
    name = f"c{cell}-r{replica}"
    target = work / name
    target.mkdir()
    with (target / "replay.tsv").open("xb") as out, (target / "stderr.txt").open("xb") as err:
        subprocess.run([executable, str(cell), str(replica)], cwd=target, stdout=out, stderr=err, check=True)
    analysis = verify_signs(target, CELLS[cell][0])
    hashes = [digest((target / file).read_bytes()) for file in ("replay.tsv", "margins.tsv")]
    return dict(chain=name, hashes=hashes, matches=hashes == reference["chains"][name], **analysis)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-checkout", required=True, type=Path, help="mathphysics source tree")
    parser.add_argument("--scratch", required=True, type=Path, help="external directory for the build and raw replay")
    parser.add_argument("--receipt-dir", type=Path, help="directory for compact JSON results (default: this scratch run)")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--chain", nargs=2, metavar=("CELL", "REPLICA"), type=int, action="append")
    group.add_argument("--all", action="store_true", help="replay all 40 streams serially")
    group.add_argument("--controls-only", action="store_true")
    args = parser.parse_args()
    chosen = args.chain or [(0, 0)]
    if args.all:
        chosen = [(c, r) for c in range(5) for r in range(8)]
    elif args.controls_only:
        chosen = []
    if len(set(map(tuple, chosen))) != len(chosen) or any(c not in range(5) or r not in range(8) for c, r in chosen):
        parser.error("select unique (cell, replica) pairs in 0..4 and 0..7")
    if not args.source_checkout.is_dir():
        parser.error("source checkout does not exist")
    args.scratch.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix="ym-winding-", dir=args.scratch.resolve()))
    destination = (args.receipt_dir or work).resolve()
    destination.mkdir(parents=True, exist_ok=True)
    report_path = destination / (work.name + ".json")
    expected = json.loads((HERE / "receipt.json").read_text())
    report = dict(source_revision=expected["revision"], chains=[])
    print(f"Run directory: {work}", flush=True)
    try:
        report["compiler"] = subprocess.check_output(["rustc", "--version"], text=True).strip()
        executable = prepare(args.source_checkout.resolve(), work, expected)
        report["controls"] = verify_controls(executable)
        if report["controls"] != expected["controls"]:
            raise ValueError("the exact-control transcript differs from its registered digest")
        for cell, replica in chosen:
            row = replay(work, executable, expected, cell, replica)
            report["chains"].append(row)
            if not row["matches"] or set(row["classifications"]) != {"certified"}:
                raise ValueError(f"unmatched reference or uncertified signs on {row['chain']}")
            print(f"{row['chain']}: both hashes matched, {row['coverage']} certified", flush=True)
        report["complete"] = True
    except Exception as exc:
        report.update(complete=False, error=str(exc))
        raise
    finally:
        with report_path.open("x") as f:
            json.dump(report, f, indent=2)
            f.write("\n")
        print(f"Receipt: {report_path}", flush=True)


if __name__ == "__main__":
    main()
