"""Assemble the registered R482 sampler and quaternion reader from verified R470 sources."""

import argparse
import hashlib
from pathlib import Path
import subprocess


PLAN = "docs/plans/yang-mills-mass-gap/ledger/evidence/"
R470 = "2469a98b3e035ddd6b639482caf39ed17f4c5b46"
R470_SOURCE_DIGESTS = {
    "prepare_sampler.py": "75be682f2b99a7f52b9fec018f9631e9a4beab88df54e3450d39df7ffda72cca",
    "wilson_sheet.rs": "80f36b656ab742114bdeb2e280fab6bb8cd66e30c61f5952996f1d92d88c4b57",
    "sheet_quaternion.py": "730e9919c2eb42ec0c3ba9c5a7ac572a480e706b88587e012a2936a3bd9e4ca2",
}
R461 = "797460545bc7183e032864e1271af6cd49e88baf"
R461_READER_DIGEST = "def5be528a98627ff52ea740dba59e7258150e2d8865d041471ac52105940a90"
CRATE = "Rust/lattice-gauge"
CRATE_TREE = "8090d9a921c3697420cc8a3e924ccf0a1916b8f3"

SEED = 9_482_000_000
CELL2_BURN = 65_536
CELL2_FRAMES = 2_048
CELL2_STRIDE = 64
FROZEN_BIAS_CENTS = (0, 115, 217, 320, 368, 433, 468, 491, 460, 497, 490, 479, 403, 364, 290, 198, 90)


def git(repo, *args):
    return subprocess.check_output(["git", "-C", str(repo), *args])


def pinned_source(repo, commit, path, digest):
    source = git(repo, "show", f"{commit}:{path}")
    if hashlib.sha256(source).hexdigest() != digest:
        raise ValueError(f"source digest differs from the pin for {path}")
    return source


def prior_source(repo, filename):
    return pinned_source(repo, R470, PLAN + "YM-R470/" + filename, R470_SOURCE_DIGESTS[filename])


def replace(source, old, new, count=1):
    if source.count(old) != count:
        raise ValueError(f"unexpected occurrence count in the frozen source for {old!r}")
    return source.replace(old, new)


def sampler_delta(source):
    rust_bias = ", ".join(map(str, FROZEN_BIAS_CENTS))
    source = replace(
        source, "const SEED_BASE: u64 = 9_470_000_000;", f"const SEED_BASE: u64 = {SEED:_};"
    )
    source = replace(
        source,
        "    beta: f64,\n    bias_slope: f64,\n",
        "    beta: f64,\n    bias_cents: [i32; STAGES],\n",
    )
    source = replace(
        source,
        "const CELLS: [Cell; 3] = [",
        f"const FROZEN_BIAS_CENTS: [i32; STAGES] = [\n    {rust_bias},\n];\n\n"
        "const CELLS: [Cell; 3] = [",
    )
    source = replace(source, "        bias_slope: 0.0,", "        bias_cents: [0; STAGES],", count=2)
    source = replace(
        source,
        "        bias_slope: 2.0 / 5.0,\n"
        "        burn: 4096,\n        frames: 512,\n        stride: 16,",
        "        bias_cents: FROZEN_BIAS_CENTS,\n"
        f"        burn: {CELL2_BURN:_},\n"
        f"        frames: {CELL2_FRAMES:_},\n"
        f"        stride: {CELL2_STRIDE},",
    )
    source = replace(
        source,
        "    increments: &[f64; SHEET_FACES],\n    bias_slope: f64,\n",
        "    increments: &[f64; SHEET_FACES],\n    bias: &[f64; STAGES],\n",
    )
    source = replace(source, "    let mut weights = [0.0; STAGES];", "    let mut weights = *bias;")
    source = replace(
        source,
        "        weights[k] = prefix + bias_slope * k.min(SHEET_FACES - k) as f64;",
        "        weights[k] = prefix + bias[k];",
    )
    source = replace(
        source,
        "    recording: bool,\n    bias_slope: f64,\n",
        "    recording: bool,\n    bias: &[f64; STAGES],\n",
    )
    source = replace(source, "increments, bias_slope", "increments, bias", count=2)
    source = replace(source, "        bias_slope,\n", "        bias_cents,\n")
    source = replace(
        source,
        "    let mut stage = SHEET_FACES * replica as usize / 3;",
        "    let bias = bias_cents.map(|cents| f64::from(cents) / 100.0);\n"
        "    let bias_correction_cents = bias_cents[0] - bias_cents[SHEET_FACES];\n"
        "    let mut stage = SHEET_FACES * replica as usize / 3;",
    )
    source = replace(source, "recording, bias_slope", "recording, &bias")
    source = replace(
        source,
        "switches={switches} raw_p0=",
        "switches={switches} bias_correction_cents={bias_correction_cents} raw_p0=",
    )
    source = replace(source, "r470-wilson-sheet", "r482-wilson-sheet", count=2)
    return replace(source, "R470 ", "R482 ", count=2)


def reader_delta(source):
    source = replace(
        source,
        "CELLS = {0: (0.0, 64, 32, 4), 1: (0.5, 1024, 256, 8), 2: (2.3898, 4096, 512, 16)}",
        "CELLS = {\n"
        "    0: (0.0, 64, 32, 4),\n"
        "    1: (0.5, 1024, 256, 8),\n"
        f"    2: (2.3898, {CELL2_BURN:_}, {CELL2_FRAMES:_}, {CELL2_STRIDE}),\n"
        "}\n"
        f"FROZEN_BIAS_CENTS = {FROZEN_BIAS_CENTS}",
    )
    source = replace(source, "9470000000", str(SEED))
    source = replace(
        source,
        "def normalize(increments, cell):\n"
        "    logits = [0.0]\n"
        "    total = 0.0\n"
        "    for stage, increment in enumerate(increments, start=1):\n"
        "        total += increment\n"
        "        bias = 2 * min(stage, STAGES - 1 - stage) / 5 if cell == 2 else 0.0\n"
        "        logits.append(total + bias)\n",
        "def normalize(increments, cell):\n"
        "    bias_cents = FROZEN_BIAS_CENTS if cell == 2 else (0,) * STAGES\n"
        "    logits = [bias_cents[0] / 100.0]\n"
        "    total = 0.0\n"
        "    for stage, increment in enumerate(increments, start=1):\n"
        "        total += increment\n"
        "        logits.append(total + bias_cents[stage] / 100.0)\n",
    )
    source = replace(
        source,
        "    reader = pinned_reader(args.r461_reader)\n",
        '    bundled = Path(__file__).with_name("bridge_quaternion.py")\n'
        "    reader = pinned_reader(args.r461_reader if args.r461_reader is not None else bundled)\n",
    )
    return replace(source, "R470", "R482", count=12)


def prepare(repo, build_dir):
    crate_tree = git(repo, "rev-parse", f"HEAD:{CRATE}").decode().strip()
    crate_status = git(repo, "status", "--porcelain", "--untracked-files=all", "--", CRATE)
    if crate_tree != CRATE_TREE or crate_status:
        raise ValueError("the working lattice-gauge crate differs from the clean pinned tree")

    assembler = {"__name__": "_r482_pinned_r470_assembler"}
    assembler_source = prior_source(repo, "prepare_sampler.py")
    exec(compile(assembler_source, "pinned R470 prepare_sampler.py", "exec"), assembler)
    if assembler["CRATE_TREE"] != CRATE_TREE:
        raise ValueError("R470 assembler expects a different native crate")
    prefix = assembler["shared_source"](repo)
    prefix = replace(
        prefix,
        "//! Native R470 full-sheet sampler with pinned R461 and R465 routines.",
        "//! Native R482 full-sheet sampler adapted from pinned R470 acquisition.",
    )
    sampler = sampler_delta(prior_source(repo, "wilson_sheet.rs").decode("utf-8"))
    manifest = replace(assembler["cargo_manifest"](repo), "r470-wilson-sheet", "r482-wilson-sheet")
    reader = reader_delta(prior_source(repo, "sheet_quaternion.py").decode("utf-8"))
    r461_reader = pinned_source(
        repo, R461, PLAN + "YM-R461/bridge_quaternion.py", R461_READER_DIGEST
    )
    compile(reader, "generated R482 sheet_quaternion.py", "exec")
    compile(r461_reader, "pinned R461 bridge_quaternion.py", "exec")

    source_dir = build_dir / "src"
    source_dir.mkdir(parents=True, exist_ok=True)
    (source_dir / "main.rs").write_text(prefix + sampler, encoding="utf-8")
    (build_dir / "Cargo.toml").write_text(manifest, encoding="utf-8")
    (build_dir / "sheet_quaternion.py").write_text(reader, encoding="utf-8")
    (build_dir / "bridge_quaternion.py").write_bytes(r461_reader)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build_dir", type=Path)
    args = parser.parse_args()
    try:
        repo = Path(git(Path.cwd(), "rev-parse", "--show-toplevel").decode().strip())
        prepare(repo, args.build_dir)
    except (OSError, ValueError, SyntaxError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"prepare_r482.py: {error}\n")


if __name__ == "__main__":
    main()
