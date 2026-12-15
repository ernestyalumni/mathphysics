"""Build the R492 runtime with verified R482 native geometry and joint updates."""

import argparse
from hashlib import sha256
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


R482_PIN = (
    "8c1ee3734071127daa59e596f2b48e8d6cda4aab:"
    "docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R482/prepare_r482.py"
)
R482_ADAPTER_SHA = "73669fee12bf96aac1c05b8643d95b37bf0ad3697a83b5ed5f510c6394af21ba"
R482_NATIVE_SHA = "0269aabc9cdd648e31344ed9b4c397bbd20cbc8b3bad7e7af80b92566389b376"
CRATE_TREE = "8090d9a921c3697420cc8a3e924ccf0a1916b8f3"


def git(repo, *args):
    return subprocess.check_output(["git", "-C", str(repo), *args])


def between(source, start, end):
    i = source.index(start)
    return source[i:source.index(end, i + len(start))]


def replace(source, old, new):
    if source.count(old) != 1:
        raise ValueError(f"unexpected R482 source layout at {old!r}")
    return source.replace(old, new)


def shared_source(native):
    source = native[:native.index("fn write_frame(")]
    source = replace(
        source,
        "//! Native R482 full-sheet sampler adapted from pinned R470 acquisition.",
        "//! R492 temperature exchange with pinned R482 joint Wilson transitions.",
    )
    source += between(native, "fn log_q(", "struct Cell {")
    source = replace(source, "const SEED_BASE: u64 = 9_482_000_000;\n", "")
    source += between(native, "const FROZEN_BIAS_CENTS:", "const CELLS:")
    source += between(native, "struct SheetFace {", "    fn commit_refresh(")
    source += """    fn install_field(&mut self, lattice: &Lattice, stage: usize) -> Result<(), String> {
        match self {
            Self::Cpu => {
                let _ = (lattice, stage);
            }
            #[cfg(feature = "cuda")]
            Self::Gpu(stages) => {
                let target = &mut stages[stage];
                target.upload(&lattice.links)?;
                target.sweep = lattice.sweep;
            }
        }
        Ok(())
    }
}

"""
    source += between(native, "fn probabilities(", "struct Draw {")
    former_draw = between(native, "fn draw_stage(", "fn refresh_marked(")
    calculation = between(former_draw, "    let beta = lattice.beta;", "    let actual = match mode {")
    calculation = replace(calculation, "    let need_joint = mode == Mode::Joint || recording;\n", "")
    calculation = replace(
        calculation, "        if need_joint && entry.color == color {", "        if entry.color == color {"
    )
    calculation = replace(
        calculation,
        "    let joint_probabilities = if need_joint {\n"
        "        Some(probabilities(&joint_increments, bias)?)\n"
        "    } else {\n"
        "        None\n"
        "    };\n",
        "    let joint_probabilities = probabilities(&joint_increments, bias)?;\n",
    )
    source += """struct StagePosteriors {
    raw: [f64; STAGES],
    joint: [f64; STAGES],
    staples: [Option<[Quaternion; 2]>; SHEET_FACES],
}

fn stage_posteriors(
    lattice: &Lattice,
    sheet: &[SheetFace; SHEET_FACES],
    color: usize,
    bias: &[f64; STAGES],
) -> Result<StagePosteriors, String> {
"""
    source += calculation
    source += """    Ok(StagePosteriors {
        raw: raw_probabilities,
        joint: joint_probabilities,
        staples,
    })
}

struct Draw {
    after: usize,
    staples: [Option<[Quaternion; 2]>; SHEET_FACES],
}

fn joint_draw(lattice: &Lattice, epoch: u32, posteriors: StagePosteriors) -> Result<Draw, String> {
    let actual = &posteriors.joint;
"""
    source += between(former_draw, "    let mut stream = Stream::new(", "    let comparison = ")
    source += """    Ok(Draw {
        after,
        staples: posteriors.staples,
    })
}

"""
    source += between(native, "fn refresh_marked(", "fn run()")
    return source


def prepare(repo, build):
    loader_source = git(repo, "show", R482_PIN)
    if sha256(loader_source).hexdigest() != R482_ADAPTER_SHA:
        raise ValueError("R482 assembly adapter differs from its source pin")
    loader = {"__name__": "_r492_pinned_r482_adapter"}
    exec(compile(loader_source, "pinned R482 prepare_r482.py", "exec"), loader)
    if loader["CRATE_TREE"] != CRATE_TREE:
        raise ValueError("R482 assembly adapter expects a different native crate")

    build.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="pinned-r482-", dir=build) as temp:
        previous = Path(temp)
        loader["prepare"](repo, previous)
        native = (previous / "src/main.rs").read_bytes()
        if sha256(native).hexdigest() != R482_NATIVE_SHA:
            raise ValueError("assembled R482 native source differs from its source pin")
        manifest = replace(
            (previous / "Cargo.toml").read_text(encoding="utf-8"), "r482-wilson-sheet", "r492"
        )
    runtime = Path(__file__).with_name("tempered_runtime.rs").read_text(encoding="utf-8")
    source = build / "src"
    source.mkdir(exist_ok=True)
    (source / "main.rs").write_text(shared_source(native.decode("utf-8")) + runtime, encoding="utf-8")
    (build / "Cargo.toml").write_text(manifest, encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build_dir", type=Path)
    args = parser.parse_args()
    try:
        repo = Path(git(Path.cwd(), "rev-parse", "--show-toplevel").decode().strip())
        prepare(repo, args.build_dir)
    except (OSError, ValueError, SyntaxError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"prepare_r492.py: {error}\n")


if __name__ == "__main__":
    main()
