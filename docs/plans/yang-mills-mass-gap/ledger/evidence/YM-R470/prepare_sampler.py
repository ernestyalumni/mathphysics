"""Assemble R470 with SHA-verified R461 geometry and the R465 conditional normalizer."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess


PLAN = "docs/plans/yang-mills-mass-gap/ledger/evidence/"
R461 = (
    "797460545bc7183e032864e1271af6cd49e88baf",
    PLAN + "YM-R461/wilson_bridge.rs",
    "4d7d70d94bda3daf976fb117d21fb84e059b8269616c59d677f7f048e1fa0a72",
)
R465 = (
    "1a2cdac8e26a3c46ab51eaabb18beb7e48251db2",
    PLAN + "YM-R465/wilson_mixture.rs",
    "890dd7211d9c33538905193c2dbcfe0c1fb9c3f8b5c31e08930ea78f9ecc07ac",
)
CRATE = "Rust/lattice-gauge"
CRATE_TREE = "8090d9a921c3697420cc8a3e924ccf0a1916b8f3"


def git(repo, *args):
    return subprocess.check_output(["git", "-C", str(repo), *args])


def pinned_source(repo, pin):
    commit, path, expected_digest = pin
    source = git(repo, "show", f"{commit}:{path}")
    if hashlib.sha256(source).hexdigest() != expected_digest:
        raise ValueError(f"Digest differs from the source pin for {path}")
    return source.decode("utf-8")


def between(source, begin, end):
    start = source.index(begin)
    return source[start:source.index(end, start + len(begin))]


def replace_once(source, old, new):
    if source.count(old) != 1:
        raise ValueError(f"Unexpected layout in the frozen source at {old!r}")
    return source.replace(old, new)


def shared_source(repo):
    r461 = pinned_source(repo, R461)
    r465 = pinned_source(repo, R465)
    imports = between(r461, '#[cfg(feature = "cuda")]\nuse ', "const SMALL:")
    constants = between(r461, "const OVERRELAX:", "struct Cell {")
    geometry = between(r461, "fn stack_coordinates(", "fn install_stage(")
    geometry = replace_once(
        geometry,
        "fn local_links(torus: &Torus, targets: &[[usize; 4]]) -> Result<Vec<OutputLink>, String> {",
        "fn local_links(\n"
        "    torus: &Torus,\n"
        "    targets: &[[usize; 4]],\n"
        "    extra_links: impl IntoIterator<Item = usize>,\n"
        ") -> Result<Vec<OutputLink>, String> {",
    )
    geometry = replace_once(
        geometry,
        "    let mut link_union = BTreeSet::new();",
        "    let mut link_union: BTreeSet<_> = extra_links.into_iter().collect();",
    )
    writer = between(r461, "fn write_frame(", "fn run()")
    writer = replace_once(writer, "    update: usize,\n", "    header: std::fmt::Arguments<'_>,\n")
    writer = replace_once(
        writer,
        '    writeln!(output, "FRAME {id} {update}")?;',
        '    writeln!(output, "{header}")?;',
    )
    normalizer = between(r465, "fn log_q(", "fn logistic(")
    return (
        "//! Native R470 full-sheet sampler with pinned R461 and R465 routines.\n"
        + imports + constants + geometry + writer + normalizer
    )


def cargo_manifest(repo):
    crate_path = json.dumps(str(repo / CRATE), ensure_ascii=False)
    return f"""[package]
name = "r470-wilson-sheet"
version = "0.1.0"
edition = "2021"

[features]
cuda = ["lattice-gauge/cuda"]

[dependencies]
lattice-gauge = {{ path = {crate_path} }}

[profile.release]
overflow-checks = true

[workspace]
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build_dir", type=Path)
    args = parser.parse_args()
    try:
        repo = Path(git(Path.cwd(), "rev-parse", "--show-toplevel").decode().strip())
        crate_tree = git(repo, "rev-parse", f"HEAD:{CRATE}").decode().strip()
        crate_status = git(repo, "status", "--porcelain", "--untracked-files=all", "--", CRATE)
        if crate_tree != CRATE_TREE or crate_status:
            raise ValueError("the working lattice-gauge crate differs from its clean pinned tree")
        prefix = shared_source(repo)
        fragment = Path(__file__).with_name("wilson_sheet.rs").read_text(encoding="utf-8")
        source_dir = args.build_dir / "src"
        source_dir.mkdir(parents=True, exist_ok=True)
        (source_dir / "main.rs").write_text(prefix + fragment, encoding="utf-8")
        (args.build_dir / "Cargo.toml").write_text(cargo_manifest(repo), encoding="utf-8")
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"prepare_sampler.py: {error}\n")


if __name__ == "__main__":
    main()
