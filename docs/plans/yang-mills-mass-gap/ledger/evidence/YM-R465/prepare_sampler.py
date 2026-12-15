"""Assemble the standalone R465 sampler from a pinned R461 source and the local fragment."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess


R461_COMMIT = "797460545bc7183e032864e1271af6cd49e88baf"
R461_PATH = "docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R461/wilson_bridge.rs"
R461_SHA256 = "4d7d70d94bda3daf976fb117d21fb84e059b8269616c59d677f7f048e1fa0a72"
CRATE = "Rust/lattice-gauge"
CRATE_TREE = "8090d9a921c3697420cc8a3e924ccf0a1916b8f3"


def git(repo, *args):
    return subprocess.check_output(["git", "-C", str(repo), *args])


def replace_once(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"Unexpected layout in the frozen R461 source at {old!r}")
    return text.replace(old, new)


def r461_geometry(repo):
    driver = git(repo, "show", f"{R461_COMMIT}:{R461_PATH}")
    if hashlib.sha256(driver).hexdigest() != R461_SHA256:
        raise ValueError("R461 sampler digest differs from its pin")
    prefix, _ = driver.decode("utf-8").split("fn run() -> Result<(), Box<dyn Error>> {", 1)
    prefix = replace_once(
        prefix,
        "//! Native fixed-stage Wilson bridge acquisition for the registered YM-R461 pilot.\n"
        "//! CLI: r461-wilson-bridge CELL REPLICA gpu|cpu\n",
        "//! Native R465 Wilson mixture with source-pinned R461 cell and link geometry.\n",
    )
    prefix = replace_once(prefix, "const SEED_BASE: u64 = 9_461_000_000;\n", "")
    before_adapter, adapter_and_geometry = prefix.split(
        "// This update and download adapter is the R453 sampler at ba1d72b7.\n", 1
    )
    _, geometry = adapter_and_geometry.split("fn stack_coordinates(", 1)
    prefix = before_adapter + "fn stack_coordinates(" + geometry
    prefix = replace_once(prefix, "    update: usize,\n", "    header: std::fmt::Arguments<'_>,\n")
    return replace_once(
        prefix,
        '    writeln!(output, "FRAME {id} {update}")?;',
        '    writeln!(output, "{header}")?;',
    )


def cargo_manifest(repo):
    crate_path = json.dumps(str(repo / CRATE), ensure_ascii=False)
    return f"""[package]
name = "r465-wilson-mixture"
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
        prefix = r461_geometry(repo)
        fragment = Path(__file__).with_name("wilson_mixture.rs").read_text(encoding="utf-8")
        source_dir = args.build_dir / "src"
        source_dir.mkdir(parents=True, exist_ok=True)
        (source_dir / "main.rs").write_text(prefix + fragment, encoding="utf-8")
        (args.build_dir / "Cargo.toml").write_text(cargo_manifest(repo), encoding="utf-8")
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"prepare_sampler.py: {error}\n")


if __name__ == "__main__":
    main()
