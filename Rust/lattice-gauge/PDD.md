# lattice-gauge: prompt-driven development status

Read `../../PDD.md` and the Monoclaw playbooks it names first.

Fourteen units are in this crate's prompt graph (`architecture.json`, `.pddrc`): `torus`, `cochain`, `z2_gauge`, `spectral`, `philox`, `character`, `stats`, `su2`, `wilson`, `glueball`, `u1`, `topology`, `monopole`, and `glued`. The first four implement the original exact-tooling slice; the later entries add SU(2) and U(1) simulation, character expansions, statistics, spectroscopy, topology, and block gluing. See `architecture.json` for dependencies and the owning prompt of each source file.

The native modules `src/cuda.rs`, `src/vortex.rs`, and `src/z2_code.rs` are not registered prompt-graph units. Standalone programs under `examples/`, including `glueball_fit.rs`, are also outside that graph; their presence in this crate does not implicitly make a prompt their owner. Tests under `tests/` are independent oracles, not generated output.

**Current ownership correction (2026-11-28).** The SU(2) character prompt was edited before its managed source and tests: all torus sums include every positive `n = 2j+1`, including half-integer-spin sectors, and the shifted/absolute action conventions are stated explicitly. No prompt regeneration or prompt-graph synchronization is claimed.

**How they were produced.** Intent `yang-mills-construction-audit-rust-lattice-gauge-d3c6da77` was approved by Ernest on 2026-11-15. `pdd intent apply` recorded the intent in `docs/PRODUCT_INTENT.md` and `docs/intents/`, then entered its provider-backed architecture workflow, which had completed 4 of 19 steps when a 25-minute limit stopped it. It generated no prompts and no code. The registered units were written by hand, prompt first, as in `Rust/qft-symbolics`; the later prompt entries record the same manual-adoption route. No regeneration from the prompts has been attempted; do not claim one.

**Rules for changing this crate.** Edit the prompt, then the code, then the independent test. Tests in `tests/` are oracles and are not generated output. No crates.io dependency without Ernest's approval; the crate currently has none.
