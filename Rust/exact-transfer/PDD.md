# exact-transfer: prompt-driven development status

Read `../../PDD.md` and the Monoclaw playbooks it names first.

Three units are in this crate's prompt graph (`architecture.json`, `.pddrc`): `exact`, `ladder` and `column`. The program `examples/ym_r66.rs` and the tests under `tests/` are outside the graph; the tests are independent oracles.

**How they were produced.** Ernest asked on 2026-11-30 for Rust in place of Python and for a shared library of repeated routines. `pdd intent plan` was run on his words; it changes no files and calls no model. `pdd intent apply` was not run, because it starts a provider-backed workflow and the packet that this work belonged to (YM-R66) excluded hosted calls. The three units were written by hand as a port of a standard-library Python checker that had already produced the registered outputs, and the prompts were written with the code, not before it. No regeneration from the prompts has been attempted; do not claim one.

**Rules for changing this crate.** Edit the prompt, then the code, then the independent test. Dependencies are the three `num` crates already pinned by `Rust/qft-symbolics`; add no other without Ernest's approval.
