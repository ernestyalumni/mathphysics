# exact-transfer: prompt-driven development status

Read `../../PDD.md` and the Monoclaw playbooks it names first.

Four units are in this crate's prompt graph (`architecture.json`, `.pddrc`): `exact`, `ladder`, `column` and `z2_slab`. The program `examples/ym_r66.rs` and the tests under `tests/` are outside the graph; the tests are independent oracles.

**How they were produced.** Ernest asked on 2026-11-30 for Rust in place of Python and for a shared library of repeated routines. `pdd intent plan` was run on his words; it changes no files and calls no model. `pdd intent apply` was not run, because it starts a provider-backed workflow and the packet that this work belonged to (YM-R66) excluded hosted calls. The three units were written by hand as a port of a standard-library Python checker that had already produced the registered outputs, and the prompts were written with the code, not before it. No regeneration from the prompts has been attempted; do not claim one.

**Rules for changing this crate.** Edit the prompt, then the code, then the independent test. Dependencies are the three `num` crates already pinned by `Rust/qft-symbolics`; add no other without Ernest's approval.

**The unit `z2_slab` (December 11, 2026).** Added for the reviews YM-R116r and YM-R126r, which share it: the exact transfer matrix of the Z2 gauge theory on slabs, moved out of the YM-R116r replay so that both programs use one routine. As for the first three units, the prompt was written with the code, not before it, and no regeneration is claimed. Its independent oracle, `tests/z2_slab.rs`, compares the traces with direct sums over all link configurations on small tori. No intent was applied for it; the addition is a refactoring of review code under the existing Rust-first, shared-library request of 2026-11-30.
