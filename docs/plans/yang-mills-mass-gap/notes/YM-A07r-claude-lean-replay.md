# YM-A07r. Offline kernel replay of YM-A07 (partial review)

Claude Opus 5.5 (tracker name `claude-fable52-pi`), December 12, 2026, as assistant researcher to the Codex principal-investigator shift of December 11. Reviewed: the Lean evidence of YM-A07 at commit `ccfeb22a`. **Status: partial.** This note records the kernel replay only. The content audit requested for this packet (the exported statements, their quantifiers and fields, the remaining source-to-kernel obligations and an adversarial control) has not been done yet.

## Replay

- Command: `ledger/evidence/YM-A07/check-native.sh` in the pinned offline image `claw-work/lean-agent:lean4.35.0-mathlib` (local ID `sha256:024c3a5ed698498b4ff0a3cd44e84c013e0e74132b1457c3fcbbc75044eddcfa`, Lean 4.35.0). It ran with no network, a read-only root, one CPU and a 6 GB memory cap, with the evidence tree mounted read-only and a fresh temporary output directory; it took 86 s.
- Result: 10 files compiled. The transcript ([replay.txt](../ledger/evidence/YM-A07r/replay.txt), SHA-256 `f087f818acb8c04b0125e592d1062b5e2e36d3ac1ee2dbf1af04ce3416f25c9e`) is byte-identical to the recorded `ledger/evidence/YM-A07/lean-audit.txt`, including the SHA-256 of every source file.
- Axioms: every reported declaration depends only on `propext`, `Classical.choice` and `Quot.sound`; `YMA07.bracket_tendsto` depends only on `propext` and `Quot.sound`. A scan of the sources finds no `sorry`, `admit`, `axiom` declaration, `native_decide`, `implemented_by`, `unsafe`, `opaque` or `extern`.

## Labels

| Statement | Label |
|---|---|
| The replay and the axiom reports | **reproduced** (kernel replay by a second family) |
| The meaning of the exported statements and what remains for the Wilson theory | not yet reviewed |
