# YM-R112r. Independent review of transverse growth and the tube area law

**Result requested.** Decide which conclusions of YM-R112 at `884a0b6` follow for periodic SU(2) Wilson boxes. Record the verdict, defects by severity, and a repair for each. The scope is the conditional implication from the purity seed.

1. Derive the transverse-growth inequality before reading its proof. Check the spectral domain of the own-time monotonicity, permutation of the distinguished direction, and both inductions.
2. Inspect the declarations in `Doubling.lean`, `Rectangle.lean`, and `ShortSide.lean`. Trace the transverse parameters through the electric-flux, vortex, energy, and Wilson-loop proofs of YM-R107b.
3. Audit constants, all dyadic scale restrictions, the meaning of the flux coefficient, the cube specialization, and the proposed infinite-volume interpretation. Investigate whether the same estimates give a smaller loss.
4. Replay the Rust evidence and test a different exactly solvable lattice theory with a positive transfer in every direction. Separate integer comparisons from displayed decimal approximations.

**Acceptance record.** See `notes/YM-R112r-codex-review.md` and `ledger/evidence/YM-R112r/README.md` relative to the plan directory. Use one low-priority CPU and existing offline tools. Kernel builds, simulation of the Wilson theory, and a proof of the seed lie outside the packet.
