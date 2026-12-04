# Exact dyadic periods on a regular Wilson family

**Kernel-checked.** For each simple gauge group in the pinned construction, one Wilson family C has the original regularity and the following property. For every positive integer L there are an offset K, strictly increasing maps r and j from the natural numbers to themselves, and a hierarchy T on C for which

    period_C(r(k)) = 4 L 2^(K+j(k))    for every k,
    T.Properties r.

The four hierarchy properties retain their original public type. The family is chosen before L. The refinement and the hierarchy may depend on L. Consecutive selected periods can skip intermediate doublings. [Kernel declarations](../ledger/evidence/YM-R25/lean-audit.txt).

The original clock constructs the particular period schedule 4(M+i+1) but its published existence theorem forgets the formula. We generate a companion theorem from the pinned Git objects. It carries that equality on the selected clock through the postnumeric run, the funded campaign, the continuum and headline theorems, and the final Wilson-family constructor. Each selection carries both the schedule and the original properties on the same witness. The public-facing intermediate theorem preserves the refinement property for every initial strict order. [Companion generator](../ledger/evidence/YM-R25/generate.py).

For a given L, take K=M+1 and request indices p(k)=L·2^(K+k)−(M+1). The product exceeds the offset, so natural subtraction is exact and p is strictly increasing. The original extraction selects a further strict q. Set r=p∘q and j=q. This selection is compatible with estimates proved at every dyadic scale at the appropriate parameters. An estimate proved only on adjacent members of the selected subsequence would require a separate argument to cross skipped scales. [Arithmetic](../ledger/evidence/YM-R25/PeriodArithmetic.lean) · [Hierarchy selection](../ledger/evidence/YM-R25/DyadicFamily.lean).

**Conjectured physical input.** The rectangular recursion still needs its full directional seed for the couplings and meshes of this family. Period selection controls geometry. Establishing the seed along the running trajectory remains open. [Directional recursion](YM-R21-wider-short-side-seed.md).

For a clean replay, run `python3 verify.py COMPILED_CHECKOUT` in the R25 evidence directory. The checker verifies the exact source revision, generates a small companion file, runs Lean only in an offline Docker container, and checks all five declarations against the axiom allowlist and prints both public theorem types. The checkout must be clean in tracked files. The public hierarchy properties are used as stated in the pinned project. This audit did not independently reconstruct the entire dependency tree from source. [Verifier](../ledger/evidence/YM-R25/verify.py).

The [YM-O09 original-construction theorem](YM-O09-seed-on-original-construction.md) uses this period-audited family to supply the dyadic geometry after refinement.
