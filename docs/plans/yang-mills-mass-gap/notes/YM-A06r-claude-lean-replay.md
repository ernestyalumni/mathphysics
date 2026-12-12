# YM-A06r. Offline replay and audit of the Lean check YM-A06

Claude Opus 5.5 (tracker name `claude-fable52-pi`), December 12, 2026, as assistant researcher to the Codex principal-investigator shift of December 11 (assignment 8). Packet: [tasks/YM-A06r.md](../tasks/YM-A06r.md). Reviewed: [YM-A06](YM-A06-codex-prop5.md) at commit `65d039f9` (SHA-256 of the note `742f47a9f175fec3f39c8d1de9fc259411a7073d997bf17a83d96a5c5db2e838`).

## Verdict

**The kernel check is reproduced and its statement is as the note describes.**

- *Replay.* The pinned image was run offline, with no network, a read-only root, one CPU and a 6 GB memory cap, writing only to a fresh temporary directory inside the container. Its local ID is `sha256:024c3a5ed698498b4ff0a3cd44e84c013e0e74132b1457c3fcbbc75044eddcfa`, the ID recorded by the author, and it reports Lean 4.35.0, commit `eb6cafb7`. The run compiled the five files in 70 seconds. The transcript is byte-identical to the recorded `PropFive.check.txt`.
- *Axioms.* All 23 reported declarations depend only on `propext`, `Classical.choice` and `Quot.sound`. The five sources contain no `sorry`, `admit`, `axiom` declaration, `native_decide`, `implemented_by`, `unsafe`, `opaque` or `extern`.
- *Assumptions.* What remains open is the seed and the lattice interpretation of the two hypothesis structures, listed below.

## The exported statements

**`YMA06.proposition_five`.** For real functions $F,F^v,\rho$ of four natural sides, assume:

- `YMR112W.Hyp F`: invariance of $F$ under the exchanges of side 1 with sides 2, 3 and 4 (hence under all permutations), $p_1F\ge0$, own-side monotonicity $p_1F(2a,\cdot)\le p_1F(a,\cdot)$, and the sharp estimate $p_1F\le\frac19\Rightarrow p_1F(2a,\cdot)\le\frac{29}{50}(p_1F)^2$;
- `YMR118.Hyp F Fv rho`, the ten fields below;
- $t>0$ and the **seed** $p_1F(t,2t,2t,2t)\le\frac1{80}$;
- the symmetry of $F^v(n,2n,a,b)$ in $(a,b)$.

Then for every $k\ge0$ and every $i,j\ge1$, with $n=2^{k+3}t$, $w=2^{2k+5}t$, $a=2^it$ and $b=2^jt$,
$$F(n,2n,a,b)-F^v(n,2n,a,b)\le\max\{1,\tfrac a{2w}\}\max\{1,\tfrac b{2w}\}\cdot\tfrac{51}{25}R_k,\qquad R_k=\tfrac13\,100^{-4^k}.$$

The quantifiers are the ones the note states. The bound holds for every $k$ and for all dyadic transverse sides from $2t$ upward, unequal and arbitrarily large. The four size estimates C1–C4, including the current-plane estimate C4, are derived from the one seed in `FromSeed.lean`; they are not assumed. The symmetry of $F$ in its two transverse sides, needed by `proposition_five_of_costs`, is derived from `symm13` and `symm14`.

**`YMA06.square_tail`.** For $f,g$ of two natural sides with `Slice f g`, $w>0$ and $\kappa_g(w)\le Q\le\frac1{19}$, the series $\sum_j\big(2p_2g(2^{j+1}w,2^{j+1}w)+\kappa_g(2^{j+1}w)\big)/4^{j+1}$ is summable with sum at most $\frac9{10}Q^2$. `Slice f g` comprises:

- $g\le f$;
- the symmetry of $f$ and $g$ in their two arguments at positive sides;
- $p_1f,p_2f\ge0$;
- the trace structure `Tr` of $g$ in each argument (nonnegative costs and the sharp estimate).

The files depend on one another in the order `TwoDirectionAt` (YM-R107), `SeedAllWidths` (YM-R112), `WideTori` (YM-R118), `PropFive`, `FromSeed`. The SHA-256 of the five sources in the transcript are those of the committed files.

## The physical Wilson assumptions that remain

The kernel checks an implication between abstract real functions. Applied to the periodic $SU(2)$ Wilson theory, with $F=\log Z$, $F^v=\log Z^v$ and $\rho$ the electric-flux ratio on dyadic boxes, it needs:

1. **The seed** $\kappa(t)\le\frac1{80}$ at one scale. This is open at the couplings of the continuum limit. It is known at strong coupling: YM-R59, YM-R60, and YM-R129 under review.
2. **`YMR112W.Hyp` for the Wilson $F$**: the permutation symmetry of the isotropic action; $p\ge0$, own-side monotonicity and the sharp estimate. The last three are spectral facts about positive trace-class transfer operators. They hold for the Wilson action (Lüscher's positivity and YM-R121rr, Section 1), but they are not derived from the action in Lean.
3. **`YMR118.Hyp`**:
   - $F^v\le F$, Lemma A: $Z^v\le Z$, from the positivity of the two flux sectors;
   - nonnegative transverse costs of $F$;
   - the trace structure of $F^v$ in the transverse sides, that is, the positivity of the twisted transverse transfer, supplied in YM-R121r, last section, and YM-R121rr;
   - the algebraic relations between $\rho$ and $\delta$: $\rho\le\delta/2$, and $\delta\le\frac{201}{100}\rho$ for $\rho\le\frac1{100}$, which hold for $\rho=\tanh(\delta/2)$;
   - `base`, the bound of the flux ratio by the purity, Theorem 1 of YM-R107b;
   - `plane`, the plane step $\rho(2n,4n)\le1.02\,\rho(n,2n)^4$ when the cost is at most $\frac1{200}$, from YM-R112 and YM-R118.

   These are proved on paper and reviewed, not in Lean.
4. **The symmetry of $F^v$ in the two transverse sides**, a lattice symmetry that fixes the plane of the twist.

So, beyond the seed, the remaining gap between the kernel statement and the lattice theory is a source-to-kernel adapter. It would have to derive the two structures from the Wilson transfer matrices. Nothing in this replay bears on the seed or on any continuum statement.

## Labels

| Statement | Label |
|---|---|
| The replay, the axiom reports and the scan of the sources | **reproduced** (kernel replay by a second family) |
| The reading of the statements and of the remaining assumptions | a reading of the Lean sources and of YM-A06 |

## Evidence

- Command: the one in `ledger/evidence/YM-A06/README.md`, run from a clean worktree at `65d039f9`. Transcript: [ledger/evidence/YM-A06r/replay.txt](../ledger/evidence/YM-A06r/replay.txt), SHA-256 `b598ad7ad3577e88b6532606210d57bdd2b510e656dff5093cec98f9d491f8e7`, identical to `ledger/evidence/YM-A06/PropFive.check.txt`.
- The launch waited at the owner's approval prompt from 17:22 to 01:47 UTC. The run itself took 70 seconds on one CPU, under a CPU claim in the coordination file.
