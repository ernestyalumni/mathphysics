# YM-R04 — Digest of N3 §8, Proposition 10.2 and §§12–15: the uniform physical gap, the removal of subsequences, and uniqueness under the seed

- Author: Claude Fable 5.2 subagent (sessions `claude-fable52-digest` and, for the revision, `claude-fable52-response`)
- Date: December 5, 2026; revised December 6, 2026 after the cross-family review [YM-R04-R06-codex-review.md](YM-R04-R06-codex-review.md), part A. Section 6 lists what was changed for each finding.
- Source: N3 = "The canonical massive continuum limit of the two-dimensional O(3) model", OpenAI, October 4, 2026. Repository `openai/math` at pin `3344da59991ed94f9ba711217b29c1d760badfa6`, folder `preprints/The-canonical-massive-continuum-limit-of-the-two-dimensional-O3-model-October-4-2026/` (LaTeX under `build/`; `massive-continuum-o3.pdf`, 122 pages, used for page and equation numbers). The folder is identical at the pin `4eaee87` listed in [README.md](../README.md): `git diff --stat 4eaee87 HEAD` restricted to it is empty.
- Program inputs read for the comparison: [01-WHAT-OPENAI-PROVED.md](../01-WHAT-OPENAI-PROVED.md), [03-MASS-GAP-STRATEGY.md](../03-MASS-GAP-STRATEGY.md) §§1–4, and the notes [YM-O10](YM-O10-november-submission.md), [YM-O09](YM-O09-seed-on-original-construction.md), [YM-R05](YM-R05-unit-scale-class.md), [YM-R08](YM-R08-infrared-interface.md), [YM-R21](YM-R21-wider-short-side-seed.md), [YM-R24](YM-R24-same-period-vacuum.md), [YM-R25](YM-R25-dyadic-wilson-family.md). For the first version no Lean file was opened. For the revision the Lean files listed in §3.0 were opened and their statements read: files of this program under `ledger/evidence/` and files of OpenAI's November source `LEAN2` at pin `c1bb5a5566b2bad9d593980d470439f815895317` (short names as in [SOURCES.md](../SOURCES.md)). Nothing was built.
- Status: reviewed once by Codex (verdict: changes requested); this is the revised text, not yet reviewed again.

## 1. Result

1. **Gap.** The gap input of N3 is a finite list of finite-volume inequalities at one physical scale M₀: Δ_{β_N}(n,w) = 4 log Z(n,w) − log Z(2n,2w) ≤ 2⁻¹⁰ on the boxes (n,w) = (u₁,u₂)M₀L^N, for every aspect (u₁,u₂) of a finite list and every cutoff N ≥ K₀ (Prop. 8.1). With positivity of the transfer operator in both directions, the square aspect gives a transfer gap (log 2)/M₀ in physical units at every dyadic circumference and every cutoff; the torus-to-plane comparison with error C‖F‖∞e^(−c2ᵏ), uniform in N, needs in addition two auxiliary aspects for every aspect compared (Prop. 8.3, Thm. 8.4, Cor. 8.5). Section 11 passes the decay to the continuum Hamiltonian on all of Ω^⊥.
2. **Check.** The algebra of Lemma 8.2 and Proposition 8.3, including the step Δ(2n,2w) ≤ 44Δ(n,w)², was recomputed here and agrees with the source.
3. **Subsequences.** N3 removes them at four places, by four different estimates: the volume at fixed cutoff (mixing, Prop. 2.1(i)); the cutoff at fixed volume (fixed-layer matching (6.8), in Prop. 10.2); the volume after the cutoff, and diagonal limits ((8.11) applied to observables of modulus one, (10.8)); the bare coupling (§§12–15). The reference-box tests enter only the last two, and they enter as lattice estimates, before reconstruction: convergence of the hierarchy across cutoffs, volumes and offsets does not use the continuum spectral gap.
4. **Meaning of the two phrases.** "Canonical" in Theorem 1.1 means normalized by the susceptibility and the second-moment correlation length of the periodic infinite-volume state of the one nearest-neighbor action; it is not universality across lattice actions. "Without selecting subsequences" means convergence as β → ∞ through all real values, to one hierarchy.
5. **Offsets.** The limit depends a priori on a bounded offset s of the bare coupling. Two readings of one cutoff give G_{s−γ} = G_s with ℓ(s−γ) = ℓ(s)/L, and (after rotation invariance) G_{s+d} = G_s with ℓ(s+d) = ℓ(s)/5. No power of 5 is a power of L = 2^r, so the periods γ and d are incommensurable and G_s is constant (Prop. 15.1, Lemma 15.2). The estimate behind this is the summable sensitivity of Lemma 12.2, through Prop. 12.5.
6. **The five non-claims.** N3 settles the analogs of the first (gap), the second (for the periodic state), the third (clustering of the limit itself) and the fifth (with a rate in the volume, none stated in the cutoff), and of the fourth within one lattice action. It does not address other actions.
7. **Yang–Mills under the seed (corrected after review).** For each continuum limit to which the premise applies, the program's proof chain already yields more than the band statement of YM-O10: a scalar-centered contraction on the mixed table (`source_gap_from_rectangles`), hence a heat-fixed space reduced to the vacuum line (`cutoff_unique_heat`) and a phase space with one point (`spectrum_subsingleton`). The bounds on the mixed rectangles needed for a four-axis doubling are in the chain as well. What the program's uniqueness target still lacks is a comparison between volumes: of the fixed-volume limits of separately tuned volumes, whose bare coupling and insertions both depend on the volume, with summable or all-pairs control. Section 3.12 gives the corrected list. Independence of the bare-coupling trajectory, which N3 proves in §§12–15, is a stronger goal than the program's and is listed separately.
8. **A gap is not uniqueness.** Gaps in the vacuum sectors alone do not give one phase, and one phase in each selected limit does not identify the limits along different volume sequences. In N3, convergence of the hierarchy does not use the continuum gap, while uniqueness of the vacuum uses the same scalar-centered clustering estimate that gives the gap.

## 2. Labels

| # | Label | Basis |
|---|---|---|
| 1 | **source-claims** | N3 §8 and §11, statements and proofs read (§3.3, §3.5). Not checked beyond item 2. |
| 2 | **reproduced** | Hand computation written out in §3.3.3; the inequalities of the source hold with the stated constants. |
| 3 | **source-claims** | N3 Prop. 2.1, Prop. 6.3, Cor. 9.2, Prop. 10.2, §§12–15; the attribution of each removal to an estimate is my reading of the proofs cited in §3.10. |
| 4 | **source-claims** | N3 §1.1 and Theorem 1.1, quoted in §3.2. |
| 5 | **source-claims** | N3 Prop. 12.5, Prop. 14.4, Prop. 14.6, Prop. 15.1, Lemma 15.2; the argument of Lemma 15.2 was followed line by line (§3.9). |
| 6 | **source-claims** | N3 side: the results named in §3.11. Yang–Mills side: the non-claims as recorded in 01-WHAT-OPENAI-PROVED.md §2. |
| 7 | mixed, by sentence | The three named declarations, and `wide_box_short_recurrence` with `native_costs` for the mixed boxes: **kernel-checked** according to `ledger/evidence/YM-O10/lean-audit.txt` (also the audit files of YM-R48 and YM-R56); I read their statements (§3.12) and did not rerun them. The mixed-box bounds themselves are local steps of a kernel-checked proof, not declarations. That they compose to a one-point phase space for the record of each selected limit: **conjectured** by the standard of README.md, since no declaration states it and nothing was compiled; the hypotheses were matched by reading, by the reviewer and by me. The statement of what is missing: **conjectured**, analysis on paper. |
| 8 | **source-claims** | YM-O10 note, limit 6; YM-R08 note, last paragraph; N3 `sections/os.tex` 121–135, 206–207 and `sections/continuum.tex` 317–343, as read in §3.4 and §3.5. |

## 3. Evidence

### 3.0 Conventions and commands

- `N3:` abbreviates `openai/math@3344da59991ed94f9ba711217b29c1d760badfa6:preprints/The-canonical-massive-continuum-limit-of-the-two-dimensional-O3-model-October-4-2026/build/`. A citation `N3:sections/trace.tex:33–52` names lines of that file at that pin.
- Every fenced `latex` block is copied from the named file and line range by a script (`awk 'NR>=a && NR<=b'`), not retyped. Prose outside the fences is mine; inline formulas in prose are paraphrase.
- Equation, statement and page numbers are the printed ones of `massive-continuum-o3.pdf`, read from `pdftotext -layout`. The source sets `\numberwithin{equation}{section}` and one counter per section for all theorem-like environments (`N3:main.tex:12–20`). Sections, by file name: 1 introduction, 2 preliminary, 3 setup, 4 free, 5 rg, 6 shooting, 7 comparison, 8 trace, 9 sources, 10 continuum, 11 os, 12 trajectories, 13 volume, 14 fields, 15 uniqueness (`N3:main.tex:61–77`).
- The symbol R in the source (`\Rref`) refers to OpenAI's O(4) paper, reference [28] of N3 (N2 of this program). I did not open N2.
- Page ranges agree with the packet: §8 pp. 69–74, Prop. 10.2 pp. 84–86, §12 pp. 95–102, §13 pp. 102–108, §14 pp. 108–117, §15 pp. 117–120; Theorems 1.1 and 1.2 pp. 6–7.
- Added in the revision. A citation such as `R56/BoxRules.lean:209–237` names lines of the file `ledger/evidence/YM-R56/BoxRules.lean` of this repository, and likewise for `O09/`, `O10/`, `R25/`, `R26/`, `R30/`, `R44/`, `R48/`, `R54/`. `LEAN2:` abbreviates `yang-mills-group/OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317:`. Files opened for the revision, with the Read tool: `R56/BoxRules.lean`, `R56/WilsonRecursion.lean`, `R56/WilsonDyadic.lean`, `R56/WilsonSeedBand.lean`, `R54/GraphTrace.lean`, `R48/RectangleBand.lean`, `R48/SelectedRows.lean`, `R48/Rows.lean`, `R44/Simultaneous.lean`, `R30/SmearedBand.lean`, `R30/SmearedWords.lean` (lines 100–271), `R26/ChamberGap.lean`, `R26/BoundaryGap.lean`, `R25/PeriodArithmetic.lean`, `O09/FinalBand.lean`, `O10/ExistenceBand.lean`, `O10/ExistencePeriods.lean` (lines 20–111), `O10/SeedForms.lean`, `O10/GapForm.lean` (lines 90–177), `O10/PublicBand.lean`; `LEAN2:lean/YM/Phase/Mixture.lean`, `LEAN2:lean/YangMills/WilsonProof/Hierarchy.lean`, `LEAN2:lean/YangMills/WilsonLattice.lean`, `LEAN2:lean/YangMills/Existence.lean`, `LEAN2:lean/YangMills/CorrelationHierarchy.lean` (lines 1–52), `LEAN2:lean/YM/RG/History.lean` (lines 185–242). I read statements and, where a claim of the review concerned a proof, the proof term; I did not unfold every definition these statements use (the ones not unfolded are named where they matter), and nothing was compiled. The audit files `ledger/evidence/YM-O10/lean-audit.txt`, `YM-R48/lean-audit.txt` and `YM-R56/lean-audit.txt` list the declarations cited as kernel-checked, each on `propext`, `Classical.choice`, `Quot.sound`.

Commands (run from the parent of the source repositories; outputs kept outside this repository):

    git -C repos/openai/math rev-parse HEAD
    git -C repos/openai/math diff --stat 4eaee87 HEAD -- "preprints/The-canonical-massive-continuum-limit-of-the-two-dimensional-O3-model-October-4-2026"
    pdftotext -layout "<N3 folder>/massive-continuum-o3.pdf" n3.txt
    awk 'BEGIN{p=1} { n=gsub(/\f/,""); if (n>0) p+=n; if ($0 ~ /^ *(Theorem|Proposition|Lemma|Corollary) [0-9]+\.[0-9]+/) print "p" p ": " $0 }' n3.txt
    awk 'BEGIN{p=1} { n=gsub(/\f/,""); if (n>0) p+=n; if ($0 ~ /\(([0-9]+)\.[0-9]+\) *$/) print "p" p ": " $0 }' n3.txt
    grep -n -E 'label\{' build/sections/*.tex

The first command printed the pin. The second printed nothing. The third and fourth gave the statement numbers and pages of §3.1; the fifth and sixth gave the equation numbers, matched to the source labels by order within each section (the counts agree in §§2, 8, 10, 12, 13, 14, 15). After assembly, a second `awk` pass compared every fenced block of this note with the source lines named in its header: 32 blocks, 653 lines, no mismatch.

### 3.1 Label concordance

| Printed | Source label | Page | Content |
|---|---|---|---|
| (1.1) | `eq:lattice-model` | 4 | nearest-neighbor Gibbs measure |
| (1.2), (1.3) | `eq:canonical-lattice-scales`, `eq:canonical-field` | 5 | C_β, χ_β, ξ_β; the canonical field Ψ_β |
| Thm 1.1 | `thm:canonical` | 6 | canonical continuum limit |
| Thm 1.2, (1.4) | `thm:main`, `eq:main-prescription` | 6–7 | construction at a prescribed block scale |
| Cor 1.3 | `cor:canonical-physics` | 7 | physical properties of the canonical limit |
| Prop 2.1, (2.1)–(2.3) | `prop:preliminary`, `eq:orig-1`, `eq:prelim-mixing`, `eq:prelim-doubling` | 9 | preliminary mixing and rectangular doubling |
| Prop 6.2, (6.5) | `prop:shooting`, `eq:orig-12` | 57 | shooting trajectory, β_N asymptotics |
| Prop 6.3, (6.8), (6.9) | `prop:endpoint-matching`, `eq:orig-14`, `eq:orig-15` | 59 | endpoint matching |
| Prop 7.1, (7.2) | `prop:integrated-comparison`, `eq:orig-16` | 61 | integrated covering comparison |
| (8.1) | `eq:trace-doubling-definition` | 69 | Δ_β(n,w) |
| Prop 8.1, (8.2), (8.3) | `prop:trace-small-box`, `eq:orig-24`, `eq:trace-scale-choice` | 69 | reference-box test |
| (8.4), (8.5) | `eq:trace-kernel`, `eq:trace-one-direction` | 70 | transfer kernel; p, q |
| Lemma 8.2, (8.6) | `lem:trace-concentration`, `eq:trace-squaring` | 71 | concentration of the trace |
| (8.7) | `eq:trace-rectangle-identities` | 71 | rectangle identities |
| Prop 8.3, (8.8), (8.9) | `prop:trace-doubling`, `eq:orig-25`, `eq:trace-width-gap` | 71 | rectangular doubling criterion |
| (8.10) | `eq:trace-torus-cylinder` | 72 | torus against cylinder |
| Thm 8.4, (8.11), (8.12) | `thm:trace-uniform`, `eq:trace-uniform-volume`, `eq:orig-26` | 72 | volume comparison, slab decorrelation |
| Cor 8.5, (8.13) | `cor:trace-physical-gap`, `eq:trace-physical-scale` | 74 | uniform physical gap |
| Cor 9.2 | `cor:source-endpoints` | 80 | sources at a fixed bottom layer |
| Prop 9.3 | `prop:source-products` | 81 | the ratio of the inclined and ordinary field normalizations is bounded |
| Prop 10.1, (10.3) | `prop:moment-majorants`, `eq:unit-box-majorant` | 82 | moment majorants |
| Prop 10.2, (10.6)–(10.8) | `prop:continuum-limit`, `eq:regular-cell-source-multiplier`, `eq:inclined-cell-source-multiplier`, `eq:characteristic-volume-comparison` | 84–86 | continuum limit, exchange of limits |
| Prop 10.3, (10.9) | `prop:euclidean-regularity`, `eq:orig-35` | 87 | Euclidean regularity |
| Lemma 11.1, (11.1) | `lem:reflection-positivity`, `eq:continuum-reflection-positivity` | 89 | reflection positivity of the limit |
| Prop 11.2, (11.2) | `prop:slab-clustering`, `eq:polynomial-slab-clustering` | 89 | polynomial slab clustering |
| Prop 11.3 | `prop:os-reconstruction` | 90 | reconstruction, unique vacuum |
| Prop 11.4, (11.5), (11.6) | `prop:continuum-gap`, `eq:orig-36`, `eq:os-vector-decay` | 91–93 | gap above the vacuum |
| (12.1), (12.2) | `eq:offset-family-discrepancy`, `eq:offset-discrepancy-caps` | 96 | discrepancy u_j over bulk and periods |
| Prop 12.1, (12.4)–(12.7) | `prop:rg-input`, `eq:offset-flow`, `eq:offset-increment-convergence`, `eq:offset-weak-comparison`, `eq:offset-contraction-width` | 96–97 | canonical increments, comparison |
| Lemma 12.2, (12.8)–(12.10) | `lem:sensitivity`, `eq:offset-sensitivity`, `eq:offset-raw-discrepancy`, `eq:offset-affine-extraction` | 98 | summable sensitivity |
| (12.11)–(12.13) | `eq:offset-transients`, `eq:offset-profile`, `eq:offset-range` | 98–99 | A_P, d; ϑ_j; R, R′, I |
| Prop 12.3, (12.14)–(12.16) | `prop:admission`, `eq:offset-admission`, `eq:offset-error-recursion`, `eq:offset-error-sum` | 99 | uniform admission |
| Lemma 12.4, (12.17) | `lem:retuning`, `eq:offset-terminal-range` | 100 | retuning |
| Prop 12.5, (12.18)–(12.22) | `prop:matching`, `eq:offset-matching-hypothesis`, `eq:offset-fixed-layer-matching`, `eq:offset-boundary-at-infinity`, `eq:offset-W-boundary`, `eq:offset-limsup-recursions` | 100–101 | fixed-layer matching |
| Lemma 13.1, (13.1) | `lem:finite-beta`, `eq:offset-edge-positive` | 102 | finite-coupling positivity |
| Lemma 13.2, (13.2) | `lem:band-endpoints`, `eq:offset-terminal-alignment` | 103 | endpoint laws in the terminal band |
| Prop 13.3, (13.3), (13.4) | `prop:endpoint-comparison`, `eq:offset-endpoint-comparison`, `eq:offset-endpoint-logZ` | 103 | endpoint comparison at a common terminal value |
| (13.5) | `eq:offset-aspect-inventory` | 104 | aspect lists 𝒜, 𝒰 |
| Lemma 13.4, (13.6), (13.7) | `lem:offset-box-test`, `eq:offset-box-test`, `eq:offset-box-exponents` | 105 | reference-box test uniform in the offset |
| Prop 13.5, (13.8), (13.9) | `prop:uniform-volume`, `eq:offset-uniform-volume`, `eq:offset-slab-decay` | 106 | volume comparison and slab decay, uniform in the offset |
| Lemma 13.6, (13.10) | `lem:inclined-periods`, `eq:offset-inclined-periods` | 107 | inclined periods |
| (14.1) | `eq:field-offset-matching` | 108 | matching condition |
| Prop 14.1, (14.3), (14.4) | `prop:source-input`, `eq:offset-source-substitution`, `eq:offset-source-comparison` | 109 | source transport |
| Lemma 14.2, (14.5), (14.6) | `lem:source-comparison`, `eq:offset-field-factor`, `eq:offset-product-ratio` | 109–110 | field factors B_{P,N,s} |
| (14.8)–(14.10) | `eq:offset-embeddings`, `eq:offset-fields`, `eq:offset-moment-measures` | 110–111 | embeddings and fields |
| Lemma 14.3, (14.11), (14.12) | `lem:moment-bound`, `eq:offset-unit-box-bound`, `eq:offset-local-source-bound` | 111 | uniform moment bounds |
| Prop 14.4, (14.13)–(14.16) | `prop:offset-limits`, `eq:inclined-offset-limit`, `eq:offset-cell-multiplier`, `eq:offset-characteristic-comparison`, `eq:offset-schwartz-bound` | 112–114 | limits at fixed offsets |
| Lemma 14.5, (14.17)–(14.19) | `lem:two-point-tails`, `eq:relative-factorization`, `eq:offset-two-point-decay`, `eq:relative-unit-tail` | 114 | two-point tails |
| (14.20) | `eq:offset-mass-length` | 115 | m(s), ℓ(s) |
| Prop 14.6, (14.21)–(14.25) | `prop:normalization`, `eq:offset-cutoff-normalization`, `eq:canonical-hierarchy-normalization`, `eq:offset-separated-cell-lower`, `eq:cutoff-mass-length-identity`, `eq:canonical-cutoff-identity` | 115–117 | canonical normalization at a fixed offset |
| Lemma 14.7 | `lem:shooting-normalization` | 117 | normalization of the shooting hierarchy |
| Prop 15.1, (15.1), (15.2) | `prop:two-scales`, `eq:uni-depth`, `eq:uni-incline` | 118 | depth and inclination relations |
| Lemma 15.2, (15.3), (15.4) | `lem:dense-periods`, `eq:uni-extension`, `eq:uni-global-periods` | 119 | two scale relations force constancy |
| (15.5) | `eq:uni-shooting-identification` | 120 | canonical form of the shooting hierarchy |

### 3.2 The two theorems (§1, pp. 4–8)

The model (1.1) is the nearest-neighbor O(3) model on a periodic square lattice, with normalized area measure on S², no field and no topological term (`N3:sections/introduction.tex:6–21`). The canonical scales and field, (1.2) and (1.3):

`N3:sections/introduction.tex` lines 40–53:

```latex
The lattice itself supplies two normalization constants.  Put
\begin{equation}\label{eq:canonical-lattice-scales}
 C_\beta(x)=\E_{\mu_\beta}[q_0^1q_x^1],\qquad
 \chi_\beta=\sum_{x\in\Z^2}C_\beta(x),\qquad
 \xi_\beta^2=\frac{1}{4\chi_\beta}
                 \sum_{x\in\Z^2}|x|^2 C_\beta(x).
\end{equation}
Here $\chi_\beta$ is the susceptibility of one spin component, and
$\xi_\beta$ is the positive second-moment correlation length.  For a
vector test $f\in C_c^\infty(\R^2;\R^3)$ define
\begin{equation}\label{eq:canonical-field}
 \Psi_\beta(f)=\frac{1}{\xi_\beta\sqrt{\chi_\beta}}
           \sum_{x\in\Z^2} f(x/\xi_\beta)\cdot q_x.
\end{equation}
```

Theorem 1.1 (p. 6):

`N3:sections/introduction.tex` lines 61–81:

```latex
\begin{theorem}[Canonical continuum limit]\label{thm:canonical}
For the nearest-neighbor probability \eqref{eq:lattice-model}, the
periodic thermodynamic limit $\mu_\beta$ exists for all sufficiently
large $\beta$.  Both sums in \eqref{eq:canonical-lattice-scales} are
finite, $\chi_\beta,\xi_\beta>0$, and $\xi_\beta\to\infty$ as
$\beta\to\infty$.  The following limits hold through all real values
of $\beta$ tending to infinity.
\begin{enumerate}[label=\textup{(\roman*)}]
\item For every finite list of vector tests in
$C_c^\infty(\R^2;\R^3)$, the fields \eqref{eq:canonical-field} converge
jointly in law and in all joint moments to one common limiting hierarchy.
\item For every order and every choice of spin components, the associated
Schwinger distributions converge in the strong topology of
$\mathcal S'((\R^2)^n)$, that is, uniformly on bounded sets of Schwartz
tests.
\item The limiting hierarchy has susceptibility and second-moment length
equal to one.  It is the hierarchy constructed in Theorem~\ref{thm:main},
after the unique positive constant length and field rescalings imposing
these two normalizations.
\end{enumerate}
\end{theorem}
```

The paper's own delimitation of the statement, directly after it:

`N3:sections/introduction.tex` lines 83–87:

```latex
The assertion concerns the one lattice action and periodic thermodynamic
state specified above.  The normalization removes the freedom to choose
constant physical length and field units.  It does not introduce a
comparison with other lattice actions, external fields, or topological
terms.
```

Theorem 1.2 (pp. 6–7):

`N3:sections/introduction.tex` lines 95–131:

```latex
\begin{theorem}\label{thm:main}
There are a dyadic integer $L>1$, a constant $H>0$, bare couplings
$\beta_N\to\infty$, and field normalizations $B_N>0$, such that
\begin{equation}\label{eq:main-prescription}
 a_N=L^{-N},\qquad
 \beta_N=H+\frac{\log L}{2\pi}N+O(\log(N+1)),
\end{equation}
and the following assertions hold for the model
\eqref{eq:lattice-model}.
\begin{enumerate}[label=\textup{(\roman*)}]
\item Every finite list of the variables
$\phi_N(f)=\phi_{a_N,B_N}(f)$, under $\mu_{\beta_N}$, converges jointly
in law and in all moments. The component Schwinger distributions converge
in $\mathcal S'((\R^2)^n)$ at every order. The same limits are obtained
with suitable periodic physical tori tending to the plane as $N\to\infty$.
\item The limiting Schwinger distributions are Euclidean invariant,
internally $O(3)$ invariant, reflection positive, symmetric and clustering.
For every component distribution and $F\in\mathcal S((\R^2)^n)$,
\[
 |S_n(F)|\le C^n n!\sup_{x\in(\R^2)^n}
       (1+|x|^2)^{2n}|F(x)|,
\]
with a constant $C$ independent of $n$. They reconstruct a local, unitary,
relativistic theory in $1+1$ dimensions.
\item The reconstructed theory has a unique vacuum $\Omega$, a nonzero
vacuum complement, and a Hamiltonian $H_{\mathrm{phys}}$ satisfying
\[
 H_{\mathrm{phys}}\big|_{\Omega^\perp}\ge m\Id
 \quad\text{for some }m>0.
\]
\item A connected four-point distribution is nonzero on smooth tests
with strictly separated time supports. In particular, the limiting
field correlations do not satisfy Wick factorization.
\end{enumerate}
The trajectory is selected by fixing its terminal kinetic coupling to
$H$ at a fixed physical block length.
\end{theorem}
```

Corollary 1.3 (p. 7, `N3:sections/introduction.tex:141–150`) states for the canonical hierarchy the properties (ii)–(iv) of Theorem 1.2. The phrase "without selecting subsequences" is in the abstract (`N3:main.tex:48–58`); Theorem 1.1 says "through all real values of β tending to infinity". The architecture, as §1.3 states it (`N3:sections/introduction.tex:177–262`): a preliminary mixing length X(β) = C exp((4π−η)β) with a strict saving η > 0; contraction of the irrelevant terms arbitrarily close to L⁻² per step; an integrated comparison of large-gradient regions that loses only a volume factor; these three "transfer a finite-box criterion for exponential decay from one reference cutoff to every finer cutoff at one fixed physical box", after which the transfer-operator criterion gives a common physical decay rate; sources carried through the exact transformation give the fields; and a summable sensitivity estimate makes the normalization intrinsic.

### 3.3 §8 — Trace estimates uniform in the cutoff (pp. 69–74)

#### 3.3.1 Setting and definitions

The doubling defect (8.1):

`N3:sections/trace.tex` lines 13–24:

```latex
Write $Z_\beta(n,w)$ for the nearest-neighbour partition function on the
torus with time period $n$ and spatial period $w$, using normalized area
measure at every spin.  All geometric periods below, including the
auxiliary half-periods, are at least four.  Define
\begin{equation}
 \Delta_\beta(n,w)
   =4\log Z_\beta(n,w)-\log Z_\beta(2n,2w).
 \label{eq:trace-doubling-definition}
\end{equation}
The coefficients cancel every contribution to $\log Z$ proportional to
the area.  In particular, the bulk scalars extracted by the exact
renormalization do not contribute to $\Delta_\beta$.
```

The transfer operator K_w acts on L²((S²)^w) with the kernel (8.4), `N3:sections/trace.tex:113–125`. Its properties are stated at `N3:sections/trace.tex:127–147`: the kernel is continuous, symmetric and strictly positive; it is positive semidefinite because e^{β s·s′} = Σ_j (β^j/j!)⟨s^{⊗j},(s′)^{⊗j}⟩ is a sum of positive semidefinite kernels; it is trace class; strict positivity of the kernel gives a simple largest eigenvalue λ₁(w) with a strictly positive eigenfunction Ω_w; and Z_β(n,w) = Tr K_w^n = Σ_i λ_i(w)^n. The one-direction defects (8.5) and the excited trace:

`N3:sections/trace.tex` lines 149–161:

```latex
Define the two one-direction defects
\begin{align}
 p(n,w)&=2\log Z_\beta(n,w)-\log Z_\beta(2n,w),\notag\\
 q(n,w)&=2\log Z_\beta(n,w)-\log Z_\beta(n,2w).
 \label{eq:trace-one-direction}
\end{align}
Both are nonnegative, using transfer positivity in the respective
coordinate directions.  The excited trace relative to the largest
eigenvalue is
\[
 s_n(w)=\sum_{i\ge2}
       \left(\frac{\lambda_i(w)}{\lambda_1(w)}\right)^n.
\]
```

#### 3.3.2 Statements

Proposition 8.1 (p. 69):

`N3:sections/trace.tex` lines 33–52:

```latex
\begin{proposition}[A uniform reference-box test]
\label{prop:trace-small-box}
Let $\mathcal U\subset(\mathbb Q_{>0})^2$ be finite.  Assume the
preliminary estimate of Section~\ref{sec:preliminary}, the shooting
asymptotics \eqref{eq:orig-12}, the endpoint discrepancy estimate
\eqref{eq:orig-15}, and the integrated comparison
\eqref{eq:orig-16}.  With the contraction slack $\upsilon>0$ chosen
sufficiently small, there exist an integer $K_0$ and a positive integer
$M_0$, independent of $N$, such that, for every $N\ge K_0$ and every
$(u_1,u_2)\in\mathcal U$,
\begin{equation}
 \Delta_{\beta_N}(n,w)\le 2^{-10},
 \qquad (n,w)=(u_1,u_2)M_0L^N.
 \label{eq:orig-24}
\end{equation}
The number $M_0$ may be required to exceed any prescribed fixed constant
and to be divisible by any prescribed fixed integer.  In particular,
all periods and tile counts needed in
Section~\ref{sec:comparison} may be taken to be even integers.
\end{proposition}
```

Lemma 8.2 (p. 71):

`N3:sections/trace.tex` lines 163–175:

```latex
\begin{lemma}[Concentration of the transfer trace]
\label{lem:trace-concentration}
For every integer $n\ge4$,
$s_n(w)\le e^{p(n,w)}-1$.  If $p(n,w)\le1/4$, then
\begin{equation}
 \left(\frac{\lambda_2(w)}{\lambda_1(w)}\right)^n
       \le2p(n,w),\qquad
 p(2n,w)\le4p(n,w)^2.
 \label{eq:trace-squaring}
\end{equation}
The corresponding conclusions hold for $q$ with the coordinate
directions interchanged.
\end{lemma}
```

The rectangle identities (8.7) (p. 71):

`N3:sections/trace.tex` lines 198–205:

```latex
\begin{align}
 \Delta_\beta(n,w)
   &=2p(n,w)+q(2n,w)
     =2q(n,w)+p(n,2w),\notag\\
 p(n,2w)&=2p(n,w)-2q(n,w)+q(2n,w).
 \label{eq:trace-rectangle-identities}
\end{align}
In particular, $\Delta_\beta(n,w)\ge0$.
```

Proposition 8.3 (p. 71):

`N3:sections/trace.tex` lines 207–222:

```latex
\begin{proposition}[Rectangular doubling criterion]
\label{prop:trace-doubling}
Let $\beta\ge0$ and let $n,w\ge4$ be integers.  If
$\Delta_\beta(n,w)\le2^{-10}$, then, for every $k\ge0$,
\begin{equation}
 \Delta_\beta(2^kn,2^kw)\le64^{-1}2^{-2^k}.
 \label{eq:orig-25}
\end{equation}
For a square with $n=w$, the transfer operators at circumferences
$2^kn$ also satisfy
\begin{equation}
 \frac{\lambda_2(2^kn)}{\lambda_1(2^kn)}
       \le e^{-(\log2)/n}.
 \label{eq:trace-width-gap}
\end{equation}
\end{proposition}
```

The comparison of a torus with the infinite cylinder, (8.10) (p. 72):

`N3:sections/trace.tex` lines 282–297:

```latex
Let $P_w$ be the orthogonal projection onto $\Omega_w$.  Since
$T_w-P_w$ is positive semidefinite,
$\Tr(T_w^j-P_w)=s_j(w)$.  For $r\le n/2$, splitting off $P_w$ in
\[
 \mu_{\beta;n,w}(F)
    =\frac{\Tr(A_FT_w^{n-r})}{\Tr T_w^n}
\]
gives
\begin{equation}
 |\mu_{\beta;n,w}(F)-\omega_w(F)|
      \le2\norm{F}_\infty s_{n/2}(w),
 \label{eq:trace-torus-cylinder}
\end{equation}
whenever $n$ is even.  Here $\mu_{\beta;n,w}$ denotes the probability
law on the rectangular torus.  The same calculation applies after
interchanging space and time.
```

Theorem 8.4 (p. 72):

`N3:sections/trace.tex` lines 307–344:

```latex
\begin{theorem}[Uniform volume comparison and slab decorrelation]
\label{thm:trace-uniform}
Let $\mathcal A\subset(\mathbb Q_{>0})^2$ be a finite list containing
$(1,1)$ and $(1,25)$, and put
\[
 \mathcal U=\mathcal A
    \cup\{(u_1/2,u_2):(u_1,u_2)\in\mathcal A\}
    \cup\{(2u_1,u_2/2):(u_1,u_2)\in\mathcal A\}.
\]
Choose $K_0,M_0$ by Proposition~\ref{prop:trace-small-box} for
$\mathcal U$, with all displayed periods even and at least four.  Let
$\omega_{\beta_N}$ be the periodic infinite-plane state supplied by
Section~\ref{sec:preliminary}.  There are constants $C,c>0$, independent
of $N\ge K_0$ and $k\ge0$, with the following properties.

For $(u_1,u_2)\in\mathcal A$, set
$(n,w)=(u_1,u_2)2^kM_0L^N$.  If a bounded local observable $F$ can be
placed in a rectangle of time extent at most $n/2$ and spatial extent
at most $w/2$, then
\begin{equation}
 |\mu_{\beta_N;n,w}(F)-\omega_{\beta_N}(F)|
       \le C\norm{F}_\infty e^{-c2^k}.
 \label{eq:trace-uniform-volume}
\end{equation}
The same estimate holds for a torus obtained by closing time with any
integer spatial translation, provided the support has a lift of time
extent at most $n/2$ and spatial extent at most $w/2$.

For bounded local observables $F,G$ on the plane whose supporting time
slabs are separated by $d\ge0$ transfer edges,
\begin{equation}
 |\Cov_{\omega_{\beta_N}}(F,G)|
    \le\norm{F}_\infty\norm{G}_\infty
       e^{-c d/(M_0L^N)}.
 \label{eq:orig-26}
\end{equation}
The constant in this last estimate may be taken to be $c=\log2$.
\end{theorem}
```

Corollary 8.5 (p. 74):

`N3:sections/trace.tex` lines 421–437:

```latex
\begin{corollary}[A uniform physical gap]
\label{cor:trace-physical-gap}
For $N\ge K_0$, let $\mathcal T_N$ be the one-step transfer contraction
in the reflection-positive Hilbert space of $\omega_{\beta_N}$, and
let $\Omega_N$ be its vacuum vector.  Then
\[
 \spec\bigl(\mathcal T_N|_{\Omega_N^\perp}\bigr)
    \subset\left[0,e^{-(\log2)/(M_0L^N)}\right].
\]
At lattice spacing $a_N=L^{-N}$, the lower energy scale in physical
units is consequently
\begin{equation}
 \frac{1}{a_N}\frac{\log2}{M_0L^N}
       =\frac{\log2}{M_0}>0.
 \label{eq:trace-physical-scale}
\end{equation}
\end{corollary}
```

Quantifiers. In Proposition 8.1 the list 𝒰 is any finite set of positive rational aspect pairs; K₀ and M₀ depend on 𝒰 and on the earlier parameters, not on N; the test is asserted for every N ≥ K₀ on the box of physical size (u₁,u₂)M₀ (lattice size (u₁,u₂)M₀L^N at spacing a_N = L^(−N)), at the coupling β_N of the shooting trajectory of Proposition 6.2. In Proposition 8.3, β ≥ 0 is arbitrary and the same on every box; n, w ≥ 4 are integers; nothing else about the model enters. In Theorem 8.4 the constants C, c do not depend on N ≥ K₀ or k ≥ 0; F is any bounded local observable that fits in half the torus in each direction; ω_{β_N} is "the periodic infinite-plane state supplied by Section 2".

Which tests each conclusion uses (added in the revision; finding 3 of the review). The input is not one inequality on one box. Proposition 8.1 supplies one scale M₀ for a whole finite list of aspects, and the conclusions draw on different members of the list. The eigenvalue bound (8.9) at the dyadic circumferences, and with it the operator bound behind (8.12) on the cylinders, uses only the square aspect (1,1). The volume comparison (8.11) for an aspect (u₁,u₂) of 𝒜 uses the two auxiliary aspects (u₁/2,u₂) and (2u₁,u₂/2), one for each direction of doubling. The tilted tori, through the shifted closing, use the aspect (1,25) and its two auxiliaries. With 𝒜 = {(1,1),(1,25)} the list 𝒰 has six members. The rate Ce^{−c2ᵏ} in (8.11) is for bounded observables whose support fits in half of the torus in each direction; (10.8) is the same rate for characteristic-function observables.

#### 3.3.3 Mechanism

**(a) The reference boxes (Prop. 8.1, proof at `N3:sections/trace.tex:54–108`).** Two cutoffs are compared on the same physical boxes, one for each aspect of the list: a reference depth K and any finer depth N ≥ K.

- At depth K the box is taken larger than the preliminary mixing length. By (6.5), β_K = H + γK + O(log(2+K)) with γ = (log L)/(2π), so (2.1) gives X(β_K) ≤ C_H K^{C_H} L^{(2−η/(2π))K} lattice units. The box has sides (u₁,u₂)m_K L^K with log_L m_K = (1−χ)K + O(1), so its shorter side is of order L^{(2−χ)K}. With χ < η/(2π) the ratio of the side to X(β_K) grows exponentially in K, and the preliminary doubling estimate (2.3) gives max over 𝒰 of |Δ_{β_K}(u₁m_K L^K, u₂m_K L^K)| → 0.
- For N ≥ K both cutoffs are run by the exact renormalization to the same terminal rectangle with periods (u₁,u₂)m_K, of volume v = u₁u₂m_K². The exact transformation preserves the partition function up to a scalar per unit volume. By (6.9) and (7.2) the logarithms of the two scalar-stripped terminal partition functions differ by at most C_H v δ_K, δ_K = L^{−(2−υ)K}, when vδ_K is small. The same holds on the doubled rectangle of volume 4v. The scalars cancel in Δ (weights 4·v and 1·4v), so |Δ_{β_N}(u m_K L^N) − Δ_{β_K}(u m_K L^K)| ≤ C_H m_K² δ_K = C_H L^{(υ−2χ)K+O(1)} → 0, because υ/2 < χ.
- The window υ/2 < χ < min{1, η/(2π)} (`N3:sections/trace.tex:55–66`, with (8.3)) is nonempty only because η > 0 and υ can be taken small: the box must outgrow the mixing length (χ < η/(2π)) while the matching error over its volume still vanishes (χ > υ/2). One K₀ is then fixed and M₀ = m_{K₀}.

**(b) Concentration and squaring (Lemma 8.2).** Recomputed. Put t_i = λ_i^n/Σ_j λ_j^n. Then e^{−p(n,w)} = Z(2n,w)/Z(n,w)² = Σ_i t_i² ≤ t₁ Σ_i t_i = t₁ = 1/(1+s_n), so s_n ≤ e^p − 1. If p ≤ 1/4, then e^p − 1 ≤ p e^p ≤ 2p, hence (λ₂/λ₁)^n ≤ s_n ≤ 2p. Since s_{2n} ≤ s_n², p(2n,w) = 2 log(1+s_{2n}) − log(1+s_{4n}) ≤ 2s_{2n} ≤ 2s_n² ≤ 2p²e^{2p} ≤ 4p² (2e^{1/2} < 3.30). This is (8.6). The first assertion also shows that p < log 2 forces λ₂ < λ₁, since a repeated top eigenvalue gives s_n ≥ 1.

**(c) The second direction (identities (8.7), Prop. 8.3).** The paper's reason for a two-direction test: "Small excited weight at one circumference alone would leave open the appearance of low-energy states at larger circumferences. The second direction in Δ supplies the missing control." (`N3:sections/trace.tex:194–196`). The identities (8.7) follow by substituting (8.5) into (8.1); I checked each: 2p(n,w) + q(2n,w) = 4 log Z(n,w) − log Z(2n,2w) and likewise with the roles exchanged. With Δ = Δ_β(n,w) ≤ 2⁻¹⁰:

- q(2n,w) ≤ Δ and p(n,2w) ≤ Δ, from the two expressions and p, q ≥ 0;
- p(2n,2w) ≤ 4p(n,2w)² ≤ 4Δ² (squaring in time at circumference 2w);
- q(4n,w) = 2q(2n,w) − 2p(2n,w) + p(2n,2w) ≤ 2Δ + 4Δ² ≤ 3Δ (the exchanged identity at (2n,w));
- q(4n,2w) ≤ 4q(4n,w)² ≤ 36Δ² (squaring in space, allowed since 3·2⁻¹⁰ < 1/4);
- Δ_β(2n,2w) = 2p(2n,2w) + q(4n,2w) ≤ 8Δ² + 36Δ² = 44Δ² ≤ 64Δ² (`N3:sections/trace.tex:239–241`).

Iteration: 64Δ_k ≤ (64Δ₀)^{2ᵏ} ≤ 2^{−4·2ᵏ}, which gives (8.8). For a square, (λ₂/λ₁)^{n_k} ≤ 2p(n_k,n_k) ≤ Δ(n_k,n_k) ≤ 2^{−6−2ᵏ} at n_k = 2ᵏn, and the n_k-th root is at most 2^{−1/n}: this is (8.9). All of this agrees with the source. The constant 44 here and the constant in the program's recurrence κ(2n) ≤ 44κ(n)² (YM-R21) arise from different computations; the coincidence carries no information.

**(d) Insertions without a volume cost (`N3:sections/trace.tex:264–297`).** For F bounded and supported in a slab of r transfer steps, the kernel with F inserted satisfies |K_{w,F}(s,s′)| ≤ ‖F‖∞ K_w^r(s,s′) pointwise. With T_w = K_w/λ₁ and A_F = K_{w,F}/λ₁^r this gives ‖A_F‖ ≤ ‖F‖∞, independently of the number of spins F reads. The cylinder state is ω_w(F) = ⟨Ω_w, A_F Ω_w⟩. Since T_w − P_w is positive semidefinite with Tr(T_w^j − P_w) = s_j(w), and μ_{β;n,w}(F) = Tr(A_F T_w^{n−r})/Tr T_w^n, one gets (8.10). My check: the numerator is ω_w(F) + ρ with |ρ| ≤ ‖F‖∞ s_{n−r} ≤ ‖F‖∞ s_{n/2}, the denominator is 1 + s_n, and |(ω+ρ)/(1+s_n) − ω| ≤ ‖F‖∞(s_{n/2} + s_n) ≤ 2‖F‖∞ s_{n/2}.

**(e) Volume comparison (Thm. 8.4, proof at `N3:sections/trace.tex:346–365`).** Compare (n,w) with (2n,w): both torus expectations are within 2‖F‖∞ s_{n/2}(w) of the same cylinder expectation, and s_{n/2}(w) ≤ e^{p(n/2,w)} − 1 ≤ e^{Δ(n/2,w)} − 1 ≤ Ce^{−c2ᵏ} by (8.8) at the auxiliary aspect (u₁/2,u₂). Compare (2n,w) with (2n,2w) by the same argument with space and time exchanged; the excited trace has running length w/2 and transverse circumference 2n and is bounded through q(2n,w/2) ≤ Δ(2n,w/2), the auxiliary aspect (2u₁,u₂/2). Hence consecutive simultaneous doublings differ by C‖F‖∞e^{−c2ᵏ}, and the sum over all later doublings converges. The last step of the proof is the identification: "At fixed N, the limit is the periodic infinite-plane state from Section 2, giving (8.11)" (`N3:sections/trace.tex:363–365`). The doubling argument by itself gives a Cauchy sequence along the dyadic exhaustion of each aspect; that its limit is the same for every aspect and equals the limit over all periodic exhaustions is Proposition 2.1(i).

Shifted closings (`N3:sections/trace.tex:376–395`): the shift U_s commutes with T_w and fixes Ω_w, so the same splitting applies to Tr(T_w^n U_s) and Tr(A_F T_w^{n−r} U_s), with error 4‖F‖∞ s_{n/2}(w) uniformly in s. This is what covers the tilted tori of §8.5 (`N3:sections/trace.tex:465–488`): a square of physical side 5M tilted by O₊ has period vectors M(3,4), M(−4,3), which an integer change of basis of determinant one turns into circumference 25M, height M and shift 7M; hence the aspect (1,25) in 𝒜.

**(f) Slab decorrelation and the gap (`N3:sections/trace.tex:397–412`, 439–458).** With n₀ = M₀L^N, the square test and (8.9) give ‖T_w^d − P_w‖ ≤ e^{−(log 2)d/n₀} at every circumference w = 2ᵏn₀. For ordered slab insertions, Cov_{ω_w}(F,G) = ⟨Ω_w, A_{F̄}(T_w^d − P_w)A_G Ω_w⟩, so the insertion bound gives (8.12) on these cylinders with constant one and rate log 2; (8.10) with the half-period trace bound identifies the local limits of the cylinders with the square-torus limit, which passes the estimate to the plane. Corollary 8.5: reflection positivity (link and site) passes to the plane limit and makes the one-step transfer 𝒯_N a positive self-adjoint contraction; a centered bounded local observable gives a vector whose autocorrelation ⟨ψ, 𝒯_N^j ψ⟩ is a covariance of two reflected slabs, bounded by C_ψ e^{−(log 2)j/(M₀L^N)}; positivity of the spectral measure excludes mass on [r,1] for r above that rate; such vectors are dense in Ω_N^⊥. Division by a_N gives the energy (log 2)/M₀ of (8.13), independent of N. The paper stresses the order: "The constants and the physical volume threshold have been fixed before removing the cutoff" (`N3:sections/trace.tex:460–463`).

#### 3.3.4 What §8 uses from earlier sections

- Proposition 2.1(ii), the doubling bound (2.3), with the strict saving η > 0 in (2.1); Proposition 2.1(i), existence and uniqueness of the periodic plane state at each fixed coupling (used in the last step of (e) and to define ω_{β_N}). Statement:

`N3:sections/preliminary.tex` lines 21–51:

```latex
\begin{proposition}[Preliminary mixing and rectangular doubling]
\label{prop:preliminary}
There are constants $b_0,C,c,p>0$ and $\eta>0$ such that, with
\begin{equation}
 X(b)=C\exp\bigl((4\pi-\eta)b\bigr),\qquad b\ge b_0,
 \label{eq:orig-1}
\end{equation}
the following statements hold uniformly for all bond strengths
$0\le\beta_e\le b$, including zero.
\begin{enumerate}[label=\textup{(\roman*)}]
\item On every unpinned rectangular torus whose sides are at least
$CX(b)$, and on every finite free subgraph of the square lattice, local
Lipschitz observables $F,G$ supported on $A,A'$ at distance $d$ satisfy
\begin{equation}
 |\Cov(F,G)|\le
 C(1+b+|A|+|A'|+d)^p\mathcal L(F)\mathcal L(G)
 e^{-cd/X(b)}.
 \label{eq:prelim-mixing}
\end{equation}
In the homogeneous model the periodic infinite-plane limit exists and
is unique.
\item For each fixed aspect bound $\kappa\ge1$, the constants may be
chosen so that, for even $n,w$ with
$\kappa^{-1}\le n/w\le\kappa$ and $\min(n,w)\ge CX(b)$,
\begin{equation}
 0\le4\log Z_b(n,w)-\log Z_b(2n,2w)
 \le C(1+b+n+w)^p e^{-c\min(n,w)/X(b)}.
 \label{eq:prelim-doubling}
\end{equation}
\end{enumerate}
\end{proposition}
```

- The shooting asymptotics (6.5) (Prop. 6.2), the endpoint discrepancy (6.9) (Prop. 6.3), the integrated comparison (7.2) (Prop. 7.1). I read these three statements (`N3:sections/shooting.tex:160–180`, 269–293; `N3:sections/comparison.tex:62–81`). Of their proofs I read those of Propositions 6.2 and 6.3, which rest on Theorem 5.1 (not read), and not that of Proposition 7.1; none was checked.
- Nothing from §§3–5 directly.

#### 3.3.5 What is specific to the model or the dimension in §8

- Positive semidefiniteness of the transfer kernel: the tensor-power expansion of e^{β s·s′} on the sphere (`N3:sections/trace.tex:127–137`). The paper notes that Lemma 8.2 has "no dependence on the dimension of the spin sphere" (`N3:sections/trace.tex:190–191`).
- Simplicity of λ₁ and positivity of Ω_w: strict positivity of the kernel. In (b) above it is also a consequence of p < log 2.
- The pointwise bound |K_{w,F}| ≤ ‖F‖∞K_w^r: positivity of the Boltzmann weight in the configuration representation, where local observables act by multiplication.
- Two dimensions: there are two coordinate directions, the identities (8.7) relate their defects, and Δ carries the weights 4 and 1. In the four-dimensional program the analogous object has four directions (03-MASS-GAP-STRATEGY.md §4; YM-R21).
- Proposition 8.1 is specific in a stronger sense: it needs a mixing length whose growth, in units of the physical scale, is slower than the contraction of the matching error, that is, the window behind (8.3). The paper says of the saving η: "The strict inequality in the exponent below is, however, essential to the later comparison of effective densities" (`N3:sections/preliminary.tex:4–6`).

#### 3.3.6 GAPs in §8

1. GAP: the proof of Proposition 2.1 (pp. 9–21) was not read, apart from its last paragraph (`N3:sections/preliminary.tex:924–943`). The uniqueness of the periodic plane state enters §8 only through it.
2. GAP: the proofs of (6.9) and (7.2), and the statement that the extracted scalar is exactly proportional to the volume and independent of the period (`N3:sections/shooting.tex:346–350`), are accepted as stated.
3. GAP: the extension of (8.11) to bounded measurable observables (`N3:sections/trace.tex:367–374`) and the density of centered bounded local vectors in Ω_N^⊥ (`N3:sections/trace.tex:452–453`) are accepted at the level stated.

### 3.4 Proposition 10.2 — comparing tori, passing tests to the limit (pp. 84–86)

#### 3.4.1 Statement

The smeared field is φ_N(f) = B_N a_N² Σ_x f(x)·q_x, (10.1), with B_N = Π_j c_{j,N}^{−1} the product of the linear source coefficients of §9 (`N3:sections/sources.tex:512–517`). Proposition 10.2:

`N3:sections/continuum.tex` lines 185–204:

```latex
\begin{proposition}[Continuum limit]
\label{prop:continuum-limit}
On every fixed axis or tilted physical torus used in
Section~\ref{sec:trace}, all joint moments of the fields
$\phi_N(f)$ converge for continuous tests.  Their finite-dimensional
laws converge, and the limiting laws are determined by their moments.
The moment measures converge on arbitrary continuous compactly
supported tests in the insertion coordinates.

In the periodic plane state these assertions hold for compactly
supported tests.  The same plane limit is obtained by taking the
continuum limit on the axis tori and then their exhaustion, or by taking
any simultaneous sequence of cutoffs and axis tori for which both the
cutoff depth and the doubling index tend to infinity.

Finally, let $O_+$ be the rotation with cosine $3/5$ and sine $4/5$.
The plane limits obtained with regulator orientations $\Id$ and
$O_+^2$ have identical finite-dimensional laws when tested in the same
physical coordinates.
\end{proposition}
```

#### 3.4.2 Mechanism

**(a) Fixed torus, fixed coarse cells (`N3:sections/continuum.tex:206–233`).** A test that is constant on the descendants of the layer-j cells has an exact source representation at layer j, with multiplier L^{−2j}Π_{i≤j} c_{i,N}^{−1}, (10.6). Corollary 9.2 and the density comparison (6.8) give convergence of the normalized source integrals near the source origin as N → ∞: on a fixed torus the layer-j volume is fixed, absolute bounds control the numerator, a small-cap lower bound controls the source-free denominator, and the bulk scalar cancels. Cauchy's formula gives every joint moment of the cell tests. No subsequence in N is taken: (6.8) is a Cauchy statement between any two depths N ≥ K, with error C_H(1+K)^C ρ^{K−j} at layer j.

**(b) Continuous tests and laws (`N3:sections/continuum.tex:245–268`).** A continuous test is replaced by its values at the cell centers, at a cost bounded by its modulus of continuity at CL^{−j} times a constant independent of N; this uses nonnegativity of the component moment measures and the majorant (10.3) of Proposition 10.1. First N → ∞ at fixed j, then j → ∞. The factorial bounds give tightness and uniform integrability; every subsequential law has the moments just obtained and an exponential moment near zero, hence is determined by them. "Thus all subsequential laws coincide and the finite-dimensional laws converge."

**(c) Exchange of the cutoff and volume limits (`N3:sections/continuum.tex:317–343`).** This is the step in which the test passes to the limit:

`N3:sections/continuum.tex` lines 317–343:

```latex
\emph{Exchange of the cutoff and volume limits.}
For real $t_1,\ldots,t_r$ and compactly supported real tests
$f_1,\ldots,f_r$, set
\[
       F_N=\exp\!\left(i\sum_{\nu=1}^rt_\nu\phi_N(f_\nu)\right).
\]
It is a bounded local microscopic observable with $|F_N|=1$,
regardless of the size of $B_N$.  Once its support is contained in the
prescribed interior portion of an axis torus at doubling index $k$,
Section~\ref{sec:trace} gives
\begin{equation}
 \left|\E_{N,\mathrm{plane}}F_N
          -\E_{N,\mathrm{torus}(k)}F_N\right|
       \le C e^{-c2^k},
 \label{eq:characteristic-volume-comparison}
\end{equation}
uniformly in $N\ge K_0$.  The fixed-torus continuum limit has already
been proved.  The uniform moment bounds make the plane laws of this finite list tight.
For any subsequential plane limit, taking $N\to\infty$ in
Equation~\eqref{eq:characteristic-volume-comparison} bounds its
characteristic function within $Ce^{-c2^k}$ of the same fixed-torus
characteristic function.  Sending $k\to\infty$ identifies every
subsequential plane law.  This proves plane convergence and identifies
it with the successive torus and cutoff limit.  The same inequality
applied with $k=k(N)\to\infty$ gives every simultaneous axis exhaustion
claimed in the statement.  Uniform factorial moments give uniform
integrability, so moments converge along these limits as well.
```

The device is the choice of observable. The field normalization B_N is not known to be bounded in N (the paper records only |log B_N| = O_{L,H}(1 + N^{9/10}), `N3:sections/sources.tex:518–523`), and (8.11) costs ‖F‖∞, so it cannot be applied to the field itself. It is applied to F_N = exp(i Σ t_ν φ_N(f_ν)), which has modulus one whatever the size of B_N. The moment bounds are then used only for tightness and uniform integrability.

**(d) Two orientations (`N3:sections/continuum.tex:272–315`, 345–353).** On the fixed tilted torus of side 5M, one regulator in the standard axes with inclined first step O₊ and one in the axes O₊² with inclined first step O₋ have the same coarse frame. Their source multipliers (10.7) are identical by reflection covariance and bounded by Proposition 9.3; (6.8) and Corollary 9.2 after the first step give equal limits on this torus. The shifted-closing form of (8.11) gives (10.8) on the tilted tori, and the plane limits agree. Proposition 10.3 then obtains invariance under rotation by 2θ, cos θ = 3/5, an irrational multiple of π, hence full rotation invariance by continuity (`N3:sections/continuum.tex:417–429`).

#### 3.4.3 Uses, specificity, GAPs

- Uses: Corollary 9.2, Proposition 9.3, (6.8); Proposition 10.1; Theorem 8.4 including shifted closings; §8.5.
- Specific to the model: nonnegativity of all component moment measures (power-series expansion of e^{β q·q′} with β ≥ 0, `N3:sections/continuum.tex:77–89`), on which the majorants and the approximation of tests rest; exponential moments of smeared fields, which make the limit a family of laws.
- GAP: §9 was not read beyond Corollary 9.2 and Proposition 9.3 with their proofs (`N3:sections/sources.tex:478–595`); the exact source step, Proposition 9.1, was not read. GAP: the alignment of the layer-j grids across depths (`N3:sections/continuum.tex:235–243`) is accepted as stated.

### 3.5 §11 — how the decay reaches the continuum Hamiltonian (pp. 89–93, summary)

This section is outside the packet's list; it is summarized because the chain of §3.12 passes through it. Statements read: Lemma 11.1, Propositions 11.2–11.4 (`N3:sections/os.tex:27–39`, 65–79, 157–168, 220–230), with proofs.

- Proposition 11.2 gives |Cov(F, τ_s G)| ≤ C_{F,G}e^{−mR} for polynomials F, G in smeared fields whose slabs are separated by R, with one exponent m for all polynomials. Proof: truncate each smeared lattice field at height M, at an L² cost C e^{−cM} by the exponential moments from (10.3); apply (8.12) to the truncated, bounded observables, at a cost C(1+M)^{d_F+d_G}e^{−μR}; choose M = 1 + R²; conclude with m = μ/2 (`N3:sections/os.tex:98–135`). Here μ is the physical rate of (8.12), which by (8.13) is (log 2)/M₀ (the value is my reading; the paper writes only μ > 0).
- Proposition 11.3: Osterwalder–Schrader reconstruction under the linear growth condition, from (10.9), Lemma 11.1, Proposition 10.3 and Proposition 11.2. "Clustering gives uniqueness of the vacuum" (`N3:sections/os.tex:206–207`).
- Proposition 11.4: H_phys ≥ m on Ω^⊥, (11.5). For centered vectors v from time-ordered products, 0 ≤ ⟨v, e^{−sH}v⟩ ≤ C_v e^{−ms}, (11.6), and positivity of the spectral measure excludes [0,m′) for every m′ < m; such vectors are dense (the density argument removes equal-time surfaces using rotation invariance and positivity of the moment measures, `N3:sections/os.tex:233–306`).

The covariance in (8.12) and (11.2) subtracts the product of the expectations, a scalar. This is possible because the finite-volume ground state is unique (P_w has rank one). The gap and the uniqueness of the vacuum are therefore obtained together.

### 3.6 §12 — Trajectories with a bounded bare offset (pp. 95–102)

#### 3.6.1 Setting and definitions

- γ = (log L)/(2π), H_j = H + γj. A depth-N trajectory starts at b_N = β and runs through the layers N, N−1, …, 0; it is admitted at layer j when b_j ∈ [H_j/2, 2H_j] (`N3:sections/trajectories.tex:16–28`).
- Three types P ∈ {r,+,−}: r uses only ordinary blockings of side L; ± uses first the inclined blocking of side 5L with rotation O_±, then ordinary ones (`N3:sections/trajectories.tex:30–41`).
- For two representations, u_j is the normalized discrepancy of the retained densities (coefficients, regular errors divided by the cap δ_j = H_j^{−2.05}, covering activities divided by w_j = exp(−p_j^{1/4})), and λ_j = b_{2,j} − b_{1,j}. The coupling is a bulk quantity: "each precise coupling is defined by its bulk extraction and is shared by the corresponding compatible finite-period representations" (`N3:sections/trajectories.tex:72–74`). When finite periods are compared, u_j is the maximum of the bulk discrepancy and the discrepancies on the periods, (12.1), and "no norm on an isolated finite torus is used to bound a bulk extraction" (`N3:sections/trajectories.tex:90–92`).
- Order of choices (`N3:sections/trajectories.tex:103–118`): the slack υ; the representation parameters and L; the offset bounds R, R′; then H large. Constants C_L do not depend on H, the depth, the layer, the period or the precise couplings.

The transient constants, the reference sequence and the offset range, (12.11)–(12.13):

`N3:sections/trajectories.tex` lines 316–343:

```latex
The exponentially decaying canonical transients define the finite
constants
\begin{equation}
 A_P=\sum_{h=0}^{\infty}(\alpha_h^P+\gamma),\qquad
 A_{\rm abs}=\max_{P\in\{r,+,-\}}
                  \sum_{h=0}^{\infty}|\alpha_h^P+\gamma|,
 \qquad d=A_+-A_r=A_--A_r.
 \label{eq:offset-transients}
\end{equation}
These constants are fixed before $H$ is increased.  Recall the
reference sequence from Section~\ref{sec:shooting}:
\begin{equation}
 \vartheta_j=H_j-\frac{\kappa_\infty}{\gamma}\log(H_j/H),
 \qquad
 \vartheta_j-\vartheta_{j-1}
       =\gamma-\frac{\kappa_\infty}{H_j}+O_L(H_j^{-2}).
 \label{eq:offset-profile}
\end{equation}
The bare offset of a depth-$N$ trajectory is
$s=\beta-\vartheta_N$.  Choose once and for all
\begin{equation}
 R>4(|d|+\gamma+1),\qquad
 R'>R+2A_{\rm abs}+2,\qquad I=(-R,R).
 \label{eq:offset-range}
\end{equation}
We shall use $|s|\le R$ for the limiting comparisons and the larger
range $|s|\le R'$ for retuning.  Both bounds have now been chosen
independently of $H$.
```

#### 3.6.2 Statements

Proposition 12.1, first part (p. 96; the second part, (12.6)–(12.7), is at `N3:sections/trajectories.tex:143–164`):

`N3:sections/trajectories.tex` lines 120–141:

```latex
\begin{proposition}[Canonical increments and comparison estimates]
\label{prop:rg-input}
For every type $P\in\{r,+,-\}$, initialize the nearest-neighbor model
as in Section~\ref{sec:shooting}.  As long as the input couplings lie
in their admitted bands, the exact observations produce representations
with all renewed shape caps and the recursion
\begin{equation}
 b_{j-1}=b_j+\alpha^P_{N-j}
              +\frac{\kappa^P_{N-j}}{b_j}+\Delta_j,
 \qquad |\Delta_j|\le C_LH_j^{-1.05}.
 \label{eq:offset-flow}
\end{equation}
There are $C_L<\infty$, $0<\sigma_1<1$, and a number
$\kappa_\infty$ such that
\begin{equation}
 |\alpha_h^P+\gamma|+|\kappa_h^P-\kappa_\infty|
       \le C_L\sigma_1^h \qquad(h\ge0).
 \label{eq:offset-increment-convergence}
\end{equation}
These sequences are independent of the precise running couplings,
and remain fixed when $H$ is increased.  The two inclined types have
the same scalar sequences.
```

Lemma 12.2 (p. 98):

`N3:sections/trajectories.tex` lines 233–248:

```latex
\begin{lemma}[Sensitivity of the extracted kinetic error]
\label{lem:sensitivity}
For two admitted compatible representation families, including their
prescribed bulk lists, on a common ordinary step with common reference
scales, the discrepancies in
Proposition~\ref{prop:rg-input} satisfy
\begin{equation}
 |\Delta_{2,j}-\Delta_{1,j}|
 \le C_L H_j^{-1.01}(u_j+|\lambda_j|)
             +C_L\operatorname{poly}(H_j)\epsilon_h.
 \label{eq:offset-sensitivity}
\end{equation}
The constant is uniform over the bulk prescriptions and their
compatible admitted finite-period representations, once $H$ is
sufficiently large.
\end{lemma}
```

Proposition 12.3 (p. 99):

`N3:sections/trajectories.tex` lines 345–373:

```latex
\begin{proposition}[Uniform admission for bounded offsets]
\label{prop:admission}
For $H$ sufficiently large, every depth $N\ge1$, every type
$P\in\{r,+,-\}$, and every bare coupling
$\beta=\vartheta_N+s$ with $|s|\le R'$ give a strictly admitted
trajectory.  Uniformly over these choices,
\begin{equation}
 b_j=\vartheta_j+D_j,\qquad
 \max_{0\le j\le N}|D_j|\le C_{L,R'}.
 \label{eq:offset-admission}
\end{equation}
Moreover,
\begin{align}
 D_{j-1}-D_j&=\alpha^P_{N-j}+\gamma+E_{j,N},\nonumber\\
 |E_{j,N}|&\le C_L\left[
 H_j^{-1.05}
 +H_j^{-2}\bigl(\log(2+H_j/H)+|D_j|\bigr)
 +H_j^{-1}\sigma_1^{N-j}\right],
 \label{eq:offset-error-recursion}
\end{align}
and
\begin{equation}
 \sup_{N,P,\,|s|\le R'}\sum_{j=1}^{N}|E_{j,N}|
       =o_H(1).
 \label{eq:offset-error-sum}
\end{equation}
The constants in \eqref{eq:offset-admission} stay bounded as $H$
is increased, with all earlier parameters fixed.
\end{proposition}
```

Lemma 12.4 (p. 100):

`N3:sections/trajectories.tex` lines 422–429:

```latex
\begin{lemma}[Retuning at an arbitrary depth]
\label{lem:retuning}
After increasing $H$ once more, let an ordinary trajectory have any
depth $N\ge1$ and bare offset $|s|\le R$.  For every integer $K\ge1$
there is $s_K\in[-R',R']$ such that the ordinary trajectory of
depth $K$ with bare coupling $\vartheta_K+s_K$ has exactly the
same terminal coupling $b_0$.
\end{lemma}
```

Proposition 12.5 (p. 100):

`N3:sections/trajectories.tex` lines 465–487:

```latex
\begin{proposition}[Fixed-layer matching]
\label{prop:matching}
Fix $H$ sufficiently large as above.  For $i\in\{1,2\}$, let
$P_i\in\{r,+,-\}$ be fixed and let a sequence of depth-$N_{i,n}$
trajectories have bare couplings
$\vartheta_{N_{i,n}}+s_{i,n}$, where
$N_{i,n}\longrightarrow\infty$ and $|s_{i,n}|\le R'$.
Suppose
\begin{equation}
 (s_{2,n}+A_{P_2})-(s_{1,n}+A_{P_1})\longrightarrow0.
 \label{eq:offset-matching-hypothesis}
\end{equation}
Compare their bulk representations in common layer coordinates,
using the same ordinary observations on their common bottom steps.
Then, for every fixed integer $j\ge0$,
\begin{equation}
 u_{j,n}\longrightarrow0,\qquad
 \lambda_{j,n}\longrightarrow0.
 \label{eq:offset-fixed-layer-matching}
\end{equation}
The same statement holds on each fixed common compatible terminal
period and its corresponding bottom-layer periods.
\end{proposition}
```

#### 3.6.3 Mechanism

**(a) Canonical increments (Prop. 12.1, proof at `N3:sections/trajectories.tex:166–222`).** The canonical coefficients are assigned by a finite triangular operation that depends only on the incoming canonical coefficients and the free history. Started from zero, its orbit fixes the sequences α_h^P, κ_h^P independently of the precise coupling and of H; they converge exponentially to −γ and κ_∞ (Lemma 5.6, Proposition 4.3, Lemma 6.1). What is left of the exact integral is the noncanonical increment Δ_j, with |Δ_j| ≤ C_L H_j^{−1.05}. The comparison inequalities (12.6) are the step estimate (5.2) of Theorem 5.1, taken simultaneously in the bulk and on the periods.

**(b) Why a bound on the size of Δ_j is not enough, and the sensitivity estimate (Lemma 12.2).** In (12.6) the coupling difference feeds back with coefficient e_j = C_L(log H_j)^C/H_j, which "tends to zero but is not summable over layers" (`N3:sections/trajectories.tex:226–231`), since H_j grows linearly in j. Lemma 12.2 bounds the difference of the two increments instead of each increment: the raw-list comparison (12.9) and the affine extraction (12.10), which costs t_{j−1}^{−2} ≤ C_L H_j, give |Δ_{2,j} − Δ_{1,j}| ≤ C_L H_j^{−1.01}(u_j + |λ_j|) plus a history term. The coefficient a_j = C_L H_j^{−1.01} is summable, with Σ_j a_j ≤ C_L H^{−0.01}. The introduction describes the point: the estimate "is stronger than a bound on the size of the increment: it controls its change under perturbations of the trajectory" (`N3:sections/introduction.tex:242–244`).

**(c) Admission (Prop. 12.3).** A first-exit argument. With D_j = b_j − ϑ_j, subtracting (12.12) from (12.4) gives (12.15); the four error sums are bounded uniformly in the depth, and M_D = max|D_j| satisfies M_D ≤ R′ + A_abs + o_H(1) + C_L H^{−1}M_D, so for H large every output stays strictly inside its band.

**(d) Retuning (Lemma 12.4).** Summing (12.15) to layer zero gives |b₀ − H − s| ≤ A_abs + o_H(1), (12.17). The terminal coupling T_K(t) of the depth-K ordinary trajectory started at ϑ_K + t is continuous on [−R′,R′], and by (12.13) T_K(−R′) < b₀ < T_K(R′). The intermediate value theorem gives s_K. "No monotonicity or uniqueness of the shooting map is needed" (`N3:sections/trajectories.tex:454–455`).

**(e) Fixed-layer matching (Prop. 12.5, proof at `N3:sections/trajectories.tex:489–585`).** Put U_j = limsup_n u_{j,n} and W_j = limsup_n |λ_{j,n}|. The hypothesis (12.18) cancels the limiting offsets and transients, which gives the boundary condition W_j → 0 as j → ∞, (12.21). At each fixed layer the history forcing disappears in the limit, and (12.4), (12.6) and Lemma 12.2 give the recursions (12.22): U_{j−1} ≤ qU_j + e_jW_j and W_{j−1} ≤ W_j + a_j(U_j + W_j). Iterating the first upward and summing the second from the boundary condition gives U ≤ e_∗W/(1−q) and W ≤ (Σ_j a_j)(U + W) for the suprema. For H large, (Σ_j a_j)(1 + e_∗/(1−q)) < 1, so W = 0 and then U = 0. The same holds on each fixed compatible terminal period.

Consequence: at every fixed layer the effective density depends, in the limit of infinite depth, on the single real number lim (s + A_P). Section 14 opens with this: the comparison "leaves one real parameter, the limiting offset of the bare coupling" (`N3:sections/fields.tex:4–5`).

#### 3.6.4 Uses, specificity, GAPs

- Uses: Theorem 5.1 with (5.2); Proposition 4.3; Lemma 5.6; Lemma 6.1; the closure of §5.7; Proposition 6.2 for continuity of the exact map in the coupling.
- Specific to the model: the marginal coupling runs by −γ per step with a 1/b correction, so the layers carry weights H_j = H + γj that grow only linearly; all summability statements (H_j^{−1.05}, H_j^{−1.01}, H_j^{−2} log) are statements about this linear growth. The equality of the scalar sequences of the two inclined types is by reflection.
- GAP: Theorem 5.1 and §5.7 were not read; (12.9) is taken from the source's citation of [28, Equation (5.39)] with a coefficient "established there for S²". GAP: I did not verify the exponents 1.05 and 1.01 against §5.

### 3.7 §13 — Volume estimates uniform in the bare offset (pp. 102–108)

#### 3.7.1 Statements

Lemma 13.1 (`N3:sections/volume.tex:21–44`): for every sufficiently large fixed β the periodic plane law μ_β exists and is translation and O(3) invariant; every component moment is nonnegative; χ_β and ξ_β are finite and positive; C_β(0) = 1/3 and C_β(e) ≥ (β/9)e^{−7β}, (13.1). Lemma 13.2 (`N3:sections/volume.tex:93–114`): an endpoint law with terminal coupling b₀ anywhere in [H/2, 2H] is an admissible base for Proposition 7.1 and Corollary 7.5, uniformly.

Proposition 13.3 (p. 103):

`N3:sections/volume.tex` lines 146–177:

```latex
\begin{proposition}[Endpoint comparison at a common terminal value]
\label{prop:endpoint-comparison}
Fix $L,R,R'$ and choose $H$ sufficiently large as in
Proposition~\ref{prop:admission}.  Consider two admitted ordinary
trajectories of depths $N\ge K\ge1$, with offsets bounded by $R'$,
common reference scales and caps, and the same precise terminal
coupling $b_0$.  Align their last $K$ layers on common compatible
periods.  Write their scalar-stripped endpoint densities as
$e^{X_i}\Xi_i$.  On each common admitted terminal torus of volume
$v$, their common refined activity lists satisfy
\begin{align}
 \|X_1-X_2\|_\infty
    &\le C_Hv\epsilon_K,\notag\\
 \sup_x\sum_{\lambda:x\in P_\lambda}
 e^{As_\lambda}\|k_{1,\lambda}-k_{2,\lambda}\|_\infty
    &\le C_H\epsilon_K,
 \qquad \epsilon_K=L^{-(2-\upsilon)K}.
 \label{eq:offset-endpoint-comparison}
\end{align}
Here $P_\lambda$ and $s_\lambda$ are the complete support and load
of a covering label, and $A$ is the support exponent of the endpoint
class.  If the common torus is an axis torus satisfying
Lemma~\ref{lem:band-endpoints} and $C_Hv\epsilon_K$ is sufficiently
small, its scalar-stripped partition functions satisfy
\begin{equation}
 |\log\widehat Z_1-\log\widehat Z_2|
       \le C_Hv\epsilon_K.
 \label{eq:offset-endpoint-logZ}
\end{equation}
The constants are independent of $N,K$, the periods, and the common
terminal value.
\end{proposition}
```

Lemma 13.4 (p. 105), with the aspect lists 𝒜 = {(1,1),(1,25)} and 𝒰 of (13.5):

`N3:sections/volume.tex` lines 274–287:

```latex
\begin{lemma}[A reference-box test uniform in the offset]
\label{lem:offset-box-test}
The contraction slack $\upsilon>0$ and then the parameters may be
chosen so that there exist integers $K_0,M_0\ge1$ with
\begin{equation}
 0\le\Delta_\beta(u_1M_0L^N,u_2M_0L^N)\le2^{-10}
 \label{eq:offset-box-test}
\end{equation}
whenever $N\ge K_0$, $\beta=\vartheta_N+s$, $|s|\le R$, and
$(u_1,u_2)\in\mathcal U$.  The integer $M_0$ may be required to
exceed any fixed lower bound and to be divisible by any fixed
integer.  In particular all displayed half-periods and all tile
counts required in Section~\ref{sec:comparison} can be even.
\end{lemma}
```

Proposition 13.5 (p. 106):

`N3:sections/volume.tex` lines 360–389:

```latex
\begin{proposition}[Uniform volume comparison and slab decay]
\label{prop:uniform-volume}
Fix $K_0,M_0$ as in Lemma~\ref{lem:offset-box-test}.  There exist
$C,c>0$, independent of $N\ge K_0$, $|s|\le R$, and $k\ge0$,
such that the following hold for $\beta=\vartheta_N+s$.

Let $(u_1,u_2)\in\mathcal A$ and
$(n,w)=(u_1,u_2)2^kM_0L^N$.  If a bounded local observable $F$
has support contained in a rectangle of time extent at most $n/2$
and spatial extent at most $w/2$, then
\begin{equation}
 |\mu_{\beta;n,w}(F)-\mu_\beta(F)|
       \le C\|F\|_\infty e^{-c2^k}.
 \label{eq:offset-uniform-volume}
\end{equation}
The same bound holds when time is closed by any integer spatial
translation, provided the support has a lift satisfying these two
extent bounds.  The constant is uniform in the closing translation.

If two bounded local plane observables $F,G$ have supporting slabs
separated by $d\ge0$ transfer edges, in either microscopic axial
direction, then
\begin{equation}
 |\Cov_{\mu_\beta}(F,G)|
 \le \|F\|_\infty\|G\|_\infty
           e^{-(\log2)d/(M_0L^N)}.
 \label{eq:offset-slab-decay}
\end{equation}
For complex observables the covariance uses $\overline F G$.
\end{proposition}
```

Lemma 13.6 (`N3:sections/volume.tex:479–505`): the square physical torus of side M_k = 2ᵏM₀ has, for the type + run with spacing L^{−N}/5 and axes O₊^{−1}, the microscopic periods M_kL^N(3,4) and M_kL^N(−4,3), (13.10), equivalent to circumference 25M_kL^N, height M_kL^N and shift 7M_kL^N; a bounded observable with fixed compact physical support has torus and plane expectations within C‖F_N‖∞e^{−c2ᵏ} in all three embeddings.

#### 3.7.2 Mechanism

- Lemma 13.1: the mixing bound (2.2) gives |C_β(x)| ≤ C(1+β+|x|)^p exp(−c|x|/X(β)), so both sums converge; positivity of moments is the term-by-term power-series argument; the edge bound keeps one term of the expansion and deletes seven bonds (`N3:sections/volume.tex:46–83`).
- Proposition 13.3 is the two-boundary argument of Proposition 6.3. Equality of the terminal couplings is used only as λ₀ = 0. The proof remarks: "This calculation uses no specified value of b₀ beyond its band" (`N3:sections/volume.tex:219`). Both propositions compare two depths on common compatible periods; neither compares two volumes.
- Lemma 13.4 repeats Proposition 8.1 with one change. A depth-N run with offset |s| ≤ R is not on the shooting trajectory, so there is no reference run with the same endpoint. Lemma 12.4 supplies one: a depth-K run with offset in [−R′,R′] and exactly the same terminal coupling. Then (2.3) at depth K, on boxes of side L^{(2−z)K} against X(β̃_K) ≤ C_H(1+K)^C L^{(2−η/(2π))K}, and Proposition 13.3 with error C_H m_K²ε_K = L^{(υ−2z)K+O(1)}, give (13.6) uniformly over the family (`N3:sections/volume.tex:306–350`).
- Proposition 13.5 is the transfer argument of §8 word for word: "Only the finite list of tests in Lemma 13.4 is needed from renormalization for the next result" (`N3:sections/volume.tex:355–358`).

GAP: Lemma 13.2 depends on §7 (Lemmas 7.2, 7.4, Corollary 7.5), not read.

### 3.8 §14 — Continuum fields at a fixed bare-coupling offset (pp. 108–117)

#### 3.8.1 Definitions and statements

Embeddings (14.8): a_{r,N} = L^{−N}, U_r = Id; a_{±,N} = L^{−N}/5, U_± = O_±^{−1}. Fields (14.9): φ_{P,N,s}(f) = B a² Σ_x f(aUx)·q_x with B = B_{P,N,s} = Π_j c_{P,N,s,j}^{−1}, (14.5) (`N3:sections/fields.tex:151–155`, 231–251).

Proposition 14.1 (`N3:sections/fields.tex:70–97`): every admitted run carries the source exp(Σ z_x·q_x) exactly; a step of side l_j rescales the source by 1/(l_j² c_j) with |c_j − 1| ≤ C_L H_j^{−1/10}, and c_j is the same bulk coefficient on all compatible periods; comparison inequalities (14.4). Lemma 14.2 (`N3:sections/fields.tex:158–169`): under (14.1) the source discrepancy and c_{2,j} − c_{1,j} tend to zero at each fixed layer; C_H^{−1} ≤ B_{±,N,s}/B_{r,N,s} ≤ C_H. Lemma 14.3 (`N3:sections/fields.tex:256–273`): the moment measures are nonnegative and bounded by Cⁿn! on products of unit boxes, uniformly in N ≥ K₀, |s| ≤ R and P.

Proposition 14.4 (p. 112):

`N3:sections/fields.tex` lines 371–393:

```latex
\begin{proposition}[Limits and comparison at fixed offsets]
\label{prop:offset-limits}
Let $N\to\infty$ and $s\to s_*$ with $|s|\le R$, for a fixed type
$P$.  The fields \eqref{eq:offset-fields} converge jointly in law and
in all joint moments for every finite list of continuous compactly
supported vector tests in the plane.  The analogous assertions hold
for continuous periodic tests on each fixed common physical torus.
The limiting laws are determined by their moments.

Two such sequences satisfying \eqref{eq:field-offset-matching} have
the same limits in their specified embeddings.  At every order and
component choice, the plane measures
\eqref{eq:offset-moment-measures} converge on continuous compact tests
and in the strong topology of $\mathcal S'((\R^2)^n)$.

Denote the ordinary limiting hierarchy at offset $s\in I$ by $F_s$,
including its moment-determined joint laws.  For either inclined type,
the limit at offset $s$ is
\begin{equation}
 F_{s+d},\qquad s,s+d\in I,\qquad d=A_+-A_r=A_--A_r.
 \label{eq:inclined-offset-limit}
\end{equation}
\end{proposition}
```

Lemma 14.5 (p. 114):

`N3:sections/fields.tex` lines 543–563:

```latex
\begin{lemma}[Uniform two-point tails]
\label{lem:two-point-tails}
There are constants $C,c>0$, uniform over $N\ge K_0$, $|s|\le R$, and
the three types, such that for physical unit boxes with center
separation $T$,
\begin{equation}
 S_2^{\mathrm{cut}}(Q\times Q')\le Ce^{-cT}.
 \label{eq:offset-two-point-decay}
\end{equation}
Consequently, for a unit box $Q_u$ centered at $u$,
\begin{equation}
 \nu^{\mathrm{cut}}(Q_u)\le Ce^{-c|u|}.
 \label{eq:relative-unit-tail}
\end{equation}
Along each convergent-offset sequence of
Proposition~\ref{prop:offset-limits}, the measures
$\nu^{\mathrm{cut}}$ converge vaguely, in total mass, and in second
moment to a finite nonnegative measure $\nu$.  Its tensor product
with Lebesgue measure is the limiting first-component two-point
measure in the relative coordinates.
\end{lemma}
```

Proposition 14.6 (p. 115):

`N3:sections/fields.tex` lines 633–664:

```latex
\begin{proposition}[Canonical normalization at a fixed offset]
\label{prop:normalization}
For every $s\in I$, the quantities $m(s)$ and $\ell(s)$ in
\eqref{eq:offset-mass-length} are finite and strictly positive.
For an ordinary sequence with $N\to\infty$ and offset tending to $s$,
\begin{equation}
 B^2a^2\chi_\beta\longrightarrow m(s),\qquad
 a\xi_\beta\longrightarrow\ell(s).
 \label{eq:offset-cutoff-normalization}
\end{equation}
For an inclined sequence with limiting offset $s$ and $s,s+d\in I$,
the limits are $m(s+d)$ and $\ell(s+d)$.

Define $G_s$ by applying to $F_s$ the change of smeared fields
\begin{equation}
 \phi(f)\longmapsto\frac{1}{\ell(s)\sqrt{m(s)}}
                     \phi\bigl(f(\,\cdot/\ell(s))\bigr).
 \label{eq:canonical-hierarchy-normalization}
\end{equation}
This is the unique positive constant length and field rescaling that
sets both susceptibility and second-moment length to one.
Along the ordinary sequences in
\eqref{eq:offset-cutoff-normalization}, the canonical cutoff fields
$\Psi_\beta$ converge to $G_s$ in joint law and all joint moments, and
their component Schwinger measures converge strongly in $\mathcal S'$
at every order.  The analogous normalized inclined fields converge to
$G_{s+d}$.

The functions $m,\ell$ are continuous on $I$.  At every order and
component choice, evaluation of $F_s$ and of $G_s$ on any fixed
Schwartz test is continuous in $s$.
\end{proposition}
```

Lemma 14.7 (`N3:sections/fields.tex:768–778`): the shooting hierarchy of Proposition 10.2 has finite positive susceptibility and length, and its canonical rescaling is the limit of the canonically normalized cutoff fields along the shooting sequence, also when its auxiliary parameters differ from those of the offset construction.

#### 3.8.2 Mechanism

**(a) Limits at a fixed offset (Prop. 14.4, proof at `N3:sections/fields.tex:395–524`).** The structure is that of Proposition 10.2 with Proposition 12.5 in place of (6.8). On a fixed torus and layer j the cell tests have the exact multiplier (14.14), a product of finitely many factors that is bounded and compares between matched runs by Lemma 14.2; Proposition 12.5 makes the differences of the source-free exponents vanish; Cauchy's formula gives the moments; "Comparing two arbitrary subsequences of one sequence proves the Cauchy criterion, hence moment convergence" (`N3:sections/fields.tex:458–460`). The plane follows from (14.15), which is (13.8) for characteristic-function observables. An inclined sequence with offset tending to s and an ordinary one with offset tending to s + d satisfy (14.1), which is (14.13).

**(b) Tails (Lemma 14.5).** By translation invariance the cutoff two-point measure factorizes exactly, (14.17), into a lattice counting measure and the relative measure ν^cut = B²a² Σ_x C_β(x)δ_{aUx}. For unit boxes at separation T, the cell sums are truncated at height D at an L² cost C/D (fourth moments from Lemma 14.3), and the slab decay (13.9) gives CD²e^{−c₂T} for the truncated variables; D = e^{c₂T/4} gives (14.18) and then (14.19) (`N3:sections/fields.tex:565–601`). The tails make 1 and |z|² uniformly integrable, so the mass and the second moment of ν^cut converge. The section states the purpose at its start: "This is what permits normalization by susceptibility and second-moment length; convergence on compact tests alone would not suffice" (`N3:sections/fields.tex:8–10`).

**(c) Normalization (Prop. 14.6).** Positivity: for two separated terminal cells E[X₁X₂] = 1/3 + o_H(1), (14.23), by the terminal alignment of Corollary 7.5 in the whole band; this gives ν_s mass at a positive distance from the origin, hence m(s) > 0 and ℓ(s) > 0. The cutoff identities (14.24), m^cut = B²a²χ_β and ℓ^cut = aξ_β, are exact, and so is (14.25): the cutoff field normalized by its own susceptibility and length is Ψ_β for P = r, and a rotation of Ψ_β for P = ±. The factors B and a cancel. Continuity of m, ℓ, F_s, G_s in s is obtained by choosing, for offsets s_i → s, depths N_i at which the cutoff quantity is within 1/i of its limit at s_i (`N3:sections/fields.tex:758–765`).

GAP: Proposition 14.1 depends on Proposition 9.1 (the exact source step), not read.

### 3.9 §15 — Uniqueness after canonical normalization (pp. 117–120)

#### 3.9.1 Statements

Proposition 15.1 (p. 118):

`N3:sections/uniqueness.tex` lines 22–34:

```latex
\begin{proposition}[Depth and inclination relations]\label{prop:two-scales}
For $s,s-\gamma\in I$,
\begin{equation}\label{eq:uni-depth}
 G_{s-\gamma}=G_s,
 \qquad \ell(s-\gamma)=L^{-1}\ell(s).
\end{equation}
Let $d=A_+-A_{\mathrm r}=A_--A_{\mathrm r}$ be the offset shift
defined in Section~\ref{sec:trajectories}.  For $s,s+d\in I$,
\begin{equation}\label{eq:uni-incline}
 \ell(s+d)=5^{-1}\ell(s),\qquad
 G_{s+d}=(O_+^{-1})_*G_s=(O_-^{-1})_*G_s.
\end{equation}
\end{proposition}
```

Lemma 15.2 (p. 119):

`N3:sections/uniqueness.tex` lines 98–109:

```latex
\begin{lemma}[Two scale relations force constancy]\label{lem:dense-periods}
Let $L>1$ be a power of two, let $\gamma>0$, and let
$I=(-R,R)$.  Suppose $\ell:I\to(0,\infty)$ is continuous and
$s\mapsto G_s$ is a family of distribution hierarchies whose evaluation
on every Schwartz test is continuous.  Let $O_\pm$ be rotations by
$\pm\vartheta$, where $\cos\vartheta=3/5$ and
$\sin\vartheta=4/5$.  Suppose \eqref{eq:uni-depth} and
\eqref{eq:uni-incline} hold wherever both offsets belong to $I$, and
suppose $2R-|d|>\gamma$.
Then every $G_s$ is Euclidean rotation invariant, and $G_s$ is independent
of $s$.
\end{lemma}
```

#### 3.9.2 Mechanism

**(a) Two descriptions of one cutoff (Prop. 15.1, proof at `N3:sections/uniqueness.tex:36–64`).** Take β_N = ϑ_N + s.

- Depth. The same lattice law is an ordinary trajectory of depth N with offset s and one of depth N+1 with offset β_N − ϑ_{N+1} → s − γ. Both are admitted (Prop. 12.3). The canonical field Ψ_{β_N} is the same lattice object in both descriptions, so by Proposition 14.6 its limit is G_s and G_{s−γ}: they are equal. The lengths before normalization are L^{−N}ξ_{β_N} → ℓ(s) and L^{−(N+1)}ξ_{β_N} → ℓ(s−γ), so ℓ(s−γ) = ℓ(s)/L. This is (15.1).
- Inclination. At the same depth and the same β_N, the inclined trajectory has the limit of the ordinary one at offset s + d (Prop. 14.4), spacing L^{−N}/5 and embedding O_±^{−1}. Hence ℓ(s+d) = ℓ(s)/5, and the normalized inclined field, which is the pushforward of Ψ_{β_N} by O_±^{−1}, converges both to G_{s+d} and to `(O_±^{−1})_*G_s`. The same d occurs for both signs by reflection. This is (15.2).

**(b) Two periods force constancy (Lemma 15.2, proof at `N3:sections/uniqueness.tex:111–164`).** Followed step by step.

1. On J = I ∩ (I − d) the two pushforwards in (15.2) agree, so G_s is invariant under rotation by 2ϑ, cos ϑ = 3/5. If ϑ/π were rational, e^{iϑ} would be a root of unity and 2 cos ϑ = 6/5 a rational algebraic integer; it is not an integer. The powers of the rotation are dense, rotations act continuously on Schwartz tests, so G_s is rotation invariant and (15.2) becomes G_{s+d} = G_s on J.
2. Extension to ℝ, (15.3): G̃_x = G_{x+nγ}, ℓ̃(x) = L^{−n}ℓ(x+nγ) for any n with x + nγ ∈ I; well defined by (15.1), continuous, with G̃_{x+γ} = G̃_x and ℓ̃(x+γ) = Lℓ̃(x). Since |J| = 2R − |d| > γ, every class modulo γ has a representative in J, and (15.4) holds for all real x: G̃_{x+d} = G̃_x, ℓ̃(x+d) = ℓ̃(x)/5.
3. Incommensurability:

`N3:sections/uniqueness.tex` lines 150–163:

```latex
If $d/\gamma=p/q$ with integers $p$ and $q>0$, then iterating the
length relations gives
\[
 5^{-q}\widetilde\ell(x)
 =\widetilde\ell(x+qd)
 =\widetilde\ell(x+p\gamma)
 =L^p\widetilde\ell(x).
\]
Since $\widetilde\ell(x)>0$, this would imply $5^{-q}=L^p$,
contradicting unique prime factorization.  Thus $d/\gamma$ is irrational.
The subgroup $\Z\gamma+\Z d$ is dense in $\R$.  Each test evaluation
of $\widetilde G$ is continuous and has this subgroup as periods, and
is therefore constant.  Equality on every test proves equality of the
hierarchies.  Restriction to $I$ proves the claim.
```

The number d is a difference of two transient sums, (12.11), and is never computed. Its irrationality relative to γ is deduced from the positivity of the length ℓ and from the fact that the two exact blockings have multiplicatively independent scale factors, L = 2^r and 5. The case d = 0 is excluded by the same computation (p = 0, q = 1).

**(c) Every bare coupling (proof of Theorem 1.1, pp. 119–120).**

`N3:sections/uniqueness.tex` lines 176–203:

```latex
The reference values $\vartheta_N$ tend to infinity, and
$\vartheta_{N+1}-\vartheta_N\to\gamma>0$.  For every sufficiently large
$\beta$, choose $N=N(\beta)$ so that
\[
 \vartheta_N\le\beta<\vartheta_{N+1}.
\]
Then $N(\beta)\to\infty$, and the offsets
$s(\beta)=\beta-\vartheta_{N(\beta)}$ belong to the fixed compact interval
$[0,2\gamma]\subset I$.  Any sequence $\beta_k\to\infty$ has a
subsequence on which these offsets converge to some $s\in I$.
Propositions~\ref{prop:offset-limits} and~\ref{prop:normalization}
give, along that subsequence, convergence of the canonically normalized
fields to $G$, jointly in law and in every joint moment, and strong
convergence of each component Schwinger distribution in $\mathcal S'$.
Moreover,
\[
 L^{-N(\beta_k)}\xi_{\beta_k}\longrightarrow\ell(s)>0,
\]
so $\xi_{\beta_k}\to\infty$ along the same subsequence.

These conclusions hold for a subsequence of every sequence tending to
infinity, with the same limiting hierarchy.  If any asserted convergence
failed, a sequence staying outside a fixed neighborhood of the claimed
limit would have such a subsequence, a contradiction.  This proves the
full $\beta\to\infty$ assertions.  The same argument applies to a
neighborhood in the strong topology of $\mathcal S'$; it does not require
that topology to be metrizable.  The finite-list laws are consistent, and
their local exponential moments determine them from $G$.
```

The identification with the hierarchy of Theorem 1.2 is by Lemma 14.7: its canonical rescaling (15.5) is the limit of the same lattice fields Ψ_{β_N} along the shooting sequence, and β_N → ∞ (`N3:sections/uniqueness.tex:205–221`).

#### 3.9.3 What the two periods remove

After §14 the possible limits of Ψ_β along sequences β → ∞ form the family {G_s : s ∈ [0,2γ]}. The depth relation alone identifies s with s − γ and leaves a continuous family indexed by the circle ℝ/γℤ: a limit that depends on β through its offset modulo γ, and so oscillates as β → ∞, would be consistent with everything proved in §§12–14. The second relation, with a period incommensurable with the first, excludes it. The paper notes that the argument "requires no monotonicity of the shooting map" (`N3:sections/uniqueness.tex:94–96`).

On step 2 (revised). The first version recorded as a gap the claim that the definitions agree on overlapping translates of I, "hence the extended families are continuous". The review (finding 5) supplies the argument, and I checked it: for each integer n the formula (15.3) defines G̃ and ℓ̃ on the open interval I − nγ, where they are continuous because G and ℓ are; two such formulas with n and n+1 agree on the overlap by (15.1), since ℓ(x+(n+1)γ) = Lℓ(x+nγ) cancels the factor L^{−1}, and the general case follows through consecutive steps; the intervals I − nγ cover ℝ; continuity is local. No gap remains in Lemma 15.2.

### 3.10 "Canonical" and "without selecting subsequences" (packet item 2)

**Canonical.** The field of Theorem 1.1 is Ψ_β(f) = (ξ_β√χ_β)^{−1} Σ_x f(x/ξ_β)·q_x, (1.3). Its definition uses the lattice law μ_β and two numbers computed from it, χ_β and ξ_β of (1.2); the lattice spacing is 1/ξ_β and the field strength 1/(ξ_β√χ_β). No sequence β_N, block scale L, terminal coupling H or factor B_N appears. Clause (iii) of the theorem says the limit has susceptibility and second-moment length one and is the hierarchy of Theorem 1.2 after "the unique positive constant length and field rescalings imposing these two normalizations". The delimitation quoted in §3.2 says what it is not: it "does not introduce a comparison with other lattice actions, external fields, or topological terms". Canonical therefore means intrinsic to the one lattice model and its periodic infinite-volume state; it does not mean universal.

**Without selecting subsequences.** Four distinct statements carry this meaning, each with its own estimate.

| Limit taken | Statement in N3 | Estimate it depends on |
|---|---|---|
| Volume → ∞ at a fixed coupling β (periodic tori) | "Existence and uniqueness of this periodic limit are part of the preliminary estimates" (`N3:sections/introduction.tex:27–29`); Prop. 2.1(i), last sentence | The mixing bound (2.2), uniform under deletion and weakening of bonds: "The local periodic expectations are therefore Cauchy, independently of the exhaustion" (`N3:sections/preliminary.tex:924–930`). Its length scale X(β) is not uniform in physical units: a_K X(β_K) = L^{(1−η/(2π))K+o(K)} (`N3:sections/introduction.tex:206–210`). |
| Cutoff N → ∞ on a fixed physical torus, along the whole shooting sequence | Prop. 10.2, first paragraph; Thm. 1.2(i) | Fixed-layer matching (6.8) of Prop. 6.3 and its source version Cor. 9.2 (a Cauchy estimate between any two depths), the majorants (10.3), and determinacy of the laws by their moments. No infrared input. |
| Volume → ∞ after the cutoff is removed; diagonal limits | Prop. 10.2, second paragraph; Thm. 1.2(i), last sentence | The comparison (8.11), uniform in N, applied to observables of modulus one: (10.8). This is where the reference-box test (8.2) enters. Rate Ce^{−c2ᵏ} in the doubling index. |
| β → ∞ through all real values | Thm. 1.1 | Independence of G_s of the offset (Lemma 15.2), which needs (15.1) and (15.2), continuity in s (Prop. 14.6), the limits at fixed offsets (Prop. 14.4), fixed-layer matching (Prop. 12.5) and behind it the summable sensitivity (12.8); the tails (14.18)–(14.19), which need the slab decay (13.9) and hence the offset-uniform test (13.6); then compactness of the offsets and the subsequence argument of `N3:sections/uniqueness.tex:196–203`. |

Uniqueness of the shooting value β_N at finite N is not asserted (the paper neither claims nor denies it): "Fix one such β_N for each N. The construction at a prescribed scale uses any such choice and does not require uniqueness of the shooting value" (`N3:sections/shooting.tex:255–258`). Theorem 1.2 is therefore a statement along one chosen sequence, with no passage to a subsequence of it; the independence of the choice, after canonical normalization, is Theorem 1.1.

Convergence and uniqueness of the vacuum are different questions (added in the revision; finding 6 of the review). The four rows above concern convergence of the hierarchy. They use the reference-box tests as lattice estimates, through (8.11), (13.8) and (13.9), before any reconstruction, and none of them uses the continuum spectral gap (11.5). Uniqueness of the vacuum of the limit is a separate statement, Proposition 11.3, and it rests on the clustering (11.2), which is the same scalar-centered estimate that gives the gap in Proposition 11.4 (§3.5).

### 3.11 What the Yang–Mills construction lacks (packet item 3)

The non-claims are items 1–5 of [01-WHAT-OPENAI-PROVED.md](../01-WHAT-OPENAI-PROVED.md) §2.

| Non-claim | N3 result that settles the analogous point | What that result needs as input |
|---|---|---|
| 1. No mass gap | §8: Cor. 8.5, a transfer gap (log 2)/M₀ in physical units at every cutoff N ≥ K₀. §11: Prop. 11.2 and Prop. 11.4, H_phys ≥ m on all of Ω^⊥ in the continuum. | The reference-box tests (8.2), on a finite list of aspects at one physical scale M₀, for all fine cutoffs (Prop. 8.1; the square aspect suffices for the gap), which N3 proves from the preliminary mixing length with strict saving (Prop. 2.1(ii)) and the transport of the boxes by the exact renormalization ((6.5), (6.9), (7.2)). Then: a positive transfer operator in both directions (Prop. 8.3); the insertion bound and (8.12); uniform exponential moments (Prop. 10.1) for the truncation in Prop. 11.2; rotation invariance for the density argument of Prop. 11.4. |
| 2. No uniqueness of the infinite-volume limit | At fixed cutoff: Prop. 2.1(i) (§2). After removal of the cutoff: Prop. 10.2, second paragraph (§10.2), by (8.11) of Thm. 8.4 (§8.3). | Fixed cutoff: the mixing bound (2.2) at that coupling, uniform under modification of bonds. Continuum: (8.11) uniform in the cutoff, which needs (8.2) on the two auxiliary aspects of every aspect compared, positivity in both directions, and Prop. 2.1(i) to identify the limit of the doublings; and observables of modulus one that determine the limit. Scope: the periodic state only; N3 makes no uniqueness statement for other boundary conditions (`N3:sections/introduction.tex:83–87`). |
| 3. Phases not shown equal | §11.1–11.2: Prop. 11.2 (the limiting hierarchy itself clusters, with a rate) and Prop. 11.3 (unique vacuum). There is no decomposition into phases; the limit is by construction a limit of lattice states (Prop. 10.2). | The slab bound (8.12) in its scalar-centered form, that is, uniqueness of the finite-volume ground state together with the gap; Prop. 10.1; convergence of all moments (Prop. 10.2); rotation invariance (Prop. 10.3) for clustering in every direction. |
| 4. No universality | Thm. 1.1 (§15): every β → ∞ gives the same canonically normalized hierarchy, equal to that of Thm. 1.2. Along the way: independence of the regulator orientation (Prop. 10.2, third paragraph), of the type of first blocking (Prop. 14.4, (14.13)), of the auxiliary parameters (Lemma 14.7). **N3 does not address** other lattice actions, composite fields or other boundary conditions. | §§12–15: summable sensitivity (Lemma 12.2), fixed-layer matching (Prop. 12.5), retuning (Lemma 12.4), the offset-uniform test (Lemma 13.4), tails (Lemma 14.5), an intrinsic normalization (Prop. 14.6), two exact scale relations with multiplicatively independent factors (Prop. 15.1, Lemma 15.2). |
| 5. Fixed order of limits | Prop. 10.2 (§10.2): the plane limit equals the iterated limit (cutoff, then volume) and the limit along "any simultaneous sequence of cutoffs and axis tori for which both the cutoff depth and the doubling index tend to infinity". Rate in the volume: Ce^{−c2ᵏ}, (10.8), uniform in N. For a rate in the cutoff: **N3 does not address this** for the Schwinger functions (the matching (6.8) has the rate ρ^{K−j} at layer j, but the passage to tests uses a modulus of continuity). | (8.11) uniform in the cutoff; tightness from Prop. 10.1. |

What the Yang–Mills construction has in place of these (**source-claims**, 01-WHAT-OPENAI-PROVED.md §1 and the YM-O10 note, except where §3.12 is cited): for 1, the conditional theorem of YM-O10, whose premise (the seed) is the counterpart of the square test in (8.2) and is open; for 2, 4 and 5, the fixed-volume convergence along the whole spacing sequence (clause P1), which is the counterpart of the first paragraph of Prop. 10.2, followed by compactness in the volume; for 3, unconditionally, a decomposition into phases, each with a unique vacuum (clause P2 and §3 of that file), in place of clustering of the limit. Under the seed, the proof chain of YM-O10 does give, for each selected limit, the counterpart of the scalar-centered estimate and a one-point phase space; this is described in §3.12 and was missed in the first version of this note.

### 3.12 Uniqueness under the seed: what N3's argument would need in the Yang–Mills setting (addition to the packet; rewritten after review)

The first version of this subsection contained three errors, which findings 7, 8 and 13 of the review identify and which I confirmed against the Lean statements. It described the conclusion of YM-O10 as no more than a band statement for one selected limit. It listed the bounds on the mixed rectangles as a statement still to be extracted (old item F1). And it listed scalar-centered clustering and the collapse of the phases as missing and as dependent on a comparison of volumes (old item C5). The old labels F1–F4 and C1–C9 appear below only in the concordance at the end of (c) and in §6.

Labels. Statements quoted from Lean files are **kernel-checked** according to the audit files named in §3.0; I read the statements and reran nothing. Statements about what these declarations compose to, and every statement about what is missing or would suffice, are **conjectured**: analysis on paper, no proof attempted.

#### (0) What the seed theorems state, and what their proof establishes

**The public statements.** `BandEmpty T b` (`O10/ExistenceBand.lean:57–61`) is the conjunction of two clauses: the energy–momentum projection of `T.theory` vanishes on the band 0 < p₀ ≤ b; and there is one phase reconstruction `P` of `T` such that the projection of `P.phaseTheory i` vanishes on the band for every character `i`. In each seed theorem L is a positive integer. Its band conclusion is `BandEmpty T b` for every real b with 44/45 < exp(−Lb), equivalently b < log(45/44)/L.

| Declaration | Run | Content |
|---|---|---|
| `jointExistence_band_from_uniform_seed` (`O10/ExistenceBand.lean:200–211`) | the run of the original proof | For every strictly increasing sequence p of volume indices and every L > 0: if every period along p is 2·2^j·L, and if for all large k, and then for all N beyond a threshold that may depend on k, β(N,p_k) ≥ 0 and the short-side cost at L is at most 1/45 in each direction, then `BandEmpty` holds for the hierarchy that the run returns for p. |
| `jointExistence_band_from_seed` (`O10/ExistenceBand.lean:175–188`) | the same | For each increasing request, assume that its returned refinement eventually has dyadic periods with exponents tending to infinity. If the seed holds frequently in its volume rows and then at every sufficiently fine cutoff in those rows, the returned hierarchy satisfies the band conclusion. |
| `jointExistence_gap_from_seed` (`O10/ExistencePeriods.lean:56–67`) | the companion run, with periods 4(M+i+1) | For every L there exist K and an increasing request p with periods 2·2^{K+k+1}·L. If the seed holds on all late rows p(k) and then for all sufficiently fine cutoffs on each row, the hierarchy returned for p satisfies the band conclusion. |
| `jointExistence_gap_from_eventual_seed` (`O10/ExistencePeriods.lean:91–102`) | the companion run | For every L, if the seed holds on all late volume indices i and then for all sufficiently fine cutoffs on each row i, there exists an increasing request p whose returned hierarchy satisfies the band conclusion. Its statement leaves the shape of p unspecified. |

Four points of these statements matter below. The cost is computed at each row's own coupling β(N,p) (`shortCost (logBox g.core (run.family.beta N (p k)))`). The cutoff threshold depends on the volume. No statement relates the hierarchies returned for two different requests. The uniform form applies to the returned refinement for each admissible request. The eventual form concludes that there exists a request with a gapped returned hierarchy. For the run of the original proof the shape of the periods is a premise; the period formula is proved for the companion run only (`O10/ExistencePeriods.lean:34–43`).

**What the proof establishes on the way.** The band is not obtained sector by sector. The chain is the following.

1. `source_gap_from_rectangles` (`R48/RectangleBand.lean:31–35`): under the rectangle premise at L for a family, an order and its limiting mixed table S, every finite complex combination c of smooth past tests satisfies Re H_c(2L) − abs(v_c)² ≤ (44/45)²·(Re H_c(0) − abs(v_c)²). Here `sourceHeat` H_c(t) is the Gram form of the combination against its time translate in the mixed table, and `sourceVac` v_c is its mixed expectation (definitions at `R30/SmearedWords.lean:220–226`). The subtracted term is the square of a scalar: the estimate is centered by the vacuum expectation, not by a projection of unknown rank.
2. `centered_from_source_integrals` (`R30/SmearedWords.lean:245–251`), with `smeared_dense` (`R30/SmearedWords.lean:115–116`): the same inequality for every vector x of the mixed chamber, Re⟨x, E(t)x⟩ − abs⟨Ω,x⟩² ≤ q·(‖x‖² − abs⟨Ω,x⟩²).
3. `cutoff_unique_heat` (`R26/ChamberGap.lean:60–66`): such an estimate with q < 1 implies `UniqueHeat`, which by definition (`LEAN2:lean/YM/Phase/Mixture.lean:35`) says that every vector of the heat-fixed subspace is a multiple of the vacuum vector.
4. `spectrum_subsingleton` (`R26/ChamberGap.lean:81`): if the mixed chamber has `UniqueHeat`, the character space of a resolution with the property `Out` has at most one point. `selected_words_of_unique` (`R26/ChamberGap.lean:98–100`): the table attached to a character then agrees with the mixed table on every separated word.
5. `boundary_band_from_mixed_words` (`R26/BoundaryGap.lean:91–102`) is the band theorem. Its proof begins with step 3 and with the second statement of step 4, whose own proof calls `spectrum_subsingleton` (`have one := C.cutoff_unique_heat …`, `have agree := res.selected_words_of_unique out one …`), and only then transfers the contraction to the chamber of the character and concludes.
6. `almanac_band_from_rectangles` (`O09/FinalBand.lean:23–29`) applies this with the mixed chamber `F.α.room`, the resolution `F.α.space` and its property `F.phase.phase.decomposition`, for the record F of a limit. The public hierarchy has `Character := F.α.space.X` (`LEAN2:lean/YangMills/WilsonProof/Hierarchy.lean:20`).

Consequence, by composition: for the record F of every limit to which the rectangle premise applies, the mixed chamber has a one-dimensional heat-fixed space, the public character type has exactly one point (it contains `selected`), and the phase correlations equal the mixed correlations on separated words. I matched the hypotheses of steps 1–4 against the arguments passed in step 6 by reading; the reviewer did the same. No declaration states the consequence, `BandEmpty` does not expose it, and nothing was compiled for this note; by the standard of README.md the consequence is therefore **conjectured** until a wrapper is compiled, although each of its steps is kernel-checked. The estimate of step 1 is the counterpart of N3's (11.2) for time translations of the mixed table. A Euclidean clustering statement for a specified class of observables and all directions, in the form of Proposition 11.2, is not stated in the chain.

**The comparison inside one row.** The inequality of step 1 is proved by comparing, on one box at one coupling and mesh, periodic moments with ground-state moments. `joint_source_choices` (`R44/Simultaneous.lean:27–38`) provides, for a finite family of smooth past tests and eventually along the fused order, slabs on the family's own cubes whose first moments, pair moments and reflected fourth moments, at the row's coupling, are close to the corresponding integrals of the mixed table. `selected_rows` (`R48/SelectedRows.lean:37–43`) combines these with the rectangle premise, which is required only frequently along the order, into the records `SourceRow` (`R48/Rows.lean:12–25`), and `limit_from_rows` (`R48/Rows.lean:27–32`) passes to the limit. The vacuum matching that the first version listed as missing therefore exists along the selected order. It is a comparison inside one row: nothing in it relates two volumes. I did not unfold `fourClose`, `nativeFour`, `Brick`, `stem` or `wilson_sample_margin`.

**The mixed boxes.** In the proof of `wide_short_side_recurrence` (`R56/BoxRules.lean:209–237`) the local bounds `b0`–`b3` (lines 215–222) state: for every direction i and every exponent vector e with `OneShort i e` (e_i = 0 and every other exponent 1 or 2; line 78), if exactly j of the exponents equal 2, then `cost G i e` is at most κ, 2.013κ, 4.08κ, 8.38κ for j = 0, 1, 2, 3. With `atScale` (line 54) the box has side n in direction i and sides 2n or 4n in the other directions, and `cost` is twice the log-partition of the box minus that of the box doubled in direction i. The step from j to j+1 is the named theorem `oneShort_step` (lines 96–100). `native_costs` (`R56/WilsonRecursion.lean:96–101`) supplies the three hypotheses for the Wilson log-partition `logBox` at any β ≥ 0, and `dyadic_cost` (`R56/WilsonDyadic.lean:30–32`) gives κ = A_k = (44/45)^{2ᵏ}/44 at the scale 2ᵏn. These are the boxes that a four-axis doubling of a cube of side 2m visits: at the j-th enlargement the running direction is taken at half its length, m, and j − 1 of the other three sides are already 4m. I rechecked this geometry by hand. The bounds are steps of a kernel-checked proof, not declarations; nothing mathematical is missing. Passing from a cost p to the excited trace of the transfer operator, s ≤ e^p − 1, is Lemma 8.2 of N3 and needs the spectral representation of the Wilson partition function. The Lean has it for finite samples (`graph_positive`, `graph_trace_limit`, `R54/GraphTrace.lean:85–89`); I did not look for an operator-level statement.

**Facts about the family** (statements read at `LEAN2`).

- (Y1) The coupling and the insertions both carry the two indices: `beta : ℕ → ℕ → ℝ` and `insertion (N p : ℕ)` in `WilsonFamily` (`LEAN2:lean/YangMills/WilsonLattice.lean:35–46`). `WilsonRegularity.running` gives one leading slope uniformly in p (`LEAN2:lean/YangMills/CorrelationHierarchy.lean:13–14`). `History.Selected` records path data shared across p, a common unit-scale value `β N p 0 = bar`, and a drift bound per stage (`LEAN2:lean/YM/RG/History.lean:214–231`). None of these fields asserts a common bare coupling, convergence of β(N,p) in p at fixed N, or stability of expectations under a change of coupling. In N3 the coupling of a trajectory is a bulk quantity shared by all tori (§3.6.1).
- (Y2) `Converges` (`LEAN2:lean/YangMills/WilsonLattice.lean:72–77`) fixes the order of limits: for every separated test there is a row of values, row p being the full mesh limit of the smeared moment on the cube p for every suitable p, and the row converges along the chosen volume order. `ContinuumLimit.smeared` (`LEAN2:lean/YangMills/Existence.lean:23`) asserts it along the returned refinement. The family consists of cubes (YM-R05: "one side for all four axes").
- (Y3) The tests are separated tests (`LEAN2:lean/YangMills/WilsonLattice.lean:59–68`): the construction controls correlations away from coincident points.

#### (a) The chain in N3, from the box tests to uniqueness

| # | Implication | Location in N3 | Hypotheses |
|---|---|---|---|
| 1 | Box test on one aspect ⇒ doubly exponential decay of the defect on all dyadic multiples of that box; on the square aspect, a transfer gap at every dyadic circumference: (8.2) ⇒ (8.8), (8.9) | Prop. 8.3 with Lemma 8.2 and (8.7); `N3:sections/trace.tex:163–260` | Z(n,w) = Tr K_wⁿ in both coordinate directions with K positive semidefinite and trace class; one coupling on all boxes of the chain; Δ ≤ 2⁻¹⁰ |
| 2 | (8.8) on the two auxiliary aspects of an aspect ⇒ excited traces s_{n/2}(w), and their analogs in the other direction, at most Ce^{−c2ᵏ} | proof of Thm. 8.4, `N3:sections/trace.tex:347–361` | step 1 on the aspects (u₁/2,u₂), (2u₁,u₂/2); simple top eigenvalue |
| 3 | Pointwise positivity of the kernel ⇒ ‖A_F‖ ≤ ‖F‖∞ ⇒ torus against cylinder, (8.10) | `N3:sections/trace.tex:264–297` | F bounded, supported in a slab of at most half the period; T_w − P_w ≥ 0 |
| 4 | 2 and 3 ⇒ consecutive doublings differ by C‖F‖∞e^{−c2ᵏ} ⇒ the dyadic exhaustion of each aspect is Cauchy; with the unique periodic state ⇒ (8.11), uniform in N | Thm. 8.4, `N3:sections/trace.tex:346–365`; shifted closings 376–395 | step 2 in both directions; **Prop. 2.1(i)** for the identification of the limit and for its independence of the aspect |
| 5 | (8.9), 3 and 4 ⇒ slab decorrelation in the infinite-volume state, (8.12) | Thm. 8.4, `N3:sections/trace.tex:397–412` | the square aspect and its auxiliaries |
| 6 | (8.12) ⇒ transfer gap (log 2)/M₀ at each cutoff, (8.13) | Cor. 8.5 | reflection positivity of the lattice state; density of centered local vectors |
| 7 | Fixed physical torus: the fields converge as N → ∞ along the whole sequence | Prop. 10.2, first paragraph; `N3:sections/continuum.tex:206–268` | (6.8), Cor. 9.2, Prop. 10.1. **No box test.** |
| 8 | (8.11) for F_N = exp(iΣt_νφ_N(f_ν)), with 7 and tightness ⇒ (10.8) ⇒ plane limit along the whole sequence, equal to the iterated limit and to every diagonal limit | Prop. 10.2, second paragraph; `N3:sections/continuum.tex:317–343` | step 4 uniform in N; F_N of modulus one; laws determined by moments (Prop. 10.1) |
| 9 | (8.12), exponential moments and 8 ⇒ clustering (11.2) with one rate ⇒ unique vacuum and H_phys ≥ m on Ω^⊥ | Prop. 11.2, 11.3, 11.4 | Prop. 10.1; Prop. 10.3; scalar-centered covariance |
| 10 | Summable sensitivity ⇒ fixed-layer matching for runs with matched offsets: (12.18) ⇒ (12.19) | Lemma 12.2, Prop. 12.5 with Prop. 12.1, 12.3 | canonical increments independent of the coupling; admission for bounded offsets |
| 11 | Retuning and endpoint comparison ⇒ box tests uniform in the offset, (13.6) ⇒ (13.8), (13.9) by steps 1–5 | Lemma 12.4, Prop. 13.3, Lemma 13.4, Prop. 13.5 | Prop. 2.1(ii); the window (13.7) |
| 12 | 10, 11 and the source versions ⇒ the limit at offset s is a hierarchy F_s that depends only on the limiting offset; the inclined limit at s is F_{s+d} | Prop. 14.1, Lemmas 14.2, 14.3, Prop. 14.4 | as in 7 and 8, uniformly in the offset |
| 13 | (13.9) and fourth moments ⇒ two-point tails (14.18), (14.19) ⇒ susceptibility and length pass to the limit ⇒ Ψ_β → G_s, with m, ℓ positive and continuous | Lemma 14.5, Prop. 14.6 | exact factorization (14.17); positivity (14.23) |
| 14 | Two descriptions of one cutoff ⇒ (15.1), (15.2) | Prop. 15.1 | 12, 13; admission of both descriptions |
| 15 | (15.1), (15.2), continuity, ℓ > 0 ⇒ G_s is rotation invariant and independent of s | Lemma 15.2 | scale factors L = 2^r and 5; the overlap condition 2R − abs(d) > γ |
| 16 | 15, compactness of the offsets, and the subsequence argument ⇒ Thm. 1.1; identification with Thm. 1.2 | `N3:sections/uniqueness.tex:168–222`; Lemma 14.7 | Lemma 13.1 for χ_β, ξ_β |

Steps 1–6 are the gap at each cutoff. Convergence in the volume at fixed cutoff is step 4 with Proposition 2.1(i). Convergence along the chosen trajectory is steps 7 and 8. Independence of the trajectory is steps 10–16. None of these convergence steps uses the continuum gap of step 9. Uniqueness of the vacuum is part of step 9 and uses the scalar-centered clustering (11.2), the same estimate that gives the gap.

#### (b) Availability of each step for Yang–Mills (corrected)

| # | Status given the seed, the recurrence, reflection positivity and the chain of YM-O10 | What is missing |
|---|---|---|
| 1 | **Available.** `wilson_short_recurrence` (`R56/WilsonRecursion.lean:103–108`) and `dyadic_cost`: the short-side cost at the scale 2ᵏn is at most A_k, at one coupling β ≥ 0. | The seed itself. |
| 2 | **Available.** Cubes: `seed_original_ratio` (`R56/WilsonDyadic.lean:45–48`). Mixed rectangles: the bounds `b0`–`b3` described in (0). Simplicity of the top eigenvalue follows from the seed by the first assertion of Lemma 8.2 (κ < log 2). | Nothing mathematical. A named lemma for the mixed boxes and an operator-level form of s ≤ e^p − 1, if formal statements are wanted. |
| 3 | **Bounded gauge-invariant observables: direct transfer on paper** (finding 9 of the review agrees). The Wilson weight is positive (`localWeight`, `R54/GraphTrace.lean:17–18`, is a product of three factors that the computation at lines 49–57 treats as exponentials; I did not open the definition of `halfWeight`), so the kernel with F inserted is dominated pointwise by ‖F‖∞ times the kernel without it; positive semidefiniteness is `graph_positive` (statement read; `torus_positive`, on which it rests, not opened). **Insertions of the construction:** handled in the chain by reflected moments on the same row (`R44`, `R48`; see (0)). | A formal statement of (8.10) for the Wilson transfer operator, if wanted. |
| 4 | **Partly.** At one fixed coupling and mesh, along the cubes of one dyadic class, steps 2 and 3 give a Cauchy sequence for bounded gauge-invariant local observables, with summable errors of order ‖F‖·A_k. | (i) By (Y1) the coupling and the insertions change with the volume, and at a fixed mesh the seed of the theorems gives nothing, because its cutoff threshold depends on the volume. (ii) The intermediate boxes are rectangles, outside the family; their trace bounds are available, estimates for observables on them are not. (iii) No counterpart of Prop. 2.1(i): nothing identifies the limits along different dyadic classes or other exhaustions. |
| 5 | **On each row:** the records of `selected_rows` carry a ground weight equal to one and the bound w_j^t ≤ 44/45 for every other weight at t = L·denominator (`R48/Rows.lean:19`, `R48/SelectedRows.lean:77–78`). An infinite-volume lattice state is not constructed. | Step 4. |
| 6 | **Replaced by the band theorems** described in (0). | The fixed-cutoff infinite-volume statement needs step 4. |
| 7 | **Available:** `Converges`, (Y2). | Nothing for the family's own cubes. For the rectangles of step 4: not available. |
| 8 | **Not available.** What exists is the comparison inside one row of (0). | A comparison of the rows of different volumes. N3's device of observables of modulus one is unusable by (Y3) and is also not needed: the target is equality of separated correlations, not of laws. |
| 9 | **Available conditionally, for each limit to which the premise applies:** the band in the theory of the limit and in every sector (declarations); the scalar-centered estimate on the mixed table (declaration); a one-dimensional heat-fixed space and a one-point character space (composition, (0)). | A compiled wrapper that states the one-point conclusion; a Euclidean clustering statement in the form of (11.2), if one is wanted. |
| 10–16 | These steps prove independence of the bare-coupling trajectory within one action. That is a stronger goal than the program's uniqueness target, which asks for independence of the volume subsequence and one phase for the fixed construction (03-MASS-GAP-STRATEGY.md §1). Nothing is available for them; see group IV of (c). | Group IV of (c). |

#### (c) The corrected list

The starting point is the list of finding 16 of the review, in its four groups. The last column says what I checked myself; "not checked" means that I take the statement from the review or from my own reasoning without a source opened for it. Every entry of the column "Status" that is not "in the chain" or "available" is **conjectured**.

**Group I. Fixed mesh and one fixed bare coupling, the seed being assumed at that coupling and mesh.**

| Item | Statement | Status | Checked |
|---|---|---|---|
| I.1 | The short-side costs of the mixed boxes at the scale m = 2ᵏn are at most (1, 2.013, 4.08, 8.38)·A_k. | In the chain, as steps of a proof. | Statements and proof steps read (`R56/BoxRules.lean`, `R56/WilsonRecursion.lean`, `R56/WilsonDyadic.lean`); geometry rechecked by hand. |
| I.2 | The comparison (8.10) for bounded gauge-invariant observables in each of the four directions; with I.1, convergence of their periodic expectations along each dyadic class of cubes, with summable errors. | Direct transfer on paper; not formalized. | N3 side checked (§3.3.3(d), (e)). Wilson side: positivity of the weight read; I found no formal statement of (8.10) in the files read. |
| I.3 | For the tuned volumes at a fixed mesh: a seed that holds at that mesh for all large volumes, and a stability estimate for the change of coupling and of insertion between volumes. A change of measure on the whole box bounds the change of a bounded expectation by ‖F‖∞·(exp(2·abs(δβ)·‖E‖∞) − 1), with ‖E‖∞ of the order of the number of plaquettes; this is a sufficient condition only together with all-pairs or summable control. | Missing. | The nesting of the seed premise (`O10/ExistenceBand.lean:205–209`), the two indices of `beta` and `insertion`, and the change-of-measure bound (by hand). Not checked: whether a part of `LEAN2` that I did not read controls β(N,p) in p. |
| I.4 | All periodic exhaustions: a comparison across dyadic classes, or over all volumes, at a common coupling, with control of the boundary for shapes other than cubes. In N3 this is the mixing bound (2.2). A mixing estimate uniform under deletion of plaquettes would suffice; it is stronger than the seed. Seeds on an octave of sizes would start other dyadic classes but would still need bridges between classes, since the recurrence relates only sides in the ratio two. | Missing. | N3 side checked (`N3:sections/preliminary.tex:21–51`, 924–943). |

**Group II. One dyadic class of volumes, one fixed continuum run: independence of the refinement along the class.**

| Item | Statement | Status | Checked |
|---|---|---|---|
| II.1 | The full cutoff limit at each fixed cube. | Available: `Converges`. | Statement read. |
| II.2 | A Cauchy comparison between volumes of the row values on separated tests, in a common identification of tokens, of field and length normalization and of slab representatives, including the change of tuning (coupling and insertion). Convergence of successive differences to zero is not enough: summable successive errors or a direct bound for all pairs is required. | Missing; availability undetermined. | That nothing in the files read relates two rows; that N3's two-boundary comparison (Prop. 6.3, Prop. 13.3) is between two depths on common periods, not between volumes. Not checked: the rest of `LEAN2`. |
| II.3 | If II.2 is attempted by a four-axis telescope: the trace bounds are I.1; needed in addition are the same slabs defined on the intermediate boxes at one coupling and mesh, with bounds on their reflected moments uniform in late volume and fine mesh, off the tuned family of cubes. Bounds suffice on the intermediate boxes; no continuum limit is needed there. | Port of unverified difficulty. | That `joint_source_choices` is stated for slabs on `C.side i.1 i.2` at `C.beta i.1 i.2`, the family's own cubes and couplings. Not checked: the review's remark that a direct comparison of the fixed-volume limits could bypass the intermediate boxes. |
| II.4 | Extension of the reflected-moment controls from the selected order to all late cubes of the class, and to the comparison couplings. | Missing. | That the existing statement holds eventually along the fused order of one order. |
| II.5 | Identification of the target: equal rows on all separated tests give equal separated correlations. Equality of other public structure (reconstruction equivalence of the normalized fields, representatives of the operator product expansion, extensions across coincident points) is a separate target. | Direct for the first; open for the second. | `Converges` read. Not checked: continuity of the correlations on the separated domain, which the first step uses. |

Two remarks on group II. The seed and the ordered estimates allow a mesh threshold that depends on the volume; a uniform joint diagonal limit would need joint control of cutoff and volume, which is a further statement. And the review's control for the telescope applies: for the bounded sequence sin(log k) the successive differences tend to zero while two subsequences converge to 1 and −1.

**Group III. Phases, and the program's uniqueness target.**

| Item | Statement | Status | Checked |
|---|---|---|---|
| III.1 | One phase in each selected limit to which the premise applies, with phase correlations equal to the mixed ones on separated words. | In the chain, by composition; as one statement it is **conjectured** until a wrapper is compiled. | (0): the five statements and the call in `O09/FinalBand.lean`. |
| III.2 | Independence of the volume sequence: every cluster point along late volume requests is the common limit. This needs group II for one class and a comparison across classes and with volumes outside them. A one-phase statement for each limit can coexist with different limits. | Missing. | Not checked beyond (0): no statement read relates two requests. |
| III.3 | Dyadically related requests. In the companion family the requests for L and for 2ʲL have periods 4L·2^{K+k} and 4L·2^{K′+k+j}; the periods are strictly increasing in the volume index, so the two requests have a common tail as sets of volumes. With the witness in the proof of `dyadic_request` (p(k) = L·2^{K+k} − (M+1), K = M+1 in both cases) the request for 2ʲL is k ↦ p(k+j). On each row the recurrence carries the seed from L to 2L (44/45² < 1/45). This gives equal limits only once convergence along the whole class is known; it does not identify separately selected refinements beforehand. | Arithmetic in the chain. | `R25/PeriodArithmetic.lean:7–31` and `O10/ExistencePeriods.lean:34–85` read; the tail relation computed by hand. |

**Group IV. Across bare-coupling trajectories. A stronger goal than the program's; relevant only if a counterpart of N3's Theorem 1.1 is intended.**

| Item | Statement | Status | Checked |
|---|---|---|---|
| IV.1 | A common calibration with ultraviolet and infrared control. In N3: susceptibility and second-moment length (Lemma 14.5, Prop. 14.6). The literal prescription fails for the trace field Θ of clause P4: with a two-point function of order r⁻⁸/log²(1/r), the radial integrals ∫₀ r⁻⁵/log²(1/r) dr and ∫₀ r⁻³/log²(1/r) dr diverge. This does not exclude another field, or a normalization at positive physical separation. | Open. | The two integrals, by hand, from clause P4 of 01-WHAT-OPENAI-PROVED.md. |
| IV.2 | Convergence and matching uniformly over a class of bare trajectories that covers the permitted ones, with seed or volume control uniform over the class. In N3: Prop. 12.3, Lemma 12.2, Prop. 12.5, Lemma 13.4. | Open; availability undetermined. | N3 side checked. `LEAN2:lean/YM/RG/History.lean:211–231` read: running bounds and an equal terminal value, no admission for offsets and no sensitivity estimate. |
| IV.3 | Identification of all the normalized limits. In N3: two exact scale relations on one family, positive scales, continuity and enough overlap to make the periods global (Prop. 15.1, Lemma 15.2). A second blocking map alone does not give these. The alternative of the first version, a monotonicity statement for the tuning, is withdrawn: uniqueness of the tuned value at each depth would leave the other sequences of bare couplings untouched. | Open. | N3 side checked (§3.9). |

Other actions, boundary conditions, contact terms and operator schemes each need a comparison statement of their own; N3 does not address them.

Concordance with the first version. F1 is I.1 and is not missing. F2 is I.2. F3 is I.3. F4 is I.4. C1 is II.2. C2 is II.3, of which the trace part is available. C3 is II.4, of which the part along the selected order is available. C4 is II.5. C5 is III.1; it is not missing and does not depend on C1–C4. C6 is III.3. C7, C8, C9 are IV.1, IV.2, IV.3 and belong to the stronger goal.

#### (d) What is in the chain, what transfers, what is open

- In the chain already: I.1, II.1, III.1 (to be exposed by a wrapper), the arithmetic of III.3.
- Direct transfers on paper: I.2; the first half of II.5.
- Ports of unverified difficulty: II.3, II.4.
- Open, with availability undetermined or new input needed: I.3, I.4, II.2, III.2. Of these II.2 is the statement on which the program's uniqueness target turns.
- Open and outside the program's target: IV.1–IV.3.

The seed is the hypothesis throughout and is not on these lists.

A remark on the conditional gap, corrected. Gaps in the sectors alone would give neither one phase nor convergence; the note YM-R08 has finite-dimensional examples of both failures (a unique vacuum and a uniform gap at every finite stage with non-convergent expectations; a constant mixture that converges and has a two-point character space). The chain of YM-O10 proves more than gaps in the sectors: it proves the scalar-centered estimate on the mixed table, and with it one phase in each limit to which the premise applies. What it does not contain is any relation between the limits returned for different requests.

### 3.13 Consolidated GAP list (revised)

1. GAP (§2): the proof of Proposition 2.1 was not read; uniqueness of the periodic state at fixed coupling rests on it.
2. GAP (§§5–7, 9): Theorem 5.1, Proposition 9.1, Corollary 7.5 and the proof of Proposition 7.1 were not read. The proofs of Propositions 6.2, 6.3, 9.3 and of Corollary 9.2 were read but not checked; they rest on the unread results. All of these statements are used as given.
3. GAP (§8): bounded measurable observables and density of centered local vectors accepted as stated.
4. GAP (§10): alignment of grids across depths accepted as stated.
5. GAP (§12): the exponents 1.05 and 1.01 and the raw-list comparison (12.9) not traced to §5.
6. Closed in the revision (§15): continuity of the extended families in Lemma 15.2; see §3.9.3.
7. GAP (N3, non-claim 5): I found no rate in the cutoff for the Schwinger functions; I did not search §§9–10 exhaustively for one.
8. Closed in the revision (mixed boxes): the bounds are `b0`–`b3` in `R56/BoxRules.lean`; see §3.12(0).
9. GAP (Yang–Mills, I.3 and II.2): how β(N,p) and the insertions depend on p. The files read assert no control; the rest of `LEAN2` was not searched.
10. GAP (Yang–Mills, II.3): whether the estimates for observables extend to rectangular tori.
11. GAP (Yang–Mills, group IV): whether the Wilson renormalization group has a sensitivity estimate of the form (12.8) and a second exact scale relation.
12. Closed in the revision (YM-O10): how the chain passes the finite-volume estimate to the limit; see §3.12(0).
13. GAP (Yang–Mills, III.1): the composition of §3.12(0) was matched by reading and not compiled; no declaration states the one-point conclusion.
14. GAP (Yang–Mills, I.1 and I.2): an operator-level statement of s ≤ e^p − 1 and of (8.10) for the Wilson transfer operator was not looked for.
15. GAP (Lean reading): the definitions `fourClose`, `nativeFour`, `Brick`, `stem`, `wilson_sample_margin`, `torus_positive`, `RectanglesAtScale` beyond its text at `R48/SelectedRows.lean:21–28`, and the fields of `Spec.Final` were not unfolded.
16. GAP (Yang–Mills, II.5): continuity of the correlations on the separated domain was not looked up.

## 4. Not done / not checked

- No proof of N3 was checked beyond the elementary algebra of Lemma 8.2, the identities (8.7), Proposition 8.3 and (8.10), and a line-by-line reading of Lemma 15.2. Everything else is **source-claims**. N3 has no kernel check (03-MASS-GAP-STRATEGY.md §3).
- Sections 3–5 of N3 were not read. Of §§2, 6, 7 and 9 only the parts named in §3.3.4, §3.4 and the consolidated list were read. Section 11.3 (Proposition 11.5, the fourth cumulant) was not read. N2 was not opened; the locators `\Rref` were not followed.
- The figures of N3 were read only as LaTeX source. The PDF was used through `pdftotext` for numbering; no page was inspected visually.
- Lean. For the first version no Lean file was opened. For the revision the files listed in §3.0 were opened and their statements read; the proof terms were read where a finding concerned them. Nothing was compiled, and no audit was rerun; the label kernel-checked rests on the audit files. Definitions not unfolded are listed in §3.13, item 15.
- The composition that gives one phase in each selected limit (§3.12(0)) is not a declaration. I did not write or compile a wrapper.
- I did not search `LEAN2` beyond the six files listed in §3.0 (and two `grep` searches, for the definition of `UniqueHeat` and for that of the fused order) for statements that relate two volumes, control β(N,p) in p, or bound observables on rectangular tori. The entries "missing" in §3.12(c) mean: not asserted by anything I read, and not found by the reviewer.
- The revised analysis of §3.12 has not been reviewed.
- The review also covers YM-R06 (its part B); I did not read part B.

## 5. Questions for the strategist

1. III.1 is one short declaration away from being kernel-checked: `Subsingleton F.α.space.X` under the rectangle premise, by `source_gap_from_rectangles`, `centered_from_source_integrals`, `cutoff_unique_heat` and `spectrum_subsingleton`, and then its public form for `Character`. Should a formalization packet add it to the theorems of YM-O10? It would settle non-claim 3 conditionally on the seed, for each limit.
2. II.2 is the statement on which the program's uniqueness target turns, and its availability is undetermined. A reading packet on the part of `LEAN2` that defines the tuning and the insertions as functions of the volume index would say whether a comparison of rows is within reach or is a new problem.
3. The description of M4 in 03-MASS-GAP-STRATEGY.md §4 ("remove the subsequence and collapse the phases", template N3 §§12–15) should be split: the collapse of the phases is in the chain under the seed (III.1); the removal of the subsequence is II.2–II.5 and III.2; N3 §§12–15 is the template for a different and stronger goal (group IV).
4. I.2 remains a possible first formal statement about volumes (periodic expectations of bounded gauge-invariant observables converge along a dyadic class at one coupling and mesh under the seed). It does not apply to the tuned family (I.3). Is it wanted?

## 6. Review by Codex and what was changed

The review is [YM-R04-R06-codex-review.md](YM-R04-R06-codex-review.md), part A, findings 1–16. For each finding I checked the claim against the source it cites before deciding. No finding was rejected.

1. Confirmed by the review; accepted. Changed: the capitalization of the quotation in §3.7.2 (`N3:sections/volume.tex:219`).
2. Confirmed by the review; accepted. No change.
3. Overstatement; accepted. Checked against `N3:sections/trace.tex:33–52`, 307–344, 346–412. Changed: Result 1; a new paragraph "Which tests each conclusion uses" in §3.3.2; the heading and first sentence of §3.3.3(a); rows 1 and 2 of §3.11; rows 1, 2, 4, 5, 7 and 11 of §3.12(a).
4. Confirmed with a correction of wording; accepted. Changed: §3.10 now says that uniqueness of the shooting value is not asserted, instead of saying that the value is not unique.
5. Confirmed by the review; accepted. Changed: the gap recorded in §3.9.3 is closed with the review's argument, which I checked; item 6 of §3.13.
6. Overstatement; accepted. Checked against `N3:sections/os.tex:121–135`, 206–207 and `N3:sections/continuum.tex:317–343`. Changed: Results 3 and 8; a new paragraph at the end of §3.10; the closing sentences of §3.12(a).
7. Error; accepted. Checked the statements at `O10/ExistenceBand.lean:57–61`, 175–211, `O10/ExistencePeriods.lean:34–102`, `O10/SeedForms.lean:22–56`, `O10/GapForm.lean:97–172`, `O10/PublicBand.lean:25–45`, `R56/WilsonSeedBand.lean:11–48`. Changed: Result 7; the new part (0) of §3.12; rows 6 and 9 of §3.12(b); the remark at the end of §3.12(d).
8. Error; accepted. Checked `R56/BoxRules.lean:54`, 78, 96–100, 209–237, `R56/WilsonRecursion.lean:96–108`, `R56/WilsonDyadic.lean:28–48`, and the geometry by hand. Changed: the old item F1 is withdrawn as a missing statement; §3.12(0) "The mixed boxes"; row 2 of §3.12(b); item I.1; item 8 of §3.13. Not verified: an operator-level statement of the excited-trace bound for the Wilson transfer operator (item 14 of §3.13).
9. Confirmed by the review; accepted. No change of substance; the item is now I.2.
10. Gap; accepted. Checked `LEAN2:lean/YangMills/WilsonLattice.lean:35–46`, `LEAN2:lean/YM/RG/History.lean:214–231`, `O10/ExistenceBand.lean:200–211`, and the change-of-measure bound by hand. Changed: item I.3 now requires a seed at the fixed mesh, includes the change of insertion, and states the all-pairs or summable requirement.
11. Gap; accepted. Changed: item I.4 no longer identifies the missing mixing estimate with M3; it says that the estimate is stronger than the seed and that seeds on an octave still need bridges between classes.
12. Gap; accepted, with the review's corrections to C2 and C3. Checked `R44/Simultaneous.lean:27–38`, `R48/SelectedRows.lean:21–43`, `R48/Rows.lean:12–32`, `LEAN2:lean/YangMills/WilsonLattice.lean:54–77`, `LEAN2:lean/YangMills/Existence.lean:20–46`. Changed: items II.2–II.5; §3.12(0) "The comparison inside one row"; row 8 of §3.12(b). Not verified: the remark that a direct comparison of the fixed-volume limits could bypass the intermediate boxes; the continuity used in II.5.
13. Error; accepted. Checked the statements of `source_gap_from_rectangles`, `centered_from_source_integrals`, `cutoff_unique_heat`, `spectrum_subsingleton`, `selected_words_of_unique`, the proof of `boundary_band_from_mixed_words`, the call in `O09/FinalBand.lean:23–29`, and `Character := F.α.space.X` at `LEAN2`. Changed: the old item C5 is withdrawn as missing; Result 7; §3.12(0); row 9 of §3.12(b); item III.1; §3.11, closing paragraph; item 12 of §3.13. One reservation, which is about a label and not about the finding: the label table of the review calls its result 2 kernel-checked, while the one-point conclusion for a selected limit has no declaration; here it is labeled conjectured until a wrapper is compiled (item 13 of §3.13, question 1 of §5).
14. Gap; accepted. Checked `R25/PeriodArithmetic.lean:7–31` and `O10/ExistencePeriods.lean:34–85`. Changed: item III.3 states the tail relation and that it gives equal limits only once convergence along the class is known.
15. Overstatement; accepted. Checked 03-MASS-GAP-STRATEGY.md §1 and `N3:sections/introduction.tex:61–87`. Changed: the old items C7–C9 are group IV, marked as a stronger goal than the program's; IV.1 is restricted to the literal prescription for the field Θ; the monotonicity alternative of the old C9 is withdrawn; Result 7; row 10–16 of §3.12(b).
16. Gap; accepted as the starting point of §3.12(c). Each item there carries a statement of what I checked.
