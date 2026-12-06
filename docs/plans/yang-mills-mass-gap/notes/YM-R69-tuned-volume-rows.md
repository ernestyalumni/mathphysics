# YM-R69 — Rows of one separated word at two actual tunings: the three-term telescope, the coupling response, and a soluble control

- Author: Claude Opus 5.5 subagent (session `claude-opus55-r69`), for the PI's request R-5 (local tracker item 36).
- Date: December 6, 2026. Base: the revised R04 digest (`notes/YM-R04-n3-gap-and-uniqueness.md`), target §3.12(c) item II.2.
- Sources: `LEAN2` = `yang-mills-group/OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317`, Lean files under `lean/`; citations `LEAN2:<path>:<lines>` name lines of that file at that pin. Files of this repository under `ledger/evidence/` are cited as `R56/BoxRules.lean:<lines>` and so on, as in R04 §3.0.
- Status: complete deliverable (first report at the previous commit of this branch, then the soluble control of §3.10). Not reviewed.

## 1. Result

1. **Exact telescope.** For the separated word W of §3.2 and two suitable volumes p < q, the full-cutoff rows satisfy A_p − A_q = lim_N (V_N + B_N + I_N): V_N changes the torus at the fixed tuning (β_{N,p}, insertions of p); B_N changes the bare coupling from β_{N,p} to β_{N,q} on the torus of q with the insertions of p held fixed; I_N changes the insertions. The insertions of volume p are those of volume q with coefficient vector moved by M_{N,p,q} = T_{N,q}T_{N,p}^{−1} (T = the `terminal` readout maps), so I_N is exactly a difference of *tuned* moments of volume q. Only limsup bounds of the three terms are needed; none of the mixed quantities needs a continuum limit.
2. **Coupling response.** For the β-independent Wilson energy, β ↦ μ^β_Λ[F] is real-analytic on every finite torus and its derivative is the signed sum Σ_P Cov_β(F, w_P) over all 6|Λ| plaquettes, w_P = Re tr U_P/(n+1). The selected insertions exist only at the selected tunings, so no derivative in β of the observable is available; B_N and I_N are kept as finite differences. The best global bound, sd(F)·(|δβ|·|ΔE|)^{1/2}, grows with the number of plaquettes; only a local, uniform-in-N bound K on the integrated response can work.
3. **Volume at fixed tuning.** With N → ∞ taken first at fixed (p, q), the volume-dependent cutoff threshold of the seed is harmless: on the seed's dyadic class the four-axis doubling of the cube of p at coupling β_{N,p} has error at most Σ_{j=0}^{3} 4(e^{c_jA_k} − 1)(2Q_k^{(j)})^{1/2}, c_j = 1, 2.013, 4.08, 8.38, A_k = (44/45)^{2^k}/44, by a moment form of the torus–cylinder comparison proved here (Lemma V). The moments Q^{(j)} are reflected moments; by recursion they reduce to tuned reflected rows of the cube of p with at most 32 insertion points. A bound on those rows uniform along the class is the only volume input not in hand, apart from the standard transfer-matrix facts behind Lemma V, which were not checked in Lean (GAP, §3.7).
4. **Tuning.** The November data give |β_{N,p} − β_{N,q}| ≤ 2D_N with D_N = Σ_{m<N} drift_{m+1}, the same for all volumes, nondecreasing in N, not shown bounded; nothing relates T_{N,p} to T_{N,q}. The explicit missing estimate is summable tuning stability on the class: Σ_k (K̄σ_k + ‖A_{p_{k+1}}‖μ_k(2+μ_k)‖u‖²) < ∞ with σ_k = limsup_N |β_{N,p_k} − β_{N,p_{k+1}}| and μ_k = limsup_N ‖M_{N,p_k,p_{k+1}} − 1‖. In four dimensions a fixed offset of the bare coupling is (heuristically) a fixed change of the physical unit, so σ_k → 0 is needed and a common bare interval cannot suffice.
5. **Conditional statement.** Seed premise on 𝒟(L), the uniform reflected-row bound (Q̄), and summable tuning stability imply that the rows of every separated word are Cauchy along 𝒟(L); then every request inside 𝒟(L) yields the same separated correlations. One observable yields only its own value; one dyadic class does not reach requests outside it.
6. **Soluble control.** Two-dimensional U(1) Wilson theory on tori, computed exactly in Rust (§3.10): with κ_j = 2 + sin(log(j+2)) on the dyadic class P_j = 4·2^j, every row converges in the cutoff, the bare couplings κ_j/a² lie in one band of the public form, successive differences tend to zero, every limit has a unique vacuum and a gap, and the rows have the cluster set [1/36, 1/4]; the volume term vanishes, so the failure is in the tuning terms alone. The identity of item 2 is confirmed to 10^{−8}; the global bound grows like the inverse mesh while the true coupling term converges. A volume-dependent normalization Z_j = 2κ_j makes the control word constant while the theories still differ (Wilson loop): B and I can cancel, and one observable carries no identification.

## 2. Labels

| # | Label | Basis |
|---|---|---|
| 1 | **conjectured** (elementary algebra on paper; not formalized) | The objects are read at `LEAN2` (§3.1); the decomposition and the identity O_{N,p}(v) = O_{N,q}(M v) follow from the definitions unfolded in §3.1, §3.4, §3.5. |
| 2 | **conjectured** (standard identity written out, §3.6) | Differentiation of a ratio of entire functions of β on a compact configuration space. |
| 3 | **conjectured** (paper proof of Lemma V, §3.7; transfer-matrix facts assumed, not checked in Lean) | The cost bounds used are local steps of kernel-checked proofs (`R56/BoxRules.lean:209–237`, `R56/WilsonDyadic.lean:30–32`), statements read; the seed premise is read at `O10/ExistenceBand.lean:200–211`. |
| 4 | **source-claims** for the bound 2D_N (derived from the fields of `History.Selected` read at `LEAN2`); **conjectured** for what is missing; the four-dimensional scale statement is a heuristic (asymptotic scaling, from memory, unverified). | §3.9. |
| 5 | **conjectured** | §3.8, §3.11. |
| 6 | **reproduced** for the computed numbers (exact formulas, two independent methods for the transforms, the character formula checked against a direct integral, evidence `ledger/evidence/YM-R69/control.txt`); the joint law of the plaquette angles and the cluster set of κ_j are elementary arguments written in §3.10 (**conjectured** by the README standard, as natural-language proofs). | §3.10. |

## 3. Evidence

### 3.0 Commands

All reading was done with the Read tool or with `sed -n`, `grep -n` on the pinned checkout; `git -C <LEAN2 checkout> rev-parse HEAD` printed `c1bb5a5566b2bad9d593980d470439f815895317`. Nothing was compiled for §§3.1–3.9; no Lean was run.

The control of §3.10, from `ledger/evidence/YM-R69`:

    ./run.sh <private target directory>     # cargo build --offline --release; runs the binary; writes control.txt

Output `control.txt`, 133 lines, SHA-256 `94936fff6bd93a2769d592d1d97a1e6c7a6895d15388451d454eb98fe16337f8`; wall time 4.2 s on one core. Decisive lines: "[1] worst relative difference: rho 1.099e-13, u_hat 1.804e-12"; "[2] worst relative difference: 9.226e-11"; "[3] worst relative difference: 9.664e-9"; in [6] the rows "1000000    1.154718e-8   0.2500000000   0.0277777778   0.896003"; in [7] "729   +5.977668389887701e-3   3.814615589283216e1   5.232669e-2".

### 3.1 The objects at the pin

- **Law.** `wilsonLaw g l β haar` is the product Haar prior with density exp(−β·`wilsonEnergy`)/normalization on the cubic torus `Site l = Axis → ZMod l` (`LEAN2:lean/YangMills/WilsonLattice.lean:11`, 25–33); `wilsonEnergy U = Σ_{(x,i<j)} (1 − Re tr U_P/(n+1))` (lines 25–27). The kernel does not depend on β. The native form is the same: `bare β U = exp(−β·energy U)`, `law`, `moment` (`LEAN2:lean/YM/Wilson/Law.lean:58`, 74, 87, 99).
- **Family.** `WilsonFamily` has `beta : ℕ → ℕ → ℝ` and `insertion (N p : ℕ) : Token → Site (period p * denominator N) → Configuration → ℂ` (`LEAN2:lean/YangMills/WilsonLattice.lean:35–46`). `finiteMoment`, `place`, `suitable`, `smear` and `Converges` at lines 50–77: `smear N p v t = a_N^{4n} Σ_x t(place x)·finiteMoment N p v x`, with `place N p y = a_N·valMinAbs(y)` (the centered representative), and `Converges` asks, for every word, a row whose entry p is the full mesh limit for every suitable p and which converges along the chosen volume order.
- **Fixed-period point values.** `FixedPointReturns.tested` (`LEAN2:lean/YangMills/FiniteVolume.lean:33–42`): for every period m, every word and every suitable separated test, `smear N m v t → ∫ t·periodValue F m v`. So the row entry A_p is defined for every suitable p, not only along the order.
- **Public tuning constraints.** `WilsonTrajectory.bare`: one reference value with β(0,p) = reference for all p and β(N,p) ∈ [center_N/2, 2·center_N], center_N = reference + 2·oneLoop·log den(N) (`LEAN2:lean/YangMills/CutoffTrajectory.lean:24–39`). `WilsonData.running`: β(N,p)/log(1/a_N) → 2·oneLoop uniformly in p (`LEAN2:lean/YangMills/LatticeFields.lean:53–54`). `WilsonRegularity.localSupport`: one finite stencil per token for all N, p (`LEAN2:lean/YangMills/CorrelationHierarchy.lean:19–22`).
- **The selected run.** `YangMills.jointExistence` takes `R := YM.Independent.fundedRun …` and the family `wilsonFamily R.family`, and chooses the hierarchy for each request with `.choose` (`LEAN2:lean/Comparators/Existence/Solution.lean:32–74`); `fundedRun` is `(constructionRun hG hb).choose` (`LEAN2:lean/YM/Independent/ConstructionRun.lean:14–31`). The public statement says: "Volume uniqueness is not part of the statement" (`LEAN2:lean/YangMills/WilsonProof/NativeSupport/WilsonExistence.lean:8–9`).
- **Bare coupling of the run.** `wilsonFamily C` sets `beta := C.beta` and `insertion N p v x := C.seen v x` (`LEAN2:lean/YangMills/PerturbativeMatching/NativeLattice.lean:12–22`); `Family.beta N p := C.path.β N p N`, the finest-level scalar of the history of the pair (N,p) (`LEAN2:lean/YM/Source/Construction.lean:38`). `History` has one represented history `rep N p m` for every N, p and level m ≤ N (`LEAN2:lean/YM/RG/History.lean:195–202`). `Selected` (lines 225–231) requires: path data shared across periods at equal (N, m); at m = N the represented density is the bare Wilson density at β(N,p,N) (`starts`); exact push-forward steps with the drift bound |β(N,p,m+1) − β(N,p,m) − slope·log block_m| ≤ drift(params(m+1)) (`Transfer`, lines 214–218); `reaches`: β(N,p,0) = bar for every N, p; and `Running`. The file says that β is "the actual scalar in the represented base … Not a number associated to the measure independently … Does not require uniqueness" (lines 17–23).
- **Insertions of the run.** `Family.O N p v = (factory d N p).cylinder (localSection d) v` (`LEAN2:lean/YM/Source/Construction.lean:42`), `seen` = `O` (`LEAN2:lean/YM/Extraction/LatticeFamily.lean:26`). `TransferData` carries `entries` and a linear equivalence `terminal` of the coefficient space (`LEAN2:lean/YM/Source/Insertion.lean:73–75`); `initial C H N p v o = (a_N^d)^{−1} • C.places (F.scaled(threshold_N^{−1}) v) o` and `cylinder v = initial (terminal.symm v)` (lines 77–87). `Based` (lines 89–114) fixes the normalization: `bare_coord`, `encode` at level N and `reads : (entries r v).x = terminal v` at the reference level r = ref d, the coefficient read in "one choice of exact inserted-density representation" (lines 7–14). `SectionData.places c o U = evaluate c (expandAt o U)`, a polynomial in the link entries of a fixed stencil, linear in c (`LEAN2:lean/YM/Source/Local.lean:97–108`). The schedule: `side m p = period p * denominator m`, `a m = 1/denominator m`, `scale m = log(1/a m)` (`LEAN2:lean/YM/Lattice/Scale.lean:60`, 92, 108); `hatBeta m = bar + slope·scale m` and `threshold m` depend on m only (`LEAN2:lean/YM/RG/History.lean:70–74`).

Consequence used below. Write ι_N(w)(x) for the bare local field `initial` with coefficient w at x. It depends on N (through a_N and threshold_N) and not on p, apart from the torus on which the stencil is read. Hence

  O_{N,p}(⟨d,v⟩) = ι_N(T_{N,p}^{−1} v), with T_{N,p} := `(factory d N p).terminal`.

The bare coupling and the normalization of every insertion are fixed separately for each pair (N, p), by conditions on represented coefficients at the unit level (β(N,p,0) = bar) and at the reference level ref d (`reads`), neither of which is stated to be unique.

### 3.2 The observable and its row

Fix a grade d and a coefficient u ∈ Coeff(d) not proportional to the unit vector, so the token τ = ⟨d, u⟩ is not the unit (the unit word has constant rows ∫t and is excluded). Fix real f, g ∈ C_c^∞(ℝ⁴) with supp f ⊂ {x_3 ∈ (−3,−1), |x_0|,|x_1|,|x_2| < 1} and supp g ⊂ {x_3 ∈ (1,3), |x_0|,|x_1|,|x_2| < 1}, the time axis being `timeAxis = Fin.last 3` (`LEAN2:lean/YangMills/Geometry.lean:53`). The test t = f ⊗ g is supported in the open set `separated 2` (its two points are at distance at least 2; `LEAN2:lean/YangMills/Geometry.lean:59–73`), and it is suitable for every p with period(p) > 6. The word is W = ((τ, τ), t): gauge invariant (`WilsonRegularity.invariant`), nonconstant, separated, with the common token τ for all volumes and the physical normalization of `Based`. Its full-cutoff row is

  A_p := lim_{N→∞} smear N p (τ,τ) t = lim_N a_N^8 Σ_{x_1,x_2 ∈ Λ_{N,p}} f(a_N x_1) g(a_N x_2) μ^{β_{N,p}}_{Λ_{N,p}}[O_{N,p}(τ)(x_1) O_{N,p}(τ)(x_2)],

Λ_{N,p} the torus of side period(p)·den(N). The limit exists for every suitable p (`FixedPointReturns.tested`). Every argument below applies unchanged to any separated word with finitely many slots.

### 3.3 Limiting order, domains, identification

- **Order.** N → ∞ at fixed p (the row), then p → ∞ (`Converges`, `ContinuumLimit.smeared`, `LEAN2:lean/YangMills/Existence.lean:23`). For a comparison of A_p and A_q the cutoff is removed at fixed (p, q): every estimate is needed only for N ≥ N_0(p,q). In particular a seed premise whose cutoff threshold depends on the volume (`O10/ExistenceBand.lean:205–209`) is sufficient for this order; R04 I.3's concern applies to fixed-mesh volume limits, not to row comparisons.
- **Identification map.** Tokens are one type for all (N, p) (`Token := C.book.Token`); tests are fixed functions on ℝ⁴, read on each torus through the centered representative `place`; field normalization is `Based` at the fixed reference level ref d, whose mesh a_{ref d} does not depend on p. Different volumes are thus compared token by token and test by test, with no rescaling.
- **Domains of the mixed quantities.** For q > p and N ≥ ref d, the insertion of tuning p, transplanted to Λ_{N,q}, is the same polynomial in the links of the same stencil (§3.1); `Makes.places` (`LEAN2:lean/YM/Source/Construction.lean:50–51`) gives non-wrapping on Λ_{N,p}, hence on the larger Λ_{N,q}. Each mixed expectation below is a finite integral of a continuous function on a compact group, so it is defined for every N, every coupling and every cubic torus. What is not justified is any limit N → ∞ of a mixed quantity: `tested` applies to the diagonal tuning only. Rectangular tori, used in §3.7, are outside the public type `Site l` (cubic only); they occur in this program's `logBox` (`R56/WilsonRecursion.lean:32–33`), and the insertions transplant to them in the same way.

### 3.4 The exact three-term decomposition

For a cubic torus Λ_{N,q}, a coupling s and a linear map X of Coeff(d), put

  Φ_N(q, s, X)[w_1, w_2] := a_N^8 Σ_{x_1,x_2 ∈ Λ_{N,q}} f(a_N x_1) g(a_N x_2) μ^s_{Λ_{N,q}}[ι_N(Xw_1)(x_1) ι_N(Xw_2)(x_2)],

bilinear in (w_1, w_2). With X_p := T_{N,p}^{−1} and β_p := β_{N,p}, smear N p (τ,τ) t = Φ_N(p, β_p, X_p)[u,u], and identically in N

  Φ_N(p,β_p,X_p) − Φ_N(q,β_q,X_q) = V_N + B_N + I_N,
  V_N := Φ_N(p,β_p,X_p) − Φ_N(q,β_p,X_p)   (volume, fixed tuning),
  B_N := Φ_N(q,β_p,X_p) − Φ_N(q,β_q,X_p)   (bare coupling, fixed torus and insertion),
  I_N := Φ_N(q,β_q,X_p) − Φ_N(q,β_q,X_q)   (insertion and counterterms, fixed torus and coupling),

all evaluated at [u,u]. Since A_p − A_q = lim_N(V_N + B_N + I_N),

  |A_p − A_q| ≤ limsup_N |V_N| + limsup_N |B_N| + limsup_N |I_N|.   (3.4.1)

### 3.5 The insertion term

By linearity of ι_N, X_p w = X_q(M w) with M = M_{N,p,q} := X_q^{−1}X_p = T_{N,q}T_{N,p}^{−1}; the scalars a_N^{−d} and threshold_N cancel because they do not depend on the volume. Hence Φ_N(q,β_q,X_p)[u,u] = S_N(q)[Mu,Mu] with S_N(q)[w_1,w_2] := smear N q (⟨d,w_1⟩,⟨d,w_2⟩) t, the *tuned* smeared moment of volume q, and

  I_N = S_N(q)[(M−1)u, Mu] + S_N(q)[u, (M−1)u].

Each S_N(q)[w_1,w_2] converges as N → ∞ to the tuned row A_q[w_1,w_2] (every pair of coefficient vectors is a pair of tokens). Coeff(d) is finite-dimensional, so for any norm, ‖S_N(q)‖ → ‖A_q‖ (bilinear-form norms), and

  limsup_N |I_N| ≤ ‖A_q‖ μ(p,q)(2 + μ(p,q)) ‖u‖²,  μ(p,q) := limsup_N ‖T_{N,q}T_{N,p}^{−1} − 1‖.   (3.5.1)

If M_{N,p,q} → M_{pq}, then lim_N I_N = A_q[M_{pq}u, M_{pq}u] − A_q[u,u] exactly. The insertion term is thus controlled by one finite-dimensional matrix per pair of volumes, the relative readout map, and by tuned rows of the larger volume. Mixing with the unit and with lower grades is included (M acts on all of Coeff(d)). Nothing read at `LEAN2` relates T_{N,p} to T_{N,q}; the bounds `back` and `front` of `Based` (`LEAN2:lean/YM/Source/Insertion.lean:95–99`) control growth along one history.

### 3.6 The coupling term: signed covariance response

Fix the torus Λ = Λ_{N,q} and the function F(U) := a_N^8 Σ f(a_N x_1) g(a_N x_2) ι_N(X_p u)(x_1)(U) ι_N(X_p u)(x_2)(U), which does not depend on the coupling. Put E := `wilsonEnergy` = Σ_P (1 − w_P), w_P := Re tr U_P/(n+1) ∈ [−1,1], over the 6|Λ| plaquettes (`Directions` has six elements). Z(s) = ∫ e^{−sE} dU is entire in s and positive on ℝ, and so is ∫ F e^{−sE} dU; hence h(s) := μ^s_Λ[F] is real-analytic on ℝ with

  h′(s) = −Cov_s(F, E) = Σ_P Cov_s(F, w_P),   B_N = ∫_{β_q}^{β_p} Σ_P Cov_s(F, w_P) ds.   (3.6.1)

The sign: raising s raises the weight of ordered plaquettes, and F responds through its connected correlation with each plaquette. If the observable depends on the coupling, F = F_s, then h′(s) = μ^s[∂_sF_s] + Σ_P Cov_s(F_s, w_P). For the construction no such function exists: the insertions are defined only at the selected tunings (N, p), through `terminal` of the history selected at β_{N,p}, and no declaration read gives a history or a readout map at another coupling. This is why the coupling change and the insertion change are separated as finite differences B_N and I_N.

**The global bound fails.** By Cauchy–Schwarz and Var_s(E) = −(d/ds)μ^s[E],

  |B_N| ≤ sup_s sd_s(F) · (|β_p − β_q| · |μ^{β_q}[E] − μ^{β_p}[E]|)^{1/2},

and μ[E] is a sum of 6|Λ| terms in [0,2], so the bound grows like |Λ_{N,q}|^{1/2} = (period(q)·den(N))² unless the per-plaquette energy difference vanishes faster than |Λ|^{−1}. The same computation for the relative entropy, ≈ (δβ)²Var(E)/2, shows that the bare laws at two fixed different couplings on Λ_{N,q} become asymptotically singular as N → ∞ whenever the specific heat per plaquette is not o(|Λ|^{−1}(δβ)^{−2}). No change of measure on the whole torus can therefore exploit a common bare interval.

**The local requirement.** What (3.6.1) needs is

  K_N(p,q) := sup_{s between β_p and β_q} |Σ_{P ⊂ Λ_{N,q}} Cov^{Λ_{N,q}}_s(F, w_P)|,  K̄ := sup_{p<q in the class} limsup_N K_N(p,q) < ∞,   (3.6.2)

and then limsup_N|B_N| ≤ K̄·σ(p,q) with σ(p,q) := limsup_N |β_{N,p} − β_{N,q}|. K splits into plaquettes near the supports of f and g (contact terms of the mis-tuned insertion: ultraviolet) and distant plaquettes (decay of the connected correlation between the bilocal F and the action density, integrable in four dimensions uniformly in N and volume: infrared). Neither part is stated in the chain.

**Size of the response (heuristic).** By `WilsonData.running`, β ≈ slope·log(1/a) with slope = 2·oneLoop. Under asymptotic scaling (from memory, unverified) a change δ of the bare coupling at fixed mesh multiplies the physical length unit by e^{δ/slope}(1 + O(δ/β)), while the change of the renormalization of a composite field is O(δ/β). So for a word that is not dilation invariant, K is of order slope^{−1}·|D A| ≠ 0, with D the dilation generator acting on tests and engineering dimensions. Then limsup_N|B_N| is of order σ(p,q)/slope, and B-control requires σ → 0 (or Σσ_k < ∞), not merely a bounded common interval. The two-dimensional control of §3.10 shows the same mechanism exactly.

### 3.7 The volume term at fixed tuning

**Lemma V (moment form of the torus–cylinder comparison).** Let B be a box (torus with sides n_0, …, n_3), s ≥ 0, i an axis, and let T be the transfer operator in direction i at coupling s: positive, self-adjoint, trace class, top eigenvalue λ_0 simple with eigenvector Ω, eigenpairs (λ_k, φ_k). Put s(n) := Σ_{k≥1}(λ_k/λ_0)^n, so Tr Tⁿ = λ_0ⁿ(1 + s(n)). Let H be a function of the links in a slab of width w in direction i, A_H its slab operator, and E_B[H] = Tr(T^{n_i−w}A_H)/Tr T^{n_i}, E_∞[H] := ⟨Ω, A_HΩ⟩/λ_0^w. Let B′ have the same cross-section and length n′ = m + 2w ≤ 2n_i in direction i, and Q_i(H;B′) := Tr(A_H^*T^mA_H)/Tr T^{n′} ≥ 0, the reflected moment (by reflection positivity A_H^* is the slab operator of the reflected conjugate of H, so Q_i is the expectation on B′ of H times its mirror image across a plane at distance zero from the slab; with a margin inside the slab the two supports are disjoint). Then

  |E_B[H] − E_∞[H]| ≤ (s(n_i) + s(2n_i − n′)^{1/2}) ((1 + s(n′)) Q_i(H;B′))^{1/2}.

*Proof.* E_B[H] = (E_∞[H] + R)/(1 + s(n_i)) with R = λ_0^{−n_i} Tr(P T^{n_i−w}A_H), P the projection off Ω. Hilbert–Schmidt Cauchy–Schwarz: |Tr(P T^{n_i−w−m/2} · T^{m/2}A_H)| ≤ (Σ_{k≥1}λ_k^{2n_i−n′})^{1/2}(Tr A_H^*T^mA_H)^{1/2}, so |R| ≤ s(2n_i−n′)^{1/2}((1+s(n′))Q)^{1/2}. And |⟨Ω,A_HΩ⟩| = λ_0^{−m/2}|⟨Ω, T^{m/2}A_HΩ⟩| ≤ λ_0^{−m/2}⟨Ω, A_H^*T^mA_HΩ⟩^{1/2} ≤ λ_0^{−m/2}(Tr A_H^*T^mA_H)^{1/2}, so |E_∞[H]| ≤ ((1+s(n′))Q)^{1/2}. Finally |E_B − E_∞| ≤ |R| + s(n_i)|E_∞|. ∎

Applied to B_j (the cube of side P = period(p) doubled in j axes) and B_{j+1} = B_j doubled in axis i, with B′ = B_j, n′ = P·den(N), and s ≤ s^{1/2} ≤ 1, s decreasing:

  |E_{B_j}[H] − E_{B_{j+1}}[H]| ≤ 4 s(n′)^{1/2} (2 Q_i(H;B_j))^{1/2}.   (3.7.1)

**From costs to excited traces.** Fix the cross-section of B_j and write c(n) := 2 log Z(n) − log Z(2n) for the `sideCost` in direction i at length n; since λ_0 cancels, c(n) = log γ(s(n), s(2n)) with γ(s,s′) = (1+s)²/(1+s′), and s(2n) ≤ s(n)², so c(n) ≥ log g(s(n)), g(s) := (1+s)²/(1+s²). The function g increases from 1 to 2 on [0,1] and decreases to 1 on [1,∞); a small cost alone therefore does not force s(n) small. Two further facts close this. (a) Along the chain n, 2n, 4n, … at the fixed cross-section, `native_costs` (`R56/WilsonRecursion.lean:96–101`, any box, any β ≥ 0) gives c(2n) ≤ (5/8)c(n)² when c(n) ≤ 3/16 and c(2n) ≤ (29/50)c(n)² when c(n) ≤ 1/9, so from c(n) ≤ 3/16 all later costs are at most c(n) and tend to zero. (b) s(2^r n) tends to the multiplicity of λ_0 minus one, d_0, and c(2^r n) then tends to log(1 + d_0), so d_0 = 0. Let κ′ := c(n) ≤ 3/16 < log 2 and let 0 < s_− < 1 < s_+ be the roots of g = e^{κ′}. Every s(2^r n) lies in [0, s_−] ∪ [s_+, ∞), and the sequence ends in [0, s_−]; a step from s(2^r n) ≥ s_+ to s(2^{r+1}n) ≤ s_− would give c(2^r n) ≥ 2 log(1+s_+) − log(1+s_−) > 2 log 2 − log 2 > κ′, which is excluded. So s(n) ≤ s_− ≤ 1, and on [0,1] the inequality g(s) ≥ 1 + s gives s(n) ≤ e^{c(n)} − 1. With s(n′) ≤ s(n′/2)²: s(n′)^{1/2} ≤ s(n′/2) ≤ e^{cost} − 1, cost = `sideCost` of the box with length n′/2 = (P/2)·den(N) in direction i and the cross-section of B_j. That box is exactly the box of the bounds b0–b3: side m = P/2 in direction i and 2m or 4m in the others, j of them 4m (`R56/BoxRules.lean:51–54`, 78, 209–222). Its bound c_jA_k is at most 8.38/45 < 3/16, so (a) applies. With the seed at physical length L at coupling β_{N,p}, `dyadic_cost` (`R56/WilsonDyadic.lean:28–32`) and `native_costs` (`R56/WilsonRecursion.lean:96–101`) give cost ≤ c_jA_k at m = 2^kL, c_j = 1, 2.013, 4.08, 8.38. The seed premise for row p (`O10/ExistenceBand.lean:200–211`, periods 2·2^j·L, eventually in the volume and then in the cutoff) is a statement at exactly this coupling β_{N,p}; by §3.3 its cutoff threshold is harmless. Therefore, for p_k, p_{k+1} with period ratio 2 and the word treated as one slab observable in each axis,

  limsup_N |V_N(p_k,p_{k+1})| ≤ Σ_{j=0}^{3} 4(e^{c_jA_k} − 1)(2 Q̄_k^{(j)})^{1/2},  Q̄_k^{(j)} := limsup_N Q_{i_j}(W; B_j at tuning p_k).   (3.7.2)

Lemma V is applied with the slab of W in each axis widened by a margin of one physical unit on each side, so that W and its mirror image have disjoint supports; with the test of §3.2 this needs period(p) > 2(6 + 2) = 16, and the class below is restricted to such periods. The prefactors are doubly exponentially small and summable in k. For j = 0 the moment is a tuned four-point reflected row of the cube of p_k, which converges as N → ∞ (reflected tokens exist: `starToken`, `reflection`, `LEAN2:lean/YangMills/LatticeFields.lean:60–66`; signed moves, `Family.rotated`, `LEAN2:lean/YM/Source/Construction.lean:87–97`). For j ≥ 1 it lives on a rectangle; applying (3.7.1) to it in the axes already doubled reduces it, after at most three steps, to tuned reflected rows of the cube of p_k with at most 2·2⁴ = 32 insertion points, plus doubly exponentially small errors. If the period ratio of adjacent members is 2^r, the r doublings in between are on cubes at the same tuning and add r terms of the same form.

GAP: the transfer-matrix facts (positivity, trace class, simple top eigenvalue, slab operators, reflection positivity in every coordinate direction on rectangular tori) are standard for the Wilson action but were not checked against a Lean statement; R54 has positivity for finite samples (`graph_positive`, cited in R04 §3.12(b)), which I did not reopen.

Remaining volume input (Q̄): sup_k Q̄_k^{(·)} < ∞ for the finitely many reflected words generated from W. These are bounds on tuned rows uniformly along the class. The November extraction lemma `collect` takes, for each numerical demand, one compact set valid for all requested periods eventually in the mesh ("period bounds here uniform in p", `LEAN2:lean/YM/Extraction/Simultaneous.lean:36–44`); whether its demands include these reflected words, and whether the bounds hold off the requested periods, I did not determine.

### 3.8 Assembly on a named class

Class: 𝒟(L) := {p : period(p) = 2·2^j·L for some j} with period(p) large enough that W and its reflected words are suitable, enumerated increasingly as p_0 < p_1 < ⋯ (the periods of the seed theorem `jointExistence_band_from_uniform_seed`). Hypotheses:

- (S) the seed premise of that theorem along 𝒟(L) (eventually in k, then in N);
- (Q̄) the bound of §3.7;
- (T-β) Σ_k σ(p_k,p_{k+1}) < ∞, with (3.6.2) K̄ < ∞;
- (T-X) Σ_k μ(p_k,p_{k+1}) < ∞ and sup_k ‖A_{p_{k+1}}‖ < ∞ (tuned rows of the basis words).

Then by (3.4.1), (3.5.1), (3.6.2), (3.7.2), ε_k := limsup_N |Φ_N(p_k) − Φ_N(p_{k+1})| is summable, and |A_{p_j} − A_{p_k}| ≤ Σ_{i=j}^{k−1} ε_i for j < k: the rows of W are Cauchy on 𝒟(L). The all-pairs form sup_{i,j≥I}|A_{p_i} − A_{p_j}| → 0 follows in the same way from all-pairs versions of (T-β) and (T-X). ε_k → 0 alone is not enough (sin(log k), and §3.10).

The four hypotheses are of different kinds. (S) is the premise of the conditional theorems. (Q̄) is a uniform bound on tuned rows. (T-β) and (T-X) are statements about the tuning only, not about infrared physics of the observable: they ask that the shooting of the bare coupling and the readout normalization at volume p_{k+1} agree with those at volume p_k up to summable errors. In N3 the analog is automatic, because one bare coupling serves all tori (R04 §3.6.1); in the November construction each (N, p) is tuned separately (§3.1).

The sufficient conditions are not necessary: B_N and I_N can cancel (a change of coupling compensated by a change of normalization of one word; §3.10 has an exact instance), so what is needed is control of B_N + I_N; the separate conditions are the form in which a proof would be expected.

### 3.9 What the November data give for the tuning

From `Selected.reaches` (β(N,p,0) = bar), the drift bound in `Transfer` for every m < N, `scale_succ` and `scale_zero` (`LEAN2:lean/YM/Lattice/Scale.lean:115–117`), telescoping over m < N:

  |β_{N,p} − hatBeta(N)| ≤ D_N := Σ_{m<N} drift(params(m+1)),  hence |β_{N,p} − β_{N,q}| ≤ 2D_N for all p, q.

D_N does not depend on the volume; it is nondecreasing (`drift_ge`, `LEAN2:lean/YM/RG/History.lean:52`); `Fits.driftSmall` bounds each term by log(block_m)/J(m+1)² (line 105), which does not make the sum bounded without further information on the calendar. This is a common bare interval. It gives no σ(p,q) → 0, and by §3.6 (heuristically) an interval of fixed width corresponds to a range of physical units. `WilsonTrajectory.bare` gives a much wider interval. Nothing read relates T_{N,p} to T_{N,q}. Since the bare value at (N,p) is whatever the selected history at (N,p) carries, and the selection is by `choose`, (T-β) and (T-X) are statements about the actual selected run; whether that run has them is the subject of the complementary task R69b and is not determined here.

### 3.10 Soluble control: two-dimensional U(1) Wilson theory on tori

**Model and exact formula.** On an ℓ×ℓ torus with V = ℓ² plaquettes, the plaquette map from link angles to plaquette angles is a homomorphism of compact abelian groups onto the subgroup {Σ_P θ_P ≡ 0 mod 2π} (the image is a closed connected subgroup of dimension 2V − (V+1) = V − 1, the dimension of that subgroup), so it pushes Haar measure to Haar measure. Writing the latter as Σ_k e^{ikΣθ_P}Π dθ_P/2π, for distinct plaquettes P ∈ S and functions h_P,

  E[Π_{P∈S} h_P(θ_P)] = Σ_{k∈ℤ} Π_{P∈S} ĥ_P(k) I_k(β)^{V−|S|} / Σ_k I_k(β)^V,  ĥ(k) = (2π)^{−1}∫ h(θ)e^{β cos θ}e^{ikθ}dθ.

The Wilson energy of one plaquette is u = 1 − cos θ (n + 1 = 1). The transfer operator in either direction has eigenvalue ratios ρ_k^ℓ, ρ_k = I_k/I_0, k ∈ ℤ, consistent with Tr T^ℓ = Σ_k I_k^V. The control word is the separated two-point word of the insertion O = u(θ_{P(x)})/a² with the fixed normalization a^{−2}; for separated tests its row is (∫f)(∫g)·γ, γ := lim_N a^{−4}E[u_1u_2] (distinct plaquettes; the two-point function does not depend on their positions). Continuum tuning: physical period P, a = 1/den, β = κ/a², κ the inverse physical coupling (superrenormalizable: power-law tuning in place of the logarithm of four dimensions).

**Program.** `ledger/evidence/YM-R69/` (Rust, no dependencies), `run.sh <target-dir>`, output `control.txt` (133 lines). Runtime 4 s on one core. Transforms by a cancellation-free backward recurrence for d_j = 1 − I_j/I_{j−1} and, independently, by trapezoid quadrature of e^{β(cos θ−1)}.

**Checks of the method.**
- [1] Recurrence against quadrature for β from 0.7 to 1.6·10⁶ and k = 0, 1, 2, 5: worst relative difference 1.1·10^{−13} for ρ_k and 1.8·10^{−12} for the transform of u.
- [2] The character formula against a direct five-dimensional trapezoid integral over the gauge-fixed links of the 2×2 torus (32⁵ points), five moments including a diagonal and an adjacent pair and two three-plaquette moments, β = 0.5 and 1.3: worst relative difference 9.2·10^{−11}. The diagonal and adjacent pairs agree, as the formula says.
- [3] The signed response (3.6.1), d/dβ E[u_1u_2] = −Σ_P Cov(u_1u_2, u_P), against a Richardson central difference of the exact formula, for (ℓ, β) from (2, 0.7) to (16, 60): worst relative difference 9.7·10^{−9} (the size of the difference error). The response splits into the contact terms P ∈ {P_1, P_2} and the distant ones; here the distant part is 0.6 % to 7.1 % of the total and comes from the flux constraint only, because the plane theory is ultralocal. In four dimensions the distant plaquettes carry the infrared part of K (§3.6).

**What the control shows.**
- [4] Fixed tuning κ ∈ {1, 2, 3}, den = 3, …, 729, P = 4, …, 64: γ_N → 1/(4κ²) with error of order a² (at den = 729: 2.4·10^{−7}, 2.9·10^{−8}, 8.7·10^{−9}), and max_P |γ_N(P) − γ_N(2P)| ≤ 6.3·10^{−10}, 4.2·10^{−9}, 4.3·10^{−9} at den = 729, decreasing like a². The continuum row does not depend on the period: the volume term V vanishes in the limit for every pair of volumes.
- [5] Every fixed-tuning limit is pure with a gap: the top transfer eigenvalue (k = 0) is simple and the physical gap −P·den²·log ρ_1 → P/(2κ) (2.0000019 against 2 at P = 4, κ = 1, den = 729).
- [6] Tuned sequence on the dyadic class P_j = 4·2^j with κ_j = 2 + sin(log(j+2)), β_{N,j} = κ_j·den² ∈ [den², 3den²], inside the band [c/2, 2c] of the form of `WilsonTrajectory.bare` with c = 2den². For j = 0, …, 12 each row converges in N (against 1/(4κ_j²): relative differences at most 2·10^{−5} at den = 81 and 4·10^{−7} at den = 729). The limit rows A_j = 1/(4κ_j²), streamed to j = 4·10⁷: for every J ∈ {10, …, 10⁶}, sup_{j≥J} A_j = 0.25 and inf_{j≥J} A_j = 1/36, while max_{j≥J}|A_{j+1} − A_j| = 3.3·10^{−3}, …, 1.2·10^{−8} and Σ_{j<J}|A_{j+1} − A_j| = 0.017, …, 0.896 keeps growing. Since log(j+2) → ∞ with steps tending to zero, κ_j has every point of [1,3] as a cluster value (elementary), so the rows have the cluster set [1/36, 1/4].
- So fixed-volume cutoff convergence, a common bare interval of the public form, successive differences tending to zero, and a pure limit with a gap in every row hold together, and sup_{i,j≥I}|A_i − A_j| = 2/9 for every I. The failure is entirely in the tuning terms B + I, since V vanishes.
- [7] The global change-of-measure bound for the coupling term between rows j = 0 and j = 1 on the torus P = 8: the actual B_N converges to 1/(4κ_0²) − 1/(4κ_1²) = 5.9777·10^{−3}, while the bound sup_s sd_s(F)(|δβ||ΔE|)^{1/2} equals 0.0523·den (0.47 at den = 9, 38.1 at den = 729). This is the growth stated in §3.6. (The supremum over s is taken over five points of the interval; this is an illustration, not a bound.)
- Normalization as a counterterm. With the volume-dependent normalization Z_j = 2κ_j of the insertion, the row of the control word is 1.0000004 (den = 729) for every j: the insertion term cancels the coupling term exactly in the limit, and this word has constant rows although the tuning oscillates. [8] The Wilson loop of physical area 1 (a nonlocal observable, outside the token class) still separates the limits: 0.84645 at j = 3 (κ = 2.9993) and 0.60769 at j = 100 (κ = 1.0038), against e^{−1/(2κ)}.

What the control does not test: Lemma V and the volume term (V vanishes identically here), logarithmic tuning, and any interplay of a mis-tuned insertion with propagating degrees of freedom.

### 3.11 What one observable or one dyadic class would imply

- **One observable.** If the rows of one word W are Cauchy on a class 𝒞, then for any two requests whose refined volumes lie eventually in 𝒞, the selected hierarchies give the same number ∫ t·T.correlation none (T.project ∘ v). Nothing more: no other test, no other token, no identification of hierarchies. A renormalization condition can make one word constant in the volume while the theories differ (§3.10).
- **One dyadic class, all words.** If the rows of every separated word are Cauchy on 𝒟(L), then for every two requests inside 𝒟(L) the selected hierarchies have equal smeared separated correlations for every suitable separated test, hence (both correlations being continuous on the separated set, as locally uniform limits of the continuous period values of `FixedPointReturns.regular` through `ContinuumLimit.pointwise`, `LEAN2:lean/YangMills/Existence.lean:24–26`; GAP: this continuity step was not written out) equal mixed separated correlation functions. It says nothing about requests with periods outside 𝒟(L) (other L, or periods not of the form 2·2^j·L): those need a bridge between classes (R04 I.4, III.2). It does not identify the rest of the public structure (Hilbert space, phases, OPE data); R04 II.5.

## 4. Not done / not checked

- The control is two-dimensional and ultralocal: it isolates the tuning terms and does not exercise Lemma V or a volume term; no four-dimensional or logarithmically tuned control was computed.
- The tuning of the actual run (whether σ and μ are small) was not traced into the construction; R69b covers it.
- The transfer-matrix facts behind Lemma V were not checked in Lean; the recursion of §3.7 to 32-point words was described, not written out with its slab widths.
- The heuristic size of the response in four dimensions rests on asymptotic scaling from memory.
- Whether `collect` provides (Q̄) was not determined.

## 5. Questions for the strategist

1. Could the construction be re-selected with one bare coupling and one readout map per cutoff for all volumes (β_{N,p} = β_N, T_{N,p} = T_N)? Then B_N = I_N = 0 and the comparison reduces to the volume term, for which only (Q̄) is missing on 𝒟(L) under the seed. `path_shared` already makes the kernels volume-independent; `reaches` would have to hold for every period with one bare value.
2. Does the November proof contain a moment bound uniform in the period for each requested word (the compact sets of `collect`)? If it covers the reflected words of §3.7, (Q̄) is in hand.
