# Independent review of YM-G05

Claude (cross-family reviewer). Reviewed packet revision `36f58e9` on December 6, 2026.

## Result

**REVIEW accept with corrections** (protocol vocabulary: `changes`, confined to the wording of the note; no change to the Lean files is requested).

1. `jointExistence_from_periodicPurity` states exactly the claimed result. There exist `free` and a construction `run` with `run.Realizes free` such that, for every integer $L>0$ and every axis $a$: if infinitely many volume rows $i$ have period $2^{j+1}L$ and, in each such row, infinitely many cutoffs $N$ satisfy $Z_{(2t)^4}/Z_{t\times(2t)^3}^2\ge e^{-1/45}$ with $t=Ld_N$, the same coupling $\beta_{Ni}$ in both boxes and the short side along $a$, then for some strictly increasing request $p$ the hierarchy `(run.refine p hp).hierarchy` has a single character with Dirac phase measure, and the same hierarchy satisfies `GapAbove` for every $b<\log(45/44)/L$.
2. The weakening from "eventually" to "frequently" in both indices is sound. The volume rows are preselected into the request, which the user controls. The cutoff subsequence chosen inside the construction is bypassed by using the full-mesh order, for which the November proof already supplies `Ordered`.
3. The two-copy characterization `diagonal_clustering_iff_singlePhase` is an equivalence under `T.Reconstructed` and `ObservablePhases.Law D T`, as claimed.
4. The replay of `check.sh` as written passes: 22 axiom reports, none naming an axiom other than `propext`, `Classical.choice` and `Quot.sound`, byte-identical to `lean-audit.txt`. A reviewer probe compiles three further declarations, among them the statement that the gapped single-phase limit also satisfies the two-copy factorization.
5. The note overstates in four places: "the November construction" (line 5), "a single ... inequality" (line 5), "the stated reconstruction" (line 39), and "a dyadic request" for the main theorem (line 70). Its label on line 11 describes the premise of YM-O10 rather than that of G05.

## Labels

- Item 1, the statements unfolded below, and item 3: **kernel-checked**, by the declarations named, for the formal statements as unfolded in this note. The unfolding itself is **reproduced**: I opened every definition cited below in this session.
- Item 2: **reproduced**. The reading of the proof terms is mine; that the proof terms typecheck is **kernel-checked**.
- Item 4: **reproduced**. The probe declarations `periodicPurity_zero`, `dyadic_rows_frequent` and `combined` are **kernel-checked** in the replay described below. They are not part of the packet.
- Item 5: **reproduced** (comparison of the note with the Lean statements).
- The periodic purity premise itself remains **conjectured**. Nothing in G05 or in this review bears on its truth.

## Evidence

Here `G05`, `O10`, `Rnn` and `O09` denote the corresponding directories under `ledger/evidence/`. `Note` denotes `notes/YM-G05-clustering-collapses-phases.md`. Citations of the November source use `LEAN2@c1bb5a5`.

### Replay

The folder's checker was run from `G05` exactly as its header describes, with `PACKAGES` the compiled Lake packages of the October build and `REPLAY` the verified single-pass November replay of YM-O10 (both read-only), output captured into a new private output folder:

    date -u; time bash check.sh PACKAGES REPLAY; echo "exit status $?"; date -u

Start 02:15:41 UTC, end 02:16:50 UTC (69 s wall time), exit status 0. Lean 4.32.0 (commit `8c9756b2`). The last line printed is "All five G05 modules, the R57 axis invariance module, and their axiom reports passed." The 22 reports were extracted from the log (lines 2 to 31) and compared with `G05/lean-audit.txt`: `diff` empty, SHA-256 `d460d98f5c0e…3332` for both.

I also checked three properties of the inputs. First, `git diff --stat 1bc16a1 HEAD -- 'docs/plans/yang-mills-mass-gap/ledger/evidence/*.lean'` lists only the five G05 files and `YM-Q02/SectorSplit.lean`, so the chain objects of the replay (compiled from the evidence tree at `1bc16a1`) match the sources in this tree. Second, none of the six module names occurs among the objects of the replay, so no stale object can shadow a freshly compiled one. Third, no G05 file and no `R57/IsotropicBox.lean` contains `axiom`, `sorry`, `unsafe`, `opaque`, `implemented_by`, `extern`, `native_decide` or a `debug.` option.

`check.sh` writes its objects to a 32 MB in-memory file system inside the container, so they do not survive the run. To keep the build output and to compile a probe, I ran a copy of its inner loop (`review-inner.sh`: the loop of `check.sh` lines 21–28 with `/check` replaced by `/build`, each module's output written to `/build/<module>.log`, followed by `lean -j1 -DwarningAsError=true -o /build/Probe.olean Probe.lean` in `/probe`). The invocation was

    docker run --rm --pull never --network none --read-only --cap-drop ALL \
      --security-opt no-new-privileges --cpus 1 --memory 10g --memory-swap 10g --tmpfs /tmp:size=64m \
      --mount type=bind,src=PACKAGES,dst=/packages,readonly \
      --mount type=bind,src=REPLAY/chain,dst=/chain,readonly \
      --mount type=bind,src=REPLAY/lib,dst=/libnov,readonly \
      --mount type=bind,src=EVIDENCE/YM-R57,dst=/isotropy,readonly \
      --mount type=bind,src=EVIDENCE/YM-G05,dst=/source,readonly \
      --mount type=bind,src=OUT/probe,dst=/probe,readonly \
      --mount type=bind,src=OUT/build,dst=/build \
      --workdir /source --entrypoint bash ym-lean:4.32.0 /probe/review-inner.sh

with `EVIDENCE` this repository's `ledger/evidence` and `OUT` the private output folder. The six modules compiled with exit status 0. Their 22 reports are again identical to `lean-audit.txt`, and the logs contain no other line. The probe below then compiled with `-DwarningAsError=true`:

    'YangMills.G05Review.periodicPurity_zero' depends on axioms: [propext, Classical.choice, Quot.sound]
    'YangMills.G05Review.dyadic_rows_frequent' depends on axioms: [propext, Classical.choice, Quot.sound]
    'YangMills.G05Review.combined' depends on axioms: [propext, Classical.choice, Quot.sound]

Probe source (file `Probe.lean`, compiled after the six modules with the same `LEAN_PATH`; the docstrings of the compiled file are omitted here):

```lean
import PeriodicSeed
import PhaseClustering

set_option autoImplicit false
noncomputable section
namespace YangMills.G05Review
open Filter YM YM.GraphWilson YMFormal

theorem periodicPurity_zero (G : Gauge) (t : ℕ) (a : Fin 4) :
    periodicPurity G 0 t a = 1 := by
  simp [periodicPurity, realBox]

theorem dyadic_rows_frequent (M L : ℕ) (hL : 0 < L) :
    ∃ᶠ i : ℕ in atTop, ∃ j : ℕ, 4*(M+i+1) = 2*2^j*L := by
  rw [Filter.frequently_atTop]
  intro a
  obtain ⟨P, hP⟩ : ∃ P, P = 2^(M+a+1) := ⟨_, rfl⟩
  obtain ⟨Q, hQ⟩ : ∃ Q, Q = P*L := ⟨_, rfl⟩
  have big : M + a + 1 < P := hP ▸ Nat.lt_two_pow_self (n := M+a+1)
  have le : P ≤ Q := hQ ▸ Nat.le_mul_of_pos_right P hL
  refine ⟨Q - M - 1, by omega, M+a+2, ?_⟩
  have e : M + (Q - M - 1) + 1 = Q := by omega
  rw [e, hQ, hP, pow_succ]
  ring

theorem combined (g : GaugeGroup) (simple : g.IsSimple) :
    ∃ (free : Maxwell.Reference g) (run : Wilson.Construction g),
      run.Realizes free ∧
      (∀ L : ℕ, 0 < L → ∃ᶠ i : ℕ in atTop, run.family.DyadicRow L i) ∧
      ∀ (L : ℕ), 0 < L → ∀ a : Fin 4,
        (∃ᶠ i : ℕ in atTop, run.family.DyadicRow L i ∧ ∃ᶠ N : ℕ in atTop,
          Real.exp (-(1/45:ℝ)) ≤ periodicPurity g.core (run.family.beta N i)
            (L*(run.family.denominator N).val) a) →
        ∃ (p : ℕ → ℕ) (hp : StrictMono p),
          SinglePhase (run.refine p hp).hierarchy ∧
          (∀ b : ℝ, (44/45 : ℝ) < Real.exp (-(L:ℝ)*b) → GapAbove (run.refine p hp).hierarchy b) ∧
          ∃ D : Wilson.WilsonData free run.family,
            Wilson.ObservablePhases.DiagonalClustering D (run.refine p hp).hierarchy := by
  obtain ⟨free, run, real, ⟨M, period⟩, allRequests⟩ := jointExistence_on_dyadic_requests g simple
  refine ⟨free, run, real, fun L hL => (dyadic_rows_frequent M L hL).mono
    fun i ⟨j, hj⟩ => ⟨j, by rw [period]; exact hj⟩, ?_⟩
  intro L hL a good
  obtain ⟨p, hp, every⟩ := extraction_of_frequently_atTop (good.mono fun i row =>
    (⟨row.1, (recurrentRow_iff_periodicPurity real.1 L i a).2 row.2⟩ :
      run.family.DyadicRow L i ∧ run.family.RecurrentShortSeedRow L i))
  obtain ⟨one, gap⟩ := allRequests L hL p hp (fun k => (every k).1)
    (.of_forall fun k => (every k).2)
  obtain ⟨_, D, _, _, limits⟩ := real
  exact ⟨p, hp, one, gap, D, (Wilson.ObservablePhases.diagonal_clustering_iff_singlePhase D _
    (limits p hp).reconstruction (limits p hp).phaseCorrelations).2 one⟩

#print axioms periodicPurity_zero
#print axioms dyadic_rows_frequent
#print axioms combined
end YangMills.G05Review
end
```

`periodicPurity_zero` confirms that the measure in `realBox` is a probability measure: at zero coupling both integrals equal one. `dyadic_rows_frequent` and the second conjunct of `combined` show that the row condition of the main premise is satisfiable for the run of the statement at every $L>0$, so the premise is not vacuous for arithmetic reasons. Its analytic part is the purity inequality alone. The last conjunct of `combined` joins the two halves of the note: the single-phase gapped limit also satisfies the two-copy factorization. `combined` re-derives the main theorem from `jointExistence_on_dyadic_requests`, so that the three conclusions refer to one run.

### Statements, with every definition unfolded

Notation. $g$ is a public gauge group with simple Lie algebra; $G=$`g.core`, with element type `G.El` a compact group of $(n+1)\times(n+1)$ unitary matrices. For sides $d:\{0,1,2,3\}\to\mathbb N$, the periodic lattice is $\Lambda_d=\prod_k\mathbb Z/\max(1,d_k)$, with links $\Lambda_d\times\{0,1,2,3\}$, and
$$
 Z_d(\beta)=\int\exp\Big(-\beta\sum_{x\in\Lambda_d}\sum_{i<j}\Big[1-\tfrac{\operatorname{Re}\operatorname{tr}U_{x,ij}}{n+1}\Big]\Big)\prod_{\text{links}}dh(U_\ell),
 \qquad U_{x,ij}=U_{x,i}U_{x+e_i,j}U_{x+e_j,i}^{-1}U_{x,j}^{-1},
$$
with $h$ the normalized Haar measure (`R56/WilsonRecursion.lean:10–11,32–33`, `R54/GraphTorus.lean:15–19`, `R54/GraphTrace.lean:11`, `R55/AxisCut.lean:14,73`, `LEAN2@c1bb5a5:lean/YM/Gauge/MatrixGroup.lean:116,191–194`). This plaquette action has the form of the public `wilsonEnergy` (`LEAN2@c1bb5a5:lean/YangMills/WilsonLattice.lean:20–27`). The public family `wilsonFamily C` copies `period`, `denominator` and `beta` of the internal family and takes `haar := g.core.probHaar` (`LEAN2@c1bb5a5:lean/YangMills/PerturbativeMatching/NativeLattice.lean:12–22`). Write $P_i$ for `(period i).val`, $d_N$ for `(denominator N).val`, the inverse mesh width (`WilsonLattice.lean:50`), and $\beta_{Ni}$ for `beta N i`. The short box is $s(t,a)_k=t$ for $k=a$ and $2t$ otherwise (`R56/BoxRules.lean:151`). Then `shortCost (logBox G β) t a` $=2\log Z_{s(t,a)}(\beta)-\log Z_{(2t)^4}(\beta)$ (`BoxRules.lean:153–162`).

PeriodicSeed.lean.
- `periodicPurity G β t a` (lines 18–19) is $Z_{(2t,2t,2t,2t)}(\beta)/Z_{s(t,a)}(\beta)^2$. The same $\beta$ occurs in both factors, and the short side is along $a$. For $t\ge1$ the `max 1` changes no side.
- `periodicPurity_eq` (21–24): $\text{purity}=\exp(-\text{shortCost})$.
- `periodicPurity_iff` (27–30): at every $(G,\beta,t,a)$, $e^{-1/45}\le\text{purity}(a)$ if and only if $\text{shortCost}(d)\le1/45$ for all four $d$. This holds for every real $\beta$; no sign condition is used.
- `Wilson.WilsonTrajectory.beta_nonnegative` (11–15): every Wilson trajectory has $\beta_{Ni}\ge0$ for all $N,i$. The bare interval is $[c_N/2,\,2c_N]$ (`LEAN2@c1bb5a5:lean/YangMills/CutoffTrajectory.lean:37–39`), and its nonemptiness forces $c_N\ge0$.
- `recurrentRow_iff_periodicPurity` (32–38): for a trajectory and any one axis $a$, `RecurrentShortSeedRow L i` holds if and only if $e^{-1/45}\le\text{purity}(\beta_{Ni},Ld_N,a)$ for infinitely many $N$.
- `jointExistence_from_periodicPurity` (42–56): there exist `free` and `run` with `run.Realizes free` such that for all $L>0$ and all $a$,
 $$\exists^\infty i:\ \big(\exists j\ge0,\ P_i=2\cdot2^jL\big)\wedge\exists^\infty N:\ e^{-1/45}\le\text{purity}(\beta_{Ni},Ld_N,a)$$
 implies that there are $p$ strictly increasing and a proof `hp` with `SinglePhase (run.refine p hp).hierarchy`, and with `GapAbove (run.refine p hp).hierarchy b` for every $b$ with $44/45<e^{-Lb}$, that is, $b<\log(45/44)/L$. Here $\exists^\infty$ is `∃ᶠ … in atTop`.

PhaseExistence.lean.
- `RecurrentShortSeedRow C L i` (25–28): for infinitely many $N$, $\beta_{Ni}\ge0$ and $\text{shortCost}(\beta_{Ni},Ld_N,a)\le1/45$ for all four $a$. `DyadicRow C L i` (41–42): $P_i=2\cdot2^jL$ for some $j\ge0$.
- `seed_of_recurrent_full_mesh_rows` (30–38): for a strictly increasing $v$, if `RecurrentShortSeedRow L (v k)` holds for infinitely many $k$, then `SeedAtScale C ⟨full, v⟩ L`. By `R56/WilsonSeedBand.lean:11–15` and `LEAN2@c1bb5a5:lean/YM/Extraction/Inherited.lean:27`, the conclusion says: the good pairs are frequent in the image of `atTop.curry atTop` (volume index $k$ outside, mesh index $m$ inside) under $(k,m)\mapsto(m,v_k)$, because the full mesh sequence is the identity (`LEAN2@c1bb5a5:lean/YM/Extraction/Orders.lean:27`). Frequency in the curried filter is exactly "infinitely many $k$, and for each of them infinitely many $N$".
- `jointExistence_on_dyadic_requests` (46–54): one `run` with `run.Realizes free` and periods $P_i=4(M+i+1)$ such that, for every $L>0$ and *every* strictly increasing request $p$ all of whose rows are dyadic and whose rows are eventually recurrent, the hierarchy returned for $p$ is single-phase and satisfies `GapAbove` for all $b<\log(45/44)/L$.
- `jointExistence_singlePhase_and_gap_from_seed` (127–138): for each $L>0$ a request $p$ with $P_{p_k}=2\cdot2^{K+k+1}L$, along which the seed holding eventually in $k$ and then eventually in $N$ implies the single phase and the gap.
- `jointExistence_singlePhase_and_gap_from_frequent_rows` (153–160): the main theorem with `RecurrentShortSeedRow` in place of the purity inequality. It also returns the fact that every row of $p$ is dyadic and recurrent.

PhaseLaw.lean and SeedCollapse.lean.
- `SinglePhase T` (PhaseLaw.lean:10–11): `T.Character` is a subsingleton and `T.phaseMeasure` $=\delta_{\texttt{T.selected}}$. For the November hierarchy these fields are `F.α.space.X`, `F.α.space.μ` and `F.α.atPoint` (`LEAN2@c1bb5a5:lean/YangMills/WilsonProof/Hierarchy.lean:20–22`). `dirac_of_single_phase` (14–22): a probability measure on a subsingleton measurable space is the Dirac measure at any of its points.
- `singlePhase_of_ordered_rectangles` (SeedCollapse.lean:42–55): for a final record `F : Spec.Final C f S`, a reader `Q`, *any* extraction order `o` along which $S$ is the ordered limit, and `RectanglesAtScale C o timeAxis L`, the public hierarchy of `F, Q` is single-phase. The proof chains `source_gap_from_rectangles` (`R48/RectangleBand.lean:31–41`, generic in the order), `centered_from_source_integrals` (R30), `cutoff_unique_heat` and `spectrum_subsingleton` (`R26/ChamberGap.lean:60–66,81–94`). `singlePhase_of_rectangles` (57–61) takes `o := f`. `singlePhase_of_wilson_seed` (63–67) derives the rectangle premise from `DyadicPeriods` and `SeedAtScale` by `rectangles_from_seed`.

GapForm (O10), for reference. `GapAbove T b` (`O10/GapForm.lean:134–139`): every vector orthogonal to the vacuum of `T.theory` has spectral measure zero on $\{p_0\le b\}$, *and* there exists a phase reconstruction `P` whose every sector has the same property. The existential over `P` sits inside the quantifier over $b$.

The public construction (`LEAN2@c1bb5a5:lean/YangMills/VolumeLimit.lean:9–16`, `lean/YangMills/Existence.lean:20–46`). A `Construction` is a family together with a map `refine` that sends each strictly increasing request $p$ to indices and a hierarchy. `Realizes free` asserts the Wilson trajectory, and asserts lattice data and point values such that for *every* request $p$ the returned hierarchy is a `ContinuumLimit` along $p\circ$`indices`. Among its fields are smeared convergence in the sense of `WilsonFamily.Converges`: the full mesh limit at each fixed volume, then the volume limit along the order (`WilsonLattice.lean:70–77`). Others are `reconstruction` and `phaseCorrelations`.

### Numbered findings

1. **Confirmed — the ratio.** `periodicPurity g.core (β N i) (L·d_N) a` is $Z_{(2t)^4}/Z_{t\times(2t)^3}^2$ with $t=Ld_N$, one coupling $\beta_{Ni}$ in both boxes, product normalized Haar measure and the Wilson plaquette action, short side along $a$ (unfolding above; `G05/PeriodicSeed.lean:18–19`). The probe `periodicPurity_zero` checks the normalization independently. The boxes do not depend on the volume row: the row enters only through $\beta_{Ni}$.

2. **Confirmed — one axis suffices.** `short_isotropic` (`R57/IsotropicBox.lean:95–102`) proves $\text{shortCost}(a)=\text{shortCost}(b)$ at every $\beta$ and $t$, by `rotated_box` (71–93): the link relabeling induced by a transposition of axes is a group isomorphism that preserves the product Haar measure (`MonoidHom.measurePreserving`) and the Wilson energy (`rotate_energy`, 48–69, using `loop_price_swap` for pairs whose order is reversed). Hence `periodicPurity_iff` (`G05/PeriodicSeed.lean:27–30`) holds at each regulator, and `recurrentRow_iff_periodicPurity` (32–38) transfers it inside the frequency quantifier.

3. **Confirmed — the quantifier structure.** `G05/PeriodicSeed.lean:45–47` reads $\exists^\infty i\,[\text{DyadicRow}\wedge\exists^\infty N\,\text{purity}\ge e^{-1/45}]$. This is the display at `Note:19–23` ($\forall i_0\exists i\ge i_0,j$ and $\forall N_0\exists N\ge N_0$), with the cutoff set allowed to depend on the row. The run is quantified before $L$ and $a$, so one construction serves all lengths and axes. The request $p$ depends on $L$, $a$ and the premise.

4. **Confirmed — outer volume preselection** (`G05/PhaseExistence.lean:161–166`). `Filter.extraction_of_frequently_atTop` turns the infinitely many good rows into a strictly increasing $p$ all of whose rows are good. Every subsequence of $p$ then consists of good rows. In particular the refinement $p\circ V.\text{indices}$ chosen inside the construction does, which is what lines 118–123 use (`DyadicAlong.of_forall`, and transport of `∀ᶠ k` along a strictly increasing map). The volume quantifier can be weakened because the request is chosen by the user. In YM-O10 the request was fixed in advance by `dyadic_request`, independently of where the seed holds.

5. **Confirmed — inner cutoff recurrence** (`G05/PhaseExistence.lean:30–38,87,101–110,124–125`). `Broad.refine` returns, besides the record `F : Spec.Final R.family (order.refine q) S`, the proof `(Order.mk .full (order.refine q).per).Ordered R.family S` (`LEAN2@c1bb5a5:lean/YM/R2I/Campaign/Accepted.lean:120–125`). The original existence proof obtains it at `lean/Comparators/Existence/Solution.lean:42–43` and passes it to `wilsonLimit` at line 58. `wilsonLimit` demands exactly this full-mesh order (`lean/YangMills/WilsonProof/NativeSupport/HierarchyBridge.lean:29–30`), because the public `Converges` takes the limit along all cutoffs. `Ordered` is defined at `lean/YM/Extraction/Limits.lean:32–35` through `Order.limits` (`Orders.lean:61–64`). G05 passes this proof, with the order `⟨full, s⟩`, to both `singlePhase_of_ordered_rectangles` and `boundary_band_from_rectangles`; both are generic in the order (`R48/RectangleBand.lean:31–33,61–62`). The cutoff subsequence `q.mesh` chosen inside the construction therefore never enters the premise. YM-O10 used the order `order.refine q`, whose mesh is that unknown subsequence, and so needed the seed eventually in $N$. The premise along the full order is also implied by the premise along any refined order, so nothing is lost on that side.

6. **Confirmed — same hierarchy, same construction.** In `G05/PhaseExistence.lean:63–117` the `ContinuumLimit` and the conditional clauses are proved together in `each` and extracted by one `choose`. `Realizes` uses `.choose_spec.1` and the clauses use `.choose_spec.2` for the same `select p hp` (lines 114–125). The conclusion of the main theorem concerns `(run.refine p hp).hierarchy` for the same `p, hp` in both conjuncts (`G05/PeriodicSeed.lean:48–50`). It is a limit that the construction's own `refine` returns for the request $p$, and `run.Realizes free` holds.

7. **Overstatement — "the November construction"** (`Note:5`). The `run` of the theorem has family `wilsonFamily (periodRunOf simple).family`, the period companion of YM-O10, not `fundedRun` (`G05/PhaseExistence.lean:55–57`). Its `refine` is chosen with `Classical.choose` from G05's own strengthened existential (lines 63–69, 114). Proof irrelevance does not identify it with the refinement in the proof of `YangMills.jointExistence`, nor with the one of YM-O10 (see `O10` review finding 9). The correct statement, as in `notes/YM-O10-november-submission.md:152`, is: there is a construction with every property that `YangMills.jointExistence` asserts, assembled by the November proof on the companion run, for which the premise implies the conclusions. The statement also does not expose `run.family`, so the couplings $\beta_{Ni}$ in the premise are known only through the trajectory constraints in `Realizes`.

8. **Overstatement — "A single periodic partition-function inequality"** (`Note:5`). One inequality *form* is required at infinitely many regulator pairs: infinitely many rows, and infinitely many cutoffs in each. The third sentence of the Result says this, but the first sentence read alone suggests one regulator. Proposed: "One periodic partition-function inequality at a fixed physical length, required at infinitely many cutoffs in each of infinitely many compatible volume rows, implies …". Likewise "in each of arbitrarily large dyadic volume rows" would read better as "in each of infinitely many volume rows of period $2^{j+1}L$".

9. **Overstatement (minor) — "each sector of the stated reconstruction"** (`Note:39`). `GapAbove` provides, for each $b$ separately, *some* phase reconstruction whose sectors are gapped (`O10/GapForm.lean:134–139`). No reconstruction is named in the statement, and the vacuum sectors of `ContinuumLimit` are stored only as `Nonempty`. The proof uses the same `phases F Q L reconstructed` for every $b$, but the statement does not record it. Proposed: "in every sector of a phase reconstruction of the returned hierarchy". Under `SinglePhase` there is one sector.

10. **Gap — the label of the premise** (`Note:11`). "The Wilson seed along the chosen volume sequence is conjectured" is the wording of YM-O10. The premise of G05 is the recurrent periodic purity condition of `G05/PeriodicSeed.lean:45–47`, which is not tied to a chosen sequence. Proposed: "The periodic purity premise (infinitely many compatible rows, infinitely many cutoffs in each) is **conjectured**." The same line names the axiom report with a term outside the project's register; "verification record" or "axiom report" is preferred.

11. **Overstatement (minor) — "a selected refinement of a dyadic request"** (`Note:70`). This holds for `jointExistence_singlePhase_and_gap_from_frequent_rows` (`G05/PhaseExistence.lean:158`). The main theorem discards that conjunct (`G05/PeriodicSeed.lean:54`, pattern `_`), so its statement says only that $p$ is strictly increasing.

12. **Confirmed, with a wording caveat — the two-copy characterization** (`G05/PhaseClustering.lean:117–120,148–154`). Precisely: let $D$ be Wilson data and $T$ a hierarchy with `T.Reconstructed` and `ObservablePhases.Law D T`. For a separated word $w$ write $m(w)$ for `read T none w`, the unselected reading. Let $\theta w$ be $w$ reversed, with each site's time coordinate negated and each token replaced by `D.starToken`, and let $\tau_n w$ be $w$ translated by $n$ in Euclidean time (`LEAN2@c1bb5a5:lean/YangMills/Phases.lean:26–38`). Then
 $$\Big[\forall w:\ \lim_{n\to\infty} m(\theta w\cdot\tau_n w)=\overline{m(w)}\,m(w)\Big]\iff \texttt{SinglePhase }T .$$
 This is the claimed equivalence. The forward direction uses `normalized`, `fullSupport`, `characterContinuity`, `mixture` (`CorrelationHierarchy.lean:124–134`), compactness of the character space, `Law.trains` with $k=2$, and the injectivity `Law.separates` (`Phases.lean:43–48`). The converse uses only `mixture` and `trains`. Two points of wording. The limit is $\overline{m(w)}m(w)$, the conjugate of the reading of $w$ itself, not the product of the readings of $\theta w$ and $w$. `Note:47` states this correctly, while "factorize" on `Note:7` leaves it implicit. And "the public Wilson correlations" on `Note:7` means the unselected *continuum* readings of the hierarchy, which are limits of lattice moments by `ContinuumLimit.smeared`; they are not lattice correlations at finite cutoff.

13. **Confirmed — the citations of `Note:28` and `Note:58`.** I opened `HierarchyBridge.lean:29`, `Solution.lean:42,58`, `Inherited.lean:27`, `CutoffTrajectory.lean:38`, `CorrelationHierarchy.lean:24–40,124–134`, `Phases.lean:24–48`, `WilsonProof/Hierarchy.lean:13–23` and `Solution/PhaseObservable.lean:17–22`. Each says what the note says. I also opened, beyond the note's list, `R2I/Campaign/Accepted.lean:114–125`, `Extraction/Orders.lean:20–64`, `Extraction/Limits.lean:32–35`, `WilsonLattice.lean:20–77`, `PerturbativeMatching/NativeLattice.lean:12–22`, `VolumeLimit.lean:9–16`, `Existence.lean:20–46` and `Gauge/MatrixGroup.lean:116,191–194`.

14. **Confirmed — the illustrations** (`Note:64,66`). The filter examples are correct. In row $i$ the good cutoffs $2^i(2m+1)$ have 2-adic valuation $i$, so no two rows share one. The diagonal $N=i$ is frequent in the product filter but not in the curried one. The two-state example: $\operatorname{tr}T^2/(\operatorname{tr}T)^2=(1+10^{-4})/(1.01)^2=10001/10201$, and $\log(10201/10001)=0.019801\ldots<200/10001=0.019998\ldots<1/45=0.022222\ldots$ (recomputed in double precision). These examples carry no label in the note. They are illustrations, and I would label them **reproduced**.

15. **Gap (minor) — evidence record** (`Note:62`). The note gives the checker command with placeholders, but not when the author ran it or where the output went. `lean-audit.txt` serves as the output. The protocol (§5) asks for the commands run and the location of their output.

16. **Gap (omission) — proved but not said in the note.**
 (a) One construction serves every $L$ and every axis; only the request depends on $L$ (finding 3).
 (b) `jointExistence_on_dyadic_requests` is a per-request statement. For *every* strictly increasing request of dyadic rows that are eventually recurrent, the limit returned for that request is single-phase and gapped, not merely some limit.
 (c) `signature_eq_mixed` (`G05/PhaseClustering.lean:139–145`): in a single-phase hierarchy every character's reading of a separated word equals the unselected reading. Combined with the main theorem, the gapped limit's selected-phase correlations agree, on separated words, with the unselected correlations that the lattice moments converge to. `Note:56` mentions the identity only inside the converse of the two-copy proof.
 (d) The gapped single-phase limit satisfies the two-copy factorization (probe `combined`).
 (e) `singlePhase_of_ordered_rectangles` applies to every final record and every order along which its table is the ordered limit, not only to the existence assembly.

### Significance

The theorem weakens the analytic target recorded by YM-O10 in four respects. The premise is one scalar ratio along one axis. Nonnegativity of the coupling is automatic. The premise is required only for infinitely many compatible rows and infinitely many cutoffs in each. And the conclusion gains the single phase on the same limit. It does not show the following.

- It does not prove the premise. The purity bound at weak coupling in boxes of fixed physical size is the open infrared estimate of the program.
- The volume weakening has limited practical reach. The boxes of the ratio have sides $2t$ and $t$ fixed by $L$ and $N$, so the row enters only through $\beta_{Ni}$. If the actual coupling did not depend on $i$, then "infinitely many rows" and "all large rows" would coincide. YM-O10 review finding 1 records that the volume index can affect the coupling. How strongly it does was not examined here. Similarly, "infinitely many cutoffs" differs from "all large cutoffs" only if $\mathcal P_{Ni}$ has no limit in $N$, or a limit equal to the threshold.
- The premise concerns the couplings of a run that the statement does not identify. A proof of the premise must control the ratio for every coupling that the constraints in `Realizes` admit, or the statement must be strengthened to name the family (finding 7).
- It says nothing about uniqueness. Different requests, different $L$, different refinements and different tunings may give different limits, and each may be single-phase and gapped with no relation among them. Single phase is a property of one hierarchy and does not give uniqueness of the continuum limit (`Note:66`).
- It says nothing about the witness of `YangMills.jointExistence` itself (finding 7).
- It gives a lower bound on the spectrum of vacuum-orthogonal vectors, not an excitation or an attained threshold (YM-O10 review finding 7).

## Not done / not checked

- The 9,997-module November closure and the YM-O10 chain were not recompiled. Their objects come from the verified replay of YM-O10, which this review trusts. I checked only that the chain sources are unchanged since the replayed commit.
- The proofs inside the earlier packets that G05 calls (R26, R30, R48, R56, R57, O09, O10) were not re-read beyond their statements. I rely on their kernel-checked statements as unfolded above.
- I did not verify that `g.core.El` with `g.core.probHaar` is the same measured group as the public `g.image` with its Haar measure, beyond `wilsonFamily` setting `haar := g.core.probHaar`. As noted in YM-O10 review finding 12, there is no public anisotropic partition function; the short box exists only in the internal definitions.
- I did not examine whether `T.H` can reduce to the vacuum line in the returned limit, in which case `GapAbove` would hold vacuously. YM-O10 review finding 7 gives a reading argument against it; it is not kernel-checked.
- I did not examine whether the character space of the November hierarchy can have more than one point in the absence of the premise. The single-phase conclusion is informative only if it can.
- Whether $\beta_{Ni}$ depends on the volume index $i$ in the companion run, and how strongly, was not examined.
- The review-run copy of the checker kept the objects in a private output folder. It is not part of this repository; its loop is that of `check.sh` with `/check` replaced by a writable mount.

## Questions for the strategist

1. Should `jointExistence_from_periodicPurity` also expose `run.family = wilsonFamily (periodRunOf simple).family` and the property that every row of $p$ is dyadic and recurrent, as YM-O10 did for its rectangle form? Without the first, the premise refers to couplings that the statement does not identify.
2. Should the clustering corollary (the last conjunct of the probe `combined`) be added to G05 as a declaration, so that the two parts of the note are joined in one kernel-checked statement?
3. Given that the boxes of the ratio do not depend on the row, is the next analytic target better phrased directly as a bound on $Z_{(2t)^4}/Z_{t\times(2t)^3}^2$ uniform over the bare interval $[c_N/2,2c_N]$ for infinitely many $N$?
