# YM-R75. The action-direction scalar at the first active step on two periods

Partial trace (checkpoint of 18:00 UTC). Source paths are relative to
`OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317:lean/YM/`. Labels are those of `README.md`.
Write \(F=(\texttt{Labels.frames}\ G).\texttt{level}\ 4\), \(a=F.\texttt{coords}(\texttt{square4}\ G)\) (the action label), \(e_0=F.\texttt{e0}\) (the unit), \(L_m=H.S.\texttt{block}\ m\), \(s_m=(H.\texttt{levels.params}\ m).\texttt{columns}\), \(t_m=H.\texttt{levels.clock.threshold}\ m\), and \(\|\cdot\|=F.\texttt{coeffSize}\) (the \(\ell^1\) norm of coordinates).

## Result

1. The retained coefficient of `Run.stories` is reached by two native routes that share one witness: `Run.books` gives a `Freight` music \(Z\) with `stories.entries = Z.draft.inits`, and the strengthened run (`Campaign.Pillars.ports`) gives a `Branch.Piano` music with the same entries, whose every step is the `pages` map of a concrete `Tool` that satisfies `Tool.Cap`. **source-claims.**
2. At \(d=4\) every level map \(X^p_m(v)=(\texttt{stories}\ 4\ N\ p).\texttt{entries}\ m\ v\,.x\) preserves the real invariant plane \(\operatorname{span}_{\mathbb R}\{e_0,a\}\) and the unit line. Its action on the quotient by the unit line is a nonzero real scalar \(\lambda^p_m\), with \(\lambda^p_N=1\) and \(\lambda^p_{t}\) the scalar of `terminal`. The step scalars \(\rho^p_m=\lambda^p_m/\lambda^p_{m+1}\) telescope exactly: \(\lambda^p_{t}=\prod_{m=t}^{N-1}\rho^p_m\). **conjectured** (paper proof below; the formal specialization is assigned to the Codex author).
3. First active step \(m=N-1\). The leading map of the construction on both periods is the one period-free `Heading` `Seal.donne(…, Warehouse.flight H N m, …)`. Every `Heading` acts on \(a\) by a nonzero real scalar \(\beta\), and if two tools on periods \(p,q\) at the same \(N,m\) satisfy `Tool.Cap` with the same Heading, the action coefficients of their outputs satisfy \(|\rho^p_m-\beta_m|\le\delta_m:=\texttt{barunit}(L_m)=L_m^{-3/8}\) and \(|\rho^p_m-\rho^q_m|\le2\,\texttt{barunit}(L_m)\). **kernel-checked** (`YM.R75.heading_scalar`, `pages_lead`, `step_scalar`, `two_periods`); **source-claims** that the run's tools carry that common Heading (read from the proof terms of `clocksHere` and `ledgerHere`, whose statements export only \(\exists\) Vj). With `Bank`, \(\delta_mu_m\le10^{-15}\), where \(u_m\ge|\beta_m|^{-1}\) is the Heading's norm bound.
4. The telescoped native comparison is \(\big|\log|\lambda^p_t|-\log|\lambda^q_t|\big|\le\sum_{m=t}^{N-1}2\delta_m u_m/(1-\delta_m u_m)\le 2.000001\cdot10^{-15}(N-t)\). It is independent of both periods and grows linearly in \(N\). It cannot give a Cauchy sum over dyadic periods, and the per-period certificates admit alternating step scalars that saturate it (item 7 of the evidence). **conjectured** (elementary consequence of items 2–3).
5. Exact two-volume difference at the first step. Modulo regular remainders whose supports wrap the torus, \(\rho^p_{N-1}=(t_{N-1}/t_N)^2L_{N-1}^4\,\pi_a\Pi_0^{-1}j^4_0\,\mathbb E_{b_p,P}[\texttt{places}(a)(0)\mid V]\), where \(b_p\) is the selected bare coupling, \(P\) the period, \(\mathbb E\) the block conditional expectation of the bare Wilson measure, and \(j^4_0\) the order-four jet at the flat coarse field along the native test links. The leading parts agree exactly; the two-volume difference is the difference of the two conditional expectations. **conjectured** (canonical extraction; two GAPs listed).
6. A native telescope exists only inside one period: one step of a fixed tool halves the input discrepancy (`Booths.revenue`). A cross-period telescope needs a per-step tool discrepancy \(\eta_m(P,Q)\), and its first instance is the first blocked inequality \(|\rho^p_{N-1}-\rho^q_{N-1}|\le \Lambda\,|b_p-b_q|+V(P,Q)\) with \(\sum_k\) over dyadic periods finite. No native coupling-Lipschitz constant \(\Lambda\) and no same-coupling two-volume term \(V\) was found, and the native tuning bound \(|b_p-b_q|\le 2\varepsilon\,\texttt{scale}\ N\) (eventually in \(N\)) does not decay in the period. The coupling part is the YM-R69b tuning comparison at the top level. **inconclusive** (negative search) for the absence; **source-claims** for `revenue` and the tuning bound.

## Labels

- Item 1: **source-claims** (all cited lines opened in this session).
- Item 2: **conjectured** (paper proof in §3 from source facts; the formal scalar is the Codex author's task).
- Item 3: **kernel-checked** for the four declarations of `ledger/evidence/YM-R75/ActionScalar.lean` (§8); **source-claims** for the period independence of the leading Heading (proof terms of `clocksHere`, `ledgerHere`) and for the hypotheses that the run supplies (outputs in the plane, coin bounds); **conjectured** for the `Bank` arithmetic.
- Item 4: **conjectured** (§7).
- Item 5: **conjectured**, with GAPs in §5.
- Item 6: **inconclusive** for the absence of the two estimates (negative search, §6); **source-claims** for `Running`.

## Evidence

All source citations were opened in this session with `sed -n` or `cat -n` in the read-only November checkout; `git rev-parse HEAD` there printed `c1bb5a5566b2bad9d593980d470439f815895317`. The searches are listed with their outcome where they support a negative statement.

### 1. The chain from `Run.books`

- `FullVolume/Cross.lean:30–48`: `structure Run`. Field `stories : ∀ d N p, TransferData (frames.level d) (Issue.trail T) N p` (line 45); field `books : ∀ d N p, t d ≤ N → Freight T tuning.receipts N p d (stories d N p) (t d) w (doors N p)` (line 48). `realized` (lines 83–95) records `R.family.path.rep N p = U.replay (R.tuning.beta p N)`, so the history on period \(p\) is the replay at the selected bare coupling \(b_p=\texttt{tuning.beta}\ p\ N\).
- `MergeProof/Marco.lean:25–28`: `Freight h N p d Xf t K D := ∃ Z : Music F H N p, Z.tone N = summit … ∧ Xf.entries = (Z.draft H).inits ∧ Sung (localSection G d) H N p (hol G) K t Z ∧ ∀ m, t ≤ m → ∀ hm : m < N, Carol … (Z.tone (m+1)) (Z.tone m) (waybill A.B.a m) ∧ Chorus H N p m (Z.tone m)`. `Music.draft` sets `inits m := (tone m).plays` (`Extra/SOURCE_HISTORIES/Song.lean:28–30`). Hence `stories.entries m = (Z.tone m).plays` for every \(m\).
- `Extra/SOURCE_HISTORIES/Song.lean:94–98`: `Sung` has `head : OnTop … (V.tone N)`, `earned m : Heard … m (V.tone m)` for \(r\le m\le N\), `step m : Responds … m (V.tone (m+1)) (V.tone m)` for \(r\le m<N\). `OnTop` (lines 40–46): `out v : (V.plays v).x = v`, `germ v : regular = 0`, `cost v : V.charge v ≤ ‖core v‖`.
- `Extra/SOURCE_HISTORIES/Replay.lean:32–43`: `Heard` has `currents v : (V.plays v).x = V.index v` (a `LinearEquiv`), `cone v : V.charge v ≤ columns m · ‖core (V.index v)‖`, `moves v y : Motion.patch F y (V.index v) = V.index (Motion.patch F y v)`, `unit : V.index (unitVec F H N) = unitVec F H m`. `Responds` (lines 53–55): `values v` (density at \(m\) is `blast` of the density at \(m+1\)) and `tally v : direction H W m F (Q.plays v).x (V.plays v).x (Q.charge v) (V.charge v)`.
- `Bid/Loan.lean:57–61`: `direction H W i F u v r t := 0≤r ∧ 0≤t ∧ ∃ B : F.Coeff ≃ₗ F.Coeff, (norm bounds by W.K z, core-commuting) ∧ ‖u − B (vowel F L v)‖ ≤ barunit L · (‖core v‖ + t) ∧ r ≤ …`. The map \(B\) is existential and need not commute with `Motion.patch`.
- `MergeProof/Largo.lean:13–14`: `Carol` is a `Tale` on the door \(D\) for the exponential entry and the forced profiles of input and output; it does not constrain the coordinate vector `x`.

### 2. The same witness through `Branch.Piano` and `Tool.Cap`

- `FullVolume/Gables/Vendee.lean:22–27`: `structure Pillars (R : Run G) (T : Campaign R)` with `yields : ∀ N p, Branch R.kit R.T.history N p 0`, `earnings : R.doors = Bandage.ease yields`, and `ports : Bandage.Accounting R.b R.tuning.receipts R.t R.accepts yields R.stories`.
- `FullVolume/Gables/Pillar.lean:42`: `Accounting … S := ∀ d N p, ∀ h : t d ≤ N, Branch.Piano b (B' N p) … (S d N p) h`. `coming` (lines 43–52) builds the stories, `Freight` and `Accounting` from the same `Branch.Piano` witness (line 52 derives the `Freight` data from `hσ`).
- `FullVolume/Gables/Major.lean:49–51`: `Velvet … Z := Z.tone N = summit … ∧ V.entries = (Z.draft H').inits ∧ Matric.Portal … (Q.heart b hR ht) Z`; `Piano := ∃ Z, Velvet … Z`. `heart j` is the concrete tool `(Q.steps j …).castT b Q.choice …` (line 47).
- `FullVolume/Mark/Vega.lean:46`: `Portal := Sung … M ∧ ∀ i, Carol … ∧ Chorus … ∧ Boasts (U i …) (M.tone i) (M.tone (i+1)) B Y (ζ i …)`. `Boasts` (line 18): `∀ h : Heard … P, ∀ x, Q.plays x = (measure h T.up hz).point T (P.index x)`. `FullVolume/Mark/Hinge.lean:29` (`point := P.pages Q.scythe`) and lines 65–68 (`measure`) make the output a function of the tool and the input voice.
- `FullVolume/Panel/Beam.lean:28–34,51`: `Boutique` carries the `Spring` witness `stock`; `castT := ⟨Cub.shade U.stock center U.down U.up (okC …), Keeper.sufficient U.up, Keeper.sufficient U.down, …⟩`. `Manus.chamber` (line 54): `∃ Q V, Tool.Cap (U.castT …) (localSection G d) (hol G) K U.gate Q (C (J (m+1))) (Doors.rate (block m)) (waybill A.B.a m) V`.
- `FullVolume/Mark/Sanctum.lean:60–70`: `Tool.Cap … T u ζ v X` with `copies : Plate.Prints … P.plate T u ζ v D X` and `budget : Buys H F W m u ζ`; here `T : Heading F`. `Tool.stained` (lines 103–118): for `Z := P.pages R v`, `direction H W m F Z.x v (Wc·I·W₀ v) (s·B₀ v)` with the Heading's own map; in its proof the existential of `direction` is filled by `T.map` (line 109).
- `Extra/SOURCE_HISTORIES/LocalDebt.lean:56–60`: `Heading` has `map : F.Coeff ≃ₗ F.Coeff`, `core_comm`, `covariant x m : map (Motion.patch F m x) = Motion.patch F m (map x)`, `unit : map F.e0 = F.e0`; `leads L := map ∘ vowel F L` (lines 66–70).

### 3. The scalar on the action quotient (both normalizations)

Source facts. `Integration/WilsonMeasuredPublicEntranceActionInvariant.lean:32–34` (`coordinates`): for \(F\) of degree four, a real vector fixed by every `F.act s.ortho` equals \(u\,e_0+\alpha\,a\) with \(u,\alpha\in\mathbb R\). `Integration/WilsonMeasuredPublicEntranceActionPremium.lean:13` (\(a\in\) `Grade (4,2)`), 23–24 (`positive`: \(\|\texttt{core}\,a\|>0\)), 36–37 (`symmetries`: \(a\) is real and invariant); the proof of `positive` (line 26) gives \(a_0=0\), so \(\texttt{core}\,a=a\). `Extra/SOURCE_HISTORIES/Motion.lean:16,26`: `Motion = Signed × Bool`, and `patch (s,true) v = star (F.act s.ortho v)`. `Source/Insertion.lean:82` (`unitVec m = a_m^d • e0`), 103 (`bare_coord`), 111 (`reads`: \(X_r=\) `terminal`), 112 (`unit_coord`), 113–114 (`realForm`, `orients`).

Paper proof of Result item 2. Fix \(p\) and \(N\ge r:=t\,4\). By §1, \(X^p_m=\) `(Z.tone m).index` for \(r\le m\le N\), a complex-linear bijection. By `moves` it commutes with every `Motion.patch`, so it maps the real 2-plane \(W=\{y:\ \texttt{patch}\ y'\ y=y\ \forall y'\}=\operatorname{span}_{\mathbb R}\{e_0,a\}\) into itself, hence onto itself. By `unit`, \(X^p_m(e_0)=(\texttt a_m/\texttt a_N)^4e_0\). Write \(X^p_m(a)=u^p_me_0+\lambda^p_ma\). Bijectivity on \(W\) and invariance of \(\mathbb Re_0\) give \(\lambda^p_m\neq0\). Put \(w=(X^p_{m+1})^{-1}a\in W\); then the step map \(S^p_m=X^p_m\circ(X^p_{m+1})^{-1}\) sends \(a\) to \((Z.\texttt{tone}\ m).\texttt{plays}\ w\,.x\), and its \(a\)-coefficient is \(\rho^p_m=\lambda^p_m/\lambda^p_{m+1}\). Since \(X^p_N=\mathrm{id}\) (`bare_coord`), \(\lambda^p_N=1\) and \(\lambda^p_r=\prod_{m=r}^{N-1}\rho^p_m\).

Normalizations. The coordinates are threshold weighted: the density at level \(m\) contains `places (F.scaled t_m⁻¹ (core x)) 0` (`Source/Insertion.lean:37–39`), and `F.scaled t` multiplies the \(i\)-th coordinate by \(t^{(\texttt{grades}\ i).2}\) (`Labels/Reference.lean:58–64`); for \(a\in\) `Grade (4,2)` this is \(t^2\). The physical coefficient of the inserted action density at level \(m\) is therefore \(t_m^{-2}\) times the threshold-weighted one, and the physical scalar is \(\lambda^{p,\mathrm{phys}}_m=(t_N/t_m)^2\lambda^p_m\). Both \(t_m\) and \(L_m\) are period free (`RG/History.lean:74`, `Lattice/Scale.lean:22,92`; only `side m p = period p · denominator m`, line 60, depends on \(p\)). The two normalizations therefore give the same two-volume ratio \(\lambda^p_m/\lambda^q_m\).

### 4. First active step: leading comparison, extraction, remainder

The first step in the order of construction is \(m=N-1\) (`MergeProof/Largo.lean:22–56` and `Extra/SOURCE_HISTORIES/Song.lean:117–144` build the music downward from \(N\) by `Nat.decreasingInduction`). Its input is the top voice: \(x=v\), regular part \(0\), charge \(\le\|\texttt{core}\ v\|\) (`OnTop`), and, by `Source/Insertion.lean:105–106` with `initial` (lines 77–79), density \(\texttt{eval}_{N}\cdot\texttt{places}(\texttt{scaled}(t_N^{-1})v)(0)=t_N^{-2}\,\texttt{eval}_N\,\texttt{places}(a)(0)\) for \(v=a\). Here \(\texttt{eval}_N=\texttt{bare}(b_p)\) on the torus of side \(P\,d_N\) (`RG/History.lean:228`).

Leading comparison. In both routes the Heading is produced by the same expression. `MergeProof/Crowding.lean:67–99` (`clocksHere`, used by `MergeProof/Escarp.lean:37`) and `FullVolume/Panel/Port.lean:91–106` (`ledgerHere`, used by `FullVolume/Panel/Beam.lean:58`) set `P' := Warehouse.flight (Issue.trail V) N m` and `k := Seal.donne R₀ (sound G d) W.penalty_pos hi (valuation G d) P' hj hb'`, then `refine ⟨k, …⟩` (Crowding.lean:77,82; Port.lean:101,106). `Planned/PRIMARY_INTEGRAL_295/Warehouse.lean:81`: `flight H N m := destination H.levels N m`; `Next/FREE_KERNELS/Rack.lean:74`: `destination A N i := stageHop A i (location A N (i+1))`. `Planned/PRIMARY_INTEGRAL_295/East.lean:153–161`: `donne … .map v = matrix T h (Carrier.stored P k hk ht) f c v` with \(f,c\) the thresholds of budgets \(m+1,m\). No argument involves the period. The statements of both lemmas export only `∃ Vj : Heading F`, so the identity of the Heading is not recorded in `Run`, `Freight` or `Tool.Cap`.

The Heading acts on \(a\) by a real scalar. By `covariant` with \((s,\mathrm{false})\) and \((1,\mathrm{true})\), \(T.\texttt{map}\,a\) is real and invariant, so equals \(u e_0+\beta a\) by `coordinates`; by `core_comm` and \(\texttt{core}\,a=a\), \(u=0\). So \(T.\texttt{map}\,a=\beta_m a\) with \(\beta_m\in\mathbb R\setminus\{0\}\), and \(\beta_m\) is the same on both periods for the construction's Heading. Since all nonzero coordinates of \(a\) have grade \((4,2)\) (`Labels/Reference.lean:31` with ActionPremium line 13), `vowel F L a = a` (`Bid/Loan.lean:55`), and `T.leads L a` \(=\beta_m a\).

Extraction and remainder. In the `Branch.Piano` route the output column is `P.pages R v` with \(v=\) the input coordinate vector (`Boasts`). The exported lemmas `Tool.scout` and `Tool.portX` (`FullVolume/Mark/Sanctum.lean:93–102`), `pencil_x` (`Extra/SOURCE_HISTORIES/Pencil.lean:80`), `budgets_orbit` (`Extra/SOURCE_HISTORIES/Replay.lean:66–81`) and `Buys.tiny` (`Replay.lean:50`, \(\zeta(1+s_{m+1})\,\texttt{orbitCost}\le\texttt{barunit}(L_m)\)) give the Heading-explicit bound \(\|(P.\texttt{pages}\,R\,x).x-T.\texttt{leads}\,L_m\,x\|\le\texttt{barunit}(L_m)\,\|\texttt{core}\,x\|\) (`YM.R75.pages_lead`; `Tool.stained` states only the existential form). Because \(a_0=0\), \(\|ue_0+ca\|=|u|+|c|\,\|a\|\); with \(x=a\) and `vowel F L a = a`,
\[
|\rho^p_m-\beta_m|\le\delta_m:=\texttt{barunit}(L_m)=L_m^{-3/8}
\]
(`Bid/Loan.lean:26–27`; `YM.R75.step_scalar`). The leading part \(\beta_m\) is the comparison term; \(\rho^p_m-\beta_m\) is the coefficient-extraction residual (`Gig.leadP`, `MergeProof/Chalet.lean:30–34`, through `Plate.Prints.main`, `FullVolume/Mark/Latch.lean:47–50`, and `Tool.scout`); the output charge \(Wc\cdot I\cdot W_0\) of `stained` is the remainder cost, which enters the next step only through the cone bound and the coin bound `hR`. At the first step, for any two periods at the same \(N\) whose tools carry the same Heading,
\[
|\rho^p_{N-1}-\rho^q_{N-1}|\le 2\,\texttt{barunit}(L_{N-1})
\]
(`YM.R75.two_periods`). Through `Freight` alone the bound is lost: `Responds.tally` supplies a non-covariant existential \(B\), and `S a - B a` small does not localize the \(a\)-coefficient of \(S a\) near any period-free number.

Constants. `Tool.Cap.copies.heading` with `Manus.chamber` gives \(\|T.\texttt{map}^{-1}z\|\le u_m\|z\|\), \(u_m=C(J(m+1))\), hence \(|\beta_m|\ge u_m^{-1}\); `Buys.funds` gives \(u_m\le W.K(J(m+1))\); `Bank` (`Bid/Loan.lean:35–38`) gives \(\texttt{puffs}(L_m)\ge10^5\,W.K(J(m+1)+1)^6(1+s_{m+1})^2\), so \(\delta_mu_m\le 10^{-15}W.K^{-17}(1+s_{m+1})^{-6}\le10^{-15}\) (with `Worth.prices` \(W.K\ge1\), `growth` monotone, `columns_ge` \(s\ge1\)).

Insertion and boundary support. The insertion is `places a 0`, supported on `footprint 0 = stencil.image (wrap n · + 0)` of `localSection G 4` (`Source/Local.lean:106–108`), period free as a subset of the cover and anchored at \(0\) (`Sound.anchored`, line 135). For a nonunit axis \(i\) the plate's main column is `Cub.border … i = prepare H z hs (lark (K z) i hb hr)` (`FullVolume/Panel/Port.lean:74`), whose density is the primary insertion on the incoming representative (`PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Circlet/Pine.lean:52,65`). Its output coefficient is `Guard.mint … (Blush.screen (houseS U x) T …)` (`FullVolume/Panel/Uprise.lean:51,60`), and `mint` is `Raw.build`, whose coordinate vector is `seed + ∑' i, weighted A F o (X i) t (bulk i)` with supports `joint T o (X i)` (`Push/LOCAL_SPLITTING/Raw.lean:56–62`; `Planned/ATOM_GUARDED_LAYOUT/Guards.lean:127`). The bulk terms are indexed by the fragrances of the `Cash` object of the step witness (`PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Blush/Wind.lean:56–65`), which is chosen per period. The door is `gate = duet … (sandboxK U.stock center)` (`FullVolume/Panel/Beam.lean:43`); the forced and boundary entries live in the door's `Tale` (`MergeProof/Memo.lean:12–13`) on the wing set of supports containing \(0\) and gas keys of the incoming keeper (`FullVolume/Panel/Beam.lean:59`).

### 5. Canonical form of the retained coefficient and the exact difference

Claim (**conjectured**). Let \(P\) be the output coefficient at level \(m\) for a column \(v\), with `Format 0 (hol G) (rep N p m)` (`Source/Insertion.lean:52–61`, from `Based.format`). Then \(P.x\) is determined by \(P.\texttt{density}/\texttt{eval}\) up to the projections of the regular terms whose supports wrap.

Sketch. Along the test links `testLinks 4 0 J h` (`Source/Local.lean:68–69`), as \(h\to0\) every plaquette chord tends to \(0\) on the finite torus, so `flags t U = ∅` (`RG/Masks.lean:35`), all masks are the identity (`RG/Masks.lean:42,71`), and every forced term vanishes, since `Format.forcing` requires eligibility and eligibility requires a flagged site in the inventory (`RG/Activities.lean:54–55`). Hence near \(h=0\), `density/eval` \(=x_0+\texttt{places}(\texttt{scaled}(t_m^{-1})\,\texttt{core}\,x)(0)+\sum_i\texttt{regular}_i\) (`Source/Insertion.lean:37–50`). `Format.projects` gives `PiVanish` (vanishing jets through order \(d\), `Source/Local.lean:71–73`) for every regular term with nonwrapping support, and `Sound.projects` (`Source/Local.lean:79–83,141`) identifies the jets of `places c 0` with the label readings of `coords.symm c`. GAP (a): termwise differentiation of the series of regular terms at \(h=0\) (the `supBounds` in `remBound` should give it; not checked). GAP (b): injectivity of the jet reading \(c\mapsto(J,k)\mapsto\partial_h^k\,\texttt{read}(\texttt{scaleJet}\,J\,h)(\texttt{coords.symm}\,c)|_{h=0}\) on labels of degree at most \(d\).

Consequence for the first step. `vac_transfer` (`Extra/SOURCE_HISTORIES/Play.lean:19–20`) gives \(\texttt{eval}_{N-1}=\texttt{push}(\texttt{eval}_N)\), and `Based.unnormalized` (`Source/Insertion.lean:107–110`) gives \(\texttt{density}_{N-1}=L^4\,\texttt{push}(\texttt{density}_N)\). With \(\mathbb E_{b,P}[f\mid V]:=\texttt{push}(\texttt{eval}_Nf)(V)/\texttt{push}(\texttt{eval}_N)(V)\), the block conditional expectation of the bare Wilson measure at coupling \(b\) on side \(Pd_N\),
\[
\rho^p_{N-1}=\Big(\frac{t_{N-1}}{t_N}\Big)^{2}L_{N-1}^4\;\pi_a\,\Pi_0^{-1}j^4_0\,\mathbb E_{b_p,P}\big[\texttt{places}(a)(0)\mid V\big]\;-\;w_p ,
\]
where \(j^4_0\) is the jet map of the sketch, \(\Pi_0^{-1}\) its inverse on labels (GAP (b)), \(\pi_a\) the \(a\)-coordinate on \(W/\mathbb Re_0\), and \(w_p\) the contribution of wrapping regular terms. Exact two-volume difference (same \(N\), periods \(p,q\)):
\[
\rho^p_{N-1}-\rho^q_{N-1}=\Big(\frac{t_{N-1}}{t_N}\Big)^{2}L_{N-1}^4\;\pi_a\Pi_0^{-1}j^4_0\big(\mathbb E_{b_p,P}-\mathbb E_{b_q,Q}\big)\big[\texttt{places}(a)(0)\mid V\big]-(w_p-w_q),
\]
and the leading parts \(\beta_{N-1}\) cancel identically. The coefficient is therefore not witness data (modulo \(w_p\)), in contrast with the individual small-support activities of the scalar reset (review of YM-R69b, finding B6(a)).

### 6. Telescoping search and the first blocked inequality

Native comparisons found are all within one period. The strongest is a telescoping contraction for one tool. `FullVolume/Mark/Booths.lean:40` defines `Gram.Within Q U a := 0 ≤ a ∧ ∀ v, ‖Q.g v − U.g v‖ ≤ a·r·‖v‖` for two input coin families on the same desk; `communes` (line 47) bounds the output coordinate difference by \(\zeta(ts)\,\texttt{orbitCost}\,\|x\|\); `revenue` (line 74) proves that one step of the same `Tool P` (same \(N,p,m\)) maps `Within t` to `Within (t/2)`, using `bank0` (lines 67–72, \(4s\,\texttt{barunit}\le1\)). Other one-period comparisons: `FullVolume/Glide/Kiosk.lean:31` (`tickets`, two runups on the same `Ops L N p`); `FullVolume/Gables/Vendee.lean:57–62` (`shapes`, `CauchySeq (fun n => (f n).x)` along cutoffs \(n\) at fixed \(p\)); `AnalyticBridge/VERIFIED_RESET_STEP/Comparison.lean` (one side, one listing; cited from the YM-R69b review). Searches: `grep -rln -E 'LipschitzWith|LipschitzOn|dist \(' Extra/SOURCE_HISTORIES MergeProof FullVolume/Mark FullVolume/Gables FullVolume/Panel Source` (hits outside `Booths.lean` are `MergeProof/West/Erl.lean`, `MergeProof/North/{Blot,Wraith,Pond}.lean`, none containing a second period argument); `grep -rn -E 'rep N p [^ ]+\)?.*rep N q' lean/YM` returns only `path_shared` (`RG/History.lean:226` and two copies).

A cross-period telescope along the native kernels would therefore have the form \(\Delta_m\le\Delta_{m+1}/2+\eta_m(P,Q)\) in the `Within` metric, where \(\eta_m\) compares the tools `castT` of the two periods on a common chart. Its first term is at the first step: the two top voices have \(x=v\) and zero regular part on both periods, so \(\Delta_N\) involves only the forced input of `summit` (not traced, see below) and \(\Delta_{N-1}\) is essentially \(\eta_{N-1}\). On the action quotient \(\eta_{N-1}\) is \(|\rho^p_{N-1}-\rho^q_{N-1}|\), the quantity of §5. No native statement compares two tools, two plates, or two `Spring` witnesses on different periods.

The first blocked inequality. A dyadic Cauchy comparison of \(\lambda_t\) needs, at the first step,
\[
|\rho^p_{N-1}-\rho^q_{N-1}|\le \Lambda\,|b_p-b_q|+V(P,Q),\qquad \sum_k\big(\Lambda|b_{p_k}-b_{p_{k+1}}|+V(P_k,P_{k+1})\big)<\infty ,
\]
with \(\Lambda\) a Lipschitz constant in the bare coupling of the functional in §5 (formally \(\pi_a\Pi_0^{-1}j^4_0\) applied to \(\partial_b\mathbb E_b[\cdot\mid V]=-\mathrm{Cov}_b(\cdot,S\mid V)\)) and \(V\) a same-coupling two-volume estimate for the block conditional expectation. Neither exists among the native statements located. The native tuning input is `Running` (`RG/History.lean:220–221`): for each \(\varepsilon>0\), eventually in \(N\), \(|b_p-b_q|\le2\varepsilon\,\texttt{scale}\ N\) uniformly in \(p,q\); and both couplings lie in the period-free band and in the common interval \([\texttt{low}\ N,\texttt{high}\ N]\) (`RG/History.lean:209`, `FullVolume/Arc.lean:21–22`). None of these decays in the period, so even with \(\Lambda\) and \(V\) the coupling part requires the tuning comparison of YM-R69b at the top level.

### 7. Quantitative insufficiency and a certificate-level counterexample

From §4 and \(|\log|x|-\log|y||\le|x-y|/\min(|x|,|y|)\), with \(|\rho^{p}_m|\ge|\beta_m|-\delta_m\ge u_m^{-1}(1-\delta_mu_m)\):
\[
\big|\log|\lambda^p_t|-\log|\lambda^q_t|\big|\le\sum_{m=t}^{N-1}\frac{2\delta_mu_m}{1-\delta_mu_m}\le\frac{2\cdot10^{-15}}{1-10^{-15}}\,(N-t).
\]
This bound does not depend on \(p,q\). Along a dyadic chain \(P_k=2^kP_0\) its sum over \(k\) diverges for every fixed \(N>t\), and at fixed periods it grows linearly in \(N\). Counterexample to the inference "the native per-period certificates imply \(\lambda^{p_k}_t\) is Cauchy in \(k\)": the certificates of §4 constrain each period separately to \(\rho^{p}_m\in[\beta_m-\delta_m,\beta_m+\delta_m]\). The choice \(\rho^{p_k}_m=\beta_m+(-1)^k\operatorname{sgn}(\beta_m)\,\delta_m\) satisfies them for every \(k\); then \(|\lambda^{p_k}_t|=\prod_m(|\beta_m|+(-1)^k\delta_m)\), and \(\big||\lambda^{p_k}_t|-|\lambda^{p_{k+1}}_t|\big|\ge2\delta_{N-1}\prod_{m<N-1}(|\beta_m|-\delta_m)>0\) for all \(k\) (bound the factors \(m<N-1\) of the larger product from below by \(|\beta_m|-\delta_m\)). This is a statement about the certificates only; it does not show that the actual conditional expectations of §5 alternate (compare finding A6 of the YM-R69b review).

### 8. Kernel check

`ledger/evidence/YM-R75/ActionScalar.lean` (SHA-256 `578e64c7…41731`) consists of lines 2–49 of `Integration/WilsonMeasuredPublicEntranceActionInvariant.lean` and lines 3–59 of `Integration/WilsonMeasuredPublicEntranceActionPremium.lean`, copied verbatim because these two modules are not in the compiled replay (SHA-256 of the sources `811fc9a9…86e6`, `84deb6bb…f52f`), followed by the section `YM.R75`. Exact statements:

- `heading_scalar`: for `G.Simple` and any `T : Heading F` with `F : Frame G 4`, `∃ β : ℝ, β ≠ 0 ∧ T.map (F.coords (square4 G)) = (β:ℂ) • F.coords (square4 G)`.
- `pages_lead`: for any `Tool P`, `h : P.Cap B Y W D T u ζ v X`, `hw : Well …`, coins `R` with `‖R i‖ ≤ columns (m+1) · ‖core (axis i)‖`, and any `x`: `F.coeffSize ((P.pages R x).x − T.leads (H.S.block m) x) ≤ barunit (H.S.block m) · F.coeffSize (F.core x)`.
- `step_scalar`: with the same hypotheses at \(d=4\), if `(P.pages R a).x = (c:ℂ) • e0 + (ρ:ℂ) • a` and `T.map a = (β:ℂ) • a`, then `|ρ − β| ≤ barunit (H.S.block m)`.
- `two_periods`: for tools `P₁ : Tool F H N p m`, `P₂ : Tool F H N q m` whose `Cap` hypotheses carry the same `T`, with outputs in the plane with coefficients `ρ₁, ρ₂`: `|ρ₁ − ρ₂| ≤ 2 · barunit (H.S.block m)`.
- Auxiliary: `act_zero`, `core_act`, `vowel_act`, `act_ne`, `plane` (real invariant vectors have real coefficients on \(e_0,a\)), `size_plane`.

Command, from `docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R75` with `PACKAGES` the compiled Lake package directory of the pinned build and `REPLAY_LIB` the `lib` directory of the private YM-O10 replay, both mounted read-only:

```sh
bash check.sh PACKAGES REPLAY_LIB ActionScalar
```

Output (19 s, one CPU): Lean 4.32.0, no errors or warnings, and the four axiom reports recorded in `ledger/evidence/YM-R75/lean-audit.txt`, each `[propext, Classical.choice, Quot.sound]`. The hypotheses of `two_periods` are exactly what is not exported natively: a common Heading (§4) and the plane form of the outputs (from `Heard.moves` and `plane`).

## Not done / not checked

- The formal scalar \(\lambda\) on `terminal` (Result item 2) is left to the Codex author. No restated `ledgerHere` exporting the Heading `Seal.donne(…)` was written, so `two_periods` is not yet instantiated on the run.
- The identification of the Heading in `Tool.Cap` for `castT` with `Seal.donne(…flight…)` is read from the proof term of `ledgerHere`; no restated lemma exports it.
- GAPs (a), (b) of §5; the wrapping term \(w_p\) is not bounded here (the YM-R69b tail bounds concern the scalar reset, not these coefficients).
- The tint and ink contributions of the top voice to the first-step shot (`FullVolume/Mark/Slate.lean:24–25`) were not traced; `OnTop.germ` makes the regular input zero, the forced input of `summit` was not opened.
- Of the Lipschitz-search hits in §6 only `FullVolume/Mark/Booths.lean` was read; the other four were screened for a second period argument only.
- No value of \(\beta_m\) was computed (`Seal.revealed`, `Planned/PRIMARY_INTEGRAL_295/East.lean:169–171`, gives it through the free-field trace of the stencil).

## Questions for the strategist

1. Is a restated `ledgerHere` exporting `Seal.donne(…, Warehouse.flight H N m, …)` within the Codex author's formal specialization, or should it be part of this packet?
2. Should the next step target \(\Lambda\) (the coupling sensitivity of the first-step functional at large bare coupling, where it is expected to be of order \(b^{-2}\)) or \(V\) (exponential decay of the block-constrained fluctuation covariance on the torus)?

## Resume here

Done: the chain, the scalar, the first-step comparison with its constants (kernel-checked in abstract form), the canonical formula with two GAPs, the one-period telescope and the first blocked inequality. Next: (i) a restated `ledgerHere` exporting the Heading, to instantiate `two_periods` on the run; (ii) trace the forced input of the top voice in the first shot; (iii) attack \(\Lambda\) at large bare coupling.
