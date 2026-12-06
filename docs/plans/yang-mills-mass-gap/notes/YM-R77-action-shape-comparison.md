# YM-R77. Normalized action shape on two actual volumes and tunings

Request R-28 of the PI. Author: Claude Opus 5.5 worker. Not reviewed.

November source paths below are relative to
`OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317:lean/YM/`; every cited line was opened
in this session, and `git rev-parse HEAD` in the read-only checkout printed that pin. The
kernel-checked declarations of the Codex author are those of `ledger/evidence/YM-R69b/NativeActionScalar.lean`
on this branch (`notes/YM-R69b-action-shape.md`). New Lean is in `ledger/evidence/YM-R77/`.

Notation. \(R\) is the selected run (`PhysicalNext.Repeat.Legato.Run`), \(N\ge R.t(4)\) the cutoff,
\(p,q\) two period indices with physical periods \(P_p<P_q\), \(b_\rho=\texttt{R.tuning.beta}\ \rho\ N\)
the selected bare coupling of period \(\rho\), \(y\) the action label, \(\iota_N(y)(x)\) the common bare
action cylinder at site \(x\), and \(D_\rho(t;h)\) the connected smear of \(\iota_N(y)\) with test array
\(h\) on the torus of period \(\rho\) in the Wilson law at coupling \(t\).

## Result

1. **Tuning input.** The Wilson coupling of every row of period \(p\) is the retained root:
   `R.family.beta N p = R.tuning.beta p N`, and it is positive. Its value is fixed only by choice;
   the source relates two periods only through period-independent bounds. No kernel-checked
   statement contains the Wilson laws of two volumes. **kernel-checked** (`YM.R77.family_beta`,
   `YM.R77.family_beta_pos`); **source-claims** for the absence of a cross-period relation.
2. **Objects.** The action token is \(\langle 4,y\rangle\), \(y=F.\mathrm{coords}(\texttt{Trace.square4}\ G)\);
   the common smear normalization is the native \(a_N^{8}\,t(\mathrm{place}\,x,\mathrm{place}\,x')\)
   of `Extraction.Order.smears`; there is no native separation parameter, and a separation is the
   support of the test. **source-claims**.
3. **Volume and tuning terms.** With \(\Delta=D_p(b_p;h)D_q(b_q;g)-D_q(b_q;h)D_p(b_p;g)\),
   \(V\) the same-coupling two-torus cross product and \(W\) the same-torus two-coupling cross product,
   \(D_q(b_p;g)\,\Delta=D_q(b_q;g)\,V+D_p(b_p;g)\,W\) identically. All three are homogeneous of degree
   four in the insertion scale \(s\), so \(s\) never enters a normalized comparison; only \(W\) carries
   the tuning, through the signed three-point coupling response. **conjectured** (algebra and the
   finite-volume susceptibility formula, on paper).
4. **Genuine inequality (no gap assumed).** On every actual row, at its selected coupling and at
   every nonnegative coupling, centered smears of the bare action placed in the open half of any
   native cut have nonnegative reflected correlations, satisfy the Cauchy–Schwarz inequality, and
   the reflected correlation \(H(\tau)\) of a smear translated by \(\tau\) along the cut axis satisfies
   \(\|H(\tau+\sigma)\|^2\le H(\tau)H(\tau+2\sigma)\). **kernel-checked** (`YM.R77.bare_action_gram`,
   `YM.R77.row_gram`, `YM.R77.log_convex`, `YM.R77.midpoint_convex`). Consequently a far reflected
   reference is bounded below by a nearer one times a power of the one-step shape. **conjectured**
   (one line of algebra from the kernel-checked statement).
5. **Ratio inference.** \(|r_p-r_q|=|\Delta|/|D_p(g)D_q(g)|\). An absolute bound on \(\Delta\) never
   yields a ratio bound: the affine insertion freedom and an exact two-dimensional family with
   identical normalized shapes but arbitrary absolute normalizations and different tunings are
   countermodels. A ratio bound does follow from a bound on \(\Delta\) relative to near reflected
   references together with a lower bound on the one-step reflected shape in each row.
   **conjectured** (paper proofs; exact formulas).
6. **First unproved estimate.** A cutoff-uniform, dyadically summable bound on the same-torus
   tuning term \(W\) relative to its two reference correlations, that is, on the change of the
   larger box's normalized shape between the two selected couplings. The source supplies no
   decaying bound on \(|b_p-b_q|\), and no a priori bound on the normalized three-point response.
   GAP. **inconclusive**.

## Labels

| Item | Label | Basis |
|---|---|---|
| 1 | kernel-checked; source-claims | §1, §7 |
| 2 | source-claims | §2 |
| 3 | conjectured | §3 |
| 4 | kernel-checked (displayed statements); conjectured (consequence) | §4, §7 |
| 5 | conjectured; the two-dimensional formulas are elementary and written out | §5 |
| 6 | inconclusive (GAP) | §6 |

## Evidence

### 1. Accessibility of the tuning input

**Where the rows' coupling comes from.** For a `Family` \(C\), `Source/Construction.lean:38` defines
`beta N p := C.path.β N p N`, and line 40 defines `omega N p F := moment (C.beta N p) F`, the
expectation in `Wilson/Law.lean:87,99` (`law G n β`, the prior with density \(e^{-\beta\,\mathrm{energy}}\)
normalized; `energy` and `bare` at lines 29 and 58). By `RG/History.lean:202`,
`History.β N p m := (rep N p m).beta`. For the selected run (`FullVolume/Cross.lean:30–48`),
`Run.family` uses the path `Issue.trail R.T` (`FullVolume/Cross.lean:53`), and
`Issue.trail V := A.B.bake.make V.history` (`Extra/SOURCE_HISTORIES/Issue.lean:96`) with
`Recipe.make _ T := ⟨a, T⟩` (`Shoot/Race.lean:56`). Hence `R.family.path.rep N p = R.T.history N p`.

**Where the tuning is stored.** The field `tuning : FullVolume.Chosen kit T`
(`FullVolume/Cross.lean:41`) has `arc p N`, a real `beta p N`, `found` and
`central : (arc p N).replay (beta p N) = T.history N p` (`FullVolume/Rods.lean:53–58`). The field
`Arc.top : ∀ x ∈ Icc left right, (replay x N).beta = x` (`FullVolume/Arc.lean:58–64`) gives
`R.family.beta N p = R.tuning.beta p N`; this is `YM.R77.family_beta` (§7). The conjunct of
`realized` at `FullVolume/Cross.lean:87` records the same identification. The value is produced by
choice: `FullVolume/Rods.lean:48–49` takes `Classical.choice` of an arc for every \((p,N)\), and the
proof of `rod` (lines 61–80) chooses a root `k p N` on that arc for every \((p,N)\) separately
(line 64).

**What is recorded about two tunings.** Only bounds that hold for each period with
period-independent constants: the band \(b_p\in[\hat\beta_N/2,2\hat\beta_N]\) (`RG/History.lean:209`,
required by `Selected.represents`, line 227) with \(\hat\beta_N>1\) (`Fits.delayed`, line 98), which
gives `YM.R77.family_beta_pos`; the drift bound of `Transfer` (lines 214–218); `reaches` (line 230);
`Running` (lines 220–221); and `path_shared` (line 226), which equates path dictionaries only. The
best two-period consequences recorded on this branch are the cap \(N/32\) and a little-o of the
logarithmic scale (`notes/YM-R69b-selected-tuning.md`, item 3); neither decays in the period.

**What the kernel-checked declarations contain.** `bareSmear K N q y test`
(`ledger/evidence/YM-R69b/NativeActionScalar.lean:189–193`) integrates against `K.omega N q`, the
Wilson law at `K.beta N q` on `K.side N q`. `bare_scale` (lines 214–223) and `bare_shape`
(lines 225–234) are stated for one pair \((N,q)\); `bare_placement` (lines 196–208) shows that the
bare cylinder contains no coupling and no period apart from its torus. `smear_shape`
(lines 176–186) has two period indices but one Wilson law. The tuning input is therefore accessible
as named terms with existence-only properties. No numerical evaluation of an actual row is
possible; hardware was used only for Lean checks and finite controls.

### 2. Action token, smear normalization and separations

- **Token.** `Trace.square4 G := (1/4) • ∑ i, ∑ j, pair G i j i j`
  (`TraceExtension/Foundation/Dilate.lean:66`), with coordinates \(y=F.\mathrm{coords}(\texttt{square4}\ G)\)
  in \(F=(\texttt{Labels.frames}\ G).\texttt{level}\ 4\). In the public register the token is
  \(\langle4,y\rangle\in\) `C.book.Token` (`Euclid/Register.lean:88`, `Extraction/LatticeFamily.lean:20`).
  Its native field on period \(\rho\) is `C.O N ρ y = (factory 4 N ρ).cylinder (localSection 4) y`
  (`Source/Construction.lean:42`), that is, `initial` evaluated on \(T_\rho^{-1}y\)
  (`Source/Insertion.lean:77–87`). The common bare field is
  \(\iota_N(y)(x)=\texttt{initial}(\ldots,N,\rho,y,x)=a_N^{-4}\theta_N^{-2}\,\texttt{places}(y,x)\)
  (`bare_placement`); `YM.R77.bare_cylinder` shows \(\iota_N(y)=O_{N,\rho}(T_\rho y)\).
- **Smear normalization.** `Extraction/Limits.lean:24–27`:
  `smears N p v t = (a_N)^(4n) * ∑ r, t (cells C N p r) * C.numeric N p v r`, with
  `cells r = (place (r i))_i` and `place x = gridPoint N (lift x)`, the centered representative in the
  fundamental cell (`Lattice/Scale.lean:157–160`); `numeric` is the uncentered moment
  (`Extraction/LatticeFamily.lean:68–72`). For \(n=2\) the normalization is \(a_N^8\) with test
  values at physical positions. A test `t : Test 2` is a smooth compactly supported function on the
  configuration space of two distinct points (`Euclid/Test.lean:17–18`), and it is admissible on
  period \(p\) when its support lies in `Inside S p 2`, the open cube of half-side \(P_p/2\)
  (`Extraction/Patch.lean:19,31`). The connected smear subtracts \(a_N^8\sum t\,\langle O\rangle\langle O\rangle\);
  the one-point function is translation invariant (`anchored`, `Extraction/LatticeFamily.lean:87–91`).
  The arrays of `smear`/`bareSmear` in R69b include these weights.
- **Separations.** There is no native separation parameter. A fixed physical separation is the
  support of a test: e.g. \(h=f\otimes f(\cdot-a\,e)\) and \(g=f\otimes f(\cdot-b\,e)\) for a bump \(f\),
  both admissible on the smaller period, hence on both. For the reflected version (§4) the two
  points are a smear and its mirror image across a native cut (`Cells/Cut.lean:40–60`): a site at
  distance \(r\) from a link seam and its image are \(2r+1\) lattice steps apart, so a translation by
  \(\sigma\) lattice steps changes the separation by \(2\sigma\), physically \(2a_N\sigma\). A native cut
  exists on both tori because every side is divisible by four (`Lattice/Scale.lean:26,69`).

### 3. The cross product after removing the scalar: volume and tuning terms

Write \(D_\rho(t;h)=\sum_{x,x'}h_\rho(x,x')\operatorname{Cov}_{\rho,t}(\iota_N(y)(x),\iota_N(y)(x'))\),
with \(h_\rho\) the native weights of one physical test on the torus of \(\rho\). The rows are
\(D_p(b_p;\cdot)\) and \(D_q(b_q;\cdot)\); the PI's comparison is
\[
\Delta=D_p(b_p;h)\,D_q(b_q;g)-D_q(b_q;h)\,D_p(b_p;g).
\]

**Removing \(s\).** Replacing \(y\) by \(sy+c\,e_0\) (real \(s\neq0\)) multiplies every \(D\) by \(s^2\)
(`centered_core`, `centered_smul` on this branch), hence \(\Delta\) by \(s^4\). In the native
normalization \(D^{\mathrm{nat}}_\rho=\gamma_{N,\rho}^{-2}D_\rho\) with \(\gamma_{N,\rho}\neq0\) from `bare_scale`,
so \(\Delta^{\mathrm{nat}}=(\gamma_{N,p}\gamma_{N,q})^{-2}\Delta\). The vanishing of \(\Delta\) and the
normalized difference \(r_p-r_q=\Delta/(D_p(b_p;g)D_q(b_q;g))\), \(r_\rho=D_\rho(h)/D_\rho(g)\), are the same
in every prescription; the size of \(\Delta\) is not. The insertion term of the absolute comparison
(the change of terminal matrices) is absent from the shape: both rows use one bare field, and the
period-dependent scalars \(\gamma\) cancel from each ratio.

**Exact split.** Put
\[
V=D_p(b_p;h)D_q(b_p;g)-D_q(b_p;h)D_p(b_p;g),\qquad
W=D_q(b_p;h)D_q(b_q;g)-D_q(b_q;h)D_q(b_p;g).
\]
\(V\) compares the two tori at the same coupling \(b_p\), with the same bare field and the same physical
tests (the volume term). \(W\) compares two couplings on the same torus \(q\) (the tuning term).
Expanding both sides gives the polynomial identity
\[
D_q(b_p;g)\,\Delta=D_q(b_q;g)\,V+D_p(b_p;g)\,W ,
\]
equivalently \(r_p-r_q=[r_p-r_q(b_p)]+[r_q(b_p)-r_q(b_q)]\) wherever the three references are nonzero.
The multiplier \(D_q(b_p;g)\) is the reference correlation of the larger torus at the smaller torus's
tuning. By §4 it is nonnegative for a reflected reference, since \(b_p>0\). The finite Wilson law
exists at every real coupling (`Wilson/Law.lean:58–99`), so every term is defined; no theory of the
terminal matrices at intermediate couplings is used.

**Where the dynamics enters.** On the fixed torus \(q\) the bare cylinders do not depend on the
coupling (`bare_placement`). With \(S_q\) the Wilson energy and
\(K_q(t;h)=\sum h_q(x,x')\,\kappa_3^{q,t}(\iota(x),\iota(x'),S_q)\) the signed three-point coupling
response, finite-volume differentiation gives \(\partial_tD_q(t;h)=-K_q(t;h)\), and
\[
W=\int_{b_p}^{b_q}\big[D_q(b_p;g)\,K_q(t;h)-D_q(b_p;h)\,K_q(t;g)\big]\,dt
\]
(the endpoint form of `notes/YM-R69b-action-shape.md`, with \(t_0=b_p,t_1=b_q\)). Only endpoint
references multiply the response, so intermediate zeros are allowed. Where the references do not
vanish, \(\partial_t\log r_q(t)=K_q(t;g)/D_q(t;g)-K_q(t;h)/D_q(t;h)\): the tuning enters the shape
through the difference of the logarithmic coupling derivatives at the two separations. This
quantity is homogeneous of degree zero in \(s\); removing the normalization does not remove it.
Heuristically (asymptotic scaling, from memory, unverified), if \(D_q(t;\cdot)\) decays like
\(e^{-M(t)\,\ell}\) at physical separation \(\ell\), then \(\partial_t\log r_q\approx-(\ell_h-\ell_g)\,\partial_tM\)
with \(\partial_t\log M\) of order one, because a change of bare coupling at fixed cutoff changes the
physical unit. So the shape detects the tuning at first order with an order-one coefficient.

### 4. Reflection positivity on the actual rows

The November source proves reflection positivity of the actual Wilson lattice for all nonnegative
couplings, `YM.Slice.reflected_positive` (`Slice/Reflection.lean:98`), in the form `Positive G β C`
of `Cells/Cut.lean:116–117`: for every gauge-invariant, measurable, bounded function \(F\) local on the
open half `C.sector` (`Interior`, lines 109–113), \(0\le\) `moment β (F · star (F ∘ C.pullC G))`.
It also proves the Cauchy–Schwarz inequality for the form `form β C P Q`, `YM.Cells.cauchy`
(`Cells/Polar.lean:48–49,70–86`). The new file specializes these to the action rows.

For a finite set \(s\) of sites, weights \(f\), a label \(v\), a coupling \(t\) and a translation \(\tau\), let
\(X_\tau=\sum_{o\in s}f(o)\big(O_{N,q}(v)(o+\tau)-\langle O_{N,q}(v)(o+\tau)\rangle_t\big)\) (`shifted`); with
\(v=T_qy\) this is a centered smear of the common bare action (`bare_cylinder`). Put
\(H_t(\tau)=\) `form t C X_τ X_τ`, the connected correlation of the smear with its mirror image. The
kernel-checked statements are:

- `gram_at`, `bare_action_gram`: if the footprints of the sites of two smears lie in `C.sector`
  and \(t\ge0\), both reflected correlations are nonnegative and
  \(\|\mathrm{form}(X_1,X_2)\|^2\le\|\mathrm{form}(X_1,X_1)\|\,\|\mathrm{form}(X_2,X_2)\|\).
  `row_gram` is the instance at the row's own coupling \(b_q\), positive by `family_beta_pos`.
- `form_translate`: \(\mathrm{form}(X_{\tau_1},X_{\tau_2})=\mathrm{form}(X_{\tau_1+\sigma},X_{\tau_2+\bar\sigma})\) for every
  \(\sigma\), where \(\bar\sigma\) is the mirror image (`pull_translate`, `mean_translate`,
  `shifted_translate`; translation invariance via `Wilson/Symmetry.lean:98–110` and
  `Source/Construction.lean:70–71`).
- `log_convex`, `midpoint_convex`: for \(\sigma=k\,e_{\mathrm{pos}}\) along the cut axis (`flip_axis`:
  \(\bar\sigma=-\sigma\)), if the smears at \(\tau\) and \(\tau+2\sigma\) lie in the open half, then
  \(H_t(\tau)\ge0\), \(H_t(\tau+2\sigma)\ge0\), and
  \[
  \|H_t(\tau+\sigma)\|^2\le H_t(\tau)\,H_t(\tau+2\sigma).
  \]

These hold for every period, every cutoff \(N\ge R.t(4)\) and every \(t\ge0\), in particular at
\(b_p\), at \(b_q\), and along the whole interpolation of §3. Nothing about a gap, clustering or a
nonzero correlation is assumed. They are homogeneous in \(s\) (both sides of degree four).

**Consequences** (conjectured, elementary). Along an arithmetic progression \(\tau_j=\tau_0+j\sigma\)
inside the half, \(j\mapsto\log H_t(\tau_j)\) is convex where positive, so the one-step shape
\(H_t(\tau_{j+1})/H_t(\tau_j)\) is nondecreasing in \(j\) (the effective mass is nonincreasing) and
\[
H_t(\tau_k)\ \ge\ H_t(\tau_0)\,\Big(\frac{H_t(\tau_1)}{H_t(\tau_0)}\Big)^{k}.
\]
This is a lower bound for the far reflected reference correlation in terms of a near one and one
short-step shape, in each row separately; it bounds the decay rate from above, which is the
direction opposite to a mass gap. If \(H_t(\tau_j)=0\), then \(H_t\) vanishes at every midpoint of
\(\tau_j\) and an admissible \(\tau_{j+2i}\): zeros of the reflected reference propagate to larger
separations, never to smaller ones. The inequalities constrain each row; they relate no two rows.

### 5. Ratio inference and countermodels

**Exact relation.** For nonzero references, \(|r_p-r_q|=|\Delta|/|D_p(b_p;g)D_q(b_q;g)|\). An absolute
bound \(|\Delta|\le\varepsilon\) gives \(|r_p-r_q|\le\varepsilon/|D_p(g)D_q(g)|\), which is vacuous unless the
product of references is bounded below in the same normalization.

**Countermodel 1 (affine freedom, in the actual theory).** Every hypothesis available for the actual
rows (`bare_shape`, `bare_scale`, the statements of §4, the band and drift bounds) is invariant under
\(y\mapsto sy+c\,e_0\). Under this change \(\Delta\mapsto s^4\Delta\) and every ratio is unchanged. Hence no
argument from these hypotheses can turn an absolute bound on \(\Delta\) into a ratio bound. In the
native normalization the actual scale factor is \((\gamma_{N,p}\gamma_{N,q})^{-2}\), the R-20 coefficient,
and in the bare normalization it contains the explicit \((a_N^{-4}\theta_N^{-2})^4\) of `bare_placement`;
neither is a shape datum.

**Countermodel 2 (identical shapes, different tunings and normalizations; exact).** Take
two-dimensional \(\mathbb Z_2\) Wilson theory on a periodic torus of \(A\) plaquettes, plaquette weight
\(e^{\beta\eta_f}\), \(s=\tanh\beta\). The link-to-flux map is a group homomorphism onto the even-parity
flux configurations, with fibers of equal size, so the fluxes are independent with
\(\mathbb E\eta_f=s\), conditioned on \(\prod_f\eta_f=1\) (the parity argument of
`notes/YM-R69b-selected-tuning.md`). Then, for \(f\neq g\) and \(u=s^A\),
\[
\langle\eta_f\rangle=\frac{s+s^{A-1}}{1+u},\qquad
\langle\eta_f\eta_g\rangle-\langle\eta_f\rangle\langle\eta_g\rangle=\frac{s^{A-2}(1-s^2)^2}{(1+u)^2}=:c_A(s)>0,
\]
since \((s^2+u/s^2)(1+u)-(s+u/s)^2=u(s-1/s)^2\). The connected correlation of plaquette energies is
the same for every pair of distinct plaquettes. Therefore, for every separated test pair,
\(D(h)=c_A(s)\sum_{x\neq x'}h(x,x')\), the normalized shape is the purely geometric ratio
\(\sum h/\sum g\), the same in every row, and \(\Delta=0\) for every pair of volumes and tunings. Yet
the absolute ratio \(c_{A_p}(s_p)/c_{A_q}(s_q)\) takes every value in \((0,\infty)\), the reference
correlation is exponentially small in the area, and the theories differ (\(\langle\eta_f\rangle\) differs
when \(s_p\neq s_q\)). The rows satisfy §4 (positivity; log-convexity holds with equality). So exact
agreement of normalized shapes across volumes reconstructs neither the absolute field normalization
nor the tuning. The analogous exchangeability holds in R69b's layered four-dimensional control.

**When a ratio bound is legitimate.** Suppose, for reflected tests, a normalized bound
\(|\Delta|\le\varepsilon\,H_p(\tau_0)H_q(\tau_0)\) relative to a near reference \(\tau_0\) (a scale-free statement),
and one-step shapes \(H_\rho(\tau_1)/H_\rho(\tau_0)\ge\rho_0>0\) in both rows. Then by §4, with the far
reference at \(\tau_k\),
\[
|r_p-r_q|\le \varepsilon\,\frac{H_p(\tau_0)}{H_p(\tau_k)}\frac{H_q(\tau_0)}{H_q(\tau_k)}\le\varepsilon\,\rho_0^{-2k}.
\]
The same applies to \(V\) and \(W\) separately. Thus the small-reference problem reduces to one
short-step shape lower bound per row, plus normalized (not absolute) bounds on the cross products.

### 6. The first unproved estimate

For one dyadic pair \(P_q=2P_p\), reflected tests at two fixed physical separations inside the common
half, and the larger torus:
\[
\limsup_{N\to\infty}\ \frac{|W_N|}{H^{q}_{b_{N,p}}(\tau_0)\,H^{q}_{b_{N,q}}(\tau_0)}\ \le\ e_k,
\qquad \sum_k e_k<\infty .
\]
Equivalently, the normalized shape of the larger torus changes by a summable amount between the two
selected couplings. Available bounds fail quantitatively: the source gives \(|b_p-b_q|\le N/32\)
(on this branch), and the only a priori bound on the logarithmic coupling derivative of a moment is
the oscillation of the Wilson energy, of order \(6(P_qd_N)^4\) times the maximal plaquette price
(`Wilson/Law.lean:29`). For a reflected correlation even this fails, since the integrand
\(X\,\Theta\bar X\) has no pointwise sign. By the heuristic of §3 the coefficient of \(|b_p-b_q|\) is
of order one, so the estimate requires the selected tunings themselves to differ summably; this is
the tuning comparison of R69b, not a consequence of removing the normalization. GAP. The next
estimates are the normalized same-coupling volume term \(V\) and the one-step shape lower bound of §5.

### 7. Replay

`ledger/evidence/YM-R77/ActionReflection.lean` imports only compiled November modules
(`YM.FullVolume.Cross`, `YM.Slice.Reflection`, `YM.Cells.Polar`,
`YM.TraceExtension.Foundation.Dilate`). Two short lemmas are restated from
`Integration/WilsonPositionOriginalDiagnosticReflected.lean:22–36`, a module outside the replay. From
`docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R77`, with `PACKAGES` the Lake package directory
of the pinned build and `REPLAY_LIB` the `lib` directory of the private YM-O10 replay:

```sh
bash check.sh PACKAGES REPLAY_LIB ActionReflection
```

Output (offline `ym-lean:4.32.0`, one CPU, about 10 s): no errors, no warnings, and fifteen axiom
reports, each `[propext, Classical.choice, Quot.sound]` (`flip_axis`: `[propext, Quot.sound]`),
recorded in `ledger/evidence/YM-R77/lean-audit.txt` with the file's SHA-256.

## Not done / not checked

- No estimate of \(V\), \(W\) or the one-step shape on the actual rows; no value of any actual row.
- The derivative formula \(\partial_tD=-K\) and the integral form of \(W\) are not kernel-checked.
- The geometric statement that a test of physical separation \(\ell\) is realized by native cuts and
  translations at every cutoff (parity of \(d_N\ell\)) is described, not formalized.
- The order-one coefficient of the tuning response is a heuristic from asymptotic scaling.
- Countermodel 2 uses \(\mathbb Z_2\) in two dimensions, not a simple compact Lie group in four.

## Questions for the strategist

1. Should the next step target the normalized tuning term \(W\) on one torus (a single-box,
   two-coupling question), or first test whether R-20's coefficient comparison changes the tuning
   data that \(W\) needs?

## Resume here

Done: accessibility, objects, the exact split, the kernel-checked reflection inequalities, the ratio
analysis and the exact two-dimensional countermodel. In progress: a finite three-dimensional
transfer-matrix control with nontrivial shapes.
