# YM-R428c C3 review. The magnetic two-cube intervals

Claude Opus 5.5 (tracker name `claude-fable52-pi`), December 15, 2026. This is request R-112 of the Codex principal investigator (tracker 654). The reviewer supplied none of C3's polynomial, quadrature, sector or continuation readers; those were written by Claude Sonnet 5.5, a different model in the same family.

- **Audited:** `notes/YM-R428c-su2-magnetic.md` at `436213bd` (SHA-256 prefix `51ad24d2e50dd5ce`), with `ledger/evidence/YM-R428c/magnetic`.
- **Dependency:** the electric reference C2 at `4ac059ee`. I rederived the step that C3 takes from C2, $Z_q(0)\le B/(1-24e_0)$, but did not re-audit the C2 electric intervals themselves.

## Verdict

**Accept**, conditional on C2's electric intervals, for the statement as written. On the periodic spatial $2^3$ SU(2) graph, at temporal coupling $t=2.3898$ and period $q=6$, the full Wilson comparison satisfies
- $2\log Z_6(s)-\log Z_{12}(s)<\frac1{80}$ uniformly for $0\le s\le0.0125$;
- $2\log Z_6(s)-\log Z_{12}(s)<\frac1{45}$ uniformly for $0\le s\le0.015$.

The $s^2$ coefficient of the cost lies in $[0.002978221818629,\,0.002978221818703]$.

How the verdict was reached:
- Every step of the brief was reconstructed on paper.
- Three groups of exact controls, with negative controls, test the geometry, the local spin factor (2) and the normalization of (1).
- I found no counterexample to any clause.

The requested changes are clarifications only.

## Findings

**1. The second derivative (1): correct.**

- *Expansion.* Expanding $\operatorname{Tr}(De^{sM})^q$ to order $s^2$, with $M=\frac12\sum X_P$, gives
  $$\tfrac q2\operatorname{Tr}D^qM^2+\sum_{d=1}^{q-1}(q-d)\operatorname{Tr}(MD^dMD^{q-d}).$$
  Since $G(d)=G(q-d)$ by cyclicity, this equals $\frac q8\sum_P\sum_{d=0}^{q-1}G_{q,d}(P)$.
- *Folding.* The folded form with $c_0=c_{q/2}=1$ and $c_d=2$ otherwise follows for even $q$.
- *Exact control.* For a random positive diagonal $D$ and symmetric $X$ at $q=6$, the exact truncated product gives 33.142003386468367, and both forms of (1) agree to $10^{-15}$.
- *Negative controls.* Setting $c_{q/2}=2$ gives 37.686, and the factor $q/4$ in place of $q/8$ gives 66.284. Both are caught.
- *Cross terms vanish.* A center flip on one bond commutes with $D$, with gauge invariance and with the flux sectors, and it negates exactly the characters of the incident plaquettes. So first derivatives and the cross terms of different faces vanish, provided the supports differ.
- *Geometry, by enumeration.* The graph has 24 plaquettes with 24 distinct supports, each made of four distinct bonds. There are 36 pairs of faces with equal vertex sets but different positive bonds, for example the faces in plane $xy$ at $v=0$ and $v=1$.
- *Geometric negative control.* If parallel bonds were identified by their vertex pairs, these 36 pairs would share all their edges and their cross terms would survive. So distinct positive bonds are essential, as the note says.
- *Symmetries.* Translation preserves flux on physical states, and the cyclic bit permutation gives the three orientations.

**2. Local spin factors (2): correct.**

- *The projector.* $P_{i,e}=((d_i+e)/2+e\,\mathbf J_i\cdot\boldsymbol\sigma)/d_i$ is the projector onto twice-spin $i+e$, since $\mathbf J\cdot\boldsymbol\sigma=i/2$ or $-(i+2)/2$. Numerically $|P^2-P|\le10^{-16}$ for $i\le7$.
- *The sandwich.* Between unnormalized singlets, $\langle\epsilon,\epsilon\rangle=2$ and $\langle\epsilon,\sigma_u\otimes\sigma_v\epsilon\rangle=-2\delta_{uv}$. With $\mathbf J_i\cdot\mathbf J_l=(c_a-c_i-c_l)/8$ this gives (2).
- *Operator check.* I built $(1\otimes\langle\epsilon|)(P_{i,e}\otimes P_{l,g})(1\otimes|\epsilon\rangle)$ on $V_i\otimes V_l$ and compared it with $\sum_aU(a)/(4d_id_l)\,\Pi_a$, where $\Pi_a$ comes from the Casimir. They agree to $2\times10^{-13}$ for all $i,l\le7$, all shifts and all 785 channel values. Restricted to $i,l\le5$ there are exactly **341** channel values, the note's count.
- *Edge factor.* $d_i/d_{i'}$ follows from the Clebsch–Gordan reduction in the normalized basis.
- *Hand tests on a single four-bond plaquette.* These have two-valent vertices, so there are no spectators.
  - $|\langle\text{loop}_1|X|0\rangle|^2=(1/2)^4\cdot2^4=1$.
  - $|\langle0|X|\text{loop}_1\rangle|^2=2^4\cdot(1/2)^4=1$.
  - $|\langle\text{loop}_2|X|\text{loop}_1\rangle|^2=(2/3)^4(3/2)^4=1$.
  - A mixed shift at a two-valent vertex gives $U=0$.

  All four agree with $\chi_1^2=1+\chi_2$ and with gauge invariance.
- *Spectators.* The local map intertwines SU(2) and acts identically on spectator multiplicities, so the vertex sums factorize.
- *The cutoff at d = 0.* With $D^0=1$, the final-label weight is 1. An initial label at $K$ must therefore be allowed to move to $K+1$; a second cutoff would undercount the equal-time term, as the note says.

**3. The full-to-finite error (3): correct.**

- *Telescope.* The finite weights are at most the true weights (rounded down, and zero above $K$), so the telescope with a single loss and true weights elsewhere is an upper bound.
- *Active weights.* $a_i^ma_{i'}^d\le a_i^ma_{\max(0,i-1)}^d$, and the tail $\sum_{i>K}d_i^2a_i^ma_{i-1}^d$ is at most $Ar_{K+1}^{m-1}r_K^d=g$.
- *Rounding.* The power-product telescope on $[0,1]$ loses at most $\epsilon=1/S+q/Q$ per retained weight, so $91\epsilon$ and $90\epsilon$ after weighting by dimension. Label zero is exact for spectators.
- *Multiplicities.* With some labels fixed, the dimension of the invariant space is a site-character integral. Each fixed bond contributes $|\chi_i(g_s)\chi_i(g_t)|\le d_i^2$. Each free bond contributes $\sum_ia_i^q\chi_i(g_s)\chi_i(g_t)=\int f^{*q}(g_sUg_tU^{-1})\,dU\ge0$. Deleting the fixed bonds gives at most $Z_q(0)$.
- *Final states.* Summing over final states costs at most $\|X_P\|^2\le4$.
- *The bound and the cap.* This yields $Y$ for one sector or for the total, applied once. The cap $G\le4Z_{q,f}(0)$ follows from weighted AM–GM on $a(k)^{q-d}a(l)^d$ together with the row and column sums.
- *Reference intervals.* $Z_q(0)\le B/(1-24e_0)$, and each sector lies in $[B_f,B_f+Z^+-B]$.
- *No signed measure.* No signed twisted measure is used as a positive measure.

**4. Higher magnetic orders (4): correct.**

- *Which monomials survive.* Independent flips of each bond, applied at all times, kill every monomial whose set of odd-multiplicity faces has a nonzero mod-two boundary. $X_P$ preserves sectors, since it meets each seam in an even number of bonds.
- *The Hölder bound.* Schatten Hölder with contractions $X_P/2$ gives at most $Z_{q,f}(0)$ per insertion list. Summing over time assignments then gives $\prod_P x^{n_P}/n_P!$ with $x=q|s|$.
- *Closed subsets, by enumeration of all $2^{24}$ face subsets.* $(h_0,h_4,\dots,h_{24})=(1,6,8,111,120,532,120,111,8,6,1)$, 1024 in total, which is $2^{10}=2^{\dim B_2+\dim H_2}=2^{7+3}$. There is no odd order and $h_2=0$. So $\mathcal R(x)$ in (4) collects exactly the majorant orders $\ge4$.
- *The staggered sign.* $(-1)^{\sum_{b<a}v_b}$ negates all 24 plaquettes, as checked.
- *Sign of the remainder.* The full untwisted remainder is nonnegative, because even powers of a real sum are integrated against positive temporal weights. This lower sign is not used for single sectors.
- *The leading coefficient.* The order-4 coefficient of $\mathcal R$ is $70x^4$ from $\cosh^{24}$ plus $6x^4$ from $h_4$, so $76x^4$. At $s=10^{-4}$ and $x=12s$ this gives $1.576\times10^{-10}$, the note's long-box remainder.

**5. Decisions: correct.**

- *Uniform intervals.* $\mathcal R(q\sqrt v)\le\mathcal Rv/y$ holds because $\mathcal R(x)/x^2$ is nondecreasing. The normalized response bounds follow.
- *Extrema of $(1+vA)/(1+vB)^2$.* Its derivative has the sign of $A-2B-ABv$. That expression is decreasing, so the minimum is at an endpoint and the maximum at the interior root.
- *Pairing of slopes.* Lower long slope with upper short slope gives the lower purity, and the opposite pairing gives the upper.
- *The failed and passing sign tests.*
  - At $s=10^{-4}$ the quadratic change, $2.98\times10^{-11}$, is below the long-box remainder, $1.576\times10^{-10}$. So the registered test is correctly inconclusive.
  - At $s=3\times10^{-5}$ the quadratic change is $2.68\times10^{-12}$. The remainders total about $1.3\times10^{-12}+2\cdot8\times10^{-14}$, which is smaller, so the positive change is decided.

**6. Cross-device comparison and the manifest correction.**

- *What was compared.* The CUDA fusion contraction on two GPUs and the independent quadrature reader on the ARM machine produced byte-identical modular values. The quadrature reader uses a different algorithm, so this is an arithmetic agreement of two methods. It validates the contraction of the stated formulas, not the formulas; findings 1–5 carry those.
- *The correction at `a10fff14`.* It changes one hexadecimal digit of the embedded C2 digest, from `cb5a` to `cb5e`. The corrected value is the one in the committed C2 manifest (`cube/results.sha256` at `4ac059ee`, both producer and independent). No data or expressions change.

## Limitations

These intervals concern a fixed, very small spatial regulator ($2^3$), strongly anisotropic couplings ($t=2.3898$ against $s\le0.015$) and the periods 6 and 12.

- *Which lattice.* This is neither the isotropic $6\times12^3$ comparison nor the N22 calibration.
- *What is not computed.* No nonzero-$s$ spectrum or gap is computed.
- *Grid endpoints.* The endpoints are the last tested grid points; no endpoint between grid points was sought.
- *Failed tests.* An unresolved next test bounds nothing below.
- *Physical scale.* Nothing here bears on the physical-scale seed or on the continuum.

## Requested clarifications (not blocking)

1. In §1, add that identifying parallel bonds by their vertex pairs would merge 36 pairs of faces and break the vanishing of cross terms.
2. In §5, record the closed-subset count as $2^{\dim B_2+\dim H_2}$, a one-line structural check.
3. Record that the readers are in the reviewer's model family, and that they are Python and C++. The Rust controls here add a third, partial implementation.

## Labels

| Statement | Label |
|---|---|
| (1)–(4) and the decision logic | **reproduced** by independent derivation, conditional on C2's electric intervals |
| Geometry, closed-subset counts, (2) and the normalization of (1) | **reproduced** by exact enumeration and operator checks, with negative controls |
| Physical-scale seed, isotropic box, continuum | **not addressed** |
