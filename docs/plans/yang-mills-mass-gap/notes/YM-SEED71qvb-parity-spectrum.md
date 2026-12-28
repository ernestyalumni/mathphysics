# YM-SEED71qvb. High angular components of the actual signed posterior

## Result

Take \(X=(B,D_\partial)\) and \(m=E[S\mid X]\), so that \(m=E[S\mid B,D]\) by SEED71d. Let \(\mu\) be the true marginal law of B times independent product Haar on the sufficient shell. For the actual density p of X against \(\mu\) put
\[
           F=m\sqrt p,\qquad
    E m^2=\|F\|_{2,\mu}^2 .
\]
Thus F is the difference of the two joint sign densities divided by the square root of their sum. All projections below use this normalization.

Fix N disjoint intervals of \(4h\) consecutive steps inside \([0,s]\) in direction j. There are \(M=54s^2\) rails. Use the transverse rotations of §1 with h staggered steps per interval and rail. In each interval decompose F into characters of the transverse rotations
\[
   {\cal A}=\{q\in(\mathbb Z/(2h))^M:\text{all coordinates have common parity}\},
       \qquad \chi_*(q)=(-1)^{q_1}.
\]
For \(1\le k<h/2\), retain in each interval only characters of the form
\[
    \chi_*(q)\exp(\mathrm i\pi a\cdot q/h),\qquad
           a\in\mathbb Z^M,\quad |a_i|\le k,\quad
        \#\{i:|a_i|>c\sqrt{\beta h}\}> M/2 .                    \tag{1}
\]
Here c is an absolute positive constant, possibly small. Let P be the intersection of these spectral projections in all intervals. For each fixed positive integer l, at large \(\beta\) and \(h/\beta\) we have
\[
 \boxed{\qquad
    0\le E m^2-\|PF\|_{2,\mu}^2
      \le C_l N M (\beta h/k^2)^l+C N e^{-c' M} .
       \qquad}                                                     \tag{2}
\]
The first term controls frequencies outside a neighborhood of the common parity. The second term **inside that neighborhood** pays the common parity itself, all its sparse perturbations and those with too many small coordinates. It uses only visible observations to distinguish the prescribed rotations.

For example on the fixed physical family \(\beta\asymp\log s\), take \(h=\lfloor s^{1/2}\rfloor,\ N=\lfloor s/(4h)\rfloor,\ k=\lfloor h/[1024(1+6\beta)]\rfloor\). The right side in (2) with \(l=12\) is \(O(s^{-7/2}\log^{36}s)\). Unused steps are unrestricted. In particular the remaining contribution requires the simultaneous dense character range (1) in every one of these intervals. Its total mass remains open.

## Labels

**Conjectured** pending independent review. **Source-claims** for the chart geometry, rotation disintegration and visible concentration. The PI suggested the coherent phase derivative estimate and noted that parity survives that estimate. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71d-blanket SEED71qs-axial-ramps SEED71qu-visible-witnesses SEED71qub-ambient SEED71qva-simultaneous-bands
do
    git show 89cb788cc:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Staggered positions and two commuting actions

In each \(3s\) by \(3s\) facet partition rows along one tangent direction into neighboring pairs, with a final triple when necessary. For every rail i choose one adjacent partner in its group. Assign to the at most three members disjoint h-step sets from the interior positions \(1,\ldots,4h-2\) relative to the interval start. Use the same sets in different groups. Thus on every selected step of i its partner rail is unselected, and both transverse rungs joining them at that step and the next level are in the shell and strictly interior to the interval. We use no extra Z.

Take the axes and ramps of SEED71qs (3)–(4) with fresh deterministic initial axes in each interval. Along a rail the cumulative step count advances only at the h assigned positions. As in SEED71qva, define \(\Gamma_q\) by acting only on the interior transverse shell links, holding the original rails fixed. Other intervals are unchanged. This action preserves \(\mu\), since at fixed rail links the transverse changes preserve product Haar.

Use also the torus action \(T_x,\ x\in(\mathbb R/(2\pi\mathbb Z))^M\), adding \(x_i\) to the selected phases of rail i in (3) of SEED71qs. This preserves the axes, hence commutes with the transverse rotations. It too preserves \(\mu\) by the Haar disintegration. The combined action \(\Gamma_q T_{\pi q/h}\) is induced on X by the full site gauge of SEED71qs, which preserves the Wilson law and multiplies S by \(\chi_*(q)\). Thus, as \(L^2(\mu)\) identities,
\[
   F(\Gamma_q X)=\chi_*(q) F(T_{-\pi q/h}X),\qquad
   \sqrt{p(\Gamma_q X)}=\sqrt{p(T_{-\pi q/h}X)} .                 \tag{3}
\]
These relations hold for each interval, since the zero and terminal site values are central, the chart has its two contacts on opposite sides and the return seam misses the data. Operators in distinct intervals commute. In particular simultaneous rotations present no issue with a shared endpoint.

### 2. The signed derivative at the original law

Fix one interval and rail i. Let \(V\) be the Wilson log weight on the full field. For a common increment t in radians on that rail write \(V^{(j)}\) for the j-th directional derivative. The axes are fixed along the motion and each of the h selected links sees six faces, none with a second selected edge of this rail. Thus \(|V^{(j)}|\le6\beta h\) for all \(j\ge1\). Haar preservation gives
\[
                 E e^{t V^{(1)}}\le e^{3\beta h t^2}
\]
by comparing to the translated weight with Taylor's inequality. In particular \(\|V^{(1)}\|_u\le C_u\sqrt{\beta h}\) under the full law for any fixed \(u\ge1\). For \(D_j=e^{-V}\partial_t^j e^V\) at zero, the product rule and \(\beta h\ge1\) imply
\[
                   \|D_j\|_u\le C_{j,u}(\beta h)^{j/2}.             \tag{4}
\]

Disintegrate Haar first off the shell, at the specified B, and integrate the two sign sectors there with the original Wilson weight. Equivalently, \(\mu\) uses the Wilson B marginal, so the disintegrated Haar integral for each density includes the common division by the B marginal density against the Haar-induced B law. This denominator is independent of t. The chart, B and S have no moving input. Differentiation under these finite integrals gives, for \(a=mp\),
\[
       \frac{\partial_t^j p}{p}=E[D_j\mid X],\qquad
       \frac{\partial_t^j a}{p}=E[S D_j\mid X].                    \tag{5}
\]
These identities use the original posterior. At finite regulator all relevant densities are bounded above, and p is bounded below by a positive regulator-dependent constant, by the bounded action. Smoothness in the phase follows directly.

Every term of \(\partial_t^l(a p^{-1/2})\) is a constant times \(\sqrt p\) times one of the signed ratios from (5), possibly of order zero, times a product of unsigned ratios, of total derivative order l. Jensen and Hölder with (4) give
\[
                    \|\partial_t^l F\|_{2,\mu}^2\le C_l(\beta h)^l.
                                                                    \tag{6}
\]
This avoids inverse probabilities of a rare sign. It is essential that squaring the front factor restores the actual measure.

By Fourier orthogonality on the continuous torus of phase shifts, (6) bounds the sum of squared norms weighted by the \(2l\)-th power of the i-th frequency. One can condition on the axes, the unselected phases and the differences of selected phases, leaving uniform continuous common phases under \(\mu\). The total squared cost with **any** absolute frequency above k in this interval is at most \(C_l M(\beta h/k^2)^l\). By (3) the remaining frequencies belong, for \(\Gamma\), to the first two conditions of (1), with a possible reversal of a. This proves the first term of (2) by summing over intervals.

### 3. Visible separation for every even shift

Work in one interval. For any q with all coordinates even let \(d_i\in[-h,h]\) be a shortest integer lift of \(q_i\). We claim for the true law \(\nu=p\mu\)
\[
           \operatorname{Aff}(\nu,\Gamma_{q\#}\nu)
                  \le C\exp(-c_1\beta h^{-1}\textstyle\sum_i d_i^2).
                                                                    \tag{7}
\]
Use the visible score of SEED71qu §2 including **all** first rails i with their designated partners. Take each rung in the direction from i to its partner, reversing its stored orientation when needed. For each selected position t on i write \(P_{it}\) for that based electric plaquette, with the j link first. With the axis \(n_{i,t}\) transported from the interval start the complex reading
\[
              T_{it}=\operatorname{Re}P_{it}
                         +\mathrm i\,n_{i,t}\cdot\operatorname{Im}P_{it}
\]
is multiplied by \(e^{-\mathrm i\pi d_i/h}\) under \(\Gamma_q\), since the partner step is unselected. This identity follows by undoing the change on the first rail in the full gauge, as in SEED71qu. The faces are distinct even when partners are mutual, by the disjoint schedules.

Compare the real-part sums at the two candidate reconstructions X and \(\Gamma_{-q}X\), choosing the larger. Under either hypothesis an error requires (4) of SEED71qu with one of the two difference signs, and
\[
        D=h\sum_i[1-\cos(\pi d_i/h)]\ge(2/h)\sum_i d_i^2.
\]
The weighted positive face price costs at most \(\exp(-c_2\beta D)\) at threshold \(D/2\) by the simultaneous softening there. The imaginary sum is a deterministic common-frame angular measurement with coefficient square sum at most \(2D\). The frame starts at this interval, with the same designated initial axes. Reversed rungs use the head channel of SEED71qub with a minus sign. Its (1) gives an error bound \(\exp(-c_3\beta D)\) at threshold \(D/2\).

Consequently both testing errors are at most \(2e^{-c_4\beta D}\). Cauchy on the decision event and its complement bounds the affinity by the sum of the square roots of these errors. This proves (7) at the **visible** law, without access to any hidden plaquette.

### 4. An anti-concentration bound on the high components

For any subset J of the rails restrict to the subgroup of even shifts on J, zero elsewhere. A prescribed character on this subgroup has projection \(Q_J\) given by the normalized character average. Since \(|F|\le\sqrt p\),
\[
 \begin{split}
   \|Q_JF\|_{2,\mu}^2
     &=\langle F,Q_JF\rangle_\mu\\
     &\le h^{-|J|}\sum_{q\text{ in subgroup}}
                            \operatorname{Aff}(\nu,\Gamma_{q\#}\nu)\\
     &\le C\left(\frac{C'}{\sqrt{\beta h}}\right)^{|J|}.           \tag{8}
 \end{split}
\]
Indeed the Gaussian sum over one even coordinate divided by h is \(O((1+\sqrt{h/\beta})/h)\). This estimate applies to the sum of all full spectral components restricting to the prescribed character, without a count of the unrestricted modes.

The characters in (1) restrict on this subgroup to the indicated frequencies modulo h. Since \(k<h/2\), there is no ambiguity within the box. If at least \(r=\lceil M/2\rceil\) frequencies there have magnitude at most \(c\sqrt{\beta h}\), choose r such indices. By (8) the squared cost over all such choices is at most
\[
   C\binom Mr
     \left[C'(2c+1/\sqrt{\beta h})\right]^r
                      \le C e^{-c'M}
\]
for a sufficiently small absolute c and large \(\beta h\). Summing over intervals and using commuting projections proves (2).

### 5. Correspondence with true test norms

The isometry from tests of X under \(\nu\) to \(L^2(\mu)\) is multiplication by \(\sqrt p\). In particular the unresolved statistic is equivalently
\[
 \|PF\|_{2,\mu}
     =\sup_{\substack{g:\ E|g(X)|^2\le1\\
                       P(\sqrt p\,g)=\sqrt p\,g}}
                                  |E[Sg(X)]| .
\]
The weight in this test condition matters. The transverse characters of the raw function g in SEED71qva and those of its weighted version here can differ. We make no claim that the two decompositions are orthogonal to each other. Estimate (2) alone localizes the remaining signal. The appearance of common parity in (1) comes from the sign reversal in (3). For the unsigned amplitude \(\sqrt p\), the same derivative and separation arguments instead localize around the trivial character.

### 6. A sufficient signed derivative bound

The PI pointed out that (8) also gives an energy test without cutting off a box of frequencies. Work in a single interval. On the even subgroup there is no parity factor in (3), so at continuous frequency a the restricted character uses \(-a_i\bmod h\). The counting proof following (8) bounds the squared mass where at least half of these residues have shortest magnitude at most \(c\sqrt{\beta h}\), without conditions on any others. Outside that set, \(\sum_i a_i^2\ge c^2 M\beta h/2\). Parseval and (5) give
\[
 E m^2\le C e^{-c'M}
      +\frac{C}{M\beta h}\sum_i E\left|
         E[S V_i\mid X]-\tfrac12 m E[V_i\mid X]\right|^2 ,
                                                                    \tag{9}
\]
where \(V_i\) is the derivative in radians of the full log weight along the selected phases of rail i. If differentiating with respect to one integer shift unit instead, the derivatives get a factor \(\pi/h\) and the coefficient becomes \(C h/(M\beta)\). Ordinary second moments alone give only a constant bound. The unsigned estimate in §5 shows why the derivative of the square root density cannot simply be omitted.

## Not done / not checked

**GAP:** Equation (8) can be small on every single character while the simultaneous range (1) has substantial total squared mass. The number of surviving frequencies is not paid by that bound. The true signed mass in this range and the continuum gap remain open.

## Resume here

Compare the signed and unsigned amplitudes on the remaining dense range while preserving the actual conditional law in (5). Any step taking absolute values of the off-diagonal spectral terms needs a corresponding sum bound.
