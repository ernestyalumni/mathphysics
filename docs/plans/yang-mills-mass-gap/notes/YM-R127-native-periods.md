# The original Wilson seed on unrestricted returning periods

**Conditional paper argument, awaiting independent review.** Let \(L\) be a fixed positive integer physical length. Use the original compact Wilson family, its actual extraction order and its selected hierarchy, with the construction and attachment hypotheses of YM-R48 and YM-O09 (the November public construction is treated in YM-O10). Assume YM-R56's \(\mathrm{SeedAtScale}\) on this order. Thus, frequently on the ordered filter, \(\beta\ge0\) and the four short-side costs at \(b=LM\) are at most \(1/45\), with \(M\) the current mesh denominator and the *same* original bare coupling in all rectangles at that regulator. Then the selected energy projection on \(0<E\le u\) vanishes for every
\[
                   u<\frac{\log(45/44)}{L}.
\]
The physical periods need only tend to infinity along the original order and the native lattice periods must be even for the reflected moment bounds. Both requirements follow from the original schedule. In particular the extra premise \(\mathrm{DyadicPeriods}\) of YM-R56 can be removed on that family. The witness, volume sequence and filter are preserved. The band remains conditional on the physical seed. A quantitative nontrivial field, uniqueness of continuum limits, and the Clay existence and mass-gap assertion do not follow.

## A bound on a strip of the native spatial torus

Write \(\alpha=44/45\). At one good regulator keep its coupling fixed. For a rectangle \(X\), put \(V(X)=\prod_i x_i,\ g(X)=\log Z(X),\ F(X)=g(X)/V(X)\), and \(p_i(X)=2g(X)-g(D_iX)\), where \(D_i\) doubles side \(i\). Write \(C_h\) for the cube of side \(h\) and \(E_h=\max_i p_i(C_h)\).

The pressure \(F\) is nonincreasing in **each** side. On a fixed transverse slice and for positive integers \(s\le v\), the common positive finite transfer matrix satisfies \((\operatorname{Tr}K^v)^{1/v}\le(\operatorname{Tr}K^s)^{1/s}\) by the finite-dimensional \(\ell^p\) norm inequality on its nonnegative eigenvalues. Passing to the two trace limits on the *same* quadrature, taking logarithms of the positive native partitions and dividing by the fixed transverse volume proves the assertion. This reasoning also gives the log-convexity in the exponent used below (Hölder). YM-R54, \(\mathrm{graph\_positive}\) and \(\mathrm{graph\_trace\_limit}\), and YM-R55, \(\mathrm{box\_axis}\), apply even to a mixed rectangle. There is no unknown normalization in \(Z\).

Let \(N=PM\) be the native cubic side, \(P\) the physical period. Once \(P\ge4L\), choose \(j\ge1\) largest with \(2m\le N\), where \(m=2^j b\). Then \(2m\le N<4m\). Set \(z=\alpha^{2^j}\). At the preceding short scale \(m/2\), YM-R56, \(\mathrm{dyadic\_cost}\), bounds each short cost by \(\alpha^{2^{j-1}}/44\le1/45\). Doubling just this short side gives \(C_m\). The own-direction inequality \(\mathrm{native\_costs}\) therefore yields
\[
               E_m\le \frac{29}{50\cdot44^2}z,\qquad
               E_{2m}\le \frac{29}{50\cdot44^2}z^2.                 \tag{1}
\]
At any box the next maximum after one doubling is at most three times the current maximum. For the doubled direction, log-convexity gives \(3g(2t)\le2g(t)+g(4t)\). For each other direction commute the doublings to obtain \(p_i(D_kX)=2p_i(X)+p_k(X)-p_k(D_iX)\); all costs are nonnegative. At a single step the drop in \(F\) is \(p_k(X)/(2V(X))\). The four successive doublings from \(C_h\) to \(C_{2h}\) give
\[
 0\le F(C_h)-F(C_{2h})\le \frac{E_h}{2h^4}\sum_{k=0}^3(3/2)^k
                         =\frac{65 E_h}{16 h^4}.
\]
For the strip \(X=(m,N,N,N)\) and its time doubling \(D_0X\), both lie coordinatewise between \(C_m\) and \(C_{4m}\). Hence
\[
 \begin{split}
 p_0(X)&=2mN^3[F(X)-F(D_0X)]\\
 &\le (N/m)^3(65/8)(E_m+E_{2m}/16)\\
 &\le 64(65/8)(17/16)\frac{29}{50\cdot44^2}z
     = \frac{6409}{38720}z < z/6 .                                \tag{2}
 \end{split}
\]
Only the auxiliary \(m\) is a dyadic multiple of \(b\); neither \(N\) nor \(P\) has that restriction. Since \(0<z<1\), \(e^{p_0(X)}-1\le(z/6)/(1-z/6)\le z/5\).

## From scalar partitions to the selected continuum rows

At this same regulator use YM-R37, \(\mathrm{strip\_matrix\_limit}\), at lengths \(m,2m\) on the native spatial slice of side \(N\). YM-R55, \(\mathrm{uniform\_graph}\), identifies the strip integrals with the rectangular partitions in (2). The denominator is positive, so eventually in the quadrature index \(q\) the positive sampled native matrix \(K\) is nonzero and
\[
                 (\operatorname{Tr}K^m)^2/\operatorname{Tr}K^{2m}-1 < z/4.
\]
Normalize eigenvalues \(w_a=\lambda_a/\lambda_{\max}\), retaining all multiplicities, and pick one top index \(o\). With \(S_k=\sum_{a\ne o} w_a^k\) we have \(0\le w_a\le1\) and \(S_{2m}\le S_m\). Thus \(S_m\le(1+S_m)^2/(1+S_{2m})-1<z/4\). In particular
\[
     w_a^b\le\alpha\quad(a\ne o),\qquad
     S_N\le S_{2m}\le S_m^2<z^2/16.                               \tag{3}
\]
The first assertion takes the positive integer \(2^j\)-th root of \(w_a^m<\alpha^{2^j}\); the second uses \(N\ge2m\) and the sum of nonnegative squares. This produces the original margin \(\alpha\) without an asymptotic change of the band constant. The bounds use a full spatial transfer trace, including any zero eigenvalues, level degeneracies and flux sectors.

For clarity, the existing \(\mathrm{RectanglesAtScale}\) predicate *includes* \(N=2^{j+1}b\). It is not a consequence of the new estimate. Instead repeat the row selection in YM-R48, \(\mathrm{selected\_rows}\), replacing only its finite-matrix margin and tail input. For any finite list of source tests first fix the joint choices, widths, reflected four-point controls, and the outer period room exactly as in that proof. For each \(0<\varepsilon\le1\), intersect the frequent good regulators with those eventual controls and the eventual constraint \(z^2/16\le\varepsilon\). The last constraint holds because \(P/L=N/b\to\infty\), so the chosen \(j\to\infty\) independently of the mesh. For the regulator so selected, intersect the eventual common observable quadrature with the eventual two-trace bound above. This gives a single matrix for all tests, both shifts and the two strip traces. The original schedule has \(4\mid P\) and \(N=PM\) (pinned source, \(\mathrm{Schedule.period\_four}\) field of the schedule and \(\mathrm{side\_four}\)); hence all the equalities using \(N/2\) in the reflected mean and pair bounds remain valid. In those two bounds the error multiplier is exactly \(S_N\). The width and period-room estimates and the reflected second and fourth moments in R48 are otherwise identical. We have therefore supplied \(\mathrm{SourceRow}\) with its existing \(q=\alpha\), error \(\varepsilon\), and source-dependent constants uniform in the selected rows. This step does not use a bound on the sup norms of the continuum fields.

Apply R48, \(\mathrm{limit\_from\_rows}\), the identities \(\mathrm{support\_heat}\) and \(\mathrm{support\_vac}\), and \(\mathrm{boundary\_band\_from\_source\_integrals}\) with \(\alpha<e^{-Lu}\). O09 supplies the construction and attachment records for its final theory. On the pinned November record, use the same public reconstruction as O10 and its conversion \(\mathrm{SeedAlong.seed}\). In particular the frequently-in-returned-volume, eventually-in-mesh premise in O10's \(\mathrm{jointExistence\_band\_from\_seed}\) is sufficient without its preceding shape premise. An eventual-in-requested-volumes and eventual-in-mesh seed also survives the original refinement. A seed frequent only *before* an unspecified subsequence need not survive that subsequence. No coupling is changed in passing from the auxiliary cube to the native spatial slice.

**Verification boundary.** The upstream results cited above have their archived Lean checks. This new native-period composition is a paper proof. In particular no existing compiled declaration loses a premise by writing this argument. The positivity and ordered quantifiers of the incoming family remain essential. Removing the dyadic outer geometry does not establish the seed on any returning physical family.
