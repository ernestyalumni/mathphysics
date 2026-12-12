# YM-R158s | Removing local Wilson fluctuations from the action response

## Result

Consider the neutral periodic fundamental \(SU(2)\) Wilson law on the strip
\(b\times(2b)^3\), with \(b\ge512\) divisible by four as in YM-R155.
Put \(V=(2b)^3\), \(W=bV\), \(N=6V\). There are \(6W=Nb\) faces. Use
probability Haar on all links with density proportional to \(\exp(-tS)\),
where \(t\ge0\),
\[
  S=\sum_p(1-\tau_p),\qquad \tau_p=\tfrac12\operatorname{Re}
      \operatorname{tr}U_p,\qquad p_S(t)=\mathbb E_t S/(6W).
\]
Here each elementary face is counted once. Let
\(g=24b^4\sqrt{C_b^{\rm opt}}\) for the optimized opposite covariance
of YM-R155 (8). In the notation of section 1 this is
\[
 C_b^{\rm opt}=Z_b^{-1}\sum_{\lambda>0}\lambda^{b-2}
               \|P_\lambda(B-p_ST)P_\lambda\|_{\rm HS}^2.
\]
At each fixed \(b,t\),
\[
 \boxed{\quad
  4g^2\ \le\ \operatorname{Var}_t S-
     \frac{9W}{400(1+6t)^2}\left(1-\frac{3}{2b}\right).
 \quad}                                                               \tag{1}
\]
A simpler choice using only temporal links gives \(1/2\) in place of
\(1-3/(2b)\). The proof uses the conditional single-link law, a
three-dimensional checkerboard bound uniform in the transverse slices,
and an explicit assignment of the four link directions. A sharper
version keeps the actual one-link conditional variances in (6) below.

## Labels

**conjectured**. Paper argument pending independent review. The estimates
are for finite Wilson integrals. They do not give the upper cost
required on a physical sequence.

## 1. What the cut can see

Let \(T\) be the symmetric positive transfer of YM-R155 with the spatial
half weights and the temporal links integrated. Use the strict kernel positivity, trace identification and Hilbert–Schmidt differentiation in YM-R149 and YM-R155, and the characterization (8) there for the optimized interpretation. Write \(Z_b=\operatorname{Tr}T^b\),
\(B=-T'/N\), \(A=T^{b/2}/\sqrt{Z_b}\). All derivatives here hold the
geometry fixed. The kernels and the derivatives used below are continuous
on compact spaces by differentiating bounded finite integrals. Cutting
the short torus at times 0 and \(b/2\) gives the two spatial slices
\(\mathcal X=(X_0,X_{b/2})\) with joint density \(p(x,y)=A(x,y)^2\)
relative to the product of the two spatial Haar laws. This square is
pointwise. The two equal halves have reversed endpoints and their
kernels agree. In particular \(p>0\). Differentiating the conditioned
integral and its normalizer gives
\[
 \partial_t\log p=-\mathbb E_t[S\mid\mathcal X]+\mathbb E_t S,\qquad
 4\|A'\|_{\rm HS}^2=\operatorname{Var}_t(\mathbb E_t[S\mid\mathcal X]).
                                                                         \tag{2}
\]
For a positive eigenvalue \(\lambda\) of \(T\), let \(P_\lambda\)
be the projection onto its entire eigenspace. The product rule at
fixed \(t\), using \(Z_b'/Z_b=-Nb p_S\), gives
\[
 P_\lambda A'P_\lambda
  =-\frac{Nb}{2\sqrt{Z_b}}\lambda^{b/2-1}
       P_\lambda(B-p_ST)P_\lambda .
\]
The squared Hilbert–Schmidt norms of these mutually orthogonal blocks
sum to \((Nb/2)^2 C_b^{\rm opt}=g^2\) by YM-R155 (8). Dropping all
other blocks and using total variance proves
\[
   4g^2\le \operatorname{Var}_t S-
                 \mathbb E_t\operatorname{Var}_t(S\mid\mathcal X).      \tag{3}
\]
This argument differentiates neither eigenvectors nor sorted
eigenvalues. It establishes an upper bound for the optimized covariance.
A general unoptimized two-step mark need not obey (3).

## 2. The tilted unit quaternion

Identify \(SU(2)\) with the unit sphere \(S^3\) in \(\mathbb R^4\).
For its uniform probability law let \(z\) be one real coordinate and set
\(J(x)=\mathbb E e^{xz}\), \(\rho=(\log J)'\).
Then \(\rho'\) is the tilted variance of \(z\), so \(0\le\rho'\le1\).
For all \(x\ge0\),
\[
 \frac{x}{4+x}\le\rho(x)\le\min(1,x),\qquad
 \rho'(x)\ge\frac1{4(1+x)^2},\qquad
 \log J(x)\ge\frac{x^2}{2(4+x)} .                                    \tag{4}
\]
For details, the coordinate density is proportional to
\(\sqrt{1-z^2}\) on \([-1,1]\). Integrating the derivative of
\(e^{xz}(1-z^2)^{3/2}\) gives
\(\rho'=1-3\rho/x-\rho^2\) for \(x>0\). Symmetry and
\(\mathbb E z^2=1/4\) give \(\rho=x/4+O(x^3)\) near zero. Hence \(\rho-x/(4+x)=x^2/16+O(x^3)>0\) initially to the right of zero. At
\(\rho=x/(4+x)\) the right side of the differential equation exceeds
the trial derivative by \(5x/(4+x)^2\). A first crossing from above
is impossible. The upper bounds follow from \(|z|\le1\) and
\(\rho'\le1\).

Write \(h=\rho'\), continuous also at zero by analyticity, and \(q=1/[4(1+x)^2]\). Then
\(h'=-(2\rho+3/x)h+3\rho/x^2\). At \(h=q\),
\[
 4(1+x)^2(h'-q')
    =\left(\frac{12(1+x)^2}{x^2}-2\right)\rho
                    -\frac3x+\frac2{1+x}
    \ \ge\ \frac{21+10x}{4+x}+\frac2{1+x}>0 .
\]
Initially \(h(0)=q(0)=1/4\) and \(h'(0)=0>q'(0)\), proving the
second inequality by the same first-crossing argument. Finally
integrate \(\rho(u)\ge u/(4+x)\) over \(0\le u\le x\).

## 3. A conditional three-dimensional calculation

Choose any coordinate direction \(i\) and two neighboring slices
perpendicular to it. Hold their transverse link fields fixed. For a spatial \(i\) these include the temporal links in each slice. Denote
the number of sites on either slice by \(D\), so \(D=V\) for
\(i=0\). The \(i\)-links joining them are spins \(u_z\), one per
transverse site. Let \(L\) be the sum of the \(3D\) traces on the
faces between the two slices that use direction \(i\). Their
conditional density on the joining links is proportional to
\(e^{tL}\) relative to product Haar. All other action terms are
constant in those links.

The transverse torus is bipartite with \(D/2\) sites of each parity.
Condition further on all odd spins. Each trace joins one even spin to
one odd spin and can be written as the Euclidean inner product of
the even spin with an orthogonal image of the odd one. This follows
from \(\tau(uv^{-1})=u\cdot v\) and orthogonality of multiplication
by fixed unit quaternions and inversion. Hence
\[
           L=\sum_{z\ {\rm even}} W_z\cdot u_z,\qquad
           w_z=|W_z|\le6 .
\]
Each \(W_z\) is a sum over six distinct neighbors. Before tilting,
independence, zero mean and unit length give
\(\mathbb E_{\rm Haar,odd} w_z^2=6\), for every fixed transverse
field. Given the odd spins under the tilted law, the even spins are
independent and the conditional mean and variance of each summand
are \(w_z\rho(tw_z)\) and \(w_z^2\rho'(tw_z)\).

Let \(f(t)=\log\mathbb E_{\rm Haar}\exp(tL)\) on these joining links.
Integrate the even spins first. By Jensen and (4),
\[
 f(t)\ge \sum_{z\ {\rm even}}\mathbb E_{\rm Haar,odd}\log J(tw_z)
        \ge\frac D2\,\frac{3t^2}{4+6t}.
\]
Convexity with \(f(0)=0\) gives
\(\mathbb E_t L=f'(t)\ge (D/2)3t/(4+6t)\) for \(t>0\).
Write an overline for the average over even sites of the tilted
expectations, still at fixed transverse fields. For \(t\ge1\),
\(\overline{w}\ge \overline{w\rho(tw)}\ge3/10\), so
\(\overline{w^2}\ge9/100\). For \(0<t\le1\),
\(t\overline{w^2}\ge\overline{w\rho(tw)}\) gives
\(\overline{w^2}\ge3/10\). At zero the Haar value is six. Thus
\[
 \overline{w^2\rho'(tw)}\ge\frac9{400(1+6t)^2},\qquad
 \operatorname{Var}_t(L\mid\text{transverse fields})
           \ge\frac{9D}{800(1+6t)^2}.                                 \tag{5}
\]
The second assertion uses conditional variance over the even spins.
The first asserts an average over sites and the odd-spin law. There
is no uniform lower bound on a single staple length for every
configuration.

For a single temporal step \(D=V\). Conditional on all spatial
slices, the temporal steps are independent and the magnetic action
is fixed. Summing the second bound in (5) over \(b\) steps and using
that this conditioning refines \(\mathcal X\) gives the simpler
subtraction \(9W/[800(1+6t)^2]\) in (3).

## 4. An assignment using all four directions

For any individual link \(\ell\), let \(w_\ell\) denote its six-term
staple length with all other links fixed. The single-link conditional
variance of \(S\) is \(w_\ell^2\rho'(tw_\ell)\). After averaging
over the full Wilson law, translation invariance makes its expectation
the same at every site of a fixed direction. Applying the first part
of (5) to that direction, then integrating the transverse fields,
shows that this expectation is at least \(9/[400(1+6t)^2]\) for
each link. This applies separately for each direction. Permuting the
role of the axes in the argument does not identify their means on a
rectangular torus.

The six faces through the chosen link are exactly the six coupling its spin to its neighbors in section 3. Conditional on all other links the same one-spin law applies, with \(w_\ell=w_z\) after labeling that site even. All four periods are even. The following parity rule selects links without a common plaquette. For the
outgoing positive link in direction \(i\) at \(x\), remove bit \(i\)
from \((x_0,x_1,x_2,x_3)\bmod 2\), keeping the other bits in increasing
axis order. Select the link if the resulting triple occurs in its row.

| Direction \(i\) | Allowed triples | Four site parities |
|---|---|---|
| 0 | 000, 111 | 0000, 1000, 0111, 1111 |
| 1 | 001, 110 | 0001, 0101, 1010, 1110 |
| 2 | 010, 101 | 0100, 0110, 1001, 1011 |
| 3 | 001, 110 | 0010, 0011, 1100, 1101 |

The rows partition the 16 site parities. At every site the incident
selected links are precisely the two along its assigned axis, since
the rule ignores the bit on that axis. Hence perpendicular links of
one plaquette cannot both be selected. Its parallel links differ by
one transverse bit, whereas the two allowed triples are complementary.
This excludes a parallel pair as well. There are \(W\) selected links,
each incident to six faces. Thus every one of the \(6W\) faces
contains exactly one before omitting the cuts.

At fixed time each row contains two of the eight spatial parities.
Hence \(V/4\) outgoing links are selected in each direction at that
time. Omit the selected spatial links at times 0 and \(b/2\), keeping
all selected temporal links. The remaining set \(I\) has
\(|I|=W-2(3V/4)=W(1-3/(2b))\). Given all links outside \(I\) the
action is a constant plus separate one-link terms. The conditional
density factors and the two cut slices are fixed. By (3),
\[
  4g^2\le \operatorname{Var}_t S-
             \sum_{\ell\in I}\mathbb E_t[w_\ell^2\rho'(tw_\ell)] .      \tag{6}
\]
Using the averaged single-link bound proves (1).

## 5. Integrated scale and limitations

At fixed width, differentiating the finite Wilson mean gives
\(\operatorname{Var}_t S=-6W p_S'(t)\). Write
\(\alpha=1-3/(2b)\) for (1) or \(\alpha=1/2\) for the single-step
bound. For \(0\le t_0\le t_1\),
\[
 \int_{t_0}^{t_1}g^2\,dt\le
 \frac{6W}{4}\left[
 p_S(t_0)-p_S(t_1)
 -\frac{\alpha}{1600}
 \left(\frac1{1+6t_0}-\frac1{1+6t_1}\right)\right].                  \tag{7}
\]
Here \(\int(1+6t)^{-2}dt=-1/[6(1+6t)]\). In particular by
Cauchy–Schwarz the bound on \(\int g\) over any fixed bounded
interval is \(O(\sqrt W)=O(b^2)\) using only \(0\le p_S\le2\).
This order already follows from (3) without subtraction. The
single-link calculation gives the explicit improvements in (1)
and (7). It imposes no pointwise upper bound on the total specific
heat independent of volume.

For \(K_b=2\log Z_b-\log\operatorname{Tr}T^{2b}\) and
\(\Psi(x)=\arccos(e^{-x/4})\), YM-R155 (3), (4) and its regularization in section 3a give
\(|\Psi(K_b(t_1))-\Psi(K_b(t_0))|\le\int_{t_0}^{t_1}g\).
For the width-path criterion of YM-R155b one would need much
stronger control of the remainder in (7) or another upper
estimate. The finite calculation proves neither such control nor a
physical Wilson seed, a continuum limit, or a mass gap.

## Sources

The transfer normalization, optimized equal-eigenvalue blocks and
scope of the response criterion are in YM-R155 sections 1, 3a
and 4. YM-R137 section 2 uses an endpoint cut for a different
response. The single-link quaternion law also occurs in YM-R83d
on uniform plaquette curvature. The constants, cut projection,
three-dimensional conditional argument and parity assignment are
derived above.

## Not done / not checked

GAP: no uniform physical bound on the remaining response. See the interior-divergence, flat-polynomial and covariant-trial companions for alternative subtractions. This packet originated in a parallel Codex calculation. It has no new lattice measurements or formal replays.
