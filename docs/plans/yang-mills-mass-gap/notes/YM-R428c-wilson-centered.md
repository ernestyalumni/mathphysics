# YM-R428c D2. Centered plaquettes and two overlap moments for the full Wilson transfer

## Result

For the four-dimensional isotropic periodic SU(2) Wilson action put
\[
 \kappa=2\log Z(2,4,4,4)-\log Z(4,4,4,4).
\]
Using the full electric expansion, the proposed sufficient bounds are
\[
 \kappa<1/80\quad(0\le\beta\le0.642),\qquad
 \kappa<1/45\quad(0\le\beta\le0.659).
\]
The corresponding D1 endpoints in YM-R428c D were 0.523 and 0.545.
Axis permutation gives the same result in each short direction.
All spins and flux sectors remain in the upper bound. The finite
calculation stops at degree 48 with an explicit infinite remainder.
It does not determine the physical-scale sequence in YM-R56.

The two changes that matter here are subtracting a vacuum component
before estimating the trace and resolving the overlap of the two
electric labels before conditional integration. Both are useful
even with no computed interacting eigenvectors.

## Labels

**Reproduced** for the exact integer overlap data, the directed
cost records and both adjacent decisions in independent reductions.
**Conjectured** for this paper proof under the program's review
convention. **Inconclusive** for any continuum inference.

## Evidence

This argument assumes the physical transfer identification and
the **labelwise** majorant (3)–(5) in YM-R428c D at `eda04466`.
The earlier proof is unchanged. Write \(b=\beta,\ x=h(b)\),
\(r=h(4b),\ y=h(3b)\), \(u=4br/6\) with h as in D. The geometry
here is always the periodic spatial graph of side four, with
\(E=192\) bonds. In particular a spatial square is not accompanied
by a second parallel square on the same boundary. The convergence
condition \(5x<1\) holds throughout \(0\le b\le3/4\).

### 1. Remove a rank-one part before estimating the excited sum

Use the D notation for the positive transfer A, empty state e and
probability law \(\mu\). On the nonempty labels form the direct sum
V of the features \(V_k\) from D. Its squared norm is bounded
pointwise by the total nonempty majorant. Put \(m=\int V\,d\mu\).
The empty component is identically one, so
\[
 A=\begin{pmatrix}1&m^*\\m&\int VV^*d\mu\end{pmatrix}
   =|Ae\rangle\langle Ae|+
   \begin{pmatrix}0&0\\0&S\end{pmatrix},\qquad
 S=\int (V-m)(V-m)^*\,d\mu\ge0 .
\]
For **any** fixed vector a in the nonempty space,
\[
 G=\int(V-a)(V-a)^*d\mu=S+(m-a)(m-a)^*\ \ge S .
\]
The min-max principle after excluding the range of the rank-one
term, followed by ordered eigenvalue comparison, gives
\[
 \sum_{i>0}\big(\lambda_i(A)/\lambda_0(A)\big)^2
 \le\operatorname{Tr}S^2\le\operatorname{Tr}G^2,\qquad
 \kappa\le2\operatorname{Tr}G^2.                                \tag{1}
\]
Here \(\lambda_0(A)\ge1\). This argument requires no estimate of
the true means for the high labels.

At a fundamental plaquette P, use its normalized character as in
D and shift by \(\sqrt{d_P}\,m_*\) with
\(m_*=2a_1(b)\), the mean fundamental trace for one isolated
plaquette. Here \(d_P=a_1(b)^4\) is the **electric eigenvalue**
for the label in D. On all other labels use shift zero.
Since the shifted coordinates are neutral, G still splits by
the eight flux sectors. The Fourier dimension of label i in the
next section is written \(d(i)=i+1\) to distinguish it from \(d_P\).

### 2. A centered square after conditioning on its exterior

Keep j specified bonds of P free, \(1\le j\le4\), and condition
on all other bonds. First delete the weight of P. No other
elementary square contains two selected bonds. Thus under this
deleted law the j free bonds are independent tilted quaternions,
each with radius at most \(3b\). By Fourier multiplication, the
conditional density of the holonomy U of P under this law is
\[
 1+\sum_{i\ge1} d(i)\gamma_i\chi_i(U Q^{-1}),\qquad
 |\gamma_i|\le y^{ji}
\]
for a common unit quaternion Q. Indeed every one-link representation
average is a scalar \(a_i\) times a unitary representation of the
tilt direction. The fixed exterior factors and any inversions just
alter the product of directions. The bound follows from the
Bessel comparisons in D. All series used below converge absolutely.

Restore P by the normalized weight
\(f(U)=\sum_{i\ge0}d(i)a_i(b)\chi_i(U)\).
The constant character coefficient of \((\chi_1-m_*)f\) vanishes.
For \(i\ge1\) its coefficient is
\[
 i\,a_{i-1}(b)+(i+2)a_{i+1}(b)-m_*(i+1)a_i(b).
\]
Its absolute value is at most \(i x^{i-1}+(i+2)x^{i+1}\).
Both nonnegative parts of the difference are bounded by that
number, since \(2(i+1)x^2\le i\). Character orthogonality for
\(\chi_i(U)\) against \(\chi_i(UQ^{-1})\) gives the multiplier
\(\chi_i(Q^{-1})/d(i)\), of modulus at most one.
With \(c=y^j,\ z=xc\), the denominator restoring the face is
at least \(1-\sum_{i\ge1}(i+1)^2 z^i=2-(1+z)/(1-z)^3\).
Summing the two geometric derivatives of the numerator gives
\[
 |\mathbb E_\mu[\chi_1(U)-m_*\mid\text{fixed bonds}]|
 \le\delta_j=
 \frac{2c+2x[1-(1-z)^3]}{2(1-z)^3-1-z}.                       \tag{2}
\]
The denominators are positive throughout the domain, as checked
at its upper endpoint. The order is
\(\delta_4\le\delta_3\le\delta_2\le\delta_1\).
Using D (7), \(\mathbb E_\mu\chi_1^2\le1+3u\).
The remaining terms in the centered square are bounded by
\(-m_*^2+2m_*\delta_4\le\delta_4^2\). Thus
\[
 \mathbb E_\mu|\chi_1-m_*|^2\le V_*=1+3u+\delta_4^2\le4.        \tag{3}
\]
The shifted features on every label still have mean squared
norm bounded by the corresponding \(M_k\) of D, including
\(M_P=4x^4\). This last assertion is an integrated estimate.

The two degree-four families are the 192 fundamental plaquettes
and the 48 straight winding cycles. For coincident squares use
(3) on each factor. For a different square sharing one bond with
P use (2) on the other three, then Cauchy-Schwarz for the fixed
second square. For disjoint squares all four links of P can be
used. No independence of the two square holonomies is assumed.
In units of \(x^8\), the squared-norm contribution is bounded by
\[
 192 V_*^2 +2304 V_*\delta_3^2 +34368 V_*\delta_4^2 .
\]
A bond has three other incident faces, and no different square
shares two bonds, giving twelve neighbors per square. Windings
have nonzero flux. Their pair bounds from D are unchanged, adding
\(48c_0+192\min(c_0,16r^8)+528\min(c_0,16r^{16})\)
in the same units with \(c_0=(1+3u^4)^2\). Denote the sum of
these two estimates including \(x^8\) by LL.

### 3. Four colors and a bound in terms of pair overlap

Use two-bit masks and XOR as addition. For the positive bond
in direction a at lattice site v use color
\[
 u_a\ \oplus\!\!\bigoplus_{i\ne a,\ v_i\ {\rm odd}} d_{ai},
 \qquad (u_x,u_y,u_z)=(0,2,1),\qquad
 (d_{xy},d_{xz},d_{yz})=(1,3,2)
\]
with symmetric d. Each square in directions a,b has four distinct
colors. Its opposite pairs differ by \(d_{ab}\). The colors on
the two axes at the origin of the square are in different cosets
of \(\{0,d_{ab}\}\), since \(u_a\oplus u_b\) is outside that
subgroup and the third coordinate contributes either zero or
\(d_{ac}\oplus d_{bc}=d_{ab}\). Even periodicity preserves this
description. Bonds of one color can therefore be conditionally
integrated together in the **original** spatial measure.

Let k,l have degrees \(n=\sum k_e,\ m=\sum l_e\), and define
\(O=\sum_e k_e l_e\). On a shared bond
\(k_e+l_e\le2 k_e l_e\), so the total degree on singly occupied
bonds of the pair is at least \(n+m-2O\). Here singly occupied
means present on just one side, with arbitrary positive twice-spin.
One color includes at least a quarter of that total. For two
unshifted labels each such integration gives a scalar at most
\(r^i\) for twice-spin i, by D (5) before weakening it to r.
Hence their squared block norm divided by \(M_k M_l\) is at most
\[
 c_{\rm un}(O)=r^{2\max(0,\lceil(n+m-2O)/4\rceil)}.            \tag{4}
\]
At zero use \(0^0=1\). We use (4) on high pairs and on a winding
against a high label. High means degree at least six.

If k is a shifted square P, \(O=\sum_{e\in P}l_e\le m\).
The high-only bonds have total degree \(m-O\). Integrating the
heaviest color among them does not affect \(\chi_1(U_P)-m_*\).
Use the pointwise majorant of the high label after replacing
its selected matrices, then Cauchy-Schwarz and (3) on the centered
factor. Alternatively for \(O<4\), there are at least \(4-O\)
square bonds absent from the high label. Condition on all other
bonds and apply (2) to them. The high feature is then fixed.
The two valid bounds give the nondecreasing profile
\[
 c_{\rm pl}(O)=\tfrac14
 \min\left(V_* r^{2\lceil(m-O)/4\rceil},
              \ \delta_{4-O}^2\ \text{if }O<4\right).           \tag{5}
\]
Use the first entry alone for \(O\ge4\). The factor \(1/4\)
comes from \(d_P\le x^4=M_P/4\).

### 4. Marked nonbacktracking walks and flux-resolved moments

In the following coefficient calculation remove the powers of x from
(3) in D. Write \(a_k=M_k/x^{|k|}\) for this constant coefficient
even at \(x=0\). For binary seam mask w and commuting bond markers
\(z_e\), set
\[
 W=t B_{\rm nb}\operatorname{diag}(s_e(w) z_e),\qquad
 Z_w=\det(1-W)^{-2}=\sum_k a_k t^{|k|}
       (-1)^{w\cdot f(k)}\prod_e z_e^{k_e}.
\]
Here \(t\) is formal, \(s_e\) is the sign of crossing the specified
seams and both arcs of e have the same sign and marker. The proof
of D (4) retains these markers without alteration, since every
traversal contributes one copy of the traversed bond. Write
\(R=(1-W)^{-1}-1,\ P_e\) for the projector on the two arcs of e
and \(u_e=2\operatorname{Tr}P_eR\). With all markers set to one
**after differentiation**, the identities are
\[
 \partial_e Z_w=Z_w u_e,\qquad
 \partial_e\partial_d Z_w
 =Z_w\left(u_eu_d+2\operatorname{Tr}P_eR P_dR\right).            \tag{6}
\]
Indeed \(\partial_e W=WP_e\) at this evaluation, and all second
derivatives of W vanish. Differentiate the log determinant twice
using the derivative of the inverse. This works also for \(d=e\),
giving the factorial moment \(k_e(k_e-1)\). The base coefficients
are given by \(Z_{w,0}=1\) and
\[
 n Z_{w,n}=\sum_{j=1}^n 2\operatorname{Tr}
          (B_{\rm nb}\operatorname{diag}s)^j Z_{w,n-j}.
\]
The spatial graph is bipartite and its shortest closed
nonbacktracking walk has length four.

Use the eight-character inverse transform in w on Z and both
derivatives to obtain \(z_{n,f}, I_{e,n,f}, H_{ed,n,f}\) at
each degree and flux. For ordered degrees n,m, write \(T,L,J\)
for the total weight \(a_ka_l\), its first overlap moment and
its second factorial overlap moment, restricted to equal flux.
Suppressing the common f argument on the right,
\[
\begin{aligned}
 T&=\sum_f z_n z_m,\\
 L&=\sum_{e,f} I_{e,n} I_{e,m},\\
 J&=\sum_{e,d,f} H_{ed,n}H_{ed,m}
    +\sum_{e,f}\big(H_{ee,n} I_{e,m}+I_{e,n}H_{ee,m}\big).
\end{aligned}                                                   \tag{7}
\]
For one shared bond use
\(k^2 l^2-kl=k(k-1)l(l-1)+k(k-1)l+kl(l-1)\).
These diagonal terms are needed in addition to the cross-bond
terms. For the neutral contribution keep only \(f=0\) in (7).
When \(n=4\) the neutral part is exactly the squares. Subtracting
it from (7) gives the straight windings against the corresponding
fluxes. No cross-sector product is counted.

Cubic symmetry and translations permit fixing the first marked
bond e and multiplying by 192 in (7), for the sum over fluxes
and also for the neutral part. For a rotated individual flux the
direction bits must be permuted too. A translated closed path
has unchanged crossing parity. Reversing an open path changes
the signs from the omission of its initial arc to the omission
of its final arc. Thus at unit markers
\(R_{\gamma\alpha}=s_\alpha s_\gamma
R_{\bar\alpha\,\bar\gamma}\), with bars denoting reversed arcs.
Two initial arcs suffice for the products in (6).

### 5. From moments to a sufficient interval

For a nondecreasing cost c, constant beyond integer h, the weighted
sum over pairs is
\[
 T c(0)+\sum_{i=1}^h
    \left(\sum_{O\ge i}a_k a_l\right)\big(c(i)-c(i-1)\big)
 \le \sum_{i=0}^h (U_i-U_{i+1})c(i),                            \tag{8}
\]
where \(U_0=T,\ U_1=\min(T,L)\) and
\(U_i=\min(T,L/i,J/[i(i-1)])\) for \(2\le i\le h\).
Use \(U_{h+1}=0\) for this identity. The bounds follow by
multiplying the indicator by i or by \(i(i-1)\). All the
differences on the right are nonnegative.

Define high in the finite calculation as degrees 6 through 48.
For each ordered HH pair of degrees and each winding-high (WH)
degree pair use (4) with \(h=(n+m)/2\). For the square-high (PH)
degree pairs use (5) with \(h=m\). Include \(x^{n+m}\) in each
sum. The costs increase with overlap, including the point at
which the extra option in (5) disappears. Denote the three sums
of (8) over the specified families by HH, WH and PH respectively.
Only one order of each mixed pair is included in WH and PH.

Let \(F=\sum_{4\le n\le48,f} z_{n,f}x^n\) and
\(R_\infty=\det(1-xB_{\rm nb})^{-2}-1-F\).
Both are nonnegative power series. In every block with at least
one degree above 48, integral Cauchy-Schwarz gives
\(\|G_{kl}\|_{\rm HS}^2\le M_k M_l\), using (3) for the shifted
squares. Even without restricting this remainder by flux we get
\[
 \kappa\le C(b)=2\big[
   {\rm LL}+2{\rm PH}+2{\rm WH}+{\rm HH}
      +2F R_\infty+R_\infty^2\big].                             \tag{9}
\]
The untwisted determinant is evaluated by the 64 spatial adjacency
eigenvalues, as in D, or equivalently by signed-walk coefficients
of the finite vertex characteristic polynomial. The subtraction
removes exactly the majorant degrees already used.

For \(0\le b\le3/4\), h is increasing by direct differentiation.
In (2) the numerator is increasing and the positive denominator
decreasing. The rational endpoint checks in the code ensure
\(5x<1,\ r,y<1,\ 2(1-xy)^3-1-xy>0,\ V_*\le4\) throughout.
Thus all elementary costs are nondecreasing in b. The weights in
(8) are independent of b. This proves monotonicity of the
**sufficient expression**, including the infinite remainder.
The two interval claims require no monotonicity of the physical
observable.

### 6. Independent arithmetic and failure tests

The design is at `47cbea15`, the signed-walk source at
`8ee99bc8` and the two independent readers at `8268978e`.
All were committed before the calculation. One implementation
propagates signed rows and uses character orthogonality to sum
flux products. The independent Claude Sonnet 5.5 implementation
propagates the actual XOR tags, explicitly adds all four
orientation pairs and uses packed polynomial products. Its
second reader computes (8) at every overlap. The first cost code
groups (4) by its final integer exponent.

For the packed products there are no carries into any retained
coefficient. Up to degree 48 each length-j row sum is at most
\(5^j\), and the total over tags in a coefficient of \(u_e\)
is at most \(4\cdot5^j\). The products for the parenthesis in
(6) are bounded by \(49\cdot24\cdot 5^{48}<2^{130}\), within
320 bits. Since \(2\operatorname{Tr} B_{\rm nb}^j\le768\cdot5^j\),
the positive exponential series for the total Z is dominated
coefficientwise by \((1-5t)^{-768}\). For \(n\le48\) its coefficient
is at most \(5^n\binom{767+n}{n}\le(5\cdot816)^n\le2^{576}\).
The additional convolution in (6) thus fits easily in 1024 bits.
Higher powers cannot cause a carry into lower digits. The signed
reader does not use packed arithmetic.

All 25 degree records, 529 ordered degree-pair records, 20 cost
rows and two endpoint records matched. Each reader used rational
comparisons for the decisions. The reported entries are both
rounded **up** to multiples of \(10^{-15}\). Each failure is
decided on the unrounded rational expression in (9), and provides
no lower bound on the true cost.

| Threshold | Last pass | Upper at pass | Next point | Upper at next |
|---|---:|---:|---:|---:|
| 1/80 | 0.642 | 0.012142285026991 | 0.643 | 0.012525581423759 |
| 1/45 | 0.659 | 0.021667283849994 | 0.660 | 0.022516889209293 |

At 0.545 the upper cost is 0.000885137887822, compared with
0.021956661723606 in D1. At 0.600 the terms inside the brackets
are as follows, rounded up independently.

| LL | 2 PH | 2 WH | HH | Infinite remainder |
|---:|---:|---:|---:|---:|
| 0.000181371412596 | 0.000595442184298 | 0.000384910665044 | 0.000708282856427 | 0.000006867505896 |

All six registered predictions passed. The checks rejected a
wrong coloring, dropped same-edge contributions, merged fluxes,
missing mixed terms and a deleted infinite remainder. At 0.675 the
infinite term alone inside the brackets is about 0.00772. It now
contributes about as much as HH. This is one reason to improve
the treatment of large degrees before further tuning the low
plaquettes.

Use Python 3.10 or later with assertions enabled. From
`ledger/evidence/YM-R428c/centered`, set OUT to an existing
absolute output directory, then run

```sh
python3 -I -B cost.py create "$OUT"
python3 -I -B independent_walk.py > "$OUT/independent-walk.txt"
python3 -I -B independent_cost.py "$OUT/independent-walk.txt" > "$OUT/independent-cost.txt"
python3 -I -B cost.py verify "$OUT" > "$OUT/verify.log"
HASHFILE="$PWD/results.sha256"
(cd "$OUT" && sha256sum -c "$HASHFILE")
```

## Not done / not checked

This proposal inherits the physical normalization and labelwise
matching argument of D. Codex Sol examined the coloring, overlap,
shift and conditional integration steps on paper. No independent
end-to-end proof audit or Lean proof of (9) has been completed.
The two arithmetic readers share the specified mathematical
formulas. Their agreement cannot validate an incorrect formula.
The comparison uses period two, fixed spatial side four and
strong coupling. It gives neither the interacting transfer
spectrum at large beta nor uniform control at a fixed physical
length. No continuum mass gap follows.
