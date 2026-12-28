# YM-SEED65. Cancellation on the cutoff band and the cost of closer probes

## Result

Use SEED64's ordinary pure SU(2) Wilson torus and notation at sufficiently large coupling,
\[
 \begin{split}
 M&=\lfloor\beta^{1/12}\rfloor,\quad L=M^2,\quad s\ge L,\quad
 T=\min(s,\lfloor\beta^{1/4}\rfloor),\quad R_0\le R\le M^{1/4},\\
 \delta&=\beta^{-1/2},\qquad b=\delta R^4,\quad
 \tau=\delta^2R^5/T,\quad \sigma=\tau/R .
 \end{split}
\]
On sides \(4s,8s,8s,8s\) let \(\mathcal H_d\) denote the raw exterior at periodic maximum distance d. Keep the three-color probe V of SEED63 and write \(\lambda_3,\mu_3\) for its conditional and ordinary laws. Choose an integer
\[
          \lfloor M^{9/8}\rfloor\le\ell\le\lfloor M^{5/4}\rfloor,
                       \qquad \ell\le d\le s .
\]
Use the two scales
\[
  P_{\rm band}=\min\!\left(\sqrt T,\frac{\ell^{16}}{\beta T R^{12}}\right),
  \qquad P_{\rm root}=\min\!\left(P_{\rm band},\frac{\ell^4}{R^2 T}\right).
                                                                    \tag{1}
\]
They are bounded below by an absolute positive constant. For \(j=\ell,L\) put \(Z_d^j=\delta^2\mathcal C_d\mathcal U_n^j\), using the root point cutoff \(\lfloor2^{-20}j\rfloor\) and the original infinite matrix of SEED61b. Then
\[
          D_{\rm KL}(\lambda_3\Vert\mu_3)
              =\frac{3(Z_d^j)^2}{4c_R^2}+O_p(\tau\sigma),           \tag{2}
\]
with \(2\le p\le C_0P_{\rm band}\) for \(j=\ell\) and \(2\le p\le C_0P_{\rm root}\) for \(j=L\). Here \(O_p\) is the exterior probability norm bound and \(C_0\) is any fixed constant. Both ranges permit arbitrary fixed moment orders by increasing \(C_0\). The same ranges apply to the relative square of SEED63 (1) in its square-root norm and the fixed-pair formula there. The scalar conclusions use the coefficient for one component.

In particular the original prediction suffices for the **mean** information down to \(\ell=\lfloor M^{9/8}\rfloor\). In the largest R and T regime the local predictor permits the full growing orders \(p\lesssim\sqrt T\) at \(\ell\asymp M^{39/32}\). The return to the old predictor at these full orders still uses \(\ell\asymp M^{5/4}\).

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED51–64 as cited. The PI proposed the orientation cancellation and the two-cutoff comparison. Author-side readers checked the growing ordinary moments, the contraction scales and the two gates. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED51-prediction SEED57b-pairs SEED60b-empirical SEED61-conditional-moments SEED61b-tilted-response SEED62-even-tests SEED62c-information SEED63-vector SEED64-spacing
do
    git show a7cb5f74c:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. An ordinary score estimate on the larger lift

Use the point residuals \(V_i^j(f)=F_i(f)-Z_{v_f^j,i}\) of SEED64 for a color i, all in the same signed coordinate frame based at the origin. The following estimates through §2 are ordinary moments, even when the paths or scores enter the eventual observation. Let z be a face cochain supported within \(2^{-16}L\) of the origin and put
\[
        a_z=\sum_f z(f)v_f^L,\qquad
        F_i(z)=\sum_f z(f)V_i^L(f)+Z_{a_z,i}.
\]
For \(2\le p\le C_0\sqrt T\),
\[
 \boxed{\displaystyle
 \|Z_{a_z,i}\|_p\le C\left[
 \sqrt p\left(\|z\|_{\ell^2}+L^{-2}\|z\|_{\ell^1}\right)
              +\delta p L^{3/2}\|z\|_{\ell^2}\right].}             \tag{3}
\]
Indeed \(\|a_z\|_{\ell^2}\le CL\|z\|_{\ell^2}\) by Young on the inverse cube. Use the infinite curl projection \(\Pi\) **before** taking the absolute estimate on its cutoff defect. By SEED57b (4),
\[
   \|d_1 a_z\|_{\ell^2}
    \le \|\Pi z\|_{\ell^2}
      +\sum_f |z(f)|\|d_1 v_f^L-\Pi\delta_f\|_{\ell^2}
    \le\|z\|_{\ell^2}+CL^{-2}\|z\|_{\ell^1}.
\]
Using the absolute first norm of the differentiated point kernel here would lose a logarithm. Now use the ordinary parallel Hessian estimate of SEED60b (6). All framed links are at root distance \(O(L)\), so the weighted sum there costs at most \(CL\|a_z\|_{\ell^2}^2\). This proves (3) by even rounding. It does not condition a larger score on an exterior intersecting its support.

For two adjacent faces f,g of the same orientation, with bases within \(2^{-17}L\), the ordinary estimate improves to
\[
       \|V_i^L(f)-V_i^L(g)\|_p
                       \le \frac{C\log(2L)}{L\sqrt T}.             \tag{4}
\]
To see this use SEED61 (2) at \(J=L\) with \(z=e_f^L-e_g^L\), of first norm \(O(L^{-1})\) and second norm \(O(L^{-3})\). Apply SEED61 (1) to the individual ordinary residuals and (3) to the combined score. The cube and action incidence differences cost \(C\delta p\sqrt L\log(2L)\) as in SEED61 §2. In all the bound is
\[
        C\left[(L\sqrt T)^{-1}+\sqrt p\,L^{-3}
            +\delta p L^{-3/2}+\delta p\sqrt L\log(2L)\right].
\]
Use \(p\le C_0\sqrt T,\ \delta L^{3/2}T\le C\). This proves (4) through growing p without replacing an ordinary p-norm by a weaker fixed inner moment.

### 2. Remove the six constant inputs from the band

Use SEED64's \(K=\lfloor2^{-16}\ell\rfloor,\ D=\lfloor2^{-18}\ell\rfloor,\ D'=\lfloor D/8\rfloor\). For its probe potentials \(v_D,w_D\) write
\[
    e_D=h-d_1 v_D-d_2^* w_D,\quad w_0=R^8/\ell^6,\qquad
                  W=F_n(e_D),\quad W'=W+Z_{\alpha,n},\quad
                  \alpha=v_D-v_{D'} .
\]
In each orientation the sum of \(e_D\) over the lift vanishes. The terms from the two compactly supported potentials are sums of first differences. The 12 component of h sums to zero by its spatial Laplacian, and the other components vanish. Thus
\[
 W=\sum_f e_D(f)\big(V_n^L(f)-(\mathsf S u_n^L)(f)\big)
                                                    +Z_{a_{e_D},n}.
\]
Telescope (4) for at most \(C\ell\) steps on the band. The band and telescopes are inside the permitted region at large M. Use \(\|e_D\|_{\ell^1}\le Cw_0\) and \(\|e_D\|_{\ell^2}\le Cw_0/\ell^2\) from SEED64 §2. By (3),
\[
                 \|W\|_p\le C w_0\left[
          \frac{\ell\log(2L)}{L\sqrt T}+\frac{\sqrt p}{\ell^2}\right]. \tag{5}
\]
Here \(\delta\sqrt p L^{3/2}\le C\). After division by \(\sqrt\sigma=\delta R^2/\sqrt T\), the two costs in (5) are bounded up to constants by
\[
         \frac{R^6\log(2L)}{\delta L\ell^5}\le C M^{-1/8}\log(2M),
         \qquad \frac{R^6\sqrt{pT}}{\delta\ell^8}.
\]
The latter is bounded exactly in the band range (1), up to fixed factors.

Now take the true closer exterior. Conditional Jensen at \(\max(k,p)\) gives \(W=O_*(\sqrt\sigma)\) in the mixed norm convention of SEED61b with the band range. For the **interior** score difference use SEED64 (4),(7), giving
\[
           Z_{\alpha,n}=O_*\big(w_0/\ell^2+\delta w_0\big)
                         =O_*(\sqrt\sigma).
\]
Use the same second ratio with fixed order and \(\delta\ell^2\le C\). Consequently \(W'=O_*(\sqrt\sigma)\) too. These estimates apply before any derivative is taken against an exterior multiplier. The derivatives in what follows are all on the smaller support.

### 3. Check the smaller interior and both returns to the predictor

For every local face the ordinary estimate of SEED64 (2) holds with the first bound there,
\[
             \|V_i^\ell(f)-V_i^L(f)\|_p
                            \le C(\sqrt p/\ell^2+\delta p/\sqrt\ell).
                                                                    \tag{6}
\]
The last power \(M^{-7/4}\) from that note is no longer imposed. The bound fits \(C/\sqrt T\) since \(pT\le C T^{3/2}\le C'\ell^4\) and \(\delta p\sqrt T/\sqrt\ell\le C\). Hence the local face moment estimates still hold, and the local \(Z_d^\ell\) has size \(O_p(\tau)\). For the change of the actual quadratic, multiply (6) by \(C\delta^2 R^5/\sqrt T\) by ordinary Hölder, the projected deterministic matrix bound and conditional Jensen as in SEED64 (3). Thus
\[
           \|Z_d^\ell-Z_d^L\|_p\le C\sigma
               \left[\frac{R\sqrt{pT}}{\ell^2}
                                  +\delta p R\sqrt{T/\ell}\right].  \tag{7}
\]
The first term uses the root gate in (1). The second is bounded even in the full growing range. This is a comparison of two exterior predictions under the same law. It does not move the observation.

Here are the remaining checks to apply the signed proof with these altered costs.

* SEED64 (4)–(6) for local variations follow with the new \(\ell\) using (6) above and
\(\sqrt T\log(2\ell)/\ell^2+\delta\ell^2\sqrt T\log(2\ell)\le C\).
This gives the same \(r_f/(\ell\sqrt T)\) translation price **in mixed norms** on the interior. The ordinary estimate (4) of this note was used only on the larger lift.
* Although \(w_0/b\) can grow, the actual factors \(W,W'\) each cost \(C\sqrt\sigma\le Cb/(R^2\sqrt T)\). The preliminary Stein estimate of SEED62 requires only \(O_*(b)\) there. The product \(WW'\) costs \(O_*(\sigma)\) directly. In the mixed terms the perpendicular derivative prices of SEED64 (8) use the deterministic band mass \(w_0\). The centered sign is preserved by the same true conditional integrations. Replacing undifferentiated band multipliers in SEED64 (9) gives
\[
  Cb\left[\sqrt\sigma/T+\delta\ell w_0+
                         \sqrt\sigma\,\delta(\ell+R^3)\right].
\]
The three ratios to \(\sigma\) are bounded by constants times
\[
 R^2/\sqrt T\le C M^{-1/2},\quad
 T\ell w_0\le C M^{-5/8},\quad
 \delta R^2\sqrt T(\ell+R^3)\le C M^{-11/4}.
\]
As there, these are the coefficient costs against the test and its one derivative, with the Gaussian test norm preserved by the \(4,4/3\) allocation. There is no assumption of independent band and patch.
* The remaining ratios from SEED64 §4 are
\[
  \delta R^5T,\quad b^2 T/R,\quad
  R^6/(\ell^2T)+R^{12}/(\ell^8T),\quad
  R^4/\ell^4,\quad R^4/\ell^2+R^{5/2}/\ell .
\]
All are bounded. The derivative tests still use \(\delta\ell R^2 T+\delta R^4 T+bRT\le C\). The final damping cost
\(b/T+\delta\ell R/\sqrt T+\delta^2R^4/T\)
is \(O(1/(RT))\).
* The absolute cutoff errors and the signed relative comparisons in SEED62c and SEED63 use \(b^8\le C\sigma\), \(Rb+R\tau\le C\), and the same crude log ratio on the raw spatial probe links, which fit well inside \(\ell\). None require growing p as a lower bound. Every fixed enlargement of an inner or outer order is paid by a fixed enlargement of \(C_0\). Thus the event comparisons, the two scalar and radial test estimates and their relative-square conclusions hold for \(Z_d^\ell\) throughout the band range.

This proves (2) for the local predictor. In the root range apply (7) also at doubled orders. The change of the signed term in the relative-square norm costs at most \(C|Z_d^\ell-Z_d^L|\), since the polynomial score \(j_k\) of SEED63 has bounded ordinary second moment and the denominator contains the marginal. The change in its squared coefficient costs \(O_p(\tau\sigma)\) by Hölder. The same comparison handles the two-copy difference in SEED63 (11). This gives the claimed return to the old predictor.

### 4. What is gained for the list

At \(R\asymp M^{1/4}, T\asymp M^3\) and \(\ell\asymp M^a\), the two ranges in (1) have exponents
\[
    \min(3/2,16a-18),\qquad
    \min(3/2,16a-18,4a-7/2)
\]
respectively. At \(a=9/8\) both permit every fixed p, which suffices for mutual information. At \(a=39/32\) they give \(3/2\) and \(11/8\), respectively. These are sufficient moment ranges only.

For each of N translated probes take \(d_i\ge\lfloor M^{9/8}\rfloor\), \(d_i\le s\). Require the joint reading of Y and all preceding vectors to be measurable in that center's actual raw exterior. Each one-center bound is \(I(V_i;\mathcal H_{d_i}^{(i)})\le C\tau^2\) by (2). Hence
\[
               I((V_i)_i;Y)+\sum_i I(V_i;V_{<i})\le C N\tau^2 .
\]
At the above R and T scales a grid of side count comparable to \(M^9\) and spacing \(2\lfloor M^{9/8}\rfloor\) fits with \(s\asymp M^{81/8}\) and a sufficiently large fixed multiplier. Its support margins fit for large M and one can take Y outside all the corresponding interiors. The cost is \(O(M^{-1/2})\). This is a placement example on a finite torus. No law for the growth of the issued physical extent is assumed.

## Not done / not checked

**GAP:** The joint exterior condition still excludes overlapping probe supports. The information bound remains extensive in the number of centers. The full physical interface, common complement, conditional corner, approximation errors and trace tails remain open. Use the actual coupling and size, cutoff first at fixed outer index and then the same outer returns. This does not settle the continuum mass gap.

## Resume here

The largest new ordinary contribution is \(\sqrt p\|e_D\|_{\ell^2}\) in (3)–(5). Check whether the absolute square of this near-boundary score can be replaced by a signed conditional square. Any transfer to a different predictor must also pay (7) or a sharper comparison under the true exterior.
