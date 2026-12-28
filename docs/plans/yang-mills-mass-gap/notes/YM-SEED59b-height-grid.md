# YM-SEED59b. The endpoint response on a grid of height lists

## Result

Use the \(4s,8s,8s,8s\) ordinary Wilson law with \(M=\lfloor\beta^{1/12}\rfloor,\ L=M^2\). Set
\[
  T=\min(s,\lfloor\beta^{1/4}\rfloor),\qquad
  L\le d\le s,\qquad 1\le R\le\sqrt M,\qquad
  \tau=R^5/(\beta T),\quad \sigma=R^4/(\beta T).
\]
At this endpoint the two conclusions of SEED58b (1) still hold. Thus the original height has exterior prediction norm at most \(C\tau\), and the combination of SEED57f has norm at most \(C\sigma\). For \(T=\lfloor\beta^{1/4}\rfloor\) the squared prices are \(O(R^{10}\beta^{-5/2})\) and \(O(R^8\beta^{-5/2})\), respectively.

The new grid calculation below keeps **all** heights of a prescribed finite list at each center and bounds both the normalized prediction and the absolute cost. Only one coefficient direction per center needs the larger price. A spatially coherent sum of these directions is included in the bound.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED51, SEED53b, SEED57–59 and their inputs. The PI supplied the fixed-height Gram and single-patch direction argument. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED51-prediction SEED53b-susceptibility SEED57c-grid SEED57e-signed-response SEED57f-heights SEED58b-response SEED59-endpoint
do
    git show 1f335a5e2:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The true observation stays fixed

Let \(\mathcal C_d X=E[X\mid\mathcal H_d]-EX\) for the raw exterior at distance d and keep \(H_n,c_R,T_R,\mathcal U_n\) of SEED57e, with the six original point variations of radius \(\lfloor2^{-20}L\rfloor\). Then
\[
 \|\mathcal C_d\mathcal U_n\|_2\le C R^5/T,\qquad
 \left\|\mathcal C_d\cos(tH_n)
       +\frac{t^2 e^{-t^2 c_R/2}}{2\beta}\mathcal C_d\mathcal U_n
                    \right\|_2\le C\sigma,\quad 0\le t\le1.         \tag{1}
\]
Indeed the only use of the strict exponent \(A<3\) in the SEED58b proof is the appeal to SEED58 (2) in §1 there. At radius \(\lfloor2^{-20}T\rfloor\) use the fixed-moment conclusion in SEED59 §4 for all face bases within \(2K\), \(K=\lfloor 2^{-16} L\rfloor\). The score difference back to the original radius costs \(O_k(L^{-1})\) by SEED57b (6), hence is \(O_k(T^{-1/2})\). Consequently SEED58b (2) holds unchanged. This is done before any exterior projection. The larger support is permitted to cross the observation. All differentiated scores in SEED58b §§2–3 retain their original supports.

There is a rounding issue in substituting the endpoint. Since \(M\le\beta^{1/12}<M+1\), one has \(L\le T\le 8 L^{3/2}\). Every use of \(T\le L^{3/2}\) in SEED58b §§2–3 allows a fixed multiplier. In particular \(\delta L R^2 T\) and \(R^2T/L^2\) are still bounded for \(\delta=\beta^{-1/2}\), with no smallness requirement. This proves (1).

At the root the moment control is stronger. Denote the six original residuals in color l by \(u_l\). For all \(p\ge2\), by SEED59 (8) and the \(C\sqrt p/L\) score difference,
\[
 \big\||u_l|\big\|_p\le C(\sqrt{p/T}+\beta^{-1/8}p^{5/8}),\qquad
 \|\mathcal C_d\mathcal U_n\|_p\le C R^5 p^{5/4}/T .               \tag{2}
\]
For the second bound use \(\|T_R\|\le C R^5\), Hölder, and the centered projection's \(L^p\) norm at most two. In particular on any event B of probability \(b>0\),
\[
 E[{\bf1}_B|\mathcal C_d\mathcal U_n|^2]
            \le C (R^5/T)^2 b\,(1+\log(1/b))^{5/2}.               \tag{3}
\]
Apply Hölder at \(p=\max(4,2\log(1/b))\) in (2). This bound concerns the common conditional square. It does not assign this tail to the signed remainder in (1).

### 2. A local basis with one exceptional direction

Choose q distinct fixed heights \(0<t_1<\cdots<t_q\le1\). At each center take the centered column f with components
\[
 f_j=\int_{S^2}(\cos(t_j H_n)-E\cos(t_jH_n))\,d\sigma(n),
 \qquad \ell_j=t_j^2 e^{-t_j^2 c_R/2}.
\]
The surface measure here is probability measure. Take R above a sufficiently large fixed threshold and use the spacing and margins of SEED57c §3. Write h for spacing, \(N=m^3,\ mh\le s/2,\ h\in8\mathbb N,\ D=h/8\ge C_0 R\). All grid constants may depend on the fixed list. At a center let
\[
      b=E[f\mid\mathcal H_D],\qquad
            V=E[(f-b)(f-b)^{\mathsf T}].
\]
These are the **true** drift vector and innovation Gram. By translation V is the same at all centers. For all sufficiently large \(\beta\) and \(h/R\), \(V\succeq v_0 I_q\) for a constant \(v_0>0\).

To check this, the full centered scalar Gram has a uniform lower bound by SEED58b §4. Equivalently, a constant combination of the Gaussian radial sinc tests would have zero Taylor coefficients of degrees \(2,4,\ldots,2q\), giving the invertible Vandermonde system on the positive squared heights. Use compactness in \(c_R\) and the bounded-frequency comparison of SEED51. The drift Gram removed from this full Gram has small norm by the sum over q individual squared bounds. Use (1) at \(D\ge L\), and SEED57c (1) otherwise, valid at each height as in SEED57f §2. In the latter case the terms containing \(\beta^{-1}\) or \(s^{-12}\) tend to zero uniformly here, and \(R/D\) can be made sufficiently small.

Choose an orthogonal matrix O taking \(V^{-1/2}\ell\) to a positive multiple of the first coordinate. Set \(g=O V^{-1/2} f\). The innovation Gram becomes \(I_q\). By (1) and the same angular averaging as SEED57e §5, every coordinate has exterior prediction at most \(C_q\sqrt{z_j}\) for any distance at least L up to s, with
\[
                 z_1=\tau^2,\qquad z_2=\cdots=z_q=\sigma^2.        \tag{4}
\]
Indeed the averaged quadratic is common to all heights. It multiplies exactly \(\ell_j\) before the basis change. The matrix norm of the basis change is bounded, so the remainder is still \(O_q(\sigma)\). This construction makes no diagonalization claim on the spatial Gram.

### 3. Mix centers and keep the absolute cost

Keep a nonempty subset J of the new coordinates at every center. The full choice \(J=\{1,\ldots,q\}\) keeps the original span. The choice excluding 1 retains only the combinations annihilating \(\ell\). Put \(n=N|J|\), \(Z_J=\sum_{j\in J}z_j\). Let \(\mathcal B_J\) be the drift Gram of this list in the true middle law. Use
\[
 x=(R/h)^{32},\quad y=R^{10}/(\beta^2 h^2),\quad
 w_8=(R^4/\sqrt\beta)^4R^6/h^8,\quad
 w_{12}=(R^4/\sqrt\beta)^4R^{12}/h^{12},\quad
 u=R^{32}/s^{24},\quad m_*=\min(m,1+M^2/h).
\]
Then
\[
 \begin{split}
 \|\mathcal B_J\|_{\rm op}
      &\le C_q[x+m_*y+w_8+w_{12}+N(u+Z_J)],\\
 \operatorname{tr}\mathcal B_J^2
      &\le C_q[N(x^2+y^2+w_8^2+w_{12}^2)+N^2(u+Z_J)^2].           \tag{5}
 \end{split}
\]

Indeed the true Gram of the list is \(I_n+\mathcal B_J\). Innovations at one center are orthogonal to all drifts and to innovations at other centers, by the local conditional laws of SEED53b §1. At two different centers recondition the two scalar combinations in disjoint larger boxes at one quarter of the separation, exactly as in SEED57c (6). At one center simply use the original predictions for its entire drift block. For grid distance k, using \(k=1\) for same-center drift entries, the absolute entry between coordinates i and j is bounded by
\[
 C_q\left[x k^{-32}+u+\sqrt{z_i z_j}
  + {\bf1}_{kh\le8M^2}(y k^{-2}+w_8 k^{-8}+w_{12}k^{-12})\right].
\]
For a radius below L apply the local bound of SEED57c to each of the fixed heights with the bounded coefficients of §2. At larger radii apply (4). The \(O(k^2)\) spatial shell count and the fixed list size give (5) by the absolute row sum and squared-entry sum. In particular the sum over \(i,j\in J\) of \(z_i z_j\) is \(Z_J^2\). No spatial direction is projected out in this step.

For available arm distances \(k_\pm\ge\max(D,L)\) up to s let W project onto the chosen true span. Any functions used as endpoint observations here obey the support hypotheses of SEED53b §3. Write
\[
                  T_J=C_q N Z_J .
\]
Each true arm on W has squared Hilbert–Schmidt norm at most \(T_J\). This follows by applying (4) to every list entry, then using \((I_n+\mathcal B_J)^{-1}\preceq I_n\) for the normalization. Also each normalized prediction Gram is bounded above in positive order by \(\mathcal B_J(I_n+\mathcal B_J)^{-1}\), using the common exterior outside all D boxes. Its norm is at most \(\|\mathcal B_J\|/(1+\|\mathcal B_J\|)\). Taking the trace of the product of the two true compressed Grams gives the absolute bound on their overlap as in SEED53b (5)–(7). In the notation of SEED58b (7) the result is
\[
 \begin{split}
 p_J&=\min(T_J,\sqrt{\operatorname{tr}\mathcal B_J^2})
           +(\eta_-+\eta_+)\sqrt{T_J}+\sqrt n\,\eta_-\eta_+,\\
 G_{\rm sign}&\le 3\zeta+
 \left(p_J+\|\sqrt{D_\alpha}(P-W)\sqrt{E_\gamma}\|_{\rm HS}
                 +\rho\sqrt{d_\perp e_\perp}\right)^2
           +\alpha\operatorname{tr}E_{\rm G}
           +\gamma\operatorname{tr}D_\alpha .                     \tag{6}
 \end{split}
\]
Here the repaired products have separate operator errors \(\eta_-,\eta_+\), and the joint term uses the actual rank n. The common projection P, conditional corner, centering price and filters are unchanged. In particular dropping coordinate 1 changes W and hence changes the complement in (6).

### 4. Example

Take \(R\asymp M^{1/4},\ h\asymp M^{3/4},\ m\asymp M^9,\ s\ge4mh,\ k_\pm\ge L\) with the stated integer, margin and placement conditions. Then \(N\asymp M^{27},\ T\asymp M^3,\ x\asymp M^{-16},\ y\asymp M^{-23},\ w_8+w_{12}=O(M^{-49/2})\). For the full fixed list,
\[
                  NZ_J\asymp M^{-1/2}.
\]
The normalized squared prediction is \(O_q(M^{-1/2})\) and the absolute squared overlap at zero arm errors on this span is \(O_q(M^{-1})\). For a nonempty J excluding the first coordinate these bounds improve to \(O_q(M^{-1})\) and \(O_q(M^{-2})\). In this example the previous single-height coherent estimate at the particular exponent \(A=5/2\) contributes \(M^{1/2}\). SEED58b also allowed exponents arbitrarily close to 3 with constants depending on that choice. The endpoint removes this fixed power loss.

## Not done / not checked

**GAP:** q and the distinct heights are fixed. Neither a dense height family nor a uniform Gram bound for coalescing heights has been proved. Even the complete grid here retains the volume factor \(NZ_J\) and leaves the complementary common modes, the conditional corner, the approximation errors and both trace tails of (6). Apply estimates at the actual \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) and running coupling at cutoff first, then the same outer returns. No full first-mask or continuum gap conclusion follows.

## Resume here

The strip bound above \(\beta^{1/4}\) uses a triangle inequality on consecutive translated strips. Control their signed combination in a common frame, or isolate whether the residuals remain coherent on a longer run.
