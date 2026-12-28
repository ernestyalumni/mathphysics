# YM-SEED58b. Transfer the larger radius to the original signed response

## Result

Use the original Wilson exterior and probe of SEED57e with
\[
 \begin{split}
 M&=\lfloor\beta^{1/12}\rfloor,\quad L=M^2,\quad L\le d\le s,\quad
                   1\le R\le\sqrt M=L^{1/4},\\
 T&=\min(s,\lfloor M^A\rfloor),\qquad 2<A<3\ \text{fixed},\qquad
 \delta=\beta^{-1/2},\quad \tau_T=\delta^2 R^5/T,\quad \sigma_T=\tau_T/R.
 \end{split}
\]
On the ordinary \(4s,8s,8s,8s\) periodic SU(2) field write
\(\mathcal C_d X=E[X\mid\mathcal H_d]-EX\). Keep the **original** point residuals of radius \(r=\lfloor 2^{-20}L\rfloor\), hence the same quadratic \(\mathcal U_n\) and matrix \(T_R\) as in SEED57e. Uniformly for \(0\le t\le1\), at large coupling,
\[
 \boxed{\begin{split}
   \|\mathcal C_d\mathcal U_n\|_2&\le C R^5/T,\\
   \left\|\mathcal C_d\cos(tH_n)+
      \frac{\delta^2t^2}{2}e^{-t^2 c_R/2}\mathcal C_d\mathcal U_n
                                                 \right\|_2&\le C\sigma_T .
 \end{split}}                                                      \tag{1}
\]
In particular the original single-height response costs at most \(C\tau_T\). If \(s\ge LR\) and \(A\ge5/2\), this already pays the previous two-height rate \(CR^4/(\beta L)\) on the original height. The two-height subtraction itself now costs \(C\sigma_T\).

The larger radius can exceed d. It enters only an unconditional moment estimate. The signed response uses the smaller variations throughout.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED51, SEED54c–58 and their inputs. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED51-prediction SEED54c-cosine SEED55-centered SEED55b-sources SEED57b-pairs SEED57c-grid SEED57e-signed-response SEED57f-heights SEED58-bootstrap
do
    git show d232f214e:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The same residual at two auxiliary radii

Use \(K=\lfloor2^{-16}L\rfloor\) and the original coordinate paths, including the same root and colors. For each face p based within \(2K\) write \(v_p\) for its point variation of radius r and \(\widetilde v_p\) for that of radius \(\lfloor 2^{-20}T\rfloor\). With \(F_l(p)\) the scaled framed face component in color l and Z the real action score of SEED57b,
\[
 V_l(p)=F_l(p)-Z_{v_p,l}
       =(F_l(p)-Z_{\widetilde v_p,l})+Z_{\widetilde v_p-v_p,l}.
\]
By SEED58 (2) the first parenthesis has \(L^k\) norm at most \(C_k/\sqrt T\) for each fixed finite \(k\ge2\). By SEED57b (6) the last term costs \(C_k\|\widetilde v_p-v_p\|_{\ell^2}\le C'_k/L\) by the squared inverse-cube tail outside r. In particular
\[
                      \|V_l(p)\|_k\le C_k/\sqrt T                  \tag{2}
\]
since \(T\le L^{3/2}\). With \(u_l\) the six-vector for the origin faces, \(\mathcal U_n=\sum_{l=i,j}u_l^{\mathsf T}T_R u_l\) for the two perpendicular colors. SEED57 (2) gives \(\|T_R\|\le CR^5\). Apply (2) at \(k=4\), then contract by the centered conditional projection, to prove the first line of (1). This step uses no integration by parts against the exterior test at the larger radius. It estimates the original variable on the original torus regardless of the location of that exterior.

### 2. Upgrade the small-degree tests

We give details to obtain the stronger second line of (1). In this proof use
\[
  a=(R/d)^8+R^8/s^6\le C b^2,\quad b=\delta R^4\le L^{-2},
       \qquad \delta\asymp L^{-3},\quad R^4\le L,\quad
                                      L\le T\le L^{3/2}.           \tag{3}
\]
Here T is the enlarged scale, distinct from the inner radii of SEED54c. Let Y be bounded, real, centered and measurable in the raw exterior \(\mathcal H_d\), with second norm at most one. Write \(C_t=\cos(tH_n),\ S_t=\sin(tH_n)\). By SEED54c, \(|E[Y C_t]|\le C b^2\).

The near parallel variation \(v'\) of SEED54c has \(\|v'\|_{\ell^2}\le CR\) by SEED57 (4) and \(\|v'\|_\infty\le C/R\) by SEED57e (3). For the original point score, the first line of SEED57e (4) improves to
\[
 \partial_{v',n} V_l(p)
  =(n\cdot l)\langle d_1v',\delta_p-d_1v_p\rangle
                              +O_k(\delta L R)                     \tag{4}
\]
where \(O_k\) refers to an \(L^k\) bound for fixed k. Indeed the mixed fixed-generator error from the differentiated real action costs at most
\[
 C_k\delta\sum_f r_f
     \left(\sum_{e\in f}|v'(e)|\right)
     \left(\sum_{e\in f}|v_p(e)|\right)
            \le C'_k\delta L\|v'\|_{\ell^2}\|v_p\|_{\ell^2}.
\]
Use SEED57b §2 with \(r_f=1+|x_f|_\infty\le C L\) on contributing faces and bounded incidence. The direct face and rotation terms still cost \(C_k\delta L/R\) by SEED57e. The error in (4) is at most \(C_k/(RT)\) by (3). The other estimates of SEED57e (4) still hold with \(\delta R^3\le1/(RT)\), and the local partner derivative errors in SEED57b (5) are \(O_k(\delta L)\).

It follows for local factors X and \(X'\) among \(F_l(p),V_l(p)\) that
\[
 \begin{split}
 |E[Y X S_t]|&\le C/(RT),\qquad
 |E[Y X X' C_t]|\le C/T,\\
 |E[Y F_{l_1}(p_1)F_{l_2}(p_2)F_{l_3}(p_3) S_t]|
                                                    &\le C/(RT).   \tag{5}
 \end{split}
\]
For the one-residual sine equation in SEED57e §2 use (2) and (4). The source costs \(C[b/\sqrt T+b^2+1/(RT)+\delta^2R^4/\sqrt T]\le C'/(RT)\) and the initial sine is zero. Adding back the score uses the coefficient \(O(1/R)\) on differentiating the sine and the centered cosine bound. For the pair, two residuals cost \(C/T\), and each score replacement leaves a bounded multiple of the centered cosine or a one-factor sine, plus \(O(\delta L+\delta R^3)\). For the triple, three residuals cost \(C T^{-3/2}\le C/(RT)\). Each partner derivative uses the one-factor sine. The sine derivative has coefficient \(O(1/R)\) multiplying the pair estimate, plus \(O(\delta R^3)\). This proves (5).

Accordingly the three polynomial sources \(\mathcal D,\Omega,\partial_{v',n}Q\) of SEED57e §§1–2 now cost \(C\sigma_T\) against their indicated trigonometric functions. Use coefficient bounds \(C\delta^2 R^5\) for the cubic and \(C\delta^2R^4\) for each quadratic. The total Taylor and spatial remainder \(C(\delta^3 R^6+\delta^2R^8/K^3)\) divided by \(\sigma_T\) is \(O(\delta R^2 T+R^4T/L^3)\), bounded by (3).

### 3. Mixed products and the retained contraction

Keep the decomposition and signs of SEED55b (2). For both distant factors W and \(W'\) the estimate of SEED55 (5) extends to
\[
                 \|W\|_{16}+\|W'\|_{16}
                  \le C(a+b/d^2)\le C' b/L^2.                     \tag{6}
\]
For the cutoff face use the fixed sixteenth moment. For a distant score \(Z_{\alpha,n}\), integration by parts on the fifteenth power gives \(\|Z_{\alpha,n}\|_{16}^2\le15\|D_{\alpha,n}^2 S\|_8\). Apply SEED55 (6) with eighth norm on the Hessian and sixteenth norms on the link deviations, using SEED4 (6) and the same path bounds. This yields (6) including the original frame.

SEED57b (2) gives \(\|Q_0\|_2\le C b R^{-5/2}\), since \(p_*(L)\le C R^{-5}\) here. Interpolate with the eighth norm in SEED57c (4) with weight \(5/6\) on the second norm. Including the tail \(O_{16/7}(b(R/L)^4)\) gives
\[
             \|Q\|_{16/7}\le C b R^{-25/12}\le C b R^{-2}.
\]
Hence \(WQ,W'Q\) cost \(C b^2/(L^2 R^2)\le C'\sigma_T\) in second norm, since \(R^2T\le L^2\). Two distant factors cost \(C b^2/L^4\). The terms \(J\mathcal D,J\Omega'\) cost \(C b\delta^2 R^5\le C'\sigma_T\) as \(bRT\le1\). Replacing the square by \(Q_0^2\) costs \(Cb^2(R/L)^4\le C'\sigma_T\) by \(R^8T\le L^4\).

As in SEED57e §3 contract the two pairs in \(E[Y C_t Q_0^2]\). The following are bounds on the costs divided by \(\sigma_T\), using only the original point variations.
\[
\begin{array}{c|c}
 \text{term} &\text{upper bound up to a fixed factor}\\ \hline
 \text{SEED57b (7) summed} & \delta R^5 T\\
 \text{two contractions} & b^2 T/R\\
 \text{no contractions, SEED57b (10)} &
                 R^6 T/L^4+R^{12}T/L^{10}\\
 \text{one contraction, defect in SEED57e (7)} & R^4 T/L^5
\end{array}
\]
Each is bounded by (3). In the one-contraction terms the second line of SEED57e (7) still costs \(C(R^4/L^{3/2}+R^8/L^{11/2})\le C'R^4/L^{3/2}\). By (2) the third line is now at most \(C R^{5/2}/\sqrt T\). Thus the error on the squared norm after including \(\delta^2\) and dividing by \(\sigma_T\) costs at most
\[
       C[R^4 T/L^3+R^{5/2}\sqrt T/L^{3/2}]\le C' .
\]
This proves
\[
           E[Y C_t Q_0^2]=\delta^2 E[Y C_t\mathcal U_n]+O(\sigma_T).
\]

For a product of two perpendicular origin residuals in the same color, the damping equation of SEED57e §4 has derivative error bounded by
\[
           C[b/T+1/(RT^{3/2})+\delta^2 R^4/T]\le C'/(RT)
\]
using (2),(4) and \(n\cdot l=0\). Multiplying by \(\delta^2 T_R\) and summing the fixed number of entries costs at most \(C\sigma_T\). The two damping factors therefore still combine to \(e^{-t^2 c_R/2}\) under the signed source integral. Integration and duality as in SEED57e §4 prove (1), including its sign and \(t^2/2\) coefficient.

### 4. True finite height spans and the remaining interface

For any fixed list of distinct positive heights up to one, average over n to obtain the centered spherical cosines \(f_j\) of SEED57f. The preceding equation uses one common scalar response, since averaging \(\mathcal U_n\) gives two thirds of the sum over three orthogonal colors. Its coefficient vector is proportional to \(\ell_j=t_j^2 e^{-t_j^2 c_R/2}\). As observed in the independent SEED57e audit, the centered Gram is uniformly positive definite for fixed distinct heights and R sufficiently large. Indeed the Gaussian radial functions \(\operatorname{sinc}(t_j |x|)\) cannot have a constant combination with nonzero coefficients, by the Vandermonde matrix of their Taylor coefficients of orders \(2,\ldots,2q\) even for a list of length q. Use compactness in \(c_R\) by SEED8b (8) and the bounded-frequency comparison of SEED51 §4 for all products. Thus the prediction on the normalized span costs \(C_q\tau_T\) in norm, and \(C_q\sigma_T\) on combinations annihilating \(\ell\). In particular the original direction also benefits from the larger radius.

For the translated grid keep the two choices of a **single scalar per center** separate. Use SEED57c §3 for the original scalar and SEED57f §2 for the two-height scalar. The bounds in those sections apply with their coherent terms \(z_5,z_6\) respectively replaced by
\[
            z_{\rm orig}=\frac{R^{10}}{\beta^2 T^2},\qquad
            z_{\rm two}=\frac{R^8}{\beta^2 T^2}.
\]
Indeed for reconditioning radii below \(M^2\) use the original local terms of SEED57c (6) including \(u\). Above or at \(M^2\) apply (1) to both probes regardless of whether either conditioning box contains the larger auxiliary support. Reflections use the corresponding lifted construction in the reflected geometry. With \(z\) denoting the chosen term and \(k_*\ge M^2\) on the available arms, the conclusions include
\[
 \begin{split}
 \|\mathcal B\|_{\rm op}&\le C[x+m_*y+w_8+w_{12}+N(u+z)],\\
 \operatorname{tr}\mathcal B^2&\le
            C[N(x^2+y^2+w_8^2+w_{12}^2)+N^2(u+z)^2],\\
 T_*&=CNz/v_0,\qquad
 p=\min(T_*,\sqrt{\operatorname{tr}\mathcal B^2}/v_0)
              +(\eta_-+\eta_+)\sqrt{T_*}+\sqrt N\,\eta_-\eta_+,\\
 G_{\rm sign}&\le3\zeta+
   \left(p+\|\sqrt{D_\alpha}(P-W)\sqrt{E_\gamma}\|_{\rm HS}
                    +\rho\sqrt{d_\perp e_\perp}\right)^2
             +\alpha\operatorname{tr}E_{\rm G}+\gamma\operatorname{tr}D_\alpha .
 \end{split}                                                       \tag{7}
\]
Here W denotes the projection onto the chosen span, and \(T_*\) bounds the squared Hilbert–Schmidt cost of each true arm there. All other quantities and geometric assumptions are those of SEED57c (6)–(8) and SEED57f (2)–(3). The finite list statement at a single patch does not multiply the grid bound without further accounting.

In SEED57f's example \(R\asymp M^{1/4},\ h\asymp M^{3/4},\
N\asymp M^{103/4},\ s\ge4mh,\ k_*\ge M^2\), take \(A=5/2\).
Then \(N z_{\rm orig}\asymp M^{-3/4}\), \(N z_{\rm two}\asymp M^{-5/4}\).
For the original span, the normalized squared prediction is \(O(M^{-3/4})\) and zero-error absolute squared overlap \(O(M^{-3/2})\). In particular the original coherent upper term that grew as \(M^{1/4}\) in that example now decays.

## Not done / not checked

**GAP:** A full physical face can still exceed the paid volume in (7). The remaining common directions, corner correlation, normalized arm approximations and both trace tails need separate bounds. Use \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) and the issued coupling at each fixed outer index with cutoff first, then the same outer returns. The proof gives neither a full first-mask estimate nor a continuum mass gap.

## Resume here

SEED58 loses a fixed power below the radius \(\beta^{1/4}\) in controlling the restriction on all ordinary-tree chords. Test an integrated fourth-power penalty on the actual pressure insertion or a comparison between two different roots. Preserve the signed conditional square and the full span cost in (7).
