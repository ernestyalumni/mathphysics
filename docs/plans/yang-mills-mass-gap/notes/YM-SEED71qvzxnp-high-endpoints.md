# YM-SEED71qvzxnp. High conditional estimates and the remaining sixth-order coefficient

## Result and scope

This note concerns the **high integration** on the ordinary periodic four-dimensional fundamental SU(2) Wilson chart of SEED71qvzxna (NA). Uppercase suffixes refer to the corresponding SEED71qvzx notes. We use the full product chart \(e^{v_e}e^{a_i}\), with the twelve angular columns of MJ (3). Everything below is before any sign selection or change of law on a record.

**Conjectured**, subject to the local paper inputs listed here. We use the deterministic complement, inverse and first-difference comparisons of NK §3 at the cutoffs checked below, the rooted sums, kernel estimates and fixed-box coefficient identification of NA §§2–5, the centered moment method of NH, the determinant representation MJ (3)–(4), and the high Gaussian graph proof of NN §§1–3. Their ordering hypotheses are checked anew where needed. We use NL (1) only in stating the resulting size of the fourth-order term. This argument extends parts of NM and NO. It separates a direct determinant estimate from a signed coefficient estimate.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 606ec6cc5 "$N" | grep -E '/YM-(R(369|373|375)-|SEED71qvzx(mj|n[a-hk-oq])-)'
~~~

Set
\[
 \begin{gathered}
 L=\log t,\quad \lambda=t^{-1/2},\quad d=b^{-1}\asymp\lambda^{2+\sigma},
 \quad\theta=d/\lambda,\quad R=\lambda^\zeta,\quad r=\lambda^{1+c},\\
             0\le\sigma<c<\zeta<2/3,\qquad 2c<\zeta+\sigma.          \tag{1}
 \end{gathered}
\]
For example take \(c=\sigma+\tau,\ \zeta=\sigma+3\tau\) with \(0<3\tau<2/3-\sigma\). All strict powers absorb fixed powers of L, indicated by \(O_L\) or \(\lesssim_L\). Write \(\ll\) for a strict power saving. Use comparable periods \(b\le N_i\le2b\) with \(W=\prod N_i\), counting norms and normalized Fourier transform. In the co-closed mean-zero slice use the positive Laplacian D and the bands S, M, H below r, from r inclusive to R exclusive, and from R inclusive, in \(\rho_\infty(p)=\max_i |1-e^{\mathrm i p_i}|\). Let \(\rho(p)^2=\sum_i |1-e^{\mathrm i p_i}|^2\). Use NK (3), so
\[
 v=\lambda(x+y),\quad x=z+m,\quad
 z\in S,\ m\in M,\ y\in H,\qquad
 \|z\|_\infty<\epsilon\theta,\quad
 \|m\|_\infty<R L^{12},\quad
 \|\lambda y\|_\infty<c_*R .
\]
The angles obey \(\max_iN_i|a_i|<.55\pi,\ b\,{\rm dist}(a,\mathcal C)<\kappa\) with \(\mathcal C\) the collinear cone. All chart constants are fixed sufficiently small. Let \(V=t S_a(v)-j_a(v)\) with the Wilson action, face price \(1-\operatorname{Re}U_f\), and full log Jacobian j. Use derivatives of V in the **scaled** field \(x+y\), and derivatives of j in v unless stated otherwise. Let \(\Psi(x)=-\log\int_H e^{-V}dy\) on the indicated fixed domain. Use \(E_H\) for the actual high law given x and E for the subsequent law proportional to \(e^{-\Psi(z+m)}dm\) given z, at the same fixed a. Put
\[
 G=P_H D^{-1},\quad A=G^{1/2},\quad
 \gamma=N(0,G),\quad \mathcal U=\nabla_y V-Dy .
\]
Use zero extensions in these formulas. In grading by \(\lambda\) freeze \(a/\lambda^2\). Write \(\mathcal P(x)\) for the displayed part of NA (13), keeping the exact \(Q_a=S_a''(0)\). Write \(C_{\le3}\), \(H_{\le j}\) for the respective formal coordinate score through grade three and Hessian through j, including their powers of \(\lambda\). The coefficient interpretation is the fixed-box one in NA (10).

We obtain the following comparisons.

1. At fixed x, the high mean is \(O_L(\lambda+\lambda^2/R^2)\) in maximum norm. The endpoint estimate NH (4) holds. The errors \(\Psi''-H_{\le3}\) and \(\Psi''-H_{\le4}\) on arbitrary low unit pairs cost \(O_L(\lambda^4)\) and \(O_L(\lambda^4R+\lambda^5)\), respectively. On a soft and a middle slot the error from \(\mathcal P\) is \(o(\lambda dR)\).
2. With the temporary middle mean hypothesis \(\|Em\|_\infty\le\epsilon\theta\), the high coordinate error satisfies \(\|E(\Psi'-C_{\le3})\|_\infty=o(\theta r^2)\). Section 6 gives the checks closing this hypothesis.
3. For soft unit tests h,k the result takes the form
\[
 E(\Psi''-\mathcal P)[h,k]
     =\lambda^6\mathfrak M_6[h,k]+\mathcal D[h,k]+o(d^2).           \tag{2}
\]
Here \(\mathfrak M_6=\mathfrak M_6^{[4]}\) is the signed coefficient of \(\lambda^6\) of the scaled high marginal Hessian at \(x=0,a=0\) using the **quartic Taylor polynomial of the log Jacobian** in the formal coefficient. The residual \(\mathcal D=E D_J\) is the true direct expectation in (10). Section 8 specifies the adjustment for the alternative convention using the full Jacobian coefficient. Formula (19) retains the fourth-order term and requires no estimates on individual fifth or sixth determinant derivatives. For (2) we use the signed two-loop estimate NL (1).

The powers in (1) do not require \(\lambda\ll R^2\). At \(\sigma=.6\), for example, one may take \(c=.61,\ \zeta=.63\). This is a local calculation. Neither original-law placement nor a weighted count at these widths is proved here.

### 1. Centering the high law twice

In NK §3 the complement parameter is bounded by
\(\epsilon+\lambda R L^{12}/r+c_*=\epsilon+o(1)+c_*\).
The action Hessian bound there uses \(|a|+\|v\|_\infty\le(c_*+o(1))R\) and \(\lambda\ll R\). Thus \(V''|_H\succeq D|_H/2\), valid also under arbitrary linear tilts. By the convex-domain argument of NA §1 and NH (2), high centered linear tests have sub-Gaussian proxy \(2G\), and for fixed \(p\ge2\)
\[
        \|f-E_H f\|_{L^p}\le C_p
           \big\|\,\|A\nabla f\|_2\,\big\|_{L^p}.                   \tag{3}
\]
Indeed apply the variance inequality to \(|f-E_H f|^{p/2}\), use Hölder, and iterate by halving down to the ordinary variance bound. The same estimate holds on adjoining any fixed number of independent Gaussian fields of covariance G with the corresponding product metric. All random norm bounds below allow every fixed moment unless a lower order is specified.

Temporarily suppose \(\|E_H y\|_\infty\le R\). Then the high maximum costs \(O_L(1)\) in moments, by the bounded inverse diagonal and the polynomial number of coordinates. Integrations by parts to fixed orders cost \(O(t^{-\infty})\), meaning every fixed inverse power. Insert the cutoff between one half and three quarters of the high radius as in NA §1. The tail is at most \(CW\exp(-c_0 R^2/\lambda^2)\), while the inverse bounds, derivatives and dimensions used here grow at most polynomially. Suppress these errors.

Let \(S_3=S_0'''(0)\) and put
\[
 U_1(Y)=P_H S_3[x+Y,x+Y,\cdot]/2,\qquad
 T(Y)=GU_1(Y),\qquad B=G\mathcal U.
\]
As in NH (3),
\(\mathcal U=\lambda U_1(y)+\mathcal U_2^+\)
where the remainder in maximum norm and its first derivative in operator norm are \(O_L(\lambda^2)\). Use locality, the bounded Jacobian Hessian, Taylor at the origin and the zero-mode exclusion for the constant first variation. The bare high-to-low quadratic vanishes by translation. For \(Y=u y+\sqrt{1-u^2}\,y_G\) with \(0\le u\le1\), \(y_G\) independent of law \(\gamma\), we claim
\[
        \sup_i\|T_i(Y)\|_{L^p}\lesssim_{L,p}1,\qquad
        \|E_H y\|_\infty\lesssim_L\lambda+\lambda^2/R^2\ll R .      \tag{4}
\]

For the centered part of the first bound use \(f=G e_i\), which has \(\|f\|_2\lesssim_L1\) by the normalized inverse-fourth sum. Estimate (3) uses \(\|A S_3[f](x+Y)\|_2\). Its centered input part costs \(C_p\|A S_3[f] A\|_{\rm HS}\lesssim_{L,p}1\), by the centered linear bounds row by row. For this Hilbert–Schmidt bound the local vertices place a shifted diagonal f between shifted kernels. The normalized convolution of two inverse squares is \(O(L)\) by Cauchy. The mean part uses \(\|A\|\le1/R,\ \|x+E Y\|_\infty\lesssim_L R\), where here the expectation includes both copies at fixed x.

For the uncentered part let \(X=\sup_i\|T_i(y)\|_{L^2}\). High integration by parts twice gives the matrix identities
\[
 E_H y=-E_H B,\qquad
 E_H yy^*-G=-E_H(By^*)=-E_H[(\nabla B)G]+E_H BB^*.                \tag{5}
\]
Here \((\nabla B)_{ij}=\partial_j B_i\), with projected derivatives. Indeed for any test f the identity is \(E_H[y f]=E_H[G\nabla f-B f]\). In the last identity of (5), the derivative term between individual coordinate vectors is bounded by \(O_L(\lambda R+\lambda^2)\). The leading operator between two G columns is \(\lambda S_3[x+E_H y]\), of norm \(O_L(\lambda R)\) by locality. Also
\[
 \sup_i\|B_i\|_{L^2}\lesssim_L\lambda X+\lambda^2/R^2
\]
by the first norm of G. Hence the entrywise error in (5) is at most
\(O_L(\lambda R+\lambda^2+(\lambda X+\lambda^2/R^2)^2)\).
It is \(o(R^2)\) while X is at most a fixed polylogarithm, since \(\lambda^2\ll R^3\). For the interpolated Y, the same uncentered second-moment error is multiplied by \(u^2\).

In \(E T(Y)\), the pure Gaussian pair contraction is spatially constant and is killed by G. All x and mean cross terms cost \(O_L(R^2)\) before the outgoing G. Thus under the temporary bounds the result is \(O_L(1)\). For a precise continuation, at \(x=0\) both means of y and \(T(y)\) vanish by translation. Choose a fixed logarithmic threshold \(L^C\) for X larger by a power of L than the centered bound and the bound from the \(O_L(R^2)\) terms. The \(o(R^2)\) contribution after G remains small by a power for that fixed C. Then the X bound improves strictly, and (5) improves the mean bound strictly. Continuity on the segment to the given x closes both. This proves (4), including any fixed first difference of its first output. Nested Gaussian interpolations have this same marginal form. No maximum of the individual random outputs \(T_i\) was taken.


### 2. Determinant estimates used by the high score

We check the replacements for the gradient and its derivative. These are weaker than the final required estimate on the **mean** Hessian in (2). In MJ (3) let P project onto gradient and constant columns, \(I+\Delta\) be the complement matrix, and \(N=(I+\Delta)^{-1}\). Let K denote a kernel in the finite list of MJ §1 with \(KP=K\). These translation kernels have order at worst minus one, include the true constant-column convention, and have pointwise bound \(C(1+\operatorname{dist})^{-3}\). The row differential of the exponential has already been factored out. Write \(H'\) for any first derivative of the complement against a counting-unit link test at zero. Such derivatives are sums of \(P\,{\rm diag}(h')K\) with bounded second norm of the diagonal. Set \(s_*=|a|+\|v\|_\infty=O_L(\lambda)\). By MJ (4) and the chart comparison,
\[
 \|\Delta\|+\|N\|\le C,\quad
 \|\Delta H'\|_{\rm HS}+\|H'\Delta\|_{\rm HS}
 +\sup_i\|\Delta Pe_i\|+\sup_j\|e_j^*K\Delta\|\lesssim_L s_* .
\]
As in NO §3 and NM §3, the following estimates hold at each fixed low input, in high moments of the suprema over the indicated marks and coordinates,
\[
 \|\Delta^2 H'\|_{\rm HS}+\sup_j\|e_j^*K\Delta^2\|
                 \lesssim_L\lambda R,\qquad
 \sup_i\|\Delta^2Pe_i\|\lesssim_L\lambda^2.                         \tag{6}
\]
The last estimate follows by removing one bounded projection and diagonal of size \(O(s_*)\) from the left. The convolution of two inverse kernels against the remaining diagonal has column second norm \(O_L(s_*)\).

For the first estimates use \(Q={\bf1}_{\rho\le4R}\) including constants. Split y into dyadic bands \(y_q\) of \(\rho_\infty\) scale q from R up, with sharp rectangular restrictions. Each \(\|y_q\|_\infty\lesssim_L q\). Indeed the diagonal of the restricted G is \(O(q^2)\), and the sharp projections on the high mean in (4) cost logarithms. The term \(U_q=P\operatorname{ad}(\lambda y_q)B_0P\) has norm \(O_L(\lambda)\) by R369 (7) applied on that band. All other diagonals in \(\Delta\) have size \(O_L(\lambda R+d+\lambda^2)\). It follows that
\[
 \|\Delta(I-Q)\|+\|(I-Q)\Delta\|\lesssim_L\lambda .
\]
For the restriction on the left the linear x term has frequencies \(\rho\le2R\), so output beyond \(4R\) forces input beyond \(2R\). The term \(C-I\) of MJ has size \(O_L(\lambda^2)\) against a projection of order zero. The pure angular terms have constant coefficients, and their nonconstant multipliers have size \(O_L(d\lambda)\) before an inverse of norm \(O(1/d)\).

For \(\|Q\Delta H'\|_{\rm HS}\) and \(\|e_j^* K\Delta Q\|\), all terms except \(U_q\) at \(q>16R\) cost \(O_L(\lambda R)\) by MJ (4) with the actual diagonal sizes. On such a large band, in \(Q U_q P e_i\) the \(B_0P\) input can be smoothly restricted to frequencies comparable to q. Its first norm is \(O(1/q)\), and QP has column second norms \(O(R^2)\). This bounds the column by \(O_L(\lambda R^2)\). For \(Q U_q H'\), split the last K on the right by Q. On \(KQ\) use row second norms \(O(R)\) and \(\|U_q\|\lesssim_L\lambda\). On \(K(I-Q)\) use its norm \(O(1/R)\) following the column bound with the second-norm diagonal. For \(e_j^*K U_q Q\), the first kernel can instead be smoothly restricted at q, giving first norm \(O(1/q)\), followed by the diagonal \(O_L(\lambda q)\) and \(B_0P Q\) of row second norms \(O(R)\). This proves both estimates, and inserting \(Q+(I-Q)\) between the two deltas gives (6).

The inverse traces in NA §2 now bound the Taylor errors at fixed x by
\[
 \begin{aligned}
  \|\nabla_v^2 j-(\nabla_v^2 j)_{\le2}\|_{\rm op}
                   &\lesssim_L\lambda^2 R,\\
  \|\nabla_v j-(\nabla_v j)_{\le3}\|_\infty
                   &\lesssim_L\lambda^3 R .
 \end{aligned}                                                      \tag{7}
\]
The indicated degrees count \(\lambda\) **inside** the derivatives. For the first line expand N through its quadratic term. In the trace at a single second derivative the remainder \(-\Delta N\Delta^2\) pairs the row bound \(O_L(\lambda)\) with the single-column estimate of (6). In the product of two first derivative traces' factors \(N M_h N M_k\) with \(M_h=\partial_h(I+\Delta)\), keep one trace of that product. At fixed origin marks a cubic inverse remainder against a constant opposite factor costs \(O_L(\lambda^2R)\) by cycling a single \(\Delta\) and a double \(\Delta\) onto the two marks, using (6). Two nonconstant inverse changes, one through its quadratic remainder, cost the same by Hilbert–Schmidt pairing. Terms with changes of the mark coefficients use the same bounds multiplied by the maximum size of those changes, or the two-sided \(O_L(s_*)\) estimate when two inverse increments are needed. Finite Taylor monomials with at most four kernel factors obey the rooted sums of NA §2.

For the second line use \(N=I-\Delta+\Delta^2-\Delta^3+\Delta^2 N\Delta^2\) in the single trace with a coordinate mark \(Pe_i e_j^*K\) times a bounded coefficient. The remainder pairs the two coordinate estimates in (6). Remaining ordinary Taylor errors through length four cost \(O_L(\lambda^4)\) by the same rooted sums. Include the local log determinant in both lines. Terms of higher weighted degree at an allowed ordinary degree are bounded since \(|a|=O(\lambda^2)\). This proves (7).

Thus in NN (3) we can use
\[
 \mathcal U=\sum_{j=1}^4\lambda^j U_j+\mathcal U_*,
 \qquad \|\mathcal U_*\|_\infty+\|\nabla_y\mathcal U_*\|_{\rm op}
                                  \lesssim_L\lambda^4 R .          \tag{8}
\]
The factors on the determinant are \(\lambda,\lambda^2\), respectively, and the action Taylor error costs \(O_L(\lambda^5)\). Projections have logarithmic first norms. The same maximum error holds for the direct low coordinate before averaging. In a covariance input \(V'[h]\) the gradient of its grade-four truncation error has counting norm \(O_L(\lambda^4 R)\). All retained coefficient tensors use at most four determinant derivatives at the origin and have the rooted bounds of NA.

### 3. Replacing both covariance inputs

Let \(f_h\) be \(V'[h]\) through grade four for a unit low h, suppressing constants in y. Let \(R_h=V'[h]-f_h\) modulo such constants. We prove
\[
 \left|\operatorname{Cov}_H(V'[h],V'[k])
                    -\operatorname{Cov}_H(f_h,f_k)\right|
                             \lesssim_L \lambda^5R+\lambda^6/R .    \tag{9}
\]
In fact (3) gives \({\rm sd}_H(R_h)\lesssim_L\lambda^4\). The inputs of grade at least two have standard deviation at most \(O_L(\lambda^2/R)\). This handles all products except the ones with the grade-one input \(\lambda f\), \(f=S_3[k,x+y,x+y]/2\).

Use the Gaussian inverse \(\mathcal R\) of NN (3) and put
\[
 w=G\nabla\mathcal R f=G S_3[k](x+y/2).
\]
Then \(\|w\|_2\lesssim_L1\). For the centered input use the row second moments in the high metric and \(\|G S_3[k] A\|_{\rm HS}\lesssim_L1\) as in NO §2. In the squared Fourier sum the two high lengths differ by at most \(2R\) and are comparable. The whole cubic gains one length, leaving the normalized inverse-fourth sum. For the mean part the estimate must allow the larger high mean in (4). Move the cubic difference onto k or \(G f_0\) for a unit dual vector \(f_0\). Their differentiated costs are at most \(2R\) and \(1/R\) respectively, with undifferenced norms at most one and \(R^{-2}\). Thus the cost is \(O(1/R)\) times \(\|x+E_Hy/2\|_\infty\), as required.

Equation NN (3) gives
\[
 {\rm Cov}_H(f,R_h)=E_H(w\cdot\nabla R_h)
                       -{\rm Cov}_H(w\cdot\mathcal U,R_h).
\]
In (3) applied to \(w\cdot\mathcal U\) the gradient term from \(\nabla\mathcal U\) costs \(O_L(\lambda/R)\) since \(\|\nabla\mathcal U\|\lesssim_L\lambda\). The other term is \(A S_3[k] B/2\), up to projection, with \(B=G\mathcal U\). Move its difference onto k or the output A. On the former use \(\|\nabla_{\rm lat}k\|\le 2R\) against \(\|A\|\le1/R\), and on the latter \(\|\nabla_{\rm lat} A\|\le C\). For each translated product of a k entry or its difference with a B entry sum the squared deterministic weights against the individual second moments of B. This bounds the cost by \(O_L(\lambda+\lambda^2/R^2)\), within \(O_L(\lambda/R)\). Thus multiplying the two covariance terms by \(\lambda\) gives (9). This proves the estimate in the true conditional law without expanding a random covariance past grade four. Section 8 checks the effect on the **formal** grade-six constant separately.


### 4. Recursion through grade eleven

In the direct coordinate take the Taylor polynomial through grade four. In the Hessian mean retain the action through grade six and the scaled determinant term \(-\lambda^2 j''\) through grade four. In the covariance take both inputs through grade four as in (9). Denote the corresponding true means and Hessian combination by \(C_*,H_*\). All projections and the negative covariance sign of NA (7) are retained. The discarded Hessian action term costs \(O_L(\lambda^7)\). Define
\[
 D_J(x)[h,k]=-\lambda^2 E_H\big[(j''-(j'')_{\le2})[h,k]\big].
\]
Then
\[
            \Psi''=H_*+D_J(x)+O_L(\lambda^5R+\lambda^6/R+\lambda^7),
            \qquad \|D_J(x)\|\lesssim_L\lambda^4R .                 \tag{10}
\]
The last estimate suffices for the joint and mixed rows. We leave the sharper bound on the average in the soft row separate.

Apply NN (3) to the polynomials, using (8) and stopping a branch when its total grade exceeds eleven or a nonpolynomial \(\mathcal U_*\) is inserted. The mean inserts \(\langle\nabla\mathcal R f,G\mathcal U\rangle\) with a minus sign. The covariance either joins its components once at unchanged grade or inserts that expression in the first component with a minus sign. The bounded number of iterations uses (3), (4) and the bounded rooted sums. The inverse Ornstein–Uhlenbeck gradient is the interpolation integral in NH (6). At either inserted or original cubic with two remaining random inputs the two substitutions agree until a derivative uses one. This permits (4) for the actual end cubic.

For clarity let n be the total grade, N the number of vertices and \(v_1\) the number of grade-one vertices. The true terminal bound of NN §1, apart from logarithms, is
\[
 \lambda^n R^{-2(N-1)+v_1}
       =\lambda^n R^{2-n+\sum_{j_i\ge2}(j_i-2)} .                  \tag{11}
\]
Each tree edge uses the first norm \(O_L(R^{-2})\) of G. In a terminal covariance there are two fewer factors of \(R^{-1}\) from these edges, paid by the two A factors in (3). A cubic with two nonrandom legs can place a first difference on one of them by shifting its finite stencil and subtracting its zero-frequency value. This gains R on low inputs, or on G or A, including a difference at each end of G. A cubic with two remaining random legs at an end uses (4) including a possible difference from the adjoining vertex. An isolated marked cubic in a terminal covariance loses a field to the variance derivative. These estimates are summed as in NH §4, with two counting norms between the marks, or between a mark and a differentiated output, and an absolute first norm for a projected coordinate. If the derivative hits \(\mathcal U_*\), apply its operator bound on the arriving vector, followed by A. Otherwise use the maximum estimate. No absolute-row estimate of that derivative is needed.

Count \(\mathcal U_*\) as grade four with the extra factor R of (8). Its contribution costs \(O_L(\lambda^n R^{5-n})\) by (11). It first enters at \(n=5\) for the coordinate and general Hessian, at \(n=6\) for the two-soft Hessian. In the last case the grade-one Hessian has no high variable since the sum of the two soft frequencies lies below R, and the covariance starts at grade two. All ordinary terminals cost \(O_L(\lambda^{12}R^{-10})\) by (11) and \(\lambda\ll R\). Summing the bounded number of terms gives the total true terminal charges
\[
 \begin{array}{ll}
    C_*,\ H_*\text{ general}&O_L(\lambda^5+\lambda^{12}R^{-10}),\\
    H_*\text{ two soft}&O_L(\lambda^6/R+\lambda^{12}R^{-10}).
 \end{array}                                                       \tag{12}
\]
In both cases the last cost fits \(O_L(\lambda^6/R)\) since \(\lambda^6\ll R^9\). This is the point at which the grade-four recursive score and its extra factor R are used.

### 5. Gaussian terms

For any retained Gaussian term of grade \(4\le n\le11\), write l for the number of original marks and p for the number of extracted x leaves. Its cost before multiplying the leaves' maximum norms is bounded by
\[
 \begin{cases}
  O_L(\lambda^n R^{4-n}) &\text{if its paired graph has no bridge},\\
  O_L(\lambda^n R^{2-n}) &\text{in general}.
 \end{cases}                                                       \tag{13}
\]
This uses only tensors with the bounded rooted sums of §4. Here are details of the application of NN. Interpolated Gaussian leaves have joint covariance a scalar of modulus at most one times G, conditioning on all interpolation parameters. After Wick pairing the graph is connected by the original tree. Every edge, including every added Gaussian pair, carries frequency in H. A bridge carries the sum of external momenta on one side. Thus it cannot separate a part having zero or a single external leg. When \(l+p\le3\) only the first line occurs.

For a dyadic assignment of scales \(s_e\gtrsim R\) to its G edges choose a spanning tree by taking larger edges first. A shell with j differences, \(0\le j\le2\), has first norm \(O_L(s_e^{j-2})\) and maximum norm \(O(s_e^{2+j})\). Use the first norm on the tree and maximum norm on its complement. Each grade-one cubic contributes a gain bounded by its largest incident scale, allowing R for low external legs, by the shifted-stencil difference argument. A low smooth restriction equal to one on an input costs bounded first norm and its difference costs \(O(R)\). Leave any determinant vertex intact. It is a translation-invariant tensor with the rooted bound, so the external momentum test still applies and summing at a cut edge uses that rooted bound.

At a threshold let \(m'\) be the number of edges below it, C the number of components keeping the large edges, and u the number of grade-one vertices with no large incidence. The cumulative inverse power is \(4(C-1)-2m'-u\) since \(C-1\) of the small edges are tree edges. If \(C=1\) this is nonpositive. Otherwise \(n\ge2C-u\). Indeed a grade-one singleton with a large self-loop could have only one connecting edge and no external leg, which vanishes. Connectedness gives \(m'\ge C-1\), strengthened to \(m'\ge C\) without bridges. This proves (13) by summing over dyadic thresholds and their polylogarithmically many assignments. These bounds apply to absolute sums over the extracted leaf positions after localization, using the two-sided tree sums on the path of the marks. Thus a bound on the expectation of a product of specified x entries may be used in place of the product of maxima. To do this with differences on external leaves, first put the differences on the smooth low convolution kernels, whose first norms already include the gain R. A frequency restriction used to exclude a bridge is imposed before taking absolute values.

The parity is \(p\equiv n-l\bmod 2\) by slot counting with angular factors frozen. A contribution with no x is zero at a projected coordinate, and at mixed S and M marks by translation. The following table bounds all retained Gaussian terms, omitting \(\lambda^n\) and logarithms, at fixed x.
\[
\begin{array}{c|cccccccc}
 n&4&5&6&7&8&9&10&11\\ \hline
 C_*&R&R&R^{-1}&R^{-1}&R^{-3}&R^{-3}&R^{-5}&R^{-5}\\
 H_*&1&1&R^{-2}&R^{-2}&R^{-4}&R^{-4}&R^{-6}&R^{-6}
\end{array}                                                        \tag{14}
\]
For example the two-mark charge at even n uses the first line of (13) for \(p=0\) and the second from \(p=2\) up. At odd n use the first line for \(p=1\) and the second from \(p=3\) up. This accounts for the possible small-edge subgraphs at grade eight, without a signed bound on an internal subgraph of a grade-eight graph.

For fixed x, (10), (12) and (14) give the two general Hessian comparisons of the result. In particular \(\lambda^6/R^2\ll\lambda^4R\) since \(\lambda^2\ll R^3\). The formal coefficients through grade four are complete in \(H_*\). For the mixed estimate use NA (10)–(13). The fourth-order x-free coefficient vanishes between S and M by translation. The remaining fourth-order contributions relative to \(\mathcal P\) cost \(O_L(\lambda^2 dR+\lambda^4 R^2)\) by NA (11) and \(\|x\|_\infty\lesssim_L R\). Higher angular terms of the exact \(Q_a\) are diagonal in frequency. Hence
\[
 \|P_M(\Psi''-\mathcal P)P_S\|
      \lesssim_L\lambda^4R+\lambda^2dR+\lambda^4 R^2
                         \ll\lambda dR .                            \tag{15}
\]
The strict margin of the first ratio is \(1-\sigma\). Using a general \(O_L(\lambda^4)\) remainder in (15) would lose this conclusion for some powers here. For the joint estimate the latter remainder suffices since \(\lambda^4\ll\lambda^2 R^2\). Thus NK (5) holds on the whole space below R, giving \(\Psi''|_M\asymp D|_M\) and NK (6).


### 6. The coordinate score and middle mean

Temporarily assume \(\|\mu\|_\infty\le\epsilon\theta\), where \(\mu=Em\). Use NA (15)–(20) on the middle conditional as in NH §6. Indeed after the leading cubic the cost \(O_L(\lambda^2R^2)\) fits \(O_L(e)\) with \(e=dR\). The ratios from NH (10), with \(\eta=e/r\), have exponents
\[
             c-\sigma,\quad \zeta+\sigma-2c,\quad
                           \zeta-\sigma,\quad\zeta-c ,
\]
all positive by (1). The inverse diagonal on M is \(O(R^2)\), and the same centered bounds, integrable cutoffs and Fourier estimates apply. In particular \(E x_i=O(\theta)\) and
\[
          \sup_{i,j,k}|E x_i x_j x_k|\lesssim_L\theta R^2
\]
by expanding around \(z+\mu\) and using NA (20) for centered third moments, \(O_L(\eta R^2)\).

The grade-four Gaussian coordinate terms in (14) need an improvement. The linear part costs \(O_L(\lambda^4\theta)\) after E by the first line of (13). The cubic part costs the same by the second line applied to the preceding triple moment, with the absolute rooted sums described after (13). Five or more x leaves cost \(O_L(\lambda^4R^3)\). All later Gaussian terms and the first row of (12) fit \(O_L(\lambda^5)\) since \(\lambda\ll R\) and \(\lambda^7\ll R^{10}\).

For the direct coordinate remainder replace the fixed-x estimate by the following joint estimate. Use the same temporary bound on \(\mu\). For both the H and M bands their dyadic components \(w_q\) down to r obey
\(\|w_q\|_\infty\lesssim_L q+\theta\) in joint moments. On M this uses the centered bound in the D metric and the projection of \(\mu\). On H use (4). Repeat the **row** bound of (6) with \(Q={\bf1}_{\rho\le4r}\). For \(q>16r\) the restricted first kernel costs \(O(1/q)\), the diagonal \(O_L(\lambda(q+\theta))\) and the final row \(O(r)\). For smaller q and the z part use diagonal size \(O_L(d+\lambda r)\). This gives \(\|e_j^*K\Delta Q\|\lesssim_L d+\lambda^2\), including the nonlinear and angular terms. For \((I-Q)\Delta\), R369 (7) gives \(O_L(\lambda+d/r)\) on the dyadic terms, and output beyond \(4r\) forces input beyond \(2r\) for the z multiplier. The nonconstant angular coefficients again cost \(O_L(\lambda d)\) before the \(1/d\) bound. Hence
\[
 \sup_j\|e_j^*K\Delta^2\|\lesssim_L\lambda^2+\lambda d/r.
\]
Pair with \(\|\Delta^2 P e_i\|\lesssim_L\lambda^2\) as in (7). The direct scaled coordinate error through grade four is \(O_L(\lambda^5+\lambda^4 d/r)\) in joint moments. This estimate is applied **after** taking both expectations. It was not used in (8).

It follows that
\[
 \|E(\Psi'-C_{\le3})\|_\infty
       \lesssim_L\lambda^4\theta+\lambda^4R^3+\lambda^5+\lambda^4 d/r
                  \ll\theta r^2 .                                  \tag{16}
\]
The four exponents after division are \(2-2c,\ 1+3\zeta-\sigma-2c,\ 2-\sigma-2c,\ 2-3c\), respectively. When using NA (14) add the discarded terms \(O_L(\lambda dR^2+\lambda^3R^3+d^2R)\). In particular \(\lambda^3 R^3\) comes from \(\lambda^3(\mathcal L_3[x^2]/2+\mathcal T_5[x^4]/24)\) by the two rooted bounds \(O_L(R)\) and \(O_L(R^{-1})\). The additional exponents are \(2\zeta-2c,\ 3\zeta-\sigma-2c,\ 1+\sigma+\zeta-2c\), positive. In NA (21) the other ratios are bounded by the first two terms of NH (11), with exponents \(\zeta+\sigma-2c,\ 2\zeta-2c\). Thus \(\|\mu\|_\infty\ll\theta\) by continuity from z zero, where translation gives zero mean. This closes the temporary hypothesis. In particular (15) divided by \(\lambda\) now has the required precision for NA (25).

### 7. Two soft marks

The following estimates concern \(E H_*\) at soft unit marks h,k. They use Gaussian scalar terms from the high recursion, averaged in the **actual** middle law. No middle Gaussian substitution is made.

At grade five the terms with one x cost \(O_L(\lambda^5\theta/R)\) by the first line of (13) applied after averaging. Three x's give the same cost by the second line of (13) and the triple moment of §6. Five or more x's cost \(O_L(\lambda^5 R^2)\). Thus all these terms fit \(O_L(\lambda^5R+\lambda^6/R)\). The triple moment can also be avoided for a narrower choice of exponents by the edge restriction below, but it is already available here.

At grade six, four or more x's cost \(O_L(\lambda^6)\). For two x's without a bridge the same bound holds by the first line of (13). If a bridge occurs, both sides have exactly two external legs, and h,k cannot be together since \(2r<R\). Each side contains one x and one soft mark. Thus each x must have \(\rho_\infty\ge R-r\), by the triangle inequality for chord lengths in each direction. This is true term by term before the rooted estimate, including with angular constants. Replace both x's by the projection onto \(R-2r\le\rho_\infty<R\). The shell has at most \(C W R^3(r+d)\) modes, by counting the coordinate within \(2r\) of either boundary and bounding the other three intervals. Its centered inverse diagonal is at most \(C Rr\) since \(d\ll r\). The mean projection costs \(O_L(\theta)\) by the sharp rectangular first norms. Consequently in every fixed moment the projected maximum costs
\[
                   O_L(\sqrt{Rr}+\theta)=O_L(\sqrt{Rr}) .
\]
Indeed \(2+2\sigma-\zeta-1-c>0\) by \(2c<\zeta+\sigma,\ \zeta<2/3\). The second line of (13) now gives \(O_L(\lambda^6 r/R^3)\). This fits \(O_L(\lambda^6/R)\) when \(2\zeta\le1+c\), a harmless additional restriction if that simpler expression is desired. In all of (1) the ratio to \(d^2\) has positive exponent \(3+c-3\zeta-2\sigma\).

For no x, first remove the angular terms at grade six. With two external marks no graph has a bridge. A vertex of grade at least three improves \(n\ge2C-u\) by one whenever \(C\ge2\), since its component has grade at least three. The gain also holds if the marked angular term comes from a grade-two vertex with one angle and two other slots. This is the cubic \(S_3[a/\lambda^2,\cdot,\cdot]\), which gains its largest incident scale by the same difference proof, with the angle constant. If this vertex is alone in its large component, it has no large self-loop since there must be an edge to another component. It therefore gains an extra threshold factor. If its component contains other vertices, their total grade is at least three. Other lower-grade angular terms are spatially constant one-slot terms or have no usable slot. Thus at every threshold the cumulative inverse power of these angular terms is at most one, including \(C=1\). Their total cost is \(O_L(\lambda^6/R)\). Denote the remaining grade-six coefficient of \(H_*\) with no x and no angle by \(\mathfrak M_{6,*}\), excluding its power of \(\lambda\).

At grades seven through eleven, (14) gives a sum of costs bounded by \(O_L(\lambda^6/R)\) since \(\lambda/R\ll1\) and \(\lambda^2/R^3\ll1\). In particular the grade-eight charge is \(\lambda^8/R^4\). The same \(O_L(\lambda^6/R)\) covers the true terminal terms in (12). Altogether
\[
 E(H_*-H_{\le4})[h,k]=
        \lambda^6\mathfrak M_{6,*}[h,k]+
               O_L(\lambda^5R+\lambda^6/R+\lambda^6 r/R^3).        \tag{17}
\]
The first two errors relative to \(d^2\) have exponents \(1+\zeta-2\sigma,\ 2-\zeta-2\sigma>0\). For the example family below (1), taking also \(5\tau<1-\sigma\) suffices to ensure \(2\zeta<1+c\) without any further restriction on \(\sigma\).


### 8. Which formal mass is needed

At **zero angle only**, form the formal coefficient \(\mathfrak M_6^{[4]}\) by replacing \(j_0(v)\) by its Taylor polynomial through degree four in v, retaining the entire Wilson action. Take the coefficient of \(\lambda^6\) in the Hessian of the scaled high negative log integral at \(x=0\). Use the ordinary fixed-box Gaussian expansion as in NA §3, or equivalently expand (1) of NN at the formal density and iterate its (3) on polynomials. These definitions agree coefficient by coefficient since Gaussian integration by parts holds on every coefficient. Only finitely many coefficients at each fixed box enter the definition. No true probability law in §§1–7 has been changed to this truncated determinant.

At zero angle the direct Hessian mean in \(H_*\) contains the full grade-six polynomial for this definition. The recursive score through grade four suffices for this coefficient. Indeed a missing insertion of grade at least five needs an initial nonconstant grade of at least two, by the two-soft exclusion or the two covariance inputs. The only missing terms are the two Gaussian covariances between first and fifth grades of the original score. Put
\[
 f_{1,h}=S_3[h,y,y]/2,\qquad
 f_{5,h}=S_0^{(7)}(0)[h,y^6]/6! .
\]
Here the fifth grade contains the action alone. Then
\[
 \begin{split}
 \mathfrak M_6^{[4]}[h,k]-\mathfrak M_{6,*}[h,k]
       &=-{\rm Cov}_\gamma(f_{1,h},f_{5,k})
         -{\rm Cov}_\gamma(f_{5,h},f_{1,k})=O_L(1).                \tag{18}
 \end{split}
\]
In fact use \(G\nabla\mathcal R f_{1,h}=G S_3[h]y/2\) with Gaussian input, bounded in second moment of counting norm by §3. Pair with \(\nabla f_{5,k}\), bounded in the same norm by locality and the finite Gaussian moments. Thus a separate identification of these terms is harmless, even though the direct truncation was at grade four for both covariance inputs.

Thus we can express (2) with both remaining errors visible, obtaining
\[
 \boxed{\quad E(\Psi''-H_{\le4})[h,k]
       =\lambda^6\mathfrak M_6^{[4]}[h,k]+ E D_J(x)[h,k]
                  +O_L(\lambda^5R+\lambda^6/R+\lambda^6 r/R^3).\quad} \tag{19}
\]
Here the actual determinant price is the **direct term only**, as defined in (10), under the true high and middle conditionals at the allowed angle. One can instead subtract the ordinary quadratic Taylor polynomial of \(j''\) in \((v,a)\) in that definition. The additional monomials involve \(a v\) or \(a^2\). Average the linear v term first. In fact \(E E_H v=\lambda E(x+E_H y)\) has maximum norm \(O_L(\lambda R)\) by (4). Thus the averaged extra terms cost only \(O_L(\lambda^3dR+\lambda^2d^2)\) by the rooted sums through order four, which fits (19).

On these slots the comparison from NA §5 and NL (1) is
\[
  |(H_{\le4}-\mathcal P)[h,k]|\lesssim_L
       \lambda^2dR+\lambda^4(R^2+r+d)+d^3=o(d^2).
\]
This uses the sign of the fourth-order coefficient, the full angular columns and \(r\ll R\). The ratios have exponents \(\zeta-\sigma,\ 2\zeta-2\sigma,\ 1+c-2\sigma,\ 2-\sigma,\ 2+\sigma\), all positive. It proves (2) with \(\mathfrak M_6=\mathfrak M_6^{[4]}\) and \(\mathcal D=E D_J\).

For comparison, if using the **full** \(j_0\) coefficient \(\mathfrak M_6^{\rm full}\) instead, the right side of (19) must use
\[
       E D_J-\lambda^6(\mathfrak M_6^{\rm full}
                                      -\mathfrak M_6^{[4]})
\]
as its residual. In that convention the difference contains the direct \(j_0^{(6)}\) expectation, the \(j_0^{(5)}\) Hessian insertion with the first-order density change, and the two \(j_0^{(5)}\) covariance terms at the Gaussian. There is no need to bound these separately when using (19) with the quartic convention. In particular one cannot omit the direct determinant expectation from (19) merely because the recursive score was truncated.

**Remaining estimates.** A sufficient pair of additional bounds is
\[
       \|\mathfrak M_6^{[4]}\|_{S,S}\lesssim_L R^{-1},\qquad
           \|E D_J\|_{S,S}=o(d^2),
\]
where the norm is the operator norm on soft slots. NQ (1) at 606ec6cc5 supplies the first with a stronger logarithmic estimate. The stated weaker bound costs \(\lambda^6/R\), and the latter still needs a sharper argument than the uniform bound of (10). A price \(O_L(\lambda^5R+\lambda^6/R+\lambda^5 d/r)\) fits (1) since the additional relative exponent is \(2-\sigma-c>0\). Under these two bounds (19) supplies the high soft input to NA (27). It leaves the combination with the middle variance and the original-law placement to the subsequent argument.

**GAP.** There is no direct claim on the physical transfer count or the continuum limit from this local computation alone.
