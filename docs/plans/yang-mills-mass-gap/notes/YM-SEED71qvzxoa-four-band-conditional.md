# YM-SEED71qvzxoa. A fourth band in the ordinary Wilson chart

## Conditional result and scope

**Conjectured**, conditional on the paper **Source-claims** below. This note is abbreviated FB in the companion signed calculations.

Use the unselected periodic Wilson product chart and the conventions of SEED71qvzxna (NA), with suffixes below abbreviating SEED71qvzx. The paper inputs used here are those at pin 5c25e293a. We use the estimates and proofs at the steps specified below, including the deterministic source claims used by those notes. We do not assume their higher-band conclusions outside their stated parameter ranges.

Write \(L=\log t,\ \lambda=t^{-1/2},\ d=1/b,\ b\le N_i\le 2b,\ W=\prod_iN_i\). Put
\[
 d\asymp\lambda^{2+\sigma},\quad 1\le\sigma<c=1+u,\quad
 r=\lambda^{2+u},\quad q=\lambda^{1+\delta},\quad R=\lambda^\zeta,
 \qquad \theta=d/\lambda .
\]
Three choices will be used.
\[
\begin{array}{c|ccc}
        &\zeta&\delta&u\\ \hline
 {\rm A}&2/3&1/3&0<u<1/3\\
 {\rm B}&3/4&3/28&0<u<1/28\\
 {\rm C}&19/20&1/100&0<u\le1/400
\end{array}                                                        \tag{1}
\]
All exponents are fixed. In particular \(r\ll\theta\ll q\ll R,\ \lambda\ll R,\ \lambda R\ll q,\ \lambda q\ll r\), with strict powers in \(\ll\). Logarithmic powers are permitted in \(O_L\) and \(\lesssim_L\).

On the ordinary mean-zero co-closed slice, split by \(\rho_\infty\) as in NA into S below r, N from r up to q, M from q up to R and H from R up. Include lower endpoints and exclude upper endpoints. Use the full product chart \(e^{v_e}e^{a_i}\) at a fixed tuple \(a\) with \(\max_iN_i|a_i|\le .55\pi,\ b\,{\rm dist}(a,\mathcal C)\le\kappa\), all twelve angle columns, and the exact open product
\[
 \begin{split}
 &v=\lambda(z+n+m+y),\qquad (z,n,m,y)\in S\times N\times M\times H,\\
 &\|z\|_\infty<\epsilon\theta,\quad
   \|n\|_\infty<qL^{12},\quad
   \|m\|_\infty<RL^{12},\quad \|\lambda y\|_\infty<c_*R .
 \end{split}
\]
Use small fixed chart constants. Put \(x=z+n,\ X=x+m\) and \(D=-\Delta_{\rm lat}\). The scaled action V includes the **negative** full log Jacobian. Write
\[
 \Psi(X)=-\log\int_H e^{-V(X+y)}dy,\quad
 \Omega(x)=-\log\int_M e^{-\Psi(x+m)}dm,\quad
 \Phi(z)=-\log\int_N e^{-\Omega(z+n)}dn .
\]
All integrals and conditional laws use these domains, with Lebesgue measure in each subspace. Write \(P_B\) for the transverse projector, \(G_B=P_BD^{-1}, A_B=G_B^{1/2}\) with zero extension, and \(Q_a=S_a''(0)\asymp D\) on the slice by R351. Write \(S_j=S_0^{(j)}(0)\).

**Evidence.** The derivation below uses the fixed-order estimates as recorded in the isolated history. The following command lists the cited notes.

~~~sh
git ls-tree -r --name-only 5c25e293a docs/plans/yang-mills-mass-gap/notes | grep YM-SEED71qvzx
~~~

**Result.** At all three choices in (1), the chart inverse and the high and M conditional comparisons survive. In particular \(V''|_H\succeq D/2,\ \Psi''|_M\asymp D|_M\). At every allowed x the M conditional mean satisfies \(\|\mu\|_\infty=\|E_M m\|_\infty\lesssim_L\lambda q\). On the whole remaining space \(S+N\),
\[
 \boxed{\quad\|\Omega''(x)-Q_a-\lambda S_3[x]\|
                                        \lesssim_L\lambda^2q^2.\quad}       \tag{2}
\]
Consequently \(\Omega''|_N\asymp D|_N\), and all three higher levels have the lower and mixed estimates of NK (6) with thresholds \(R,q,r\), respectively. This includes the joint comparison across S and N. It relies on a signed one-loop restoration under the true M law.

At B and C there is also a uniform estimate at **each fixed allowed z**. For dyadic shells s in N starting at r and clipped at q, there exists \(\nu>0\) depending only on the exponents such that
\[
 \|\Pi_s E_N n\|_\infty\le\lambda^\nu q r/s,\qquad
 \sup_{i,j}|{\rm Cov}_N(n_i,n_j)-(G_N)_{ij}|\lesssim_L\lambda q^2 .       \tag{3}
\]
Here \(E_N\) uses the actual \(e^{-\Omega(z+n)}\) conditional law. Thus all three higher conditional cutoffs have superpolynomial tails at half size. We do not assert the N mean at A, the last estimate \(\Phi''\asymp D|_S\), tails on S, coverage of the original law, or a thermal count or continuum gap.

### 1. Input checks above M

The injectivity and complement parameter in NK §3 and R369, R375 is now at most
\[
 \epsilon+L^{12}(\lambda q/r+\lambda R/q)+c_* .
\]
Apply the co-closed high pairing separately to N, M and H, and the ordinary low estimate to S. The bound also holds along chart segments. This gives the same bounded complement inverse and the angular velocity and Jacobian derivative bounds NK (4). In particular the angular power \(b\) in the latter is still present. It does not require \(b\lambda\|n\|_\infty\ll1\). The proof of NK (6) for V is unchanged.

On H use NS §1. The hypotheses used there are \(\|X\|_\infty\lesssim_L R,\ d\lesssim\lambda^2,\ \lambda\ll R\), high convexity and the deterministic chart estimates above. In particular at every X the high mean and indexed \(G_H(\nabla_y V-Dy)\) have size \(O_L(\lambda)\) in the sense of NS (5). The high cutoff costs \(O(t^{-\infty})\) for all polynomially many tests of fixed degree. The fixed-X determinant bounds NP (6)–(8) split at \(4R\), so use only the maximum bound on X below R and the high dyadic bounds from NS (5). All calculations are prior to selection.

The fixed-X Gaussian recurrence through grade fifteen at A and B, or grade 63 at C gives
\[
 \begin{split}
 \Psi''&=H_{\le4}+O_L(\lambda^4R+\lambda^5+\lambda^6/R^2),\\
 \Psi'&=C_{\le4}+O_L(\lambda^4 R+\lambda^5+\lambda^6/R).
 \end{split}                                                         \tag{4}
\]
The norms are operator and projected coordinate maximum, respectively. H and C on the right denote the complete Gaussian expressions in NA (10) differentiated and retained through degree four, freezing \(a/\lambda^2\). NS §2 gives terminal costs \(O_L(\lambda^5+\lambda^{J}R^{2-J})\) for general tests, with \(J=16\) at A and B and \(J=64\) at C. The latter power has exponent at least \(11/2\) at A and B and \(5.1\) at C. For C extend the fixed iteration by NP (11), retaining the same grade-four score inputs and stopping upon the first nonpolynomial insertion. Each additional ordinary grade costs at most \(O_L(\lambda/R)\) and all orders are fixed independently of the periods. The NP (13) bound used in NS (8) works for every such fixed graph size. The direct determinant terms cost \(O_L(\lambda^4 R)\) at fixed X. NS (8) gives the displayed later Gaussian costs, decreasing in steps of two by \(\lambda^2/R^2\). Alternatively NV (1) gives the improved Gaussian costs. The fixed-X Hessian remainder after the displayed terms of NA (13) is \(O_L(\lambda^4)\). Indeed the one-loop and bare terms obey NA (11), with \(d\lesssim\lambda^2\), the grade-four mass is bounded by NL (1), and \(\lambda^6/R^2\ll\lambda^4\). Use the exact \(Q_a\) throughout. Discarded higher angle terms from that replacement are \(O_L(d^3)\) on the Hessian and \(O_L(d^3R)\) on the coordinate.

On the whole space below R the proof of NK (5) thus gives, for unit h and \(d_h=\|D^{1/2}h\|_2\),
\[
 |(\Psi''-Q_a)[h,h]|\lesssim_L\lambda R d_h+\lambda^2R^2
                                      =o(d_h^2+q^2).
\]
In particular the M and mixed comparisons for \(\Psi\) hold before any bound on \(\mu\).

### 2. The M law and an improved coordinate price

At fixed x temporarily suppose \(\|\mu\|_\infty\le q\). Set \(w=x+\mu,\ U=m-\mu=A_M\chi,\ A=A_M,\ G=G_M\). Thus \(\|w\|_\infty\lesssim_L q\). Conditional linear tails in metric D give \(\|U_i\|_{L^p}\lesssim_p R\) and \(\|\|U\|_\infty\|_{L^p}\lesssim_p R\sqrt L\), since \(G_{ii}\lesssim R^2\). Ordinary integration by parts against polynomially bounded derivatives has superpolynomially small boundary error by the product cutoff argument of NA §1.

Use NA (15)–(20) with its lower threshold replaced by q and
\[
                e=\lambda qR,\qquad \eta=e/q=\lambda R.
\]
Here \(\lambda^2R^2=\eta^2\ll e\ll q^2\). The bound \(\lambda R\ll\eta\) printed in NA (16) is replaced by equality. Its use for (18) and (22) is only to bound the leading differentiated cubic by \(O_L(\eta)\), and the needed strict inequalities are \(\eta\ll q\) and \(\eta^2\ll e\). Put \(U_1=\nabla_\chi\Psi-\chi\) and
\[
    \nabla_\chi U_1=\lambda A S_3[U] A + A D_1 A,\qquad
    D_1=\lambda S_3[w]+O_L(dR+\lambda^2 R^2).
\]
The projected cubic has norm \(O_L(R)\) times the field maximum, so \(\|D_1\|\lesssim_L e\). For \(B=A e_i\) or \(B=F=A S_3[h] A\) at any unit h below q, NA (17) gives \(\|B\|_{\rm HS}\lesssim_L R,\ \|AB\|_{\rm HS}\lesssim_L1\). Using \({\rm Cov}(U)\preceq C G\), the centered cubic in the Hessian times B costs \(O_L(\lambda R)\) in Hilbert–Schmidt second moment, and the other term costs \(O_L(e/q)\). Poincaré gives \(E_M\|B^*U_1\|^2\lesssim_L\eta^2\) with negligible bias. Two integrations by parts give
\[
 E_M\chi\chi^*-I=-E_M\nabla U_1+E_M U_1U_1^*
\]
up to the same boundary convention. Hence, **entrywise**, retaining the linear response,
\[
 E_M UU^*=G-\lambda G S_3[w]G+O_L(dR+\lambda^2 R^2),\qquad
 |E_M U_iU_jU_k|\lesssim_L\eta R^2.                                  \tag{5}
\]
The last claim uses NA (20), obtained by integrating one \(A e_i\) leg and using the stated bound on \(B^*U_1\) against the other two linear forms. The weaker pair error from G is \(O_L(e)\).

The second row of (4) improves **after the M average** to
\[
             \|E_M(\Psi'-C_{\le4})\|_\infty
                               \lesssim_L\lambda^5 R+\lambda^6/R .    \tag{6}
\]
Here are the details needed when x contains the extra band. Under the temporary hypothesis the joint H and M fields have dyadic amplitudes
\[
      \|v_s\|_\infty\lesssim_L\lambda s+d',\qquad d'=\lambda q,
                 \qquad \|v\|_\infty\lesssim_L\lambda
\]
in every fixed moment. Above q use the appropriate conditional variance, the bounds on \(\mu,E_H y\), and the polylogarithmic sharp projection costs. Below q use the deterministic cutoff on x. The actual smallest frequency is of order d, which can be smaller than \(d'\). In all choices \(d'\ll\lambda^2,\ d'^3/d\lesssim\lambda^3,\ d'^4/d\lesssim\lambda^5\).

Use the proof of NS §3 with the split at \(4q\) in place of \(4\theta\). The lower field has amplitude \(O_L(d')\), and the angular multiplier uses its true size \(O(d)\). Thus the two projected bounds there are \(O_L(d'+\lambda^2)\), with \(O_L(\lambda)\) above the split. The double powers on a coordinate column, on a unit first mark, and on a row \(e_i^*K\) all cost \(O_L(\lambda^2)\). This proves NS (11). Its terminal comparison in §4 for the coordinate charges \(\lambda^6/R+\lambda^J R^{2-J}\) after M averaging. The second summand fits the first with the respective J. The later Gaussian terms obey (4) without the direct \(\lambda^4R\) cost. This leaves the direct projected coordinate.

In NT §2 retain the sharp operator bound
\[
 \|\Pi_s\Delta\|+\|\Delta\Pi_s\|\lesssim_L
        \min(1,\lambda+d'/s)
\]
for the complement \(I+\Delta\) in MJ (3). This follows from NR §1 using the dyadic amplitudes just proved and the uniform complement bound. The NT column argument gives
\(\|\Pi_s\Delta P e_i\|_2\lesssim_L\lambda s^2+d's\),
where P projects onto gradients and constants. In that proof the nonconstant angular term still has size \(O_L(d\lambda)\) before the full inverse of norm \(O(1/d)\). The physical-space split at distance \(1/s\) there gives
\(\|\Pi_s\Delta^2 P e_i\|_2\lesssim_L\lambda^2s+\lambda d'\).
Applying the displayed capped bound for a third power costs \(O_L(\lambda^3)\), including \(s<d'\) since \(\lambda d'\lesssim\lambda^3\). Thus the exact five-delta remainder in NT §3 costs \(O_L(\lambda^5)\) before the outside factor \(\lambda\). The five-line cost for four fields with a changed mark or at least one angular factor is controlled by
\[
 \lambda(\lambda s+d')^4/s+d(\lambda s+d')^3/s\lesssim\lambda^5
                    \qquad(s\gtrsim d).
\]
For an unchanged mark with a low input in the pure quartic, use \((\lambda s+d')^4/s\lesssim\lambda^4R\) when \(s\lesssim R\), and one amplitude \(O_L(\lambda R)\) when \(s\gtrsim R\). In the all-high term NT (7) subtracts the spatially constant Gaussian output before applying the nonzero projection. The difference uses NS (5) and costs \(O_L(\lambda^5)\) before the outside factor, as in NT §4. This proves the required \(O_L(\lambda^5 R)\) direct bound. In particular no deterministic \(O(d)\) bound was used on n.

### 3. The score restoration and the M mean

Write \(T=-(W\beta_H)''(0)\) on the nonzero modes below R, in the convention of NL (1). We have
\[
        \|T\|_{\infty\to\infty}\lesssim_L1,\qquad
        \|\widehat T(k)\|\lesssim_L d+R^2+\rho_k .                    \tag{7}
\]
The first follows from NP (13) for the grade-four coefficient with one mark and one x at zero angle. There is no bridge and the rooted bound costs \(R^0\). Equivalently use NV (4) at \(j=2,m=2\) and the absence of ordinary tree corrections on two low legs. The second assertion uses the sign in NL. The first does not follow from the second by a dimension-free multiplier principle.

In NA notation for the high stationary tensors let
\[
 B_R[h,k]=\mathcal L_2[h,k]+\tfrac12{\rm Tr}\,G\mathcal T_4[h,k]
                  -\tfrac12{\rm Tr}\,G S_3[h]G S_3[k] .
\]
This translation-invariant operator on all modes below R has maximum norm \(O_L(R^2)\). Indeed NA (11) controls the first two terms, using \(\sup|G_{ij}|\lesssim R^2\). Each cubic in the last has rooted cost \(O_L(R)\) after smooth restriction of all incident low legs. The two G lines use the logarithmic squared second norm of a row, by Cauchy over the second vertex position at each pair of relative shifts.

Combining (5) and (6) in the NA (10) coordinate expansion gives
\[
 E_M\Psi'=Q_aw+\tfrac{\lambda}{2}S_3[w,w]
            +\lambda^2 B_R w+\lambda^4 T w+O_L(\mathcal E),          \tag{8}
\]
with nonzero projection understood and
\[
 \mathcal E=
 \lambda^2q^3+\lambda^3R^3+\lambda^5R+\lambda^6/R
                 +\lambda dR^2+\lambda^2dR^2+\lambda^4R^3 .
\]
The Gaussian \(S_3:G\) is projected away. The linear response in (5) supplies the last trace of \(B_R\), and the pair remainder costs \(O_L(\lambda R(dR+\lambda^2R^2))\). In the \(\mathcal T_4\) term the Gaussian contraction supplies the second trace. The remaining cost is \(O_L(\lambda^2(q^3+qe+\eta R^2))\), which fits because \(q\le R\). Use NA (11) before taking absolute sums, inserting the smooth projections on every actual input. The bare quintic and one-loop cubic in the potential cost \(O_L(\lambda^3R^3)\) on the coordinate, the sextic and one-loop quartic \(O_L(\lambda^4R^3)\). Besides \(Q_a\) the angular changes through grade four cost \(O_L(\lambda dR^2+\lambda^2dR^2)\), by the same bounds on the mixed tensors. The remaining two-loop term is exactly the linear term in (7), since the stationary square and high displacement do not affect its Hessian at zero by NA §3.

Project (8) onto M. Its left side is negligible by integration by parts. All linear terms in x vanish by translation. In \(S_3[x,x]\) use the support below q on both inputs and below \(2q\) on the output, giving maximum \(O_L(q^3)\). In terms with \(\mu\) use the full R gain instead. With \(\|\mu\|_\infty\le q\), \(Q_a-D\) of rooted cost \(O_L(dR+d^2)\) on these supports and \(\|G\|_{\infty\to\infty}\lesssim_L q^{-2}\),
\[
 \|\mu\|_\infty\lesssim_L q^{-2}\big[
 \lambda q^3+\mathcal E+
 (dR+\lambda R q+\lambda^2R^2+\lambda^4)\|\mu\|_\infty\big].
\]
The parenthesis is \(o(q^2)\) by a power. At A the smallest exponent in \(\mathcal E\) is 5, at B it is \(21/4\), and at C it is \(5.03\). All are at least the exponent of \(\lambda q^3\). Thus \(\|\mu\|_\infty\lesssim_L\lambda q\), closing the temporary assumption by continuity from \(x=0\), where translation gives zero.

On the space below q the two legs of \(B_R\) cannot together reach H. The quartic stationary correction NA (12) has one zero pairing and the other two supply the mixed M and H trace. Consequently on those legs \(B_R\) is exactly the one-loop tensor with \(G_H+G_M\) throughout, and a single negative full Jacobian Hessian. By NA §4 it has rooted cost \(O_L(q^2)\) there. On projection of (8) to this space the \(\mu\)-linear terms vanish by translation. In \(S_3[x,\mu]\) only \(\mu\) below \(2q\) contributes, so the cubic gains q. In \(S_3[\mu,\mu]\) use R. Both errors, after their outside factor, are \(O_L(\lambda^2q^3+\lambda^3 Rq^2)=O_L(\lambda^2q^3)\). Hence
\[
          \Omega'(x)=(Q_a+\lambda^4 T)x+
                 \tfrac{\lambda}{2}P_{S+N} S_3[x,x]+O_L(\mathcal E) .\tag{9}
\]
This is a maximum-norm comparison at **each** n and z. Merely replacing the covariance in (5) by an absolute \(O_L(e)\) error loses the signed quadratic cancellation.

### 4. Joint ellipticity after two integrations

Use any unit h below q and \(F=A S_3[h]A\). NA (22)–(26) imply
\[
 \lambda^{-2}{\rm Var}_M(\Psi'[h])=
                   \tfrac12{\rm Tr}F^2+O_L(q^2).                    \tag{10}
\]
We specify the substitutions to make explicit the role of the signed covariance. Put \(J_h=\chi^*F\chi,\ Y=U_1\cdot F\chi,\ W_1=A F\chi\). The row norms of \(W_1\) as a linear form have squared sum \(O_L(1)\). In \(\nabla_\chi Y=FU_1+(\nabla_\chi U_1)F\chi\) the first and \(A D_1 W_1\) terms have second moment norm \(O_L(\eta)\). The centered part of \(\lambda A S_3[U] W_1\) costs \(O_L(\lambda R)\) by the derivative estimate NA (17). Its Gaussian mean vanishes by the disjoint supports of h and M. Subtracting it via NA (20) costs \(O_L(\lambda R\eta/q)\) using the rooted cubic and the row norms above. Thus \({\rm sd}_M(Y)\lesssim_L\eta\). Apply
\[
 {\rm Cov}(J_h,B)=E_M(F\chi\cdot\nabla_\chi B)-{\rm Cov}(Y,B)
\]
to \(B=Y\), then \(B=J_h\). The differentiated first test uses the pair contraction of (18) there with F, the \(D_1\) bound and the third moment estimate (20) there for \(S_3[U,W_1,W_1]\). These cost \(O_L(e+\lambda R\eta)\) including the coefficient of the cubic. This yields \({\rm Var}(J_h)=2{\rm Tr}F^2+O_L(e)\).

In \(\lambda^{-1}\Psi'[h]=J_h/2+p\cdot\chi+B\), the linear coefficient \(p=A S_3[h]w\) costs \(O_L(q)\) by moving the difference onto h or the M test. The residual satisfies
\[
     \nabla_\chi B=\tfrac{\lambda}{2}A\mathcal T_4[h,U,U,\cdot]+A B_1,
            \qquad\|B_1\|\lesssim_L e .
\]
Indeed the diagonal \(Q_a,\mathcal L_2\) vanish in this mixed block. The mixed quartic with a w costs \(O_L(\lambda q R)\), and the other errors cost \(O_L(dR+\lambda^2R^2+\lambda^3)\), within e even at A. The bounds in NA (25) use \(O_L(\lambda R)\) for the centered first vector by the shifted diagonal Hilbert–Schmidt estimate and \(O_L(\lambda e/q)\) for its mean by disjoint-frequency Gaussian subtraction. Thus \({\rm sd}(B)\lesssim_L\eta\). The differentiated test with this B costs \(O_L(\lambda R\eta+e)\) by NA (20) on one U against the other U and \(W_1\). The linear test contributes \(O_L(\eta q)\) to its covariance with \(J_h\), since \(E\chi=0\). These prove (10) without estimating a random test as a deterministic one.

In \(E_M\Psi''\), the \(\mu\) correction to the bare cubic is \(O_L(\lambda^2q^2)\) by moving the difference to an h slot. The quartic contraction has error \(O_L(\lambda^2(q^2+e))\). The mixed angular cubic costs \(O_L(\lambda d q)\) and the grade-three quintic and one-loop cubic cost \(O_L(\lambda^3 Rq)\) after (5), since \(\eta\ll q\). Keep the fourth grade. Besides \(Q_a\) it costs
\[
 O_L\big(\lambda^2dR+\lambda^4R^2+\lambda^4(d+R^2+q)\big)
\]
by NA (11) and NL (1). The fixed higher remainder in (4) fits \(O_L(\lambda^2q^2)\), since
\[
    4+\zeta,\quad 5,\quad 6-2\zeta\ \ge\ 4+2\delta .
\]
Thus the subtraction of (10) restores \(B_R\) with the signs in §3. Its restricted cost \(O_L(q^2)\) proves (2). In particular
\[
 |(\Omega''-Q_a)[h,h]|\lesssim_L\lambda q d_h+\lambda^2q^2
                           =o(d_h^2+r^2).
\]
The NK (6) lower and mixed estimates follow by polarization in the \(D+r^2 I\) metric. The bound is uniform on the product domain and therefore holds also along every segment in it. This calculation used the covariance of the actual law in M, including its upper cutoff. It did not replace that law by an unconstrained Gaussian.

### 5. Fixed-z covariance on N

Use B or C. Write \(\bar n=E_Nn,\ p=z+\bar n\). Temporarily assume
\[
          \|\Pi_s\bar n\|_\infty\le qr/s                              \tag{11}
\]
on each dyadic shell in N. Then \(\|p\|_\infty\lesssim_L q\). By (2) and N convexity, centered linear estimates in metric D have uniform constants. Since the restricted inverse diagonal is \(O(q^2)\), the cutoff errors in the following integrations by parts are negligible. The temporary bound is used only for this and the continuation, not in (2).

Write \(G'=G_N,\ A'=A_N,\ n-\bar n=A'\xi,\ U_2=\nabla_\xi\Omega-\xi\), and \(E_*=\Omega''-D\) compressed to N. For any coordinate i,
\[
            \|A' E_* G'e_i\|_2\lesssim_L\lambda q .                 \tag{12}
\]
Indeed \(\|G'e_i\|_2\lesssim_L1,\ \|A'\|\lesssim1/r\). The remainder in (2) costs \(O_L(\lambda^2 q^2/r)\) and the multiplier \(Q_a-D\) costs \(O_L(d)\) since its symbol on N is \(O(d\rho+d^2)\). For the cubic write \(S_3[x,G'e_i,A'\xi_0]\) with an arbitrary counting-unit test \(\xi_0\). Move one first difference to a test or column. A difference on \(A'\) gives a bounded operator. For one on \(G'\) use
\[
 \sum_j |(\partial G'e_i)_{j+v}|\,|(A'\xi_0)_{j+w}|\lesssim_L1
\]
uniformly over the fixed shifts v,w. Without rectangular restrictions the order minus one kernels are bounded by \(C(1+{\rm dist})^{-3}\) through the diameter by smooth dyadic summation as in MJ §2. Their absolute convolution is bounded by \(C(1+{\rm dist})^{-2}\) by splitting at half the separation and summing larger annuli. Its second norm is polylogarithmic. Cauchy against \(\xi_0\) and convolution with the two sharp restrictions of polylogarithmic first norms prove the displayed estimate. This proves (12) since \(\|x\|_\infty\lesssim_L q\).

Poincaré on \(e_i^*A'U_2\) with (12) gives second moment \(O_L((\lambda q)^2)\), since its mean is negligible. One integration by parts gives
\[
 {\rm Cov}_N(n_i,n_j)-G'_{ij}=-E_N[(e_i^*A'U_2)(n_j-\bar n_j)]
                                    +O(t^{-\infty}).
\]
Cauchy gives the second part of (3).

### 6. The small-momentum inverse and N continuation

At a dyadic N shell of scale s, restricted multipliers are extended by zero. The inverse \(Q_a^{-1}\) has maximum norm \(O_L(s^{-2})\) there. Indeed the symbol of \(Q_a\) on the ordinary transverse subspace is a bounded perturbation of \(\rho^2I\) by \(O(d\rho+d^2)\), with fixed-order derivatives satisfying the corresponding smooth shell bounds. One may invert after adjoining \(\rho^2 I\) on the orthogonal complement, using \(d\ll s\) and the scaled derivatives of the projector. Smooth localization at s followed by the rectangular cutoff gives the assertion. Equivalently use the Neumann series on the shell in maximum norm, since the restricted rooted \(Q_a-D\) price \(O_L(ds+d^2)\) from NA (11) times \(O_L(s^{-2})\) tends to zero by a power.

Let \(B_s=\lambda^4 Q_a^{-1}T\) restricted to that shell. By (7),
\[
   \|B_s\|_{\infty\to\infty}\lesssim_L\lambda^4/s^2
                    \le\lambda^{-2u}\,O_L(1),\qquad
   \|B_s\|_{2\to2}\lesssim_L\lambda^4(s+R^2)/s^2 .
\]
The second bound controls the **square** in maximum norm. Each translation kernel row has at most a fixed number of component types and second norm bounded by \(C(s/d)^2 W^{-1/2}\) times its multiplier supremum, by the shell count and Parseval. Hence
\[
 \|B_s^2\|_{\infty\to\infty}
   \lesssim_L(s/d)^2\lambda^8(s+R^2)^2/s^4
   \lesssim_L\lambda^8 d^{-2}(1+R^2/r)^2=o(1).                     \tag{13}
\]
For B and C the final expression gains at least the power \(4\zeta-2-4u>0\), using \(\sigma<1+u\). Since \((I+B_s)^{-1}=(I-B_s)(I-B_s^2)^{-1}\), the inverse of \(Q_a+\lambda^4T\) on the shell costs \(O_L(s^{-2}\lambda^{-2u})\) in maximum norm. Taking absolute values on the first iterate alone would fail at \(s\asymp r\).

Use (9) in the stationary equation \(P_NE_N\Omega'=0\) up to negligible errors. The translation-invariant two linear operators kill z in this projection. The Gaussian \(S_3:G'\) is spatially constant. The covariance error in (3) costs \(O_L(\lambda^2 q^3)\) with the outside factor, using the q gain in the rooted cubic. For the remaining \(S_3[p,p]\), (11) bounds the contribution of each pair of frequencies with larger scale l by \(O_L(l(qr/l)q)=O_L(rq^2)\). Treat z as a single piece at scale r and use the smooth cubic gain on the inputs and their sum. There are only logarithmically many shells. Therefore
\[
 \|\Pi_s\bar n\|_\infty
      \lesssim_L \frac{\lambda^{-2u}}{s^2}
                 \left(\lambda r q^2+\mathcal E\right).
\]
After division by \(qr/s\), the largest price occurs at \(s=r\). The exponents of the two ratios are at least
\[
 \begin{array}{c|cc}
     &\lambda r q^2 & \mathcal E\\ \hline
  {\rm B}&3/28-3u &1/4-3/28-4u\\
  {\rm C}&.01-3u &.02-4u .
 \end{array}
\]
They are strictly positive. At \(z=0\) the conditional mean is zero by translation and removal of constants. Continue along the segment to the requested z. No shell can first hit (11), and taking any smaller positive common exponent proves (3). The half-cutoff probability is now \(O(W\exp(-c_1 L^{24}))\) at N and M, plus the high cost \(O(W\exp(-c_1R^2/\lambda^2))\). These estimates are uniform in z and the allowed fixed angles.

### 7. What reaches the last integration

The new signed step is the actual restoration of both the **score** in (9) and the curvature in (2) with the same cutoff q. At B and C we also have upper conditional variances for N around the actual mean. The deterministic injectivity estimate, angular velocity bound and mixed estimates used in NK survive with three successive higher spaces. For example for a smooth g of N and z and a unit soft h,
\[
 |\partial_h E_N g-E_N\partial_h g|
   =|{\rm Cov}_N(g,\Omega'[h])|
       \le Cr\left(E_N\|A_N\nabla_n g\|_2^2\right)^{1/2}.
\]
Indeed conditional Poincaré in metric D and the mixed comparison bound the two standard deviations. The analogous estimates above N cost \(Cq\) and \(CR\). This identity does not address the fixed-angle normalization in different chart images or the probability of entering the chart.

**GAP.** The estimates in this note leave a low-frequency term. In
\[
   \Phi''[h,h]=E_N\Omega''[h,h]-{\rm Var}_N(\Omega'[h])
\]
neither the signed mass term at the new cutoff nor the nonlinear effective tensors on N can be discarded at the price in (2). In particular \(\lambda^2 q^2/d^2\asymp\lambda^{2\delta-2\sigma}\) diverges. Also (3) is an upper bound in units of q and need not put the N mean below \(\theta\). The mixed estimate alone permits a variance of order \(r^2\), which is too large as well. The continuation of the signed expansion through this last integration and its independent chart coverage and thermal implications require separate arguments.
