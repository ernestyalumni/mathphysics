# YM-SEED35b. A square-root bound for the fine Wilson signal

## Result

The binary test of SEED12 admits an alternative to the relative entropy tail. Write \(\alpha=\beta\delta_l^2\le1\) with the diameter bound \(\delta_l=4\cdot2^{-l}\) per link after l complete levels. For m late links of the Y skin and any opposite reading T, let \(\mathcal F\) be the full score price of SEED34. With \(Y_\circ=(\bar Y,J_l)\) one has
\[
 \boxed{\displaystyle
 0\le G(T;Y)-G(T;Y_\circ)
   \le C_0\left(\alpha\mathcal F+
              \alpha^2 m^{3/2}+m e^{-c_0/\alpha}\right).}           \tag{1}
\]
This uses the unselected periodic Wilson law for \(\beta\ge1\), with absolute constants. It requires no upper bound on the conditional exponential moments in SEED34b and no assumption on the likelihood ratio. The middle price vanishes for \(\alpha=o(m^{-3/4})\). At that resolution one still needs \(\alpha\mathcal F=o(1)\) to make this upper estimate vanish. The same method applies to the X skin, and the retained binary test still needs a bound.

## Labels

**Conjectured** pending independent review. **Source-claims** for the binary identity in SEED12, the actual Wilson face moment, the spherical interpolation in SEED34 and the integrated curvature bound in SEED35. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED12-infrared SEED32-dyadic SEED34-score \
         SEED34b-blocks SEED35-square
do
    git show 584153e2a:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. A unit vector and the actual target

Keep \(Y,B_Y,U,J_l,C,\bar Y\) and the order of SEED32 §1. Use \(l\ge1\). A target T is a reading of links outside Y, with law \(\mu\). Let \(\nu\) be the law of Y and put
\[
    p(t,y)=\frac{dP_{T,Y}}{d(\mu\otimes\nu)}(t,y),\qquad
    f(y)=\sqrt{p(\cdot,y)}\in\mathcal K=L^2(\mu).
\]
Use real functions. The finite Wilson density is positive on the compact product, with smooth dependence on all Y arguments. For a measurable reading T one may first disintegrate the complementary product Haar law by T and integrate the Wilson density in those fibers. Derivatives of any fixed order in y at fixed cutoff are bounded, as are the inverse normalizers. In particular \(\|f(y)\|_{\mathcal K}=1\).

As in SEED34b set \(\mathscr H_0=(B_Y,J_l),\ \mathscr H_j=(\mathscr H_0,U_1,\ldots,U_j)\). The links are completed within their existing cells for this calculation. Write \(f_j=E[f\mid\mathscr H_j]\) and
\[
    v=E\|f-f_0\|^2=\sum_{j=1}^m E\|f_j-f_{j-1}\|^2,\qquad 0\le v\le1.
                                                                    \tag{2}
\]
For \(m=0\) the result is immediate. For each actual link j use the tangent score \(X_j=\beta^{-1/2}\nabla_j\log W\) of SEED35, \(g_j=E[X_j\mid Y]\), \(Z_j=E[X_j\mid T,Y]-g_j\). All derivatives are on the round sphere. The density gradient is taken before imposing the label or bins. Differentiating the normalized conditional law gives
\[
 \nabla_j f(y)(t)=\tfrac12\sqrt\beta\,f(y)(t) Z_j(t,y),\qquad
 E\sum_j\|\nabla_j f\|_{\rm HS}^2=\tfrac\beta4\mathcal F,\quad
                   \mathcal F=E\sum_j|Z_j|^2 .                     \tag{3}
\]
This uses the **actual** joint law in \(\mathcal F\), since \(f^2=p\).

### 2. One-link differentiation and the cell price

Put
\[
    N_j=E[f\otimes(g_j-E[g_j\mid\mathscr H_j])\mid\mathscr H_j],
             \qquad \mathcal N=\sum_j E\|N_j\|_{\rm HS}^2.
\]
View \(f_j\) as a function of the just completed link inside its fixed cell. Differentiating its conditional integral over the remaining holes gives
\[
              \nabla_j f_j
       =E[\nabla_j f\mid\mathscr H_j]+\sqrt\beta\,N_j .             \tag{4}
\]
Indeed the log derivative of the marginal Y density is \(\sqrt\beta\,g_j\). The conditional density of the other holes has this derivative less its mean at \(\mathscr H_j\). The future bins remain fixed. Conditioning on C here could impose a moving domain, so we defer C to the projection in §4.

At \(\mathscr H_{j-1}\) let p denote the one-link density against restricted Haar \(\lambda\) on the j cell, locally in this paragraph. By SEED34 §4 it lies between \(M^{-1}\) and M with
\(M=E[e^L\mid\mathscr H_{j-1}]\), L the oscillation of the six incident log weights together over the cell given the other raw links. The original average satisfies
\(\Pr(M>2)\le C e^{-c/\alpha}\)
by the proof of SEED34 (7). It uses the unconditional Wilson face moment and holds for the auxiliary order because each current cell constraint stays unchanged. No estimate conditional on an arbitrary pin is needed.

For \(M\le2\), half the mean square difference of two independent draws of \(f_j\) at this prefix is at most
\(8 K\delta_l^2 E[\|\nabla_j f_j\|_{\rm HS}^2\mid\mathscr H_{j-1}]\).
Indeed the path in SEED34 §3 bounds the analogous Haar variance by \(K\delta_l^2\) times the Haar gradient square with \(K=\pi^2K_0/8\) there. Apply it to components and sum. Two upper density changes and one lower change give the factor eight. On the exceptional prefixes the conditional variance is at most one since \(\|f_j\|\le1\). By (2)–(4), Jensen and the square of a sum,
\[
         v\le 4K\alpha\mathcal F+16K\alpha\mathcal N
                                       +Cm e^{-c/\alpha}.          \tag{5}
\]
Only the last term has used the exceptional event. It carries no small gradient factor.

### 3. A sublinear price for the induced derivative

Use the padded binary partition of SEED34b §2. Pad \(f_j\) constantly and the extra scores by zero. For a split A with halves \(L=(a,h]\), \(R=(h,b]\) define
\[
 \begin{split}
   V_A&=E[g_L\mid\mathscr H_b]-E[g_L\mid\mathscr H_h],\\
   Q_A&=E[(f_b-f_h)\otimes V_A\mid\mathscr H_h],\qquad
   w_A=E[\|f_b-f_h\|^2\mid\mathscr H_h].
 \end{split}
\]
Here \(Q_A\) denotes a cross moment. Let \(\Gamma_A=E[V_A V_A^*\mid\mathscr H_h]\). In this step we need the **original** right law in SEED35 (7), since the target is included as the argument of the Hilbert vector. The conditional square satisfies
\[
     \|Q_A\|_{\rm HS}^2\le \|\Gamma_A\|_{\rm op}\,w_A,\qquad
                  0\le w_A\le1 .                                 \tag{6}
\]
For a scalar component \(\xi\) of the increment, take the supremum of \(|E[\xi\,u\cdot V_A\mid\mathscr H_h]|^2\) over unit u and use Cauchy. Sum the resulting inequalities over the components of the Hilbert vector. The second bound follows by conditional orthogonality and \(\|f_b\|\le1\).

The right siblings for link j telescope \(g_j-E[g_j\mid\mathscr H_j]\). Multiplying by f and projecting, we may replace f by \(f_b\) at each split and subtract \(f_h\), since \(V_A\) is centered at \(\mathscr H_h\). Thus
\[
           N_j=\sum_{A:\ j\in L} E[(Q_A)_j\mid\mathscr H_j].
\]
At one level with padded left size k, the right half increments are disjoint portions of (2). Hence \(\sum_A E w_A^2\le\sum_A E w_A\le v\) on this level. With \(n=2^{\lceil\log_2 m\rceil}\) there are \(n/(2k)\) such blocks, each with at most k actual left links. By (6), SEED35 (3),(7) and Cauchy,
\[
      \sum_{A\text{ at this level}} E\|Q_A\|_{\rm HS}^2
         \le \left(10^4 \frac{n}{2k} k^{3/2}\right)^{1/2}\sqrt v .
                                                                    \tag{7}
\]
Take the direct sum over the disjoint left halves and contract by conditional Jensen. Minkowski across the levels now gives
\[
   \sqrt{\mathcal N}
      \le 10(n/2)^{1/4} v^{1/4}
                   \sum_{k=1,2,4,\ldots,n/2} k^{1/8}
      \le C m^{3/8} v^{1/4}.
\]
For \(m=1\) the sum is empty. In particular \(\mathcal N\le C m^{3/4}\sqrt v\). Substituting in (5) and absorbing half of v by Young's inequality yields
\[
            v\le C\{\alpha\mathcal F+
                     \alpha^2 m^{3/2}+m e^{-c/\alpha}\}.           \tag{8}
\]
There is no logarithmic factor in this sum. The growth with the block size in (7) makes the last sum geometric.

### 4. Transfer to the binary test in either argument

For two readings with joint likelihood p relative to the product of their marginals, coarsen either or both by deterministic maps and denote the corresponding product conditional expectation by \(\mathsf P\). Let \(\tau=\mathsf Pp\), and use \(E_0\) for product integration including an independent second copy of the second argument when needed. SEED12 (5) gives
\[
     0\le G-G_{\rm coarse}
          \le E_0\frac{4b^2(p-\tau)^2}{(\tau+b)^2(p+b)}
          \le4 E_0(\sqrt p-\sqrt\tau)^2,\qquad b=\tau' .           \tag{9}
\]
Indeed \((\sqrt p+\sqrt\tau)^2\le(p+b)(1+\tau/b)\) by Cauchy. For the second step below put \(q=\mathsf P\sqrt p\). Since \(0\le q\le\sqrt\tau\),
\[
 E_0(\sqrt p-\sqrt\tau)^2
       =2 E_0[\sqrt\tau(\sqrt\tau-q)]
       \le2 E_0[\tau-q^2]
       =2 E_0|\sqrt p-\mathsf P\sqrt p|^2.                         \tag{10}
\]
In particular for coarsening only Y to \((B_Y,J_l)\) the last square expectation is exactly v. Adding C to the retained data decreases the projection error. Equations (8)–(10) prove (1), including the positive time facet with its original physical label.

The argument also bounds \(G(Y;T)-G(Y_\circ;T)\) by \(8v\), using (9)–(10) with the two roles interchanged. This uses symmetry of the square-root projection cost. The binary experiment G itself need not be symmetric.

For example at the physical skins of SEED12 take \(X_\circ=(\bar X,J_{l_X}^X)\), \(Y_\circ=(\bar Y,J_{l_Y}^Y)\) using the same coordinate bins on the respective remaining link lists. No facet-specific link order is needed for (2)–(8), only a fixed order and disjointness from the target. Thus
\[
 G(X;Y)\le G(X_\circ;Y_\circ)+8v_X(Y)+8v_Y(X_\circ),               \tag{11}
\]
where the subscript indicates the coarsened skin and the argument is T. First coarsen X, then Y. One may retain just \(\bar X\) and pay the first difference separately, for instance by SEED12 §2 with price \((32/27)I(X;Y\mid\bar X)\). The present bound concerns G. Small square-root prediction error by itself gives no comparable upper bound on the relative entropy loss of SEED16 (15).

### 5. Width and the remaining estimate

For \(m\to\infty\), \(\alpha=o(m^{-3/4})\) makes the second and third terms of (8) vanish. For instance if \(m=O(s^3)\), choose the first level with
\[
        \beta\delta_l^2\le s^{-9/4}/\log(2+s).
\]
It suffices then that \(\mathcal F=o(s^{9/4}\log(2+s))\). At the same resolution the full-complement upper budget of SEED32 is of order \(s^{3/4}/\log(2+s)\) when \(m\asymp s^3\). The gain here depends on the actual force contrast. The unconditional estimate \(E\sum|Z_j|^2\le E\sum |X_j|^2\le18m\), by projection and SEED35 (4) with integration by parts, would still require \(\alpha m=o(1)\) to guarantee decay by this comparison. A bound on individual bare staples leaves that issue open.

At \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), the finite sufficient first-mask test is that the right side of (11) be at most \(2\epsilon-\epsilon^2\) with \(\epsilon=1/150000\), by SEED4 (2)–(3) and SEED12 §1. For finite tolerances use the actual v in (2), or bound it by (5)–(8) with constants tracked from the cell and face estimates. This allocation uses the direct binary experiment once. The ordering remains cutoff first at the fixed issued outer index, then the same outer returns.

## Not done / not checked

**GAP:** The retained binary term in (11) can be large, and (8) leaves the scaled full likelihood gradient in (3). We have proved no uniform physical estimate on either quantity. The other masks, reconstruction and the continuum mass gap remain open. The proof uses the ordinary Wilson law throughout and gives no such assertion for a selected ensemble.

## Resume here

In (6) only the conditional right-link prediction covariance \(\Gamma_A\) appears. Its estimate by the entire hidden covariance in SEED35 (7) charges what the right links never explain. A bound using the actual small right cells in that subtraction, with the original left pins integrated, could reduce the \(m^{3/2}\) price in (8).
