# YM-SEED49b. Two conditional amplitudes control normalized Wilson transfer

## Result

For every step of SEED49, let k be the true orbit-averaged joint density relative to the two true marginals. Approximate \(\sqrt k\) once by row and once by column. The **pointwise product** b of those two approximations has finite rank and satisfies
\[
       \left\|\operatorname{Op}(|k-b|)\right\|_{2\to2}
                    \le\epsilon_{\rm row}+\epsilon_{\rm col},
       \qquad
       \left\|\operatorname{Op}(|b|)\right\|_{2\to2}\le1 .
\]
Absolute values here are on the kernels before taking the operator norm. On either side, for c chords, degree \(O(c\sqrt\beta\,(1+\log(1/\epsilon))^{3/2})\) suffices. There is no dependence on a lower bound for the density or on the supremum norm of a normalized test. Errors add over the annuli on the original marginal spaces. Section 5 gives a first-mask criterion in terms of the singular values of the retained factors. Their required attenuation is open.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED41 and SEED48–49. The PI supplied a multi-cut comparison for bounded product tests. Here the two different amplitude projections give control of arbitrary normalized tests. Two author-side readers checked the single-link derivatives, angular moments and the operator comparison. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED41-annuli SEED48-wilson-projection SEED49-normalized-annuli
do
    git show 0798a8975:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The row and column amplitudes

Use the same unselected torus, \(\beta\ge1,\ s\ge8\), and any SEED49 list from \(S_0\) to \(S_s\). On one step let \(\mu(dx)=p(x)dx,\ \nu(dy)=q(y)dy\) be the original input and output marginals relative to product probability Haar. With the two separate gauge averages of SEED49 §1, let k be the density of this pair with respect to \(\mu\otimes\nu\). It is positive, smooth, and integrates to one along either direction using the corresponding marginal. In particular
\[
        f_x(y)=k(x,y)q(y),\qquad g_y(x)=k(x,y)p(x)
\]
are normalized conditional densities with respect to Haar. The separate averages, also for adjacent skins, are part of the exact product identity SEED41 (2).

At fixed x and all y links except one, the conditional density in the free y link under \(f_x\) is a probability mixture of densities
\[
      h_b(z)=\exp(b\cdot z)/Z(|b|),\qquad z\in S^3,\quad |b|\le6\beta.
                                                                    \tag{1}
\]
Indeed, before integrating any hidden links this is the true conditional Wilson tilt, since each face contains the link at most once. For fixed input and output rotations, all other observed raw coordinates can be held fixed. The two-sided rotation of the free coordinate is a sphere isometry. Integrate the remaining links and rotations, absorbing the single-link normalizers into the mixing weights before normalizing at the pins. The weights then do not depend on the free coordinate. A shared vertex introduces no shared positive link. The same argument applies to \(g_y\). We use this mixture for the derivative estimate before fixing the tree frame. In general the square root of a marginal is different from the marginal of the raw amplitude in SEED48.

### 2. A high derivative estimate for a mixture

For any density f of type (1), including mixtures, any unit generator X of left multiplication on the unit three-sphere and integer \(r\ge1\),
\[
                 \|X^r\sqrt f\|_{L^2(dz)}
                          \le r!(24\sqrt{\beta r})^r .              \tag{2}
\]
Write \(Xz=Jz\) with \(J^*=-J,\ J^2=-I\). In one component the first log derivative \(D=b\cdot Jz\) has
\[
          E_b e^{tD}
       =\frac{Z(|b|\sqrt{1+t^2})}{Z(|b|)}
                   \le e^{|b|t^2/2}
\]
since \((\log Z)'\le1\). The two-sided Gaussian tail gives
\(E_b |D|^{2r}\le 2r!(2|b|)^r\), hence \(\|D\|_{2r}\le2\sqrt{6\beta r}\). The zero field is immediate. Every log derivative of order \(j\ge2\) has magnitude at most \(6\beta\).

Consider the coefficient of order j in the exponential of the log increment along the generator, through \(1\le j\le r\). The normalized coefficients of the log increment of order i have \(L^{2r/i}(h_b)\) norm at most \((6\sqrt{\beta r})^i\) by the preceding bounds. By Hölder a product of orders summing to j has norm at most \((6\sqrt{\beta r})^j\) in \(L^{2r/j}\). There are \(2^{j-1}\) ordered compositions, with exponential coefficients of magnitude at most one. Therefore
\[
          \left\|\frac{X^j f}{j! f}\right\|_{L^{2r/j}(f)}
                                      \le(12\sqrt{\beta r})^j .
\]
This holds first for each component and then for the mixture by conditional Jensen, since the normalized derivative is a posterior mean of the component derivatives divided by their own densities and factorials. Apply the same ordered-composition argument at total order r to the square-root expansion of the normalized density increment. The binomial coefficients have magnitude at most one. This proves (2), using only finite derivatives.

### 3. Total degree in the actual conditional square root

Fix an output cotree with c links. For each x let the squared Haar harmonic masses of the unit vector \(\sqrt{f_x}\) on those links define the probability law of \((n_1,\ldots,n_c)\), summing all other coordinates. Then
\[
  \left(E_x\left(\sum_{e=1}^c n_e\right)^{2r}\right)^{1/(2r)}
                             \le24\sqrt3\, c\sqrt\beta\,r^{3/2}.   \tag{3}
\]
In fact (2) applies to each coordinate by disintegration. Multiplication by the square root of the remaining marginal commutes with X in that link. For a degree n component on that link the three unit generators satisfy
\(\sum_{i=1}^3 -X_i^2=n(n+2)I\) by the round Laplacian. Each generator preserves the degree. On a unit vector in this component, averaging the three spectral measures of \(-X_i^2\) and using scalar Jensen yields
\[
  \frac13\sum_i\|X_i^r v\|_2^2\ge [n(n+2)/3]^r .
\]
No commutation of different generators is needed. Summing over degrees, using (2) and \(r!\le r^r\), bounds the \(L^{2r}\) norm of each label by \(24\sqrt3\,\sqrt\beta\,r^{3/2}\). Minkowski gives (3).

For \(0<\epsilon_{\rm row}<1\) take
\[
       r=\lceil\log(1/\epsilon_{\rm row})\rceil,\qquad
       M_y=\lceil24\mathrm e\sqrt3\,c\sqrt\beta\,r^{3/2}\rceil .
\]
The complement of the Haar projection \(\Pi_y\) onto cotree total degree at most \(M_y\) has squared mass at most \(e^{-2r}\le\epsilon_{\rm row}^2\) by (3). Take the corresponding input projection \(\Pi_x\) with \(\epsilon_{\rm col}\). Each degree cutoff commutes with site gauge rotations and does not constrain tree variables. Separate gauge invariance of the conditional densities is preserved. Fixing the tree uses rotations independent of every chord. By SEED48 §5 the resulting functions on a skin lie in a space of dimension at most
\[
                    R(c,M)=2^c\binom{2M+3c}{3c}.
\]
Keep the residual simultaneous conjugation symmetry. No choice of frame depending on a differentiated chord is required.

### 4. Opposite normalizations

Define
\[
    U(x,y)=\frac{\Pi_y\sqrt{f_x}(y)}{\sqrt{q(y)}},\qquad
    V(x,y)=\frac{\Pi_x\sqrt{g_y}(x)}{\sqrt{p(x)}},\qquad
                           b(x,y)=U(x,y)V(x,y).                    \tag{4}
\]
All norms below use the true measures. U has row \(L^2(\nu)\) norm at most one and row error from \(\sqrt k\) at most \(\epsilon_{\rm row}\), uniformly in x. V has the analogous column bounds at every y. The denominators cancel inside these norms. If \(R_x,R_y\) denote the preceding dimension bounds, U has a separated expansion of rank at most \(R_y\), V at most \(R_x\). Thus b has rank at most \(R_xR_y\).

For any two kernels u,v with respective row and column norm bounds a and b' we have
\[
        \|\operatorname{Op}(|uv|)\|_{L^2(\nu)\to L^2(\mu)}\le a b'.
\]
Indeed apply Cauchy–Schwarz on the product measure to \(|F(x)u(x,y)|\) and \(|G(y)v(x,y)|\) for arbitrary unit tests. Since
\(k-UV=(\sqrt k-U)\sqrt k+U(\sqrt k-V)\), we conclude
\[
 \boxed{\ \|\operatorname{Op}(|k-b|)\|\le
          \epsilon_{\rm row}+\epsilon_{\rm col},\qquad
           \|\operatorname{Op}(|b|)\|\le1.\ }                       \tag{5}
\]
In particular all normalized tests, including complex tests supported on rare events, are allowed. Neither approximation needs control in its other direction. Squaring U in place of (4) would require a different estimate.

Write \(K_i,B_i\) for the true and retained operators. With \(J_i\) the orthogonal projection onto constants on skin i, the repaired operator
\[
   \widehat B_i=1\otimes1+(I-J_{i-1})B_i(I-J_i)
\]
is a contraction, preserves constants in both directions, and differs from \(K_i\) in ordinary operator norm by at most \(\eta_i=\epsilon_{{\rm row},i}+\epsilon_{{\rm col},i}\). The first term maps to the input constant by integrating the output. Composition gives
\[
 \left|\|K_1\cdots K_d\|_{0\to0}
           -\|\widehat B_1\cdots\widehat B_d\|_{0\to0}\right|
                         \le\eta,\qquad \eta=\sum_i\eta_i .         \tag{6}
\]
The subscript denotes mean-zero subspaces. All internal contractions use the original middle probability measure, with the true orbit projection of SEED49 applied before (4). Both retained constructions can be signed. A normalized operator estimate alone would not control how many small singular modes contribute to prediction.

### 5. An absolute prediction estimate and a singular value test

Use the **unrepaired** product \(B_1\cdots B_d\) in this section. Write b for its end kernel and k for the true end ratio, relative to \(\mu_0\otimes\mu_d\). Taking absolute values in each term of a telescoping product and using (5) shows
\[
      \|\operatorname{Op}(|k-b|)\|\le\eta,\qquad
                           \int |k-b|\le\eta .                      \tag{7}
\]
Indeed for nonnegative kernels pointwise domination implies operator norm domination by testing absolute functions. The true factors are positive contractions. The second assertion tests constants. It is essential here to use the absolute **kernel** bound.

Take \(\eta<1\). For \(b_+=\max(b,0)\) use the functional \({\cal G}\) of SEED48 (8) without normalization. Clipping reduces the distance to k. The slope estimate there implies
\[
           |G-{\cal G}(b_+)|\le3\eta .
\]
Set \(m_+=\int b_+\ge1-\eta\) and \(U=\int b^2=\|B_1\cdots B_d\|_{\rm HS}^2\). Then
\[
          G\le 3\eta+m_+-\frac{m_+^3}{U}
                  \le 3\eta+\frac{U-(1-\eta)^2}{1-\eta}.          \tag{8}
\]
For a proof let \(m(x),u(x)\) be the first and second row moments of \(b_+\). The averaged harmonic mean in two independent output slots is at least \(m(x)^3/u(x)\) by the same Cauchy–Schwarz calculation as SEED49 (4), with value zero on a null row. Another Cauchy–Schwarz and Jensen give an overall lower bound of \((\int m(x)^{3/2})^2/\int u(x)\ge m_+^3/U\). Subtract this from the arithmetic mean. Finally \(m_+\le\sqrt U\) and \(m_+-m_+^3/U\le (U-m_+^2)/m_+\).

Let \(\sigma_{ij}\) be the singular values of \(B_i\), in decreasing order starting at 1 and padded with zeros. A sufficient test using only factor spectra is
\[
 \boxed{\quad G\le3\eta+
       \frac{2\eta-\eta^2+\sum_{j\ge2}\prod_i\sigma_{ij}^2}{1-\eta}.\quad} \tag{9}
\]
Indeed the products of the first l singular values of the composite are bounded by \(\prod_i\prod_{j\le l}\sigma_{ij}\). This follows by composing the lth exterior powers and using their norms from singular value decomposition. Thus for the ordered lists of logarithms the partial sums for the composite are dominated by those of \(\sum_i\log\sigma_{ij}\). At each real t the sum of positive parts above t is the maximum over partial sums minus l times t, allowing \(l=0\). Integrate these inequalities against \(4e^{2t}dt\) to bound U by \(\sum_j\prod_i\sigma_{ij}^2\). Zero singular values contribute zero by omission, with ranks bounded by the minimum factor rank. The leading product is at most one by (5). This proves (9). Keeping U itself retains the alignment between successive singular spaces.

For instance \(\eta\le10^{-7}\) and \(\sum_{j\ge2}\prod_i\sigma_{ij}^2\le12\cdot10^{-6}\) suffice for \(G<13\cdot10^{-6}<2\epsilon-\epsilon^2\) with \(\epsilon=1/150000\). One can use \(\epsilon_{{\rm row},i}=\epsilon_{{\rm col},i}=10^{-7}/(2d)\). These are sufficient budgets, with no assertion that the spectral test passes.

## Not done / not checked

**GAP:** The operators use actual Wilson marginals and conditional amplitudes. Their finite coefficient integrals have no computed enclosure here. Degree and rank control do not prove a small retained norm or singular sum. At \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) the bounds use the issued coupling and the same cutoff and outer returns as SEED41. No subsequent mask, thermodynamic or continuum conclusion is made.

## Resume here

Test the retained product on intervals of fixed physical width where adjacent singular directions can differ. Seek an estimate of U in (8) that retains this mismatch. A product of per-step ordered spectra can lose that effect.
