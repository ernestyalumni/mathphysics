# YM-SEED39b. Fractional Wilson crossings and the signed cycle budget

## Result

A single SU(2) variable per crossing face suffices for an **exact** Markov separator at every fractional Wilson time \(0<t<1\). Its cycle prediction decreases as t moves from the central region toward the end regions. The prediction is bracketed by the same two one-sided experiments as the counts in SEED39. No comparison in a particular direction between the counts and the fractional experiment is assumed.

Equation (10) bounds the original first-mask prediction by a decaying factor and a weighted sum of label predictions and signed corrections under the actual Wilson law. The free rate in this inequality is the lowest energy of a nonconstant gauge-invariant function on the crossing graphs with product Haar measure. The correction for the actual measure remains essential. It can contain terms extensive in area even when independent coordinates carry no information about the sign. Section 6 gives an exact cancellation test.

## Labels

**Conjectured** pending independent review. **Source-claims** for R428c K3a §§1–2, SEED12 and SEED39. K3a gives the radial probability construction, including background on the earlier infinite-divisibility literature. This application uses the known Wilson probability roots. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R428c-wilson-jumps SEED12-infrared SEED38-marks SEED39-cycles
do
    git show 527c4ab35:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. A cut with one transport per face

Take \(\beta>0\). Let \(K_t\) be the central self-adjoint probability convolution on the unit three-sphere group with multiplier
\[
 u_j^t,\qquad u_j=I_{j+1}(\beta)/I_1(\beta),\quad
 L_j=-\log u_j,\qquad \kappa=L_1>0
\]
on the twice-spin j matrix coefficients. For its existence use R428c K3a §1. In particular \(K_1\) has normalized Wilson density \(k_1\) proportional to \(\exp(\beta\operatorname{Re}u)\). Write \(k_t(x,y)=k_t(x^{-1}y)\). By K3a (1) the log multipliers grow at least as \(j\kappa\) and at most as \(O_\beta(j\log(2+j))\). For fixed positive t the density is real analytic, by the exponential decay in the character expansion. For example a complex perturbation of a unitary fundamental matrix to operator norm at most \(e^\delta\) gives trace at most \((j+1)e^{j\delta}\) on its jth symmetric power. Use \(\delta<t\kappa\). The probability density is everywhere positive. Indeed \(k_{t/2}\) is nonnegative and positive on an open dense set by analyticity and normalization. Its convolution with itself is strictly positive by the intersection of two such sets.

At the two cuts of SEED39 (4), orient the interpolation **from the central part toward each end**. Use x for the central path argument and y for the far path argument on a face, reversing which one is inside at the two different cuts. Insert a variable z by the conditional density
\[
           \frac{k_t(x,z)k_{1-t}(z,y)}{k_1(x,y)}\,dz               \tag{1}
\]
against probability Haar. The denominator is exact by convolution. Since \(k_1(x,y)\) differs from the face weight by a constant, multiplying by the field weight makes z a separator. Draw independently at all crossing faces conditional on the field. Both arguments and z transform by the same pair of endpoint gauges, by centrality. Several ordered times can be inserted at once by multiplying transition kernels at the successive time differences and retaining the same denominator.

Write \(H=\lfloor s/4\rfloor\), \(g_k=G(\partial_k;\partial_{s-k})\), \(1\le k\le H\), and use \(g_0\) as in SEED38. Take finite gauge-invariant labels \(A_k,C_k\) on the central skins, allowing constants. Let \(g_k(t)\) denote the binary value with these labels and the two lists of z variables at time t. Equivalently take their cycle orbits, by SEED39 §2. The chain through several times gives
\[
            g_k\ \ge\ g_k(t)\ \ge\ g_k(t')\ \ge\ g_{k-1}
                           \qquad(0<t<t'<1).                      \tag{2}
\]
Each channel integrates the appropriate region beyond the current list. The labels can be passed through unchanged, then ignored for the last comparison. Although the raw variables at \(t=0,1\) need not have densities, no limiting operation at those times is needed below.

### 2. Conditional densities under the two signs

Use the two-copy experiment of SEED38b. At a fixed observed label triple D of positive probability, z now denotes the **three** observed lists, the inner one for the selected copy and the outer ones for both candidates. The underlying product group has one Haar factor per observed face position. Let \(P_t=e^{-t L}\) be the product of \(K_t\) over those positions, so L adds the individual log multipliers. Write dz for the product Haar law.

There are positive finite measures \(\mu_+,\mu_-\), allowing the zero measure at an impossible sign, and a common finite positive end measure \(\nu\) such that the two joint densities of z and sign given D are
\[
       f_t^\pm h_t,\qquad
       f_t^\pm=P_t\mu_\pm,\qquad h_t=P_{1-t}\nu .
                                                                    \tag{3}
\]
To construct them, split the two field weights across precisely the observed cuts at each fixed sign. The inner cut is split only on the selected copy. The unselected copy keeps all its unobserved inner factors, integrated on the central side of its outer cut. Push the three detached end weights to their far path lists. The product of these measures is \(\nu\) and is the same at either sign. All label constraints, sign weights and the remaining central integrals belong to \(\mu_\pm\), pushed to the central path lists. Absorb the constants from the normalized face kernels and the common conditional normalizer into these measures. That normalizer is independent of t by convolution. The sign priors after the labels need not be fair.

This construction retains the latent coupling through the central region. The measures are invariant under endpoint gauges on the three separated graphs, including the two distinct graphs in the selected field. Indeed changing the site variables on one region acts on its exposed path products as in SEED39. The noncrossing factors, Haar and fixed labels are invariant.

Put
\[
     f=f_t^++f_t^-,\quad h=h_t,\quad
     \rho=fh,\quad b=(f_t^+-f_t^-)/f,\quad
        g_D(t)=\int b^2\rho\,dz,\qquad m_D=E[J\mid D].
\]
Here \(m_D=\int b\rho\,dz\) is constant in time. The probability of D does not vary. In particular \(g_k(t)=E_D g_D(t)\), and the label prediction is \(a_k=E_D m_D^2=G(A_k;C_k)\). The smooth functions f and h are strictly positive on the compact product for interior t.

### 3. The signed derivative

For \(0<t<1\) define
\[
 \begin{split}
 D_D(t)&=\lim_{u\downarrow0}\frac1u
   \int dz\,P_u(z,dz')\, f(z) h(z')\,|b(z')-b(z)|^2 \\
 &=\int f\{2b L(hb)-b^2 Lh-L(hb^2)\}\,dz
   =-g_D'(t).                                                       \tag{4}
 \end{split}
\]
The limit follows by expanding the square and using the generator on smooth functions. Indeed the multiplier bound implies smooth functions are in its domain by comparison to the product Laplacian. Differentiate \(\int (f_t^+-f_t^-)^2 h/f\), using
\(\partial_t f=-Lf,\ \partial_t(fb)=-L(fb),\ \partial_t h=Lh\)
and self-adjointness. This gives the displayed sign. The formula is for the actual conditioned experiment. Replacing h by a constant would generally change the rate.

Write \(w=\sqrt\rho\) and subtract the scalar
\[
          c=\frac{\int b w\,dz}{\int w\,dz},\qquad d=b-c .
\]
This choice centers \(wd\) against Haar. In (4) use symmetry in \(z,z'\) to average \(f(z)h(z')\) with \(f(z')h(z)\), and bound that average below by \(w(z)w(z')\). Expanding the square in the symmetrized lower bound gives
\[
    D_D(t)\ \ge\
        2\{\langle wd,L(wd)\rangle-\langle wd^2,Lw\rangle\}.         \tag{5}
\]
The inner products are real in product Haar. In fact the right side is the limit of the same jump integral with the geometric mean weight. Expanding it at \(u>0\) gives
\(2u^{-1}(\langle wd^2,P_u w\rangle-\langle wd,P_u(wd)\rangle)\),
which verifies (5) without assuming a local differential product rule.

### 4. The cycle energy and the marginal correction

On the gauge-invariant subspace of the product graph, every nonconstant mode has energy at least \(2\kappa\). To see this, decompose each link into its matrix coefficient spaces, which are invariant under left and right actions. A mode with just one nonconstant link vanishes under gauge averaging at a free endpoint, since the crossing graph has no edge from a vertex to itself. Every nonconstant surviving term therefore has at least two nonzero indices. Each pays at least \(\kappa\). The bound is attained on the full group by the real trace of the relative transport on a pair of parallel edges in SEED39 (5). It applies to \(wd\) because the labels preserve the gauge actions and \(\int wd=0\).

Define
\[
 \begin{split}
    P_D(t)&=\langle wd^2,Lw\rangle,\qquad
    E_D^>(t)=\langle wd,(L-2\kappa)wd\rangle\ge0,\\
    B_D(t)&=P_D(t)-E_D^>(t)-2\kappa(m_D-c)^2,\qquad
                      B_k(t)=\mathbb E_D B_D(t).
                                                                    \tag{6}
 \end{split}
\]
The superscript on the energy denotes excess over the Haar threshold. Both terms in the first line use the same w. Since
\[
             \|wd\|^2=g_D(t)-m_D^2+(m_D-c)^2 ,
\]
(5) gives the differential bound
\[
            g_k'(t)\le-4\kappa(g_k(t)-a_k)+2B_k(t).               \tag{7}
\]
One may take the positive part of the **total** signed correction when seeking an upper estimate. Dropping the last two terms of \(B_D\) gives the weaker sufficient input involving \(P_D\) alone. The first term is not known to be nonpositive.

### 5. Summing across actual cuts

Work only on \([1/4,3/4]\). With \(r=e^{-2\kappa}=u_1^2\in(0,1)\), where \(u_1\) is the fundamental **Wilson multiplier**, set
\[
       p_k=\frac{2}{1-r}\int_{1/4}^{3/4}
                  e^{-4\kappa(3/4-t)} B_k(t)\,dt .                 \tag{8}
\]
Equivalently \(p_k\) is the weighted average of \(B_k(t)/(2\kappa)\) for the corresponding normalized exponential weight. Integrating (7) and using (2) gives
\[
                    g_{k-1}\le r g_k+(1-r)(a_k+p_k).             \tag{9}
\]
Here and below \(a_k\) in the additive term always means the label prediction. Iteration over the prescribed collar yields
\[
 \boxed{\displaystyle
 G(Q;D_{\rm shell})\le g_0
    \le r^H+(1-r)\sum_{k=1}^{H}r^{k-1}(a_k+p_k).}                 \tag{10}
\]
The first inequality is SEED4 (3). The last unobserved end uses only \(g_H\le1\). The labels at different cuts can be chosen separately before calculation. Every transfer back to a raw experiment in (9) keeps the same Wilson measure.

For \(\beta\ge1\), K3a (1) gives
\(\kappa\ge\operatorname{asinh}(3/(2\beta))\ge 3/(\sqrt{13}\,\beta)\)
by integrating the decreasing derivative. Thus the first term vanishes when \(s/\beta\to\infty\), in particular under logarithmic growth of \(\beta\) with s. This assumption about the family is only needed for this last vanishing statement. The finite condition is that the whole right side of (10) be at most \(2\epsilon-\epsilon^2,\ \epsilon=1/150000\). Constant labels set the label term to zero but can change the signed correction. Nothing in the Haar estimate alone controls that change.

### 6. A spectator check

Test (5)–(7) on independent parallel-edge pairs, each with product Haar reference. This example calibrates the algebra and is not the Wilson cut law. For pair j let \(q_j\) be the real quaternion component of the relative transport. It is gauge invariant with Haar mean zero, square mean \(1/4\), and energy \(2\kappa\). Use constant labels, end density one, and initial signed branches with densities
\[
 \tfrac12(1\pm\epsilon_0 q_0)\prod_{j=1}^p(1+\lambda q_j),\qquad
                0<\epsilon_0,\lambda<1 .
\]
At time t each coefficient acquires the factor \(z=e^{-2\kappa t}\). The posterior is \(b=\epsilon_0 z q_0,\ c=m_D=0,\ g=\epsilon_0^2 z^2/4\), independent of p. The square-root weight w is the product over the other p pairs of \(w_j=\sqrt{1+\lambda z q_j}\). Each has unit Haar squared norm and positive energy. By the additive generator on independent coordinates,
\[
         P_D=g\sum_{j=1}^p\langle w_j,Lw_j\rangle=E_D^>,\qquad
                         B_D=0 .
\]
Thus \(g'=-4\kappa g\) exactly even with p arbitrarily large. Keeping only the positive marginal term could pay an arbitrary number of uninvolved degrees of freedom. This check is why the subtraction is retained in (6).

## Not done / not checked

**GAP:** We need an actual estimate of the weighted signed sum in (10). The factor \(r^H\) records a free spectral bound and is only one term of that inequality. It is not a Wilson mass or a claimed physical decay rate. At \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) take the cutoff first at fixed issued outer index, then the same outer returns. There is no conclusion on other masks or the continuum gap.

## Resume here

For the subtraction in (6), localize the product generator to one edge at a time before estimating any absolute values. Test whether conditional centering can remove factors independent of the posterior, as it does in §6. Retain the actual h and f from (3).
