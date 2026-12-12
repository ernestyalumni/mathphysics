# YM-R225 | One Beckner exponent or one low spectral subspace

## Result

The quadratic allowance in YM-R222 can be increased to cover the cubic spatial comparison from one bounded physical reference. On the **unconditioned** larger Wilson ring it suffices to test one normalized Beckner inequality at
\[
                         p=2-2/s,\qquad s\ge2 .
\]
At time \(m=LM\) and coefficient \(C=A M^2/t\), one may take \(s=cL\) with a sufficiently large fixed \(c\) depending on the other constants. In particular any \(s_L/L\to\infty\) suffices for the exact inequality. There is no factor of \(\log L\) in the required gain. The estimate acts on log likelihoods both above and below \(s\).

Alternatively assume ordinary invariant Poincaré with coefficient \(C\). A single low-frequency test suffices. With the same choice of \(s_L\) and joint fine-mesh hits as in Section 6, at the cutoff \(\Lambda=s_L/C\) require
\[
       \sup\left\{\operatorname{Ent}_\mu(f^2):
               \|f\|_2=1,\ f\ \text{in the invariant spectral subspace }
                            [0,\Lambda]\right\}=o(L^2).
\]
Here \(s_L/L\to\infty\) or \(s_L=cL\) with the strict large-\(L\) margin (16). Both alternatives require one bounded smaller strip cost on those hits. This controls the concentration of arbitrary unit vectors in that subspace. It allows an entropy defect on a scale growing with \(L\). It does not require a spectral estimate on any conditioned field.

## Labels

**conjectured**. Paper argument using the capped variational problem and screening likelihoods of YM-R222. The spatial comparison is YM-R165 (1). We give all comparisons of functional inequalities used here. No lattice measurement or formal replay. The physical reference cost and the functional estimates below remain open.

## Evidence

### 1. Field, forms and the one-exponent test

Use the setting of YM-R222. The reference \(\mu\) is the periodic fundamental \(SU(2)\) Wilson law at \(t>0\) with normalized Haar, product unit round link metrics and plaquette factors \(e^{-t(1-\operatorname{ReTr}U_p/2)}\). Time period \(m=2l\ge8\) is even and spatial periods are \(2m\). Let \(C_j\) denote the full spatial fields at \(j,-j\) for \(0<j<l\), with single fields \(C_0=X\) and \(C_l=Y\). On real tests invariant under all site gauge transformations, including their action on temporal links, write
\[
 \mathcal E(f)=\int |df|^2d\mu,\quad
 \operatorname{Ent}_\mu h=\int h\log h\,d\mu
                       -\left(\int h\,d\mu\right)\log\int h\,d\mu,
 \qquad \mathcal B_p(f)=\|f\|_2^2-\|f\|_p^2 .
\]
For nonnegative \(f\), \(\mathcal B_p\) is the \(p\)-variance of R. Latała and K. Oleszkiewicz, *Between Sobolev and Poincaré*, arXiv:math/0003043, Definition 1. We use the same quantity on \(|f|\). We compare forms below directly and make no novelty claim for these inequalities.

The one-exponent estimate, with optional defect \(\epsilon\ge0\), is
\[
        \mathcal B_{2-2/s}(f)\le
                  \frac{2C}{s}\mathcal E(f)+\epsilon\|f\|_2^2 .     \tag{1}
\]
It suffices to assume inequalities on smooth invariant functions. We write \(C_P\) for any coefficient in \(\operatorname{Var}_\mu f\le C_P\mathcal E(f)\) on that space. The exact case \(\epsilon=0\) of (1) gives \(C_P=C\). For \(p>1\) expand at \(f=1+u g\) for bounded centered \(g\), obtaining \(\mathcal B_p(f)=(2-p)u^2\|g\|_2^2+o(u^2)\). For \(p=1\) the same identity holds for small \(u\) by positivity. A positive defect in (1) does not supply this argument for Poincaré.

Use the projected transfer \(T\) with top eigenvalue \(\lambda_0\), \(S_j=\operatorname{Tr}(T/\lambda_0)^j\), \(K(j;m)=2\log S_j-\log S_{2j}\) and \(K_m=K(m;m)\). At an integer \(1\le r<l\), let
\[
     R_0=\max\{1,4(2\log S_r-\log S_m)\},\qquad
     P_0=\lceil\log_2 R_0\rceil,\qquad
     b(C)=\sqrt{(8\sqrt{28}/\pi)tC},\quad b_*=\max\{1,b(C_P)\}.
\]
An upper bound on \(R_0\) can be used throughout. For an exact single (1), \(C_P=C\), one finite implication is
\[
 \boxed{\displaystyle
   l-r\ge
    \left\lceil b_*\left(24P_0+79\sqrt{R_0/s}\right)\right\rceil
                     +\lceil196 b_*\rceil
       \quad\Longrightarrow\quad K_m<1/50 .}                     \tag{2}
\]
We give variants for several exponents, a defect and a spectral test in Sections 4–6.

### 2. A scalar estimate on the entire capped range

Let \(h\) be any normalized density with \(0\le h\le e^R\), \(R>0\), and let \(q=1-1/s\). Then
\[
            \operatorname{Ent}_\mu h\le
                    8\max(s,R)\,\mathcal B_{2q}(\sqrt h).          \tag{3}
\]
To see this, compare
\[
         \phi(z)=z\log z-z+1,\qquad \psi(z)=qz+1-q-z^q .
\]
Both vanish with first derivative at one. Below \(e^s\) their second derivative ratio is \(\psi''/\phi''=q(1-q)z^{q-1}\ge1/(2es)\), giving \(\phi\le 2es\,\psi\), including the limit at zero. For \(e^s\le z\le e^R\),
\(\psi(z)\ge(1/2-e^{-1})z\ge z/8\) while \(\phi(z)\le Rz\). Finally, \(\int\psi(h)=1-\int h^q\le1-(\int h^q)^{1/q}\) since Jensen gives \(0\le x=\int h^q\le1\), hence \(x^{1/q}\le x\). This proves (3).

Consequently (1) gives
\[
 \operatorname{Ent}_\mu h
       \le 16C\max(1,R/s)\,\mathcal E(\sqrt h)
                                  +8\epsilon\max(s,R).             \tag{4}
\]
The behavior for \(R>s\) will allow a single exponent to cover many thresholds. Estimating the second derivative ratio only by its minimum up to \(e^R\) would give an exponential loss in \(R/s\).

### 3. A generic step with an entropy defect

We detail the step to make the dependence on the size of the defect explicit. Write \(D(\nu)=D_{\rm KL}(\nu\Vert\mu)\) for a field law and \(H_\nu(W)\) for the divergence of its observation \(W\) to the corresponding reference observation. For \(1\le u<v\le l\) let \(d=v-u\). Fix \(z\ge1\) and \(R=5z/2\). We seek
\[
            \nu(\log g>z)\le\nu(\log h>2z)+e^{-z/2},               \tag{5}
\]
where \(h=h(C_u)\) is any normalized invariant input, \(\nu=h\mu\) and \(g=\mathbb E_\mu[h\mid C_v]\).

Suppose that on normalized invariant densities \(f^2\le e^R\) we have
\[
                 \operatorname{Ent}_\mu(f^2)
                         \le A_z\mathcal E(f)+\Delta_z .            \tag{6}
\]
For this step the following distances suffice, with \(Q_*=4\sqrt{28}/\pi\):
\[
 \begin{array}{ll}
         d>5\sqrt{tQ_* A_z}       & \text{if }\Delta_z=0,\\
         d>10\sqrt{2tQ_* A_z}     & \text{if }0\le\Delta_z\le z/8 .
 \end{array}                                                       \tag{7}
\]

Indeed failure of (5) would give a probability \(\zeta\) by conditioning \(\nu\) on \(\{\log g>z,\ h\le e^{2z}\}\), an event of probability greater than \(e^{-z/2}\). Its density against \(\mu\) is at most \(e^R\), so \(D(\zeta)\le5z/2\). The output event has reference probability at most \(e^{-z}\), so \(H_\zeta(C_v)\ge z\). The chain rule at the input gives \(D(\zeta)-H_\zeta(C_u)\le D_{\rm KL}(\zeta\Vert\nu)\le z/2\) because the tilt defining \(\nu\) uses only \(C_u\).

At each intermediate cut use the Gaussian observation \(Z_{j,s'}\) of YM-R216 and YM-R222 with real parameter \(s'\). Its two multipliers \(\sqrt t\, e^{s'}\), \(\sqrt t\, e^{-s'}\) multiply the old spatial links and the new ones transported across both arms. Conditional on the observation the reference banks are independent, including all crossing temporal links on the new side. Thus
\[
     H_\zeta(Z_{j,s'})\ge H_\zeta(C_u)+H_\zeta(C_v)-D(\zeta)\ge z/2 .
\]
This is the conditional product comparison used in YM-R222 (7). In particular for any compactly supported bounded probability weight \(w(s')\), the sum \(\Phi_w\) of its averaged output divergences over the \(d\) cuts satisfies \(\Phi_w(\zeta)\ge dz/2\).

For \(\alpha>0\) maximize \(\Phi_w(\xi)-\alpha D(\xi)\) over invariant inputs on the whole field capped at \(R\). By YM-R222 Section 2 this maximum is attained, and at a maximizing law \(\xi=f^2\mu\) one has
\[
 \begin{split}
   f&=\exp\!\left(\tfrac12\min\{R,F_\xi/\alpha-c\}\right),\\
   \mathcal E(f)&\le\frac{t Q_w}{\alpha^2}D(\xi),\qquad
   Q_w=\int w(s')^2(2e^{2s'}+14e^{-2s'})\,ds' .
 \end{split}                                                       \tag{8}
\]
Here \(F_\xi\) sums the weighted Gaussian averages of the log observation likelihoods, and \(c\) normalizes \(f^2\). The derivative estimate uses the two-direction Fisher bound for arbitrary field tilts. For (4) one may pass (1) to \(f\) by the smooth approximations of the minimum in YM-R222, with the same gradient upper bound in the limit. The gradient in (8) is the weak gradient of a Lipschitz function. Alternatively these approximations converge in the form norm by the chain rule and vanishing of a smooth function's gradient almost everywhere on a level set. It is enough in (6) to test the particular maximizing square roots in (8).

If \(\Delta_z=0\), choose \(\alpha>\sqrt{A_z t Q_w}\). Then (6) forces \(D(\xi)=0\). The maximum is zero and \(dz/2\le \alpha\,5z/2\). Otherwise, with \(A_z>0\), take \(\alpha=\sqrt{2 A_z t Q_w}\). Then \(D(\xi)\le2\Delta_z\le z/4\). Since \(\Phi_w(\xi)\le d D(\xi)\) by projection, the maximum is at most \(dz/4\), giving \(dz/2\le \alpha\,5z/2+dz/4\). In the first case decrease \(\alpha\) to the threshold. In both cases take the weights proportional to \((2e^{2s'}+14e^{-2s'})^{-1}\) on increasing bounded intervals, so \(Q_w\to Q_*\). These inequalities contradict (7), proving (5). A zero energy coefficient can be handled by increasing it slightly and passing to the limit.

### 4. Paying for the actual likelihoods

Here is a schedule using only the assumed inequalities. At every threshold \(z\ge1\) take the least of the following applicable positive integer distances and call it \(d(z)\).

* With invariant Poincaré use \(\lceil 11 b(C_P)\sqrt z\rceil\) by YM-R222 (8).
* For each exact exponent \(s,C\) in (1) use \(\lceil23 b(C)\sqrt{\max(1,z/s)}\rceil\).
* For each defective exponent \(s,C,\epsilon\) use \(\lceil64 b(C)\sqrt{\max(1,z/s)}\rceil\) if \(\epsilon\max(s,5z/2)\le z/64\).

The last two distances follow from (4) and (7). In the exact case the required strict lower threshold is at most \(5\sqrt{20}\,b(C)\sqrt{\max(1,z/s)}\), and in the defective case it is at most \(40\sqrt{5/2}\,b(C)\sqrt{\max(1,z/s)}\). In particular every \(\epsilon\le1/160\) is allowed when \(z\ge s\). The defect in (1) is for the full test on the whole ring.

Let \(p(z)\) be the least integer \(p\ge0\) with \(2^p z\ge R_0\), and set
\[
     D_*=\sup_{1\le z<R_0}\ \sum_{i=0}^{p(z)-1}d(2^i z)              \tag{9}
\]
with zero for the empty range. The following implication allows us to select the best available exponent separately at each threshold.
\[
           l-r\ge D_*+\lceil196 b_*\rceil
                      \quad\Longrightarrow\quad K_m<1/50 .          \tag{10}
\]
Only finitely many halvings are needed at each \(z\). The available candidates in (9) need not include every exponent of an interval.

To recall the transfer from likelihoods, write \(\tau_j(z)\) for the probability under the actual joint law of \(X,C_j\) that
\(\log(dP_{C_j\mid X}/dP_{C_j})(C_j)>z\). The density at a given \(X=x\) is invariant on \(C_j\). Changing measure by that density preserves every later conditional transition. Hence (5) can be averaged over \(x\), and the source weights are unchanged at every restart. The product majorant of YM-R173 and YM-R209 gives
\[
                  \tau_r(z)\le2e^{-(z-K_0)/2},\qquad
                  K_0=2\log S_r-\log S_m,\qquad z\ge K_0 .
\]
Indeed the physical density on \(X,C_r\) is bounded by \(e^{K_0}\) times a product of probabilities by bounding the two incoming \(T^r\) kernels by geometric means of diagonals. The two product-to-marginal density ratios each have mean one under their own true marginal. This gives the tail bound by splitting the excess log between them.

With \(j=r+D_*\), for \(1\le z<R_0\) move from threshold \(2^{p(z)}z\) to \(z\) using successively (5), assigning excess distance to the first step. The initial tail is at most \(2e^{-3\cdot2^{p(z)}z/8}\), and the errors sum to at most \(3e^{-z/2}\). For \(z\ge R_0\), projection gives \(\tau_j(z)\le\tau_r(z/2)+e^{-z/2}\) by splitting the initial likelihood at \(e^{z/2}\). Thus \(\tau_j(z)\le5e^{-z/8}\) for \(z\ge1\), whence \(I(X;C_j)\le41\).

For completeness the last step in YM-R222 (12) uses only invariant Poincaré. Remove the part of each input density above \(e^{160}\) and restore its probability with a constant density. The new cap is \(160+\log2\), and the information of these bounded inputs contracts by at most \(e^{-13}\) over the last \(\lceil196 b_*\rceil\) layers by YM-R222 (6). The discarded charge in (12) is bounded by
\[
            160\tau_j(160)+\int_{160}^\infty\tau_j(z)\,dz
                                 +2h_2(\tau_j(160))\le1050 e^{-20},
\]
where \(h_2\) is binary entropy. Thus \(I(X;Y)\le41e^{-13}+1050e^{-20}<1/100\) and \(K_m\le2I(X;Y)\) by YM-R173 (2). This proves (10).

For a single exact exponent the sum of the ceilings in (9) is bounded by
\[
       b_*\left(24P_0+
                   \frac{23\sqrt2}{\sqrt2-1}\sqrt{R_0/s}\right)
\]
since \(2^{p(z)}z<2R_0\) on the nonempty range and \(\sqrt{\max(1,y)}\le1+\sqrt y\). The coefficient of the square root is less than 79, proving (2). For one defective exponent with \(\epsilon\le1/160\), use Poincaré below \(s\) and (1) above it. Counting each rounding loss once gives the bound
\[
       D_*\le P_0 +38 b(C_P)\sqrt{\min(s,R_0)}
                              +219 b(C)\sqrt{R_0/s}.                 \tag{11}
\]
Indeed the sum of the square roots of a doubling list below \(u\) is at most \(\sqrt{2u}/(\sqrt2-1)\). This also bounds the price of missing exponents. A single exponent with high enough gain already suffices in the regimes below.

### 5. One low spectral subspace

Let \(\mathcal L\) be the nonnegative reversible generator with form \(\mathcal E\) on invariant functions and let \(\Pi_\Lambda\) be its orthogonal spectral projection onto \([0,\Lambda]\), including constants. This is a finite-dimensional subspace at finite volume by ellipticity on the compact product with smooth positive weight and the commuting gauge symmetries. All energies in this section are on the original field.

There are two different sufficient tests. First, one can verify the *exact* (1) by testing only at frequencies up to \(s/C\), with a factor of two reserved in the constant. In detail for \(p=2-2/s\),
\[
   \mathcal B_p(f)\le \frac{C}{s}\mathcal E(f)
             \quad(f\in{\rm ran}\,\Pi_{s/C})
      \quad\Longrightarrow\quad
   \mathcal B_p(f)\le \frac{2C}{s}\mathcal E(f)
             \quad\text{on the full invariant space}.              \tag{12}
\]
To prove this note that \(\sqrt{\mathcal B_p}\) is 1-Lipschitz in \(L^2\). Indeed by duality it is the infimum, over \(\|g\|_{p'}\le1\), of \((\|f\|_2^2-|\langle f,g\rangle|^2)^{1/2}\). Each is a seminorm bounded by \(\|f\|_2\), since \(p'\ge2\) and the measure is a probability. The assertion includes \(p=1\). For the orthogonal parts \(f_-,f_+\) below and above \(s/C\), this gives
\[
        \sqrt{\mathcal B_p(f)}
            \le\sqrt{(C/s)\mathcal E(f_-)}+\|f_+\|_2
            \le\sqrt{(2C/s)\mathcal E(f)}
\]
by the spectral bound on \(f_+\) and additivity of the energy.

The second test requires ordinary invariant Poincaré and a bound on how concentrated a low-frequency function can be. Put
\[
            \Lambda=s/C_P,\qquad
            D_\Lambda=\sup_{\substack{f\in{\rm ran}\,\Pi_\Lambda\\
                                      \|f\|_2=1}}
                                      \operatorname{Ent}_\mu(f^2).
\]
No inequality proportional to the individual energy of every such \(f\) is assumed here. For \(\|f\|_2=1,\ f^2\le e^R\), write \(f=f_-+f_+\) using this cutoff. Then
\[
          \operatorname{Ent}_\mu(f^2)
                \le 2(D_\Lambda+\log2)+\frac{2R}{\Lambda}\mathcal E(f).
                                                                    \tag{13}
\]
In fact replace \(\log f^2\) by \(G=\log\max(1,f^2)\). The low contribution to \(\int f^2 G\) is bounded by \(2\|f_-\|_2^2(D_\Lambda+\log2)\) by the entropy variational inequality for \(f_-^2/\|f_-\|_2^2\), since \(\int e^Gd\mu\le2\). The high contribution is at most \(2R\|f_+\|_2^2\) by \(G\le R\). Here both factors of two come from \(f^2\le 2f_-^2+2f_+^2\), and a zero low part needs no normalization.

Define \(z_* =16(D_\Lambda+\log2)\). For \(z\ge z_*\), (13) has defect at most \(z/8\) and energy coefficient \(5z/\Lambda\) when \(R=5z/2\). Consequently \(\lceil 23 b(C_P)\sqrt{z/s}\rceil\) is an available step distance by (7). Using Poincaré below \(z_*\) gives
\[
             D_*\le P_0+38 b(C_P)\sqrt{\min(z_*,R_0)}
                                    +79 b(C_P)\sqrt{R_0/s}.         \tag{14}
\]
The spectral steps may also be combined with any available Beckner steps in (9). A sufficient estimate for the single subspace is \(D_\Lambda\le4\log\|\Pi_\Lambda\|_{2\to4}\), by Jensen under \(f^2d\mu\). Testing just the individual eigenfunctions does not in general bound their normalized linear combinations.

### 6. One bounded physical reference

Take \(t\sim a\log M\), \(a>0\), \(m=LM\) even and \(r=bM\) with positive integer multipliers \(L>2b\). Assume \(K_r=K(r;r)\le B<\infty\) at the same coupling, in the smaller spatial volume. The projected transfer is positive semidefinite by the real exponential series and the commuting site projection, as used in YM-R216 Section 6. Thus \(1\le S_{2r}\le S_r\) and \(S_m\ge1\), so \(K_0\le2\log S_r\le2K(r;m)\). Importing the spatial comparison \(K(r;m)\le(2L/b-1)^3 K_r\) from YM-R165 (1) gives
\[
        R_0\le \overline R_L=\max\{1,8(2L/b-1)^3 B\}.              \tag{15}
\]
The right side is cubic in \(L\) and independent of \(M\). Take \(C=A M^2/t\), \(A>0\), and \(c_A=\sqrt{(8\sqrt{28}/\pi)A}\). Then \(b(C)=c_A M\). Consider the following alternatives on the larger ring, with all tests on the same hits as the reference.

* Assume exact (1) with this \(C\) and one \(s=s_L\). Inequality (2) applies. For \(s_L/L\to\infty\) its required distance divided by \(LM\) tends to zero, taking the fine-mesh limit first at each fixed \(L\). Here \(P_0=O(1+\log L)\). For \(s_L=cL\), a sufficient explicit strict margin is
\[
                  79\cdot8\, c_A\sqrt{B/(c b^3)}<1/2 .             \tag{16}
\]
Indeed the square-root term divided by \(LM\) has limsup at most the left side. The available fraction is \(1/2-b/L\), which tends to \(1/2\) as \(L\) increases. At fixed \(L\) a sufficient strict inequality for all sufficiently fine joint hits is
\[
     c_A(24\lceil\log_2\overline R_L\rceil+196+
                     79\sqrt{\overline R_L/s_L})<L/2-b .
\]
The strict margin absorbs the ceilings in (2) as \(M\to\infty\). The hypothesis \(C=A M^2/t\) is the scaling input. Logarithmic running of \(t\) alone supplies no functional estimate.
* Assume invariant Poincaré with \(C_P=C\), and one (1) at coefficient \(C\) with \(\epsilon\le1/160\). In (11) it suffices that \(s_L/L\to\infty\) and \(s_L=o(L^2)\). A fixed \(s_L=cL\) works with 219 in place of 79 in (16).
* Assume invariant Poincaré with \(C_P=C\), and for one cutoff \(s_L/C_P\) have \(D_\Lambda=o(L^2)\). Then (14) suffices for \(s_L/L\to\infty\), or for \(s_L=cL\) with (16). For example the logarithm of the indicated \(2\)-to-\(4\) norm can be \(o(L^2)\). This is a uniform assertion at the chosen multiplier over the specified fine-mesh hits, or equivalently here one may take the limsup along them before sending \(L\) to infinity.

In each case suppose arbitrarily large fixed integers \(L\) admit arbitrarily fine joint hits with common \(A,B,b\) and the stated asymptotic bounds along those multipliers. Then some one fixed \(L\) admits arbitrarily fine hits with \(K_m<1/50<\log(53/50)\). One sufficiently favorable fixed \(L\) satisfying the finite margins in (10) and the indicated distance bound also suffices. No density of hits, independence of tests, or change of bare parameter is used.

The improvement over ordinary Poincaré in the high-threshold distance is a factor of order \(\sqrt{s_L}\) when comparing equal coefficients and \(z\ge s_L\). At \(s_L=cL\) this compensates for the extra power of \(L\) between the cubic reference budget and the quadratic scale in YM-R222. A different argument applying one fixed capped entropy coefficient at the largest level all the way to the final layer would have to contract the entire initial information by a factor of order \(L^3\). That would insert a logarithmic loss in the distance. The lower-level terms here are additive and remain smaller than the available distance.

### 7. Checks on the functional assumptions

If the full logarithmic Sobolev inequality \(\operatorname{Ent}_\mu(f^2)\le 2C\mathcal E(f)\) holds, then \(D_\Lambda\le2 C\Lambda\). Also for normalized \(f\),
\[
       \mathcal B_{2q}(f)\le\frac{1-q}{q}\operatorname{Ent}_\mu(f^2)
                       \le \frac2s\operatorname{Ent}_\mu(f^2).
\]
Indeed the tangent bound for \(u^{1/q}\) gives \(1-u^{1/q}\le(1-u)/q\), and \(1-\int |f|^{2q}\le(1-q)\operatorname{Ent}_\mu(f^2)\) by the tangent at one of the convex moment function in the exponent. Thus a full inequality supplies the single-exponent test up to a numerical constant. For the scalar Gaussian comparison with covariance operator bounded by \(C\), the Gaussian entropy inequality proved by the heat-flow argument in YM-R215 Section 6 gives these same bounds. This checks the functional inputs. It does not transfer the Wilson spatial comparison to a Gaussian field.

Here are three comparisons on finite probability spaces. For a coordinate refreshed from its marginal at rate \(a_1\), take its energy to be \(a_1\) times the expected variance in that coordinate conditional on all others. Add the energies of independent coordinates.

1. Take an independent fair bit and a rare bit of success probability \(e^{-s^2}\). Use rates \(1/C_0\) and \(2s/C_0\), with fixed \(C_0>0\). The simultaneous eigenfunctions are products of the constant and centered bit functions, with eigenvalues the sums of the participating rates. At cutoff \(s/(12C_0)\) the low space consists of functions of the fair bit for \(s\ge12\), and just constants for \(s<12\). For a normalized \(f\) on the fair bit, \(f^2\le2\) and
\[
       \operatorname{Ent}(f^2)\le2(2+\log2)\operatorname{Var}|f|
                                     \le6\operatorname{Var} f .
\]
For the first bound use \(z\log z-z+1\le(2+\log2)(\sqrt z-1)^2\) up to \(2\), by the second derivative in \(\sqrt z\), and expand the square after integration. Consequently (12) gives (1) with \(C=12C_0\). But the normalized indicator of rare success has entropy of its square equal to \(s^2\) and energy at most \(2s/C_0\). Any full logarithmic Sobolev coefficient is at least \(s C_0/4\).
2. Take only a rare bit with success probability \(e^{-L^{3/2}}\), refreshed at rate \(1/C_0\). Poincaré has coefficient \(C_0\). At \(s=cL\), the entire space is eventually below cutoff \(s/C_0\), with \(D_\Lambda=L^{3/2}=o(L^2)\). Indeed the entropy of any density on a finite space is at most the log reciprocal of the smallest atom, attained by its normalized indicator density. The normalized indicator test \(f\) of success gives
\[
             \mathcal B_{2-2/s}(f)
                    =1-\exp(-L^{3/2}/(s-1))\longrightarrow1 .
\]
The right side of the exact (1) tends to zero for any fixed multiple of \(C_0\). This shows why a bound on one low-frequency entropy supremum can be useful even when the normalized Beckner estimate is unavailable.

3. At the specified cutoff the converse can fail as well. Use a rare bit of success probability \(e^{-L^3}\) at refresh rate \(3s/(4C_0)\) with \(s=cL\ge2\). For \(p=2-2/s\ge1\), \(\mathcal B_p(f)\le\operatorname{Var}|f|\le\operatorname{Var} f\) since \(\|f\|_p\ge\|f\|_1\). Thus (1) holds exactly with \(C=C_0\), and \(C_0\) is also an admissible Poincaré coefficient. The subspace through \(s/C_0\) contains both states' indicator functions and \(D_{s/C_0}=L^3\). A change of cutoff by a constant factor could remove the nonconstant state from the test.

These are checks of implications between forms. No bit model is asserted to have the Gaussian crossings, geometry or physical trace of the Wilson ring.

## Not done / not checked

GAP: no normalized Beckner estimate at the indicated exponent, low-frequency concentration bound or bounded reference has been proved for the running Wilson fields. The spectral tests address all normalized vectors in a space whose dimension can grow. They are not certificates from a finite list of eigenfunction examples. The results are conditional finite-volume statements and give no continuum theory or mass gap.

## Resume here

Look for direct bounds on the positive log density tested against the low part of the maximizing square root in (13). There it suffices to control the relevant overlaps. The estimate by \(D_\Lambda\) took a supremum over all unit vectors in the low space to avoid assumptions on those maximizers.
