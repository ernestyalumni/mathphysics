# YM-SEED71qv. Signed projections at the visible posterior on the mask index

## Result

Keep the long interval of SEED71qt, \(L=\lfloor s/2\rfloor,\ h=\lfloor L/3\rfloor,\ n=16,\ M=54s^2\). Use the physical family \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\) with \(\beta\) asymptotic to a positive multiple of \(\log s\). Fix the private steps of SEED71qu and take its allowed Z, including the option of no Z. Set
\[
      \lambda=\beta/h,\qquad A=M\lambda,\qquad
      d=\lfloor A/\log M\rfloor,\qquad K=\lceil\exp(2304\pi^2 A)\rceil .
\]
There are two fixed lists of K entries each with common even and common odd coordinates respectively. Each entry is a vector \(q_i\in\{0,\ldots,16\}^M\). Draw one labeled index I uniformly and independently. The **actual** observation is
\[
           G=(C_L,Z,Y),\qquad Y=g_{q_I} R .
\]
It includes all original raw rails. As in SEED71qu let \(p_i=P(I=i\mid G),\ f_i=E[S\mid G,I=i]\), with defaults on null components. Use the inner product at G with weights \(p_i\).

Let \({\cal P}_G\) be orthogonal projection onto the evaluations at \(q_i\) of real polynomials of **total degree at most d and degree at most seven in each rail coordinate**. Coefficients can depend arbitrarily on the entire G. Then
\[
 \boxed{\displaystyle
 E\|{\cal P}_G f\|_{p}^2
       \le C\big[M\lambda^9+M^2\lambda^{16}\big]
       =O\big(s^{-7}\log^9 s\big).}                              \tag{1}
\]
This includes the constant, hence the masked prediction itself. It also prices any jointly fitted linear combination of the indicated tests, allowing any supports within their degree range. In particular \(d\asymp s\).

The weights keep both hidden sign masses. The quantity being projected at each history is characterized by
\[
 p_i f_i=P(S=1,I=i\mid G)-P(S=-1,I=i\mid G).
\]
The two signs see the same fitted polynomial. A fixed choice of its coefficients across all histories is unnecessary. The complement for the original sign remains
\[
     E m_f^2\le E\|{\cal P}_G f\|_p^2+
                     E\|(1-{\cal P}_G)f\|_p^2,                    \tag{2}
\]
with equality when Z is empty. The proof bounds the signed terms directly, without a small second moment hypothesis on the separate shifted densities.

## Labels

**Conjectured** pending independent review. **Source-claims** for the actual one-bit geometry and ramp action. One author-side reader supplied the two-color comparison in the endpoint norms. Another gave the anchored interpolation argument. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71d-blanket SEED71qs-axial-ramps SEED71qt-short-list SEED71qu-visible-witnesses
do
    git show 419db2f4b:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Shift comparisons under a common conditioning

First use the unthinned population of SEED71qt. Draw parity b fair, then take each coordinate independently from \(\mathrm{Bin}(16,1/2)\) conditioned on parity b. Write \(\pi_b\) for the one-coordinate law. Trimming in that note has no effect since \((q_i-8)^2\le64\) on the whole grid. In calculations with a single vector q we use i for a rail coordinate instead of a label.

Transform the whole field by \(g_q\) as in SEED71qt §1. It then has the original Wilson law independent of the shift. Keep the enlarged reading
\[
     H=(D,U'_{\rm off},\text{public seeds}),\qquad w=z'-q .
\]
It determines G by the omitted-step and gauge conditions of SEED71qs, by the same map for every label. In particular the original raw phases follow from D and w. The transformed sign \(S'\) is known at H and \(S=(-1)^bS'\). We will bound correlations involving q at fixed \((H,w)\), without disclosing q at that conditioning.

Let \(P_H(z)\) be the conditional mass of \(z'\) at H and let \(V(z)\) be the Wilson log weight in those coordinates. Thus
\[
       P_H(z)=e^{V(z)}/\sum_{z'}e^{V(z')}.
\]
At fixed \((H,w)\) the population posterior on \((b,q)\) has weights proportional to
\[
                \tfrac12 \pi_b^{\otimes M}(q)\,P_H(w+q).          \tag{3}
\]
The integer lift for each q is unambiguous for large s. Extend V to real phase shifts, holding fixed the axes and the other prescribed data.

### 2. Uniform local slopes under the true measure

Write
\[
  \epsilon_i=\sqrt\lambda+
      \sup_{x\in[0,16]^M}|\partial_i V(w+x)| .
\]
This variable uses \((H,w)\) only. Under the joint population law, for each fixed \(p\ge1\),
\[
                     \|\epsilon_i\|_p\le C_p\sqrt\lambda .         \tag{4}
\]
Indeed at \(z'=w+q\) the transformed field has the ordinary law. A continuous shift of the selected phases of rail i preserves full reference Haar, by the fixed-axis disintegration of SEED71qs. The second derivative of V there and everywhere is bounded in magnitude by \(6\pi^2\lambda\), since each of h links sees six faces and no two selected on that line share a face. Translation in the full integral and Taylor's inequality give
\[
      E e^{t\partial_i V(z')}\le e^{3\pi^2\lambda t^2}
                              \quad(t\in\mathbb R).
\]
This integration includes the continuous phase residue. It is not a translation in the conditional mass lattice at H.

Each face has at most two moving links, and each coupled mixed derivative per face costs at most \(\pi^2\beta/h^2\). The Hessian absolute row sum is therefore at most \(12\pi^2\lambda\). The supremum in \(\epsilon_i\) costs at most \(192\pi^2\lambda\) above the derivative magnitude at the realized \(z'\). This proves (4).

Fix the other coordinates of x anywhere in their intervals. As a function of coordinate i alone the log weight is a constant plus a sinusoid of frequency \(\pi/h\) and amplitude at most \(6\beta h\), by SEED71qs (5). For orders \(2\le l\le16\), the l-th derivative is bounded by \(C_l\lambda h^{2-l}\le C_l\epsilon_i^l\) for large s. Its first derivative is bounded by \(\epsilon_i\). Consequently on \(\epsilon_i\le1\), if \(\phi(x_i)\) is the positive weight divided by its value at \(x_i=0\), then
\[
    e^{-16}\le\phi\le e^{16},\qquad
            \sup|\phi^{(l)}|\le C_l\epsilon_i^l,\quad 1\le l\le16. \tag{5}
\]
These bounds follow by differentiating the exponential, with total derivative order l in each product.

### 3. A product comparison in two colors

At one coordinate and either starting parity b, set
\(Z_b=\int\phi\,d\pi_b\), and \(d\eta_b=\phi\,d\pi_b/Z_b\). For polynomials u of degree at most seven let \(r_i\) be the Riesz representative in their \(L^2(\eta_b)\) space of
\[
                   u\longmapsto \frac1{Z_b}\int u\phi\,d\pi_{1-b}.
\]
Both grids contain at least eight distinct points. Interpolation at eight of the starting nodes and (5) give \(\sup_{[0,16]}|u|\le C\|u\|_{\eta_b}\). The difference \(\pi_b-\pi_{1-b}\) annihilates polynomials of degree below 16 by the alternating binomial identity. Taylor expand \(\phi\) through degree eight against u, and through degree fifteen against 1. With (5) this proves
\[
   |E_{\eta_b}r_i-1|\le C\epsilon_i^{16},\qquad
   \|r_i-1\|_{\eta_b}\le C\epsilon_i^9 .                            \tag{6}
\]
In particular the centered representative has second norm at most \(C\epsilon_i^9\).

Color the rails black and white according to the parity of the sum of their three transverse coordinates. The periods are even. A plaquette of two moving links uses neighbors of opposite color. At fixed opposite-color coordinates, the weight \(P_H(w+q)\) thus factors over the active color up to a common constant. For either color change, the product \(r=\prod_i r_i\) over the active coordinates represents integration on the changed grid divided by the **starting** mass. This follows first for product tests and then by linearity for every polynomial of coordinate degrees at most seven.

Define
\[
              B_*=\sum_i\epsilon_i^{16}
                            +\left(\sum_i\epsilon_i^{18}\right)^{1/2}.
\]
On \(B_*\le1\) each \(\epsilon_i\le1\). The product mean differs from 1 by at most \(C\sum_i\epsilon_i^{16}\). The variance is
\(\prod_i E r_i^2-\prod_i(E r_i)^2\le C\sum_i\epsilon_i^{18}\)
by telescoping and (6), since the other products are bounded by \(\exp(C\sum_i(\epsilon_i^{16}+\epsilon_i^{18}))\). Thus \(\|r-1\|_2\le C B_*\) under the active starting law.

Write \(J_{ab}(g)\) for integration against black parity a and white parity b product priors times \(P_H(w+q)\), without renormalizing. Only \(J_{00},J_{11}\) are the true endpoints. Change black from \(J_{00}\) to \(J_{10}\) and white from \(J_{11}\) to \(J_{10}\). The two product estimates just proved and Cauchy over the unchanged color give
\[
 |J_{00}(g)-J_{11}(g)|
 \le C B_*\sum_{b=0,1}\sqrt{J_{bb}(1)J_{bb}(g^2)}.
\]
There is no need to estimate a norm of g under \(J_{10}\). Dividing by the true sum of endpoint masses yields, for any one polynomial g common to both parities,
\[
 |E[(-1)^b g(q)\mid H,w]|
              \le C B_*\sqrt{E[g(q)^2\mid H,w]}.                 \tag{7}
\]
For \(B_*>1\) this holds by Cauchy alone. The bound is simultaneous over the entire coordinate-degree space. Integrating \(B_*^2\) under the population output gives
\[
         E B_*^2\le C[M\lambda^9+M^2\lambda^{16}]                  \tag{8}
\]
by (4). This already proves the population version of (1), with no total degree restriction.

### 4. Coefficients in the actual tilted norm

We pass to short deterministic lists. Let \(\Phi(q)\) contain the monomials in \(q_i/16\) of total degree at most d and coordinate degrees at most seven, including 1. Their number N is at most \((C M)^d\) for \(d\ge1\). On \(B_*\le1\), writing \(g=c\cdot\Phi\), the population posterior obeys
\[
          |c|_1\le (C M)^d\sqrt{E[g^2\mid H,w]}.                 \tag{9}
\]

To see this choose the more probable common parity in (3). In its conditional posterior every one-site conditional probability within that parity is bounded below by a numerical constant \(c_0>0\), by (5) and the fixed grid. Conditional on all coordinates outside any set T, each assigned tuple on T of that parity has mass at least \(c_0^{|T|}\), by successive conditioning. With x drawn from this posterior at the chosen parity, use the polynomial identity
\[
       g(z)=\sum_{|J|\le d}\sum_{T\subseteq J}
                    (-1)^{|J|-|T|} g(z_T,x_{T^c}).
\]
The full subset expansion equals g by cancellation, and every difference on more than d variables vanishes monomial by monomial. Interpolate \(g(z_T,x_{T^c})\) at eight fixed nodes per variable of the chosen parity. Its coefficient first norm in scaled monomials is at most \(C^{|T|}\) times its maximal absolute grid value, by the tensor Lagrange formula. That maximum at fixed \(x_{T^c}\) is at most \(c_0^{-|T|/2}\) times the conditional second norm of g. Average over x and sum. The parity weight is at least half, and
\(\sum_{j\le d}\binom Mj(1+C/\sqrt{c_0})^j\le (C'M)^d\).
This proves (9).

### 5. Selecting the lists and preserving the fitted norm

Use as reference \(\mu_0(dH,w)=\mathcal L(H)(dH)P_H(w+q^0)\) with each \(q_i^0=8\). For each q put \(r_q=P_H(w+q)/P_H(w+q^0)\). These are likelihood ratios for the enlarged reading. By SEED71qt (4), \(\int r_q^2\,d\mu_0\le e^\Lambda\) for every draw, with \(\Lambda=768\pi^2 A\). Draw K entries of each parity independently as there. At each \((H,w)\) form
\[
      T=E_{b,q} r_q\,\Phi(q)\Phi(q)^{\mathsf T},\qquad
      v=E_{b,q}(-1)^b r_q\,\Phi(q),\qquad t=T_{00},
\]
where 0 denotes the constant and these averages use the prior. Let hats denote averages over the \(2K\) draws. Then \(t\,d\mu_0\) and \(\widehat t\,d\mu_0\) are the two actual enlarged output laws. Let \(\Delta\) be the sum of absolute entry errors in the matrix and vector. Each integrand uses a factor of magnitude at most one times \(r_q\), so variance of the independent averages and Cauchy give
\[
     E_{\rm lists}\int\Delta\,d\mu_0
                  \le (N^2+N)\sqrt{e^\Lambda/K}
                  \le e^{-\Lambda/2}
\]
eventually, as \(d\log(CM)\le2A\) and \(K\ge e^{3\Lambda}\). Select lists with integrated error at most \(2e^{-\Lambda/2}\). They can simultaneously satisfy the within-group decoder bound of SEED71qu with a smaller exponent c' if needed. Its proof controls the mean error for one group of a given size, independently of the total number of groups. Minimize the sum of the two nonnegative errors divided by their respective expectation bounds.

Work on \(B_*\le1,\ \Delta\le e^{-\Lambda/4} t\). For each coefficient vector c set \(Q=c^{\mathsf T}Tc\). Equation (9) gives \(|c|_1\le e^{2A}\sqrt{Q/t}\). Hence
\[
 \begin{split}
   |c^{\mathsf T}(\widehat T-T)c|&\le e^{-\Lambda/5}Q,\\
   |c^{\mathsf T}(\widehat v-v)|&\le e^{-\Lambda/5}\sqrt{tQ},\\
   |\widehat t-t|&\le e^{-\Lambda/4}t .
 \end{split}
\]
Together with (7) these imply
\[
   |c^{\mathsf T}\widehat v|
        \le C(B_*+e^{-\Lambda/5})
                   \sqrt{\widehat t\,c^{\mathsf T}\widehat T c}.
\]
After division by \(\widehat t\) this is the signed conditional estimate with the empirical posterior norm. On the complement use Cauchy with constant one. Its empirical probability is bounded by
\[
       E_{\rm pop}B_*^2+
                  (1+e^{\Lambda/4})\int\Delta\,d\mu_0.
\]
On the good set the empirical integral of \(B_*^2\) is at most \((1+e^{-\Lambda/4})E_{\rm pop}B_*^2\). This pays every exceptional term without a minimum likelihood assumption on G.

### 6. Return to the visible posterior

For any G-measurable polynomial coefficients in the stated range, apply the last conditional inequality at \((H,w)\), multiplying by the known sign \(S'\). The same G is obtained there for all entries. Cauchy over the enlarged observation gives, in the selected empirical experiment,
\[
         |E[S g(G,q_I)]|^2
            \le C[M\lambda^9+M^2\lambda^{16}]
                               E[g(G,q_I)^2].                      \tag{10}
\]
Here (8) pays the integrated norm and \(e^{-\Lambda/5}\) is negligible on the stated family. This step bounds the test correlation before returning to G. Conditioning on the actual entry at \((H,w)\) would reveal S exactly.

At G, fit \(f_i\) by the stated span with weights \(p_i\). Measurable coefficients exist by the finite Gram pseudoinverse, setting zero on a null history. The weights can be taken exactly as in SEED71qu §4 even at singular conditional readings. Use this fitted g in (10). Its correlation with S equals its second moment by orthogonality. This proves (1). Finally giving I recovers R and conversely I is independent before masking. Thus \(E\|f\|_p^2=\Pi(C_L,Z,R)\), proving (2) by sufficiency.

## Not done / not checked

**GAP:** No decay bound is known here for the orthogonal complement in (2). A single rail already encodes common parity by a polynomial of degree sixteen. The estimates do not include that test or arbitrary functions of the groups in SEED71qu. Small norm on this fitted span does not imply small full bias. No continuum conclusion.

## Resume here

Estimate the complement in the same visible weights. In particular separate sensitivity to a single high-degree parity reading from the remaining variations within its classes.
