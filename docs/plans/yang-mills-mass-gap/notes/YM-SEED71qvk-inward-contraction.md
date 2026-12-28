# YM-SEED71qvk. A contraction for the inward projection with raw links and transports

## Result

Use the original radial predictions of SEED71qvc,
\[
       u_r=E m_r^2,\qquad \Delta_r=u_{r-1}-u_r .
\]
At **each** radius in \([s/4,s/2]\), take the tests of SEED71qvj and additionally allow arbitrary coefficient dependence on transport readings Y satisfying the freshness conditions below. Write P for projection onto this enlarged closed span at radius r. Then
\[
  \boxed{\displaystyle
       \|P m_r\|_2^2\le (1-\alpha_r)u_{r-1},\qquad
       \alpha_r=(1-\tau_r)\exp(-2 F_r).}                            \tag{1}
\]
Here \(\tau_r\) is the Bernoulli tail in SEED71qvj and, with \(a=(1+6\beta)^{-1}\),
\[
        F_r=\sum_i f(e^{-2a l_i}),\qquad
        f(x)=(1+x)/(1-x)^3-1 .
\]
The lengths \(l_i\) count links fresh for transport i. Take \(F_r=0\) for no transports. The price in (1) multiplies the **deficit**. It need not vanish. The sign being projected is the actual inward conditional prediction, and neither the squared norm nor the error uses a product approximation of the visible law.

At the minimizing radius \(\Delta_r\le C/s\), put \(R_r=\|(I-P)m_r\|_2^2\). If \(\alpha_r>0\),
\[
    E m_f^2\le u_r\le
          \frac{(1-\alpha_r)\Delta_r+R_r}{\alpha_r}.                \tag{2}
\]
Thus \(s\alpha_r\to\infty\) and \(R_r=o(\alpha_r)\) suffice. A version using the accumulated losses is in §4.

## Labels

**Conjectured** pending independent review. **Source-claims** for the true reverse martingale, one-run Fourier estimates and conditional polynomial deficit. The PI suggested using the inward projection and checking the sharpness of a uniform one-layer estimate. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71qvc-radial-response SEED71qvi-fresh-runs SEED71qvj-layer-polynomials
do
    git show b4500a4a3:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Reading and subspace

Use a deterministic list I of active j steps. As in SEED71qvj, \(L_t\) contains all radial rails at step t, A the rest of \(X_r\). At each t choose a deterministic set of available links \(C_t\subseteq L_t\). Write \(C=(C_t)_t\). Start with the following subspace of functions of \((A,C)\).

* Per t designate a common subset of \(C_t\) with at most \(n_t\) links, allowed to depend measurably on A. Take total degree at most \(d_t\) in these links for that layer. Use no other link of the layer in that term unless it is exceptional.
* In each term up to b exceptional layers may enter arbitrarily through their \(C_t\). Take arbitrary coefficients in A. Use bounded measurable coefficients and take the closed linear span. Exception sets can vary between terms.

For positive \(d_t,n_t\) take
\[
   \delta_t=\left(\frac{c}{(1+\beta)^2 n_t}\right)^{\lceil d_t/2\rceil},
   \qquad \tau_r=\Pr\left(\sum_{t\in I}\mathrm{Bern}(\delta_t)\le b\right)
\]
with independent bits as in SEED71qvj (1). If a good slot must be constant take \(\delta_t=1\), since its odd projection is zero.

Now add any list \(Y_1,\ldots,Y_m\) of observed transports as in SEED71qvi §2. At row i reserve \(l_i\) distinct longitudinal links in \(\bigcup_{t\in I}(L_t\setminus C_t)\), each used just once in that product, no two on a common plaquette within that row. Their raw complement must determine all previous products and all other factors of that product. The choices of reserved links are deterministic. Assume \(a l_i\ge4\). Neither good nor exceptional raw coefficients may access reserved links individually. Add arbitrary joint dependence of all coefficients on Y and again take the closed linear span, giving the space for P. These choices keep the same raw subsets across the Y values. In particular each whole rail product may be supplied even when some of its links are already raw inputs.

### 2. A deficit with the original inward function

Let \(g=m_{r-1}\). The true identity \(m_r=E[g\mid X_r]\) holds for every radius here. Recall its proof. At fixed P and the raw layer r, no remaining plaquette meets both the strictly inner and the strictly outer regions. The additional chart inputs are inside. Thus \(m_r\) is the true conditional projection onto B and all distances at least r. This gives the identity by tower and then projection onto \(X_r\). The center step acting on the full field fixes B and reverses g, by the same joint symmetry that reverses S.

Let H be the full raw complement of \(\bigcup_{t\in I} L_t\). It determines g and A, since \(m_{r-1}\) reads B and a distinct raw layer. For any raw-class G as above,
\[
           |E[gG]|^2 \le \tau_r u_{r-1}\, E[G^2].
\]
Indeed first replace G by its signed average under the layer flips in this pairing. Its norm cannot increase. Then fix H. At this conditioning g is constant. SEED71qvj §3 bounds the conditional pairing with 1 by \(\sqrt{\tau_r}\) times the conditional norm. Cauchy after multiplication by g and averaging proves the claim.

In particular
\[
                  E|g-G|^2\ge(1-\tau_r)u_{r-1}.                    \tag{3}
\]

### 3. Transports and the inverse likelihood

Given \(H,C,Y_{<i}\), write \(p_i\) for the conditional density of \(Y_i\) against probability Haar. The full raw complement of the links reserved at i determines this history. Mixing (2) of SEED71qvi into it gives
\[
        p_i\ge 1-f(e^{-a l_i})\ge 1/2,\qquad
                     \int(p_i-1)^2\le f(e^{-2a l_i}).
\]
By the exact identity \(1/p_i=2-p_i+(p_i-1)^2/p_i\), we obtain
\(\int p_i^{-1}\le 1+2 f(e^{-2a l_i})\).
Hence the density \(L\) of all Y given \(H,C\) against product Haar \(\xi\) satisfies
\[
               \int L^{-1}d\xi \le e^{2 F_r}.                      \tag{4}
\]
Integrate the last row first and work backward. The positive lower bounds also give equivalence of the true and Haar histories at each finite prefix. Nothing requires the conditional products to be independent.

For an enlarged test \(G(A,C,Y)\) in the generating span put
\(\overline G(A,C)=\int G(A,C,y)d\xi(y)\). It belongs to the raw class by the common supports. At fixed \(H,C\) the function g is fixed, so by (4)
\[
 |g-\overline G|^2
  \le \left(\int L^{-1}d\xi\right)
       E[|g-G|^2\mid H,C] .
\]
No oddness at fixed Y has been assumed. It suffices to antisymmetrize the Haar average in the global pairing of §2, since a physical flip can also change Y.

Apply (3) to \(\overline G\), obtaining
\(E|g-G|^2\ge e^{-2F_r}(1-\tau_r)u_{r-1}\).
This persists under closure by continuity of the distance. Taking the infimum gives (1) since \(P g=P m_r\). Rearranging using \(u_r=\|P m_r\|_2^2+R_r\) proves (2).

### 4. Accumulated form and useful sizes

For consecutive eligible radii \(i,\ldots,j\), the same reasoning gives
\[
 E m_f^2\le u_j\le
   u_{i-1}\prod_{r=i}^j(1-\alpha_r)
              +\sum_{r=i}^j R_r \prod_{k=r+1}^j(1-\alpha_k).       \tag{5}
\]
Indeed the target D lies beyond all these radii, and each inequality uses the original \(m_{r-1}\). There is no reset of the input norm when the approximation spaces change. To skip a radius use monotonicity with \(\alpha_r=R_r=0\).

For a concrete simultaneous choice take all s steps and \(b=0\). Reserve \(l=\lceil 2(1+6\beta)\log s\rceil\) positions per rail. Stagger them across rails so each step retains at least \(M/2\) available links. For instance alternate two disjoint length-l intervals between two equal groups of rails, up to rounding. Here M is even by the difference of cubes in SEED71qvc and \(2l\le s\) eventually on the physical family. Allow all M products over the **whole** arc plus a common bank of up to n available raw links on each step. No step needs to be omitted from the raw reading. Then \(F_r=O(s^{-2})\) and
\[
     \alpha_r\ge c'\min\{1,s[c/((1+\beta)^2 n)]^{\lceil d/2\rceil}\}
\]
at uniform degree d. For \(d=1\), the condition for \(s\alpha_r\to\infty\) is met even at \(n=o(s^2/(1+\beta)^2)\), a larger range than a direct requirement that the Bernoulli tail tend to zero. For fixed d one can similarly take \(n=o(s^{2/\lceil d/2\rceil}/(1+\beta)^2)\). The threshold for the actual squared approximation error in (2) remains \(\alpha_r\), which can be small.

There is also a converse diagnostic. If \(u_r\ge u_*>0\), then
\[
                  R_r \ge \alpha_r u_*-\Delta_r .
\]
For example, a signal bounded below at the terminal D forces this much energy outside every such bank at each eligible radius with sufficiently small loss. At \(n\asymp s^2\) even the linear general estimate has \(s\alpha_r=O((1+\beta)^{-2})\) in the example, which is insufficient.

### 5. Limit of the one-layer variance estimate

As a local calibration take independent quaternions with density proportional to \(e^{\beta\Re U}\). Put \(t=n^{-1}\sum_i\Re U_i\) and \(\mu=E t\ge1/2\) for sufficiently large \(\beta\). At fixed \(k\ge1\), let
\[
          Q(t)=\frac{\int_0^{t/\mu}(1-y^2)^{k-1}dy}
                         {\int_0^1(1-y^2)^{k-1}dy} .
\]
This is odd of degree \(2k-1\), with value 1 at \(\mu\) and derivatives through order \(k-1\) vanishing there. The exponential cap estimate in SEED71qvj §1 implies \(E|\Re U_i-\mu|^p\le C_p\beta^{-p}\). Expand the centered \(2k\)-th moment of the sum. Only index patterns using at most k distinct indices remain, by independence and centering. Hence \(E|t-\mu|^{2k}\le C_k(\beta^2 n)^{-k}\). Taylor on \([-1,1]\) gives
\[
               \frac{\operatorname{Var} Q(t)}{E Q(t)^2}
                       \le C_k(\beta^2 n)^{-k}
\]
for large \(\beta\), since the denominator tends to one. This tests the local exponent of SEED71qvj under product tilts. It is not an example of the full radial signed predictor.

## Not done / not checked

**GAP:** Equations (2) and (5) still need actual upper estimates for the unprojected residuals. The conditional comparison uses one common raw list at each radius. In particular it gives no conclusion for overlapping exceptional readings that use the reserved links. No mass gap follows.

## Resume here

Test whether the conditional dependence of the inward prediction on the individual raw links, after retaining transport readings, permits an estimate of the residual at the deficit scale.
