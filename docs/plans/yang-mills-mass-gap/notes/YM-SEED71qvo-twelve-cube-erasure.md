# YM-SEED71qvo. Erasure at the radial variance scale

## Result

Use the true one-bit Wilson experiment of SEED71qvc. At a radius \(s/4\le r\le s/2\), write \(X=X_r,\ m=m_r,\ g=m_{r-1},\ \Delta=E(g-m)^2\). Thus \(m=E[g\mid X]\). Work either at the minimizing radius or with the radius drawn uniformly on a deterministic set of at least \(c_1s\) eligible radii, independently of the field. In the latter case include r in the readings and expectations. Both choices give \(\Delta\le C_1/s\).

On each tested layer use N deterministic candidate links from the flat grid of SEED71qvm §1, with \(N\asymp s^3\) common to the radii. For a uniform independent k-subset I erase these individual readings, keeping everything else in X. Allow any further reading of X, for example every original transport product. Denote the resulting readings including I by W. Then with natural logarithms, uniformly in \(0\le k\le N\) for large s,
\[
 \boxed{\displaystyle
      E|m-E[m\mid W]|^2
         \le \frac{C}{s}\left(\exp\left(C k\sqrt{\frac{\log s}{N}}\right)-1\right).
       }                                                            \tag{1}
\]
The constants can depend on the fixed packing and radial fractions. This gives the following mean squared losses, also attainable by some deterministic masks.

* At one omitted link the cost is \(O(s^{-5/2}\sqrt{\log s})\).
* At \(k=O(\sqrt{N/\log s})\) the cost is \(O(s^{-1})\).
* At \(k=O(\sqrt N)\) the cost is \(s^{-1+o(1)}\) as an upper bound.
* At \(k\le c\sqrt{N\log s}\) for sufficiently small fixed c it is still \(O(s^{-1/2})\).

The estimate comes from the centered risk identity, a stronger local moment at the actual Wilson weights and a truncation before taking a growing moment. In particular no high moments of the original joint likelihood are assumed. SEED71qvn (8)–(9) still apply to the cost of changing the full joint law.

## Labels

**Conjectured** pending independent review. **Source-claims** for the radial setup, normalized-face comparison and previous coupling. The PI checked the twelve-cube geometry and the conditional product calculation. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R552ch-wilson-seam SEED41e-odds SEED71qvc-radial-response SEED71qvk-inward-contraction SEED71qvm-simultaneous-erasure SEED71qvn-risk-and-separation
do
    git show edc15f185:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Charge all twelve cubes

Recall the packing at time \(-r\) with the three other coordinates between \(s/4\) and \(3s/4\), spacing eight. A candidate is a positive j link. Write \(X=(A,U)\) with U the array of candidates and A all other observations. At fixed radius H denotes the full raw complement of U, which fixes A and g. At H the candidate law is a product. At any one site denote by \(t v\) the sum of the four tangential staples and by h the sum of the two normal staples. Here \(0\le t\le4\), \(|v|=1\) with a fixed choice at \(t=0\), and \(|h|\le2\). Put
\[
 b=tv+h,\qquad a=|b|,\qquad x=h\cdot v,\qquad D=a-b\cdot v .
\]
Each staple is a unit quaternion oriented so that the corresponding real plaquette pairs it with the candidate by Euclidean dot product. All four tangential staples are determined by A.

Let C be the sum of the face prices \(1-\Re U_f\) on the six incident faces and the four complementary faces of each of the twelve cubes formed with two perpendicular signed directions transverse to j. These 48 additional faces are distinct. Each cube has two end faces transverse to j, determined by the endpoint and the signed quadrant. Each of its other two complementary faces contains direction j, and specifies the displaced signed axis and the other signed axis by its position relative to the candidate. Different candidates have disjoint such sets by the spacing.

The four complementary faces bound the loop comparing the two staples of that quadrant. By the same disk multiplication and Cauchy as in SEED71qvm §2, their total price is at least one eighth the squared distance of those staples. Over all fifteen pairs of staples the sum of squared distances is \(36-a^2\). The three opposite pairs contribute at most \(12-|h|^2\), since the normal pair contributes \(4-|h|^2\). Therefore
\[
      C\ \ge\ 6-a+\frac{24-a^2+|h|^2}{8},
      \qquad D\le\frac47 C .                                         \tag{2}
\]
For the second assertion, if \(t\ge1\), SEED71qvm (2) gives \(D\le(6-a)/2\), and the six incident prices alone suffice. If \(0\le t\le1\), it suffices by the first inequality to show
\[
                   11a-7(t+x)+(t^2+2tx)/2\le36 .
\]
The expression is convex in t at fixed h and convex in h at fixed t. At \(t=0\) use \(11|h|-7x\le36\). At \(t=1\) maximize on \(|h|=2\), where it is \(11\sqrt{5+2x}-6x-13/2\). The maximum on \([-2,2]\) occurs at \(\sqrt{5+2x}=11/6\) and is less than 36. This proves (2).

### 2. A moment above \(8/3\)

Use the SEED71qvm proposal and the true conditional density against probability Haar,
\[
 P_i(u)=\frac{e^{\beta b\cdot u}}{Z(\beta a)},\qquad
 Q_i(u)=\frac{e^{K\beta v\cdot u}}{Z(K\beta)},\qquad K=6000,\qquad
 Z(y)=e^y J(y).
\]
Here \(J(y)=\int e^{-y(1-\Re u)}du\). Denote the local C of §1 by \(C_i\) and use C for constants from now on. For every original value of the candidate,
\[
              \sup_u Q_i(u)/P_i(u)\le C\exp(0.58\beta C_i).
                                                                    \tag{3}
\]
Indeed the supremum is
\[
 \frac{J(\beta a)}{J(K\beta)}
       \exp\{\beta(a+|Kv-b|-K)\},\qquad
 a+|Kv-b|-K\le(1+6/(K-6))D
\]
by rationalization as in SEED71qvm. The multiplier of \(C_i\) given by (2) is strictly below 0.58. When \(a\ge1\) the J ratio is bounded. When \(a<1\) use \(D\le2,\ C_i\ge5\) and absorb the ratio \(O_K((1+\beta)^{3/2})\) in the available exponential slack.

Write \(Y_i=Q_i(u_i)/P_i(u_i)-1\), \(B_i=\int Q_i^2/P_i\), \(p_0=27/10\). At H, \(Y_i\ge-1\) are independent with zero means and second moments \(B_i-1\). We have
\[
    E|Y_i|^{p_0}\le C,\qquad
    E\prod_{i\in D'}B_i\le C_*^{|D'|}                                \tag{4}
\]
for any deterministic subset \(D'\). In fact the conditional \(p_0\)-moment of \(1+Y_i\) is bounded by the supremum in (3) raised to \(p_0-1\), since the conditional mean is one. The coefficient \((p_0-1)0.58=0.986<1\) permits integration by normalized-face softening. Specifically, SEED41e (3) with R552ch (1) as used in SEED71qvm §2 bounds \(E\exp(\theta\beta\sum_f(1-\Re U_f))\) on any fixed set of distinct faces by \([J((1-\theta)\beta)/J(\beta)]^{\# f}\) for fixed \(0<\theta<1\). The ratio is bounded uniformly. Use at most 54 faces per candidate. For the subset bound use disjointness and \(B_i\le\sup Q_i/P_i\). All these estimates average in the original law, including the original candidates used to evaluate \(C_i\) on the right of (3).

### 3. Independent masks and a bounded truncation

First omit each candidate independently with probability q. At the omitted positions draw independently from \(Q_i\) using A. No products are required for this decoder. Relative to the joint law of H and U the resulting density after forgetting the mask is
\[
                      L=\prod_{i=1}^N(1+qY_i).
\]
Indeed at H the entire candidate law factors and the proposals use only A. The centered identity of SEED71qvn (2) holds for this independent mask as well, giving
\[
            E|m-E[m\mid W]|^2\le E[(L-1)(g-m)^2].                  \tag{5}
\]
We use only W retaining the unmasked links and A here. The interpretation at random r uses the same formulas at each fixed r, then averages. In particular \(E L=1\).

Let \(\ell=\log s\) and choose
\[
 T=\sqrt{N/\ell},\quad
 0<q\le\tfrac12\sqrt{\ell/N},\quad p=1/(qT)\ge2,\quad
 L_*=\prod_i(1+q\min(Y_i,T)).
\]

The truncated density is a nonnegative subdensity. By conditional independence its missing mass is bounded by the sum of missing masses of the factors. Thus
\[
       E(L-L_*)\le q\sum_i E(Y_i-T)_+
         \le C N q T^{1-p_0}
         \le \frac{C}{s}\,q\sqrt{N\ell}.                           \tag{6}
\]
For the last step the ratio after removing constants is
\(s(N/\ell)^{1-p_0/2}=O(s^{-1/20}\ell^{7/20})\).
This is where the strict threshold \(p_0>8/3\) enters for \(N\asymp s^3\).

For \(-1\le x\le1/p\), \(p\ge2\), Taylor gives
\((1+x)^p\le1+px+C p^2 x^2\) with an absolute C. The truncation has nonpositive conditional mean, so
\[
 E[L_*^p\mid H]\le\prod_i(1+C p^2 q^2 B_i),\qquad
 E L_*^p\le\exp(C' p^2 q^2 N).                                      \tag{7}
\]
Expand the product before applying (4), using each factor at most once. This avoids any averaging of an exponential of the \(B_i\).

For large s put \(M=C_1/s\le1\) with \(C_1\ge1\) chosen so that \(\Delta\le M\). In (5) replace the squared error by
\(D_*=(g-m)^2+M-\Delta\).
Its mean is M, it lies in \([0,5]\), and the added constant drops out. Hölder, (6) and (7) yield
\[
 \begin{split}
 E[(L-1)D_*]
  &\le 5 E(L-L_*)+
      M\big(\exp(C' p q^2N+\log(5/M)/p)-1\big) \\
  &\le \frac{C}{s}\big(\exp(C q\sqrt{N\ell})-1\big).                \tag{8}
 \end{split}
\]
Both terms inside the first exponential are \(O(q\sqrt{N\ell})\). The constant adjustment keeps the bound uniform down to \(\Delta=0\).

### 4. Exact sizes and application to the original residual

For each j let \(a_j\) be the mean risk with a uniform j-subset erased and no auxiliary reading. It is nondecreasing by coupling the subsets as initial segments of an independent uniform permutation and using projection at each deterministic nested pair. For \(1\le k\le\sqrt{N\ell}/4\) take \(q=2k/N\). The number of omissions has mean \(2k\), and the probability of at least k omissions is bounded below by an absolute constant by the second moment bound
\[
 \Pr\{\operatorname{Bin}(N,q)\ge k\}\ge k^2/(4k^2+2k).
\]
Conditional on the count the mask is uniform. The risk in (8) therefore pays at least \(a_k/6\). Adding any further reading of X can only decrease \(a_k\). This proves (1) on that range. It is immediate at \(k=0\), and beyond that range the bound by one suffices after enlarging C. The conversion uses monotonicity of the optimal risk, with no monotonicity assumption on synthetic fields.

For one site the observed operator of SEED71qvn (3) now satisfies
\[
            \langle m,\mathcal L_X m\rangle
               \le C\sqrt{N\log s}/s                                \tag{9}
\]
at the minimizing radius. One can also bound the first support moment of the true conditional Hoeffding decomposition in SEED71qvn §2 by the same quantity. Indeed each single-site conditional variance at \(H,U_{\{i\}^c}\), averaged in the original law, is at most the corresponding observed variance since H includes A. Neither use equates visible spectral degree with support size.

At the minimizing radius take a prescribed SEED71qvk space with projection P and deficit \(\alpha_r\). Use a grid disjoint from every required individual raw reading, including any exceptional accesses, and keep every required product as an additional reading. Assume the grid still has \(N\asymp s^3\) sites. For each deterministic I the full residual splits as
\[
 \|(\mathrm{Id}-P)m\|_2^2=
   \|m-E[m\mid W_I]\|_2^2+
   \|(\mathrm{Id}-P)E[m\mid W_I]\|_2^2 .
\]
If \(s\alpha_r\to\infty\), the first term is \(o(\alpha_r)\) in mask mean for
\[
 k\le c\sqrt{N/\log s}\,\log(s\alpha_r)
\]
with sufficiently small fixed c. Indeed (1) is then at most \(C\sqrt{s\alpha_r}/s\). The example with no exceptional steps and a fixed common bank using \(o(s^2/(1+\beta)^2)\) links per step at degree one in SEED71qvk §4 has the needed room. Individual links of the staggered reserved runs may belong to the grid since the full products are supplied.

## Not done / not checked

**GAP:** This pays the sparse erasure term. The second term still allows many more raw links than the comparison space. Nothing here permits repeated use of (1) after changing the inward or visible law. The full visible likelihood, physical sign and continuum gap remain open.

## Resume here

The scale \(k^2/N\) in the logarithmic joint price is sharp by SEED71qvn. The estimate above spends that price only on the part of the likelihood below a controlled cutoff. Further progress on dense omissions needs a different comparison, for example a bound on the part of the centered replacement density that survives projection against the actual inward squared error.
