# YM-SEED71qvzwa. A paired cycle estimator with cancellation at every level

## Result

Use the true fundamental SU(2) Wilson transfer T on the fixed spatial
box of SEED71qvzl, with positive integer temporal period m. One may
also use its projection onto the sector even under a spatial half
translation. Use the same sector, coupling and spatial box at every
length. Write
\[
 \lambda=\|T\|,\quad U=T/\lambda,\quad
 M_h=\operatorname{Tr}U^h,\quad
 \zeta=1-M_{2m}/M_m^2=1-e^{-K_m}
\]
in this sector. Choose an integer \(b\ge1\) with \(p=\lfloor m/b\rfloor
\ge2\). Set \(\sigma=1/M_b,\ t=\sigma M_m^{1/p}\). The estimator
below takes **p independent banks** of n independent raw cuts each,
from the probability density \(T^b(x,x)/\operatorname{Tr}T^b\). It
uses a single cyclic product of \(n\times n\) matrices and reuses each
bank on both copies. With \(0<\epsilon\le1,\ 0<\eta\le1/2\), one has
\[
  n\ge \frac{C p}{t\,\eta^2\epsilon^{b/m}}
  \quad\Longrightarrow\quad
  \Pr\{|\widehat\zeta-\zeta|>\eta\max(\zeta,\epsilon)\}\le1/8 .       \tag{1}
\]
Here C is an absolute constant. One may replace \(1/t\) by \(M_b\).
For unknown \(M_b\) a separate pilot achieves the latter row budget
up to an absolute factor, in expectation and with high constant
probability. Independent medians give higher confidence.

The gain in (1) concerns a near-zero or separated threshold test.
It is not an additive \(\eta\epsilon\) error guarantee when
\(\zeta\gg\epsilon\). A threshold on \(K_m\) corresponds to a threshold
on \(\zeta\) by the exact monotone formula above.

## Labels

**Conjectured** pending independent review. **Source-claims** for
the Wilson transfer conventions and any supplied bound on \(M_b\).
The proof uses the cycle comparison of SEED71qvzw but pairs
the two possible connections at every level. It assumes exact iid
samples and exact entries at the indicated cylinder lengths. There
is no claim of rapid generation of the samples, inexpensive Wilson
integrals, or a physical upper bound.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71qvzw-independent-cycle-matrices SEED71qvzl-short-cylinder SEED71qvzu-two-cut-window R354-square-pressure R404-frequency-ceiling
do
    git show 675d447a2:"$N/YM-$f.md" | grep -n '^#'
done
~~~

This extends SEED71qvzw by antisymmetrizing at every position. The
paired estimator, conditional tensor moments and control example were
derived in an independent paper calculation. A second review sharpened
the exponent by counting occupied positions.

### 1. The empirical product and the correction for reuse

Use the real slice Hilbert space. Define unit vectors V(x) by the
Gram kernel
\[
 \langle V(x),V(y)\rangle=
       \frac{T^b(x,y)}{\sqrt{T^b(x,x)T^b(y,y)}} .
\]
In an eigenbasis of the continuous positive transfer, take coordinates
\(\lambda_i^{b/2}\psi_i(x)/\sqrt{T^b(x,x)}\) for its positive
eigenvalues and corresponding real Haar-orthonormal eigenfunctions.
The positive continuous kernel expansion on the diagonal gives norm
one, including at odd b. Equivalently one may use the Gram feature
of the half transfer. For \(Y=|V\rangle\langle V|\) and a cut drawn
from the stated density,
\[
             A=E Y=\sigma U^b,\qquad \operatorname{Tr} A=1.
\]
Let \(e_i\ge0\) be integers with \(\sum_{i=1}^p e_i=m-pb\), for example
distribute the remainder as evenly as possible. Write \(L_i=U^{e_i}\).
In level i use vectors \(V_{ia}\), \(1\le a\le n\), and put
\[
 G_i(a,c)=\langle V_{ia},L_i V_{i+1,c}\rangle,\qquad
 C_n=(G_1/n)(G_2/n)\cdots(G_p/n),\qquad
 \widehat H=\operatorname{Tr} C_n ,
\]
with level \(p+1=1\). Include the last closing matrix even at \(p=2\).
The entries are strictly positive. In practice use
\(T^{b+e_i}(x,y)/\sqrt{T^b(x,x)T^b(y,y)}\), omitting the global
factor \(\lambda^{-e_i}\) per level. The common scale cancels from
the estimate
\[
 \widehat D=\left(\frac n{n-1}\right)^p
       \big[(\operatorname{Tr}C_n)^2-\operatorname{Tr}(C_n^2)\big],
 \qquad
 \widehat\zeta=\widehat D/\widehat H^2,\qquad n\ge2.                 \tag{2}
\]
One may clip the final answer to \([0,1]\). We use the normalized
entries in the proof. Individual determinants and \(\widehat D\)
need not be nonnegative.

To verify the correction, choose **ordered distinct** indices
\((a_i,c_i)\) uniformly from each bank, independently across levels.
For the resulting two vectors \(v_{i0},v_{i1}\) at each level set
\[
 g=2^{1-p}\prod_{i=1}^p
    \det\big[\langle v_{i\alpha},L_i v_{i+1,\delta}\rangle
                                                \big]_{\alpha,\delta=0,1}.
                                                                    \tag{3}
\]
It is symmetric in the two vectors within each bank since interchanging
them changes one incoming and one outgoing sign. If the indices are
chosen with replacement instead, the function vanishes whenever any
two within a bank coincide. Its with-replacement average is
\(2\operatorname{Tr}(\bigwedge^2 C_n)=(\operatorname{Tr}C_n)^2-
\operatorname{Tr}(C_n^2)\). For instance, in the sum over the ordered
pairs discard repeats and use increasing pairs at price \(2^p\).
Cauchy–Binet then gives this exterior trace. Conditioning on distinct
indices gives exactly \(\widehat D\) in (2).

Unconditionally those distinct indices give two independent draws
at every level. In the determinant expansion each even choice of
successor swaps yields two cycles of length m, each odd choice gives
one cycle of length \(2m\). The physical lengths include the extra
powers. Each integrated vector inserts \(A=\sigma U^b\), so
\[
     H=E\widehat H=\sigma^p M_m=t^p,\qquad
     E g=E\widehat D=H^2\zeta,\qquad E|g|\le 2H^2 .                 \tag{4}
\]
The last inequality uses positivity of the original entries before
subtraction. Direct evaluation of (2) needs no matrix of size \(n^2\)
on a side.

### 2. Overlap accounting and the ordinary denominator

To compute the second moment of either bank average, take two
independent choices of its indices given the banks. Distinct sampled
variables are independent before conditioning on their values. For
the one-copy average with j shared positions, \(j\ge1\), integrate
the other positions of the first tuple. The j pins split the cycle
into matrix elements of nonnegative powers of U between unit vectors,
with factor \(\sigma^{p-j}\). The result is nonnegative and at most
\(\sigma^{p-j}\le H/t^j\). The unconditioned mean of that conditional
mean is H. Thus the second moment at that overlap is at most
\(H^2/t^j\). Counting subsets of shared positions gives
\[
       \operatorname{Var}(\widehat H)/H^2
                           \le(1+1/(nt))^p-1.                     \tag{5}
\]
The case with no shared position has zero covariance.

For (3) specify a set S of j of the \(2p\) slots of the first tuple
whose indices occur in the second tuple. A specified single slot in
one bank is hit with probability \(2/n\). Both specified slots are
hit with probability \(2/[n(n-1)]\le(2/n)^2\). By independence across
banks the probability of any prescribed exact overlap S is at most
\((2/n)^j\). On that overlap, condition on the common vectors. The
two conditional averages coincide by the within-bank symmetry, even
if some of the common indices appear in reversed positions. Hence
the second moment there is \(E|E[g\mid S]|^2\), with conditioning on
the vectors in S. The event defining S depends only on the index
draws and leaves their vector law unchanged. Let k be the number of levels with a pin, so \(1\le k\le\min(j,p)\) at nonempty overlap. We will prove
\[
    E|E[g\mid S]|^2
       \le 64\,9^k H^4 t^{-j}\zeta^{\,2-kb/m},
                         \qquad 1\le j\le2p .                      \tag{6}
\]
The rank-one case
has identically zero determinants.

For \(\zeta\ge1/2\) the preceding elementary cycle bound already
suffices. In a signed expansion term, each cycle with a pin has its
unpinned factors integrated with norm cost \(\sigma\) per unpinned
slot. A whole untouched cycle contributes one extra \(M_m\), and can
occur only for \(j\le p\). Thus each conditional term before its
scalar coefficient has absolute value at most \(H^2/t^j\).
The sum of absolute coefficients is two. Apply (4) once more to
get \(E|E[g\mid S]|^2\le4H^4/t^j\). This proves (6) in this range.

### 3. Collapse the unoccupied levels before expanding

Suppose \(0<\zeta\le1/2\), and set \(s_*=M_m-1\).
The largest probability in the list \(u_i^m/M_m\), \(u_i=\lambda_i/\lambda\),
is \(1/M_m\). The sum of their squares is at most this maximum.
Consequently
\[
        u_2^m\le s_*\le\zeta/(1-\zeta)\le2\zeta\le1,\qquad
        M_{2m}-1\le s_*^2 .                                        \tag{7}
\]
Write \(\Pi\) for the rank-one Perron projection and \(Q=I-\Pi\) on
the positive spectral space. Let \(P=(I-\mathsf S)/2\) on the tensor
square, where \(\mathsf S\) flips the copies. In that space (3) is
twice the trace of the product, in level order, of
\[
                  (Y_{i0}\otimes Y_{i1})(L_i\otimes L_i) P .
\]
Indeed putting the adjacent P's next to the two rank-one vectors
gives one half of each determinant. Integrate unpinned slots by
replacing Y by \(\sigma U^b\). Factor out \(\sigma^{2p-j}\).
At a level with neither slot pinned the remaining identical powers
on the two legs commute with P, so such levels can be collapsed using
\(P^2=P\). If k levels have at least one pin, \(1\le k\le j\), the
conditional mean is
\[
 2\sigma^{2p-j}\operatorname{Tr}
   \prod_{i=1}^k (Z_{i0}\otimes Z_{i1})(U^{d_i}\otimes U^{d_i})P,     \tag{8}
\]
where a pinned Z is Y, a free Z is \(U^b\), and the d's contain all
extra steps and the b steps of each collapsed level in its interval.
In particular \(\sum_i d_i=m-kb\).

In each interval use \(U^{d_i}=\Pi+Q U^{d_i}\) on each leg. This
includes \(d_i=0\). The \(\Pi\otimes\Pi\) term vanishes against P.
Expand the remaining three choices and the two choices in P. There
are at most \(6^k\) terms with coefficient of absolute value \(2^{-k}\)
inside the trace. Each is a product of traces along one double cycle
or two single cycles. This follows also by moving every flip through
the factors, exchanging the two arms, and using
\(\operatorname{Tr}[(A_1\otimes A_2)\mathsf S]=\operatorname{Tr}(A_1A_2)\).

At a free Z, the incident gap types must agree, since \(\Pi U^b Q=0\).
Merge the incident intervals there, adding b to their common type.
Call a leg of type \(Q U^d\) excited and one of type \(\Pi\) a top leg.
For a cycle with h pins of length \(L=m\) or \(2m\) the merged gap
lengths \(d'_i\) satisfy \(\sum_{i=1}^h(d'_i+b)=L\). A cycle with no
pins contributes one in the top case or \(M_m-1\) in the excited
case. Such an unpinned cycle can occur only in the two-cycle case.

### 4. Second moments of a single expanded term

The pin variables in the two cycles, if there are two, are distinct
independent draws. Set
\[
        X=E(Y\otimes Y),\qquad 0\preceq X\preceq\sigma U^b\otimes I,
        \qquad \operatorname{Tr}[X(C\otimes I)]=\sigma\operatorname{Tr}(U^b C).
                                                                    \tag{9}
\]
This uses \(0\preceq Y\preceq I\) and \(\operatorname{Tr}Y=1\).
For a cycle with h pins, square its real trace and integrate. One
gets the trace of an alternating product of h copies of X and the
tensor squares of the intervening gap operators.

**A cycle containing a top gap.** Put
\(P_0=\Pi\otimes\Pi,\ P_1=Q\otimes Q\). Then
\[
    \|P_a X P_c\|\le \sigma u_2^{b(a+c)/2},
                                     \qquad a,c\in\{0,1\}.
\]
Indeed (9) bounds both diagonal compressions and positivity gives the
geometric mean bound on the off-diagonal ones. A top squared gap has
rank one, so after cyclically starting the trace there, operator norms
bound the entire trace. A squared excited gap costs \(u_2^{2d'_i}\).
If the total length in excited gaps is D and their number is h' then
the second moment is at most
\[
                       \sigma^h u_2^{2D+b h'} .                     \tag{10}
\]
This includes a cycle with only top gaps.

**A cycle having only excited gaps.** In this case one needs a trace
estimate instead of the rank-one argument. For each gap write
\(d=d'_i,\ q=L/(d+b)\ge1\). These exponents obey \(\sum_i1/q_i=1\).
Cyclically split X into square roots. By Schatten Hölder it suffices
to bound the q-norm of
\[
          X^{1/2}(Q U^d\otimes Q U^d)X^{1/2}.
\]
Bound the second factor in the tensor product by \(u_2^d I\).
The resulting norm after removing \(u_2^d\) is that of
\[
   B=C^{1/2} X C^{1/2}\preceq\sigma E,\qquad
   C=Q U^d\otimes I,\quad E=Q U^{d+b}\otimes I ,
\]
by equality of nonzero spectra of the two square-root products. For
all real \(q\ge1\),
\[
       \operatorname{Tr} B^q
          \le \sigma^{q-1}\operatorname{Tr}(B E^{q-1})
          = \sigma^q (M_L-1).
\]
For a direct proof of the inequality, \(B^{1/2}=\sqrt\sigma E^{1/2}J\)
for a contraction J. Indeed send \(\sqrt\sigma E^{1/2}x\) to
\(B^{1/2}x\) on its range and take the adjoint of the continuous
extension by zero on the orthogonal complement. In an eigenbasis of
\(B=\sigma J^*EJ\), apply scalar Jensen to the spectral measure of E
on \(Jx\), filling the missing mass at zero. Summing gives
\(\operatorname{Tr} B^q\le\sigma^q\operatorname{Tr}(J^*E^qJ)\),
as claimed. The equality above follows from (9) and \(q(d+b)=L\).
All the finite traces use X or B, so E need not itself be trace
class. Multiplication over gaps gives the second moment bound
\[
                      \sigma^h (M_L-1)u_2^{L-hb}.                   \tag{11}
\]

**Counting the excited lengths.** If any cycle has only excited gaps,
(11) and (7), or the squared unpinned excited trace, give a bound
\(\sigma^j s_*^{\,2-kb/m}\) for the product of the cycle second moments.
Indeed for \(L=m\) the excited factor after \(\sigma^h\) costs at most
\(s_*^{2-hb/m}\), and for \(L=2m\) at most \(s_*^{4-hb/m}\).
In the two-cycle case each cycle visits each level once, hence
\(h\le k\). For the double cycle \(h=j\le2k\), so
\(4-hb/m\ge 2-kb/m\). All other cycles cost at most \(\sigma^h\).

Otherwise all cycles have a top gap. Each of the k original occupied
levels had at least one excited outgoing leg in (8). Choose one such
leg per level. Its original \(d_i\) contributes \(2d_i\) in (10).
If its tail slot is pinned it starts an excited merged gap, contributing
b through \(b h'\). Different such pinned slots start distinct gaps.
If its tail slot is free the merger adds b to an excited length,
contributing \(2b\). All these charges are disjoint. Thus the combined
power of \(u_2\) is at least
\[
                   2\sum_i d_i+kb=2m-kb .
\]
Using (7) again bounds the product of second moments by
\(\sigma^j s_*^{\,2-kb/m}\).

Finally use the triangle inequality in second norm in (8). The total
absolute coefficient there, including the factor 2, is at most
\(2\cdot3^k \sigma^{2p-j}\). Thus
\[
  E|E[g\mid S]|^2\le 4\cdot9^k \sigma^{4p-j}s_*^{\,2-kb/m}.
\]
Divide by \(H^4=\sigma^{4p} M_m^4\), use
\(\sigma^{-j}=t^{-j}M_m^{j/p}\), and apply (7).
This proves (6) with room in the constant.

### 5. Variance, the ratio, and an adaptive pilot

When a level is occupied, the choices of a single shared slot contribute
at most \(4/(nt)\) in total. A double hit costs at most \(4/(n^2t^2)\).
Thus by §2 and (6), with \(z=\max(\zeta,\epsilon)\) and \(nt\ge1\),
\[
 \frac{\operatorname{Var}(\widehat D)}{H^4}
     \le64\sum_{k=1}^{p}{p\choose k}
           \left(\frac{36}{nt}+\frac{36}{n^2t^2}\right)^k
           \zeta^{2-kb/m}
     \le64z^2\left[\exp\left(\frac{72p}{nt z^{b/m}}\right)-1\right]. \tag{12}
\]
Here \(2-kb/m\ge1\) through the last overlap. Together with (5) this
gives (1) by Chebyshev. More explicitly, require
\(|\widehat H/H-1|\le\eta/8\) and
\(|\widehat D/H^2-\zeta|\le\eta z/4\). Their conjunction gives
\(|\widehat D/\widehat H^2-\zeta|\le\eta z\) for \(\eta\le1/2\).
For example \(C=2^{24}\) suffices. Using \(e^x-1\le2x\) for
\(0\le x\le1\), the two failure bounds are \(128/C\) and \(147456/C\).

For an optional pilot use \(q=\lceil m/b\rceil\) fresh independent
banks with zero extra steps. Its ordinary cycle has mean
\(t_0^q\) with \(t_0=\sigma M_{qb}^{1/q}\), so
\(\sigma\le t_0\le t\). All inputs here are normalized b-step Gram
entries with no unknown scale. Double the pilot bank size n starting
at two, using independent pilots at successive sizes, until the
ordinary average exceeds \((C_0 q/n)^q\). For \(nt_0<C_0 q/4\), the
summed probability of any stop is at most
\(\sum_{\rm such\ n}(nt_0/(C_0 q))^q\le4^{-q}/(1-2^{-q})\).
For an arbitrarily small fixed error one may increase four to a
larger fixed constant. For example eight gives at most \(1/48\) even at \(q=2\). At \(nt_0\ge2C_0 q\) the chance of failing
to stop is at most \(1/32\) by (5) at large enough \(C_0\).
Hence the expected total pilot bank sizes are \(O(q/t_0)\), by a
geometric sum before that point and the independent continuation
bound afterward. With high constant probability the stopping size
is at least a fixed multiple of \(q/t_0\). Inflate it by an absolute
constant times \(\eta^{-2}\epsilon^{-b/m}\) for the main experiment
and use independent new banks. Taking the early-stop error and the
main Chebyshev errors smaller than \(1/32\) each retains (1) with
an adjusted C and expected bank size \(O(p M_b\eta^{-2}\epsilon^{-b/m})\).
Independent repetitions and the median give exponentially small
failure in the repetition count by the elementary binomial bound.

### 6. A finite lower control for this estimator

Fix \(p\ge2\), let \(m=pb\), and take \(\epsilon\downarrow0\).
For a parameter \(M\ge3\), put \(r=\epsilon^{1/p}\),
\(a=(M-1-r)/d\), and start from the diagonal matrix on \(d+2\)
states with entries \(1,r^{1/b},a^{1/b},\ldots,a^{1/b}\).
Use counting reference and perturb the matrix by a sufficiently
small positive multiple of the all-ones matrix to obtain a strictly
positive, positive definite transfer. This is a control outside
the Wilson family.

Suppose \(n/M\to\infty\) and \(nr/M\to0\). Take d so large that
\((pn)^2/d=o(1)\) and \(M^p/d^{p-1}=o(\epsilon)\).
Before perturbation \(M_b=M,\ M_m=1+\epsilon+o(\epsilon)\),
\(M_{2m}=1+o(\epsilon)\) and \(\zeta=2\epsilon+o(\epsilon)\).
With probability tending to one the first atom occurs in every
bank, the second atom occurs in none and there are no repeated
tail labels. Indeed the first two failure probabilities are at most
\(p e^{-n/M}\) and \(pnr/M\), and a union bound over tail pairs
pays \(O((pn)^2/d)\). The Gram matrices then connect only the
first atom across banks. Their product has positive trace and
rank one, so (2) vanishes. For each finite instance the selected
configurations form a finite set with positive denominators.
By continuity the perturbation can preserve these probability and
thermal asymptotics and keep (2) at \(o(\epsilon)\) on that event.
Thus the scale \(M_b\epsilon^{-1/p}\) in (1) matters already at
fixed p for this empirical rule. This is not a lower bound on
different estimators or on the Wilson transfer.

### 7. Limits of the comparison

The real-valued estimate (2) involves a small difference. A deterministic
entry budget is available if the products themselves are evaluated
exactly. If every positive entry has log error at most \(\delta\),
the ratio \(\operatorname{Tr}(C_n^2)/(\operatorname{Tr} C_n)^2\)
has log error at most \(4p\delta\), by positivity of both sums.
Writing \(c_n=(n/(n-1))^p\), the change in (2) is at most
\((c_n+|\widehat\zeta|)(e^{4p\delta}-1)\). Under (1) with half
the error tolerance the successful event has \(|\widehat\zeta|\le2\)
and \(c_n\le e\). Thus \(\delta\le\eta\epsilon/(100p)\) suffices for
the other half of the budget. A directed implementation would still
have to supply these enclosures and control the final arithmetic.

## Not done

**GAP.** The proof uses one fixed spatial box and
coupling and the exact b-period marginal throughout. R354 (2) and R404
(3), on their respective hypotheses and periods, give possible ordinary
upper inputs for \(\log M_b\le K_b\). The determinant sampling of the
SEED71qvzl powered-certificate companion instead draws an entire tuple
against a determinant law and forms a positive Nyström compression.
The independent samples at each level give the signed average over all connections without an inverse Gram matrix. No physical smallness of \(\zeta\) follows
from the sampling guarantee.
