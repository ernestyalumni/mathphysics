# YM-SEED71qvzxpr. Exact thermal labels, excited events and signed-sector samples

## Result

Use the ordinary Wilson transfer T of PQ with rational \(t=\beta\ge1\), \(V=(2m)^3\), eigenvalues \(\lambda_i\) in descending order with multiplicity, and
\[
      Z_j=\operatorname{Tr}T^j,\qquad M_j=Z_j/\lambda_1^j,\qquad
      S_m=M_m-1,\qquad H=Z_{2m}/Z_m^2,\qquad \zeta=1-H .
\]
Here m is a finite integer. We can sample the **exact discrete distribution on the sorted spectral labels of the continuous transfer**,
\[
                  \Pr\{I=i\}=p_i=\lambda_i^m/Z_m,\qquad i\ge1 .    \tag{1}
\]
No truncation or minimum-level-spacing promise occurs in the output law. A label gives the index including repetitions. It does not give a vector in a degenerate eigenspace.

For \(2\le h<b\le m,\ F=\log M_h\), the expected bit cost including preprocessing is bounded by a polynomial in \(m,t,\operatorname{bits}(t)\) times
\[
                 \exp\{C[b m^2\log(2+m(1+t))+F]\}.                 \tag{2}
\]
In particular one may read off two distinct exact Bernoulli probabilities from independent labels I and J,
\[
 \Pr\{I>1\}=\frac{S_m}{1+S_m},\qquad
 \Pr\{I\ne J\}=\zeta .
\]
The sufficient excited-weight condition \(S_m\le .030\) is equivalent to the first probability at most \(3/103\). The condition \(H\ge17/18\) is equivalent to the second probability at most \(1/18\). Repeated independent labels until the first 1 give an **unbiased** count of \(S_m\) by the number of preceding failures, with variance \(S_m(1+S_m)\). The mean number of trials is \(M_m\le M_h\), absorbed in (2).

Sections 4–6 give a field realization of the second probability for even m, including the signed two-cut law of OW. They also sharpen the expected cost of unpinned fields in PQ to (2). No size estimate of either actual probability at physical returns is proved here.

**Conjectured** paper argument. **Source-claims** are SEED71qvzx (X) for the continuous polynomial minorants and operation counts, PQ for the positive grid and correction, and OW §2 only for the optional cost of repeating until an odd event occurs. The PI independently identified the lazy Perron and collision tests. A separate reader suggested using the averaged midpoint error to remove the worst-pin cost. We give a sequential version with short forward blocks.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only a2c7a0836 "$N" | grep -E 'YM-SEED71qvzx(-|oh-|ol-|ow-|pl-|pq-)'
~~~

## 1. Lower lists

Let \(j\ge1\) denote the requested precision level and set \(\epsilon=2^{-j}\). First suppose we use a contraction width \(d\) with \(h<d\le m\). X §§1–4 and (9), at width d and precision \(\epsilon\), give a finite list \(a_i\ge0\) such that
\[
          a_i\le\lambda_i^m,\qquad
                   1-\epsilon/16\le\frac{\sum_i a_i}{Z_m}\le1 .
\]
Specifically \(a_i=\xi_i^m\) in X, appended by zeros. The ordered minorants and the mass ratio together make the lower-list conversion possible at the same precision, without paying an error per label.

Use directed lower estimates of
\[
                    (1-\epsilon/16)\frac{a_i}{\sum_k a_k} .
\]
These are componentwise at most \(p_i\). By the generalized inertia and powered-entry estimates of X §6 the scaled list can be rounded down with loss of at most \(\epsilon/2\) in sum. For example request relative bounds within \(\epsilon/32\) on the nonzero powered entries after canceling the common factor, divide lower entries by the upper sum, and round down to mesh at most \(\epsilon/(8D_j)\) for list length \(D_j\). The result is a finite dyadic lower list \(l_{i,j}\) of sum at least \(1-2^{-j}\). Exact repeated eigenvalues are harmless because inertia brackets their sorted positions. The cost bound of X (1) still applies with a changed absolute constant and polynomial factors.

Define \(L_{i,0}=0,\ L_{i,j}=\max_{1\le k\le j}l_{i,k}\), zero outside the current union of supports. They are nondecreasing in j at each i. Total remaining mass
\[
                    R_j=1-\sum_i L_{i,j}\le2^{-j}
\]
is exact rational arithmetic. At level j reached with probability \(R_{j-1}>0\), choose label i with conditional probability \((L_{i,j}-L_{i,j-1})/R_{j-1}\) or advance with probability \(R_j/R_{j-1}\). Use an exact integer ticket with binary rejection. By induction these are the claimed reach probabilities. Almost surely some label is chosen. Its unconditional probability is the telescoping limit of \(L_{i,j}\), which equals \(p_i\) since \(0\le p_i-L_{i,j}\le R_j\).

## 2. Expected bit cost of unlimited precision

Let \(C_0\) be an absolute constant large enough in the X bound, including forming the lower list and all the rational arithmetic. With \(B_j=2+\lceil t\rceil+j+\lceil\log_2(2m)\rceil\), the cost at level j is at most
\[
 \operatorname{poly}(m,B_j,\operatorname{bits}(t))
 \exp\left\{C_0\left[d m^2\log B_j+
          F+\frac{h}{d-h}(F+j+\log m)\right]\right\}.              \tag{3}
\]
Here and below exact rational ticket generation is charged in expectation. Maximum lists can be kept on a common dyadic mesh. Storing all earlier lists or recomputing them is covered by polynomial overhead in j.

Use a sufficiently large absolute integer L and take \(d=Lb\) if \(Lb\le m\). Then \(C_0 h/(d-h)\le(\log2)/4\) uniformly. The geometric tail of reaching j absorbs the linear term in j. The other precision dependence in (3) is polynomial in \(B_j\) with a degree that can grow like \(d m^2\). For any fixed \(c>0\), \(A\ge1,\ N\ge1\),
\[
       \sum_{j\ge1}e^{-cj}(A+j)^N\le C_c(A+2N/c)^N .               \tag{4}
\]
Indeed maximize \(e^{-cj/2}(A+j)^N\) and sum the remaining geometric series. Taking \(N=O(d m^2+1)\) proves (2). The schedule can alternatively use \(d=b\) when \(b/h\) is already sufficiently large.

If \(Lb>m\), at each precision use the full positive polynomial grid of X §§1–2, omitting the Schur compression. The ordered minorants and mass loss follow from X (6), the eigenvalue calculations use the full rational grid, and the cost per level is at most a polynomial times \(\exp(C V\log B_j)\). This suffices since \(V\le8L b m^2\). Formula (4) again applies. The integer L only absorbs a fixed operation-count exponent, independent of any thermal parameter. One can avoid knowing its value by running the doubling widths \(b,2b,4b,\ldots\) below m and the full grid in round-robin fashion at each level to the first completed lower list. The common lower-mass guarantee holds for whichever deterministic list finishes first, and the overhead is at most logarithmic in m in an interleaved machine model.

## 3. What the label gives

Strict positivity of the kernel implies a simple Perron state. This follows also by replacing a sign-changing real top eigenfunction by its absolute value in the Rayleigh quotient. Thus \(I>1\) tests precisely excited weight. No approximation to the Perron vector is involved. Two iid labels agree with probability \(\sum_i p_i^2=H\), with the labels of tied eigenvalues kept distinct. Conditional on disagreement, the unordered pair has probability \(2p_ip_j/\zeta\) at \(i<j\). This is the normalized spectrum of \(\bigwedge^2(T^m)\). Similarly k independent labels are distinct with probability \(k!\, e_k(p)\), where \(e_k\) is the elementary symmetric function. No dimension cutoff is needed. Repeating a test until a rare event occurs costs the reciprocal event probability in expected trial count.

For n iid draws let X count excited labels. Then \(\Pr\{X=0\}=M_m^{-n}\). In particular zero excited labels exclude \(S_m\ge s\) at one-sided error at most \((1+s)^{-n}\) in a prespecified fixed-size test. For example \(n=102\) gives less than .05 at \(s=.030\), as can be checked by the integer inequality \(103^{102}>20\cdot100^{102}\). This is a decision rule, not a reported run. General thresholds may use exact binomial tails. No finite number of such outcomes alone would prove a bound on a sequence of physical returns.

## 4. Ordinary field draws without a worst-pin error budget

We sharpen the cost for **unpinned** ordinary rings of length \(n=m\) or \(2m\). Throughout this section use the single fixed, coarse, rational grid G from PQ §1. The exact ring on it will be lifted and corrected by (3) of PQ. All products below are against its probability weights w. The estimates use
\[
 \nu=\|G\|,\quad P=G/\nu,\quad Z=\operatorname{Tr}G^d,\quad
 K=G^d/Z,\quad \sigma=\|K\|=1/M,\quad
 M=\operatorname{Tr}P^d,\quad \alpha=\operatorname{Tr}K^2 .
\]
We have \(M^{-2}\le\alpha\le M^{-1}\) and \(M\le M_h^g\le e^{O(1)} M_h\) by PQ (3). Take d as in §2, increasing the absolute multiplier L for the costs in this section. If \(Lb>m\), one can sample the full rational grid directly by exact slab summation within (2).

### 4.1. A signed enclosure

At precision level j use PQ (5) with the new stopping tolerance
\[
                 \tau_j=2^{-j}\alpha^3/(100m).
\]
Thus \(0\preceq A\preceq K\) and \(\|K-A\|\le\tau_j\). The proof of PQ (6), now using \(\log(1/\tau_j)=O(j+F+\log m)\), bounds the log number of sections by
\[
        F+O\left(1+\log(2+j+F+\log m)
                       +\frac{h}{d-h}(F+j+\log m)\right).           \tag{5}
\]
For \(s\ge3d\) write \(s=(k+2)d+u,\ 0\le u<d\). Form
\[
       Q_s=G^d(ZA)^k G^{d+u},\qquad D(x)=P^{2d}(x,x).
\]
Below \(3d\) take \(Q_s=G^s\). These approximations can have **signed** entries. They are used only in enclosures. Telescoping the central powers gives
\[
 \begin{split}
 |G^s(x,y)-Q_s(x,y)|
 &\le k\tau_j Z^k \sigma^{k-1}
        \sqrt{G^{2d}(x,x)G^{2(d+u)}(y,y)}\\
 &\le k\tau_j M\,\nu^s\sqrt{D(x)D(y)} .                           \tag{6}
 \end{split}
\]
The first line uses Cauchy on the two padded rows and the operator bound \(k\tau_j\sigma^{k-1}\) for \(K^k-A^k\). The second uses \(\nu^d=Z\sigma\) and diagonal contraction.

The first line is computable within a fixed factor using rational upper enclosures. For example \(\sigma\le\|A\|+\tau_j\) and \(\sigma\ge\alpha\). Use the generalized inertia of X §6 to bracket \(\|A\|\) to absolute precision \(\alpha/(100m)\). The upper estimate of \(\sigma\) then costs a factor at most two after any power up to \(2m\). Square roots of rational quantities can be rounded up within a factor two, returning zero for an exact zero. All quantities in this paragraph have polynomial bit lengths in the number of pins, \(m,t,j\) and input lengths. Powers of A use only the Gram matrix between columns of \(K(\cdot,X)\), the inverse Gram matrix \(K(X,X)^{-1}\), and short sections, as in PQ. In particular products of \(Q_s\) against a d-step row with arbitrary coordinate restrictions at their common end use slabs of length \(O(d)\).

### 4.2. Unresolved probabilities

Here is the conditional sampling rule used below. At a node with positive mass a and finitely many children, compare a fresh uniform stream against the cumulative probabilities in a fixed child order. Suppose every cumulative mass and a itself can be enclosed at level j with absolute error at most \(e_j\) from a proposed center. If \(a\le4e_j\) charge failure to resolve at this level by one. Otherwise the interval widths of the normalized boundaries are at most \(C e_j/a\), by division clipped to \([0,1]\). Enclose the uniform to width \(2^{-j}\). The probability of still requiring a higher precision is at most
\[
                    C N_0(2^{-j}+e_j/a),                          \tag{7}
\]
where \(N_0\) bounds the number of children. This is an **unconditional** bound over this uniform given the state before drawing it. We keep the same uniform through every refinement. The rule needs no knowledge of a itself, since if the lower denominator bound is nonpositive it can always refine. A common upper error for all cumulative masses can be taken from an envelope on the entire node. In particular (7) remains valid if the centers are signed and some approximate child masses are negative.

Draw a root slice y proportional to \(G^n(y,y)\). Then given the latest slice x with i steps drawn, take a forward block of length d when \(n-i\ge4d\), drawing z with weights
\[
                         G^d(x,z)G^s(z,y)w(z),\qquad s=n-i-d .
\]
Use (7) one spatial link at a time, with exact prefix contractions for the short factors and (6) for the long factors. Complete the last fewer than \(4d\) time steps by the exact grid bridge. All earlier block interiors can likewise be sampled conditionally at the end. If the ring is shorter than \(4d\), use exact summation for the whole ring.

For the root, a set E of allowed spatial labels (a fixed prefix or a subset of its children) has mass error bounded by
\[
               C n\tau_j M\nu^n \int_E D(y)\,dw(y).
\]
Use the first line of (6) for computation, and for its integrated square root use Cauchy on the two diagonal factors restricted to E. Each diagonal contraction is short. The same upper bound follows since the second diagonal normalized by its own power of \(\nu\) is pointwise at most D. Summing over the disjoint current prefixes at one coordinate and dividing by \(\operatorname{Tr}G^n\ge\nu^n\) therefore costs at most \(C n\tau_j M^2\). This is the expected \(e_j/a\) in (7), since each current prefix has its true mass divided by the total as its probability.

For a forward block the corresponding bound on the mass error over E is
\[
 C n\tau_j M\nu^{s+d}\sqrt{D(y)}
       \left(\int_E P^d(x,z)^2\,dw(z)\right)^{1/2}
       \left(\int_E D(z)\,dw(z)\right)^{1/2}.                       \tag{8}
\]
Again compute by the first line of (6), applying Cauchy to the d-step factor and the square root in z. Both restricted integrals are short partial sums. Summing (8) over all current prefixes by Cauchy replaces the last two factors by at most \(\sqrt{D(x)M_{2d}^g}\le\sqrt{D(x)M}\).

The distribution of \((y,x)\) at this stage has density
\(G^i(y,x)G^{s+d}(x,y)/\operatorname{Tr}G^n\). For \(i=0\) use the diagonal measure with y equal to x. Conditional on these endpoints, summing \(e_j/a\) against the true probabilities of the successive prefixes at **one** coordinate cancels the prefix denominator and leaves the sum of the errors divided by \(G^{s+d}(x,y)\). Averaging over the endpoints cancels this last factor too. Thus the expected error term before \(C N_0\) in (7) is bounded by
\[
 C n\tau_j M^{3/2}\langle\sqrt D,P^i\sqrt D\rangle
                  \le C n\tau_j M^{5/2}\le C'2^{-j}.                \tag{9}
\]
This is the step where an arbitrary pair of externally fixed pins would change the estimate.

### 4.3. Cost and lifting

Each node is sampled exactly by refinement. For any possible fixed history at a finite grid the error goes to zero and the fair uniform hits a boundary with probability zero. This proves exactness first by induction. It then justifies using the true prefix laws in (9). There are polynomially many choices along the generated path and \(N_0\) is polynomial in \(m,1+t\). Equations (7)–(9) imply a polynomial times \(2^{-j}\) bound on the probability of refinement beyond j for every choice. At level j the cost obeys (3) up to polynomial factors by (5), PQ §5 and the exact short partial sums. The grid is fixed, so its alphabet need not even grow with j. The summation in §2 now proves (2) for an exact grid ring.

Generate the within-cell uniforms of PQ. Accept with probability \(W/(2W_g)\) and restart on rejection, where W is the true density on the augmented variables. This time the grid law itself is exact, so no skeleton ratio is included. The bounded acceptance and bit-stream proof in PQ §5 gives (2) for the actual unpinned field. This improves the work estimate by charging high-precision draws only at their true frequency.

## 5. A signed cut drawn at its true normalization

Take even m and draw two independent true m-rings using §4. Retain two opposite slices in each. Write \(X=(x_1,x_2),\ Y=(y_1,y_2)\) for the pairs and \(L=T^{m/2}\). Use an independent fair bit to exchange the two y entries or leave them in place. With
\[
           a=L(x_1,y_1)L(x_2,y_2),\qquad
           b'=L(x_1,y_2)L(x_2,y_1),
\]
the ordered proposal now has density \((a^2+(b')^2)/(2Z_m^2)\). Accept these ordered pins with probability
\[
                   q(X,Y)=\frac{(a-b')^2}{a^2+(b')^2} .            \tag{10}
\]
The swap randomization matters for the ordered output. The sign of \(a-b'\) need never be resolved at a zero of that determinant. Since \(\int a b'=Z_{2m}\), the probability of acceptance is exactly \(\zeta\). Conditional on acceptance the density is
\[
                         \frac{(a-b')^2}{2Z_m^2\zeta} ,
\]
the two-cut odd law of OW. In particular one can sample a positive density carrying the squared signed kernel without knowing \(\zeta\) in advance. We next justify the expected cost **per attempt** in (2).

### 5.1. An interval for a random kernel entry

At refinement level j set \(\epsilon=2^{-j}\). Use a positive Taylor transfer \(T_j\) from X §§1–2 at degree \(O(t+\log m+j)\), with extra absolute slack so that through \(2m\) steps all kernels are within factors \(e^{\pm\epsilon/100}\) of the true ones pointwise. Use its exact positive polynomial Haar cubature. All following compressions are for that polynomial transfer. Let \(s=m/2\). For \(s<3d\) evaluate \(T_j^s\) directly. When the full-grid fallback of §2 applies, evaluate it on the full polynomial grid, including the two externally pinned sections, with the same fallback cost. Otherwise use (6) with \(G=T_j\) on the cubature space and the same tolerance rule. Here \(M=M_d^{(j)}\) for \(T_j\). The log rank bound (5) still holds since \(M_h^{(j)}\le e^{O(1)}M_h\).

Inequality (6) holds at **any** pinned endpoints, not just cubature labels. Indeed the first and last rows of lengths d and \(d+u\) lie in the polynomial subspace of X §2, with exact cubature norm and products. Apply the operator estimate in the middle. Let \(E_j(x,y)\) denote the computable upper error from the first line of (6), including constant-factor rounding. Its continuous Hilbert–Schmidt bound is
\[
 \|E_j\|_2\le C m\tau_j M\,\nu^s\,\int D\,dw
       \le C m\tau_j M^2\nu^s
       \le C'\epsilon\sqrt{Z_m}.                                  \tag{11}
\]
Here D denotes the polynomial diagonal in (6), and its integral against Haar or cubature agrees. The last step uses \(2s=m\), \(\nu=\|T_j\|\le\lambda_1\), and the tolerance. Take \(E_j=0\) in the short exact case.

For continuous X and Y presented by bit streams, replace each pin by a rational unit pin fixed to chord error at most \(\epsilon/[C(1+t)V]\) per link. The true kernel and the nonnegative exterior row-norm factors in the first line of (6) change by at most \(e^{O(\epsilon)}\) as multiplicative factors. For the polynomial factors this follows directly from \(|P'_s/P_s|\le s\) on the real interval for the local truncated exponential at coupling s. Each external link occurs in a bounded number of endpoint factors. This argument compares the positive targets and the **error radii** at the two pins. It does not require relative continuity of the signed approximation \(Q_s\). Compute the signed center at the rational pins. Clip the resulting lower endpoint at zero, then enlarge both ends for the pointwise truncation and pin errors. Use rational outward rounding, with a common positive exponential removed from all four entries or enclosed to relative \(O(\epsilon)\). Restore that scale for all absolute widths, even if a common unit is used in the final ratio. Thus there are nonnegative interval endpoints enclosing L whose width function \(\Delta_j\) satisfies
\[
              \Delta_j\le C(\epsilon L+E_j^{\rm env}),\qquad
                    \|\Delta_j\|_2\le C'\epsilon\sqrt{Z_m}.         \tag{12}
\]
Here \(E_j^{\rm env}\) can be the first right side of (6) multiplied by an absolute constant at the actual pins. Formula (11) applies. The bounds are for errors at level j averaged over **product Haar** and are independent of any lower bound on individual entries.

### 5.2. Averaging at the two cuts

Use interval products of the two corresponding positive entries to enclose each of a and \(b'\). Let their width sum be e. Since the two factors of either product involve disjoint arguments, (12) and \(\|L\|_2^2=Z_m\) give
\[
                              \|e\|_2\le C\epsilon Z_m .
\]
Indeed each product width is at most \(\Delta_1 L_2+L_1\Delta_2+2\Delta_1\Delta_2\) using the appropriate arguments. The crossed allocation is a measure-preserving relabeling.

Over the two product intervals the function (10) has oscillation bounded by
\[
                     C\min\{1,e/\sqrt{a^2+(b')^2}\}.
\]
For small relative width differentiate on a ball of radius half the norm. Otherwise use the range \([0,1]\). Rigorous rational endpoints may be computed from the corner ratios and the interior equality \(a=b'\), or one can use the full interval when both lower endpoints vanish. Compare to one independent uniform stream, reused across precisions. The probability of still being unresolved at level j is bounded by
\[
 C\epsilon+\frac{C}{Z_m^2}
      \int e\sqrt{a^2+(b')^2}\,dX\,dY
                         \le C'\epsilon .                          \tag{13}
\]
This cancellation uses the actual symmetric proposal density. Whenever the two product intervals intersect, include zero in the acceptance interval. With this rule an accepted draw also certifies the sign of the determinant, since strict acceptance against a positive uniform lower bound requires disjoint product intervals. A uniform pointwise *relative* enclosure of all the long pinned kernels would pay a different price. The cost per level again obeys (3), allowing a larger constant in L of §2 for the arithmetic exponent. Formula (4) proves (2) for the exact acceptance bit and the underlying pins, per attempt.

## 6. Scope on the physical sequence

Repeating §5 to get the conditional odd law multiplies expected cost by \(1/\zeta\). The independent restarts justify this factor even if the attempt cost and its acceptance are correlated. For ordinary even \(m\ge6\), OW §2 gives \(u_2=\lambda_2/\lambda_1\ge c_0>0\), whence
\[
                 \zeta\ge 1-\max_i p_i
                        \ge u_2^m/(1+u_2^m)\ge c_0^m/2 .
\]
The exponential in m fits (2) at the stated level of constants. This use of a lower bound for the odd mass pays for the *sampling cost*. It does not give the upper bound for the gap test.

For \(\log m\asymp t\) and polynomial input bit lengths, choosing \(b\) a fixed multiple of a polynomial h makes the spatial work term in (2) subleading relative to \(Vt^{-A}\) at every fixed A. The PL, OL and OH choices of PQ §6 carry over. At larger h the term in (2) grows with h, so a useful optimization still requires a short thermal bound. No theorem here controls the actual frequency of excited labels from above on the physical sequence. The continuum conclusion would require a uniform physical inequality and the separate return and attachment hypotheses.
