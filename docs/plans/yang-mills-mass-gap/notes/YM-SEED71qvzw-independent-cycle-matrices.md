# YM-SEED71qvzw. Independent matrices around the thermal cycle

## Result

Keep the fundamental SU(2) Wilson spatial slice with side \(2m\), \(N=(2m)^3\), at one coupling \(\beta\). Take the physical transfer T of SEED71qvzu, with or without the additional projection to the sector even under translation by m in one specified spatial direction. Use probability Haar. Write
\[
 Z_j=\operatorname{Tr} T^j,\quad \lambda=\|T\|,\quad U=T/\lambda,\quad
 M_j=Z_j/\lambda^j,\quad
 K_m=\log(Z_m^2/Z_{2m}),\quad \zeta=1-e^{-K_m}.
\]
All these quantities refer to the same sector, spatial box and coupling.

Take integers \(2\le b\le m/2\) and \(p=\lfloor m/b\rfloor\). The inputs are independent samples of **one** short-ring slice
\[
              \mu_b(dx)=T^b(x,x)\,dx/Z_b
\]
and pointwise Wilson cylinder entries with times in \([b,2b)\). Define
\[
 q=\lceil2m/b\rceil,\qquad
 d_0=M_b/M_{qb}^{1/q} \in [1,M_b].
\]
There is a randomized test of any threshold \(0<c\le1\) with margin \(0<\delta\le c/2\). It returns a binary decision. With probability at least \(1-\eta\), it accepts if \(\zeta\le c-2\delta\), rejects if \(\zeta\ge c\), and its **largest matrix side** is at most
\[
             C p d_0\, c/\delta^2 .                                  \tag{1}
\]
The decision in the intervening range is unrestricted. The test does not take \(d_0,\lambda\) or any partition function as input.

With \(n_*\) the bound (1), at most \(O(pn_*\log(2/\eta))\) independent samples, \(O(pn_*^2\log(2/\eta))\) pointwise calls and \(O(pn_*^3\log(2/\eta))\) extra arithmetic operations suffice on the same event. Entries need only \(O(\delta/p)\) **absolute error in their logarithms**, with a small absolute constant. The conditional statements on cost presume that a single sample and a single kernel call are available. Nothing here bounds the cost of either oracle.

When \(c=1/16\), acceptance certifies the full-sector target \(K_m<\log(16/15)<.0648\) at the stated confidence. This is an asymptotic seed threshold by SEED71qvzo. A finite-box test by itself does not give repeated good returns on an issued family.

## Labels

**Conjectured** pending independent review. **Source-claims** for the Wilson transfer and for the growth estimates used only in §5. The contraction, pilot and counterexamples benefited from independent author-side derivations. There are no measured inputs.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71qvzu-two-cut-window SEED71qvzo-mixed-transverse-entropy SEED71qvzl-short-cylinder SEED71qvzq-lower-count R354-square-pressure R404-frequency-ceiling
do
    git show 5c77968b3:"$N/YM-$f.md" | grep -n '^#'
done
git show 6becdae23:"$N/YM-SEED71qvzl-codex-powered-certificate.md" | sed -n '185,262p'
~~~

The last comparison uses determinant sampling for one subspace with powered rejection control. Here each time position has its own iid sample. Products of matrices compute unbiased trace estimates before taking ratios. Both traces share the *same* samples to estimate their difference. There is no common fitted spectrum to power.

### 1. Two ways to connect the same positions

Write \(\sigma=1/M_b\). Each sampled slice has a Hilbert-space unit vector
\[
 V_x=\frac{T^{b/2}(x,\cdot)}{\sqrt{T^b(x,x)}},
 \qquad
 E_{\mu_b}V_x V_x^* =T^b/Z_b=\sigma U^b.
\]
For nonintegral half powers this is the \(L^2\) row \(T^{b/2-1}T(x,\cdot)\) before normalization. No such row is an input. Put
\[
 K_e(x,y)=\langle V_x,U^e V_y\rangle
      =\frac{\lambda^{-e}T^{b+e}(x,y)}
              {\sqrt{T^b(x,x)T^b(y,y)}}\in(0,1],\qquad e=0,1,\ldots .
\]
The lower bound uses a pointwise positive Wilson kernel. The upper follows from the operator norm of U.

Put \(p\) positions in each of two ordered cycles. Fix extras \(0\le e_i<b\) summing to \(m-pb\) and use the same extras in both cycles. Mark each outgoing edge i by \(K_{e_i}\). Take independent points at all \(2p\) positions. Write F for the product of edge values around both cycles and G for that product after swapping the two closing destinations, giving a single cycle. Successive integrations or the preceding covariance identity give
\[
         B=E F=\sigma^{2p}M_m^2,\qquad E G=\sigma^{2p}M_{2m},
       \qquad E(F-G)=\zeta B.                                      \tag{2}
\]
The scalars \(\lambda^{-e_i}\) can be omitted in every call, since F and G acquire the same overall multiplier. The desired ratio is unchanged. The unsubtracted products are positive, but \(F-G\) need not be positive for a given tuple.

Use n iid samples at each position, independent across the positions. Put a hat over an observable for its average over the \(n^{2p}\) ways to choose one index per position. This is the same as contracting the matrix of each edge on the samples at its two ends, with factor \(1/n\) per matrix. For F take the product of the two traces and for G one trace with the swapped closures. Using the same entries for the common edges is allowed. The output statistic is
\[
                      \widehat\zeta=1-\widehat G/\widehat F .
\]
In particular, returning a negative estimate is possible.

### 2. The cost of sharing one position

Let \(t=B^{1/(2p)}=\sigma M_m^{1/p}\) and \(t_0=1/d_0\). Since \(M_j\) is decreasing and at least one, \(0<\sigma\le t_0\le t\le1\). For a subset S of j specified positions, denote conditional means given their values by \(F_S,G_S\). Integrating out a position inserts \(\sigma U^b\). A cycle containing at least one specified point is then bounded by \(\sigma\) per removed point, since each remaining factor is an inner product involving a contraction and two unit vectors. An entirely integrated cycle contributes its extra factor \(M_m\) or \(M_{2m}\). Hence for \(j\ge1\)
\[
               0\le F_S,G_S\le B/t^j.                              \tag{3}
\]
For F at most one cycle is integrated entirely, and even that is possible only at \(j\le p\), when \(M_m^{2-j/p}\ge M_m\).

When \(j=1\) the difference simplifies to
\[
       F_S-G_S=\sigma^{2p-1}
              \langle V,[M_m U^{m-b}-U^{2m-b}]V\rangle\ge0.          \tag{4}
\]
Only here do we use the order of the two powers on the whole spectrum. For \(0\le z\le1\), set \(H_z=(1-z)F-G\). At one shared position its conditional mean is \((F_S-G_S)-zF_S\), the difference of two nonnegative terms. Thus
\[
 \frac{E(H_z)_S^2}{B^2}\le
    \begin{cases}(\zeta+z^2)/t & j=1,\\ 2/t^j & j\ge2 .\end{cases}  \tag{5}
\]
Here and below \(E(H_z)_S^2\) means the expectation of the square of the conditional mean. In the first case apply (3) to each of the two squares and integrate one factor using (2). In the second use
\((H_z)_S^2\le F_S^2+G_S^2\).

In a second moment of the empirical average, two independent tuples of indices share each position independently with probability \(1/n\). Given that the shared set is S, only the corresponding random variables are common. Integrating the others gives the second moment of the corresponding conditional mean. The empty set contributes zero to the variance. With \(x=2p/(nt)\) this proves
\[
 \begin{split}
 \operatorname{Var}\widehat F/B^2 &\le e^x-1,\\
 \operatorname{Var}\widehat H_z/B^2
       &\le x(\zeta+z^2)+2(e^x-1-x).
 \end{split}                                                       \tag{6}
\]
The first inequality uses (3) directly. In the second, using the same samples in the two traces is what gives the small factor at order x.

### 3. Selecting the matrix size from the data

Use an odd number R of repetitions at each step, with \(R\ge9\) and \(3(1/2)^R\le\eta\). Allow every returned value of \(T^{b+e}\), including a diagonal with \(e=0\), an error of at most \(\delta/(64q)\) in its logarithm. For the proof compare all outputs with the exact quantities on the same samples, regardless of how these entry errors are chosen. Positive sums preserve log-ratio bounds. Each entire contraction, apart from its known common scaling convention in §1, has log error at most \(\delta/32\).

**Pilot.** At \(n=1,2,4,\ldots\), take R fresh independent estimates of one q-cycle with no extras. Each uses q independent groups of n samples. The exact expected value is \(t_0^q\). The relative variance at exact entries is at most \(\exp(q/(nt_0))-1\) by the proof of (3),(6), since any one specified point opens that cycle. Stop at the first size \(n_0\) for which the median of the reported estimates reaches \((64q/n)^q\).

If \(nt_0<16q\), one reported crossing requires an exact value at least half the threshold, an event of probability at most \(2(nt_0/(64q))^q\) by Markov's inequality. For the median the bound is
\[
                 2^R \big[2(nt_0/(64q))^q\big]^{R/2}.
\]
Summing over those dyadic sizes costs at most \((1/4)^R\) for \(q\ge4\). The binomial estimate applies to the underlying exact events, so entry errors need not be independent.

At the first \(nt_0\ge256q\), one failure requires an exact value at most \(2\cdot4^{-q}\) times its expectation. Chebyshev's inequality gives probability below \(1/200\), so the median failure probability is below \((1/4)^R\). Applying the same bound at sizes a further factor \(2^j\) larger gives a tail bounded by \((1/4)^R 2^{-jR/2}\). The procedure terminates almost surely. Except on the two indicated pilot errors,
\[
                         16q\le n_0t_0<512q.                         \tag{7}
\]

**Decision.** Set \(x_0=\delta^2/(128c)\) and use
\[
                 n=\left\lceil\frac{2p n_0}{16q x_0}\right\rceil
\]
with fresh independent samples in R independent tests of §1. Accept by majority when the reported ratio estimates \(\widehat\zeta\) are at most \(z=c-\delta\). On (7), \(x=2p/(nt)\le x_0\), and \(n\le1+64p d_0/x_0\). A reported acceptance implies the exact test would accept at \(z+\delta/4\). A reported rejection implies exact rejection at \(z-\delta/4\). Indeed the ratio of the two positive contractions is changed by a factor in \([e^{-\delta/16},e^{\delta/16}]\) and \(1-z\le1\).

For either required decision, let \(z'\) be the corresponding relaxed comparison level. A wrong answer requires a deviation of at least \(|\zeta-z'|B\) in \(\widehat H_{z'}\). For \(\zeta\le c-2\delta\), (6) and Chebyshev bound this probability by
\[
     \frac{2cx_0+2x_0^2}{(3\delta/4)^2}<1/16 .
\]
For \(\zeta\ge c\), the same upper bound holds since
\((\zeta+(z')^2+2x_0)/(\zeta-z')^2\) decreases above \(z'\). Here \(2(e^x-1-x)\le2x^2\) for \(0\le x\le1\). The majority error probability is at most \(2^{-R}\) conditional on any good pilot size. Summing failures proves (1), including the precision assertion. The work estimates follow by the geometric sum over pilot sizes and \(q\le 2p+2\). The late pilot tail also bounds the expected arithmetic cost at the same order. A common systematic error in the iid sampling law would need a separate allowance.

One may test a full-sector \(\zeta\) threshold at \(1/16\) as stated. The scalar inequality \(\log(16/15)<.0648\) follows from \(e^{.0648}\ge1+.0648+.0648^2/2>16/15\). Alternatively test \(c=1/32\) in the even sector. Suppose \(\zeta^+\le1/32\), and put \(u=M_m^+-1\). As \(M_{2m}^+\le M_m^+\), first \(u\le1/31\). Then use \(M_{2m}^+\le1+u^2\) to get \(2u\le(1+u)^2/32\). Hence \(u\le16/961<1/60\). Inserting \(1/60\) once more and using SEED71qvzn (2) gives
\[
          K_m^{\rm full}\le2\log(1+2u)
                      \le4u\le (61/60)^2/16<.0648 .
\]

### 4. A check on the choice of samples

Reusing just one iid group by powering its empirical Gram can incur a larger scale. For an example use d points, P the projection onto constants and
\[
       T=P+\theta^{1/b}(I-P),\qquad \theta=(M-1)/(d-1)
\]
with \(1<M<d\). This is a strictly positive kernel, \(\lambda=1\), \(M_b=M\) and \(\mu_b\) is uniform. Take \(m=pb\) for fixed integer \(p\ge2\). When \(M\to\infty\) and \(d/M^{p/(p-1)}\to\infty\) the true excited count \((d-1)\theta^p\) tends to zero. Use \(n\sim a M^{p/(p-1)}\) with \(a>0\), and take d growing faster than \(n^2\). With probability tending to one all points are different. The Gram of the unit vectors then has diagonal one and off-diagonal \(s=(1-\theta)/M\).

The ratio of the repeated excited eigenvalue to the top is \(h=(1-s)/(1+(n-1)s)\). Thus the empirical log cost after powering is
\[
              2\log(1+(n-1)h^p)-\log(1+(n-1)h^{2p})
                             \ \longrightarrow\ 2\log(1+a^{1-p}).
\]
The independent cycle construction instead costs \(O(M)\) in side length at fixed separated thresholds for this family.

The latter scale itself cannot simply be dropped from the fixed-size contraction in §1. For another example, take counting reference on \(d+2\) labels with transfer
\[
          T=\operatorname{diag}(1,1,a^{1/b},\ldots,a^{1/b})
                             +\epsilon\mathbf1\mathbf1^T,\qquad
                   a=(M-2)/d.
\]
Take fixed b and p, \(m=pb,\ M\to\infty,\ d/M^2\to\infty\), and then choose \(\epsilon>0\) sufficiently small for each M and d by continuity. We have \(M_b/M\to1\), \(\zeta\to1/2\), while \(n=o(M)\) samples per position miss both heavy labels and have no collision among all sampled labels with probability tending to one. Indeed at \(\epsilon=0\) the mass of the two heavy labels is \(2/M\) and given a tail draw its label is uniform. The estimates persist for sufficiently small positive perturbation. On this event every entry between different positions has the same strictly positive tail off-diagonal value. Consequently \(\widehat\zeta=0\) exactly. These two tests concern finite positive transfer matrices. They do not claim lower bounds for arbitrary algorithms or for the Wilson distribution.

### 5. The Wilson scale of the matrices

Because \(M_{qb}\le M_b\),
\[
          (1-1/q)\log M_b\le\log d_0\le\log M_b.                   \tag{8}
\]
At \(m\ge\beta\to\infty\), SEED71qvzl (3) alone gives \(\log M_b\le C N\beta^{-1/12}\log\beta\) when \(b\ge\lceil20\beta^{1/4}\rceil\). Here are two other comparisons, conditional on their respective input chains.

* For \(b=\lceil\sqrt\beta\rceil\), R354 (2) and SEED71qvzq (2), the latter at a fixed small multiple of \(\sqrt\beta\), give
\[
          c_1 N\beta^{-3/2}\le\log d_0\le C N\beta^{-3/2}\log\beta .
\]
* Take \(a=\lfloor\beta^{2/3}/(\log\beta)^7\rfloor,\ b=2\lceil3a/4\rceil\). R404 (3) gives \(\log d_0\le C N\beta^{-2}\log^{22}\beta\).

The upper estimates use \(\log M_b\le 2\log M_b-\log M_{2b}\) on the full transfer, and then restriction to the even sector can only decrease \(M_b\). The lower estimate applies directly in either sector. Thus even the intermediate input size in this procedure can be exponential in a large spatial count. The counts in (8) concern the sampling rule. They are not universal matrix lower bounds.

### 6. A separate forward comparison

A one-cycle version estimates the forward loss of SEED71qvzsa (7). Take \(\Lambda\ge\lambda\) and \(h>0\) integer, with \(m-pb+h\le p(b-1)\). Spread the extra h steps over the p edges, so both sets of extras are nonnegative and below b. Keep the same samples for both cycles. For the cycle with extra h steps divide its unscaled contraction by \(\Lambda^h\) before comparing. The parameter in place of \(\zeta\) is
\[
                    \delta_h=1-\frac{Z_{m+h}}{\Lambda^h Z_m}.
\]
In the analysis, dividing both by \(\lambda^{m-pb}\) gives an unperturbed first contraction with expectation \(\sigma^p M_m\) and a second contraction with factor \((\lambda/\Lambda)^h\) times its standard form. Their one-position conditional difference is
\[
       \sigma^{p-1}\big\langle V,U^{m-b}
                         [I-(\lambda/\Lambda)^h U^h] V\big\rangle
                                                                \ge0 .
\]
Now (3) holds with the new first expectation B and unchanged \(t=\sigma M_m^{1/p}\), using p positions. Equations (5),(6) follow with \(\delta_h\) replacing \(\zeta\) and \(x=p/(nt)\). The same pilot and decision therefore work. This includes \(h=2\lceil m^{3/4}\rceil\) for fixed b or \(b=o(m)\) at large m. A sharp \(\Lambda\) and a small actual loss are needed for this application.

### 7. Further centering at one shared position

For completeness an additional centering sharpens the first-order
contribution in either decision. This refinement came from the
parallel PI check. Write \(P_i=u_i^m/M_m\), \(r=b/m\), \(u_i\)
the decreasing eigenvalues of U. Let the level loss \(\ell_i\)
be \(1-P_i\) for the joined comparison or
\(1-(\lambda/\Lambda)^h u_i^h\) for the forward comparison.
Write \(\xi\) for its expectation under the probabilities \(P_i\).
The single-position conditional mean of the contrast at \(z=\xi\),
divided by the corresponding unperturbed expectation, is
\[
     t_r^{-1}\langle V,\operatorname{diag}
                    [P_i^{1-r}(\ell_i-\xi)]V\rangle ,
\]
where \(t_r=\sigma M_m^r\), \(t_0\le t_r\le t\). This follows by (4) and the corresponding forward formula. The intermediate normalization is important for \(m\ne pb\).
Using \(\|V\|=1\) and \(E|V_i|^2=t_r P_i^r\), its second moment
is at most
\[
 \frac{\sum_i P_i^{2-r}(\ell_i-\xi)^2}{t_r}
 \le\frac{[\xi(1-\xi)]^{2-r}[\xi^r+(1-\xi)^r]}{t_r}.
\]
Indeed the two sums of positive and negative magnitudes of
\(P_i(\ell_i-\xi)\) are equal and at most \(\xi(1-\xi)\), by
\((\ell_i-\xi)_+\le(1-\xi)\ell_i\). On each sign class sum the
powers \(2-r\) using this first-moment bound and bound the
remaining factor \(|\ell_i-\xi|^r\) by its maximum there.

At any relaxed decision level \(z'\), subtract and add the contrast
at \(\xi\). By (3), (5)–(6) then hold with the following bound on
the right side of the variance inequality, taking \(x=2p/(nt_0)\)
for either problem.
\[
        x\big[4\xi^{2-r}+2(\xi-z')^2\big]+2(e^x-1-x).
\]
For the required decisions
\(\xi^{2-r}/(\xi-z')^2\le c^{2-r}/(3\delta/4)^2\). For \(\xi\ge c\)
this follows by monotonicity, and on the low side it follows directly.
Thus in the choice of n one can instead use
\[
    x_0=\frac1{512}\min\{\delta^2/c^{2-r},\,\delta\}.
\]
Dividing the variance bound by \((\xi-z')^2\) gives less than \(1/16\)
as before. In particular the improved matrix side is
\[
           O\left(p d_0[c^{2-b/m}/\delta^2+1/\delta]\right).
\]
This retains the contribution from coincidences in two or more
positions. In the forward test the supplied power \(\Lambda^h\)
must also be accurate, for example to log error at most \(\delta/32\)
on that power. This still fits the relaxed levels in §3.

## Not done

**GAP.** The physical hypothesis bounds a thermal contrast or a weighted excited sum along the appropriate regulator returns. No such small upper bound follows from the variance estimates alone. The costs of generating the samples and evaluating the kernel remain separate. An empirical acceptance at a single regulator would still require assessment of these errors and the separate continuum attachment.
