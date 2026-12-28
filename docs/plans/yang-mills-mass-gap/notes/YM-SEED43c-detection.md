# YM-SEED43c. What product domination of hit lists would already imply

## Result

The product Bernoulli law in SEED43b §4 is a useful norm control. To use it by domination, one must check how much the reference list helps identify an end configuration. On the actual Wilson family, if one arm carries a persistent signal, the law of its hit list relative to product Bernoulli has mean relative entropy at least of order \(\sqrt n\) for the schedule below. A positive mass of the actual samples must also have likelihood ratio exponential in \(\sqrt n\). This holds even if the two ends carry little shared information.

The estimate uses the original Wilson inputs to remove a possible cost growing as the logarithm of the bare coupling. It applies to arbitrary rates \(s,\beta\to\infty\) in the stated family. It tests a particular route to a small disjointness norm. A large likelihood ratio to a product reference does not imply a large centered disjointness norm.

## Labels

**Conjectured** pending independent review. **Source-claims** for the one-face Wilson moment, the elementary skin geometry and the SEED42b clipped hit laws. An author-side reader checked the conditional normalization and the detection argument. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED6-signed SEED42-coarse SEED42b-coincidence SEED43b-disjointness
do
    git show cf828cf16:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The comparison

Use \(X=S_0,\ Z=S_{\lfloor s/4\rfloor},\ Y=S_s\) and the same ordinary Wilson law of SEED43b. Write \(E=X\) or \(E=Y\) for the end in this note, with unconditioned law \(\lambda\). Denote the Z law by \(\pi\) and set
\[
 t_x(z)=dP_{Z\mid E=x}/d\pi(z),\qquad
 V_E=\int\frac{(t_x(z)-1)^2}{1+t_x(z)}\,d\lambda(x)d\pi(z).
\]
Thus \(0\le V_E\le2\). One has \(G(X;Y)\le V_E\) for **either** end. Indeed the product-reference divergence with integrand \((t-1)^2/(1+t)\) dominates G by SEED42b (4), is symmetric between the two readings, and decreases under the remaining conditional channel by convexity and the Markov property.

Take \(\alpha=\gamma=\sqrt n,\ n\ge2,\ p=1/\sqrt n\). Use a fixed middle prefix H of the type in SEED43b, or its random position included in H. Given H draw the end under its conditional marginal. Independently draw \(D=(z_1,\ldots,z_n)\) from \(\pi^n\). The hit indicators \(S_j\) of this end are independent at fixed \(x,D\) with probabilities \(p(t_x(z_j)\wedge\sqrt n)\). Define
\[
 \Lambda_{H,D}=\mathcal L(S\mid H,D),\qquad
 \mathsf B_p=\operatorname{Bernoulli}(p)^{\otimes n},\qquad
 \delta_E=\int(t_x(z)-\sqrt n)_+\,d\lambda d\pi\le\Delta_n .        \tag{1}
\]
The last inequality follows by integrating the clipped product over the other end. H uses the actual prefix distribution. In particular the unconditional end law in this sampling procedure is \(\lambda\). The same statements allow an empty H.

### 2. A finite Wilson approximation uniform in the coupling

Let m be the number of links in E, of order \(s^3\). For every \(0<\zeta<1,\ \beta\ge1\) there is a partition into at most
\[
              M=1+(1+28800000\,m^4/\zeta^3)^{4m}                 \tag{2}
\]
cells such that, writing \(t_c=E_\lambda[t_x\mid c]\) on cell c and
\(V_c=\int(t_c-1)^2/(1+t_c)\,d\pi\),
\[
                       \sum_c\lambda(c)V_c\ge V_E-\zeta .         \tag{3}
\]
Use cells of positive probability and disregard null cells. No count in (2) depends on \(\beta\), although the cell widths do.

To prove it, choose a deterministic tree in the end graph. Gauge the tree links to identity with the root frame fixed. Write \(\bar x\) for this representative, keeping all chord matrices. The gauges can be chosen identity on Z by vertex disjointness. For fixed x the conditional law of the remaining raw field given \(\bar x\) can be obtained by applying that same gauge change to the conditional law at x, by Haar invariance of each unfixed link. Here the conditional kernel at \(\bar x\) is defined by the positive Wilson integral at that specified link value. The Z marginal is unchanged, and expectations of gauge-invariant plaquette costs in this averaged experiment are the actual Wilson ones.

Each tree-framed chord is a closed path of length at most m after omitting a common stem, which only conjugates the product. The path lifts inside a nonwinding box. Sorting its steps by coordinate and canceling inverse pairs uses at most \(m^2\) adjacent face interchanges. Thus its distance in chord norm from identity is at most the sum of those elementary face distances, with multiplicity, by bi-invariance. From SEED4 (6), \(E|U_f-1|\le\sqrt{4\log512/\beta}<6/\sqrt\beta\). With
\[
      l=72m^3/(\zeta\sqrt\beta),\qquad
      h=\zeta^2/(10^5 m\sqrt\beta),
\]
the probability that any framed link is farther than l from identity is at most \(\zeta/12\). Make this one exceptional cell. Partition each remaining coordinate into sets of diameter at most h. An \(h/2\)-net of the allowed points in the real four-ball of radius l needs at most \((1+4l/h)^4\) points by packing the disjoint \(h/4\)-balls. This gives (2).

Draw two ends \(x,x'\) independently conditional on a common cell sampled at its true probability. Write \(P_{\bar x},P_{\bar x'}\) for the conditional remaining-field laws at their respective representatives. Given the nonexceptional cells, all framed links move by at most h. A changed plaquette product moves by at most \(4h\) at identical remaining variables. Since \(P_f=|U_f-1|^2/2\), the difference of its two costs is bounded in absolute value by \(4h|U_f(\bar x)-1|+8h^2\). At most \(6m\) faces change.

Average the directed relative entropy on the nonexceptional cells, **with their original weights**. The two log partition functions cancel in this average by exchangeability. The expected absolute action difference under the first conditional field gives
\[
 E[1_{\rm good}D_{\rm KL}(P_{\bar x}\Vert P_{\bar x'})]
        \le 6m\beta(24h/\sqrt\beta+8h^2)
        \le192mh\sqrt\beta .                                      \tag{4}
\]
The unconditional one-face moment was used after dropping the good indicator from a positive upper estimate. This is not a pointwise comparison of two rare pins. By data processing to Z, Pinsker and Cauchy–Schwarz,
\[
 E_\lambda\,{\rm TV}(t_x\,d\pi,t_{c(x)}\,d\pi)
              \le\zeta/12+\sqrt{96mh\sqrt\beta}<\zeta/6 .
\]
Here convexity in the second slot compares the cell mixture to the second draw, and the exceptional cell costs at most its probability. The function \((t-1)^2/(1+t)\) has derivative in \([-3,1]\) for \(t\ge0\). Its integrated change is at most six times the last TV error. This proves (3).

### 3. A detector using only the public list and one hit set

For every cell define
\[
 d_c(z)=\frac{t_c(z)-1}{1+t_c(z)},\quad
 f_c=d_c-E_\pi d_c,\quad
 W_c=\frac12\sum_{j=1}^n S_j f_c(z_j)-\frac{\sqrt n}4V_c,\quad
 W=\max_c W_c .
\]
One has \(|f_c|\le2\), \(E_\pi f_c^2\le V_c\), \(E_\pi t_c f_c=V_c\). Use the comparison law with the **same** distribution of \(H,D\) but \(S\sim\mathsf B_p\) independently. At one position,
\[
 E_{\rm ref}\exp(S_j f_c(z_j)/2)\le1+p V_c/4
\]
by \(e^u\le1+u+u^2\) on \([-1,1]\) and centering. Hence
\[
           E_{\rm ref}e^W\le M,\qquad
           \Pr_{\rm ref}(W\ge t\sqrt n)\le M e^{-t\sqrt n}.       \tag{5}
\]
The integration here includes D. There is no claim about the probability for each fixed D.

Under the actual law evaluate the maximum from below at the cell of the unknown end. Before clipping,
\(\int t_x(z) f_{c(x)}(z)d\lambda d\pi=\sum_c\lambda(c)V_c\).
Clipping changes this by at most \(2\delta_E\). The mean of the observed statistic therefore satisfies
\[
 E_{\rm act} W\ge b_* \sqrt n,\qquad
             b_*=(V_E-\zeta)/4-\delta_E .                         \tag{6}
\]
The detector W itself does not need the identity of the true cell.

Combining these estimates gives two controls. First, relative entropy of the two joint laws is precisely the mean conditional divergence, and Jensen applied after changing density yields
\[
       E_{H,D}D_{\rm KL}(\Lambda_{H,D}\Vert\mathsf B_p)
                       \ge b_*\sqrt n-\log M .                    \tag{7}
\]
Second, \(W\le\sum_j S_j\), and the latter count conditional on x, after integrating D, is binomial with mean at most \(\sqrt n\). Its second moment is at most \(2n\). For \(t>0\),
\[
          \Pr_{\rm act}(W\ge t\sqrt n)\ge (b_*-t)_+^2/2            \tag{8}
\]
by Cauchy–Schwarz on the upper event. No large first moment is attributed to a single giant likelihood.

### 4. What this rules out

Suppose one tries to control the hit set by domination with a defect. For a deterministic \(B\ge1\) put
\[
 \xi_B=E_{H,D}\sum_S(\Lambda_{H,D}(S)-B\mathsf B_p(S))_+ .
\]
For any event measured on \(H,D,S\) its actual probability is at most B times its reference probability plus \(\xi_B\). In particular,
\[
 \boxed{\displaystyle
 V_E\le\zeta+4\delta_E+4t+4\sqrt{2(\xi_B+B M e^{-t\sqrt n})}.}     \tag{9}
\]
This follows by testing the event of (5) and using (8). The excess mass \(\xi_B\) is at most the actual probability of conditional likelihood ratio greater than B. It also covers a subprobability dominated by \(B\mathsf B_p\) when the deleted mass has small mean. One cannot simply declare D typical under the wrong measure.

At \(\log n\sim s^3/\sqrt R\) with R as in SEED42, \(\log M=O_\zeta(s^3\log s)=o(\sqrt n)\) for fixed \(\zeta>0\). Under SEED10, \(\delta_E\to0\). Thus if \(\log B=o(\sqrt n)\) and \(\xi_B\to0\) on **one** side, (9) implies \(V_E\to0\) by sending first the regulators through the specified returns and then \(\zeta,t\) to zero. This alone would force \(G(X;Y)\to0\). Conversely, on a subsequence with \(V_E\ge v>0\), choose \(\zeta=v/4,\ t=v/16\). Then (7) gives a lower bound of order \(\sqrt n\), and (8)–(9) force positive excess mass even at \(B=\exp(v\sqrt n/32)\). The constants may depend on v. No assumption that \(V_E\ge v\) has been proved for the actual physical separation.

For comparison, if both conditional hit-set densities were bounded by B relative to product Bernoulli, their centered disjointness norm would be at most \(5B/\sqrt n\) by SEED43b (6). Indeed test against centered unit vectors of the two actual laws and multiply each vector by its corresponding density. These vectors remain centered for the product reference and have norms at most \(\sqrt B\). The polynomial choices of B suggested by this comparison are far inside the preceding range. This explains why using the product comparator by density domination would be a very strong demand.

### 5. A control with no end signal

Let \(Z=(U,V)\) consist of two independent fair signs and put \(X=U,\ Y=V\). Both profiles take values zero or two. At \(n\ge4\) there is no clipping and \(G(X;Y)=0\). Yet \(V_X=V_Y=2/3\). The argument of §3 applies with the exact two-cell partition on either side, \(\zeta=0\). Both hit laws therefore violate small-defect domination at exponentially large thresholds even for the empty prefix. The joint overlap \(E_\pi a_z b_z=1\) is exactly balanced. This is an abstract positive-probability calculation on its support, with no asserted Wilson realization.

## Not done / not checked

**GAP:** Neither (7) nor (9) refutes a small **centered intersection norm** or signed test under actual Wilson conditioning. They exclude weak product domination as a way to take advantage of two informative but nonoverlapping arms. The issued physical separation is \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), with cutoff first at fixed outer index and then the same outer returns. We have no smallness estimate for the physical retained overlap there.

## Resume here

Use the part of the intersection operator seen by the actual conditional fresh-square functions on both sides. The independent-sign control separates marginal information from overlap. Any useful replacement for product domination should respect that distinction.
