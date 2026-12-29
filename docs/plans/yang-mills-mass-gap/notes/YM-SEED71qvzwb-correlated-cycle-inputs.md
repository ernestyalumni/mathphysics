# YM-SEED71qvzwb. Correlated inputs and a recursive sampler for thermal cycles

## Result

Use SEED71qvzw with \(N=(2m)^3\), \(2\le b\le m/2\), \(p=\lfloor m/b\rfloor\), \(q=\lceil2m/b\rceil\), \(r=b/m\). All transfers are at one box and one \(\beta\ge0\). Use the full physical SU(2) Wilson transfer or the sector even under a fixed spatial half translation. Write
\[
  \lambda=\|T\|,\quad U=T/\lambda,\quad M_h=\operatorname{Tr}U^h,\quad
  \mu(dx)=T^b(x,x)\,dx/\operatorname{Tr}T^b,\qquad
  d_0=M_b/M_{qb}^{1/q},\qquad
  \zeta=1-M_{2m}/M_m^2 .
\]
The measure dx is probability Haar on the raw positive spatial links. Fix \(0<c\le1,\ 0<\delta\le c/2,\ 0<\eta\le1/2\). The decision accepts for \(\zeta\le c-2\delta\) and rejects for \(\zeta\ge c\), with unrestricted decision in the intervening interval. All probability guarantees below are for one finite instance.

* The test works with correlated samples within each bank and a fixed small systematic error in its stationary law. Under (1) below, the largest matrix side on the successful event is
\[
                 O\!\left(\tau p d_0
                  [c^{2-r}/\delta^2+1/\delta]\right).
\]
  We give explicit confidence, entry and burn-in budgets. They require fresh banks up to a paid total variation error.
* An independent **ordinary** b-ring sample can be generated using expected local work at most
\[
     \operatorname{poly}(b,N)\exp\{C b m^2\log(2+\beta)\}.
\]
  This uses repeated exact rejection of pairs of disjoint boxes and a transfer bound for the acceptance probability. No cylinder entry is needed for these draws.
* For **arbitrary fixed endpoints** there is a separate randomized evaluation of every required entry. It uses a cruder estimate at the cuts. Together with the ordinary draws it also handles the even sector. With probability at least \(1-\eta\) the decision is correct in the specified ranges and the work is at most
\[
 \operatorname{poly}(b,N,q,1/\delta,1/\eta,1+\beta)\,
            d_0^3\,\exp(C\beta b m^2).
\]
  Here and throughout, work counts local real arithmetic, elementary functions, independent uniforms and Haar draws. The procedure needs no \(d_0\), eigenvalue, partition function, prior mixing estimate or short-cylinder integral as input.

In particular a subvolume logarithmic cost follows if \(\log d_0=o(N)\), \(\beta b=o(m)\), and the remaining polynomial factors have logarithm \(o(N)\). The exponent in the sample bound can still be very large. This is a paper bound on the cost of testing a thermal hypothesis. The value of the thermal contrast is open.

## Labels

**Conjectured** pending independent review. **Source-claims** for the cycle identities and Wilson scale estimates cited below. No measurements. Exact real sampling and arithmetic are distinct from an implementation with directed errors.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71qvzw-independent-cycle-matrices SEED71qvzf-spectral-cubature \
         SEED71qvzg-poisson-seam SEED71qvzl-short-cylinder SEED71qvzsa-uniform-vacuum
do
    git show 675d447a2:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Which correlations are allowed

Use one bank of n samples at each position of each contraction, sharing the banks across the two ways of connecting the same positions. First take the different positions, repetitions and pilot stages independent, with fresh decision banks given the stopping size. In a bank let \(\widehat\nu\) be the empirical probability. Require a common fixed law \(\nu\) and a supplied \(\tau\ge1\) satisfying
\[
 \left\|\log\frac{d\nu}{d\mu}\right\|_\infty
       \le\xi=\frac{\delta}{32q},\qquad
 E\widehat\nu=\nu,\qquad
 E|(\widehat\nu-\nu)f|^2\le\frac{\tau}{n}\operatorname{Var}_\nu f
 \quad(f\in L^2(\nu)).                                           \tag{1}
\]
The middle identity refers to measures. Section 3 permits departures from the independent-bank law. A bound for one observable's autocorrelation alone does not verify (1).

For a bounded kernel H of l positions denote its conditional mean under product \(\nu\) given slots S by \(H_S^\nu\). Expand the empirical contraction using \(\widehat\nu_i=\nu+\Delta_i\). Distinct subsets give orthogonal random variables by integrating a bank in the symmetric difference. Conditional on all other banks each evaluation against \(\Delta_i\) obeys (1). Iterating and dropping subtracted squared means gives
\[
 E\widehat H=\nu^{\otimes l}H,\qquad
 \operatorname{Var}\widehat H
   \le\sum_{\varnothing\ne S\subseteq[l]}
          (\tau/n)^{|S|}\|H_S^\nu\|_{L^2(\nu^S)}^2.                 \tag{2}
\]
This also follows first for finite sums of products. For bounded measurable H, Fubini and (1) apply at each step because evaluations are at independent banks with the indicated mean measures.

Use the unit vectors V of SEED71qvzw §1 and normalized edge kernels
\[
  K_e(x,y)=\langle V_x,U^eV_y\rangle
  =\frac{\lambda^{-e}T^{b+e}(x,y)}
        {\sqrt{T^b(x,x)T^b(y,y)}} .
\]
Use F for the two p-cycles, each with extras summing to \(m-pb\), and G for the joined cycle obtained by interchanging the closing successors. Their contractions use \(l=2p\) banks. The common scale from the powers of \(\lambda\) cancels in comparisons. Write
\[
  \sigma=1/M_b,\quad t=\sigma M_m^{1/p},\quad
  t_r=\sigma M_m^r,\quad t_0=1/d_0,\quad
  B=t^{2p},\quad H_z=(1-z)F-G .
\]
Under product \(\mu\) the means of F and G are B and \((1-\zeta)B\). We have \(0<t_0\le t_r\le t\le1\). For \(j=|S|\ge1\), SEED71qvzw (3) gives \(F_S^\mu,G_S^\mu\le B/t^j\), so each squared norm is at most \(B^2/t^j\).

We retain the improved one-position estimate of SEED71qvzw §7. For \(P_i=u_i^m/M_m\) on positive eigenvalues of U, and \(l_i=1-P_i\), the one-position mean of \(H_\zeta/B\) is
\[
    t_r^{-1}\langle V,\operatorname{diag}
                [P_i^{1-r}(l_i-\zeta)] V\rangle .
\]
The unit norm and \(E_\mu |V_i|^2=t_r P_i^r\) bound its squared norm by
\(t_r^{-1}\sum_i P_i^{2-r}(l_i-\zeta)^2\).
On each sign class the sum of \(P_i|l_i-\zeta|\) is at most \(\zeta\), and \(|l_i-\zeta|^r\le1\). Summing the powers \(2-r\) on each gives the bound \(2\zeta^{2-r}/t_r\). Consequently for \(a=|\zeta-z|\)
\[
          \|(H_z)_S^\mu\|_2^2/B^2
              \le(4\zeta^{2-r}+2a^2)/t_0 \quad (j=1).
\]

For \(0\le z\le1\) each positive term changes relatively by at most \(e^{q\xi}-1\) upon changing any set of integrated slots. Hence
\[
 \left|E\widehat H_z/B-(\zeta-z)\right|
     \le 2(e^{q\xi}-1)\le\delta/12 .
\]
At one specified position the norm under \(\nu\), divided by B, is at most
\[
   \frac{e^{\xi/2}}{\sqrt{t_0}}
     \left[\sqrt{4\zeta^{2-r}+2a^2}+2(e^{q\xi}-1)\right].
\]
If \(a\ge3\delta/4\), the last additive term is at most \(a/9\). The square is bounded by \((5\zeta^{2-r}+3a^2)/t_0\), using \(\xi\le1/256\). For \(j\ge2\), the square of a difference of nonnegative terms costs at most the sum of squares. Thus the squared norm divided by \(B^2\) is at most \(2e^{2q\xi}/t_0^j\le2.1/t_0^j\), including the change in the j-slot measure. For \(a\ge3\delta/4\) and \(x=2p\tau/(nt_0)\le1\), (2) gives
\[
     \operatorname{Var}\widehat H_z/B^2
           \le x(5\zeta^{2-r}+3a^2)+2.1x^2 .                       \tag{3}
\]
This is a bound on exact-entry contractions sampled under the altered law. It uses the true one-position identity before changing measures.

### 2. Pilot and decision

Choose the least odd \(R\ge9\) with \(3\cdot2^{-R}\le\eta/4\). Tolerate log error \(\delta/(64q)\) in each positive cylinder entry, including each diagonal in a denominator. Thus each positive contraction has log error at most \(\delta/32\) by positivity of its sum. Entry errors within a stage need no independence. A stopping rule must use only information available through that stage. For randomized calls §6 budgets the event that an accuracy requirement fails.

**Pilot.** Double \(n=1,2,4,\ldots\), using R fresh repetitions per stage of the single q-cycle with zero extras. Stop at the first \(n_0\) whose median reported value reaches
\[
                           (64q\tau/n)^q .
\]
The exact-entry cycle has mean \(t_0^q\) under the true product. With j slots fixed it is bounded after integration by \(\sigma^{q-j}\le t_0^{q-j}\). Under (1) its exact-entry mean is within factors \(e^{\pm q\xi}\) of \(t_0^q\). By (2) the variance relative to its own squared mean is at most
\[
                   e^{4q\xi}\big(e^{q\tau/(nt_0)}-1\big).
\]
If \(nt_0<16q\tau\), one crossing on accurate entries requires an underlying exact event of probability at most \(2(nt_0/(64q\tau))^q\), by Markov. Sum the median bound \(2^R[2(nt_0/(64q\tau))^q]^{R/2}\) over these dyadic sizes. It is at most \(4^{-R}\) since \(q\ge4\).

At the first \(nt_0\ge256q\tau\), one failure on accurate entries requires an underlying value at most \(2\cdot4^{-q}\) of its mean. Its probability is at most
\[
      \frac{e^{1/16}(e^{1/256}-1)}{(1-2\cdot4^{-q})^2}<1/200 .
\]
The median failure costs at most \(4^{-R}\). A further factor \(2^j\) in the size gives the bound \(4^{-R}2^{-jR/2}\) by convexity of \(e^x-1\). Outside the two pilot exceptions on accurate entries,
\[
                   16q\tau\le n_0t_0<512q\tau .                    \tag{4}
\]

**Decision.** Put
\[
  x_0=\frac1{512}\min\{\delta^2/c^{2-r},\delta\},\qquad
  n=\left\lceil\frac{2p n_0}{16q x_0}\right\rceil,\qquad
  n_*=1+64p\tau d_0/x_0 .
\]
Use fresh banks of side n in R repetitions. Accept by majority if the reported \(1-\widehat G/\widehat F\) is at most \(z=c-\delta\). On (4), \(x\le x_0\) and \(n\le n_*\). A wrong reported decision at one repetition requires a wrong exact comparison at \(z'=z-\delta/4\) on the low side or \(z'=z+\delta/4\) on the high side. Indeed the ratio changes by at most factors \(e^{\pm\delta/16}\), and \(1-z\le1\). Both comparisons have \(a=|\zeta-z'|\ge3\delta/4\).

The relaxed exact comparison must deviate from its altered mean by at least \((a-\delta/12)B\ge8aB/9\). Also
\(\zeta^{2-r}/a^2\le c^{2-r}/(3\delta/4)^2\), by monotonicity above c and directly below. From (3) a single wrong event has probability at most
\[
   (9/8)^2
   \left(\frac{5x_0 c^{2-r}}{(3\delta/4)^2}
             +3x_0+\frac{2.1x_0^2}{(3\delta/4)^2}\right)<1/16 .
\]
The underlying majority event costs at most \(2^{-R}\) conditional on each good pilot outcome. Together the three errors cost at most \(\eta/4\). These are bounds on the intersection of failure with the entry guarantees, obtained by containment in exact-entry events. Conditioning on the event that all calls succeed would generally change the bank laws.

The number of samples, entry calls and additional matrix operations through the successful size are respectively \(O(Rp n_*)\), \(O(Rp n_*^2)\) and \(O(Rp n_*^3)\). This follows by geometric summation with \(q\le2p+2\). If a guaranteed finite cap on the pilot is desired, use any deterministic \(D_0\ge d_0\) and stop no later than the first dyadic \(n\ge256q\tau D_0\), returning an arbitrary decision on failure to cross there. For example \(D_0=e^{12\beta bN}\) works. Indeed \(e^{-12\beta N}\le T(x,y)\le1\), so \(\lambda\ge e^{-12\beta N}\) and \(Z_b\le1\). The cap does not affect (4) outside the budgeted failures.

### 3. Thinning and successive banks

For a stationary reversible chain with spectral gap \(\gamma\in(0,1]\), (1) holds with \(\tau=2/\gamma\). Integrate \(n^{-2}\sum_{a,c=1}^n u^{|a-c|}\) against the centered spectral measure. For \(u<0\) the off-diagonal sum is nonpositive by alternating terms, and for \(0\le u\le1-\gamma\) use the geometric series. A stationary chain minorizing \(\gamma\nu\) contracts centered \(L^2(\nu)\) by \(1-\gamma\), by subtracting that constant kernel and rescaling. Retaining every
\[
                    l=\lceil(\log 2)/\gamma\rceil
\]
steps then permits \(\tau=3\) by summing the correlations \(2^{-j}\). For the limiting case \(\gamma=1\) take \(l=1\).

For one continuing chain assume the minorization uniformly in the starting state. At stage \(j=0,1,\ldots\), including a decision using the pilot stopped at that j, allow each new bank conditional total variation error at most
\[
               a_j=\frac{\eta\,2^{-5j}}{8 R(q+2p)}
\]
from its ideal stationary bank law given all earlier histories. Discard
\(\lceil\gamma^{-1}\log(1/a_j)\rceil\) steps before the first retained sample in each bank. Indeed the distance of the first state is at most \(e^{-\gamma g}\) after g steps, and using the same transition thereafter cannot increase total variation of the bank law. Couple to fresh ideal banks successively up to the first failure. The total cost in probability is at most \(R(q+2p)\sum_j a_j<\eta/4\), including adaptive stopping. A different proof of the displayed conditional error suffices as well.

Through (4), for \(J_*=\lceil\log_2(512q\tau d_0)\rceil\), the transition count with this thinning is at most
\[
 C\gamma^{-1}Rp
 \left[n_*+(J_*+1)\log(8R(q+2p)/\eta)+(J_*+1)^2\right].
\]
This charge includes restarts between repetitions. A chain with a spectral gap alone still needs a quantitative initialization argument if it does not start in stationarity.

### 4. An independence proposal using the actual slice

The following option uses a **fixed** deterministic approximate diagonal with log error at most \(\delta/(64q)\). Its normalized law obeys (1) with the indicated \(\xi\). With proposal density \(\pi\) and true bound \(d\mu/d\pi\le D\), independence Metropolis for that approximate target minorizes \(e^{-\xi}\nu/D\). Indeed the accepted density is \(\pi(y)\min(1,w(y)/w(x))\) with \(w=d\nu/d\pi\le e^\xi D\). Every step needs one independent proposal, its density up to scale, and one new diagonal evaluation. Fresh random perturbations of the acceptance ratios do not automatically preserve this law.

For Haar proposals, take a spatial spanning tree. Its raw links have joint Haar law by independent site gauges with one root fixed. Given all other field variables in the b-ring, any single spatial link is a spherical tilt of length at most \(6\beta\), counting each incident face separately. This holds also with the half-shift closure conditioned on its seam choice. The two time incidences use other spatial links since \(b\ge2\). Conditioning on fewer variables gives a mixture. A geodesic cap of radius \(u=(1+6\beta)^{-1/2}\) has Haar mass at least \(8u^3/(3\pi^3)\) and its density relative to the peak is at least \(e^{-1/2}\) when centered at the mode. Successive conditioning on the \(2N+1\) chords gives
\[
       D_{\rm Haar}=
       [ (3\pi^3\sqrt e/8)(1+6\beta)^{3/2}]^{2N+1}.
\]

There is a smaller envelope based on the magnetic pivots of SEED71qvzg §1. Put \(J=\int e^{-\beta(1-\operatorname{Re}u)}\,du\) and let P be the sum of all magnetic prices \(1-\operatorname{Re}U_f\) on one slice. With \(P_0\) the sum on the triangular \(2N-2\) pivots, take
\[
               \pi=J^{-(2N-2)}e^{-\beta P_0}.
\]
Use independent Haar tree links and three independent free wraps, draw the pivots independently with normalized one-face tilt, and invert the triangular map in tree gauge. Restore the tree by undoing the site rotations. Each tilted draw by Haar rejection costs \(1/J\) trials in expectation. There is no partition-function call.

Write \(T(x,y)=e^{-\beta(P(x)+P(y))/2} K(x,y)\). Integrating the site rotations on a spanning tree and dropping the other electric factors gives \(\sup K\le J^{N-1}\). Also \(\int K(x,y)\,dy=J^{3N}\), including after averaging the two spatial translations. Thus
\[
  \frac{T^b(x,x)}{Z_b}
  \le \lambda^{-2}\|T(x,\cdot)\|_2^2
  \le\lambda^{-2} e^{-\beta P(x)}J^{4N-1}.
\]
The strictly positive unprojected transfer in temporal gauge has the same norm, by invariance of its simple positive top vector under time-independent site gauges and half translation. Test it on the indicator that all \(3N\) raw links lie in a geodesic identity cap of radius \(v=(1+\beta)^{-1/2}\), of one-link mass \(H_v\). On two such slices each magnetic price is at most \(8v^2\) and each electric price at most \(2v^2\). Hence \(\lambda\ge e^{-30N} H_v^{3N}\). We obtain
\[
       D_{\rm pivot}=e^{60N}(J/H_v)^{6N}J^{-3}
                            \le C^N(1+\beta)^{9/2}.                \tag{5}
\]
Here \(H_v,J\asymp(1+\beta)^{-3/2}\) by the cap bound and the Haar price density proportional to \(\sqrt{u(2-u)}\) on \([0,2]\). This removes a large power of \(\beta\) paid on every chord. It still has a volume exponent. The next construction pays for interfaces.

### 5. Recursive exact sampling on the ordinary b-ring

Use the Wilson density with prices as above and all outgoing links independent Haar before weighting. Time is periodic of length b. The three spatial intervals start periodic of length \(2m\). At an internal node split a longest spatial interval L into contiguous open intervals of lengths \(a=\lfloor L/2\rfloor\) and \(c'=L-a\). Keep all other boundary conventions. Use only the links of the resulting graphs, with all faces internal to each. Generate independent exact child fields recursively, then add fresh independent Haar links across the split, including across the wrap if that direction was periodic. Accept with probability equal to the product of the missing Wilson weights. Upon rejection regenerate both children and all new links independently. A leaf of spatial size \(1^3\) has only an unweighted time ring. This rule samples the correct law by induction.

Here the acceptance can be bounded using the *averaged* join. Freeze the graph dimensions only. View the split direction as transfer time on the same transverse graph in both children. Let E count its positive edges, \(E\le3bL^2\). Put A equal to the transverse magnetic half weight, and write \(D=A K A\) for the transfer with K the crossing kernel integrated over the site rotations. In this paragraph A also denotes the half-weight function acting by multiplication. As in SEED71qvzf (3), the unaveraged product of one-edge dot kernels is positive semidefinite. It commutes with the site projection and maps 1 to \(J^E\). Consequently
\[
        D\succeq J^E |A\rangle\langle A|,
        \qquad Z_l^{\rm op}=\langle A,D^{l-1} A\rangle,\qquad
        Z_l^{\rm per}=\operatorname{Tr} D^l .
\]
These identities allow transverse free boundaries and distinguish the two positive temporal links on a period-two ring. Only the split-direction periodic formula for actual parent lengths is used.

Put \(z_l=Z_l^{\rm op}\). The successive ratios \(z_{l+1}/z_l\) increase by the spectral moment inequality. Therefore
\[
  \frac{z_{a+c'}}{z_a z_{c'}}
  \ge\frac{z_{c'+1}}{z_1 z_{c'}}
  \ge\frac{z_2}{z_1^2}\ge J^E,\qquad
  Z_L^{\rm per}\ge J^E z_L .                                    \tag{6}
\]
The last inequality takes the trace against \(D^{L-1}\). The acceptance probability is the corresponding parent partition function divided by \(z_a z_{c'}\). Thus it is at least \(J^{2E}\) even with the wrap. No such estimate conditional on arbitrary child fields is required.

On each root-to-leaf path the sum of the squared longest sides at internal nodes is at most \(16(2m)^2\). After each three splits the maximum is at most the ceiling of half the old maximum. Sum \(3\lceil2m/2^j\rceil^2\) while \(2m/2^j>1\). Each trial costs its local work plus one independent draw of each child. The expected work at a node is this expected trial cost divided by its acceptance probability, since each new trial is independent of earlier failures. Expand the recurrence over the tree of at most \(2N-1\) nodes. The product of the inverse acceptances on any path is at most \(J^{-96 b(2m)^2}\). By §4 and Jensen's inequality, \(-\log J\le\min\{\beta,C\log(2+\beta)\}\). This proves the ordinary sample estimate, including the small-coupling bound needed in §7. Reading one raw spatial layer has precisely the full-sector density \(\mu\).

### 6. Pinned entries and the half translation

Let \(T_0\) denote the full physical transfer and fix arbitrary raw endpoint arrays x,y. For \(b\le h<2b\) use h steps of the open cylinder. Integrate the \(h-1\) interior spatial arrays and **all h layers of temporal links** with probability Haar. End magnetic weights have coefficient \(\beta/2\), and all other weights coefficient \(\beta\). This integral is \(T_0^h(x,y)\) in the original normalization. In particular no terminal site rotation is silently fixed. The argument also permits additional fixed link values in an integral with the same local weights.

Use the same spatial tree of splits as in §5, now with the given pins throughout. At joins generate only new free links. Every missing face crosses the split direction, including either of two interfaces when there is a wrap. Their number is at most \(6(h+1)L^2\). The acceptance probability \(\alpha_A\) at internal node A obeys
\[
                 \alpha_A\ge u_A=e^{-12\beta(h+1)L^2}.
\]
This follows even for the worst trial because each price is at most two. Leaves have no plaquette weights. All these estimates apply separately at every fixed x,y, with no typical-value exception. A recursively sampled pinned box takes expected work at most \(\operatorname{poly}(N,h)e^{C\beta(h+1)m^2}\), by the same path calculation. The probability-Haar normalization gives the exact identity
\[
                    T_0^h(x,y)=\prod_{A\ {\rm internal}}\alpha_A .   \tag{7}
\]

To evaluate a positive entry with log tolerance \(0<\rho\le1\) and failure probability \(\alpha\), put \(v=\rho/(2N)\). At each A perform
\[
      \left\lceil3 u_A^{-1} v^{-2}\log(2N/\alpha)\right\rceil
\]
independent single attempts at its join, each using freshly and exactly sampled children. Use their empirical success frequency in (7). The children here use recursive rejection, never an estimated normalizer. Multiplicative Bernoulli concentration and the union bound give relative errors at most v simultaneously except with probability \(\alpha\). Since \(v\le1/2\), the resulting log error is at most \(\rho\). On a zero frequency assign an arbitrary strictly positive output, counted as a failure. The expected work of a call is bounded by
\[
         \operatorname{poly}(N,h,1/\rho,\log(2/\alpha))\,
                                 e^{C\beta(h+1)m^2}.              \tag{8}
\]
This construction uses fresh randomness conditional on the queried endpoints, so its error bound holds for adaptively selected entries.

For a spatial half translation R' the even-sector entry is
\[
        T_+^h(x,y)=\tfrac12[T_0^h(x,y)+T_0^h(x,R'y)] .
\]
This follows from commutation and idempotence of the projection. The translation acts on a **fixed endpoint**, so neither pinned call introduces a long-range interaction between free variables in a split. Evaluate each term with failure budget \(\alpha/2\) and log tolerance \(\rho\). The positive average preserves that tolerance. The even slice is obtained from an ordinary b-ring draw by accepting with probability
\[
             a(x)=T_+^b(x,x)/T_0^b(x,x)
             =\tfrac12[1+T_0^b(x,R'x)/T_0^b(x,x)]\in[1/2,1].
\]
The upper endpoint follows from positive semidefiniteness and translation invariance of the diagonal.

For a paid randomized sampler, at each fresh proposal evaluate the two ordinary terms in the last formula with fresh independent randomness and with **both** log tolerance and failure budget \(\rho_0=\delta/(1024q)\) per term. Clip the resulting a to \([1/2,1]\). Its mean \(\bar a(x)\) over that randomness is a fixed function of x. The relative difference from a is at most
\[
           e^{2\rho_0}-1+2\rho_0\le5\rho_0 ,
\]
since even on a failed call two numbers in \([1/2,1]\) differ relatively by at most one. The log discrepancy is at most \(6\rho_0\), and after normalization at most \(12\rho_0<\xi\). Repeating independent proposals to acceptance therefore gives iid samples of a fixed law satisfying (1) with \(\tau=1\), with at most two proposals on average. No event of simultaneous accuracy over this indefinite rejection loop is used. The ordinary sector already has \(\tau=1,\nu=\mu\) from §5.

### 7. End-to-end budget and scales

For contraction calls numbered \(k=1,2,\ldots\) in order of request use the log tolerance of §2 and failure budget \(\eta/[4k(k+1)]\) in §6. The chance of any inaccurate call is at most \(\eta/4\). The sampler calls used to generate an even draw have their own fixed rule above. This leaves the \(\eta/4\) each of §§2 and 3 and one more \(\eta/4\) for random work. For §§5–6 no thinning or bank coupling is needed.

For the work bound, in the analysis truncate the number of requested samples and contraction calls to the deterministic bounds of §2 through (4). Any actual excess already lies in the failure events previously counted. The log of the resulting call budget is polynomially bounded in the displayed input parameters by \(d_0\le e^{12\beta bN}\). Uniform conditional expected costs (8) and §5 bound the expectation of this truncated work. Markov at \(4/\eta\) times that upper bound gives the claimed joint guarantee, including the matrix operations. This argument requires no implementable estimate of the actual \(d_0\). If desired the coarse cap of §2 ensures termination of the abstract procedure even off the successful event. Exact rejections terminate almost surely.

On the scale of SEED71qvzw §5, for \(m\ge\beta\to\infty\), \(b\ge\lceil20\beta^{1/4}\rceil\), the input SEED71qvzl (3) gives \(\log d_0\le C N\beta^{-1/12}\log\beta\). To use the present subvolume bound one adds \(\beta b=o(m)\). This extra condition holds at fixed physical comparison size on the running family cited in SEED71qvzsa when b is polynomial in \(\beta\). More specifically, for
\[
 a=\lfloor\beta^{2/3}/(\log\beta)^7\rfloor,\qquad b=2\lceil3a/4\rceil
\]
the R404 upper input of SEED71qvzw yields log work
\[
       O\!\left(N\beta^{-2}\log^{22}\beta+\beta b m^2+
                  \log(N(1+\beta)/(\eta\delta))\right).
\]
At fixed tolerances and m growing exponentially in \(\beta\), the first upper term dominates. This statement compares upper bounds. It does not assert a matching lower bound for the procedure.

There is also a restricted use for the short-cylinder features. At \(b=\lceil512\beta^{4/3}/\log\beta\rceil\le m/2\), if the ordinary kernel A from SEED71qvzsa (1) is already available with its relative guarantee, the even-sampling acceptances may use its two point values instead of (8), provided \(2e^{-190\beta N}\le\rho_0\). Fix the successful feature system first and budget its failure separately if randomized. The sampler's log discrepancy then follows by the same argument. The feature values alone do not generate ordinary proposals, and computing the feature system has a separate cost. The fully priced result above uses the local sampler without any fitted features.

## Limits

No volume-uniform mixing bound for a local Wilson chain is used or proved. The cost in (8) remains exponential in an interface size. Neither confidence at one box nor the subvolume cost supplies the required small thermal contrast along the physical family. The correlated proof uses independent banks across positions after a paid coupling. Reusing the same bank in both copies in an exterior-square estimator requires its own overlap analysis.
