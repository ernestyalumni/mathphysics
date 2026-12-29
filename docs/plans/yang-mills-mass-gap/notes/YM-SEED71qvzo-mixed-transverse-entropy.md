# YM-SEED71qvzo. A strictly positive transverse entropy contribution at physical aspect

## Result

Let the positive symmetric rectangular partition functions at a common coupling have the integer power-trace realization of SEED71qvzm §1. With the notation there,
\[
   m\ge10^8,\quad K_m\le .0645
        \quad\Longrightarrow\quad K_{65536m}<1/45.                   \tag{1}
\]
For all sufficiently large m, §6 gives \(K_m\le .0648\Rightarrow K_{2^{21}m}<1/45\). Both factors are fixed independently of the cutoff. This paper argument uses a lower bound on a mixed-box dilation cost. Earlier one-axis upper recurrences dropped it. The correction is uniform in the dimension of the approximating matrices and the coupling. The input .0645 exceeds the best local binary bound obtained by varying only the time aspect in the previous recurrence.

For the two-matrix approximation of SEED71qvzl one may test the weighted expression \(2\log(1+S)-\log(1+Q)\) against .0645 or, in §6, .0648 with a strict limiting margin, keeping the multiplicities and the stated approximation hypotheses. This is a different sufficient test from the higher power in SEED71qvzm (2).

## Labels

**Conjectured** pending independent review. **Source-claims** for the transfer hypotheses and conditional passage from the thermal gate to the physical application. The two mixed moments and the startup bounds were developed with a parallel scalar calculation. The rational inequalities are specified on paper. Two additional author-side reads checked the tighter startup. The registered arithmetic check passed its endpoint guards. The required cross-family reduction of that check is pending. No proof depends on the run.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 9711a2c38:"$N/YM-SEED71qvzm-aspect-count.md"
git show 9711a2c38:"$N/YM-SEED71qvzl-short-cylinder.md"
E=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-SEED71qvzo
git show 9c7ef91b5:"$E/DESIGN.md"
git show 0f45214d9:"$E/CHECKS.md"
~~~

### 1. Two moments on a mixed rectangle

Put \(\tau=9/16,\ r=16/9,\ v=1+16/L,\ a=\tau L\), with \(16\mid L\). The spatial box at the current transverse change has sides \(L,c,d\) where \(c,d\in\{L,L+16\}\). Use
\[
 P_i=r g(a,L,c,d)-g(L,L,c,d)=\phi_r(w_i),\qquad
 f(x)=g(x,a,c,d),\qquad D_y=f(yL)-y f(L).
\]
Here i counts the sides changed before this one, hence \(0\le i\le2\). We seek a lower bound for \(E_a=v f(L)-f(vL)\) in SEED71qvzm (5). All arguments of partition functions are integers.

For \(0<y<\tau\) with \(yL\in\mathbb N\) we claim
\[
         D_y\ge \tau\{\log(1+w_i^{y/\tau})
                                   -(y/\tau)\log(1+w_i)\}.         \tag{2}
\]
Indeed \(g(yL,a,c,d)\ge\tau g(yL,L,c,d)\) by pressure monotonicity, and \(f(L)=g(a,L,c,d)\). Normalize the spectrum with fixed transverse triple \(L,c,d\) at time a, using a finite approximant first. The binary power comparison of SEED71qvzm (3) reverses for \(0<t=y/\tau<1\). In its notation, for \(s\le x\le w_i/(1+w_i)\),
\[
 A_t'(x)\le\frac{t(1-t)s^{t-r}}{r(r-1)}[-A_r'(x)],
 \qquad \sum\mu_j^t-1\ge\frac{1-t}{r-1}(1-\sum\mu_j^r).
\]
The first follows by comparing the integrands on \([x,1-x]\), the second by convexity of the power sum in its exponent. Integration gives \(\sum p_j^t\ge(1+w_i^t)/(1+w_i)^t\). This proves (2) on taking limits. As usual the finite argument uses its own odds, eventually in a neighborhood of the required range.

Use \(W=.022,\ u_-=.0215,\ B=16\lfloor L/32\rfloor,\ z=\tau B/L\le9/32\). Assume \(B\) is on the completed grid. Suppose every full and mixed cost from B through the current step has odds at most W, and \(w_i\ge u_-\). Then
\[
              P_\tau(B)\le.040,\qquad P_i\ge.036,\qquad
                  H_r(W)<.009,                                     \tag{3}
\]
where \(P_\tau(B)=F_\tau(B)\) in SEED71qvzm. Write \(V=L^2cd/B^4\). For \(L\ge 2\cdot10^8\), \(V\le16.01\) by \(B\ge L/2-16\). Pressure monotonicity shortens the three transverse sides of \(g(\tau B,a,c,d)\) to B. The lower pressure comparison (4) of SEED71qvzm along the completed cube path and current partial changes gives
\[
 \begin{split}
  f(zL)&\le z\tau V\{P_\tau(B)+g(B^4)\},\\
  g(L,L,c,d)&\ge V g(B^4)-(V-1).009 ,\\
  D_z &\le z\tau\{ V P_\tau(B)+(V-1).009-P_i\}< .118.
 \end{split}                                                       \tag{4}
\]
The mixed path uses only sides already reached. In particular \(a\ge B\), and the boxes use the original coupling. On the other hand at \(y=7/16\), the function of \(w_i\) in (2) increases for \(0<w_i<1\). Using \(.0215^{7/9}>.050\) gives
\[
              D_y\ge \tfrac9{16}(.050-.050^2/2-\tfrac79 .0215)
                                                        >.018 .    \tag{5}
\]

### 2. A positive price in the right direction

On one approximating spectrum for f, divide its eigenvalues by the largest and write \(S_t\) for the sum of the excited ratios raised to \(tL\), counted with multiplicity. On every sufficiently late approximant (4) and (5) imply
\[
       \log(1+S_z)-z\log(1+S_1)<.118,\qquad
       \log(1+S_y)-y\log(1+S_1)>.018 .
\]
If \(S_1\le1/65000\), then \(S_z<.127\) and \(S_y>.018\). Interpolation of the excited sum alone gives
\[
 S_1\ge S_y(S_y/S_z)^{(1-y)/(y-z)}
        > .018(.018/.127)^{18/5}>1/65000 ,
\]
a contradiction. Here \((1-y)/(y-z)\le18/5\). This argument requires no bound on multiplicity.

For \(S_1\ge1\), \(E_a\ge(v-1)\log(1+S_1)\) on each such approximant. For \(s_0=1/65000<S_1\le1\), the sum at v is at most \(S_1^v\) and
\[
 \begin{split}
 \frac{E_a}{v-1}&\ge\frac{v\log(1+S_1)-\log(1+S_1^v)}{v-1}\\
 &\ge \log(1+s_0)+\frac{s_0^v}{1+s_0^v}\ell(s_0)>.00018 .
 \end{split}
\]
Use monotonicity in \(S_1\), then integrate the derivative of \(-\log(1+s_0^v)\). For the last inequality use \(11<\ell(s_0)<12\) and \(s_0^{v-1}>.99999\). Thus in the trace limit
\[
                      E_a\ge .00018(v-1).                           \tag{6}
\]
Only a lower bound on this cost helps the transverse step.

### 3. Starting the induction

Take the next multiple \(m'\) of 16 at or above m, and put \(L_0=2m'\). At \(.033351\) the ordinary binary cost \(\phi_2\) exceeds .0645, and \(\ell(.033351)>3.40061\). Up to 15 ordinary steps cost at most \(90/m\) in log odds as in SEED71qvzm §3. Thus the half-time test at \(m'\) has negative log odds at least \(3.4006\). The power comparison at \(9/8\) gives
\[
 \ell_{L_0}:=-\log\phi_r^{-1}(F_\tau(L_0))\ge3.825675 .
\]
As usual if a cost vanishes all later costs vanish. The following guards use (6) of SEED71qvzm for \(b_r\).
\[
\begin{array}{c|ccc}
 w & 3b_r(w)\text{ less than} & \ell(w)\text{ less than}
                           & \ell(w)\text{ greater than}\\ \hline
 .0219 & 3.833 &3.822&3.821\\
 .022  & 3.836 &3.817&3.816
\end{array}
\]
For direct checks one may use \(w/(1+w)>.021430,.021526\), \(w^r/(1+w^r)<.0011205,.001130\), and \(\log(1+w)<.021664,.021762\), respectively. These leave \(3v b_r(w)\) below the same two displayed upper bounds for \(L\ge2\cdot10^8\).

If the current log odds loss in the three transverse steps is at most \(A(v-1)/v\), short contraction gives \(\ell_{L+16}-A\ge v(\ell_L-A)\). This works also when the starting \(\ell_L\) is below A. Apply the comparison as follows.

* Up to \(3L_0/2\), use \(W_1=.0219,\ A_1=3.833\). Then each full \(\ell_L\) is at least \(1.5(3.825675)-.5(3.833)=3.8220125\).
* From there to \(2L_0\), use \(W=.022,\ A_2=3.836\). Each full \(\ell_L\) is at least \((4\cdot3.822-3.836)/3>3.8173\).

These estimates exclude a first hit of the respective W even during a mixed step, since the extra loss \(3.836\cdot16/L\) is below \(10^{-6}\). All endpoints are divisible by 16. These first two stages have not used (6).

### 4. Closing the comparison

From \(2L_0\) on, the previous half-size grid needed in (4) is available. Until a first crossing of W, when \(w_i\ge u_-\), (5) of SEED71qvzm now has the upper affine bound
\[
        P_i+(v-1)(P_i+H_r(w_i)-r\cdot.00018)
\]
by (6). Its slope is positive in this range. Along the scalar segment from 1 to v the logarithm of the odds increases per unit dilation by at most
\[
                    b_r(W)-.00018/W .
\]
Indeed the corresponding new argument has odds \(w'\le W\), and \(w'\phi'_r(w')\le r W\). The product of three times this speed with v is less than \(A_3=3.813\). The scalar segment only interpolates the affine bound. The mixed-box estimate itself was needed at the integer endpoint.

If a full input or any of the three mixed inputs has \(w_i<.0215\), the remaining transverse increases and short contraction put the next full odds below .02165, using the old \(10^{-6}\) guard. Otherwise iteration gives
\[
               \ell_L\ge3.813+.004\,L/(2L_0).
\]
This excludes a first hit of .022 including the intervening mixed changes. By \(L=16L_0\) the estimate gives \(\ell_L\ge3.845>\ell(.02165)\). Hence entry into SEED71qvzm §3 occurs by \(16L_0\le64m\). Take \(n=65536m\) which is divisible by 16 and at least 1024 times the entry length. This proves (1).

### 5. Why the change matters

For a binary spectrum with full-time excited ratio \(e^{-X}\), the log-odds comparison of SEED71qvzm without (6) needs \(\tau X>3 b_{1/\tau}(e^{-\tau X})\) for local strict contraction. Rearrangement gives
\[
  \frac1{1+e^X}< A(\tau X),\qquad
  A(y)=\frac14\left(\frac1{1+e^y}-\frac{3\log(1+e^{-y})}y\right).
\]
In fact \(\max_{y>0} A(y)<.001109\). To check, write \(w=e^{-y}\), \(J(y)=4(1+w)^2 A'(y)/w\). Then
\[
          J(y)=-1+3(1+w)/y+3(1+w)^2\log(1+w)/(wy^2)
\]
decreases strictly from positive values to \(-1\). This follows by monotonicity of \((1+w)\log(1+w)/w\). At \(w=.0213\) it is positive and below .01, and at \(w=.0207\) negative and above \(-.01\). In the bracket, \(|A'|\le .0213\cdot.01/4\), the distance in y from \(\ell(.021)\) is below .015, and \(A(\ell(.021))<.001108\). These bounds give the claim. At short odds .03334, the full mass \(.03334^2/(1+.03334^2)>.001109\), while \(\phi_2(.03334)<.0645\). Thus even optimizing the old local aspect would miss part of the new gate. This is a comparison to that particular scalar recurrence, with no assumption that a binary example is itself a Wilson family.

All decimal comparisons here are rational enclosures. For logs of positive rationals one may separate powers of two and use \(2\sum_{j=0}^{15} t^{2j+1}/(2j+1)\), \(t=(x-1)/(x+1)\), on \(1\le x\le2\) with upper remainder \(2t^{33}/[33(1-t^2)]\). For positive rational powers compare after raising both sides to the common denominator. The bound for \(S_z\) in §2 follows also from \(\log(1.127)>.118+\log(1+1/65000)\).

### 6. A tighter starting interval for sufficiently large sides

Here is a second paper test, with the price of a larger fixed multiple. For all sufficiently large m,
\[
                 K_m\le .0648\quad\Longrightarrow\quad
                        K_{2^{21}m}<1/45.                           \tag{7}
\]
We give the additional comparison, including where the shorter grid begins. All constants implicit in this section are uniform in the coupling and spectra. Only the scalar parameters enter them.

Use steps of 32 with \(L_0=2m'\), where \(m'\) is m rounded up to a multiple of 144. Both \(L_0\) and \(16L_0/9\) are on the grid. Now \(v=1+32/L\), \(W=.02225,\ w_-=.02169,\ z=9/32,\ y=7/16\). A mixed or full input below \(w_-\) stops the comparison. In that case the remaining transverse growth is \(o(1)\) and the next full input is below .021695 eventually, using the old bound on the speed up to W. In the active range \(w_-\le w\le W\) the following guards hold, with \(x=w^r\).
\[
\begin{gathered}
 3.805<\ell(W)<3.806,\quad .037<\phi_r(w)<.0381,\quad H_r(w)<.009,\\
 d(w)=w/(1+w)-x/(1+x)<.02065,\qquad 3b_r(W)<3.842.
\end{gathered}
\]
For example d increases since \(1/(1+w)^2>r w^{r-1}\) there. Use
\(.00115<W^r<.001154,\ W/(1+W)>.021765,\ W^r/(1+W^r)<.001153,\ \log(1+W)<.022007\)
or the tighter log and rational power enclosures of §5.

For startup put \(q=w^{r-1}\), \(C=(1+w)\log(1+w)/w\) and differentiate with respect to \(\log w\), denoted by a dot. Then
\[
 b_r(w)=\frac{(1+w^r)C+(1+w)\ell(w)q}{1-q},\qquad
 \dot b_r\ge\frac{.0106+.0508(1.95+(7/9)1.25)}{.9492}>\frac16 .
\]
Indeed \(\dot C=1-\log(1+w)/w>.0106,\ q>.0508,\ (r-1)\ell(w)-1>1.95\), and \(b_r>(1+3.805\cdot.0508)/.9492>1.25\). Thus \(3b_r(w)\le5.745-\ell(w)/2\).

As \(\phi_2(.03352)>.0648\), even after rounding the ordinary odds are eventually below .03352. Thus \(\ell_{L_0}\ge(9/8)\ell(.03352)>3.820\). Until stopping, the three transverse increases in \(\log w\) are bounded by \(3(v-1)b_r(w_L)+O((v-1)^2)\), where \(w_L\) is the full input. This follows by using the increasing scalar upper maps successively, since each moves log odds by \(O(v-1)\) on the compact window and \(b_r\) has bounded derivative there. The same estimate controls a proposed first hit by extending the smooth upper maps a fixed distance past W. Hence
\[
  \ell_{L+32}\ge\ell_L+\tfrac32(v-1)(\ell_L-3.830)-O((v-1)^2).
\]
For \(1\le t=L/L_0\le16/9\), multiplication gives
\[
 \ell_L\ge3.830-.010\,t^{3/2}-O(1/L_0)
       \ge 3.830-.010(64/27)-O(1/L_0)>3.806
\]
eventually. In detail the multipliers \(1+3(v-1)/2\) have product at most \(t^{3/2}\), and the summed squared steps are \(O(1/L_0)\). The bound excludes a first hit even with the extra \(O(1/L_0)\) mixed losses.

The improved mixed step starts immediately at \(L=16L_0/9\). In (2) use \(w_-^{7/9}>.0508\) and \(\log(1+w_-)<.021468\), giving \(D_y>\log(1+.01865)\). For \(L\ge2L_0\) take \(B=32\lfloor L/64\rfloor\). In (4) the first time \(zL\) is at least \(\tau B\), so shortening to \(\tau B\) also gives an upper pressure bound. For sufficiently large \(L_0\), \(V\le16.001\), so
\[
            D_z\le z\tau[V(.0381)+(V-1).009-.037]<.112.             \tag{8}
\]
For \(16L_0/9\le L\le 2L_0\), take \(B=L_0\). Now \(a\ge B\) and \(zt\in[1/2,9/16]\). The ordinary odds bound at B and the forward binary comparison of SEED71qvzm §1 bound \(F_{zt}(B)\) by
\[
    \Phi_{zt}(X)=\log(1+e^{-ztX})/(zt)-\log(1+e^{-X}),
                  \qquad X=2\ell(.03352).
\]
Use the same volume and pressure comparison with \(V=t^4+O(1/L_0)\). The function \(t^4[\Phi_{zt}(X)+.009]\) is increasing, since its derivative divided by \(4t^3\) is
\[
 .009-\log(1+e^{-X})-X A(ztX)
             > .009-.00113-6.8\cdot.001109>0
\]
by §5. At \(t=2\), \(\Phi_\tau(X)<.0381\) since \(e^{-\tau X}<W\). This proves (8) on the earlier interval as well. In both uses of (8) the earlier pressure comparison includes the partial current step as in (4).

If \(S_1\le1/43000\), (8) gives \(S_z<.1187\), while (2) gives \(S_y>.01865\). But \(.01865(.01865/.1187)^{18/5}>1/43000\). Thus §2 now gives
\[
             E_a/(v-1)>.000265
\]
eventually, since \(\log43000>10.5\). Use \(w\phi'_r(w)=r d(w)\) to bound three times the reduced log speed by \(3.842-3(.000265)/.02065<3.804\), still strictly below 3.804 after multiplication by v eventually. As long as the inputs remain active we get
\[
          \ell_L\ge3.804+.002\,L/(16L_0/9).
\]
This excludes a first hit of W. By \(32L_0\) the right side is \(3.840>\ell(w_-)\). Hence a full input below .021695 occurs by \(32L_0+32\). From this side use SEED71qvzm (7)–(9) with steps 16 and its original \(W=.02170,\ A=3.830\), replacing u there by .021695. The starting margin exceeds .0004, so an output side divisible by 16 and at least 8192 times this entry side gives log odds above 6 throughout the required recovery. The choice \(n=2^{21}m\) qualifies, proving (7).

## Not done

**GAP.** The lower mixed entropy is conditional on entering the stated range, and the seeds in (1) and (7) are premises. The argument neither establishes either premise on any returning physical family nor verifies the continuum source and reconstruction hypotheses. There is no measured transfer spectrum or physical mass bound here.
