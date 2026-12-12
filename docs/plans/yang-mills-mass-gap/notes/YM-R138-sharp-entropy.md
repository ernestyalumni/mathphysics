# YM-R138 | Conditional Wilson decay from a sharp local entropy bound

## Result

Let \(Z>0\) on positive integer four-tuples be permutation-symmetric.
For each fixed triple of other sides assume \(Z(j,\cdot)=\lim_s\operatorname{Tr}(T_s^j)\) for all integers \(j\ge1\), with the same sequence of finite positive semidefinite matrices at every \(j\).
Define the limiting cost \(K_m=2\log Z(m,2m,2m,2m)-\log Z(2m,2m,2m,2m)\).
For all integers \(n\ge m\ge2048\) the conditional decay bound is
\[
 0\le K_m\le \frac{591}{10000}\quad\Longrightarrow\quad
 \frac{169}{10}K_n\le\left(\frac{169}{10}K_m\right)^{n/m}.                  \tag{1}
\]
This includes the periodic Wilson integral at fixed nonnegative isotropic coupling. Its physical initial bound remains open.
The local expression (12) has a sharp supremum that changes sign at \(K_*\in(0.0594,0.0595)\), defined by (9). Equation (11) works for every strictly smaller positive allowance from a sufficiently long starting side.
Sharpness here concerns only a sum of frozen one-axis derivatives at one prescribed box. The optimal finite-step allowance may be larger.

## Labels

**conjectured** under the program's standard for a new paper proof. Equations (1)–(12) have the derivation below. The matching obstruction for the local first variation has a separate construction in `ledger/evidence/YM-R138/global-traces.md`. The finite implications use only the upper bound. The two independent mathematical reports and the author's clarifications are recorded in `notes/YM-R138r-review-record.md`. The independent third arithmetic enclosure is in `notes/YM-R138c-exact-review.md`. The new argument has no Lean certificate.

## Evidence

### 1. Scope

Assume \(Z\) is positive and invariant under permutations on all positive integer four-tuples. For any fixed three sides, require one sequence of finite positive semidefinite matrices whose traces of the \(k\)-th powers tend to \(Z(k,\cdot)\) for **every** positive integer \(k\). The matrices may change with the transverse box. The Wilson specialization uses the product Haar integral for a closed unitary matrix subgroup, with the full periodic plaquette action at fixed \(\beta\ge0\). The precise inputs are `ledger/evidence/YM-R134L/Matrix.lean:39–50` and `Realization.lean:20–81` in that folder. The source definitions are traced in `notes/YM-R134L-one-step.md:25–33`. The smaller initial sides in that note remain useful.

The method refines `notes/YM-R134-one-unit-growth.md`, equations (3)–(10). Real time below is used on a single finite spectrum. Only inequalities about **integer** endpoints are passed through the moment limits. The sharpness claim concerns a sum of coordinate derivatives, each determined by a finite spectrum on its own axis. No joint real interpolation of a rectangle is assumed.

### 2. Two sharp one-axis bounds at fixed collision

Use natural logarithms. For a probability vector \(p\) let \(H(p)=-\sum_i p_i\log p_i\), with zero terms omitted. Put
\[
 c=\sum p_i^2,\quad K=-\log c,\quad q_i=p_i^2/c,\qquad
 \phi(w)=2\log(1+w)-\log(1+w^2).
\]
For \(0\le K\le\phi(1/4)\) let \(w=w(K)\in[0,1/4]\) solve \(K=\phi(w)\). Explicitly \(w=z/(1+\sqrt{1-z^2})\), where \(z=e^K-1\). For \(w>0\) set \(L(w)=-\log w\). The binary law with odds \(w\) realizes both bounds
\[
 \begin{split}
 H(p)&\ge H_1(w):=\log(1+w)+\frac{wL(w)}{1+w},\\
 H(q)&\le H_2(w):=\log(1+w^2)+\frac{2w^2L(w)}{1+w^2}.
 \end{split}                                                            \tag{2}
\]
At zero use continuous extensions. These opposite optimizations involve the same \(p\).

**First bound.** The largest entry is at least \(c>1/2\). Write it as \(1-s\), put \(d=w/(1+w)\le1/5\), and let the remaining entries be \(s\mu_i\) with \(\sum\mu_i=1\). The case \(s=0\) is immediate. Equating the collision with \((1-d)^2+d^2\) gives
\[
 2(d-s)(1-d-s)=s^2(1-\textstyle\sum\mu_i^2).
\]
In particular \(s\le d\). Write \(h(s)=-s\log s-(1-s)\log(1-s)\). By the tangent bound for this concave function,
\[
 h(d)-h(s)\le(d-s)\log((1-s)/s)
 \le s(1-\textstyle\sum\mu_i^2)\le sH(\mu).
\]
The middle inequality uses \(s\log(1/s)\le1-s\) and \(2(1-d-s)\ge1\). The last one follows from \(-\log x\ge1-x\). Thus \(H(p)=h(s)+sH(\mu)\ge h(d)\).

**Second bound.** Divide each remaining entry by \(1-s\), obtaining \(x_i\). Each positive \(x_i\) satisfies \(x_i\le\sum_j x_j=s/(1-s)\le w\le1/4<1/e\). Hence \(t=\sum x_i^2\le w^2\). Since \(x\log(1/x)\) increases through \(1/4\),
\[
 \sum x_i^2\log(1/x_i)\le\sum x_i\,w L(w)\le w^2 L(w).
\]
Now \(H(q)=\log(1+t)+2\sum x_i^2\log(1/x_i)/(1+t)\). Replacing the numerator of the fraction by \(2w^2L(w)\le 2w(1-w)<1\) makes this upper bound increasing in \(t\). Set \(t=w^2\).

### 3. Finite changes of length

Take a nonzero finite spectrum of nonnegative numbers \(\lambda_i\) and set \(f(t)=\log\sum_i\lambda_i^t\). Use only positive eigenvalues. At length \(mv\), \(v\ge1\), normalize the powers to probabilities \(p(v)\), and put
\[
 P(v)=2f(mv)-f(2mv),\qquad q(v)=p(2v).
\]
Here \(P(v)\) is nonincreasing since \(f'\) is nondecreasing by the nonnegative variance of \(\log\lambda_i\). If \(P(1)=0\), only one eigenvalue remains and all the costs below are zero. Otherwise \(P(v)>0\) at every finite \(v\). Under \(P(1)\le\phi(1/4)\), write \(w_v=w(P(v))\). Direct differentiation and (2) give
\[
 -vP'(v)=2H(p(v))-H(q(v))-P(v)
 \ge w_v\phi'(w_v)L(w_v),\qquad
 \phi'(w)=\frac{2(1-w)}{(1+w)(1+w^2)}.                                   \tag{3}
\]
Indeed the lower bound is equality on the binary vector of odds \(w_v\). Thus \((\log w_v)/v\) is nonincreasing, and \(w_v\le w_1^v\). Writing \(w=w_1\), one gets the sharp short-axis contraction
\[
                 P(r)\le S_r(P(1)):=\phi(w^r), \qquad r\ge1.               \tag{4}
\]
For the doubled length let \(E(r)=r f(2m)-f(2mr)\). Differentiating \(E(r)/r\) gives \(H(q(r))/r^2\). The function \(H_2\) is increasing in the range used, by differentiation or binary entropy monotonicity. Hence \(H(q(v))\le H_2(w^v)\). Integrating from 1 to \(r\), or comparing to the binary law where equality holds at every \(v\), gives
\[
       0\le E(r)\le r\log(1+w^2)-\log(1+w^{2r}).                           \tag{5}
\]
The lower bound follows for arbitrary spectra, independently of any small-cost assumption.

At integer endpoints the two inequalities pass to a common trace limit by continuity of the logarithm at positive trace limits and continuity of the displayed scalar functions, including \(w=0\). We apply them to limiting costs strictly below \(\phi(1/4)\), so that the approximating costs eventually qualify. The participating matrices are eventually nonzero.

### 4. Exchange and the exact scalar recurrence

Fix the other two sides \(c,d\), set \(f_b(x)=\log Z(x,b,c,d)\), \(p_b=2f_b(m)-f_b(2m)\) and \(e_b=r f_b(2m)-f_b(2mr)\). For \(mr\) integral, exchange of the first two coordinates gives
\[
 p_{2mr}=r p_{2m}-2e_m+e_{2m}
 \le T_r(p_{2m}),\qquad T_r(\phi(w))=2r\log(1+w)-\log(1+w^{2r}).           \tag{6}
\]
The term \(e_{2m}\) enters with a **plus sign** and is bounded by (5). The sign agrees with `ledger/evidence/YM-R134L/Boxes.lean:46–54`. The other term is nonpositive. Rotate the remaining transverse sides after each change, so the side chosen next is always the old \(2m\). The functions \(T_r\) and \(S_r\) increase with the cost. For \(T_r\) the sign is that of \(1-w^{2r-1}>0\) after differentiation in \(w\). Whenever all the intermediate inputs stay in the range above, three transverse changes and one short change give
\[
 K_{mr}\le S_r\big(T_r(T_r(T_r(K_m)))\big).                                \tag{7}
\]
This is an explicit upper recurrence. Sharpness of each individual axis inequality does not imply simultaneous attainment of the four finite steps.

### 5. The limiting threshold and a uniform integer theorem

Introduce
\[
 b(w)=\frac{\phi(w)+H_2(w)}{w\phi'(w)}
 =\frac{(1+w)(1+w^2)}{w(1-w)}\log(1+w)+\frac{w(1+w)}{1-w}L(w).             \tag{8}
\]
It increases strictly through \(1/4\), with limit 1 at zero. Indeed \((1+w)\log(1+w)/w\) has derivative \((w-\log(1+w))/w^2>0\), and \(wL(w)\) is increasing here. All their remaining positive factors are increasing. Let
\[
       L(w_*)=3b(w_*),\qquad K_*=\phi(w_*).                               \tag{9}
\]
There is exactly one solution in \((0,1/4)\) by monotonicity and the strict sign checks below.

Choose \(0<u<w_*\). Pick \(u<W<1/4\), an integer \(M>0\) and a shift \(A\) satisfying
\[
 \frac{3b(W)}M<\log(W/u),\qquad
 3b(W)(1+1/M)\le A<L(u).                                                  \tag{10}
\]
This is possible by continuity as \(W\downarrow u\), then by taking \(M\) sufficiently large. For \(m\ge M\) set \(r=1+1/m\). For a positive initial cost \(K\) in a single transverse step take \(P=T_v(K)\) for \(1\le v\le r\). Set \(x=w(K)\). By (6), \(x^{2v}\le x^2\) for \(v\ge1\), and \(y/(1+y)\) is increasing. Thus
\[
 0\le\partial_v P=2\log(1+x)+\frac{2x^{2v}L(x)}{1+x^{2v}}
 \le K+H_2(x)\le P+H_2(w(P)).
\]
Consequently \(\partial_v\log w(P)\le b(W)\) up to the first possible hitting of \(W\). If \(w(K_m)\le u\), a hit in any of the three steps contradicts the first inequality of (10), since total increase in \(\log w\) up to that point is at most \(3b(W)/m\). This proves the required smallness, including on the mixed boxes. Zero inputs give zero throughout by continuity.

Put \(L_j=L(w(K_j))\) as long as the cost is positive. The short step multiplies the lower bound on \(L\) by \(r\). Thus (7) and (10) give
\[
 L_{m+1}\ge r\left(L_m-\frac{3b(W)}m\right),\qquad
 L_{m+1}-A\ge r(L_m-A).
\]
The starting hypothesis persists. Multiplying the consecutive factors gives
\[
 K_n\le \phi\left(e^{-A}\left(e^A w(K_m)\right)^{n/m}\right)
 \quad(n\ge m,\ m\ge M,\ K_m\le\phi(u)).                                  \tag{11}
\]
If any cost is zero, all subsequent costs vanish, which also proves (11) in that case. For any \(0<d\le\phi(u)\) with \(K_m\le d\), \(q=e^A w(d)<1\), and \(\exp K_n-1\le 2e^{-A}q^{n/m}\). This is the promised finite implication for every allowance strictly below \(K_*\).

### 6. An explicit multiplier

Take \(u=61/2000,\ W=153/5000,\ M=2048,\ A=3488/1000,\ D=591/10000,\ C=169/10\). The inequality \(D>1/17\) compares the initial allowance to the longer-side case of YM-R134L. Only the upper bound on \(D\) enters the decay proof. In addition to (10), the checks give \(D<\phi(u)\), \(CD=99879/100000<1\), and
\[
 A+(u+u^2)(1+L(u)-A)<\log(2C).
\]
To pass from (11) to (1), set \(\theta(w)=w\phi'(w)/\phi(w)\). The inequalities
\[
 2w/(1+w+w^2)\le\phi(w)\le2w/(1+w)
\]
follow from \(\log z\ge2(z-1)/(z+1)\) for \(z\ge1\) and differentiation of the upper difference. See also `ledger/evidence/YM-R134L/Calibration.lean:35–54`. Thus \(\theta(w)\ge(1-w)/(1+w^2)\ge1-w-w^2\). For \(0<w\le u\),
\[
 \log(C\phi(w))+\theta(w)(L(w)-A)
 \ge \log(2C)-A-(w+w^2)(1+L(w)-A)>0 .
\]
The loss increases with \(w\) because its derivative is \(w+(1+2w)(L(w)-A)>0\). For \(t\ge1\) put \(w_t=\exp(-A-t(L_m-A))\). The last display says precisely that \(\log(C\phi(w_t))/t\) is decreasing. Apply it at \(t=n/m\) in (11), proving (1). For \(0<d\le D\) and \(K_m\le d\), put \(z=(Cd)^{n/m}\). Then \(C K_n\le z\le CD\), so \(K_n\le D\). The same exponential inequality as in `ledger/evidence/YM-R134L/Native.lean:42–55` gives
\[
 \frac{Z(n,2n,2n,2n)^2}{Z(2n,2n,2n,2n)}-1
 = e^{K_n}-1\le\frac{K_n}{1-K_n}\le \frac{z}{(1-D)C}
 =\frac{100000}{1590121}\,z<\frac34 z .
\]
The last strict inequality leaves room for a common sampled matrix at the two native lengths.

### 7. What is sharp

For a symmetric array with exact finite axis spectra, take \(p\) at length \(m\) on the three transverse sides \(2m\), \(q\) at twice that length on the same box, and \(\rho\) at length \(2m\) with other sides \(m,2m,2m\). Define the signed local expression \(\mathcal V_m\) by adding the three coordinate derivatives from (6) at \(r=1\) and the short derivative from (3), all evaluated before any side changes. Every spectrum is held fixed on its own axis. This is a formal sum. No joint real-time observable with that derivative is given or required. At \(K_m=\phi(w)\), \(0<w\le1/4\),
\[
 \begin{split}
 \mathcal V_m
 &=3(K_m+H(q)-2H(\rho))-\big(2H(p)-H(q)-K_m\big)\\
 &\le w\phi'(w)\big(3b(w)-L(w)\big).
 \end{split}                                                             \tag{12}
\]
The right side is also the derivative of the scalar upper recurrence (7) at \(r=1\). The construction in `ledger/evidence/YM-R138/global-traces.md` approaches equality at the **fixed** cost \(\phi(w)\) on the entire positive integer grid. In particular a strictly positive correction from \(H(\rho)\), uniform in these data at fixed cost, would need more structure. This leaves open improvements based on consistency between different starting boxes, or on specific properties of the Wilson integrals.

### 8. Exact constants and replay

The design is `tasks/YM-R138-constants.md`. From the plan folder, the author ran the following command with one reserved CPU. The record is `ledger/evidence/YM-R138/constants.txt`.

```sh
nice -n 19 python3 -I -B ledger/evidence/YM-R138/constants.py
```

The first computation evaluates \(2\sum_{k=0}^{199}z^{2k+1}/(2k+1)\), \(z=(x-1)/(x+1)\), and adds at most \(2z^{401}/(401(1-z^2))\) to the upper endpoint. Integrate the finite geometric expansion of \(2/(1-z^2)\) to get this bound. The second encloses the integral of \(1/t\) by midpoint and trapezoid sums on 1024 equal subintervals after splitting off factors of two. Convexity gives the signs. The code rounds the enclosures outward with rational arithmetic, checks independent strict signs and interval overlap, and prints outward bounds in units of \(10^{-9}\). Both methods passed all 11 comparisons. In particular \(0.03063<w_*<0.03066\), and the two cost checks give the narrower interval \(0.059402774\le K_*\le0.059459154\).

## Not done / not checked

**GAP:** No bound on the cost along a physical trajectory is supplied. The matching example is an artificial family of exact positive traces. Its ranks can grow without an a priori local dimension constraint. It supplies no obstruction specific to Wilson theory, no lower bound on the finite difference \(K_{m+1}-K_m\) and no claim about a continuum spectrum. The separate arithmetic check and the mathematical reports do not constitute formal certification of the argument.

## Resume here

For formalization, separate (2) from the exchange proof. Derive the two axis bounds on finite spectra by differentiating \(\log w_v/v\) and \(E(v)/v\). Keep the inverse branch explicit through \(w=z/(1+\sqrt{1-z^2})\). Then reuse the fixed-geometry moment limits and axis cycle of YM-R134L. An independent reader should check the global construction before using any sharpness claim. A useful next question is whether many consecutive boxes can approach (12) together under one common local Wilson action.
