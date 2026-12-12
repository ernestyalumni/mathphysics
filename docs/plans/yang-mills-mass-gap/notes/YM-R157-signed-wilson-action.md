# YM-R157 | A signed Wilson action test with a fixed physical multiplier

## Result

We can state the unresolved six-percent condition using just an integral of **mean total actions on two finite tori**. The equivalence allows changing the fixed physical length. In one direction we lose a factor of at most 70. A second equivalent condition allows short parameter intervals and doubling the width between tests. It has a local version requiring a signed derivative estimate only in an open crossing band. None of the sufficient estimates is known along the physical trajectory.

## Labels

**kernel-checked** for the finite identities, comparison theorems and abstract filter statements named below. **conjectured** for using them to obtain a new physical estimate. The November interpretation is conditional on the identification of the underlying integrals and on additional return and attachment data. No physical mass gap is asserted.

## Evidence

### 1. The finite boxes

Use the compact matrix group and product probability Haar law of YM-R134L. Let \(Z_h=Z_t(h,2b,2b,2b)\) be its isotropic partition integral at bare parameter \(t\) and spatial side \(2b\), suppressing their dependence. Let \(S_h\) be the action **including all faces** and \(\mu_h\) the corresponding normalized Wilson probability. Write
\[
 K_b(t)=2\log Z_b-\log Z_{2b},\qquad
 D_b(t)=\mathbb E_{\mu_{2b}}S_{2b}-2\mathbb E_{\mu_b}S_b.
\]
All four dimensions of the long box are \(2b\). We do not compare two cutoffs with separately running parameters.

In Price.lean the action is the graph action itself. In the staged AxisEnergy.lean lines 56–63, full_energy counts all \(i<j\) including faces through the cut direction. For a continuous mark \(w\) independent of \(t\), the derivative of the unnormalized marked integral is the negative of the marked integral with mark \(wS_h\). Compactness supplies a uniform bound for the derivative on each compact parameter interval. Taking \(w=1\) and dividing by the positive partition integral gives log_box_deriv. Signed.lean then gives
\[
 K_b(0)=0,\qquad K_b'=D_b,\qquad
 \int_s^t D_b(u)\,du=K_b(t)-K_b(s).                              \tag{1}
\]
These are oriented integrals. With a mean price per face the scale factor in the difference is \(96b^4\), as in YM-R154. The code uses the total action directly. In particular cancellation in (1) is allowed.

### 2. Two ways to pass a step

For \(s\le t\) and \(K_b(s)\le l<1/34\), either of the following suffices for \(K_b(t)\le1/34\).
* The signed integral in (1) is at most \(1/34-l\).
* Whenever \(s<u<t\) and \(l<K_b(u)<1/34\),
  \((t-s)D_b(u)\le1/34-l\).

For the second test, if the endpoint were above the cap, the first time at the cap would be strictly before \(t\). Start at the last hit of the lower level before this first hit. Between them the cost stays in the open band. The mean value theorem would produce a strictly excessive response. This is YMR157.crossing in Cross.lean. It needs no monotonicity. Only the integral alternative can be evaluated from the two mean-action curves alone without first locating the band.

Start at an integer \(b_0\ge512\) and bare parameter zero. End this first step at \(t_0\ge0\) with \(l=0\). At each subsequent step \(i\) double the width, use \([t_{i-1},t_i]\) and set \(l=1/68\). Allow equal successive endpoints. Indeed at \(t_{i-1}\), with \(c=1699/100\), the finite growth theorem gives
\[
 K_{2b}\le c K_b^2\le c/34^2<1/68.
\]
Theorem at_level in Dyadic.lean closes the induction for a finite schedule with either choice at each step. With final width \(b_k\) and final parameter \(t_k\), terminal_ratio gives for **every integer** \(n\ge b_k\)
\[
 \frac{Z_{t_k}(n,2n,2n,2n)^2}{Z_{t_k}(2n,2n,2n,2n)}-1
 \le\frac{425}{6796}\,(1/2)^{n/b_k}.                               \tag{2}
\]
The hypothesis is a list of verified step bounds. The fact that a list can be specified is insufficient.

### 3. What is equivalent

In RawRate.lean the event Six at \((t,m)\) means \(t\ge0\) and \(50 Z_m^2\le53 Z_{2m}\) with spatial side \(2m\). Net means \(m\ge512,\ t\ge0,\ \int_0^t D_m\le1/34\). Reached means a schedule as above ending exactly at \(t\) at a width **at most** \(m\). An empty list of doublings is allowed. Then
\[
  \operatorname{Net}(t,m)\ \Longrightarrow\
  \operatorname{Reached}(t,m)\ \Longrightarrow\ \operatorname{Six}(t,m).
\]
The first implication uses one signed integral, the second uses (2). In the other direction theorems six_cost, geometric and net_of_seed give, for \(m\ge512\),
\[
 \operatorname{Six}(t,m)\ \Longrightarrow\
 K_m(t)\le99/1699<1/17\ \Longrightarrow\
 cK_{70m}(t)\le(99/100)^{70}\le1699/3400 .
\]
Here the middle growth step retains \(t\ge0\). For the log comparison, the Taylor sum of \(\exp(99/1699)\) through degree four already exceeds \(53/50\). Equation (1) gives Net at \(70m\). **This use of an existing seed cannot produce the first seed.**

Take any fixed gauge group and any filter of regulators with \(M\to\infty\) in the natural numbers. For each of the three events \(P\), form
\[
    \exists L\in\mathbb N,\ L>0,\qquad
    \text{frequently in that filter}\quad P(\beta(r),L M(r)).        \tag{3}
\]
Theorems frequent_iff and net_iff assert equivalence of these three **existence statements**. The forward witness for either conversion from Six is \(70L\). In reverse it is \(L\). There is no claim of equivalence at the same prescribed size. For the intended period-then-mesh filter, frequency means arbitrarily large returned periods each with arbitrarily fine hits. Each hit must witness all of its own tests at once. On other filters the meaning can differ.

### 4. Replay

The design and interpretation were recorded at 4b952ad0 and 65a67b43. The five sources, driver and verifier are at c98b9be2. Use the evidence root including YM-R134L and YM-R134Lr. The baseline is the axis replay of YM-R134Lr with transcript SHA-256 400184356f5612d77501abe872f03dd234296a724ca846aa7a73b2d85ba346c3. Regenerate the stage with YM-R134L/stage.py from October pin 3456e5e75cf8d4cd558955a5c7638fba2d68f464. The driver YM-R157/check.sh takes the evidence and staging directories, in that order. Run in the pinned offline Lean 4.35.0 mathlib image with fresh temporary modules. Pass the same two directories and the complete log to YM-R157/verify.py.

The clean run accepted 34 sources and 98 axiom reports. The 29-source prefix with 71 reports matched the recorded YM-R134Lr transcript after restoring its own closing line. All 27 new reports name only propext, Classical.choice and Quot.sound. The transcript is ledger/evidence/YM-R157/lean-audit.txt with SHA-256 692200f1ee59a0c3b57a1b4c4880c307a093c0f5d8b2452acf023d226af5c847. The verifier rejected changing a shared source digest, replacing an axiom in cost_deriv, removing the last line and adding an extra line. This is the investigator's replay. See YM-R157r for separate review status when available.

## Not done / not checked

GAP: no bound of the stated size on the signed integral or the response in its crossing region along the tuned coupling. No instantiation of (3) with a proof of its premise. No new formal bridge from the pinned finite boxes to the November public hierarchy or to a physically attached spectrum. The new inputs for a constructive approach are short intervals or crossing bands on a common parameter path. At \(t=0\) the tests are trivial and say nothing about a divergent bare coupling.

## Resume here

Try to control the positive response on each active interval after subtracting the contributions of the two short strips. A bound on the separate total actions has the wrong volume dependence. The opposite-mark test of YM-R155 and a signed estimate on the band impose different requirements. Failure of a sufficient test alone gives no counterexample.
