# R552cr. Actual temporal score comparison and local posterior overlap

**Status.** Paper reduction, separate from CQ's spatial buffer theorem.
Depends on the CL score construction, CM Section 4, CN Section 4,
the normalized CH face deletion bound, and CQ's distinction between
full temporal loss and conditioned spatial variance. No Wilson
temporal loss lower bound of the required physical size is proved.

## 1. What the remaining comparison requires

As in CL, fix a reveal coordinate, its actual history \(R_j\), probe
\(u\) and mixture parameter \(\theta\). Write \(\mu,\nu\) for the
full original field laws given \(R_j\) and \(R_j,U_j=u\).
Let \(X=Z_i\), \(Y=Z_{i+1}\) be consecutive full spatial slices
strictly after the probe slice, and \({\cal M}=(1-\theta)\mu+\theta\nu\).
The CL density ratio and score on \(X\) are
\[
 a=p_{j,X}(u)/q_j(u),\quad d_X=1+\theta(a-1),\quad
 g=(a-1)/d_X,\qquad e^{-48\beta}\le a\le e^{48\beta}.
\]
By the actual Markov arc in CL (2), the likelihood ratio for the
whole \((X,Y)\) marginal is \(a(X)\). Let \(O\) be every link other
than \(X\), including \(Y\). Then CN gives the exact averaged loss
and conditional spatial exposure
\[
 L_i=E_i-E_{i+1}=\left\langle E_{\cal M}\operatorname{Var}(g|Y)\right\rangle,
 \qquad U_i=\left\langle E_{\cal M}\operatorname{Var}(g|O)\right\rangle .
\]
CQ controls \(U_i\) by parallel spatial blocks. The missing
comparison with \(L_i\), or a required lower bound in terms of
\(E_i\), cannot follow by spatial factorization alone.

For a deterministic subset \(S\) of spatial links let
\[
 B=(Y,X_{S^c}),\quad
 W_i^Y(S)=\left\langle E_{\cal M}\operatorname{Var}(g|B)\right\rangle,
 \quad W_i^O(S)=\left\langle E_{\cal M}\operatorname{Var}(g|O,X_{S^c})\right\rangle .
\]
These satisfy \(W_i^O(S)\le W_i^Y(S)\le L_i\), and
\(W_i^O(S)\le U_i\). On the whole slice they reduce respectively
to \(L_i,U_i\) with the superscripts Y,O. More precisely the
difference between the latter two variance forms at any \(S\)
is the average variance of the extra conditional prediction of
\(g\) given \(O,X_{S^c}\), when only \(B\) is fixed.

There is an elementary obstruction to an abstract uniform reverse
comparison. Take a fair sign \(X\) and two conditionally independent
observations of it, each revealing \(X\) with probability
\(1-\delta\) and otherwise returning an erasure symbol. With
\(g(X)=X\), one observation leaves mean variance \(\delta\);
both leave mean variance \(\delta^2\). The ratio tends to zero
despite conditional independence of the two neighboring observations.
Consequently an all-law constant obtained only from Markovian
independence, or from comparing the two conditionals as projections,
does not suffice. This is a counterexample to that extra inference,
not a Wilson example.

## 2. A cross-copy score bound with actual future pins

For a fixed CL experiment and conditional base \(B\), draw two full
copies independently from \({\cal M}(\cdot|B)\). Let \(F\) be any
fixed field event in the first copy only, with no extra dependence
on probe parameters. The following extension of CM (7) holds:
\[
 \left\langle E_{{\cal M},{\rm pair}|B}
          1_F\,|g(X)-g(X')|^2\right\rangle
       \le M(10+288\beta)\mathbb P(F).                       \tag{1}
\]
Here the base itself is averaged under \({\cal M}\), brackets sum
the \(M\) retained coordinates of CL and integrate the original
history, \(q_j(u)du\), and \((1-\theta)d\theta\). Each first-copy
marginal recovers the full mixture after forgetting \(B\).

Proof. At fixed \(R_j,u\), set \(a_B=E_\mu[a|B]\) and
\(d_B=(1-\theta)+\theta a_B\); these are the marginal density
ratios by the actual Markov statement, since \(B\) is a function
of \((X,Y)\). In particular \(a_B\) has the same upper/lower
bounds as \(a\). The conditional cross variance uses
\[
 K(B,\theta)=E_{\cal M}[g^2|B]
       =\frac{E_\mu[(a-1)^2/(1+\theta(a-1))|B]}{d_B}.
\]
The conditional draw of the second copy gives exactly
\(E_{\cal M}[1_F K(B,\theta)]\) for its cross square. Split the
first-copy mixture into \(\mu\) and \(\nu\), without claiming
absolute continuity of the pinned full \(\nu\) with respect to
\(\mu\).

For the unpinned component, its \(\theta\) integral multiplies
the fixed field event in \(\mu\) by
\[
 \int_0^1(1-\theta)^2K(B,\theta)d\theta
                    \le 1+48\beta a_B.
\]
For \(a\le1\), both denominators are at least \(1-\theta\),
giving the bound one pointwise on that term. For \(a>1\) drop
\(1-\theta\) after using \(d_B\ge1-\theta\) and integrate
\((a-1)^2/(1+\theta(a-1))\), giving
\((a-1)\log a\le48\beta a\).
Averaging over \(q_j(u)du\) gives one for \(a_B\) pointwise in the
original \(B\), which is independent of the probe value in \(\mu\).

For the pinned component, the factor is
\[
 \int_0^1\theta(1-\theta)K(B,\theta)d\theta
 \le \int_0^1\frac{(1-\theta)a_B+\theta}{(1-\theta)+\theta a_B}d\theta
 \le 2+|\log a_B|\le2+48\beta .
\]
For \(a>1\), \(\theta(a-1)/d_X\le1\); for \(a\le1\),
\((1-\theta)(1-a)/d_X\le1\). These give the first integrand
upper bound. For the last elementary integral, use
\((a_B+1)\log a_B/(a_B-1)\le2+|\log a_B|\), with limit
two at one and otherwise check the cases \(a_B>1\) and
\(1/a_B>1\) by \(\log v\le v-1\). Averaging the pinned
law over \(q_j(u)du\) restores the original field given
\(R_j\). Thus the total cross-square term costs
\(M(3+96\beta)\mathbb P(F)\). The first-copy own-score
square costs \(M(2+48\beta)\mathbb P(F)\) by CM (7).
Multiply both by two using the squared triangle inequality
to get (1).

This argument permits completing each copy to all unobserved
fields conditionally on its own \(X,Y\). In particular an event
in either copy may involve its temporal neighbors and temporal
connectors, which are not restricted to the input slice. It
requires the mixture ratio to be a function of \(X\) on the
base/current/output marginal. A base depending on additional
past variables may violate this premise.

## 3. Exact posterior staple likelihood comparison

Fix \(B,\theta,R_j,u\) for the moment. Let \(x\) be the \(S\)
coordinates of the input slice and \(z=(r_e,s_e)_{e\in S}\)
be its adjacent temporal staples from the full exterior \(O\).
The conditional law of \(x\) given \(O,X_{S^c}\) is the exact
Wilson specification by CM Section 1 and CQ (1), because all
probe information is already in \(O\). It depends on the
additional exterior only through \(z\). Thus the conditional
variance given \(B,z\) has the same averaged value as that
given \(O,X_{S^c}\). Let \(m_B\) denote the law of \(z\) given
\(B\); its distribution is allowed to depend on the fixed
mixture experiment. With \(h(z)=(r_e+s_e)_{e\in S}\), the
conditional density of \(x\) given this exterior relative to
product Haar is
\[
 p_z(x)=\frac{\exp(\beta V_S(x)+\beta\,h(z)\cdot x)}{Z(z)}.
\]
Here \(V_S\) consists of just the spatial terms that depend
on \(x\), with \(X_{S^c}\) in \(B\) held fixed. The
conditional marginal of \(x\) is
\(p_B(x)=\int p_z(x)m_B(dz)\), positive and normalized.

Write \(k_x(z)=p_z(x)/p_B(x)\) for the posterior density of
\(z\) at fixed \(x\), relative to \(m_B\). The exact return
weight of two inputs is
\[
 {\cal K}_B(x,x')=\int k_x(z)k_{x'}(z)m_B(dz).
\]
The conditional-variance representations are
\[
\begin{split}
V_Y&=\tfrac12\int (g(x)-g(x'))^2p_B(dx)p_B(dx'),\\
V_O&=\tfrac12\int (g(x)-g(x'))^2{\cal K}_B(x,x')p_B(dx)p_B(dx').
\end{split}                                                    \tag{2}
\]
This is a score-specific exact gate: a positive average return
weight under the squared score-difference pair law is enough.
A worst-case lower bound at arbitrary pins is unnecessary.

The posterior \(k_x\) is an exponential family in *only* the
linear temporal staple coordinate \(x\):
\[
 k_x(z)=
  \frac{\exp(\beta h(z)\cdot x)/Z(z)}
       {\int \exp(\beta h(z')\cdot x)/Z(z')\,m_B(dz')}.
\]
The fixed spatial action cancels. At fixed finite \(S\) the
denominator is finite and positive even at arbitrary pins;
no reciprocal full-volume density bound is used.
Jensen's inequality for affinity and then Cauchy--Schwarz
give
\[
 {\cal K}_B(x,x')\ge{\cal A}(k_xm_B,k_{x'}m_B)^2
   \ge \exp\!\left(-\tfrac12{\rm KL}_{\rm sym}
                          (k_xm_B,k_{x'}m_B)\right).             \tag{3}
\]
Indeed \(\log{\cal A}\ge-\tfrac12{\rm KL}\) in either direction.
The symmetrized KL of these two posterior exponential families
has an exact expression:
\[
 {\rm KL}_{\rm sym}(k_xm_B,k_{x'}m_B)
       =\beta (x-x')\cdot(\bar h_x-\bar h_{x'}),\qquad
 \bar h_x=E_{k_xm_B}h(z).
                                                                    \tag{4}
\]
This includes the factor \(\beta\); there is no further factor
\(\beta\) multiplying KL. Writing \(\bar e_x=\bar h_x-2x\)
and applying Young's inequality to the two cross terms gives
\[
 -\log{\cal K}_B(x,x')
 \le \tfrac32\beta\|x-x'\|^2+
       \tfrac14\beta(\|\bar e_x\|^2+\|\bar e_{x'}\|^2).             \tag{5}
\]
Here squared norms sum over the links of \(S\). The staple errors
obey
\[
 \|\bar e_x\|^2\le
 2E_{k_xm_B}\sum_{e\in S}(|r_e-x_e|^2+|s_e-x_e|^2).
\]
These are actual temporal face chords. Equations (2)--(5) hold
for arbitrary deterministic \(S\), including overlapping
geometries and full slices; a displacement bound on \(x-x'\)
is still needed.

For a noncoplaquette set \(S\), or any set with the following
specific anchor property, choose for every \(e\in S\) one
spatial plaquette containing \(e\) and no other member of \(S\).
Its oriented spatial staple \(v_e\) is fixed by \(X_{S^c}\)
in the common base \(B\), and
\(|x_e-v_e|\) is exactly its spatial plaquette chord.
The same anchor is valid for both copies. It does not replace,
restrict, or identify either copy's temporal staples. In
particular this anchor construction needs no temporal gauge
transformation. The triangle inequality for squared chords
gives
\(\|x-x'\|^2\le2\sum_e(|x_e-v_e|^2+|x'_e-v_e|^2)\).
Substitution in (5) yields the explicit score-pair cost
\[
 -\log{\cal K}_B(x,x')
 \le 3\beta\sum_{e\in S}(|x_e-v_e|^2+|x'_e-v_e|^2)
  +\frac\beta2 \sum_{\xi=x,x'}E_{k_\xi m_B}
            \sum_{e\in S}(|r_e-\xi_e|^2+|s_e-\xi_e|^2).
                                                                    \tag{6}
\]
The coefficient is \(3\) for each spatial anchor cost and \(1/2\)
for each conditional temporal-face cost. Arbitrary contiguous
blocks need not admit such anchors for their interior links.
For those blocks one must supply the displacement bound in
(5) by another argument.

## 4. An unconditional local nonlinear comparison, with no bad-set subtraction

Fix deterministic anchored \(S\) and write \(W=W_i^Y(S)>0\).
Normalize the CL averaged pair law by the squared score
difference divided by \(2W\), giving a probability \(\omega\).
Under this probability the ratio \(W_i^O(S)/W\) is exactly the
expectation of \({\cal K}_B\). Equations (3)--(6) and Jensen
give a lower bound by the exponential of minus the
\(\omega\)-mean plaquette costs in (6), completing each pair
to its full conditional field as needed. If this mean is
uniformly bounded on the actual retained score experiments,
it immediately gives a uniform positive fraction of the
local variance \(W\). This is a precise Wilson-specific
temporal likelihood/score gate.

There is a weaker bound available from CH and (1) alone.
Put \(L_\beta=e^\beta/c_4(\beta)\). For a single actual
plaquette cost \(J_p=\beta|U_p-1|^2\), CH's simultaneous
normalized deletion applied just to this face gives
\(\mathbb P(J_p>t)\le L_\beta e^{-t/2}\).
This follows from \(1-\operatorname{ReTr}(U_p)/2=|U_p-1|^2/2\).
The sphere cap estimate in CQ gives \(L_\beta\le C\beta^{3/2}\)
for \(\beta\ge1\).

Apply (1) to the event \(J_p>t\) in either copy. Each
expectation in the last sum of (6) can be evaluated by
completing that copy from its own \(B,x\); the score-pair
weight depends only on the two inputs and base. Consequently
\[
 \omega(J_p>t)\le\min(1,H e^{-t/2}),\qquad
 H=\frac{M(10+288\beta)L_\beta}{2W}.
\]
In particular
\(E_\omega J_p\le2(1+\log^+H)\), by integrating this elementary
tail bound. There are two spatial anchor costs per link in
(6), each with coefficient three, and four temporal costs
counting both endpoints and both temporal faces, each with
coefficient one half. The total multiplier is
\(2\cdot3\cdot2+4\cdot(1/2)\cdot2=16\).
Thus
\[
 \boxed{\displaystyle
 W_i^O(S)\ \ge\ W\,\exp[-16|S|(1+\log^+H)] .}                    \tag{7}
\]
This is an unconditional bound on the *actual* mixture score
variances through both averages, using no uniform good-pin
claim and no rare-case absolute subtraction. For a fixed
number of updated links its small energy cost is a power
of the ratio to \(M(10+288\beta)L_\beta\), rather than an
exponential in the full spatial volume or in \(\beta\)
alone. The power \(16|S|\) is large, and a priori (7)
does not survive the physical return in the form required
by CN (9). In particular it does not compare \(W_i^Y(S)\)
to the original temporal loss \(L_i\). If \(W=0\), the
nonnegative variance inequality is trivial without defining
\(\omega\). No bound is claimed for a nonanchored subset
from this face-cost argument.

The potentially much stronger target left by (6) is not
an all-exterior uniform density estimate. It is a controlled
mean cost under the squared score-difference pair law.
A separate propagation or exposure argument would then
be needed to place enough of \(L_i\) into local \(W_i^Y\)
forms and compare them with \(E_i\).

## 5. Exact local gradient budget in the CL experiment

A separate score-specific identity removes the number \(M\)
of probe coordinates from an *upper gradient budget*. At a
link \(e\) of \(X=Z_i\) take the tangent derivative on its
unit quaternion. The finite-regulator conditional density
of every probe has a smooth positive version in \(X\),
by integrating the continuous Wilson density on the
compact other variables. Since \(q_j(u)\) is independent
of \(X\), differentiation gives
\[
 \nabla_e g=\nabla_e a/d_X^2
                =a\,\nabla_e\log p_{j,X}(u)/d_X^2,\quad
 \int_0^1(1-\theta)a^2/d_X^3\,d\theta=a/2 .                     \tag{8}
\]
The last scalar integral follows by \(t=1+\theta(a-1)\);
at \(a=1\) it is one half by continuity. Consequently the
bracket gradient energy at this link is exactly
\[
 \left\langle E_{\cal M}|\nabla_e g|^2\right\rangle
 =\tfrac12\sum_{j\ {\rm retained}}
 E_{R_j,X}\int p_{j,X}(u)|\nabla_e\log p_{j,X}(u)|^2du .          \tag{9}
\]
For all reveal coordinates, the conditional gradient scores of
\(p(U_j|C,U_{<j},X)\) are martingale differences under the
joint revealed-list law at fixed \(C,X\): each derivative
integrates to zero under that coordinate's own normalized
conditional density. Their gradients sum to the gradient
of the joint log density of the earlier revealed list.
Orthogonality gives its Fisher gradient norm squared
exactly as the sum in (9). Keeping only a subset of
coordinates can only decrease the sum. This uses actual
conditional histories, not independent replacement probes.

By CL (2) the future arc conditioned on \(X,C\) contributes
no factor to the conditional law of the earlier probe list.
The spatial potential of \(X\) also cancels in that
conditional density. At a single link, the only
earlier-arc weight differentiated is its backward temporal
face. Its tangent score is the vector
\[
 F_e=\beta[r_e-(x_e\cdot r_e)x_e].
\]
Differentiating the normalized past conditional integral
shows that the gradient of the joint log probe density is
\(E[F_e|C,X,U]-E[F_e|C,X]\) for the entire probe list \(U\).
Thus (9) is bounded above by
\[
 \tfrac12 E\!\left|E[F_e|C,X,U]-E[F_e|C,X]\right|^2
 \le\tfrac12 E|F_e|^2
 \le\tfrac12\beta^2 E|r_e-x_e|^2 .                             \tag{10}
\]
All expectations here are under the issued full Wilson
measure. There is no conditioning penalty in the last
expectation. Using CH directly as in Section 4 gives
\(E[\beta|r_e-x_e|^2]\le2(1+\log^+L_\beta)\), hence
(10) is \(O(\beta(1+\log(2+\beta)))\) per link, uniformly
in volume. If the R83d uniform single-face mean estimate
is available for the present untwisted Wilson family, it
improves this to \(O(\beta)\). Summing across a slice
costs its number of spatial links rather than multiplying
that number by the number of revealed probe coordinates.

Equation (10) is an upper Fisher/gradient budget and
not a lower Poincaré estimate for the score. Turning it
into a uniform relative-energy bound for the weighted
cost in (6) would need further score regularity. For
example a comparison controlling the local gradient
budget relative to its own variance, or the persistence
of its low angular modes, could help. No such estimate
has been assumed.

## 6. Gauge-invariant obstruction to a local exposure step in an arbitrary law

There is a second useful abstract filter. Choose \(N\) odd
disjoint plaquette loops with disjoint links. Conditional on
a latent fair sign \(s\), give each loop the class density
proportional to \(\exp(s\kappa\operatorname{ReTr}U_p/2)\) for
fixed \(\kappa>0\), all others Haar, independently in loop
variables. The mixture on link variables is strictly positive
and gauge invariant. Each loop trace sign has a positive
fixed bias \(m\) toward \(s\) conditional on that sign.
Take the gauge-invariant binary score which is the majority
sign of the \(N\) traces, and an independent output \(Y\).
Its variance and temporal conditional variance are one by
the symmetry of the mixture. A deterministic local subset
of links touching at most \(k\) of these loops leaves all
other trace signs observed in its complement. If their
signed sum has magnitude greater than \(k\), the score
is exactly fixed by the complement. For fixed \(k\), or
\(k\le m(N-k)/2\), a bounded-variable exponential Markov
estimate (Hoeffding) bounds the exceptional probability
by \(e^{-m^2(N-k)/8}\). The local conditional variance
therefore tends to zero despite the full temporal
conditional variance remaining one. This example is not
the issued ordinary Wilson law; its purpose is to rule
out treating gauge invariance or positivity of all local
densities as enough to deduce the missing global temporal
loss exposure.

The developments here identify two new concrete gates:
bounded score-pair staple/anchor cost for comparing
local unobserved-neighbor and full-neighbor variance
in the actual law, and a separate lower exposure of
enough temporal loss in those local pairs. The upper
gradient budget may constrain such localization but
does not replace either lower bound. The physical
signed comparison and continuum gap remain open.
