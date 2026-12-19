# YM-LEM8v — Buffered local weak mixing for the compact Wilson fiber, and the all-function obstruction

## Proposed result

On the actual compact projected SU(2) Wilson fiber, the conditional tail of YM-LEM8u and the convex good-chart comparison of YM-LEM8j–k imply a local weak spatial mixing estimate for bounded observables, conditional on a good coarse patch. The comparison uses only a buffered finite chart window around the observable. It pays its probability of a fine-chart failure explicitly and allows arbitrary fine exterior values outside a fixed further reset margin.

For a local cell support $T$, an inner buffer of radius $r$, and a fixed-thickness shell, let $U$ be their union and suppose all its cells satisfy the coarse eligibility condition of LEM8u. Provided the reset neighborhoods of these cells fit inside the free chart region, the target marginal is uniformly within
$$
 \epsilon(U,r)\le |U|A_b e^{-\beta_W e_*}
                      +C\beta_W |U|e^{-a r}                 \tag{1}
$$
of the target marginal of the auxiliary convex law. The constants are independent of the torus. For polynomial-in-$\beta_W$ supports a buffer of radius proportional to $\beta_W$ gives exponential accuracy in $\beta_W$. A further variant permits arbitrary pinning patterns within the reset window when the prescribed values there are sufficiently close to their reference chart values.

The conditional rare-failure tail and connected-cluster bound alone cannot imply all-function maximal correlation or a uniform fiber Poincare inequality. Section 4 gives an explicit hidden-intensity counterexample to such a probabilistic inference even when the remaining, good continuous variables are independent. This is not a counterexample to the Wilson model itself.

## Labels

- **conjectured**: the local weak mixing and supergood-pinning variants, conditional on the new paper estimates of LEM8u, LEM8j and LEM8k.
- **conjectured**: the elementary counterexample and its block-variance calculation; the derivation is included in full.
- No computation or formal verification was used.

## Evidence

### 1. A finite buffered window on the actual fiber

Fix the entire coarse field $c$. Let $\mu_c$ be its compact chart conditional law and $\nu_c$ the auxiliary convex law of LEM8j, on the product of good logarithm balls (radius $r_0$), deleting just those type-two terms whose reference coarse plaquette angles exceed its threshold $\delta_0$. Write $R$ for a common fixed radius sufficient to cover all interaction supports; increase it to include their reference coarse face locations when necessary.

Use LEM8u (6) with $b=r_0$, and call its reset radius $R_b$, coarse-angle threshold $\delta_b$, tail constants $A_b,e_*>0$. Decrease $\delta_b$ to be at most $\delta_0$ and enlarge the fixed eligibility neighborhood to cover the reference coarse faces of every term touching the intended good region. These changes preserve the conditional estimate. The event of a coordinate leaving its product good ball is contained in $w_i\ge b^2$.

Let $T$ be a finite target cell set and put $C=T^{+r}$, its radius-$r$ enlargement, and $U=C^{+R}$. Conditional on arbitrary independent fine-chart exterior values $\sigma$ outside a free region $W$ with $W\supset U^{+R_b}$, consider the event $G_U$ that all chart cells in $U$ lie in their good product balls. Assume the specified coarse eligibility for each cell of $U$ and fitting reset neighborhoods. For every such exterior, the uniform conditional tail of LEM8u gives
$$
 \mathbb P_{\mu_c^\sigma}(G_U^c)
 \le |U|p_b,\qquad p_b=\min(1,A_b e^{-\beta_W e_*}).
 \tag{2}
$$
This is a local volume charge in $U$, independent of the full torus and values elsewhere. No conditional independence of failures is used.

Condition in addition on all chart cells outside $C$ and on $G_U$. On this event the shell $S=U\setminus C$ is good, and all variables of $C$ are restricted to their good product balls. Every potential term touching a free cell of $C$ depends only on chart arguments within $U$, where these variables and the fixed shell values are good. Every relevant type-two reference coarse plaquette is below $\delta_0$ by the local coarse hypothesis, so no such term is deleted by $\nu_c$. The actual conditional density of the free coordinates in $C$, with these good shell values and the event $G_U$, is exactly the corresponding conditional density of $\nu_c$. Values outside $U$ can be replaced by any good comparison values, because none affect a term touching $C$.

For a fixed shell assignment, compare the target marginal of this conditional convex law to that of $\nu_c$ by varying the shell cells one at a time. Other exterior comparison values do not affect the conditional density on $C$. The hereditary convex comparison (LEM8k (3)) bounds the total variation response of the entire target $T$ to one changed good shell cell $j$ by $C\beta_W e^{-a d(j,T)}$, uniformly in all other prescribed good values. Averaging over the exterior of the auxiliary reference law gives
$$
 \|\nu_c(\cdot_T\mid\text{given good shell})-\nu_c(\cdot_T)\|_{\rm TV}
 \le C\beta_W\sum_{j\in S}e^{-a d(j,T)}
 \le C\beta_W |U|e^{-ar}.
 \tag{3}
$$
The preceding argument compares arbitrary bounded target tests, not just a single linear field coordinate. In particular no extra factor for the number of coordinates in the target enters (3) beyond the shell count.

Decompose the actual target marginal as its conditional marginal given $G_U$ and the marginal of $G_U^c$, with their actual weights. On $G_U$ every shell assignment gives (3), which can be averaged over the conditional exterior and shell laws. On the failure event bound TV by one. Equations (2)–(3) prove (1), capped by one, for every arbitrary exterior $\sigma$ outside $W$. No factor inverse to the probability of $G_U$ appears. The same proof compares any two such exterior assignments at cost at most $2\epsilon(U,r)$.

### 2. Local covariance and conditional-variance consequences

For a bounded real function $f$ supported on $T$ at fixed $c$, put $a_f=\operatorname{osc}(f|c)$. Its actual conditional expectation given the chart exterior of $W$ differs from the constant $\nu_c f$ by at most $a_f\epsilon(U,r)$. Consequently
$$
 \operatorname{Var}_{\mu_c}(\mathbb E_{\mu_c}[f\mid z_{W^c}])
 \le a_f^2\epsilon(U,r)^2 .
$$
The total variance decomposition gives the actual local defective resampling identity
$$
 \operatorname{Var}_{\mu_c}(f)
 \le \mathbb E_{\mu_c}\operatorname{Var}_{\mu_c}(f\mid z_{W^c})
       +a_f^2\epsilon(U,r)^2 .                         \tag{4}
$$
For an arbitrary square-integrable $g$ supported outside $W$, covariance by conditional expectation and Cauchy-Schwarz yields
$$
 |\operatorname{Cov}_{\mu_c}(f,g)|
 \le a_f\epsilon(U,r)\sqrt{\operatorname{Var}_{\mu_c}(g)}.
 \tag{5}
$$
Taking $g$ bounded also yields a two-oscillation spatial comparison.

For a box-shaped target of side $m$ the window cardinality is at most $(m+2r+2R)^4$ in fitting geometry. If $m$ is bounded by a fixed power of $1+\beta_W$, take $r=\lceil e_*\beta_W/(2a)\rceil$. Then (1) is bounded by $Ce^{-c\beta_W}$ for sufficiently large $\beta_W$ (decrease $c>0$ to absorb the fixed polynomial and prefactor). Thus a locally good coarse patch and an exterior buffer of order $\beta_W$ give actual conditional local weak mixing with exponentially small error at this single step. At larger supports the explicit volume factor in (1) must still be paid.

If the coarse field is random, the eligibility condition for $U$ is a fixed event of the coarse field. On its complement use the variance bound $a_f^2/4$ for a variable of oscillation $a_f$. For an oscillation bound uniform in $c$ this gives directly
$$
 \mathbb E_c\operatorname{Var}_{\mu_c}(\mathbb E[f\mid z_{W^c},c])
 \le a_f^2\left[\epsilon(U,r)^2+\tfrac14\mathbb P_c(U
     \text{ is not eligible})\right].
 \tag{6}
$$
The coarse exception is left explicit, rather than suppressed by a claim of independence or by treating the coarse field as deterministic everywhere. The fine failure charge in (1) and (6) uses only the local window.

### 3. Extension of the reset to sufficiently good pins

Here is a useful strengthening of the conditional tail when a window intersects already prescribed cells. Fix a target failure threshold $b>0$ and the constants and fixed reset radii from LEM8u. There is a smaller fixed pin threshold $b_{\rm pin}>0$ such that (6) of that note continues to hold, with possibly changed fixed constants, under arbitrary whole-cell pinning patterns inside the reset neighborhood if every prescribed cell there has $w_h\le b_{\rm pin}^2$. The target cell must be free. Values prescribed outside the neighborhood remain arbitrary. Take the same fixed coarse eligibility, possibly decreased below the prior threshold.

To prove this, let $M_j$ in the local reset argument now be the sum of $w_h$ over **free** centers within radius $2jR$ about the free target $i$. On its bad event $M_0\ge b^2$. The same polynomial upper cell bound proves that a radius $j<J$ has shell free mass increase at most $\eta M_j$. Let $B_j$ be the same reset cube, and let its free subset be $B_j^{\rm free}$. Sum the local coercivity witnesses (1) of LEM8u only over free centers in the inner radius-$2jR$ cube. All their witness supports are inside $B_j$.

Some of those witnesses may now depend only on the prescribed cells of $B_j$. Their total action is at most $C_2 b_{\rm pin}^2|B_j^+|$ by the upper local action estimate of LEM8ur Section 2 (the pinned-only witnesses are type zero or one, with flat reference). They do not change in a reset of free cells. Removing them from the old touched-action lower bound leaves
$$
 \sum_{p\text{ touching } B_j^{\rm free}} S_p(z)
        \ge \gamma_1 M_j-C_2 b_{\rm pin}^2|B_j^+| .
$$
All other witnesses in the lower bound indeed have support meeting the free subset. After replacing only those free coordinates by their product Haar-ball values near reference, the new touched action is at most
$$
 C_1\big[45\zeta^2|B_j|+b_{\rm pin}^2|B_j^+|
            +(M_{j+1}-M_j)+\delta^2|B_j^+|\big] .
$$
The first term is the reset free interior, the second pays all prescribed small coordinates within the enlarged reset, the third pays unchanged free coordinates in its shell, and the last is the reference coarse angle cost. Prescribed cells elsewhere cannot affect terms touching the reset free subset by locality. Choose $\eta$ so $C_1\eta\le\gamma_1/4$, and then choose the fixed $\zeta,b_{\rm pin},\delta>0$ sufficiently small that the other three new terms and the old pinned-witness subtraction together cost at most $\gamma_1 b^2/4$ for the finitely many radii. This again gives a uniform action improvement at least $\gamma_1 b^2/2$.

The inverse Jacobian ratio bound and conditional normalization are unchanged. The reset product Haar ball on the free subset has volume at least the volume of the same ball on the full cube because Haar is probability measure. Thus the tail proof of LEM8u applies to the free target at every such pinned assignment, with constants uniform over the pinning pattern. This argument treats only whole-cell pins; all independent coordinates of each such cell are prescribed. Take the pin threshold below the good chart radius so these pinned cells themselves lie in the good chart.

This strengthening permits the buffered marginal proof of Sections 1–2 when some cells of the window and reset margin are already prescribed at these smaller values. The good event then concerns just its free coordinates, the comparison law is conditioned on the same good pins (and any prescribed values farther away may be clipped to their reference if needed, without affecting terms touching the core). The finite shell comparisons work with the additional common good pins by the hereditary LEM8k estimate. The resulting TV and local variance bounds keep the same form with the strengthened tail constants. Arbitrary outside-good pins inside the reset neighborhood still require separate treatment.

### 4. Why the rare-failure estimate alone is insufficient for all-function contraction

Consider a finite lattice of $V$ sites with a hidden fair Bernoulli variable $H$. Given $H$, choose the binary failure variables $X_i$ independently with probability $p_0=p/4$ if $H=0$ and $p_1=p/2$ if $H=1$, where $0<p\le1$ is fixed (or take $p=e^{-\beta}$). Append to each site an independent continuous good variable with an independent strongly log-concave law, independent of $H$ and every $X_i$. This finite measure is strictly positive on its product of discrete and continuous states. It is an illustrative nonlocal mixture, not the compact Wilson fiber.

After arbitrary exterior pins on failure and good variables, the posterior mixture over $H$ still makes every unpinned site's conditional failure probability at most $p/2$. For any finite set of unpinned sites the probability that all of them fail is at most $(p/2)^k$, by averaging conditional independent probabilities given $H$. Thus it satisfies even a single-site uniform conditional tail and the standard exponentially small connected-set bounds. Given the entire failure information the remaining good variables have independent convex laws.

Nonetheless two distinct failure indicators have covariance $p^2/64$ by their shared hidden intensity. Each has mean $3p/8$ and its normalized covariance with the other is
$$
 \frac{p}{24(1-3p/8)}>0,
$$
independent of their distance. More seriously, on a large block of sites let $f_A$ be the indicator that its empirical failure density exceeds $3p/8$. Conditional on either value of $H$, its error in predicting $H$ is at most $\exp(-|A|p^2/32)$ by the independent Bernoulli Hoeffding bound. For two disjoint and arbitrarily separated blocks with increasing sizes, these two predictors converge in $L^2$ to the same nonconstant $H$, and their normalized correlation tends to one. The rare individual failures alone therefore do not supply a uniform all-function spatial bound.

The failure of a uniform block Poincare inequality is also explicit. Let $f=\mathbf1_{\sum_i X_i\ge(3p/8)V}$, whose variance tends to $1/4$ as $V\to\infty$ at fixed $p$. For an update block of $m$ sites with $m\le pV/16$, its conditional variance given the outside is zero unless the outside failure count lies between $(3p/8)V-m$ and $(3p/8)V$. Under $H=0$ that lower boundary is at least $pV/16$ above the outside mean; under $H=1$ the upper boundary is at least $pV/16$ below the outside mean. Hoeffding bounds the probability of the ambiguous interval by $e^{-p^2V/128}$ (integer rounding can be handled by defining the threshold as a real inequality). Thus the normalized average of all translated $m$-site cube conditional variances is at most
$$
 \frac{V}{4m}e^{-p^2V/128}\longrightarrow0 .
$$
This directly exhibits a charge residing in random failure information even when all good free variables mix perfectly. The example does not have the finite-range Wilson specification; its role is to delimit a deduction from the tail and cluster hypotheses alone. A full compact-fiber result needs an additional control of the actual distribution of failure information, or a coupling of the full local updates that pays this information within their geometry.

## Scope and next use

Equations (1), (4) and (5) are actual bounded-observable local mixing statements on the compact conditional fiber, not just estimates on its auxiliary good law. Their price is a local failure-window probability and an explicit coarse eligibility condition. They remain meaningful for supports and buffers polynomial in $\beta_W$, while larger physical windows require further improvement. A candidate next comparison is to exploit the supergood-pin extension in block updates with localized exceptional pins, and then control their random occurrence rather than discarding all failure information. Neither (1) nor the counterexample settles the full all-function projected Wilson fiber problem.

## Review targets

Verify the exact conditional density on the inner core when conditioning on $G_U$ and its good shell (all touching deleted-reference terms must be absent by local coarse eligibility); the probability charge without conditioning-denominator loss; the hereditary convex marginal comparison and coarse excursion term. For the supergood-pin reset, check the subtraction of pinned-only witnesses in the old energy bound and the uniform positive product Haar reset volume. Independently reproduce the all-function counterexample and clarify that its nonlocal mixture nature limits the scope of the obstruction.
