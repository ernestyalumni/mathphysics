# YM-LEM8wr2 — Observed noisy-coarse failures and averaged posterior score control

## Proposed result

For the specific noisy projected map of YM-LEM8w (deterministic factor-two projected SU(2) link followed by independent central noise with precision proportional to the fine Wilson coefficient), there are three additional conditional consequences.

1. The joint fine Wilson curvature tail of YM-R473 implies a joint exponential tail for high observed coarse plaquette angles and hence for connected noneligible cell sets, by finitely many local fine-curvature or noise witnesses per observed failure.
2. The stationary bounded-local posterior coupling of YM-LEM8x extends to these 49-coordinate relative-variable posterior laws. When averaged over the actual noisy output, its ineligible-patch charge is bounded by the observed bad-plaquette tail. This yields an averaged off-diagonal output log-density Hessian estimate, with exponential decay in mesoscopic cube units and an explicitly small failure floor.
3. On a locally good observed patch about a changed exterior link, disjoint from an arbitrary resampled output cube, the pointwise posterior score estimate of LEM8w can be integrated to bound the actual output cube conditional TV response to that one link change. The internal cube values in this estimate may be arbitrary.

These are conditional statements for the specific one-step noisy projected model. The additive remote probability floor and the distinction from the native November weighted-path and tag kernel remain essential.

## Labels

- **conjectured**: the joint observed witness tail, posterior stationary extension, averaged derivative bound and restricted conditional influence estimate below.
- The R473 joint Wilson tail and preceding compact/convex posterior and stationary-coupling packets are mathematical inputs, each requiring its own review status.
- No numerical measurement or formal verification was used.

## Evidence

### 1. An observed curvature tail from ordinary fine and noise witnesses

Write the observed link $c_e=N_e V_e$ with $V_e$ the deterministic projected link and $N_e$ a central noise quaternion. In the noisy factor likelihood of LEM8w, changing observed $c_e$ to $N_e=c_eV_e^{-1}$ for each fixed fine assignment preserves probability Haar. The density of $N_e$ is independent of the fine assignment, and the noise variables are mutually independent as well as independent of the complete fine Wilson field.

For $\rho\ge1$, the one-noise-variable normalization is bounded below by $c\rho^{-3/2}$: integrate angles $0\le\theta\le\rho^{-1/2}$ in the Haar radial density $(2/\pi)\sin^2\theta$, using $\sin\theta\ge2\theta/\pi$ and $\rho(1-\cos\theta)\le1/2$ there. Thus for every fixed angular threshold $s>0$,
$$
 \mathbb P[d(N_e,I)\ge s]\le C\rho^{3/2}e^{-\rho(1-\cos s)}
                             \le C_s e^{-c_s\beta}.             \tag{1}
$$
The last bound uses the assumed positive lower precision ratio and absorbs the polynomial for sufficiently large $\beta$.

For a fine plaquette angle threshold $\alpha>0$, R473 (1) with (for example) $\gamma=1/2$ and the uniform ordinary Wilson normalization gives for every deterministic finite set $F$ of distinct fine faces
$$
 \mathbb P(\theta_p\ge\alpha\text{ for all }p\in F)
       \le e^{-c_\alpha\beta |F|}                              \tag{2}
$$
for all sufficiently large $\beta$, uniformly on fitting periodic tori. Indeed the positive angle action threshold $1-\cos\alpha$ supplies the negative linear-in-$\beta$ exponent per face; the other terms in (1), including its possible $(\log\beta)/V$ term, are sublinear and can be absorbed in the threshold-dependent constant range. This uses no conditional independence of different fine faces.

For any fixed coarse plaquette $P$, construct its root-path counterpart using the four root crossings along the length-two coarse sides. In block tree gauge the offset-zero inside links of each side are identity, so this is the fine $2\times2$ rectangle holonomy and its angle is at most the sum of its four elementary fine plaquette angles (product of conjugated plaquettes). By the local type-zero/type-one estimates of LEM8ur, each $d(V_e,g_e)$ of these sides is bounded by a constant times the largest fine plaquette angle in a fixed witness set, uniformly over its coarse field. Therefore there is a fixed finite list $F_P$ of nearby fine plaquettes and a constant $K$ such that
$$
 \theta(V_P)\le K\max_{p\in F_P}\theta_p.
$$
For the noisy four-link holonomy, triangle inequality for the successive four replacements gives $\theta(c_P)\le\theta(V_P)+\sum_{e\subset P}d(N_e,I)$. In particular for any fixed observed threshold $\delta>0$,
$$
 \theta(c_P)>\delta\quad\Longrightarrow\quad
   [\theta_p>\delta/(2K)\text{ for some }p\in F_P]
   \quad\text{or}\quad[d(N_e,I)>\delta/8\text{ for some }e\subset P].
 \tag{3}
$$
All witness sets lie in a fixed coarse-neighborhood radius, with bounded cardinality. This implication uses the actual group holonomies and no Gaussian assumption.

For a deterministic set of $k$ distinct observed coarse plaquettes, choose greedily a subset with base positions separated farther than twice the witness radius. Its size is at least $\lceil k/K_b\rceil$, where the constant $K_b$ includes the six possible plaquette directions per coarse cell and the finite deleted-neighborhood count of the packing. Their fine witness sets are disjoint and their noise-edge sets are disjoint. For each chosen plaquette select one of the possible witnesses in (3), at most $M_b$ choices per plaquette. Each such combination has distinct fine faces and distinct noise variables. As the noises are independent of the fine field, (1)–(2) bound its probability by $e^{-c\beta\lceil k/K_b\rceil}$ with $c>0$. Sum the at most $M_b^{\lceil k/K_b\rceil}$ choices and absorb fixed factors at large $\beta$. We have proved the joint observed estimate
$$
 \mathbb P(\theta(c_P)>\delta\text{ for every }P\in A)
       \le e^{-c'\beta |A|} .                                  \tag{4}
$$
Constants here and below can be very small positive numbers depending on the fixed good-chart thresholds. They are independent of volume and fitting periods.

A coarse cell noneligible for any fixed-radius posterior reset/comparison neighborhood has a high-angle observed plaquette in a fixed list about its base. A further finite packing and witness-choice union bound therefore gives the counterpart of (4) for deterministic sets of noneligible cells. With the rooted connected-set walk count of LEM8u it follows that large connected noneligible sets are exponentially unlikely at large $\beta$ (at any fixed finite-range adjacency). The single-cell bound used below is in particular at most $C e^{-c'\beta}$. This is an actual observed-law statement; it incurs no probability that the entire torus is good.

### 2. Stationary coupling of the noisy posterior

The proof of LEM8v Section 3, extending the local reset to prescribed whole cells sufficiently close to their reference, uses only a global local coercivity by nonnegative terms, a fixed finite support diameter, a reference reset upper estimate, and uniformly positive finite-range Jacobian ratios. These hypotheses all hold for the noisy relative 49-variable cell chart by LEM8w Sections 1–3 and the explicit soft-action constants of LEM8wr. In particular pinned-only coercivity witnesses can be subtracted using their small pinned relative coordinates, including pinned latent coordinates in the local noise action. A reset changes only the free relative coordinates and has a positive probability-Haar replacement volume as before.

Consequently define good-ball and supergood-pin thresholds for this posterior as in LEM8x. The convex conditional posterior law on a good cube with good neighboring pins is precisely the local convex reference specification with all actual near observed reference terms retained. Its curvature and spatial first-moment constants are uniform by LEM8w Section 3. All steps of the restricted update coupling and subsequent stationary coupling in LEM8x apply to this chart at fixed observed $c$, with the number of independent coordinates per cell changed only in fixed constants. No claim is made about arbitrary exterior assignments with bad pins. Their contribution in the coupled dynamics is paid by the stationary marginal probability of a bad collar.

Let $\ell(\beta)$ and $\eta$ be the same polylogarithmic update side and corresponding weight exponent as in LEM8x, with adjusted fixed constants. Denote the posterior smaller-threshold failure tail by $p_1(\beta)=A_1e^{-e_1\beta}$, capped by one. The exceptional boundary charge at a fixed observed field is at most $\delta_\beta=C(\ell+R_*)^4p_1(\beta)$ on its eligible cubes. Let $E_c(T)$ be the deterministic ineligible-cube charge with weights $\omega_i=e^{-\eta d(i,T)}$ and $V_\omega=\sum_i\omega_i$ as defined in LEM8x (4)–(6). Any one ineligible cube in this dynamics has a high-angle observed face in a fixed enlargement of that cube; its observed probability is at most
$$
 C(\ell+R_*)^4 p_{\rm obs},\qquad p_{\rm obs}=C'e^{-c'\beta}
$$
by (4) with a single observed face and a local union bound at the required small threshold. Consequently averaging over the actual output law gives
$$
 \mathbb E_{\nu(c)} E_c(T)\le C(\ell+R_*)^4p_{\rm obs} V_\omega .  \tag{5}
$$
This uses the exact translate normalization: each cell appears in $\ell^4$ cube updates. No independence of the two observed and posterior failure phenomena is claimed.

### 3. Averaged remote output scores

At fixed observed $c$, denote by $a_e$ and $a_f$ the two likelihood scores along arbitrary unit-speed observed link tangent directions, evaluated with the latent variables held fixed as in LEM8w (6). Each is a function of its own latent link in the posterior and has oscillation at most $2\rho$. The posterior semigroup on chart cells preserves this fixed-c posterior law. Apply the actual local variance and finite-speed covariance estimate of LEM8x Sections 2–3 with target the cell of $e$ and other support the cell of $f$.

For a one-cell target, $V_\omega\le C\ell^4$ and the initial update-support count divided by $\ell^4$ is uniformly bounded. The finite-range influence exponent in cube units and the restricted-coupling variance rate are uniform for sufficiently large $\beta$. Thus writing $D$ for base separation of the two observed links, the resulting fixed-field covariance is bounded by
$$
 C\rho^2\left[
       (\ell^2+1+D/\ell)e^{-mD/\ell}
       +\sqrt{\delta_\beta V_\omega+E_c(T)}
       \right] .
$$
This form absorbs bounded support margins and uses the same intermediate dynamics-time choice of LEM8x (8). The fixed physical coarse coupling here is not used to estimate the actual posterior gap on rare normalized states.

Average the bound over the true noisy output law and use Cauchy-Schwarz on the square-root error together with (5). For sufficiently large $\beta$ so $\ell\ge R_*$, this gives
$$
 \boxed{
 \mathbb E_{\nu(c)}\left|
  \partial_e\partial_f\log\nu(c)\right|
 \le C\rho^2\left[
    (\ell^2+1+D/\ell)e^{-mD/\ell}
    +\ell^4\sqrt{p_1(\beta)+p_{\rm obs}}
                \right].}                                      \tag{6}
$$
The same inequality bounds the expected supremum over the two unit tangent directions: before averaging, the estimate is uniform over those directions and its random term $E_c(T)$ is independent of them. Identity (6) of LEM8w identifies the derivative with the posterior covariance only in the original independent observed directions, which is the meaning here. This is an averaged mesoscopic locality bound for actual noisy output log-density derivatives. Its second term is exponential in $\beta$ up to polynomial factors in $\ell$ and $\rho$. At fixed coupling this is still a nonzero floor at arbitrary separation.

### 4. Restricted single-link output conditional sensitivity

Here one can also use the pointwise LEM8w score bound without averaging. Take a resampled observed-link cube $B$ and two fixed exterior observed configurations differing only at a link $e$ outside $B$. Suppose the base distance from $e$ to $B$ is large enough that the good reference patch used in LEM8w Section 4 with buffer $r_b$ is disjoint from all resampled cube links, including the patch's incident plaquette edges. Assume every observed plaquette of that enlarged patch in **both** exterior configurations has angle at most $\delta/3$, where $\delta$ is the good threshold of the pointwise bound. In particular an incident plaquette of $e$ lies wholly in the exterior. All its other link values agree, so by bi-invariant distance the change of $e$ has angle length $d_e\le2\delta/3$ (compare the two small plaquette holonomies, using inversion if needed). Along the shortest geodesic taking $e$ from its first to second value, every affected reference plaquette stays within angle $\delta$ by the triangle inequality. No resampled variable enters this patch.

Let $x,x'$ be arbitrary two assignments in the resampled cube. Change its links one at a time along geodesics of length at most $\pi$, and integrate the mixed score derivative of LEM8w (7) along the exterior $e$ geodesic as well. For every $f$ of the cube the prescribed separation allows the same buffer $r_b$ at $e$. Throughout the interpolation the required local observed good patch is preserved, since its variables are all exterior. Consequently the oscillation in the cube assignments of the difference in log output densities induced by the change at $e$ obeys
$$
 \operatorname{osc}_x[\log\nu(c_e',x)-\log\nu(c_e,x)]
 \le C\,d_e\,|E(B)|\,\rho^2(1+r_b)^4
                         [p_\beta+\beta e^{-a_0r_b}],          \tag{7}
$$
where $|E(B)|$ counts the resampled observed links. All remaining exterior values are the same and arbitrary away from that protected patch. The finite-dimensional density is positive and smooth as in LEM8w, so the mixed integration of the two independent link geodesic parameters is valid.

For the actual output cube conditional law, interpolate between the two log-density specifications. The derivative of any event probability is its covariance with the log-density difference and has absolute value bounded by one quarter of that difference's oscillation. The TV response of the actual cube update is thus bounded by one quarter of (7), capped by one. This is precisely a restricted conditional influence bound of the kind used in R552an (13), for the specified single-link good exterior comparison. It applies with no restriction on the resampled cube values themselves.

Under a coupled pair of actual stationary output configurations the chance that this local exterior patch test fails is bounded by twice its local observed bad-plaquette union bound from (4). That fact could support an exceptional-boundary charge in a future output-law dynamics. However changing a whole exterior cube generally requires paths between many differing observed links; sequential single-link changes between two individually good configurations can produce large intervening observed plaquette curvature. Uniform rates or sufficiently clean weighted sums of all such responses have yet to be derived. Even the single-link bound (7) retains a remote floor. Therefore the full cube-influence and bounded-native-output returned hypotheses of R552an have not been established by (6)–(7).

## Review targets

Verify the witness neighborhood packing and independence of noises from all fine Wilson variables, rather than treating observed plaquette failures as independent. Check the supergood-pin reset transfer to the noisy relative chart and the observed eligibility expectation in (5). Audit the averaged score derivative (6) using the actual posterior stationary dynamics and fixed-original-latent differentiation convention. Recompute the one-exterior-link good-geodesic argument in (7), including the disjointness of the protected patch from every varied interior coarse link. These remain results for a single specific noisy projected kernel; native weighted paths and tags need their own posterior and output estimates.
