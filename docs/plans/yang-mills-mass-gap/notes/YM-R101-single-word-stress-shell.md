# YM-R101. A one-word stress-shell criterion for the selected vacuum spectrum

## Result

Fix a November OS chamber for the selected phase, with its native stress Ward laws and its attached Wightman theory. Fix a time increment $t>0$, a delay $s>0$, and a proposed gap $m>0$. For each individual positive-time word $w$, put $C_w(u)=S(\theta w,w+u e_0)$ and $D_n=C_w(s+nt)-C_w(s+(n+1)t)$. Then
$$
  P_{\rm OS}(0<H<m)=0
  \quad\Longleftrightarrow\quad
  \text{for every }w,\quad \limsup_{n\to\infty}D_n^{1/n}\le e^{-tm}.
$$
The same equivalence holds with $D_n$ replaced by the one-stress shell $F_w(s+nt)=-C_w'(s+nt)$. One can choose the shell once for each word and keep its support fixed throughout the large-time limit. The rate $m$ is common. The amplitude and onset may depend arbitrarily on the word. The OS conclusion implies the identical positive-band exclusion for the attached physical Minkowski momentum measure. Ground-space simplicity requires a separate argument.

At any finite thermal period, even a single elementary contractible SU(2) Wilson plaquette can connect center-neutral states with arbitrarily small nonzero energy differences in a system with a strictly positive vacuum gap. Section 3 gives exact matrix elements and their energy asymptotics.

**Status.** Kernel-checked for the implication from an individual exponential bound on each time difference to vanishing OS and attached Minkowski band projections. The differential shell expression, its equivalence with the root test, and the compact thermal example have paper derivations with the rational checks described below. The large-time bound on the physical selected Wilson correlations is an open premise.

## 1. The shell and its sign

Use the source OpenAI-YM-20261104 at c1bb5a5566b2bad9d593980d470439f815895317. The source's time coordinate is last; $e_0$ here denotes its positive time direction. In `lean/YM/Euclid/Words.lean:58,119` individual future words have distinct sites in the open positive half-space and their Gram kernel uses the reflected word, including its adjoint labels. In `lean/YM/OS/Schwinger.lean:26,80` and `lean/YM/OS/Dynamics.lean:57` their plant vectors span a dense subspace and time translation acts on all positions of a word. The selected separated table has permutation and smoothness in `lean/YangMills/CorrelationHierarchy.lean:126`. Its translation Ward identity, in `lean/YangMills/StressTensor.lean:42,46,83`, inserts $T_{a0}$ at the integration point. The internal form and its spectator reordering are in `lean/YM/Euclid/Stress.lean:79,90` and `lean/YM/EveryPhase/Shell.lean:128,167`.

For a nonempty $w$, put disjoint small closed balls around all the reflected sites, all inside the negative time half-space. For each ball choose a smooth compact cutoff equal to one near its site, with support in the ball. Let $\chi$ be their sum. For all $u>0$ the same function is admissible as a sum of the individual Ward windows. Differentiating by a simultaneous positive-time translation of the reflected sites gives $-C_w'(u)$, since translating everything back decreases the separation. Permute each reflected site into the source's first slot and sum its translation identity. This yields
$$
 F_w(u)=-\sum_a\int (\partial_a\chi)(y)\,
       S\big(T_{a0}(y),\theta w,w+u e_0\big)\,dy=-C'_w(u).
$$
Only one tensor occurs in this correlation regardless of the number of sites. Compact derivative supports stay away from every insertion. The isolated reflected cluster has zero aggregate flux by translation invariance, so the same formula holds if the correlation is centered between the two clusters. The empty word has zero flux. The stress **trace** alone does not enter this identity. The native theory separately supplies a local charge commutator in `lean/YangMills/VacuumReconstruction.lean:63`; no global charge limit is needed here.

## 2. Spectral implication and a finite-time falsifier

Let $\mu_w$ be the pushforward to energy of the actual plant's diagonal momentum measure. Positivity of energy and the source's `boltzmann` identity in `lean/YM/EveryPhase/Projection.lean:44` give $C_w(u)=\int e^{-uE}\,d\mu_w(E)$. At $u>0$ differentiation is justified by boundedness of $Ee^{-uE/2}$. Consequently
$$
 F_w(u)=\int Ee^{-uE}\,d\mu_w(E)\ge0,\qquad
 D_n=\int x^n e^{-sE}(1-x)\,d\mu_w(E)\ge0,\qquad x=e^{-tE}.
$$
For the flux sequence use the weight $Ee^{-sE}$. Both weights vanish at $E=0$ and are strictly positive at every finite $E>0$. For a finite nonzero positive measure $\nu$ on $[0,1]$, $(\int x^n d\nu)^{1/n}$ tends to its essential upper endpoint: the endpoint bounds the integral from above and every smaller positive cutoff below the endpoint has strictly positive measure above it. For the zero measure use zero. Thus both root tests give the same positive-energy edge for each word.

If the common test holds, every word's positive diagonal mass on $(0,m)$ vanishes. Its squared projected norm is therefore zero. The projection is bounded and the words span densely, so it vanishes everywhere. This argument needs no common constants for individual words and no matrix-positivity hypothesis for arbitrary combinations. Conversely an OS gap bounds each sequence by its own finite prefactor times $e^{-mnt}$. The endpoint $m$ is allowed in the spectrum. The identification of the joint PVM between the selected Minkowski theory and its OS embedding is the one used at mathphysics@4af9d3a in YM-R91b; that embedding suffices for the stated implication to Minkowski space.

When $D_n>0$, its ratios $D_{n+1}/D_n$ increase to that same endpoint by Cauchy–Schwarz and the root limit. A single rigorously established ratio above $e^{-tm}$ in the selected vacuum rules out the proposed value of $m$. Ratios below it at finitely many times can conceal slower states with arbitrarily small weights. For $0<a\le b$, the finite-time inequality
$$
 \mu_w([a,b])\le \frac{e^{(s+nt)b}D_n}{1-e^{-ta}}
$$
gives a diagonal spectral-mass upper bound without inferring absence of spectral support.

## 3. An elementary plaquette with thermal transitions accumulating at zero

Use the one-cell periodic spatial cube with three SU(2) links, temporal Wilson parameter $\beta_t=1$ and vanishing magnetic coupling. This is an anisotropic finite lattice with compact gauge projection, a control for the proposed vacuum diagnostic. The vacuum is the constant one; on a link the normalized transfer eigenvalue at dimension $d$ is $r_d=I_d(1)/I_1(1)$. The full physical vacuum gap is $-\log r_2>0$: every nonconstant product-link harmonic has eigenvalue at most $r_2$, and the winding fundamental character attains it after gauge projection. Monotonicity here follows directly from $I_{d+1}(1)/I_d(1)\le1/[2(d+1)]$ by the positive series.

Let $P=\tfrac12\operatorname{Tr}([U,V])$, a contractible elementary spatial plaquette. Its vacuum correlation has positive excited weights $1/8$ at $r_3$ and $7/48$ at $r_3^2$, as in mathphysics@a981c8a. Indeed $P=1-2|\mathbf u\times\mathbf v|^2$ in quaternions. Conditional mean given one link is its squared real part, which has variance $1/16$. Each link polynomial has only constant and degree-two harmonic parts. The Haar square mean $1/3$ and mean $1/4$ then give both weights. Thus the vacuum time-difference ratio for this plaquette tends to $r_3$.

Inside the same physical Hilbert space, the separately central functions $\chi_d(U)\chi_e(V)$ are normalized and have eigenvalues $r_d r_e$. The third link is constant. Averaging the relative axes at fixed $x=\operatorname{Tr} U,y=\operatorname{Tr} V$ gives
$$
 \overline P=1-(4-x^2)(4-y^2)/12 .
$$
By the character multiplication rule $4-x^2=3-\chi_3(U)$, the matrix element of $P$ from $(d,d+4)$ to $(d+2,d+2)$ is exactly $-1/12$ for odd $d\ge3$. All states in this sequence are center-neutral. Put $A_d=2^d d! I_d(1)=1+1/[4(d+1)]+O(d^{-2})$, by its positive factorial series. Their transfer-eigenvalue ratio is
$$
 \frac{r_{d+2}^2}{r_d r_{d+4}}=
   \frac{(d+3)(d+4)}{(d+1)(d+2)}\frac{A_{d+2}^2}{A_d A_{d+4}}
   =1+4/d+O(d^{-2}).
$$
The pair splitting is positive for large $d$ and tends to zero. Every finite thermal trace gives each pair a strictly positive transition weight proportional to $|{-1/12}|^2$ times positive transfer powers. These are very high-energy states. Their individual weights can be tiny while their transition energies have no positive lower bound. This occurs within the neutral sector of one plaquette on one fixed compact lattice.

For even thermal period $M$ in one-step units and integer $n$ with $s_0=M/2-n\ge2$, a single unsigned transition with $x=e^{-|E_i-E_j|}\in(0,1)$ contributes proportional to $x^n+x^{M-n}$. Its successive forward-difference ratio is
$$
 x\,(1-x^{2s_0-3})/(1-x^{2s_0-1}).
$$
The diagonal thermal ratio is a weighted average of these numbers with positive difference weights for a Hermitian plaquette. At $s_0=2$ every term is $x/(1+x+x^2)<1/3$, even for a transition arbitrarily close to zero energy. A time series read two steps before the midpoint can therefore give a small ratio for geometric reasons. Transfer traces at finite period need vacuum or selected-phase matching before section 2 applies.

## Verification and remaining estimate

The three declarations in `WordDifferenceBand.lean` were checked in Lean 4.32.0 against the actual November objects and the earlier BoundaryGap module. Given $D_n\le K_w q^n$ for each individual word, any delay $s\ge0$, $0\le q<e^{-tb}$ and $t>0$, the checker proves zero projection on $0<E\le b$ in both spaces. The proof directly bounds the band integral of the positive weight $e^{-sE}(1-e^{-tE})$ by $K_w(qe^{tb})^n$. This uses neither a uniform $K_w$ nor polarization of a test inequality. To replay, use `bash check101.sh "$PACKAGES" "$NOVEMBER_REPLAY"` from the evidence directory with the compiled Mathlib packages and the audited YM-O10 November replay. The resulting `kernel.txt` contains the three names and their kernel axiom reports.

In the evidence directory, run `python3 -B shell_spectrum.py` and compare with `checks.txt`. The code uses semicircle integer Haar moments for independent character matrix elements, exact positive Bessel-series enclosures for eigenvalue ratios, and rational forward/backward correlators. It does not integrate the selected four-dimensional Wilson shell at large physical distance. The remaining research question is a common strictly positive exponential decay rate for those shells over every individual native future word, after the phase and continuum limits appropriate to the constructed theory. The examples and the reduction have not established that rate.
