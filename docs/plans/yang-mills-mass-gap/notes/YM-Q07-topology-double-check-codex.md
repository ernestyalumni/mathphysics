# YM-Q07. What two temporal periods reveal about electric flux

## Result

**Theorem.** Center twists at periods $L$ and $2L$ give a necessary seed test in each populated electric sector.
With the same data, a lower purity bound in *any one* sector can certify the seed.
Normalized twists alone admit arbitrarily small total purity among positive transfer operators, even given every temporal period.
**Physics-level argument.** This identifies charged-sector spectroscopy as an alternative source of the missing information.

## Labels

T denotes theorem, P physics-level argument, S speculation, within each paragraph. The algebraic claims are **conjectured** pending review of the written proof. The research inference is **conjectured**. The integer example is **reproduced**.

## Evidence

### Independent assessment

**T. Spectral criterion.** Write $n=L/a$ and measure energies above the simple ground state. Put $p=e^{-1/45}$. Purity is at most the largest Gibbs weight, so the seed forces $s\le p^{-1}-1<1$. On this branch the stated lower bound is increasing and gives $s\le(1-\sqrt{2p-1})/(1+\sqrt{2p-1})\simeq0.011237$. The sufficient threshold is $p^{-1/2}-1\simeq0.011173$. Between these values the distribution among levels matters. **P.** The proposed length and temperature are scale estimates.

**T. Flux.** For $G=(\mathbb Z_N)^3$, character inversion projects temporal twists at fixed spatial magnetic flux (here zero) onto electric sectors. The background fixes the lifting obstruction of a $PSU(N)$ bundle. Parseval gives $C=\sum w_e^2=|G|^{-1}\sum_k|r_k|^2\ge |G|^{-1}$, with $r_k=Z(k)/Z(0)$. Wilson weights are positive and the center acts unitarily, hence $0<r_k\le1$. The seed requires $C\ge p$. Fourier duality alone supplies no near-one lower bound. G. ’t Hooft, “A Property of Electric and Magnetic Flux in Non-Abelian Gauge Theories” (1979) (from memory, unverified).

**T. Vortices.** For periodic reflection-positive SU(2) Wilson theory, the Tomboulis–Yaffe upper bound on a normalized fundamental rectangular loop is $2[(1-r)/2]^{A/A_\parallel}$ for compatible reflection tilings, with loop area $A$, plane area $A_\parallel$, and a twist piercing the rectangle. Exponential smallness of $1-r$ in plane area gives an area law and helps bound $C$ below. Reversing the loop upper bound cannot establish small twist cost. Chessboard estimates require quantitative defect control. Ginibre covariance inequalities require positivity on a specified observable cone in a doubled measure. Changing stack couplings supplies no such sign automatically. Neither method here bounds neutral purity uniformly. E. Tomboulis and L. Yaffe, “Finite temperature SU(2) lattice gauge theory” (1985) (from memory, unverified).

**T. Anomalies.** With a center background the instanton number can be fractional. Shifting theta by $2\pi$ then multiplies $Z$ by a background phase. At $\pi$, even $N$ has a mixed CP–center obstruction to a unique symmetric trivially gapped phase. For odd $N>1$ the CP counterterms at zero and $\pi$ are incompatible across the family. At zero a CP-preserving convention exists for either parity. Purely temporal twists on the torus have vanishing Pontryagin square. The phase identity fixes no magnitude. Positive fixed-charge weights imply $|Z(\theta)|\le Z(0)$ by the triangle inequality, which does not order the quotient at two periods. Interpolation needs dynamical estimates and a regulator defining charge. D. Gaiotto et al., “Theta, Time Reversal, and Temperature” (2017) (from memory, unverified). C. Vafa and E. Witten, “Parity Conservation in Quantum Chromodynamics” (1984) (from memory, unverified).

**T. Indices.** In a local translation-invariant spin chain with half-odd-integer spin per cell and spin rotation symmetry, Lieb–Schultz–Mattis excludes a unique symmetric uniformly gapped ground state. Gauge links have no such prescribed filling. A chiral elliptic index counts signed zero modes in a fixed background. A supersymmetric supertrace counts zero states with fermion-parity signs for $H=\{Q,Q^\dagger\}$ with trace-class evolution. On a closed manifold the Hodge kernel for a flat unitary bundle computes twisted cohomology. Witten’s deformation by a Morse function preserves that cohomology and bounds Betti numbers by critical-point counts. Floer differentials count trajectories between critical points. None identifies the Wilson scalar transfer generator. Lattice cocycles modulo coboundaries classify twists and permit moving sheets without determining their weights. E. Witten, “Supersymmetry and Morse Theory” (1982) (from memory, unverified).

**P. Positions A and B.** Donaldson–Witten twists $N=2$ theory with massless Coulomb-branch fields. Vafa–Witten twists $N=4$. Metric independence of closed insertions requires an anomaly-free Ward identity and control of boundary terms (Labastida–Mariño, ch. 5, §5.1, eqs. (5.2)–(5.4)). A graded amplitude gives no identified positive Wilson trace. A blanket assertion about reflection positivity is unnecessary. Scale independence permits qualitative spectral constraints, as anomalies illustrate. B needs a comparison of operators or measures to obtain this number.

**T. Geometry.** For a connected complete reversible diffusion $\Delta-\nabla V\cdot\nabla$ with invariant probability, $\mathrm{Ric}+\nabla^2V\ge K g$, $K>0$, gives gap at least $K$. On a closed connected unweighted $d$-manifold with $\mathrm{Ric}\ge K g$, $d>1$, Lichnerowicz gives $dK/(d-1)$. Weighted Cheeger gives $h^2/4$ from the weighted perimeter-to-volume constant. **P.** Singer’s formal orbit-space curvature lacks a uniform bound for the vacuum-weighted measure, whose potential includes $-2\log\psi_0$ relative to orbit volume. The quotient has singular strata. Identifying a diffusion with $-\log T/a$ needs justification. Even a uniform first gap leaves multiplicities uncontrolled. GAP: a physical heat-trace bound. I. Singer, “The Geometry of the Orbit Space for Non-Abelian Gauge Theories” (1981) (from memory, unverified).

**S. Ranked leads.** Prior probabilities concern the specified result bearing on the seed.

1. **95%**. Strengthen the exclusion test by projecting the squared Gibbs state at the second period.
2. **20%**. Obtain a charged-sector sufficient criterion with a usable rank estimate. First bound the charged level-counting function above its lowest winding state, including momentum multiplicities.
3. **5%**. Obtain a uniform neutral trace estimate. First compare the vacuum-transformed transfer kernel on gauge-invariant functions with a heat kernel at finite cutoff.

**T.** References include E. Lieb, T. Schultz and D. Mattis, “Two Soluble Models of an Antiferromagnetic Chain” (1961) (from memory, unverified), M. Atiyah and I. Singer, “The Index of Elliptic Operators: I” (1968) (from memory, unverified), E. Witten, “Constraints on Supersymmetry Breaking” (1982) (from memory, unverified), and D. Bakry, I. Gentil and M. Ledoux, *Analysis and Geometry of Markov Diffusion Operators* (2014) (from memory, unverified).

### Comparison after the independent draft

Independent draft `b660374`. Comparison texts at `78f1deb`.

**T.** Q01, lines 34–51, gives a sufficient pair of estimates. Its equal division of the entropy budget is optional. A product of oppositely wound line operators is center neutral. R12, lines 55–78, already gives the two-period identity for the invariant sector and checks the sector square inequality numerically. The extension below uses its charged versions simultaneously. T19, lines 7–24, 76, correctly distinguishes the lifting obstruction from integer charge. Untwisted boundary conditions sum over electric sectors. A complex theta weight defeats the elementary positivity proof, without proving failure of reflection positivity in every formulation.

**T.** A further topological gluing exchanges two identical replicas. The swap $S$ commutes with their evolution and $\mathrm{Tr}[S(\rho\otimes\rho)]=\mathrm{Tr}\rho^2$ by contraction of indices. Its antisymmetric weight is exactly $(1-e^{-\kappa})/2$. This detects neutral excitations too. GAP: bounding that weight requires dynamics.

**P.** Q01’s “exactly one place” and scale argument exceed its evidence. A massless theory can have a running coupling. Its Maxwell oscillator check concerns a scale-invariant example. Applying the Wilson recurrence to Maxwell requires separate hypotheses. The reading note, lines 42–75, needs a decay *rate* for vortex free energy. The three-dimensional Villain monopole mechanism uses dynamical screening. Gauge–Higgs analyticity along a path and softly broken supersymmetry supply no uniform pure-gauge trace comparison. T19’s gauge-fixed sheet homology measures an association. R12’s momentum dominance depends on an assumed dispersion and incomplete state counts. Its numerical budget uses the older 1/80 criterion.

**P.** N09, report lines 27–107, finds all four one-plane deficits above 0.02222 at $n=4$, including $0.06441(535)$ at $L\sqrt{\sigma}=1.75$. The registered moving-string estimate undershoots all four. The crossing near two is a model extrapolation. The data cover a single cutoff per coupling. **T (source-claims).** O10, “The existence theorem with the band clause,” concerns a selected limit on compatible dyadic volumes, with all four directions and eventual volume/cutoff control in its uniform version. Uniqueness of the limit is a stronger claim.

### Two-period lemma and check

**T.** Fix the spatial torus. Set $\rho=T^n/\mathrm{Tr}(T^n)$, $P=\mathrm{Tr}\rho^2$, $w_e=\mathrm{Tr}(P_e\rho)$ and $v_e=\mathrm{Tr}(P_e\rho^2)/P$. Character inversion gives $v_e$ from the doubled cube. Write $\pi_e=\mathrm{Tr}[(P_e\rho/w_e)^2]$ on populated sectors. Commutation and $\pi_e\le1$ give
$$P=\pi_e w_e^2/v_e\le U:=\min_{v_j>0}w_j^2/v_j\le C.$$
The last inequality averages the ratios with weights $v_j$. For a single SU(2) flip, the odd weight is $(1-r)/2$, giving the seed requirement $1-r(2L)\le [1-r(L)]^2/(2p)$. Thus $\pi_e\ge p v_e/w_e^2$ suffices in any chosen sector. The ceiling $U$ is sharp for abstract commuting positive operators. In block $e$ choose trace $w_e$ and normalized purity $Uv_e/w_e^2$. Every purity in $(0,1]$ occurs by continuously interpolating from a uniform distribution of sufficient rank to a point mass. Tensoring with a center-trivial transfer matrix $\mathrm{diag}(1,1/2,\ldots,1/2)$ preserves every normalized twist and the simplicity of a simple ground state, while purity tends to zero with multiplicity.

**T.** For Gibbs weights $(97,2,1)/100$ and parities $(+,+,-)$, $v_-=1/9414$. Direct squaring and the odd-sector ratio both give $P=9414/10000<p<C=9802/10000$. The numerical checks give

~~~sh
echo '97^2+2^2+1;99^2+1' | bc
9414
9802
echo 'scale=9;p=e(-1/45);d=sqrt(2*p-1);(1-d)/(1+d);e(1/90)-1' | bc -l
.011236906
.011173068
~~~

**T.** Explicit lower bounds exist at finite cutoff. For $\beta\ge0$, normalized Haar measure and Wilson exponent $\beta\sum_p\mathrm{Re}\,\mathrm{tr}(U_p)/N$, twisting $m_k$ plaquettes changes the exponent by at most $2\beta m_k$. Consequently $C\ge |G|^{-1}\sum_k e^{-4\beta m_k}$. With $M$ plaquettes at period $L$, every twisted integral lies between $e^{-\beta M}$ and $e^{\beta M}$. The neutral projected trace is their average. Applying the same bounds with $2M$ at the doubled period gives $\pi_0\ge e^{-4\beta M}$. Both estimates lose their strength on refinement.

## Not done / not checked

**P.** GAP: no cutoff-uniform charged-sector purity estimate or doubled-period SU(2) measurement. The spectator construction tests implications of symmetry alone. No literature priority claim or independent Lean replay.

## Questions for the strategist

**S.** Can the odd-sector weight on the doubled cube be resolved accurately enough to compare it with $w_-^2/p$?
