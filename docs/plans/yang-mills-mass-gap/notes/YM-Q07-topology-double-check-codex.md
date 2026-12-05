# YM-Q07. What two temporal periods reveal about electric flux

## Result

**Theorem.** Center twists at periods (L) and (2L) give a necessary seed test in each electric sector, including sectors of arbitrarily small weight.
An independent lower purity bound in *any one* populated sector gives a sufficient test with the same data.
Normalized twists alone leave the absolute purity undetermined, even given every temporal period.
**Physics-level argument.** The missing information can therefore be sought in a charged channel as well as in the glueball channel.

## Labels

The first three statements are finite-dimensional or trace-class algebra. The protocol status of the written lemma is **conjectured**, pending independent review. The research inference is **conjectured**. Below T means theorem, P physics-level argument, S speculation. Labels apply through the end of each paragraph.

## Evidence

### Independent assessment (written before comparison)

**T. Spectral normalization.** Write (n=L/a), (T^n) for the lattice evolution, and measure energies above the simple ground state. Put (p=e^{-1/45}). Since purity is at most the largest Gibbs weight, the seed implies (s\le p^{-1}-1<1). Only on this branch can one invert the stated lower bound to obtain (s\le(1-\sqrt{2p-1})/(1+\sqrt{2p-1})\simeq0.011237). The sufficient threshold from the upper bound is (p^{-1/2}-1\simeq0.011173). The excited trace alone leaves a narrow undecided interval. **P.** The proposed length and temperature are scale estimates.

**T. Flux.** For center group (G=(\mathbb Z_N)^3), character inversion projects the temporal twists at fixed spatial magnetic flux (here zero) onto electric sectors. In a center background the bundle has structure group (PSU(N)) with prescribed lifting obstruction. Parseval gives (C=\sum w_e^2=|G|^{-1}\sum_k|Z(k)/Z(0)|^2\ge |G|^{-1}). Positive Wilson weights and the unitary trace give (0<Z(k)/Z(0)\le1). The seed requires (C\ge p). Fourier duality alone supplies no near-one lower bound. See G. ’t Hooft, “A Property of Electric and Magnetic Flux in Non-Abelian Gauge Theories” (1979) (from memory, unverified).

**T. Vortices.** For periodic reflection-positive SU(2) Wilson theory the Tomboulis–Yaffe estimate bounds a normalized fundamental rectangular loop by (2[(1-r)/2]^{A/A_{\parallel}}) in absolute value (compatible reflection tilings, twist linking the loop plane, plane area (A_{\parallel})). Independently bounding (1-r) exponentially in plane area thus gives an area law and, for these temporal twists, helps bound (C) below. The implication from the loop upper bound cannot be reversed to infer small twist cost. Chessboard estimates require a quantitative defect estimate. Ginibre covariance inequalities require positivity for the specified observable cone and doubled measure. A twist changes plaquette couplings and has no automatic sign in that cone. No neutral purity estimate follows. E. Tomboulis and L. Yaffe, “Finite-temperature SU(2) lattice gauge theory” (1985) (from memory, unverified).

**T. Anomalies.** Coupling the center to a two-form background makes instanton number fractional in general. A (2\pi) theta shift then multiplies the partition function by a background phase. At (\pi), even (N) has a mixed CP–center obstruction to a unique symmetric trivially gapped infrared phase. For odd (N>1) the CP counterterms at zero and (\pi) are incompatible across the family. At zero a CP-preserving convention exists for either parity. Purely temporal twists on the four-torus have vanishing Pontryagin square. These identities give no magnitude at zero. With positive fixed-charge weights, the triangle inequality gives (|Z(\theta)|\le Z(0)) (Vafa–Witten positivity mechanism). It orders neither the quotient at two periods nor the spectra. A theta interpolation needs dynamical estimates and a regulator defining the charge. D. Gaiotto et al., “Theta, Time Reversal, and Temperature” (2017); C. Vafa and E. Witten, “Parity Conservation in Quantum Chromodynamics” (1984) (both from memory, unverified).

**T. Indices.** In a local translation-invariant spin chain with half-odd-integer spin per cell and spin rotation symmetry, Lieb–Schultz–Mattis excludes a unique symmetric uniformly gapped ground state. Pure gauge links carry no such imposed filling. An elliptic chiral Dirac index counts signed zero modes in a fixed background. A supersymmetric graded trace counts unpaired zero energies when (H=\{Q,Q^\dagger\}) and the traces exist. Neither counts positive scalar gauge excitations. For a closed Riemannian manifold and flat unitary coefficients, the Hodge kernel computes twisted cohomology. The Witten deformation by a Morse function preserves cohomology and yields Morse inequalities. Floer complexes count critical points and trajectories with a differential. None identifies the Wilson transfer generator. Center-valued lattice cocycles modulo coboundaries classify twists and permit moving their sheets, without determining their weights. E. Witten, “Supersymmetry and Morse Theory” (1982) (from memory, unverified).

**P. Geometry and Position A.** Donaldson–Witten twists the Coulomb-branch (N=2) theory, Vafa–Witten twists (N=4). Metric independence of closed insertions requires an anomaly-free Ward identity and control of boundary terms (Labastida–Mariño, ch. 5, §5.1, eqs. (5.2)–(5.4)). A graded amplitude need not be a positive Wilson trace. A universal assertion about reflection positivity is unnecessary. Scale independence permits qualitative spectral constraints, as anomalies illustrate. Position B needs a comparison of operators or measures to turn such a constraint into this number.

**T. Geometry.** For a reversible diffusion with generator (\Delta-\nabla V\cdot\nabla), a Bakry–Émery bound (\mathrm{Ric}+\nabla^2V\ge K g), (K>0), gives gap at least (K) under the usual complete smooth probability-measure hypotheses. Lichnerowicz gives (dK/(d-1)) for a closed unweighted (d)-manifold with (\mathrm{Ric}\ge K g), (d>1). Weighted Cheeger gives (h^2/4) with the weighted perimeter-to-volume constant. **P.** Singer’s formal orbit-space curvature calculation lacks a regulator-uniform lower bound for the physical ground-state measure. The quotient has singular strata. Even the ground-state transform of (-\log T/a) needs a justified Dirichlet form. A first eigenvalue estimate leaves multiplicities uncontrolled. GAP: a heat-trace estimate uniform at fixed physical volume. I. Singer, “The Geometry of the Orbit Space for Non-Abelian Gauge Theories” (1981) (from memory, unverified).

**S. Ranked leads.** Subjective chances concern the indicated next result bearing on the seed.

1. **95%**. Obtain a stronger exclusion test by projecting the squared Gibbs state and comparing both periods sector by sector.
2. **20%**. Seek a sufficient test through a charged sector. First bound its conditional effective rank (inverse purity) with explicit transverse momentum multiplicities.
3. **5%**. Seek a uniform neutral heat-trace bound. First derive a cutoff-explicit heat-kernel comparison for the vacuum-transformed transfer operator on gauge-invariant functions.
