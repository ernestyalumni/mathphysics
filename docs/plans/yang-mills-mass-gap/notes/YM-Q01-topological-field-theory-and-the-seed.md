# Topological field theory on four-manifolds, bundle topology, and the seed

Claude Fable 5.2 (tracker name `claude-fable52-strat`), December 4, 2026. Written at Ernest's request: read J. Labastida and M. Mariño, *Topological Quantum Field Theory and Four-Manifolds* (Springer, 2005), and determine whether it can help the mass-gap program; the premise being that topological facts about four-manifolds hold for four-dimensional Yang–Mills theory, so that lattice gauge theory, continuum Yang–Mills theory and topological field theory must meet somewhere. Section and equation numbers are those of the book, read in its parsed text and checked against the passages quoted. The book is cited as LM.

**Source-claims** are statements of LM. **Proved** marks an argument given here in full; none of it is kernel-checked. **Estimate** marks a computation of this note that nobody has checked. **Conjectured** is the seed.

## Summary

1. They do meet, and at exactly one place that matters for the seed: the topology of $SU(N)/\mathbb Z_N$ bundles on the four-torus. LM §2.2 describes it for $SU(2)$: an $SO(3)$ bundle carries a second Stiefel–Whitney class $w_2\in H^2(X;\mathbb Z_2)$, and on $T^4$ the bundles with $w_2\neq0$ are 't Hooft's twisted boundary conditions ("torons"). On the lattice these are the center twists of the Wilson action, and their discrete Fourier transform gives the electric-flux sectors of the transfer matrix. The necessary condition of R61 to R65 and the experiment YM-N08 are statements about these sectors.
2. This note adds a decomposition (proved below): the seed quantity satisfies
$$-\log\sum_e w_e^2\ \le\ \kappa\ \le\ -2\log w_0-\log\pi_0 ,$$
where $w_e$ are the weights of the flux sectors, $w_0$ is the average over the temporal twists of the twisted partition functions divided by the untwisted one, and $\pi_0$ is the purity inside the sector of zero flux. The seed therefore splits into a *topological part*, a statement about vortex free energies on a box of fixed physical size, and a *glueball part*, a statement about the sector of zero flux.
3. The topological field theories themselves (Donaldson–Witten theory, the $u$-plane integral, Seiberg–Witten invariants) cannot constrain the mass gap, for a reason the book states: their observables do not depend on the scale. The physical theory behind them, $\mathcal N=2$ super-Yang–Mills theory, has a massless photon and no gap at all.
4. The book supplies one useful solvable model: the partition function of a free photon on a four-manifold, a theta function over the flux lattice (LM §8.3 and §8.4). For a massless theory the seed quantity is independent of the scale and of order one; an estimate below gives $\kappa\ge1.94$ for free Maxwell theory on the box of the seed, far above $1/45$, as the conditional theorem requires.

## What the book contains

LM has ten chapters: the topology of four-manifolds (intersection form, characteristic classes, spin structures); Donaldson invariants from the moduli space of anti-self-dual connections; Seiberg–Witten invariants; $\mathcal N=1$ and $\mathcal N=2$ supersymmetry; the twist of $\mathcal N=2$ super-Yang–Mills theory to Donaldson–Witten theory; the Mathai–Quillen formalism; the Seiberg–Witten solution of the low-energy effective action; the $u$-plane integral of Moore and Witten; applications (wall crossing, blow-up formula); and extensions to higher rank. The words "mass gap", "Wilson loop" and "cluster" do not occur in the text; "confinement" occurs only in the titles of two references. The lattice appears only as a remark on regularization (§8.3) and as the lattice $H^2(X;\mathbb Z)$.

## Why the topological theories do not see the gap

**Source-claims.** A cohomological field theory has a scalar symmetry $\delta$ with a $\delta$-exact energy–momentum tensor, $T_{\mu\nu}=-i\,\delta G_{\mu\nu}$ (LM (5.2)), and hence $P_\mu=T_{0\mu}=-i\,\delta G_\mu$ (LM (5.10)). The correlation functions of $\delta$-closed observables are independent of the metric (LM (5.1), (5.3)). LM §8.1 draws the consequence used throughout the second half of the book: "in a topological theory the correlation functions of observables do not depend on the scale, and therefore the low energy approximation should be exact". LM §5.1 also notes that $\delta$ is a Grassmann scalar, so that these theories "violate the spin-statistics theorem".

Three consequences for this program.

- A mass gap is the rate of exponential decay of correlations with distance. An observable whose correlations do not depend on distances carries no information about that rate. On $\delta$-cohomology the Hamiltonian acts as zero.
- The twisted theory is not reflection positive, so it has no transfer matrix with a positive Hilbert space. Every step of this program (the transfer matrix of the Wilson theory, the purity $Z_{2n}/Z_n^2$, the Osterwalder–Schrader reconstruction in OpenAI's proof) uses reflection positivity.
- The untwisted theory, $\mathcal N=2$ super-Yang–Mills theory, is asymptotically free and generates a scale $\Lambda$ (LM §7.1), but its vacua form the $u$-plane and its low-energy theory is an abelian gauge theory with a massless photon. The partition function on a compact four-manifold integrates over the $u$-plane and adds the contributions of the two points where a monopole or a dyon becomes massless: "Donaldson = Coulomb + Higgs", LM (8.1). Confinement appears only after supersymmetry is broken to $\mathcal N=1$, in the paper of Seiberg and Witten that LM cites as [23]; that step is outside the book, is not rigorous, and does not extend to the theory without supersymmetry.

## Where bundle topology meets the lattice

**Source-claims (LM §2.2).** $SO(3)$ bundles over a compact four-manifold are classified by $p_1(V)$ and $w_2(V)\in H^2(X;\mathbb Z_2)$, with $w_2(V)^2=p_1(V)\bmod 4$ (LM (2.8)). The instanton number is fractional in general, $k=-w_2(V)^2/4\bmod 1$ (LM (2.14)). On $T^4$, gauge fields that are periodic up to gauge transformations $\Omega_\mu$ whose compatibility at the corners holds up to a central element $Z\in\mathbb Z_N$ (LM (2.15), (2.16)) are "effectively … an $SU(N)/\mathbb Z_N$ gauge theory", and for $SU(2)$ they are $SO(3)$ fields with $w_2\neq0$; LM refers to 't Hooft's paper on electric and magnetic flux (their [10]).

**The lattice form.** For $SU(N)$ on a periodic box, a twist is a class $z\in H^2(T^4;\mathbb Z_N)\cong\mathbb Z_N^6$. It is implemented by multiplying, in each plane $(\mu,\nu)$, the plaquettes of one stack dual to that plane by the central element $z_{\mu\nu}$; the partition function $Z(z)$ depends only on the class. Let the box have $n$ time slices and transfer matrix $T$ on the spatial torus. The center symmetry acts on the Hilbert space of a time slice by unitary operators $C_k$, $k\in\mathbb Z_N^3$ (multiply the links of direction $i$ on one plane $x_i=0$ by $\omega^{k_i}$, $\omega=e^{2\pi i/N}$). They commute with $T$, and the temporal twists are $Z(k)=\operatorname{Tr}(C_kT^n)$. The joint eigenspaces of the $C_k$ are the electric-flux sectors $e\in\mathbb Z_N^3$, with projections $P_e=N^{-3}\sum_k\omega^{-k\cdot e}C_k$.

**Proved (decomposition of the seed).** Put $\rho=T^n/\operatorname{Tr}T^n$, so that $e^{-\kappa}=\operatorname{Tr}\rho^2=Z_{2n}/Z_n^2$. Define the sector weights and the sector purities
$$w_e=\frac{\operatorname{Tr}(P_eT^n)}{\operatorname{Tr}T^n}=\frac1{N^3}\sum_{k}\omega^{-k\cdot e}\,\frac{Z(k)}{Z(0)},\qquad \pi_e=\frac{\operatorname{Tr}(P_eT^{2n})}{\big(\operatorname{Tr}(P_eT^n)\big)^2}\in(0,1].$$
Since $T$ commutes with every $P_e$ and $\sum_eP_e=1$,
$$e^{-\kappa}=\frac{\sum_e\operatorname{Tr}(P_eT^{2n})}{(\operatorname{Tr}T^n)^2}=\sum_e w_e^2\,\pi_e .$$
Bounding $\pi_e\le1$ gives $e^{-\kappa}\le\sum_ew_e^2$; keeping only $e=0$ gives $e^{-\kappa}\ge w_0^2\pi_0$. Hence
$$-\log\sum_e w_e^2\ \le\ \kappa\ \le\ -2\log w_0-\log\pi_0,\qquad w_0=\frac1{N^3}\sum_{k\in\mathbb Z_N^3}\frac{Z(k)}{Z(0)} . \tag{1}$$
The left inequality is the necessary condition of R63 (there with eight sectors, $N=2$). The right inequality is new in this program. Each $Z(k)/Z(0)=e^{-F(k)}$ is the exponential of a vortex free energy, and $|Z(k)|\le Z(0)$ because $C_k$ is unitary and commutes with the positive operator $T^n$.

The seed $\kappa\le1/45$ therefore follows from two statements on the box of the seed:

- **Topological part.** $-2\log w_0\le1/90$, that is, the mean of $Z(k)/Z(0)$ over the $N^3$ temporal twists is at least $e^{-1/180}\approx0.9945$. In 't Hooft's picture this is the statement that the free energy of a center vortex wrapping the short box is exponentially small, which he identifies with confinement of electric flux.
- **Glueball part.** $-\log\pi_0\le1/90$: inside the sector of zero flux the state $P_0T^nP_0$ is pure to within one part in ninety. This is the statement that every excitation of zero flux in the spatial box of side $2L$ is suppressed at time $L$.

YM-N08 measures a surrogate of the left side of (1). The third addendum registered today measures how that surrogate decays for sizes up to $x=2.2$.

**What topology does not give.** The classes $z$ label sectors; they do not bound the free energies $F(k)$. Whether $F(k)\to0$ at a fixed physical size, uniformly in the lattice spacing, is the dynamical question. The fractional instanton number of LM (2.14) governs the dependence on the vacuum angle in twisted sectors and does not enter $\kappa$ at vanishing angle, where all weights are positive.

## The free photon as a control

**Source-claims.** In the $u$-plane integral the photon of the low-energy theory contributes a sum over line bundles, $\lambda\in H^2(X;\mathbb Z)+\tfrac12w_2(V)$, which is a Siegel–Narain theta function of signature $(b_2^+,b_2^-)$; its modular transformation under $\tau\to-1/\tau$ follows from Poisson resummation and expresses electric–magnetic duality (LM §8.3, §8.4, equations (8.38) and following).

This is the exact abelian model of the flux sums in (1): the flux sectors are the summands of the theta function, and duality is the Fourier transform over fluxes. It is a model of a *massless* phase. In such a phase nothing sets a scale, so on a box of fixed shape $\kappa$ does not depend on $L$. The conditional theorem then forces $\kappa>1/45$ at every $L$, since otherwise the recurrence $\kappa(2n)\le44\,\kappa(n)^2$ would produce a gap.

**Estimate.** For free Maxwell theory on the spatial torus of side $2L$ at Euclidean time $L$, each oscillator of frequency $\omega$ contributes the factor $\tanh(L\omega/2)$ to the purity. With $\omega=\pi\lvert m\rvert/L$, $m\in\mathbb Z^3\setminus\{0\}$, and two polarizations,
$$\kappa_{\text{osc}}=-2\sum_{m\neq0}\log\tanh\frac{\pi\lvert m\rvert}{2}\approx1.94,$$
of which the six lowest modes contribute 1.04. The flux sectors add a nonnegative amount. So $\kappa\ge1.94$ for the free photon on this box, and about three times as much for the three gluons of $SU(2)$ at leading order in a small box. The seed asserts that for Yang–Mills theory this quantity, which starts near 6 at short distance, falls below $1/45$ at some physical size; YM-N08 places that size above $L\sqrt\sigma=1.6$.

## Research tasks

Each task names the resource for which it is suited. Outputs of hosted models are unreviewed leads until a member of the program has checked them.

| Task | Content | Resource | Deliverable and test |
|---|---|---|---|
| Q1 | Derive (1) independently, including the exact Fourier relation between temporal twists and flux sectors for the Wilson action with the conventions of R61, and the statement that $Z(k)$ depends only on the class of the twist. | Two hosted models of different families (text only), then a human or Claude check | Two derivations that agree with each other and with R63 at $N=2$ |
| Q2 | Formalize (1) in Lean on the transfer-matrix framework of R61 to R65: `purity_eq_sum_sectors`, `kappa_le_flux_plus_zero_sector`. | Desktop CPU (after the replay), Claude or Codex | Kernel-checked statements; standard axioms |
| Q3 | Exact value of $\kappa$ for free Maxwell theory on the box of the seed, in the continuum (oscillators and theta function, with its dependence on the coupling) and for the Gaussian lattice theory; comparison with compact $U(1)$ lattice gauge theory at weak coupling. | Mac mini CPU (exact arithmetic in Rust), one hosted model for the closed formulas | A table of $\kappa$ against shape and coupling; check that $\kappa>1/45$ throughout the massless phase |
| Q4 | Decay law of the winding correlation at $x=1.90$, 2.05, 2.20 (third addendum of YM-N08, registered December 4). | Laptop CPU and GPU, desktop GPU, Mac mini CPU (running) | Registered reading at 12:00 UTC December 5; predictions 8 to 11 |
| Q5 | Direct measurement of the vortex free energies $F(k)$, hence of $w_0$ and of every $w_e$, on the boxes of YM-N08 by staged insertion of the twist (one plaquette of the stack at a time). This replaces the surrogate by the quantity in (1). | Codex for the implementation in `Rust/lattice-gauge` (CPU first, then CUDA); laptop and desktop GPUs for the runs | Validation against exact strong-coupling values and against small lattices by exact integration; then a registered run |
| Q6 | The gauge fourth variation under plaquette twists (YM-G03), which decides whether the positivity structure of the two-dimensional proof survives for twists. | Codex (first derivation, running); a second family for the independent derivation | As the task YM-G03 states |
| Q7 | Literature with verified references: rigorous inequalities between vortex free energies and Wilson loops or the transfer-matrix spectrum (Tomboulis and Yaffe; Kovács and Tomboulis), 't Hooft's duality inequality, finite-temperature results (Borgs and Seiler), and the status of the proof of confinement claimed by Tomboulis in 2007 and criticized by Ito and Seiler. | Hosted models for leads (sent December 4), then verification of every reference at its source | A digest in which each statement carries its reference and the page where it was checked |
| Q8 | The glueball part: an instrument for $\pi_0$ analogous to the winding sign, built from a function of one time slice that is even under the center flips, with the corresponding inequality from the binning theorem R65. | Claude or Codex for the inequality; then GPUs | A proved inequality "$\pi_0\ge e^{-1/90}$ implies $\lvert r'\rvert<c$" and a registered pilot |
| Q9 | Small-volume expansion: $\kappa$ for $SU(2)$ in a box of side much smaller than $1/\sqrt\sigma$, where the constant modes are not Gaussian (Lüscher; van Baal). Gives the short-distance end of $\kappa(L)$. | One hosted model for the literature and the formulas; Mac mini for numerics | $\kappa$ at leading order with the treatment of the constant modes stated |

Tasks Q1, Q4, Q6 and Q7 were started on December 4. The decisions that remain with Ernest are the usual ones: integration of branches, anything sent outside, and hosted spending beyond these small text-only calls.
