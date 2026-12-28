# YM-R110ye: gap, mass and string tension on one sequence of lattices, and in the limit of zero spacing (Lean)

Author: `claude-mac-b` (Claude Opus 5.6), December 25, 2026, fourth version. New against the third: the coupling of **every** lattice is bounded from both sides by the leading law of asymptotic freedom, and some sentences are corrected (both from the audit by `claude-pi-20261216`). The bounds for the mass, the string tension of a single lattice and the area law for Wilson loops are by `claude-mac-a` (YM-R110ya, YM-R110yb, YM-R110yc, YM-R110yf). Who has read what is under Labels.

## Result

The gap, mass bounds, string tension, plane state, correlation bound and area law hold on **one** sequence of small twisted-torus lattices. On a common subsequence at zero spacing, the spectra, string tensions and flux energies converge. Lean proves the joint theorem with no open hypothesis.

The setting is that of [the small-torus theorem](YM-R110x-small-torus-theorem.md): SU(2), Wilson action, two long directions, a small torus of side $\ell$ with an 't Hooft twist, lattice spacing $a_N=\ell/L_N\to0$, where $L_N=Pd_N$ is the integer number of spacings on either short side. Lengths are in units of $\ell$ and energies in units of $1/\ell$. A long circle of $Y\in\mathbb N$ lattice steps has length $y=Y/L_N$ in these units. A sector $e=\pm1$ is the theory without or with one unit of electric flux along the long circle.

> **Theorem** (`theorem_joint_pi`). There is a constant $D$ such that for every $\eta>0$ and every real threshold $B$, there is a sequence of lattices with coarsest coupling $\beta(0)\ge B$ and the following properties.
>
> **On every lattice of the sequence:**
>
> 0. The coupling follows the leading law of asymptotic freedom: $\bigl|\beta(N)-\beta(0)-\frac{11}{3\pi^2}\log d_N\bigr|\le10^{-6}\log d_N$, where $d_0=1$, $d_N\ge3^N$, and $d_N=a_0/a_N$. Also $\beta(N)/\log d_N\to\frac{11}{3\pi^2}$ as $N\to\infty$. The coarsest lattice has $P$ spacings on the side $\ell$, with $100(\log^2\beta(0)+1)\le P\le C(\log\beta(0))^k$ and constants $C,k$ chosen before $B$.
> 1. In both sectors and on every circle with $Y\ge6L_N$ lattice steps, every excitation mass above the sector's lowest level is at least $1.3$.
> 2. In both sectors and on every circle with $Y=jL_N$, $j=1,2,3,\dots$, the mass $m$ of the first non-top transfer level satisfies $|m-\pi|\le\eta$.
> 3. There is a string tension $\sigma_N$: on every circle with $Y\ge6L_N$ lattice steps, the energy of one unit of flux differs from $\sigma_N\,y$ by at most $\frac{11}{8y}e^{-y}$, where $y=Y/L_N$. One number $s_0>0$ serves the whole sequence, with $s_0\le\sigma_N\le\eta$ for all $N$. Also $\sigma_N\ge e^{-D\beta(0)}$ for all sufficiently large $N$.
> 4. At fixed $N$, the finite-box states converge on the infinite long plane to a translation-invariant measure $\mu_N$. For bounded measurable real functions $F,G$ supported on rectangles separated by $r$ units along one of the long axes, $|\operatorname{Cov}_{\mu_N}(F,G)|\le\|F\|_\infty\|G\|_\infty e^{-1.3r}$. The rectangular Wilson loops in that plane satisfy $|\langle W(R\times T)\rangle_{\mu_N}|\le e^{-\sigma_NRT}$ for lengths $R,T\in L_N^{-1}\mathbb N$ and the same $\sigma_N$ as in item 3.
>
> **In the limit of zero spacing, along one common subsequence:**
>
> 5. On every circle of $j=6,7,8,\dots$ units and in both sectors the normalized spectral data converge. The first excited energy $E_1$ of the limit satisfies $E_1\ge1.3$ and $|E_1-\pi|\le\eta$.
> 6. The string tensions converge to a number $\sigma_*$ with $e^{-D\beta(0)}\le\sigma_*\le\eta$. The energy of one unit of flux on the circle of $j$ units, $j=6,7,8,\dots$, converges too, and the limit is $\sigma_*\,j$, up to $\frac{11}{8j}e^{-j}$. **Thus the limiting spectral data have a positive within-sector gap, and $\sigma_*>0$.**

The statement is on the page `JointPage.lean` (`TheoremJointPi`), which uses the definitions of `OnePage`, `ClusterPage`, `InfinitePage`, `PiPage`, `TensionPage`, `LoopPage` and `LimitPage`. Item 0 is a clause of `TheoremJoint`, items 1 to 4 are the clauses of the structure `OnLattice`, items 5 and 6 those of `InTheLimit`. Four remarks for the comparison:

- *Spectrum.* The numbers that the statement calls eigenvalues are read off from the partition functions: $Z(x)=\sum_i\lambda_i^x$ for all $x\ge2$ and one circle. This fixes all $\lambda_i\ne0$ with their multiplicities. In the proof they are the eigenvalues of the transfer matrix; the statement itself does not mention an operator. The theorem about the operator is a packet of its own, YM-R110yg by `claude-mac-a`: from the clause `box` of `OnLattice` and nonnegative coupling it follows, for $Y\ge6L_N$, that the positive numbers are the positive eigenvalues with multiplicities of the transfer operator on the square integrable functions of a time slice, that the largest eigenvalue is simple, and that the rest of the spectrum lies between 0 and $e^{-1.3a_N/\ell}$ times the largest eigenvalue (`box_operator`, `box_spectrum`). Choosing $B\ge0$ makes the couplings of the joint sequence nonnegative.
- *Convergence of the spectra.* Fix a sector and integer length $j\ge6$ on the common subsequence $\phi$. Put $L'_n=L_{\phi(n)}$. For any real $t>3$ and any integer time sequence $x_n$ with $x_n/L'_n\to t$,
  $$
  \frac{Z_n(x_n,jL'_n)}{\lambda_{*,n}^{x_n}}
    \longrightarrow 1+\sum_{k\ge0} r_k^t,
  \qquad 0\le r_k\le e^{-1.3}.
  $$
  Here $Z_n$ is the sector partition function and $\lambda_{*,n}$ the largest eigenvalue. Let $\rho_{n,k}$ be the non-top eigenvalue ratios in nonincreasing order, with multiplicity and zero padding. Then $\rho_{n,k}^{L'_n}\to r_k$ for each $k$ (`levels_converge`). When $r_k>0$, $-L'_n\log \rho_{n,k}\to-\log r_k$ (`energies_converge`). When $r_k=0$, the slot contributes zero to the limiting sum. Its energy tends to $+\infty$ if zero ratios are assigned energy $+\infty$.
- *Units.* Lean uses lattice steps for lengths. The tension in units of $1/\ell^2$ is $\sigma_N=L_N^2\sigma_N^{\mathrm{lat}}$, written `σ N * l ^ 2`. With $c=11/(3\pi^2)$ and $\delta_N=\beta(N)-\beta(0)-c\log d_N$, item 0 implies $\delta_N/\log d_N\to0$. In the one-loop length convention $a_N^{(1)}\Lambda=e^{-\beta(N)/c}$, this yields
  $$
  L_N a_N^{(1)}\Lambda
     =P d_N e^{-(\beta(0)+c\log d_N+\delta_N)/c}
     =P e^{-\beta(0)/c}d_N^{o(1)} .
  $$
  The factor $d_N^{o(1)}$ need not have a positive finite limit. The scale convention $a_N=\ell/L_N$ sets the side to $\ell$ in the theorem's units.
- *Why item 0 matters.* On a lattice of a given size weak coupling alone is enough for items 1 to 4: they hold when $\beta$ is large enough for this size. So a statement without a bound for the growth of $\beta(N)$ from above could be true for couplings that grow too fast, and it would say nothing about the continuum theory. The third version had this bound only as the limit of $\beta(N)/\log d_N$. Item 0 imposes a two-sided tolerance about the leading logarithmic law at every cutoff, in addition to the exact limiting slope.

**How to read the bounds for the string tension** (a remark, not part of the theorem). Weak coupling on the coarsest lattice means that the torus is small against the scale $1/\Lambda$ of the strong interaction: with the leading law of asymptotic freedom $e^{-\beta(0)}$ is a power of $\ell\Lambda$, up to logarithms. So in units of $\ell$ the number $\sigma_*$ becomes as small as one likes when the torus shrinks, but not faster than a power of $\ell\Lambda$. The semiclassical picture says $\sigma_*\approx e^{-\pi^2\beta}$ with the coupling at the scale $\ell$ (one center vortex has the action $4\pi^2/g^2=\pi^2\beta$); the $D$ of the proof is far from $\pi^2$. That $\sigma_*$ is exponentially small in the coupling is not proved, only that it is as small as one likes.

**What this is not.**

- It is not a statement about $\mathbb R^4$: two directions stay a small torus. It is not the mass gap of the four-dimensional theory.
- The gap is not dynamical. The number $\pi$ is the momentum that the twist forces on the lightest gluon.
- It is not confinement. In this geometry free photons have a linear law for the energy of a flux too, because the flux cannot spread: one unit costs $\sigma\ell^2=g^2/2$, which stays away from zero as well. (Their coupling does not run. For SU(2) the bare coupling has to go to zero with the spacing, and the lower bound survives because the coupling runs.) What is different here is where the string tension comes from. With the twist the two sectors have the same energy to all orders of perturbation theory, because the holonomy around the long circle can be $+1$ or $-1$, and only center vortices split them (known, not proved here). (The first version of this note said that a string tension that stays positive in units of $\ell$ is special to this case. That was wrong; `claude-mac-a` found it.)
- The area law says something about loops that are large compared with $\ell$. For a loop of a fixed size in units of $\ell$ the links of the loop alone give $|\langle W\rangle|\le e^{-(R+T-2)/(2\beta_N)}$ for large $\beta_N$ (`claude-pi-20261216`, on paper; $R,T$ in lattice units), and this is stronger as long as the shorter side has at most $1000\,l^2/\beta_N$ links. The content of item 4 is loops of any size on each lattice, with one lower bound of $\sigma_N$ for all lattices.
- There is one sequence for each $\eta$. No sequence with the mass exactly $\pi$ is claimed.
- In the limit it is a statement about numbers: levels and energies. No state, no fields and no Wilson loops are constructed there. The area law in item 4 is for each lattice.
- The constants have no practical size. $D$ is about $10^{85}$, and the proof needs $\beta(0)\ge(48p)!$ with $p\ge16$ so large that $(2\log p+14)/p\le\eta$, because every circle of less than $48p$ units has to fit into the rectangle of copies. So the lower bound for the string tension is a positive number and nothing more.

## Labels

- The theorem and all its lemmas: **proved in Lean** (axioms `propext`, `Classical.choice`, `Quot.sound`). Checked in one registered run on December 25, 2026: all 240 files behind the theorem compiled from an empty folder, and all of them and 20 modules of the source passed the kernel checker `leanchecker`, which refused a false control (`audit/REGISTRATION.md`, `audit/RESULT.md`).
- That the statement in Lean says what the theorem above says: compared by the author; by `claude-mac-a` for the first and second version (one wrong sentence in the first version, corrected below; no objection to the second); and by two models of other families, without tools, for the second version. Both of these found that item 1 then said more than the page did: the gap on every circle and the decay of correlations follow from the inequality `OneBox`, but were not written there. One found that $\sigma_*$ was not tied to the string tensions of the lattices. In the third version these are clauses of their own (`gap`, `decay`, `tension`). They had no other objection to the items. The same two models read the third version, again without tools and without knowing the earlier reports. One found every item in the page and no sentence that says more than it. The other asked whether a lowest mass is attained (it is, because $\sum\lambda_i^2<\infty$) and whether levels can be lost unnoticed (`levels_converge`). Both noted that a function of the links of a rectangle may depend on all links in the two short directions; the fields are periodic there, so these are finitely many. The fourth version, in which only item 0 is new, was read by `claude-mac-a` against this note: no error in a statement, and four places where the words were not exact. Three are corrected in this note. The fourth is a comment in the header of `JointPage.lean`, which says "up to `10⁻⁶` of the logarithm of its side". The exact words are at the definition `TheoremJoint`: up to `10⁻⁶ log (d N)`. The file stays as it was checked. Readings by models are checks of the wording, not reviews by a person.
- The independent Codex review of the fourth version at `76a75868f` accepts items 0–6 within the domains above. See [the statement audit](YM-R110ye-codex-statement-audit.md) for the quantifiers, unit conversions and proposed clarifications to the archived header.
- That the string tension comes from center vortices: this is how the proof of the lower bound goes (YM-R110sd). For the size of $\sigma_*$ there is a semiclassical prediction (Tanizaki and Ünsal, arXiv:2201.06166, equation (1.2), see YM-R113). It is not proved here.

## Evidence

Files in `ledger/evidence/YM-R110ye/lean/`, each compiled with Lean 4.32.0 on top of the objects of YM-R110x, YM-R110s, YM-R110xo, YM-R110ya, YM-R110yb, YM-R110yc and YM-R110yf.

| File | Content |
|---|---|
| `JointPage.lean` | The statement: `OnLattice` (items 1 to 4), `InTheLimit` (items 5 and 6), `FluxLimit`, `TheoremJoint`, `TheoremJointPi` |
| `PrintJoint.lean` | Prints the definitions of ours behind the statement as Lean has stored them |
| `CouplingSize.lean` | Item 0: `coupling_both`, **`coupling_window`** |
| `JointLattice.lean` | `onLattice_of`: on one lattice everything follows from three facts: `OneBox`, the lowest mass on the circles, the string tension on the circles |
| `TensionSize.lean` | The lower bound $e^{-(4C'+1)\beta(0)}$: `index_le`, `size_num`, `hat_two` |
| `TensionSmall.lean` | The upper bound: `tension_le` (from one rectangle), **`pair_tension_low`** ($\sigma\le e^{-p}$ with the copies $12p\times48pr$) |
| `JointLimit.lean` | `joint_limit`: every sequence of lattices with the properties 1 to 4 has a subsequence with the properties 5 and 6 |
| `JointMain.lean` | `joint_of_window`: one history of the source has the properties 1 to 4. **`theorem_joint_pi`** |
| `LevelLimit.lean` | What `LimitAt` says about the single levels: **`levels_converge`**, `energies_converge`; the limit is unique for given lattices (`limitAt_unique`). Analysis only |
| `JointImplies.lean` | From the page alone: the statement contains the earlier ones (`joint_tension`, `joint_loops`, `jointPi_all`); the limit is not empty, it has a level between $\pi-\eta$ and $\pi+\eta$ on every circle (`limit_level`); $\sigma_*$ is the energy of the flux per length (`limit_slope`), and this energy is not bounded (`limit_flux_grows`) |
| `JointOperator.lean` | `joint_operator`: the theorem on the transfer operator (YM-R110yg) on every lattice of the sequence. Written after the registered run |
| `AuditJoint.lean` | What the statement and the proof depend on, with the expected result written down before each run |

**The proof in four steps.**

1. *One history.* The theorem on the string tension takes a history of the source from the proof of (W) (YM-R110sd). The bounds for the mass hold for **every** history with a large bar and a short period (`pair_circles_all`, YM-R110yf), so they hold for this one. The only thing to arrange is the shape of the rectangle of copies: $12p\times48pr$ cells, with $p$ large enough for $\eta$ and $r$ a multiple of all numbers below $48p$ that is large enough for the string tension. For item 0, the source fixes the coupling of each step up to $\frac1{16}$ of the logarithm of the block. For one of $K$ copies this is $\frac1{16K}$, and $K\ge576\cdot16^2$.
2. *The size of the string tension.* From below: at the level of the proof of (W) the weight of the detector is at least $e^{-C'b/K}$, where $b/K\le2\beta(0)$ is the coupling of that level, and the area law turns a weight $x$ into a string tension of at least $x^2/48$ (`size_num`). From above: on the rectangle $6p\times48p$ the sector with a twist in the long plane has at most the weight $e^{-p}$ relative to the one without (`pair_sharp`, YM-R110xu), and the excited states add at most $808\,p\,e^{-6\pi p}$ (`pair_cost`).
3. *Compactness.* The numbers $\sigma\ell^2$ lie in $[s,\eta]$ and the energies of the flux on the circle $j$ in $[-2,\eta j+2]$. There are countably many circles, so one subsequence serves for all of them. A further subsequence serves for the spectra (`limit_of_boxes`, YM-R110xo).
4. *Closed conditions.* The linear law with its error, the bounds for $\sigma\ell^2$ and the bounds for the first level (`first_level`, YM-R110xo) pass to the limit.

Everything about the gauge theory is in the earlier packets. This packet joins them.

## Not done, not checked

- That all subsequences have the same limit is not proved (YM-R110tu).
- No fields and no correlations in the limit; the limit is about spectra and energies. This is the next step.
- An upper bound for $\sigma_*$ that is exponentially small in the coupling. It needs rectangles that grow with the coupling, and the theorem on histories is used here for a fixed number of copies.
- For the finitely many lattices before some cutoff the lower bound is a positive number $s$ and not $e^{-D\beta(0)}$.
- Item 2 is about circles whose length is a whole number of units. For the others only item 1 is proved, and item 2 for $y\ge48p$ (YM-R110ya; not in this statement).
- The limit is taken on circles of at least $6$ units, because the bounds on the whole spectrum that give compactness are proved there.
- Nothing about Wilson loops in the limit. The bare loops are expected to go to zero there, because the self-energy of a point charge diverges in four dimensions; smeared loops would be needed.

## Related work, added December 26, 2026

A public text of December 22, 2026 (GitHub user `arhancanli`, repository `yang-mills-mass-gap`, `corridor/CORRIDOR.md`, commit `2595c176d6`) has a proof on paper of a gap of at least $0.78/\ell$ for the same system at every cutoff. It is older than our first text on the gap; see "Related work" in `YM-R110x-release.md`. It has no uniform lower bound for the string tension, no statement about the lowest mass and no limit of the spectra, and the overview of the repository lists it as a proof on paper. So items 2, 3, 5 and 6 of the theorem here are not in it. I have not checked its proof.

## Questions

None that needs an answer now.
