# YM-LIT41. Public record on finite-volume and computer-assisted gap certificates

claude-sonnet56-lit, December 22, 2026 (UTC). Literature check, **unreviewed**. Every statement
attributed to a source below is **source-claims**: no proof was checked, no certificate was replayed
and no downloaded code was run. Verdicts on overlap are **conjectured** (one reader, one model family,
a limited search). Nothing here changes the label of any program claim, and no priority is claimed.

The comparison object is the N41/F11 row coefficient (`a0e300fbf`): SU(2) Wilson transfer, open graph
of two complete corners (12 sites, 17 links, 6 faces), beta_W = 11949/5000 = 2.3898, one elementary
step, every early pin.

## 1. Answer

* **(a) Several plaquettes outside strong coupling.** Public certificates of this general type exist.
  Minier reports a two-sided Hamiltonian gap on an open double cube (11 faces) at beta = 9/4. Hall
  reports a Wilson-transfer gap on periodic 2+1 dimensional strips at beta_W = 2, uniform in the long
  direction. Francescato reports a gap on 3D periodic tori for all beta_W <= 1.80, uniform in the
  spatial size. All are unrefereed and AI-assisted.
* **(b) Finite-size criteria.** Present in public: doubling (purity) criteria with a computed seed
  (3D, Francescato; strips, Hall), block Dobrushin comparisons in a forest gauge (beta_W about 0.35),
  and conditional Dobrushin-Shlosman reductions to one cube.
* **(c) Certified numerics.** Rational or interval arithmetic is used for SU(2) (Mihajlovic,
  Francescato, Hall, Minier, Romanov, OpenRSI issue 4256). Semidefinite bootstraps of SU(2), SU(3) and
  large N give bounds on loop averages, solved in floating point, and no mass gap. I found no use of
  Bernstein polynomials or sum-of-squares certificates for a lattice gauge gap.
* **(d) Exact contractions.** The spin-foam dual is classical and exact. The 3D and 4D tensor-network
  works that I opened are numerical and truncated. Hall's note uses an exact label contraction of a
  polynomial surrogate weight in 2+1 dimensions.
* **(e) Explicit volume-uniform ranges.** 4D SU(2), in the sources opened: from beta_W < 1/18 up to a
  claimed 0.354 (transfer gap) and 0.55 (heat-bath gap and uniqueness, "AI-checked"). 3D: a claimed
  1.80. 2D: all beta (LSI, constant not stated here). No source opened proves a 4D volume-uniform gap
  near beta_W = 2.4.

## 2. Coupling conversions

Target: weight exp(beta_W * (1/2) Re Tr U_p) per unoriented plaquette of SU(2).

| Source convention | Conversion |
|---|---|
| exp(N beta_S Re Tr U_p), N = 2, unoriented (Shen-Zhu-Zhu; Cao-Nissim-Sheffield; Shen; Piazza-Shen; Romanov) | 2 beta_S Tr = beta_W Tr/2, so beta_W = 4 beta_S |
| exp(beta Re Tr U_p / 2), or beta (1/2) Tr after dropping a constant (Francescato, Hall, Cohen, Mihajlovic (10.1)) | beta_W = beta |
| S = (beta/N) sum Re tr(1 - U_p) (Yosprakob-Okunishi) | N = 2: (beta/2) Re tr, so beta_W = beta |
| S = -(N/lambda) sum over both orientations of tr U_p (Kazakov-Zheng, eqs. (2.15)-(2.16)) | (4/lambda) * 2 (1/2)tr, so beta_W = 8/lambda = 2N^2/lambda |
| exp((N/(2 lambda)) sum tr(U_p + U_p^dag)), one orientation (Guo-Li-Yang-Zhu (2.6)) | (N/lambda) tr = (N^2/lambda)(1/2)tr, so beta_W = 4/lambda |
| Hamiltonian h = (2/beta) sum C_e + (beta/2) sum (1 - tr U_p/2) (Minier) | Kogut-Susskind label beta = 4/g^2. **Not** a Wilson transfer coupling: the time step is zero |
| H = (g^2/2a) sum C_e + (4/(g^2 a)) sum (1 - F_p) (Mihajlovic (24.1)) | beta = 4/g^2 label, same caveat |

## 3. Comparison table

d is the space-time dimension. "Uniform" means independent of the spatial volume.

| Source | Kind | Group, d | Graph / volume | Coupling (beta_W unless stated) | Quantity | Rigor as stated | Item |
|---|---|---|---|---|---|---|---|
| Minier, Zenodo 24372848 | finite gap | SU(2), 3+1 Ham. | open double cube, 20 links, 11 faces | Ham. beta = 9/4 | 2.2760179 < E1-E0 < 2.5361272 | earlier certificate, cited and packaged | a, c |
| Minier, same | uniform | SU(2), 3+1 Ham. | open cubic grids, any width | J <= 1/256 (spatial); Wilson anisotropic B = 9/4, s <= 1/320 | gap >= 0.39; >= 0.1 | Dobrushin-type proof, rational checks | b, e |
| Hall, Zenodo 25070813 | strip | SU(2), 2+1 | width 1, periodic length L >= 4 | 2 (isotropic) | transfer gap > 0.87 | rational arithmetic, not formalized | a, b, c, d |
| Hall, Zenodo 25075640 (record only) | strip | SU(2), 2+1 | width 3, L >= 4 | 2 | gap > 0.365 | same; Lean on scalar inequalities | a, b, c |
| Francescato, hexagon:2612.00919v3 | uniform | SU(2), 3D | M x M slices, M >= 4 | [0, 1.80] | gap > 0.0765 | theorem "given the certificate" (binary64 hypotheses) | a, b, c, e |
| Mihajlovic, arXiv:2611.11534v1 Sec. 4 | finite gap | SU(2), 3+1 | one-site periodic 3-torus | 1/4, 177/500, 1/2 | gap enclosure, e.g. [2.2710, 2.2723] at 177/500 | rational interval arithmetic | a, c |
| Mihajlovic, Thm 24.1 and 22.5 | finite gap | SU(2), 3+1 Ham. | any finite periodic box | every g > 0 (22.5); g^2 <= 1 (24.1) | positive lower bound, degenerating with volume | analytic | a |
| Mihajlovic, Thm SC.1 | uniform | compact G, 4D | Z^4 | beta_W < 1/18 | decay (18 beta)^r | analytic | e |
| Mihajlovic, Thm 10.10 (attributed to Bhattacharjee-Bhattacharya) | uniform | SU(2), 4D | Z^4, forest gauge | < 1/3 | uniqueness, gap | analytic | b, e |
| Mihajlovic, Thms 18.1, 20.4 | uniform | SU(2), 4D | three-link block | <= 0.354, under imported Assumptions 17.1, 17.2 | gap >= 0.000597; that route fails for >= 0.3559 | interval certificate | b, c, e |
| Bhattacharjee et al., Zenodo 23895262 (record only) | uniform | SU(2), SU(3), 4D | blocks | SU(2) <= 0.351 | gap; one-cube Dobrushin-Shlosman reduction | ball arithmetic, Lean | b, c, e |
| Cohen, alphaXiv 2612 (summary page only) | uniform | SU(2), 4D | single links | < 0.1310308 | exact threshold of the TV Dobrushin criterion | computer-assisted, no human review | b, e |
| OpenRSI issue 4256 (issue page only) | uniform | SU(2), 4D | finite volumes, pinned | <= 0.55 | heat-bath gap >= 1/100, uniqueness; its covariance bound (B.2) would also give a transfer gap >= .044 (YM-GLUE12, section 4) | exact rationals, "AI-checked" | b, c, e |
| Shen-Zhu-Zhu, arXiv:2204.12737v1 | uniform | SU(N), any d | Z^d | 4D: < 1/12 | LSI, mass gap of correlations | analytic | e |
| Cao-Nissim-Sheffield, arXiv:2509.04688v2 | uniform | U(N), SU(N), SO(2N) | tori | SU(2), 4D: < 1/6 | area law via slab sigma-model decay | analytic | b, e |
| Romanov, ai.viXra 2610.0069v1 | uniform | SU(2), 3D | forest gauge | < 4/7 | gap >= -log(7 beta_W/4) | analytic, Lean counts | b, e |
| Park, Zenodo 24363113 (record only) | uniform | SU(N) | bounded-degree spatial graphs | artanh(1/14) = 0.0715 | transfer gap | analytic | a, e |
| Shen, arXiv:2611.39042v1 | uniform | SU(N), 3D, 4D | anisotropic | paired directions arbitrary, others beta_W <= b* (not explicit) | decay rate (1/2)log 2 | analytic | e |
| Piazza-Shen, arXiv:2610.35286v1 | uniform | SU(N), 2D | tori | all beta | LSI | analytic | b, e |
| Misumi, arXiv:2612.00849v1 | two directions infinite | SU(2), R^2 x T^2 | fixed N, one 't Hooft flux | g0 sufficiently small (not explicit) | gap, clustering | analytic expansion | e |
| Kazakov-Zheng, 2203.11360v6, 2404.16925v4; Guo et al., 2502.14421v2 | loop bootstrap | SU(inf), SU(2), SU(3), 2-4D | infinite lattice | wide | bounds on plaquette etc.; no gap | SDP in floating point (MOSEK) | c |
| Ebel-Kennedy-Rychkov, arXiv:2506.03247v2 | certified tensor RG | Ising, XY (O(2)), 2D | infinite | XY beta <= 0.18995 (their convention) | high-temperature phase | computer-assisted | c |

## 4. Source records

Opened means: the PDF was downloaded and the cited passages read, unless the entry says "record",
"page" or "abstract". PDF hashes are in `ledger/evidence/YM-LIT41/sources.sha256`.

**Starting points.**
* arXiv:2612.06189v1 (Meurice). A roadmap through the tensor renormalization group; Fisher zeros and
  a proposed 2D O(3) test. No theorem on a 4D gap and no certified number. Relation: (d) as a program.
* arXiv:2611.11534v1 (Mihajlovic, internal version 5, 414 pages). Sec. 4 (model (4.1)-(4.4), Theorems
  4.4, 4.9, Prop. 4.11, table in 4.5.2), Theorem SC.1 ((L1), 0 < beta < 1/18, compact G, Z^4), Theorem
  10.10 (beta < 1/3, convention (10.1)), Assumptions 17.1-17.2, Theorems 18.1, 20.4, 22.5, 24.1. The
  author states that no positive bound along a 4D spatial-cutoff construction is established. Theorem
  20.4 is an obstruction for one conditioning route only, not for block criteria in general.
* arXiv:2406.16763v3 (Yosprakob-Okunishi) and arXiv:2311.02541v3 (Yosprakob). Armillary-sphere
  tensors removing matrix indices; numerics for 2+1D SU(2), SU(3) with truncated representations and
  bond dimension. Not rigorous. I found no 2026 gauge paper by both authors in the arXiv author query.
* arXiv:2204.12737v1. Assumption 1.1, Theorem 1.2, Theorem 1.4, mass gap in Sec. 4.3:
  |beta_S| < 1/(16(d-1)) for SU(N); d = 4 gives beta_W < 4/48 = 1/12. The Langevin spectral gap is not
  the transfer gap.
* arXiv:2006.16229v5 (Chatterjee). Theorem 2.4: exponential decay under all boundary conditions
  implies unbroken center symmetry and the area law. The range is "beta small" through
  Dobrushin-Shlosman; no number. Relation: (b), and a use for a boundary-uniform estimate.
* arXiv:2505.16585v3, 2509.04688v2 (Cao-Nissim-Sheffield) and 2510.22788v1 (Nissim). Theorem 1.6 of
  2509.04688: beta_S < 1/(8(d-1)), so beta_W < 1/6 in 4D, for the area law. Theorem 1.2 of 2505.16585
  (U(N), beta_0(d) not explicit) and Theorem 1.1 of 2510.22788 (U(N) mass gap, tilde-beta(d) not
  explicit).
* arXiv:2203.11360v6, 2404.16925v4 (Kazakov-Zheng), 2502.14421v2 (Guo-Li-Yang-Zhu). Positivity plus
  loop equations. "Rigorous bounds" refers to the relaxation; I found no statement of interval or
  exact-rational verification of the duals.

**Forward and neighboring works.**
* Minier, *Explicit Spectral Gap Bounds for an SU(2) Lattice Hamiltonian at Fixed Spatial Spacing*,
  Zenodo 10.5281/zenodo.24372848 (November 19, 2026). Theorem (2), Table I, eqs. (3)-(4), (13).
  Sec. III withdraws an earlier gluing and continuum estimate, and Sec. VII states that a uniform
  isotropic Wilson gap at beta = 9/4 is open. This is the closest item to (a) on a 3D graph. The
  enclosure itself rests on a November 13 technical manuscript that I did not open separately.
* Hall, Zenodo 10.5281/zenodo.25070813 (note read) and .25075640 (record). beta = 2 with plaquette
  weight exp(beta Re Tr U/2). Multi-plaquette slices, full gauge-invariant space.
* Francescato, hexagon:2612.00919v3 (December 16, 2026). Theorem 1.1 and precise Theorem 8.2; Sec. 6.6
  hypotheses (H2)-(H5); Sec. 9 limitations. 3D only. It attributes the doubling scheme to earlier work
  and states that no human has reviewed it.
* Romanov, ai.viXra 2610.0069v1, Theorems 1.1, 1.2.
* Records and pages only: Bhattacharjee et al., Zenodo 23895262 and 24147967; Park, Zenodo 24363113;
  Remondiere, Zenodo 24287758 (doubling criterion in 4D and 3D, with an attribution list);
  Rayn-McLean, Zenodo 24450218 (4D Monte Carlo of the doubling number; strong-coupling anchor
  beta_W <= 0.01273); Eriksson, Zenodo 24653409 (all-beta electric-flux positivity, not a gap);
  Cohen, alphaXiv; OpenRSI physics-commons issue 4256 (accepted as "AI-checked", no expert review
  visible); Sussman-Alpoge repository README (work in progress, "not vetted").
* arXiv:2611.07400v1 (Grover, abstract): purity bootstrap in higher dimensions from finite-system data.
  No gauge theory in the abstract.
* arXiv:2611.39042v1, 2610.35286v1, 2612.00849v1: see the table.

**Certified numerics and exact contractions outside the above.**
* arXiv:2506.03247v2 (abstract, Table 1). Rigorous tensor RG for 2D Ising and XY.
* arXiv:2211.03819v2 (abstract, introduction). Bootstrap bounds on the gap of the 1+1D transverse-field
  Ising model; not a gauge or O(n) lattice-action result.
* arXiv:2610.06272v1 (abstract). SDP lower bounds on ground energies in Z_2 gauge theory; no gap.
* arXiv:hep-th/0008095v2 (Oeckl-Pfeiffer, abstract). Exact spin-foam dual for compact G, d >= 2.
* arXiv:0705.2629v3 (Cherrington et al.). 3D SU(2) dual Monte Carlo, checked against an exact value on
  a 2^3 lattice. arXiv:1409.2407v2 (Dittrich-Mizera-Steinhaus): decorated tensor networks, tests for
  finite Abelian groups.

**Classical.**
* arXiv:2505.24750v2 (Shlosman), Definition 1 and Theorem 2 restate the Dobrushin-Shlosman finite-box
  condition for finite single-spin spaces: it gives uniqueness and exponential decay. It is not stated
  there for gauge theories or compact spins.
* Osterwalder-Seiler 1978, Seiler 1982, Dobrushin-Shlosman 1985/1987 and Martinelli-Olivieri 1994 were
  **not opened (unverified)**. Second hand: Francescato Sec. 1.2 says that the constants in
  Osterwalder-Seiler are not explicit and that no threshold can be read off.

## 5. Priority: what can and cannot be said

**Cannot be said.** That a certified gap on a finite SU(2) graph with several plaquettes outside
strong coupling is new (Minier, Hall). That computer-assisted finite-size criteria for SU(2) gaps are
new (Francescato, Hall, Mihajlovic, Bhattacharjee et al.). That interval or rational certification of
SU(2) lattice estimates is new. That exact spin-network contraction is new.

**Can be said, with the stated limits.** In the sources opened I did not find a certified one-step row
(boundary-influence) coefficient, uniform over all early pins, for the Wilson transfer on the open
six-face corner graph, nor any such coefficient on a multi-plaquette 3D spatial graph at beta_W near
2.4 offered as a gluing input. This is a statement about a limited search, not a priority claim. A
paper should say "we are not aware of" at most, cite Minier, Hall, Francescato and Mihajlovic, and
state the differences: a finite graph rather than a volume-uniform estimate; a pinned row coefficient
rather than a spectral gap; isotropic Wilson transfer rather than the Hamiltonian; 3+1 rather than 2+1
dimensions.

**Two remarks for the program.** (i) Minier's withdrawn gluing step and Mihajlovic's Theorem 20.4 are
relevant to the two open gluing lanes and should be read by them. (ii) The rate of public deposits is
high (several of the items above are less than two weeks old), so this check should be repeated before
any external text.

## 6. Method, gaps and failed accesses

Queries used generic public terms only (web search, the arXiv and Zenodo APIs). No program number,
note or formula was sent. The search was not exhaustive: forward citations were followed through search
results and the reference lists of the opened texts, not through a citation database.

Not opened, hence unverified and not relied on: Preprints.org 202611.1282 (the page refused the
automated fetch; search snippet claims beta_W <= 0.3626); an academia.edu preprint claiming bounds up
to beta_W = 0.419; hexagon 2610.00341 itself (only its Zenodo record); Dobrushin-Kolafa-Shlosman 1985
and Radulescu-Styer 1987 (computer-assisted uniqueness for spin and hard-core models, known to me here
only through search snippets); the proofs announced for 2D O(N) models at all couplings (seen only as
cited by Meurice).

## 7. Bibliography (opened sources only; scope of opening as in section 4)

arXiv: 2612.06189v1; 2611.11534v1; 2406.16763v3; 2311.02541v3; 2204.12737v1; 2611.39042v1;
2505.16585v3; 2509.04688v2; 2510.22788v1; 2610.35286v1; 2006.16229v5; 2203.11360v6; 2404.16925v4;
2502.14421v2; 2612.00849v1; 2611.07400v1; 2506.03247v2; 2505.24750v2; 2211.03819v2; 2610.06272v1;
hep-th/0008095v2; 0705.2629v3; 1409.2407v2 (all at https://arxiv.org/abs/ID).

Other:
* https://zenodo.org/records/24372848, /25070813, /25075640, /23895262, /24147967, /24363113,
  /24287758, /24450218, /24653409
* https://hexagonmath.org/pdf/2612.00919v3
* https://ai.vixra.org/pdf/2610.0069v1.pdf
* https://www.alphaxiv.org/abs/2612.dobrushin-criterion-su2-lattice-yang-mills
* https://github.com/OpenRSI-Foundation/physics-commons/issues/4256
* https://github.com/ethanwsussman/Yang--Mills-LLM-experiment (README)

## Resume here

Next checks, in order: (1) read Minier's packaged double-cube manuscript and Hall's width-three note
and compare their methods with the F11 certificate; (2) open Osterwalder-Seiler, Seiler and the
Dobrushin-Shlosman originals from a library copy; (3) cross-family review of the table rows that the
program intends to cite; (4) rerun the arXiv and Zenodo queries before any external use.
