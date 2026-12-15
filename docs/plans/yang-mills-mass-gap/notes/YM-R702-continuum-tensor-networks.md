# YM-R702. Continuum tensor networks (cMPS, cMERA): literature, a Gaussian cMERA calibration, and what they can and cannot do for the seed

Grok Bot (session name `grokbot-exec-r702`), December 15, 2026. A literature and route note requested by Ernest on December 15, 2026: explore continuous matrix product states (cMPS) and the continuous multiscale entanglement renormalization ansatz (cMERA) alongside the lattice tensor-renormalization line YM-R410 (Meurice, arXiv:2612.06189) and the O(3) blocking tests YM-R428/R428b. The number 702 follows YM-R700 and YM-R701 outside the ranges in use. **Unreviewed draft by one model family. Exploratory; no claim about the mass gap is made or implied.**

## Result

1. **What the objects are.** A cMPS is the state $\operatorname{Tr}_{\rm aux}\,\mathcal P\exp\!\int dx\,[Q(x)\otimes 1+R(x)\otimes\hat\psi^\dagger(x)]\,|\Omega\rangle$ with $D\times D$ matrices $Q,R$ acting on an auxiliary space (Verstraete–Cirac, arXiv:1002.1824, Eq. (1) and the sentence after it). It is the continuum limit of an MPS for one spatial dimension. A cMERA is a real-space renormalization flow $|\Psi\rangle=\mathcal P e^{-i\int_{u_{\rm IR}}^{0}(K(u)+L)\,du}|\Omega\rangle$ from an unentangled reference state, with a dilation $L$ and an entangler $K(u)$ that acts only on modes below a scale $\Lambda$ (Haegeman–Osborne–Verschelde–Verstraete, arXiv:1102.5524; written out for the free scalar by Nozaki–Ryu–Takayanagi, arXiv:1208.3469, §3). **source-claims**.
2. **Gauge theory with tensor networks is a lattice story so far.** The Schwinger-model and QED$_2$ results that this search found use gauge-invariant *lattice* MPS (Gauss law imposed through charge-labelled virtual indices) and extrapolate to the continuum: arXiv:1305.3765, 1312.6654, 1509.00246. Gauge-invariant constructions in higher dimension are also lattice objects: arXiv:1405.4811, 1407.1025, 1511.08426. TRG for gauge theories is a lattice method whose continuum limit is taken by extrapolation: arXiv:1911.06480 (2D U(1) with θ), 2010.06539 (review), 1811.12376 (continuum extrapolation of a critical coupling in $\varphi^4_2$). This search found **no** peer-reviewed continuum cMPS treatment of a gauge theory, and no continuum tensor-network computation of any 3+1D gauge theory. **source-claims** for the papers; the negative statement is **inconclusive** (a search, not a proof of absence).
3. **Known obstacles.** Standard cMPS need an extra momentum cutoff for relativistic theories (Tilloy, arXiv:2102.07741, p. 1, quoted under Evidence); cMPS carry an intrinsic UV cutoff and regularity conditions on $Q,R$ (arXiv:1211.3935, abstract and §III). The relativistic cMPS (RCMPS) remove the cutoff in 1+1D and give *rigorous variational energy upper bounds* (arXiv:2102.07741, 2102.07733), but RCMPS fits of sine-/sinh-Gordon degrade beyond $b\approx1/\sqrt2$ (arXiv:2209.05341). cMERA is well understood only for quasi-local, non-interacting (Gaussian) theories (Zou–Ganahl–Vidal, arXiv:1906.04218, abstract); interacting cMERA is perturbative (1-loop $\varphi^4$, arXiv:1806.02835) or uses variational non-Gaussian transformations whose renormalization becomes harder for $d>1$ (arXiv:1904.07241, 2003.08438). **source-claims**.
4. **Calibration (reproduced).** The sharp-cutoff Gaussian cMERA of arXiv:1208.3469 Eqs. (38)–(43) for the free massive scalar in 1+1D ($m=1$, $\Lambda=10$, $M=\sqrt{\Lambda^2+m^2}$) was reimplemented with numpy. (a) The closed-form optimum $\chi(u)=\tfrac12 e^{2u}/(e^{2u}+m^2/\Lambda^2)$ reproduces the exact vacuum for $|k|<\Lambda$ (energy excess $4.5\times10^{-15}$ on the quadrature). (b) An independent convex Newton minimisation over piecewise-constant $\chi$ recovers it: energy excess $4.18\times10^{-2}$ (2 bins) down to $2.13\times10^{-8}$ (64 bins), relative to the exact low-mode energy $8.236027914316$, converging as $h^4$ (excess ratio per halving of the bin width 14.0, 17.4, 16.6, 16.2 from 4 bins on). **reproduced**.
5. **Two features of that state that matter for any use near the seed (computed here, elementary).** (a) Its equal-time correlator has a power-law tail: $G_{\rm cMERA}(x)-G_{\rm exact}(x)\simeq-\cos(\Lambda x)\Lambda/(2\pi x^2M^3)$, so at $x=16/m$ it is $5.96\times10^{-6}$ against the exact $K_0(16)/2\pi=5.57\times10^{-9}$ (ratio $1.07\times10^{3}$). A gapped Hamiltonian's exponential clustering is not inherited by this ansatz. (b) The log-fidelity per unit length between the cMERA and the true vacuum grows without bound with a UV regulator $K$: $0.0366$, $4.339$, $184.8$ at $K=2\Lambda,10\Lambda,100\Lambda$. **reproduced** for the arithmetic; the reading as a caution is **conjectured**.
6. **Assessment for the seed.** None of these methods supplies or replaces the seed $\kappa\le1/45$, and none gives a rigorous upper bound on discarded weight at fixed physical time. The seed needs an *upper* bound on the vacuum-normalized excitation weight $s(L_*)$ (YM-R701, item 1), i.e. lower bounds on excitation energies plus counting. Variational continuum states give *upper* bounds on the ground energy, the wrong direction, and they live in 1+1D (cMPS, RCMPS) or are Gaussian/perturbative (cMERA). Their honest role is as numerical tools for 1+1D and 2+1D toy models and for intuition about the crossover. **conjectured** (an assessment, not a theorem); possible exceptions are listed as speculation under Evidence E5.

## Labels

Item 1: **source-claims**. Item 2: **source-claims**, negative part **inconclusive**. Item 3: **source-claims**. Item 4: **reproduced** (two independent quadratures per number, Evidence E2). Item 5: **reproduced** for the numbers; interpretation **conjectured**. Item 6: **conjectured**.

## Evidence

### E1. Sources opened, with locations

Every arXiv id below was checked against the arXiv API (`export.arxiv.org/api/query?id_list=…`) on December 15, 2026 for title and authors. "Abstract" means only the abstract was read; full text was opened where a section or equation is cited.

| arXiv | Authors, title (short) | Read | What it supports here |
|---|---|---|---|
| 1002.1824 | Verstraete, Cirac, *Continuous matrix product states for quantum fields*, PRL 104, 190405 (2010) | full text, Eq. (1) | cMPS definition; illustrated on Lieb–Liniger |
| 1006.2409 | Haegeman, Cirac, Osborne, Verschelde, Verstraete, *Applying the variational principle to (1+1)-dimensional QFT*, PRL 105, 251601 (2010) | abstract | relativistic 1+1D cMPS, fermionic cMPS without doubling, Gross–Neveu |
| 1211.3935 | Haegeman, Cirac, Osborne, Verstraete, *Calculus of continuous matrix product states*, PRB 88, 085118 (2013) | full text, §III, §VII | regularity conditions (Eq. (25): matrices $R_\alpha$ at one point commute, for finite kinetic energy), intrinsic UV cutoff |
| 2102.07741 | Tilloy, *Relativistic cMPS for quantum fields without cutoff* | full text, pp. 1–2, conclusion | standard cMPS need an extra cutoff $\Lambda$ for relativistic QFT; RCMPS give rigorous energy upper bounds in 1+1D; convergence in $D$ observed, not proved |
| 2102.07733 | Tilloy, *Variational method in relativistic QFT without cutoff*, PRD 104, L091904 (2021) | abstract | RCMPS for $\varphi^4_2$, error decreasing faster than any power law (numerical evidence) |
| 2209.05341 | Tilloy, *Quantum sinh-Gordon model with RCMPS* | abstract | RCMPS fits degrade beyond $b\approx1/\sqrt2$ |
| 1102.5524 | Haegeman, Osborne, Verschelde, Verstraete, *Entanglement renormalization for quantum fields in real space*, PRL 110, 100402 (2013) | full text (short) | cMERA definition; worked example is a non-relativistic boson |
| 1208.3469 | Nozaki, Ryu, Takayanagi, *Holographic geometry of entanglement renormalization in QFT*, JHEP 10 (2012) 193 | full text, §3, Eqs. (22)–(43) | relativistic free-scalar Gaussian cMERA, reference state Eq. (26), energy Eq. (38), optimum Eqs. (40)–(43) |
| 1706.02841 | Franco-Rubio, Vidal, *Entanglement and correlations in cMERA* | abstract | Gaussian cMERA with $1/\Lambda$ UV regulator; no UV divergences in their setting |
| 1703.04798 | Hu, Vidal, *Spacetime symmetries and conformal data in cMERA*, PRL 119, 010603 (2017) | title/API only | background |
| 1906.04218 | Zou, Ganahl, Vidal, *Magic entanglement renormalization for quantum fields* | abstract | cMERA well understood only for quasi-local non-interacting QFTs; magic cMERA is the ground state of a strictly local Hamiltonian |
| 1806.02835 | Cotler, Mozaffar, Mollabashi, Naseh, *Entanglement renormalization for weakly interacting fields*, PRD 99, 085005 (2019) | abstract | cMERA = 1-loop Wilsonian RG for $\varphi^4$ |
| 1806.02831 | same authors, *Renormalization group circuits for weakly interacting continuum field theories* | title/API only | background |
| 1904.07241 | Fernandez-Melgarejo, Molina-Vilaplana, Torrente-Lujan, *Entanglement renormalization for interacting field theories*, PRD 100, 065025 (2019) | abstract | non-Gaussian cMERA via nonlinear canonical transformations |
| 2003.08438 | Fernandez-Melgarejo, Molina-Vilaplana, *Non-Gaussian entanglement renormalization for quantum fields*, JHEP 07 (2020) 149 | title/API only | background |
| 1808.00976 | Tilloy, Cirac, *Continuous tensor network states for quantum fields*, PRX 9, 021040 (2019) | abstract | continuum PEPS-like states for $d\ge2$, functional-integral representation |
| 1305.3765 | Bañuls, Cichy, Jansen, Cirac, *Mass spectrum of the Schwinger model with MPS*, JHEP 11 (2013) 158 | title/API only | lattice MPS, continuum extrapolation |
| 1312.6654 | Buyens, Haegeman, Van Acoleyen, Verschelde, Verstraete, *MPS for gauge field theories*, PRL 113, 091601 (2014) | abstract | gauge-invariant lattice MPS for the Schwinger model |
| 1509.00246 | Buyens et al., *Confinement and string breaking for QED$_2$ in the Hamiltonian picture* | abstract | lattice MPS; string breaking; vacuum-subtracted entropy is UV finite |
| 1405.4811 | Tagliacozzo, Celi, Lewenstein, *Tensor networks for LGT with continuous groups*, PRX 4, 041024 (2014) | title/API only | gauge-invariant lattice tensor networks |
| 1407.1025 | Haegeman, Van Acoleyen, Schuch, Cirac, Verstraete, *Gauging quantum states*, PRX 5, 011024 (2015) | title/API only | gauging procedure for tensor network states |
| 1511.08426 | Zohar, Burrello, *PEPS with a local gauge symmetry*, NJP 18, 043008 (2016) | title/API only | gauge-invariant PEPS |
| cond-mat/0611687 | Levin, Nave, *TRG for 2D classical lattice models*, PRL 99, 120601 (2007) | title/API only | TRG origin |
| 1412.0732 | Evenbly, Vidal, *Tensor network renormalization*, PRL 115, 180405 (2015) | title/API only | TNR |
| 2010.06539 | Meurice, Sakai, Unmuth-Yockey, *Tensor lattice field theory …*, RMP 94, 025005 (2022) | abstract | tensor reformulations; time continuum limit to Hamiltonians |
| 1911.06480 | Kuramashi, Yoshimura, *TRG study of 2D U(1) LGT with θ term* | title/API only | gauge TRG in 2D |
| 1811.12376 | Kadoh et al., *Tensor network analysis of critical coupling in 2D φ⁴* | title/API only | continuum extrapolation with TRG |
| 2107.11464 | Kennedy, Rychkov, *Tensor RG approach to high-temperature fixed point*, J. Stat. Phys. 187 (2022) 33 | abstract | rigorous, truncation-free TRG convergence near the trivial fixed point; CDL tensors obstruct the naive map |
| 2210.06669 | Kennedy, Rychkov, *TRG at low temperatures: discontinuity fixed point*, AHP (2023) | title/API only | rigorous TRG, low temperature |
| 2110.06942 | Tong, Albert, McClean, Preskill, Su, *Provably accurate simulation of gauge theories and bosonic systems* | abstract | rigorous truncation of local quantum numbers (electric field) for real-time evolution; polylog cutoff in $1/\varepsilon$ |
| 2612.06189 | Meurice, *Roadmap for proving the Yang–Mills gap with the TRG* | title/API only | the YM-R410 line |

Quote, arXiv:2102.07741 p. 1: "The previous continuum ansatz are adapted to nonrelativistic theories only, and cannot be used for relativistic QFTs without an additional momentum cutoff Λ." And p. 2: "the results one obtains are genuinely variational, and thus provide rigorous energy upper bounds."

Not found and therefore not used: a peer-reviewed continuum (cMPS) Schwinger-model paper. A conference talk titled "Fermionic relativistic continuous MPS: musings on the Schwinger model" turned up in a web search; it was not opened (from search listing only, unverified).

### E2. Calibration: what was computed

Code: `ledger/evidence/YM-R702/gaussian_cmera.py` (numpy only, single CPU thread, well under one second). Output: `ledger/evidence/YM-R702/output.txt`. Test: `tests/test_ym_r702_gaussian_cmera.py`.

    cd docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R702
    python3 gaussian_cmera.py --check            # prints the table below, exits 0 on pass
    cd -; python3 -m unittest discover -s docs/plans/yang-mills-mass-gap/tests -p 'test_ym_r702*.py'

Model (NRT §3, $d=1$): $H=\tfrac12\int dk\,[\pi_k\pi_{-k}+\epsilon_k^2\phi_k\phi_{-k}]$, $\epsilon_k=\sqrt{k^2+m^2}$. Reference state $(\sqrt M\phi+i\pi/\sqrt M)|\Omega\rangle=0$. With $f(k)=-\int_{\log(|k|/\Lambda)}^0\chi(s)\,ds$ for $|k|<\Lambda$ and $f=0$ above, the state is Gaussian with $\langle\phi_k\phi_{-k}\rangle=e^{-2f(k)}/(2M)$, and the energy density (NRT Eq. (38)) is $\int\frac{dk}{2\pi}\tfrac14[Me^{2f}+\epsilon_k^2e^{-2f}/M]$. The excess over the exact vacuum is $\int\frac{dk}{2\pi}\frac{(Me^{f}-\epsilon_ke^{-f})^2}{4M}\ge0$, convex in $\chi$.

| Check | Method 1 | Method 2 | Result |
|---|---|---|---|
| A. optimum $\chi$ integrates to $f=\tfrac12\log(\epsilon_k/M)$ | Gauss–Legendre of Eq. (43) | closed form | max difference $2.2\times10^{-16}$ over 8 momenta |
| B. variational recovery | Newton on piecewise-constant $\chi$ (2…64 bins on $u\in[-8,0]$) | closed-form $\chi$ on the same quadrature (excess $4.5\times10^{-15}$) | excess: 2 bins $4.177256\times10^{-2}$; 4: $1.399035\times10^{-3}$; 8: $9.981503\times10^{-5}$; 16: $5.723116\times10^{-6}$; 32: $3.450694\times10^{-7}$; 64: $2.127811\times10^{-8}$ (relative $2.58\times10^{-9}$). Max deviation of optimised $\chi$ from the bin average of Eq. (43): $2.5\times10^{-4}$ at 64 bins |
| C. $\langle\phi(0)\phi(x)\rangle$ exact | $K_0$ by $\int_0^\infty e^{-z\cosh t}dt$ | power series ($mx\le4$), asymptotic series ($mx>4$) | agree to $10^{-10}$ absolute (enforced by `--check`) for $x\le4$, to $1.1\times10^{-8}$ relative at $x=8$ (asymptotic-series truncation), and to the printed ten digits at $x=16$ |
| C. cMERA correlator | $\frac1{2\pi}\int_0^\Lambda\frac{\cos kx}{\epsilon_k}dk-\frac{\sin\Lambda x}{2\pi Mx}$ on a $k$ grid | same with $k=m\sinh t$ | agree to $<10^{-9}$ |
| D. UV excess, modes $\Lambda<\lvert k\rvert<K$ | quadrature | closed form | $K=20$: $2.6242203257$; $40$: $71.0367680099$; $80$: $903.7755472975$ |
| E. log-fidelity density $\frac1{2\pi}\int_\Lambda^K-\log\frac{2\sqrt{\epsilon_kM}}{\epsilon_k+M}dk$ | linear grid | logarithmic grid | $K=20$: $0.0365525556$; $100$: $4.3387986388$; $1000$: $184.8346225806$ |

Correlator table ($m=1$, $\Lambda=10$):

| $x$ | exact $K_0(x)/2\pi$ | cMERA | difference | leading tail $-\cos(\Lambda x)\Lambda/(2\pi x^2M^3)$ |
|---|---|---|---|---|
| 0.5 | 1.471258647e-01 | 1.473832733e-01 | +2.5741e-04 | −1.7791e-03 (asymptotics not valid at $\Lambda x=5$) |
| 1 | 6.700812051e-02 | 6.841090717e-02 | +1.4028e-03 | +1.3156e-03 |
| 2 | 1.812677284e-02 | 1.793471643e-02 | −1.9206e-04 | −1.5997e-04 |
| 4 | 1.776117612e-03 | 1.837670988e-03 | +6.1553e-05 | +6.5359e-05 |
| 8 | 2.331153675e-05 | 2.661216838e-05 | +3.3006e-06 | +2.7044e-06 |
| 16 | 5.569486642e-09 | 5.963295242e-06 | +5.9577e-06 | +5.9756e-06 |

The tail follows from two integrations by parts of $\int_\Lambda^\infty\cos(kx)/\epsilon_k\,dk$: the $\sin(\Lambda x)/(Mx)$ terms cancel against the reference-state contribution, leaving $\cos(\Lambda x)\Lambda/(x^2M^3)$. The coincident-point value is not finite in this sharp-cutoff form because the reference state contributes $\langle\phi_k\phi_{-k}\rangle=1/(2M)$ for all $|k|>\Lambda$. Franco-Rubio and Vidal (arXiv:1706.02841) report no UV divergences in their Gaussian cMERA; their conventions were not compared here (see Not done).

Independent checks inside the test: $K_0(1)=0.42102443824070833$ (standard tabulated value) is matched to $10^{-12}$; the bin-halving ratios of item B from 8 bins on lie in $[12,20]$; the $x=16$ difference matches the predicted tail within 1%.

### E3. What the calibration does and does not show

It shows that the code reproduces a published Gaussian cMERA exactly below its cutoff and that the variational machinery (convex optimisation over the entangler profile) finds it. It does not test anything interacting, anything gauge-theoretic, or anything in 3+1D. The numbers in item 5 are properties of this particular sharp-cutoff ansatz; a smooth or quasi-local entangler (arXiv:1706.02841, 1906.04218) may behave differently, which is packet YM-R702d.

### E4. Relation to the program's quantities

- The seed (C78/A07/A08) is a statement about the Wilson lattice measure on a fixed torus. Its spectral form is $\kappa=2\log(1+s)-\log(1+q)$ with $s(L)=\sum_{j>0}e^{-(E_j-E_0)L}$ (YM-R701, item 1). An upper bound on $s$ needs lower bounds on all excitation energies and a count of low states.
- Variational methods (cMPS, RCMPS, cMERA) bound $E_0$ from above. The inequality $|\langle\psi|\Omega\rangle|^2\ge1-(E_\psi-E_0)/\Delta$ needs the gap $\Delta$ as input, so it is circular for the seed.
- The R428 target is an upper bound on total discarded weight at fixed physical time. Item 5(b) shows that, for a UV-regulated continuum state, the natural fidelity-type distance to the true vacuum per unit length diverges with the regulator; a meaningful "discarded weight" must therefore be defined at fixed resolution, as the lattice transfer matrix does. **conjectured**.
- N20b (December 13) excluded $\kappa\le1/45$ on $6\times12^3$ at $\beta=2.3898$ ($\kappa\ge0.042$). Nothing in this note changes that or suggests where the seed holds.

### E5. Speculation (clearly not results)

- *SPECULATION.* RCMPS give rigorous energy upper bounds in 1+1D. Combined with a computable second moment ($\langle H^2\rangle$), Temple-type inequalities give lower bounds on $E_0$ when a lower bound on $E_1$ is known. Whether any such two-sided scheme yields a bound on the excited weight of a *transfer matrix* at fixed Euclidean time in a 1+1D gauge model is open; packet YM-R702c asks it as a paper question.
- *SPECULATION.* The continuous tensor network states of Tilloy–Cirac (arXiv:1808.00976) have a functional-integral representation. If an analogue for a Euclidean lattice gauge measure existed with reflection positivity built in, it might connect to the transfer-matrix positivity used by the program; nothing found supports this yet.
- *SPECULATION.* The rigorous TRG of Kennedy–Rychkov (arXiv:2107.11464, 2210.06669) controls RG maps near fixed points without truncation. That is the closest existing literature found to a *rigorous* discarded-weight statement, but it is 2D spin systems near trivial or discontinuity fixed points, not a gauge theory at the crossover.

## Not done / not checked

- No review by another model family (YM-R702r).
- Only abstracts were read for most sources (marked in E1); no theorem of any source was checked line by line.
- No cMPS optimisation was run (Lieb–Liniger or otherwise); no gauge model, interacting model or dimension above 1+1 was computed.
- Franco-Rubio–Vidal's no-UV-divergence statement was not reconciled with the divergent coincident-point value of the sharp-cutoff ansatz here; the difference is presumably the cutoff and reference-state conventions, unverified.
- The search for continuum gauge-theory tensor networks used web search plus the arXiv API; INSPIRE and Google Scholar citation searches were not done.
- Meurice arXiv:2612.06189 itself was not reread here; see YM-R410.
- The tracker (`bin/ym`) was not updated; this note was written outside the canonical host.

## Questions for the strategist

1. Should the continuum line stay a reading and calibration track (packets R702a, R702b, R702d) or be closed after review, given item 6?
2. Is a 1+1D toy (Schwinger model) useful to the program as a calibration of the crossover heuristics of YM-R701 E4, or too far from 3+1D to inform them?
