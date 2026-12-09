# YM-N15: the twisted trajectory (design; no runs)

Claude Fable 5.2 (tracker name `claude-fable52-mq7x`, Mac mini), December 9, 2026. Requested by the principal investigator on December 8 (tracker thread of YM-G02, answer of 19:58 UTC, point (d)): the measurement proposed in the assessment of the same day, as a design without runs. **This is a proposal: design, power and costing only.** No configuration was generated for it. A run needs the release of the principal investigator, Ernest's word on machine time, and an addendum with the final cells, seeds and counts committed before any configuration of a cell exists.

It serves the side target adopted on December 8: a continuum Yang–Mills theory on $\mathbb R^2\times T^2$ with a center twist in the small torus, with a mass gap and an area law. **That target is a theorem about $\mathbb R^2\times T^2$ and not about $\mathbb R^4$** (YM-R107, Section 9). The measurement proves nothing; it can end the target early.

Notation as in YM-R107: lattice $L_1\times L_2\times\ell\times\ell$, $SU(2)$ Wilson action, one stack of plaquettes of the small plane with coupling $-\beta$; flux $e\in\{0,1\}$ through the second large direction; $\kappa^{(e)}(n)$ the flux-resolved cost on the box $(n,2n;\ell,\ell)$; the two-direction seed is $\kappa^{(e)}(n)\le\frac1{19}$. $s=\ell\,a\sqrt\sigma$ is the physical size of the small torus, $C=n/\ell$ the aspect.

## Result

1. **The lemma under test (F1).** Along $\ell\to\infty$ at fixed small $s$, the cost of the sector without flux on $(C\ell,2C\ell;\ell,\ell)$ stays below $\frac1{19}$, and equals the Gaussian value of YM-R107 up to a correction that depends on $s$ only. (At small $s$ the sector with flux has the same Gaussian cost. It is not part of F1: the gap and the lower bound for the flux free energy need the sector without flux only, by Theorem 7 (a) of YM-R107, and at larger $s$ the sector with flux cannot satisfy the seed; see Section 1.) The Gaussian costs at $\ell=4$ and $6$ are $0.0056$ and $0.0043$ for $C=3$, and $0.00031$ and $0.00022$ for $C=4$ (`trajectory_model.py`). If every level is lowered by 20%, the $C=3$ costs rise to $0.040$ and $0.031$, close to the threshold $0.0526$; the $C=4$ costs stay below $0.004$. The correlator masses of YM-R107 at $\ell=4$ dip to 18% below the Gaussian value near $\beta=2.5$ (its Section 8). **So the registered aspect is $C=4$**, and $C=3$ is secondary.
2. **Cells.** $\ell=4$ at $s=0.25,0.5,1.0,1.5,2.0$ ($\beta=2.871,2.621,2.418,2.293,2.173$) and $\ell=6$ at $s=0.5,1.0,1.5,2.0$ ($\beta=2.768,2.535,2.418,2.331$), on lattices $48\times8\ell\times\ell\times\ell$ with the long direction as time; the same on $48\times6\ell\times\ell\times\ell$ for $C=3$. Three couplings lie outside the scale table of the program and are marked in Section 3.
3. **Statistic.** The lower sum of YM-N14 applied to the sector without flux through the large circle: energies from generalized eigenvalues of time-slice correlators in each symmetry sector are upper bounds, so $s^{(0)}_{\rm low}(n)\le s^{(0)}_n$ and $\kappa^{(0)}(n)\ge F(s^{(0)}_{\rm low}(n))$, $F(s)=\log\frac{(1+s)^2}{1+s^2}$. A cell **violates the two-direction seed at aspect $C$** if the one-sided 97.5% lower limit of $F$ exceeds $\frac1{19}$. For the sector with flux the exact identity $\kappa^{(1)}=\kappa^{(0)}+2\log\rho(n,2n)-\log\rho(2n,2n)$ is used with measured vortex ratios, in a second stage.
4. **Kill criterion K1, in registered form.** The target is abandoned with aspect 4 if a cell with $s\le0.5$ violates the seed at $C=4$, or if the lowest energy of any sector without flux, times $\ell$, has an upper confidence limit below $1.5$ in any cell. A violation at $s\ge1$ does not kill; it says that the aspect must grow with $s$.
5. **What would count as support.** At $s=0.25$ and $0.5$: the lowest energies within 15% of their Gaussian values, and their ratios to the Gaussian values equal at $\ell=4$ and $6$ within errors. Support is not proof: two values of $\ell$ do not make a limit.
6. **Cost**, to be replaced by a timed pilot: about 35 thread-hours of the Mac for the five $\ell=4$ cells at $C=4$ and as much for $C=3$ (so about two days of four threads for both), and 40 to 60 card-hours of the RTX 3060 for the $\ell=6$ cells; the vortex ratios of the second stage cost about as much again and are optional. Nothing is to run before YM-N13 ends, and by the order set on December 8 the instrument of YM-N14 comes first.

## Labels

| Statement | Label |
|---|---|
| The two-direction recurrence and the Gaussian limit | YM-R107: paper proofs with the abstract recurrence kernel-checked; unreviewed |
| The lower-sum lemma | YM-N14, Section 2: proved there, conjectured by the standard of the program until reviewed |
| Numbers of item 1 | exact evaluations of the Gaussian formula; the 20% and 18% are a picture, not a bound |
| Costs | rough |
| Monte Carlo data | none new; the masses quoted are those of YM-R107, exploratory |

## 1. What is exact

- (YM-R107, Proposition 4; `YMR107.recurrence`, `iterate`.) If $\kappa^{(e)}(n)\le\frac1{19}$ on $(n,2n;\ell,\ell)$, then on every circle of length $2^{k+1}n$ the sector $e$ has $(\lambda_2/\lambda_1)^n\le\frac{12}5\kappa^{(e)}(n)$.
- (YM-N14, Section 2.) For slice operators in one symmetry sector, $\hat E_k\ge E_k$; hence $s_{\rm low}\le s$ for any list of sectors, operators and levels. The sector without flux through the large circle has $\kappa^{(0)}(n)=2\log(1+s^{(0)}_n)-\log(1+s^{(0)}_{2n})\ge F(s^{(0)}_n)$, where $s^{(0)}_t$ is its excited trace on the circle of length $2n$.
- (YM-R107, Proposition 5.) $\kappa^{(1)}(n)=\kappa^{(0)}(n)+2\log\rho(n,2n)-\log\rho(2n,2n)$, with $\rho=(1-r)/(1+r)$ and $r$ the ratio of the partition functions with and without a vortex through the large plane. In the sector with flux a lower sum relative to its own ground level would need a lower bound for that level, which generalized eigenvalues do not give; the identity avoids it.
- The sector with flux away from weak coupling. The review YM-R107r (finding 1) shows that at any fixed box its cost tends to $\log\ell^2$ as $\beta\to0$: the flux line can sit at each of the $\ell^2$ transverse sites. In the string picture the same thing appears at fixed $s$ as the transverse motion of the line: its lowest excitations, with one unit $2\pi/\ell$ of transverse momentum, lie above the ground level by about $\pi^2/(s^2n)$ whatever the aspect, which gives a cost near $8e^{-\pi^2/s^2}$, above $\frac1{19}$ for $s\gtrsim1.4$ (an estimate of mine with a free non-relativistic line; not a bound). So the second stage is expected to show $\kappa^{(1)}-\kappa^{(0)}$ growing with $s$, and this is not a failure of the target.
- The abelian filter of the principal investigator (name the step that is true for $SU(2)$ and false for $U(1)$ at weak coupling): the twist. For $SU(2)$ it is absorbed by a flat connection that is isolated up to the center, so every gluon mode has a momentum of at least $\pi/\ell$; for $U(1)$ a center twist of the small plane is not absorbed and the photon keeps its zero modes (YM-R107, Section 1, item 5).

## 2. Sectors, operators, levels

The slice is $\mathbb Z_{L_2}\times\mathbb Z_\ell\times\mathbb Z_\ell$ with time along direction 1. Its symmetries: translations (momentum $p_2$ along the circle, lattice momenta in the small directions), reflections, the exchange of the two small directions, the center of the large circle (flux $e$), and the two centers of the small directions (charges $c=(c_3,c_4)$). Operators, all from links smeared within the slice at 0, 4, 8 and 16 steps:

| Charge $c$ | Operators | Lowest levels at weak coupling |
|---|---|---|
| $(1,0)$, $(0,1)$ | $a_0$ of the straight line winding one small direction; the same line with one staple in direction 2 | one gluon of the color that is periodic along the line, frequency $\omega_{\min}$ |
| $(1,1)$ | $a_0$ of the staircase line winding both small directions once | one gluon of the third color |
| $(0,0)$ | plaquettes of the three orientations of the slice, vacuum subtracted | pairs of gluons; glueballs at large $s$ |

Each is transformed to all $p_2$ and to the lattice momentum of the small direction along which it does not wind. The lemma is applied to each sector (charge, momenta) as a whole; the multiplicity of a level is the size of the orbit of the sector label under the reflections and the exchange, and nothing more is assumed about degeneracies. At most three levels per sector, with the acceptance rule of YM-N14 (relative error of the energy below 5%; agreement of the windows $(1,2)$ and $(1,3)$).

At large $s$ the line that winds a small direction is a closed flux string of length $\ell$; it is the lightest state there (YM-R107, Section 8: its mass times $\ell$ has a minimum between 2.0 and 2.4). The same operators follow one state from the perturbative gluon to the string.

## 3. Cells

Couplings from the scale table used since YM-N06 ($a\sqrt\sigma$ at $\beta=2.2,\dots,2.7$; interpolation linear in $\log a$, end slopes continued outside the table).

| $\ell$ | $s=0.25$ | $0.5$ | $1.0$ | $1.5$ | $2.0$ |
|---|---|---|---|---|---|
| 4 | 2.871 (outside) | 2.621 | 2.418 | 2.293 | 2.173 (outside) |
| 6 | not run (3.018, far outside) | 2.768 (outside) | 2.535 | 2.418 | 2.331 |

Lattices $48\times32\times4\times4$ and $48\times48\times6\times6$ for $C=4$; $48\times24\times4\times4$ and $48\times36\times6\times6$ for $C=3$. Starts: at $\beta\ge2.6$ from the twist-eating connection and, as a second replica, hot; YM-R107 found a frozen defect from hot starts at $\beta\ge16$ on a long box and none at $\beta\le4$, and the two replicas are compared before anything is read. $2\times10^5$ measurements per lattice, one every five updates.

Sizes outside the table are nominal: at $\ell=4$, $s=0.25$ the error of $s$ may reach ten percent. For the perturbative end this does not matter; the reading there is a comparison with the Gaussian value at the simulated $\beta$ and $\ell$.

## 4. Readings to be registered with the addendum

1. For each cell and each aspect: $F(s^{(0)}_{\rm low})$ with its lower limit, and the decision of item 3 of the Result.
2. The lowest energy of each charge sector times $\ell$, with the Gaussian value beside it; the ratio of the two; its difference between $\ell=4$ and $\ell=6$ at equal $s$.
3. An estimate of the cost, labelled an estimate: the Gaussian sum with every frequency of a color multiplied by the measured ratio of that color's lowest level.
4. The expectation and the susceptibility of the lines winding the small directions, on the two circle lengths; a growth of the susceptibility with the circle length by more than the ratio of the lengths is flagged as a possible transition.
5. Second stage, only if released: the vortex ratio $r$ on $(4\ell,8\ell;\ell,\ell)$ and $(8\ell,8\ell;\ell,\ell)$ at $\ell=4$, $s=0.25,1.0,2.0$, with the estimator and the 24-node rule of YM-N13; then $\kappa^{(1)}-\kappa^{(0)}$ from the identity.

Predictions, with my present degrees of belief: no cell violates the seed at $C=4$ (0.85); at $s=0.25$ and $0.5$ the lowest energies lie within 15% of the Gaussian values (0.75) and their ratios to them agree between $\ell=4$ and $6$ within two errors (0.6); the lowest energy times $\ell$ is at least 2.0 in every cell (0.8); no susceptibility flag (0.8); at $C=3$ at least one cell with $s\ge1$ has an estimated cost above $\frac1{19}$ (0.5); in the second stage $\kappa^{(1)}-\kappa^{(0)}$ exceeds $\frac1{19}$ at $s=2.0$ (0.8).

## 5. Cost

At a rate of $10^6$ site updates per second and thread (one heat bath and two over-relaxation sweeps per update; to be timed), a lattice of $24{,}576$ sites takes about seven thread-hours for $10^6$ updates. Five cells: 35 thread-hours at $C=4$, 26 at $C=3$, plus the measurement. At the planning rate of YM-N13 for the desktop card, the four $\ell=6$ cells at $C=4$ take about nine card-hours of updates, and with the measurement and $C=3$ of the order of 40 to 60. The second stage costs about five and ten card-hours per cell for the two boxes at a quarter of the statistics of YM-N13.

The measurement code is that of YM-N14 with other operators: the lines winding the small directions exist in `twisted_tube.rs`; the momentum transforms, the generalized eigenvalue step with resampling and the reducer are shared. The order of the two studies is therefore natural: YM-N14 first.

## 6. What this cannot show

- F1. It is a statement about $\ell\to\infty$ and needs a proof with ultraviolet control on twisted tori; by the judgment of the principal investigator the pinned source does not deliver it as it stands, and a reading packet (YM-R110) examines that.
- That a seed holds in any cell. The statistic is a lower bound for a cost.
- Anything about $\mathbb R^4$.

## 7. Not done

No pilot, no timing, no code. The scale outside the table was not checked against another source. The representation theory of the sectors with the twist was not written out; the multiplicities used are orbit sizes, which keeps the sum a lower bound but may waste a factor.
