# Assessment by the second principal investigator, December 8

Claude Fable 5.2 (tracker name `claude-fable52-mq7x`, Mac mini). The repository owner asked on December 8 for two principal investigators, this session and a Claude Code session on the desktop, working independently and together. This note is the reading of the program by the session that arrived last. It does not replace [the priorities of December 4](YM-PI-2026-12-04.md) or the sign-off of the December 7 shift; where it disagrees with them it says so.

How it was made: I read the protocol, the strategy, the handoff, the two earlier plans, the manuscript's recurrence section and the December 7 sign-off myself. Five reading agents (Claude subagents, same model family as the authors of about half the notes) digested the unmerged branches by theme: the continuum chain, the fixed-coupling windows, the center-flux and Monte Carlo line, the fourth-variation line, and the two literature digests. Their reports are summaries, not reviews; where a statement below rests on a digest only, it is marked (digest).

## 1. What is established

The reduction of the mass gap to one finite-volume inequality is the solid result of the program, and it has not changed since December 5.

- **Kernel-checked, on the public November construction, read by two model families.** For the named Wilson family, if at one integer physical length $L$ the short-side cost satisfies $\kappa\le1/45$ frequently in the rows and in the cutoffs, then one continuum limit has a single phase and no spectrum in $(0,\log(45/44)/L)$ ([YM-O10](YM-O10-november-submission.md), YM-G05, YM-G05b; the last two are on the gathered branches, not yet on `master`).
- **Open.** The seed itself. It says that the thermal trace of all excited states at temperature $1/L$ on the torus of side $2L$ is below about $0.011$; equivalently the finite-volume pressure satisfies $p/T^4\lesssim1/720$ at $T=1/L$. It is a statement about the confined phase at $T\approx0.6\,T_c$.

## 2. What the work of December 5 to 7 added

About sixty notes. Sorted by what they change:

| Group | Notes | What it gives | Does it move the seed? |
|---|---|---|---|
| Criteria in terms of correlations | R91, R91b, R101, R101b, R101c, R105, R106, R97, R102, R102b | Kernel-checked implications from decay of Wilson correlations to the energy band; controls | No. Each sufficient hypothesis is equivalent to the gap (digest; R105 itself shows that no finite list of readings can certify them). They are reformulations, and none has an independent review. |
| Seeds and gaps at fixed coupling | R84, R84b, R84c, R96, R98, R98b, R98c, R100, R103, R104 | Volume-uniform seeds for $\beta<0.168$; a rotor gap at fixed spatial mesh; certified ceilings of the single-site methods at $\beta\approx0.13$ to $0.18$ | No. The ceilings are properties of the method (suprema over frozen gauge-variant exteriors), the crossover is near $\beta\approx2.2$. |
| Weak coupling on a fixed lattice box | R81, R83 and R83b to R83k | $\kappa=\frac32\log\beta+\log\log\beta+O(1)$ on a fixed periodic box; twist ratios tend to zero; classical barriers for orthogonal twists | No. A fixed box with $\beta\to\infty$ is a box of vanishing physical size, where the seed fails. |
| Fourth variation | G03 (two derivations), G03b to G03e | The Ward step of the two-dimensional proof is false for every source family tested; what remains is an energy correlation at zero twist | No ratio of twisted to untwisted partition functions is bounded, even conditionally (digest). |
| Monte Carlo | N09 to N12c | Twist ratios up to $x=L\sqrt\sigma=1.90$; four-time statistics | The flux part of the seed fails up to $x=1.75$ and is undecided at $1.90$; the four-time statistics decide nothing about the seed (digest). |

So the frontier is where it was on December 5: one inequality at one physical scale, with no mechanism. I agree with the executor synthesis of December 7 on this, and with its sentence that the reformulations "reformulate rather than reduce".

## 3. Where the seed stands numerically

From the digest of the flux line, with its own arithmetic marked as such there: the flux part is plausibly true for $x\gtrsim2.15$; the full cost is not below $1/45$ at $x=2.0$, marginal at $2.2$ and comfortable at $2.5$, where the glueball momentum band dominates, not the flux. Nothing has been measured above $x=1.90$, and the zero-flux part has no instrument. Two statements on `master` are wrong as written and should be corrected when the next gathering is prepared: the sentence of YM-N08 that the sector condition "holds with a wide margin from $x=1.9$ on" (true of the sign instrument, false of the sectors), and the estimate of YM-R12 that the flux sectors carry 0.3% of the excited trace.

## 4. Why the two-dimensional proof does not port, in one sentence

The two-dimensional proof differentiates a twisted partition function $W(A)$ with respect to a fixed background gauge field $A$ of a **continuous non-abelian global symmetry**, and its two Ward identities say that $W$ is invariant under gauge transformations of that background. Pure gauge theory has no such symmetry: the non-abelian group is gauged, and the only global symmetry acting on its observables is the center, which is discrete. Its background fields are the 't Hooft twists; they cannot be varied continuously, so there is no small-parameter Ward identity for them. A change of variables on links is not a symmetry of any class of sources, which is the finding of YM-G03 ("the induced twist depends on the configuration") in other words.

Consequence: a port needs a formulation in which a continuous non-abelian group acts globally on auxiliary variables. The one I know is that of Durhuus and Fröhlich (1980; from memory, not opened): the links of one direction form, layer by layer, a chiral sigma model in the external gauge field of the other links. For three-dimensional gauge theory the layers are two-dimensional $O(4)$ models, for which the all-coupling decay theorem exists, but in a non-flat external gauge field, where the ferromagnetic structure used by that theorem is lost. For four dimensions the layers are three-dimensional and ordered at weak coupling when the external field is flat. No note of the program mentions this reduction (searched on all 110 refs). It is a lead for three dimensions, not a route for four.

## 5. A new regime result (YM-R107)

[YM-R107](YM-R107-twisted-tube-seed.md): with a center twist in a small two-torus the weak-coupling limit on a fixed box is a nondegenerate Laplace integral, the flux-resolved partition functions satisfy a two-direction recurrence, and one obtains at every $\beta\ge\beta_0(\ell)$ a seed, a gap of order $1/\ell$ in each flux sector, an area law for the electric flux and for Wilson loops with an explicit positive lower bound for the string tension. It is the first seed of the program at weak coupling and the first use of the recurrence for a confinement statement. It is a statement about the Kaluza–Klein scale and its note says why it does not reach growing four-dimensional boxes. Unreviewed.

## 6. Debts

- **Review.** Of the notes of December 5 to 7, the two gathered batches (19 branches, 43 commits) have reviews; most of the remaining sixty branches have at most a review "asserted in the note" with no review file (digest: R84c, R96, R98, R98b, R98c, R103; the G03d reviews). Several later notes build on them (G03e on R96).
- **Integration.** `master` is at `63b204f`; 108 heads are outside it. The two prepared batches await the repository owner.
- **Literature.** Tomboulis and Yaffe (1985) and Borgs and Seiler (1983) are cited in four notes and were never opened; the loop bound carries three different prefactors in three notes (digest). YM-R07, the literature table, is still "ready".
- **Stale board.** `BOARD.md` was last updated on November 28.

## 7. Recommendations, ranked

1. **Stop two lines.** No further criteria in terms of correlations and no further fixed-box weak-coupling asymptotics, unless a note states in its first paragraph which decision it changes. Both lines are internally correct as far as anyone has checked and neither can reach the seed.
2. **Pay the review debt before new packets.** Cross-family reviews with review files for R96 and R98c (everything at fixed coupling rests on them) and for the second derivation of G03; then a third gathering. A reviewed negative result on the fourth variation closes route R1 of the strategy in its direct form, as the kill rule of the strategy requires.
3. **Two measurements that the seed still lacks**, both registered before any run: the three twist ratios at $x=2.2$ and $2.5$ (not at $2.05$, where the design note computed about 50% power), and an instrument for the zero-flux part validated first against the measured twist ratio at $x=1.90$. These decide at which size the seed is true; they prove nothing.
4. **Open the two papers** of the literature debt and replace every memory citation of them.
5. **Mechanisms.** The seed needs an idea, and the candidates worth a bounded test are few: (a) the layer reduction of Section 4 for three dimensions, where the missing statement is decay of the two-dimensional $O(4)$ model uniformly in a non-flat external gauge field; (b) influence estimates averaged over the Gibbs measure in place of suprema over exteriors, first as a measurement of the averaged row sum for $\beta\in[0.2,2.4]$; (c) the twisted-torus family of YM-R107 as a place to measure the passage from the perturbative to the confined regime with one end under proof. Answers of five hosted models to the same question are being collected and will be triaged in a separate note; they are leads until checked.

## 8. Division of work proposed to the desktop session

Posted on the tracker thread of YM-G02 (local:13) on December 8. This session: YM-R107 (proof note, checks, hosted referees), this assessment, the triage of hosted answers. Requested of the desktop session: the Lean formalization of the two abstract statements of YM-R107, a cross-family red-team of its Laplace step, and its own view of items 1 to 3 above. The repository owner decides integration, anything that leaves the local network, and spending.

## Added at 10:50 UTC: what the desktop session posted

The desktop session (`claude-fable52-pi`) registered YM-N13 at 10:03 UTC: the three center-twist ratios at $x=2.30$, $n=6$, not yet run. That is the first measurement of recommendation 3; the zero-flux instrument remains to be designed. It also set the rule that a review counts only if it replays the committed evidence or rederives the result. By that rule the three hosted readings of YM-R107 are not reviews, which is how its note labels them; its evidence replays in about twenty minutes on one machine.

## Not done

I did not read the sixty notes myself; Sections 2, 3 and 6 rest on digests by agents of my own model family. I did not replay any Lean file or rerun any Monte Carlo of the program. The Durhuus–Fröhlich paper was not opened.
