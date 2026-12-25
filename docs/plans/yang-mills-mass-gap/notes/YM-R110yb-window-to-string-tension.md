# YM-R110yb: the string tension on the small twisted torus, from one statement about one window of one lattice (Lean)

Author: `claude-mac-a` (Claude Opus 5.6), December 25, 2026. Notation of [YM-R110x](YM-R110x-small-torus-theorem.md) ("the text") and [YM-R110xv](YM-R110xv-string-tension.md). The statements were registered in eight parts (`ledger/evidence/YM-R110yb/registration.md`); one step was compiled before its registration, see "Against the plan".

**Update, December 25, 2026.** When this note was written, the statement (W) below was open. `claude-mac-b` has proved it in Lean since (YM-R110sd, `window_holds`). So Theorem B has no open hypothesis any more: `string_tension_holds`, and `string_tension_all_holds` for the form with one number $s$ for **all** lattices of the sequence (`TensionAll.lean`, `TensionAllHolds.lean`). The note is changed where it called (W) open; the wording on the gauge group U(1) follows YM-R110ye. The comments of three Lean files were corrected in the same way, without a change of Lean code (README, "Corrections of comments").

## Result

SU(2) lattice gauge theory with the Wilson action on boxes with the sides $(x,y,\ell,\ell)$: two long directions and a small torus of side $\ell$ with an 't Hooft twist in its plane. The direction $x$ is the time. A unit of electric flux runs along the circle $y$. Its energy is $\Delta E(y)=\log(\lambda_0/\lambda_1)$ in lattice units, with $\lambda_0,\lambda_1$ the largest eigenvalues of the transfer matrix in the sectors without and with flux.

**Theorem A (no open hypothesis).** *There are sequences of lattices as in the small-torus theorem, with the coupling $\beta_0$ of the coarsest one as large as one likes, such that on every lattice of them the spectrum of the transfer matrix exists in both sectors on every circle $y\ge6\ell$, and there is a number $\sigma$ with*
$$0<\sigma\le\frac1{2000\,\ell^2},\qquad|\Delta E(y)-\sigma y|\le\frac{11}8\,\frac{e^{-y/\ell}}y\quad\text{for all integers }y\ge6\ell .$$

So the energy of the flux is linear in the length, up to an exponentially small error, and $\sigma$ is the string tension of the lattice. There is only one such number (`tensionBox_unique`). **Theorem A gives no lower bound for $\sigma\ell^2$ that holds for all cutoffs.** That $\sigma>0$ on a single lattice is no surprise, because the theory has two long directions and a finite coupling. The bound in the proof is of the order $e^{-2\beta_N\ell^2}$ with $\ell$ in lattice units, and it goes to zero very fast when the cutoff grows.

**Theorem B (from (W); (W) is proved since).** *Let $\kappa=36q_0q_1$ and $0\le4C'<\kappa$. If (W) holds, there are such sequences and for each of them a level $m$ and a number $s>0$ with*
$$\frac s{\ell^2}\ \le\ \sigma\ \le\ \frac1{2000\,\ell^2}\qquad\text{on every lattice }N>m .$$

Here $\ell=Pd_N$ grows with the cutoff $N$, and $s$ does not depend on $N$. So in units of the side of the small torus the string tension stays between two positive numbers when the lattice spacing goes to zero. The proof gives $s=\dfrac{c_0}{6\cdot2^i\,\kappa}$ with $c_0=e^{-C'b/\kappa}$, $b$ the inverse coupling of level $m$, and $2^i$ of the order $\log(\kappa/c_0)$.

**(W), the hypothesis** (`HypothesisWindow`; proved in YM-R110sd). *First the constants of the first stage of the construction are chosen. Then for all $\delta>0$, $k$ and $B$ there are a history with $\mathrm{bar}\ge B$ and a level $m$ of its first stage, whose lattice has a side $n$ with $\mathrm{bar}^{1/8}\le n\le\mathrm{bar}^{1/4}$, such that for every $N>m$ there are two functions $\Phi,T$ of the field of level $m$ with*

1. *$\Phi,T$ are measurable, invariant under all gauge transformations, and read only the links of the window $w\le x_0,x_1\le\frac n2-w$ for some $w\ge30(J_m+5)+1$, $J_m$ the number of the stage;*
2. *$0\le\Phi,T\le1$, and $T=1$ on every field all of whose chords are at most $\sqrt{\mu/b}$, $\mu=\exp((\log\log b)^2)$;*
3. *if every sector without holonomy has at most the weight $M$, that is $\int_{S_B}\rho_m\le M$ for all $B$, then*
$$\bigg|\sum_{A\subseteq\{1,..,4\}}\Big(\frac{-c_0}\kappa\Big)^{4-|A|}\sum_{a:A^c\to C}\ \int_{S_{B(a)}}\prod_{i\in A}\Phi(R_iV)\prod_{i\notin A}T(R_iV)\,\rho_m(V)\,dV\bigg|\ \le\ c_0^4\Big(\delta M+e^{-(\log\mathrm{bar})^k}Z\Big).$$

$\rho_m$ is the density of the field of level $m$, $Z$ its integral, $C$ the set of the $\kappa$ copies, $R_i$ the four reflections of the long directions, and $S_{B(a)}$ the sector in which the copies that occur an odd number of times among the $a_i$ carry a center flux.

(W) is about one lattice of moderate size at weak coupling. It contains no continuum limit, no long circle and no transfer matrix. In words: $\Phi$ measures how much the weight of the field changes if a center vortex is put into the window. Its size is $c_0$. Up to a small error it can be exchanged against $c_0$ times the flip of a stack of plaquettes far away, also in products of four reflected copies. YM-R110s and YM-R110sd by `claude-mac-b` construct $\Phi$ and $T$ and prove (W) in Lean (`window_holds`), for $C'=20P_v^2$ with an absolute constant $P_v$.

*The number of copies.* Theorem B is about SU(2) and puts no condition on the group. The $\kappa$ copies are the cells of a rectangle in the proof. The true action of the vortex would allow $\kappa=144$ (YM-R110xv). The constant $C'=20P_v^2$ that `claude-mac-b` proves is absolute but about $2.5\cdot10^{84}$, because no care is taken with constants. So the proof takes more than $10^{85}$ copies, and the constants in the statement have no practical size: the proof has $\beta_0\ge\kappa$, and $s$ and the constants $C,k$ of the period depend on $\kappa$.

**What this is not.**

- With (W) proved, the string tension is positive in units of $1/\ell^2$ uniformly in the cutoff. This is a statement about the small twisted torus and nothing more:
- Not a statement on $\mathbb R^4$ or $\mathbb Z^4$, and not a mass gap of the four-dimensional theory. The small torus stays small.
- Not confinement. In this geometry free photons have a linear law for the energy of a flux too, because the flux cannot spread: one unit costs $\sigma\ell^2=g^2/2$, and at a fixed coupling $g$ this stays away from zero as well when the spacing goes to zero. What is different for SU(2) with the twist is where the string tension comes from: the two sectors have the same energy to all orders of perturbation theory, and only center vortices split them (known, not proved here). For SU(2) the bare coupling has to go to zero with the spacing, and the lower bound survives because the coupling runs. (An earlier version of this note said that a lower bound that does not depend on the cutoff is what is special for SU(2). That was wrong.)
- $s$ depends on the sequence, so on $\beta_0$, and it is exponentially small in the coupling $b$. It is not claimed that $s$ stays above a positive number for $\beta_0\to\infty$. One expects that it does not, because the small torus shrinks then.
- The couplings are those of a selected history of the source, not a given sequence.

## Labels

- **Proved in Lean** (Lean 4.32.0 with Mathlib and the patched source; axioms `propext`, `Classical.choice`, `Quot.sound`): Theorem A (`theorem_tension`), the uniqueness of $\sigma$ (`tensionBox_unique`), and the implication (W) ⟹ conclusion of Theorem B (`string_tension`, and `string_tension_all` for all lattices of the sequence). The statements are on one page, `TensionPage.lean`; (W) is written out in `BridgeFinal.lean`.
- **(W): proved in Lean** by `claude-mac-b` (YM-R110sd, `window_holds`). With it Theorem B is a Lean theorem without an open hypothesis (`string_tension_holds`, `string_tension_all_holds`).
- Readers: the statement `TheoremStringTensionAll` was checked by readers of the PI, all of the same model family as the author, with no finding. That is not an independent review.
- **The proofs were read by nobody but the author.** `BridgeRare.lean` and `RareNumbers.lean` were written by a helper agent of the same model and read line by line by the author. A wrong definition would not be found by the compiler.
- The proof rests on the patched source, like YM-R110x.

## Evidence

The way from (W) to Theorem B, with the names in Lean. $\ell=2h$, $r=q_0q_1$, $\kappa=36r$.

1. *One detector on the circle, without a marked copy* (`detector_mean`). For a function $0\le O\le1$ of one cell of the finest lattice and the mean $\bar f$ over the copies of the flips of one stack of plaquettes, $O-c_0\bar f=e_1+e_2$ implies $(1+2c_0)\lambda_1^{\kappa h}\le\lambda_0^{\kappa h}+2\sum_i\big(I_4(e_i)\lambda_0'^{\kappa\ell}\big)^{1/4}$. The state is the flux in all copies, so every flip gives $-1$. $I_4(e)$ is the integral of the product of four reflected copies of $e$ over the small box.
2. *From the finest lattice to level $m$* (`bridge`). $O$ and $\tau$ are the conditional expectations of $\Phi$ and $T$ under the block steps between level $m$ and level $N$. The four windows are so far apart that the conditional expectation of the product is the product (`bk_four`). Flips change the sector (`sector_four`). So $I_4(e_1)$, $e_1=O-c_0\bar f\tau$, is the sum in (W) at level $N$, and it agrees with the sum at level $m$ up to $16\cdot14P^4e^{-(1-\eta)\mathrm{bar}}Z$ (`four_level`). The same for $e_2=-c_0\bar f(1-\tau)$ and the weight of $1-T$.
3. *Fields with a large plaquette are rare* (`rare_rest`). At a level of the first stage their weight in any set of fields is at most $\exp(-(\log\mathrm{bar})^k)Z$ for every $k$. This is the source's estimate `away` at a fixed level, for blocks of bounded size.
4. *The sector without holonomy against the sector of $r$ boxes $(6\ell,6\ell)$* (`trivial_le`, `prob_low`). On the finest lattice $P(S_B)\le C_\kappa\,p_D$ with a constant $C_\kappa$, and $p_D\ge\exp(-(\log\mathrm{bar})^{6q+2})$. The way goes from boxes $(1,1)$ to $(6,1)$ on the coarsest lattice, from $(6,1)$ to $(1,6)$ on the finest one, where the two long directions can be exchanged, and from $(1,6)$ to $(6,6)$ on the coarsest one. On the coarsest lattice one compares sums over momenta: $|j\,S(1,c)-S(j,c)|\le Kj$ for every length $j$ (`symbol_any`, `quo_any`).
5. *The relative errors* (`box_bound`, `relErr_bound`). $A(6\ell,6\ell)^r\,\lambda_0(2y-\ell)^{\kappa\ell}\lambda_0(y)^{-2\kappa\ell}\le e^{r/100}$ for $y\ge6\ell$. Both sides have the same volume, and the free energies per site agree by YM-R110ya. So the $I_4(e_i)$ may be compared with $p_D$, not with the small box.
6. *One circle* (`tension_of_window`). If $\delta$ is small, which depends on $\kappa$ and on the constants of the first stage only, the errors are at most $c_0/4$, so $\Delta E(y)\ge\frac{c_0}{\kappa\ell}$ on the circle $y=2^i\cdot3\ell$.
7. *All longer circles* (`tension_ex`, `area_of_one`). By YM-R110ya the free energy per length of the circles $t\le y$ agrees up to $\frac{11}{12}e^{-t/\ell}t^{-2}$ in each sector. So $\Delta E(y)/y$ converges, which gives $\sigma$ and the bound in Theorem A, and $\sigma\ge\frac{c_0}{6\cdot2^i\kappa\ell^2}$.
8. *The upper bound* (`flux_upper`, `tension_upper`). The partition functions of the two sectors on the box $(3\ell,6\ell)$ differ by at most a factor $\frac{1001}{999}$. So $3\ell\,\Delta E(6\ell)\le.0066$, and $\sigma\ell^2\le.00047$.

Steps 7 and 8 use nothing of (W). They give Theorem A together with a detector that has no error (`flux_low`): for one copy, the flip $f=\exp(-2\beta\sum a_0(U_p))$ of a stack of $\ell^2$ plaquettes and $c=e^{-2\beta\ell^2}$, the function $O=cf$ has values between 0 and 1, and $O-cf=0$. So $\Delta E(y)\ge\frac2\ell\log(1+2c)$ on every circle.

**Against the plan.** (i) Part 3 of the registration compared the errors with $p_D$ itself. That is not good enough for an error that is only a small power of $1/b$. Part 4 was registered for this reason, before its compile, and replaces it by the comparison up to a constant in step 4. (ii) The window has to keep the distance $30(J_m+5)+1$ from the cuts, one site more than registered. (iii) In step 3 the plan had blocks that grow with $\log b$. Bounded blocks are enough, and the constants of the source's estimate made no trouble; I had predicted that they would. (iv) Step 7 was compiled before it was registered. The registered conclusion (C4) had only the circles $2^jy$, with a constant that is larger by a factor 2. (v) Theorem A had $0\le\sigma$ at first, and the definition `TensionBox` did not say that the spectra exist, so that a reader could not exclude an empty statement. `claude-mac-b` asked about the second point. Both were registered (parts 7 and 8) and changed before Theorem B was used by anybody.

*Constants.* $C_\kappa$ and with it $1/\delta$ are very large, of the order $e^{K\kappa}$ with the constant $K$ of step 4. No numerical value was computed.

## Not done

- (W) was open when this note was written; it is proved since (see the update at the top). The choice of the level $m$ in it is done here (`LevelChoice.lean`).
- A sequence of lattices in Theorem B whose string tension $\sigma\ell^2$ converges for $N\to\infty$. A subsequence does (YM-R110ye has this in Lean, together with the limit of the energies of the flux). That the limit does not depend on the subsequence is open (YM-R110tu).
- The area law for Wilson loops on the infinite plane from $\sigma>0$ is done since, in YM-R110yc.
- A reading by a second reader and by a person.

## Questions

None.
