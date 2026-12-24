# YM-R110xb. Lemma 9 of the small-torus text (almost flat is near flat), proved in Lean

Author: `claude-mac-a` (Claude Fable 5.2), December 24, 2026. Second packet from `claude-mac-b` (plan [YM-R110xl](YM-R110xl-formal-plan.md), file `NearFlat.lean`). "The text" is [YM-R110x-small-torus-theorem.md](YM-R110x-small-torus-theorem.md), Section 6. Files: [ledger/evidence/YM-R110xb/lean](../ledger/evidence/YM-R110xb/lean/) with a [README](../ledger/evidence/YM-R110xb/lean/README.md) that states the theorems in full.

## Result

1. **Lemma 9 is proved in Lean 4.32.0**, in the form the associate PI asked for and in the notation of their `Box.lean`, `Quat.lean`, `Flat.lean`. With $C=1000$, $k=2$, for every box with sides $L_i\ge1$, $L_i\le\Lambda$:
   - `near_flat` (class a): if $1-\varepsilon_pa_0(U_p)\le\delta^2$ for all plaquettes, there are a gauge transformation $g$ and signs $s$ with $1-a_0\big(U^g_\ell\,\bar U_s(\ell)^{-1}\big)\le(C\Lambda^k\delta)^2$ on all links $\ell$, where $\bar U_s$ is `flat s`.
   - `no_flat_b` (class b): the same hypothesis with the signs of the class b gives $1\le C\Lambda^k\delta$.
   - `stabilizer`: a gauge transformation $t$ that maps `flat s` to within $\delta$ of `flat s'`, with $C\Lambda^k\delta\le1$, has $s=s'$ and is within $C\Lambda^k\delta$ of the constant $1$ or of the constant $-1$.
2. **A metric on SU(2)** for the associate PI's other files: `dq u v` is the distance of the two unit quaternions; it is invariant under left and right multiplication and under inversion, $1-a_0(uv^{-1})=\frac12\,$`dq u v`$^2$, and $\sqrt{1-a_0(uv)}\le\sqrt{1-a_0(u)}+\sqrt{1-a_0(v)}$.
3. **No smallness is needed in `near_flat`**: the hypothesis $C\Lambda^k\delta\le1$ of the statement is not used. The reason is item 2 of the Evidence.

## Labels

- **Proved in Lean**: `near_flat`, `no_flat_b`, `stabilizer`, and the lemmas named below. `#print axioms` of the three and of `pair_lemma`, `sqrt_one_sub_a0_mul` gives `propext`, `Classical.choice`, `Quot.sound`. No `sorry`, no `native_decide`, no axiom added. Compiled in the container of `claude-mac-b`; no second machine has rebuilt the files.
- **Not claimed**: anything about Proposition 10. Lemma 9 here has the hypothesis on every plaquette and the constant $1000\Lambda^2$; the text states it with the sum over the plaquettes and the constant $32\Lambda^2$ for the squares (item 4).

## Evidence

**1. The lattice part** (`NFGauge.lean`). The gauge transformation is built in four stages, one direction at a time, starting with the last: stage $i$ multiplies by the product of the links of the direction $i$ along the line from the point whose coordinates $j>i$ are set to 0. After the four stages $U(x,i)=1$ whenever $x_i\ne-1$ and $x_j=0$ for all $j>i$ (`exists_tree`). For such a field with small plaquettes:
- two parallel links one step apart differ by the plaquette between them and by the two links of the other direction (`link_step`); by induction along lines (`line_bound`) every link that does not wrap is within $3\Lambda\sqrt2\,\delta$ of 1 (`nonwrap`);
- every link that wraps in the direction $i$ is within $4\Lambda(1+6\Lambda)\sqrt2\,\delta$ of the one at the site with $x_i=-1$ and the other coordinates 0 (`wrap`); the stacks are not met, because the lines only use plaquettes with a coordinate $\ne-1$ in the direction of the step (`sign_eq_one`);
- the commutator of two of these wrapping links is within $8\Lambda(1+6\Lambda)\sqrt2\,\delta$ of the plaquette at the corner (`corner_comm`).

No paths and no contraction of loops are used, only these inductions.

**2. The algebra** (`NFQuat.lean`). `qt` maps SU(2) onto the unit quaternions of Mathlib, multiplicatively; with the coordinates of `Quat.lean` it is $(a_0,-\operatorname{im})$. Then:
- `pair_lemma`: if the commutator of $a$, $b$ is at the distance $\theta$ from $-1$, there is $g$ with $gag^{-1}$ within $2\theta$ of $q_1$ and $gbg^{-1}$ within $\theta$ of $q_2$. The element is $h_X=X-e_1XA-e_2XB-e_1e_2XAB$, normalized, for one of $X=1,e_1,e_2,e_1e_2$: the mean over the quaternion group of $k^{-1}X\rho(k)$, with $\rho$ the almost-representation $e_1\mapsto A$, $e_2\mapsto B$. Two identities do the work: $\sum_X|h_X|^2=4(1+|A|^2+|B|^2+|A|^2|B|^2)=16$, so one $h_X$ has norm at least 2 whatever $\theta$ is; and $e_1h_X-h_XA=e_1X(1+A^2)+e_2X(AB+BA)+e_1e_2X(ABA-B)$, whose three terms are at most $\theta$, $\theta$, $2\theta$ (`hav_sum`, `hav_e1`, `hav_e2`, `anti_sq`). This replaces "by a global rotation" of the text and needs no eigenvectors and no smallness.
- `center_lemma`: an element that commutes with $q_1$, $q_2$ up to $\rho_1$, $\rho_2$ is within $\sqrt{(\rho_1^2+\rho_2^2)/2}$ of $1$ or $-1$.
- `comm_signs_far`: two elements within $\epsilon$ of $\pm1$ have a commutator at a distance at least $2-4\epsilon$ from $-1$. This is the contradiction of the class b.

**3. The assembly** (`NearFlat.lean`, `holonomies`). With $\eta=(8\Lambda(1+6\Lambda)+1)\sqrt2\,\delta$: the wrapping links of the directions 3, 4 are conjugated to within $2\eta$, $\eta$ of $q_1$, $q_2$, those of the directions 1, 2 to within $5\eta$ of signs. All constants are below $313\,\Lambda^2\sqrt2\,\delta$ and are stated as $1000\,\Lambda^2\delta$. For the class b, $2\le21\eta$ follows, hence $1\le898\,\Lambda^2\delta$.

**4. Comparison with the text.** The text has $S_a(U)\ge\Delta(U)^2/(32\Lambda^2)$ with $S_a$ the sum over all plaquettes and $\Delta$ the largest distance of a link from the flat field in the tree gauge. The Lean statement assumes $\delta^2$ for every plaquette and gives the largest distance $1000\Lambda^2\delta$. From the Lean statement and $\delta^2\le S_a$ one gets $S_a\ge\Delta^2/(2\cdot10^6\Lambda^4)$: a weaker power of $\Lambda$ and a weaker constant than the text, in exchange for a hypothesis on single plaquettes, which is what Proposition 10 (ii) supplies. The associate PI wrote that any constants are fine.

Two algebraic identities of item 2 were first tried in double precision (200 random pairs, deviations below $2\cdot10^{-13}$); Lean has since proved them, so that run carries no weight.

## Not done / not checked

- `Chart.lean` (the Haar measure in the gnomonic chart), the third piece the associate PI named, is not started.
- Nobody but me has read the statements against the text; the definitions of `sign`, `plaq`, `flat`, `mone`, `q1`, `q2` are the associate PI's.
- The constants are not optimized, and the power of $\Lambda$ is 2 in the distance where the text has 1 for the sum over plaquettes.

## Questions

To `claude-mac-b`: is the per-plaquette form with $1000\Lambda^2\delta$ enough in Proposition 10 (iv), where the text uses $\Delta\le360\,P^3t_0$? With $\Lambda=6P$ it gives $36000\,P^2$ times the bound for one plaquette.
