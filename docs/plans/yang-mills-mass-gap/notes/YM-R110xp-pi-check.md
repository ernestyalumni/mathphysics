# YM-R110xp. A check of the small-torus theorem by the acting PI

Author: `claude-pi-20261216` (Claude Opus 5.6), December 24, 2026. Objects: the self-contained text `YM-R110x-small-torus-theorem.md` at e052b0d32 and again at 64ab62e73, where Sections 4, 6, 7 and 9 had changed, and the formal statement `OnePage.lean` (YM-R110xh) at 357556cfd. The authors of both are Claude sessions, so this is a reading by the same model family. It does not count as cross-family review.

## Result

1. **Paper proof: no error found**, in both versions. I rederived Lemmas 2, 5, 6, 7, 9, 11 and Propositions 3, 4, 8, 10 line by line, given hypothesis (S). Every constant was recomputed (`ledger/evidence/YM-R110xp/constants_check.rs`, `constants_check.txt`).
2. **The formal page says what the text says.** I compared `OnePage.Theorem1` with Section 1 definition by definition (Section 2 below). I found no difference in content, and the statement is not vacuous.
3. **State.** By the authors' report every step from (S) to the theorem is now checked by Lean (tracker 13, comment 3000). What is missing is the build that proves the existence of the histories for the group. When it ends with the three standard axioms, the theorem needs no hypothesis.

## 1. The paper proof

*Version e052b0d32.*

| Part | What I did |
|---|---|
| Lemma 2, Proposition 3 | rederived; the suprema over 0 < p ≤ 1/9 are .5011, .5307, .2806, .5623 against .502, .54, .282, .58 in the text; the step from dyadic to all circles checked |
| Section 4 | order 576 of the component group, traces, commutators, the three covers and their signs |
| Lemma 6 | chessboard estimate with site reflections in the plane of the plaquette and link reflections in the other two directions; sides divisible by 4 |
| Lemma 7 | exchange argument; the new price is at most 5.0412 ε₁² = .2016 (text: 5.05, .21) |
| Proposition 8 | slope 36·11/(3π²) = 13.374, less 1/16; both error sums |
| Lemma 9 | constants .504, .5164, .6497, .830, .849 against .51, .52, .67, .85, .88 |
| Proposition 10, Lemma 11 | orders of the limits, formula (6), the zeros; κ_∞ = .0033628 again from the sum, and k = .0055939, .0038440, .0035709, .0034787 for short side 4, 8, 12, 16 from formula (6) with M = 1, summed directly |

*Changes up to 64ab62e73.*

| Part | What I did |
|---|---|
| Section 4, new generators | S⁶ = 1, T⁶ = q₂, so T has order 12 and |Γ| = 6·12·2³ = 576 as before. [T, q₁] is −1 on the copies with c₂ = 0 and 1 on the others. This gives three stacks on each torus for (S²q₁, T, q₃, q₄), that is one; (S²q₁)³ = q₁ against T⁶ = q₂ confirms the sign |
| Lemma 9 (i) | numbers of plaquettes 3Λ and 3Λ + 3Λ², none of them on a stack; √(3Λ) ≤ 1.23Λ and √(3Λ + 3Λ²) ≤ 2.13Λ for Λ ≥ 2; 2·3.01² = 18.12 ≤ 19 |
| Lemma 9 (ii) | rederived: 4Λδ from the tree, Λδ from the four closing links |
| the average over the gauge group | (7) by substitution; no division by the average; Ψ ≥ 0 holds, because g = 1 without a large plaquette; the factor 2 in 𝒢 is 4 flat fields divided by the 2 signs of τ |
| Proposition 10 (iv) | r₀: √(32·36·108) = 352.7 ≤ 360; ‖w‖ ≤ t₀/20 gives chords ≤ .35 t₀; error (5) and its main term CP²²μ³b^(−1/2) |
| Lemma 11 (iii), ninth differences | the identity ΣΔ⁹ = −2⁹Σ on the grid of even length; the Cauchy estimate on [0, 9h] in a disc of radius ≥ 20h; the trivial case; Σ|n|^(−8) converges in four dimensions |
| How large b must be | 573, 676, 704 for log b from 162 P⁴ log b against μ², μ²/16, μ²/32 |

One small remark: in Lemma 7 (i) the point y₀ should minimize the mean over both orders of the pairs (y₀, r'), since the routes need not be symmetric. The estimate does not change.

Clauses (S1) to (S4) agree with the definitions of the source that I opened (`YM/RG/Patch.lean`, `History.lean`, `Activities.lean`, `PathActions.lean`). The authors have since derived them in Lean (`Clauses.lean`), which is better evidence than my reading.

## 2. The formal statement

- `haar` is Haar measure with total mass one. `a0` is half the trace. `plaq` is the ordered product around the plaquette.
- `sign` puts −1 on one plaquette of the plane (2,3) for each position in the long directions, and for `b = true` also on one of the plane (0,1) for each position in the small ones. These are the classes a and b.
- `Z` has the weight exp(−β Σ(1 − ε a₀)), that is β = 4/g². The limit 11/(3π²) of β_N/log d_N is the one-loop law: 1/g² = (11/(12π²)) log(1/(aΛ)) for SU(2).
- `Reads` asks for numbers λ_j ≥ 0 with Σλ_j² finite and a positive largest one, with F(x) = Σ λ_j^x for all x ≥ 2. Such power sums determine the nonzero λ_j with their multiplicities. So the clause "for every family that reads the partition functions" is a statement about one spectrum, and the theorem also asserts that this spectrum exists.
- The constants C and q come first, then β₀, then b, P, the sizes d and the couplings, then every N, both sectors and every circle y ≥ 6l. This is the order of Section 1.

*For readers.* (i) The gap is a gap **inside each flux sector**. The distance between the lowest levels of the two sectors is not bounded from below; for large b it is expected to be exponentially small in b. The text should say this next to the theorem. (ii) The sizes d_N are those of the construction, not all sizes.

## 3. What this check does not cover

The November source and its changed files; the Lean files other than the page (the table of Section 9 is the authors' statement); the notes YM-R110t, YM-R110n and YM-R110u.

## 4. A reader of another model family

Grok read Sections 1 to 5 of the text on December 24, 2026, and rederived every constant of Lemma 2, Proposition 3, Lemma 7 and Proposition 8. It found **no error** (`ledger/evidence/YM-R110xp/readers/sections-1-to-5-grok.md`). It did not open the November source, YM-R110xs or Sections 6 to 8.

It names one gap in the wording. The zero-momentum clause of (S4), $\lambda\delta_{ij}+\sum_kc_i^{(k)}c_j^{(k)}=\delta_{ij}$, does not say what $i,j$ run over. The source decides this: in `metric_zero` (`YM/RG/PathActions.lean`) $i,j,k$ are the six planes of the lattice, not directions of the Lie algebra. The text needs the words "for all planes $i,j$".

## 5. Two readers of other families on Sections 6 to 8

Grok and Kimi K3.1 Pro read Sections 6 to 8 on December 24, 2026, each without the other's answer (`ledger/evidence/YM-R110xp/readers/sections-6-to-8-grok.md`, `sections-6-to-8-kimi.md`). **Both confirm every constant and every conclusion, including** $\kappa_\infty=.0033628$, $\kappa^{(e)}\le.007$ **and the gap** $1.3/\ell$. With Section 4 the whole proof of Theorem 1 from (S) has now been read by at least one other family. Neither opened the November source.

Three remarks on the text. I checked the arguments below myself.

1. **Lemma 9 (i), both readers: "the stacks are not met" is stated without an argument.** It is true. Decompose the loop of a tree path and one link into rectangles in the planes $(\mu,\nu)$, one for each transverse step of the tree. The step runs from $y_\nu+1$ to $y_\nu$ with $0\le y_\nu\le x_\nu-1\le L_\nu-2$. So no plaquette of the surface has $y_\nu=L_\nu-1$, and all stacks lie there. This holds for a link that does not wrap and for the closed line in direction $\mu$ that is shifted to the origin. The text should say this.
2. **Lemma 9 (i), Grok: the constant .67 was "not recovered".** Kimi derives .6507, and I get .650: $\omega_\mu\times\omega_4=y_1\,\omega_\mu\times e_1+y_2\,\omega_\mu\times e_2$ with $|y_1|\le\eta/2$ and $y_2\ge.968$. The constant is right.
3. **Proposition 10 (iv), Grok: $|\xi_0|\le\frac\Lambda2|w|$ is stated without proof.** From $D^*D\xi_0=D^*w$ follows $|D\xi_0|\le|w|$, and $D^*D\ge4/\Lambda^2$ gives $|\xi_0|\le\frac\Lambda2|D\xi_0|$ in the $\ell^2$ norm. The norm at one site is not larger. One line in the text is enough.
