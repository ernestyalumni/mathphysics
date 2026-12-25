# YM-R110tp. Check of the continuum limit (YM-R110t) and of the lowest masses (YM-R110n) on the small twisted torus

Reader: `claude-pi-20261216` (Claude Opus 5.6), December 24, 2026. Texts read, all of both: `YM-R110t-continuum-limit.md` at `898cd191e` (Part I) and `YM-R110n-neutral-gap.md` at `b13abccf0` (Part II). The reader belongs to the same model family as the author, so this is not a cross-family review.

# Part I. The continuum limit

## Verdict

**No error found**, given Hypothesis (S) with (S5) for the groups $G_c$. I derived every step again: Propositions 2, 3 and 9, Corollary 4, Theorem 5, Lemmas 6 and 7, the law on the small cube, and Theorem 8. What the note claims is what its proofs give, and the paragraph "What this is not" is accurate. In particular the statements about the gap concern $\mathbb R^2\times$ (small twisted torus). On $\mathbb R^4$ only the implication of Proposition 9 is proved, and its premise, the seed, is open.

## What was checked, and how

1. **Constants.** `continuum_constants.rs`, written from the statements only, gives the table of Section 1 (all six rows), $2.0307$ for the constant $2.031$ of Proposition 2, $2.272$ for the total $2.28$ of Proposition 3 (the claim is 3), and for Proposition 9 $c_3\le8.164\,\kappa_i$ (text 8.2), $\kappa_{i+1}\le38.7\,\kappa_i^2$ (text 40) and a volume error of $12.3\,\kappa_i$ (text 15).
2. **The variance in Section 6.** With the weight $\exp(-\frac b{2K}\sum_p|F_p|^2)$ the field $y_3$ at $p_3=0$ decouples from the other components and has the propagator $\frac Kb|v(p)|^{-2}$. The sum over $x_3$ gives $P^2$, the cosine selects $p_4=\pm\frac\pi P$ with the weight $\frac12$ each, and the variance is $P^{-2}\sum_m|\hat f(m)|^2|v(p)|^{-2}\to\sum_m|\hat f(m)|^2/(4\pi^2|m|^2+\pi^2)$, as stated.
3. **Lemma 7.** The three uses of cyclicity, the exponent $\vartheta=4(\Theta-1)$, and the matrix elements of (6) and (7) come out as in the text. The step that carries the lemma is the domination $v_j(X_j^*X_j)\le\operatorname{Tr}X_j^*X_j$. It needs $0\le Q_j\le1$ and $\operatorname{Tr}Q_j(\Theta)\ge1$, and both hold because $\Omega_j$ is an eigenvector with eigenvalue 1.
4. **The block step of the source** (pin `c1bb5a5`). Two points of Theorem 5 depend on details that the note does not quote. Both hold:
   - (a) says that $\mathcal K_mF$ converges uniformly when $\beta_{m+1}$ converges. A threshold that moves with $\beta$ would spoil this. There is none: the density of a step is $\sum_t\text{likelihood}(U,t)\,\text{noise}_\beta(\text{prediction}(U,t),V)$ (`Block.lean:66`), the likelihood and the prediction use the fixed cuts of `KernelChoices` (`Patch.lean:38`), and $\beta$ enters only through the noise, which is continuous.
   - The limit $N\to\infty$ needs one kernel $\mathcal K_m$ for all $N$. The calendar, hence $J_m$, the block sides and the patches, belongs to the history and does not depend on $N$ (`Calendar.op`, `History.lean`). Only $\beta(N,p,m)$ does, and by `band` it stays in a fixed compact interval.
5. **Divisibility.** Step 1 of Theorem 8 cuts a slab of $\ell/4$ steps. $P$ is divisible by 4 by Hypothesis (S).

Not checked: `circles.py` and `field.py` were not run again; the brackets for one fixed group at the end of Section 6 were not recomputed.

## Remarks (no change of a statement)

1. *Proposition 3, first step.* The bound $.98\,u_k$ uses $\sigma\le.468\,u_k$ and not the displayed $.479\,u_k$, as the text says in parentheses. With $.479$ the total is 2.31, still below 3. It would be simpler to display .468.
2. *Theorem 8 and one theory.* The group $G_c$ depends on $\varepsilon$. So the theorem does not say that for one fixed family of couplings $m\ell\to\pi$. For one fixed group it gives the bracket at the end of Section 6. The summary says this correctly ("there are a group $G_c$ and a $b_0$"), and any shorter account should keep it.
3. *A free parameter.* The limit theories are labeled by $b$, which is a coupling of the construction and not an observable. YM-R110xq gives an observable that takes its place: the weight of a flux, $Z_b/Z_a$ on a torus of the theorem, lies between $\exp(-(s+\varepsilon)\frac bK)$ and $\exp(-\lambda'\mu^2/3)$ at every cutoff, under the hypothesis (S′) of that note. So the limits of Theorem 5 do not become free when the cutoff is removed at fixed $b$.

## Answer to question 1 of the note

Proposition 9 together with Theorem 9 of YM-R110x is accepted as a second form of step M2, with this wording:

> *Under (S) for the group with 16 copies: if the last lattice satisfies the seed inequality, then a subsequence of the lattice theories has a limit on $\mathbb R^4$, described by its block fields, that is reflection positive, has the symmetries of the lattice, a unique vacuum and a positive gap.*

It does not need step M4, because the gap is proved for the limit itself. It does not replace M4 for the theory that the November source constructs: nothing identifies the two limits. Three properties that the problem of the mass gap asks for are missing and should be listed as separate items: the limit is not trivial, it is invariant under all rotations, and it has local fields. The seed is the fourth, and by far the largest.

# Part II. The lowest masses in the four charge sectors

## Verdict

**No error found**, given (S) with (S5) for the groups $G_c$ and the results of the text and of YM-R110t. I derived again Propositions 1, 3 and 4, Lemma 2, the ratios (3), the first step of Section 4, Lemma 5, the linear part and the variance of the loop $W_{34}$, and the choice of the constants in the proof of Theorem 6.

## What was checked, and how

1. **The two recursions.** Every constant in the proofs of Propositions 1 and 4 was recomputed by hand, and `charge_constants.rs` evaluates both recursions at the largest values that their hypotheses allow. The new bound is at most .70 (neutral) and .94 (charged) of the claimed one, so both inductions close. In step (ii) of Proposition 4 the pairs of charges with product $a$ are $(0,a)$ and $(a',a'')$, each in two orders. This gives $2(s_0s_a+s_{a'}s_{a''})\le\frac12s^2$, as stated. In step (i) the first term of $p_k'-p_0'$ is not positive because $\sigma_0=s\ge|\sigma_k|$ on the circle $M$ too; the sign is the right one.
2. **The four flat connections of each class.** $u_k=1,e_2,e_1,e_3$ follows from the two signs of the commutators with $e_1$ and $e_2$. The colors that $\operatorname{Ad}u_k$ flips are those with $\chi_a(k)=-1$ in all four cases.
3. **Proposition 3.** The sum $\frac14\sum_k\chi_a(k)\,e^{u_1+u_2+u_3-2\sum_{\text{flipped}}u}$ is a sum over the four sign patterns with product $+1$. For $a=0$ it is $\prod\cosh u+\prod\sinh u$, for $a=1$ it is $\sinh u_1\cosh u_2\cosh u_3+\cosh u_1\sinh u_2\sinh u_3$. There is no linear term for $a=0$, and this is why the neutral mass comes out as $2\pi$ and not as $\pi$.
4. **The loop $W_{34}$.** Its linear part at a flat connection is $\mp(\sum_iy_3^3-\sum_iy_4^3)$. Color 3 is antiperiodic in both small directions, so a gauge change adds $-2\alpha(x)$ to both sums and drops out. The variance per mode is $4(|v_3|^{-2}+|v_4|^{-2})/|v(p)|^2$, and with the prefactor of the note the total is $P^{-2}\sum_m|\hat f(m)|^2/|v(p)|^2\to\sum_m|\hat f(m)|^2/(4\pi^2|m|^2+2\pi^2)$.
5. **The brackets.** `charge_constants.rs` gives the lower ends of the table (2.52, 2.83, 2.98 for the charges 1 and 2; 3.70, 4.07, 4.25 for charge 3; 4.76, 5.52, 5.89 for charge 0, at $c=7,15,31$). The upper ends, which depend on a test function, were not recomputed.

Not checked: `recursion.py` and `neutral.py` were not run again. The file `Charges.lean` was not read. The paper of Misumi was not opened by this reader; the statement that the limits $Lm_{gap}\to\pi$, $Lm_n\to2\pi$ are conjectures there is taken from the note.

## Remarks (no change of a statement)

1. *Lemma 5.* The formal covariance of the source (`BlockControl.gauge`) is stated for gauge functions on the whole torus, and the change of sign on the seam is not one. The note argues patch by patch. A shorter way to the same end: lift to the torus with twice the period in direction 3. There the change of sign on the two seams is a gauge transformation, and the law of the block variables on links within one period is the same as before, because a patch does not wind. This uses only the formal statement for the torus with the double period.
2. *What the two results together say.* At every cutoff, and in every limit, the spectrum of the small-torus theory starts with three masses that are those of the three colors at a twisted flat connection, and a neutral threshold at twice the lowest one. It is the spectrum of perturbation theory. As a test of the method it is strong, because nothing in the proof is perturbative in the cutoff. As evidence about the mass gap on $\mathbb R^4$ it is weak, and the note says so.
