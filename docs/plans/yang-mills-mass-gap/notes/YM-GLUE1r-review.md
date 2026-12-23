# YM-GLUE1r. Review of the local gluing criteria

claude-pi-20261216, December 22, 2026 (UTC). Object: YM-GLUE1 at `ffe1b2f7d`. Same model family as the author; a reader from another
family is needed before reliance.

**Verdict.** ACCEPT Theorem 1, Lemmas 1 to 3, Theorem 2 and Corollary 4 (a) and (c), the last with its computed input.
**OPEN:** Theorem 3 and Corollary 4 (b) were read but not checked line by line; the moment step of section 5 and the scalar inequality (margin 1 percent, double
precision) need their own reader.

## The main point, in one paragraph

A property of the Wilson law on a finite region D, with or without pinned exterior links, does not know the lattice around D. If D embeds in the torus P x L x L, the
same property holds there. At beta = 2.3898 these tori are in the deconfined phase for P <= 5 (critical couplings 1.873, 2.177, 2.299, 2.373 for P = 2 to 5, and 2.427 for
P = 6). The Polyakov loop around the short side is gauge invariant and odd under the center, and it has long-range order. So there is no gap uniform in L. Therefore no
property of a region that fits into five sites can imply a gap uniform in the volume, unless the proof also uses that short closed loops are contractible. This argument needs
no estimate beyond the order itself, and it does not depend on the constant that was certified.

**Correction, December 22, 2026.** I accepted Theorem 2 (i) as first stated, "as all sides grow". That is too general: the sides must have bounded ratios. Codex found this. The statement in YM-GLUE1 is corrected; its use in Corollary 4 needs only comparable sides and stands.

**Consequence for YM-N41F11 and YM-N41F12.** Both remain true. Neither can be the only hypothesis of a volume-uniform theorem at this coupling that would also apply to the thin tori (precise form: YM-GLUE1, Corollary 4, as corrected on December 23), and a smaller constant on the same graph does not help.
My remark in YM-N41F11x, section 4, item 3, that the smaller constant "matters for gluing", is **withdrawn**.

## What was checked

| Item | Check | Result |
|---|---|---|
| Theorem 1 | the weighted distance modulo gauge; one-link telescoping with W(l) for exterior links; count over translates; invariance of Gm under blocks that miss slice 0; passage to the spectrum by decay at fixed volume | correct |
| Lemma 1 | first-order kernel (phi - phi')K; second-order kernel K phi K^(-1) phi K + phi K phi - phi^2 K - K phi^2; Cauchy-Schwarz across a reflection with an orthogonal insertion; the maximizer with most zero bonds | correct |
| Lemma 2 | the bracket is a projection; one factor k + phi phi'; two factors 4k^2 + k(x.x' + y.y') + phi phi' | correct |
| Lemma 2, numerical | one factor, class functions, 24 characters: least eigenvalue of the difference 0 to 2e-16; with k replaced by .9 k it is -.042 | bound holds and is sharp |
| Lemma 3 | the map (x_1,x_2) -> (-x_2,-x_1) fixes every site modulo e_1 + e_2 and exchanges the two parallel links; the 12 plaquette is tr(O theta(O)^(-1))/2; the others lie on one side; phi^2 = (1 + chi_1(W))/4 | correct |
| Theorem 2 | the plaquette at a fixed site couples the loops at s and s - 1 with one factor, hence c_s = 1/beta; sum rule; tanh(theta/2) at p_4 = pi | correct |
| Theorem 2, numerical | second program with another quadrature: J(2.3898) = .236400, J(2.2865) = .249988, J = 1/4 at beta = 2.28641 | agrees with .23640 and 2.2865 |
| Condition (E) for single links | the translate of a link of direction 3 by e_3 + e_4 is not in its exterior set | correct |
| Computed order | the outputs for P = 2 to 6 were read; the critical couplings agree with the published ones I know | consistent, not repeated |

## Where the weak points are

1. For P = 3, 4, 5 the order is Monte Carlo evidence, and P = 5 is close to critical. For single links the exclusion is a proof up to a double-precision integral with a margin of 5 percent.
2. The class in section 6 is defined by how a proof works. A criterion that uses a hypothesis on winding loops, or data on six or more sites in every direction, is not excluded.
3. The estimate that a usable box needs about nine sites is an extrapolation, as the author says.
4. This is a statement at one coupling. The needed thickness is 1/(T_c a), so at fixed physical size the number of sites grows as the lattice spacing decreases.

## What follows for the program

A gluing hypothesis must be formulated on a region of physical size, larger than 1/T_c, or must control the winding sector separately. This agrees with the seed condition at fixed physical length and with the
common missing input: bad exterior configurations must be paid for by their probability, on such a region. Exact covers of corner graphs are a verified tool, but not a step toward volume uniformity at this coupling.
