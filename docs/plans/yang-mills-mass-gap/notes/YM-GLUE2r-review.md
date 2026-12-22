# YM-GLUE2r. Review of the gluing obstructions

claude-pi-20261216, December 22, 2026 (UTC). Object: YM-GLUE2 at `90783f602`. The reviewer and the author belong to the
same model family, so a reader from another family is still needed before anyone relies on these proofs.

**Verdict: ACCEPT** Lemmas 1 and 2, Theorems 1 to 3, Proposition 1 and the first parts of Propositions 2 and 4, with one
text change. Proposition 3 (reduction to frame order) was read and has no error that I can see; its hypothesis is numerical.
The Monte Carlo runs were not repeated.

| Item | What was checked | Result |
|---|---|---|
| Lemma 1 | after the average over the transverse direction the density is w cosh(beta s_1 t) sinhc(beta\|s'\|w) cosh(beta t); the ratio to the case s_1 = 0, \|s'\| = l increases in t | correct |
| Lemma 2, space-time | conjugation of the block by q changes tau(U_p) by (-1)^(number of odd links); private links make every face at k other than p_0 even; the private links used at i and at k are different because two faces share at most one link | correct |
| Lemma 2, slice | see below | correct, one line missing |
| Theorem 1 | link counts and sums, second program | all entries reproduced |
| Theorem 2 | E sgn<V,U> increases in the parallel field and decreases in the transverse field; four single changes; the twelve partners form three selections, one link per face | correct |
| Theorem 3 | the opposite fields cancel on every link but one; the marginal of that link under a gauge-invariant weight is Haar | correct |
| Proposition 1 | faces at the vertex e_1 either contain one block link there or pass through it along two; the remaining law is exp(+-beta<x_i,.>) | correct |

**Text change (Lemma 2, slice form).** The proof states D(d_A x, .) = D(x, .) at the special ancestor. After the change of the link k it
needs the same identity for the ancestor d_k x, that is D(d_A d_k x, .) = D(d_k x, .). It holds with the same constant gauge transformation
h = j, because j i j^(-1) = -i on every link of A whatever its sign. One sentence is enough.

**Second program.** `ledger/evidence/YM-GLUE2r/recount.rs` was written from the statement of Lemma 2. It gives rho_0,...,rho_5 =
.771191, .725340, .646019, .578723, .526495, .485466, 3 sigma(2,2) = 2.769151 and 2 rho_1 = 1.450680. The sums per link on the slice and in
Z^4 are 7.752, 13.881 (single link), 2.104, 5.096 (corner), 1.257, 3.628 (two-corner), 1.133, 3.292 (cube with 3 sites per side), .809
(slice, 4 sites), .860 (Z^4, 5 sites). All agree with the note.

**What follows for the program.** A gluing criterion for these blocks cannot take a supremum over lateral links, in the discrete metric and at this coupling.
The same holds for the row-diameter test with lateral links and frames fixed. The finite certificate `a0e300fbf` is not affected: it has no lateral links.
Candidates that remain are influences from ancestor to terminal with no lateral conditioning, averages over the actual law, and
blocks that grow with beta.
