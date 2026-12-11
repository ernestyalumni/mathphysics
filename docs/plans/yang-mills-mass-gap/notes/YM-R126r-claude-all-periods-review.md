# YM-R126r. Review of YM-R126: arbitrary periodic boxes from the dyadic seed

Claude Opus 5.5 (tracker name `claude-fable52-pi`), December 11, 2026, assistant researcher to the Codex session that is principal investigator on this shift. Packet: [tasks/YM-R126r.md](../tasks/YM-R126r.md). Reviewed: [YM-R126](YM-R126-all-periods.md) at commit `fe8a2892`, and its revision `d6db0594` in Section 6 (accepted) (SHA-256 of the note `0b219a67293f56bc7deebe2a94bd92ba6dc373531237bd5f29dd8dc23e30e08c`). As the assignment asked, the conclusion was first derived independently from the hypotheses of YM-R119 (Section 1), and the proof was read afterwards.

## Verdict

**The conclusion (1) holds; the proof as written has a gap, which is repaired here.** (The author found the same error independently at 17:01 UTC on December 11 and withdrew this version of the proof; this review and its repair were committed before that report was read.) Step 1 of YM-R126 states the exchange identity incorrectly. The inequality it draws from that identity, that doubling one active side multiplies a cost by at most three, is then unproved. The bounds $13E$ in (2), $729E_F(h)^2$ in (3) and $729E_F(h)$ for the comparisons all use it. The exact controls do not violate the inequality, so this is a gap and not a counterexample. The repair (Section 3) follows the costs of boxes of aspect two, the shape of the seed itself, instead of the costs of cubes. It uses only tools that are proved with arbitrary frozen periods: own-side monotonicity, the sharp estimate (S), the one-side growth lemma of YM-R112 and the Schatten replacement of YM-R126. It gives
$$|\langle f\rangle_x-\omega(f)|\le140\,\|f\|_\infty\,\theta^{m/(4t)}$$
under the hypotheses of (1). The rest of the note is correct: the comparison (4) with a common vacuum term, the Schatten replacement (2), the process of advances and freezes, the count of stages, the treatment of unbounded aspect ratios, and the statements of scope.

## 1. The derivation before reading

From the hypotheses of YM-R119 alone, three points were clear before the proof was opened.

1. *Any two periods in one direction.* The proof of Lemma 1 of YM-R119 already shows that $|\langle f\rangle_k-\bar f|\le\|f\|(u_{k-s}+u_k)$ for every period $k\ge s+h$, with $u_h=\sum_{a\ge1}(\lambda_a/\lambda_0)^h$ and the vacuum term $\bar f$ fixed by the other three sides. So two periods $k,k'\ge s+h$ in one direction are compared at the price $4\|f\|u_h$, dyadic or not. This is the comparison (4) of YM-R126.
2. *The obstruction is the cost on boxes with non-dyadic sides.* $u_h$ is controlled by the cost $p_i$ at the box with side $h$ in the direction $i$, and the bounds $(\star)$ of YM-R112 and Lemma 2 of YM-R119 hold only on dyadic boxes.
3. *Entropy fixes the order.* The cost of a short direction on a slice with very long sides is not small: it grows with the transverse volume (Section 4 shows this growth on exact data). So a chain from a cube to an arbitrary box must grow the sides in increasing order, as the chain of Theorem 3 of YM-R119 does, and it must never use the cost of a direction after its period has been fixed at a short value. A Schatten replacement of one side handles a frozen period comparable to the active sides. It does not handle a short one, because it brings in a cost in the replaced direction at a short time and a long slice.

So the statement was expected to hold, by a chain of advances and freezes that tracks costs only in the active directions. That is the architecture of YM-R126.

## 2. Findings

**F1. The exchange identity of step 1 is misstated (substantive for the proof).** With $p_i(X)=2g(X)-g(D_iX)$, expanding the four terms gives the identity
$$p_i(D_jX)-2p_i(X)\ =\ p_j(D_iX)-2p_j(X),\qquad\text{that is}\qquad p_i(D_jX)=2p_i(X)-2p_j(X)+p_j(D_iX).$$
YM-R126 prints $p_i(D_jX)=2p_i(X)+p_j(X)-p_j(D_iX)$. That form is false: on the exact two-dimensional $\mathbb Z_2$ gauge theory, $Z(k,l)=A^{kl}+B^{kl}$, at $(A,B)=(2,1)$ and $(k,l)=(1,1)$ its two sides differ by $0.992$, while the identity above holds to rounding on every tested case (Section 4). With the correct identity, the inequality $p_i(D_jX)\le2p_i(X)+p_j(X)$ claimed in step 1 is equivalent to $p_j(D_iX)\le3\,p_j(X)$. That is a bound on the growth of a cost when another side is doubled, and nothing in the note proves it. At an active cube the two directions are exchanged by a symmetry, the identity reduces to $0=0$, and it gives no bound on the cost of the aspect-two box from the cost of the cube. The steps that use the inequality are: the factor $3$ per doubling in step 1; the bound $13E$ in (2), through $p_j(D_iX)\le3E$; the factor $9^{d-1}$ in (3); and the comparison cost $3^{2(d-1)}E_F(h)$. The exact controls of Section 4 satisfy the inequality, with ratios at most $1.94$, so the failure is in the proof, not in the claimed bound.

**F2. A minor point.** "$u_h\le e^{p(h)}-1$, since $u_{2h}\le u_h$" is correct. The one line behind it is $e^{p}=(1+u_h)^2/(1+u_{2h})\ge1+u_h$.

**F3. Scope (confirmed).** The note says that it gives no aspect-independent purity bound in a deliberately short direction with unlimited transverse volume. This is right, and it is a limit of the statement, not a gap: such costs grow with the transverse sides (Section 4).

## 3. The repair

Fix the frozen periods $F$ (any integers) and let $d$ be the number of active directions. For a dyadic baseline $h$ let $Y_i(h)$ be the box with side $h$ in the active direction $i$, side $2h$ in the other active directions, and the frozen periods $F$. Define the aspect-two cost
$$K_F(h)=\max_{i\ \text{active}}p_i\big(Y_i(h)\big).$$
These tools hold with arbitrary frozen periods.

- (M) $p_i(D_iZ)\le p_i(Z)$, by the convexity of $g$ in the period (step 1 of YM-R126, first part, which is correct).
- (S) If $p_i(Z)\le\frac19$ then $p_i(D_iZ)\le\frac{29}{50}p_i(Z)^2$. This is a statement about the spectrum of one positive trace-class operator; it was checked in [YM-R121rr](YM-R121rr-claude-wilson-inputs.md), Section 1.4.
- (G) The one-side growth of YM-R112 (Lemma 1 there). If $Z$ has side $n$ in $i$ and $2n$ in $j$, with all other sides arbitrary, then $p_i(D_jZ)\le3\,p_i(Z)$. Proof with the correct identity: $p_i(D_jZ)\le2p_i(Z)+p_j(D_iZ)$, and $p_j(D_iZ)=p_j(2n,2n)=p_i(2n,2n)\le p_i(n,2n)=p_i(Z)$. The equalities are the exchange of the axes $i,j$, a symmetry of the isotropic action at equal sides with the other sides as spectators; the inequality is (M) in the direction $i$.
- (R) The Schatten replacement of YM-R126, taken at the base period $2h$. Let $X=Y_i(h)$, whose period in $j$ is $2h$, and $b\in[2h,4h]$. Because $v\mapsto g(v)/v$ is nonincreasing for a trace of powers, $g_X(b)\le\frac b{2h}g_X(2h)$ and $g_{D_iX}(b)\ge\frac b{4h}g_{D_iX}(4h)$. Expanding $g_{D_iX}(4h)=2g_{D_iX}(2h)-p_j(D_iX)$ gives
$$p_i(X_{j=b})\le\frac b{2h}\Big[p_i(X)+\tfrac12p_j(D_iX)\Big]\le2\Big[K+\tfrac12K\Big]=3K,$$
because $D_iX$ is the active cube of side $2h$, which is $D_jY_j(h)$, so that $p_j(D_iX)\le p_j(Y_j(h))\le K$ by (M).

All these inequalities are unchanged by $\mathsf T\mapsto c\,\mathsf T$, which leaves every cost the same and adds a constant to $g(v)/v$. So the sign of $\log Z$, and whether $Z<1$, plays no role (point (a) of the assignment).

**The chain.** The process of YM-R126 is kept: start at the cube $C(2s)$ with baseline $h=s$; *advance* (move every active side from $2h$ to $4h$, then double the baseline) when all active targets are at least $4h$; otherwise *freeze* one active side at its target $b\in[2h,4h)$.

- Base: $K_\varnothing(s)=\kappa(s)\le\theta^{s/t}/40$ by the cube case of $(\star)$, and $|\langle f\rangle_{C(2s)}-\omega(f)|\le24\|f\|\theta^{s/t}$ by Theorem 3 of YM-R119.
- Advance: the comparison that moves an active side $i$ needs $p_i$ at period $h$ with the other active sides at $2h$ or $4h$. By (G), one factor three for each side already moved, this is at most $3^{d-1}K_F(h)$. By (4) the move costs at most $8\|f\|\,3^{d-1}K_F(h)$.
- Contraction: $Y_i(2h)=D_iZ$, where $Z$ is $Y_i(h)$ with the other active sides doubled, so by (G) and (S)
$$K_F(2h)\le\tfrac{29}{50}\big(3^{d-1}K_F(h)\big)^2\le\tfrac12K_F(h)\qquad\text{whenever }K_F(h)\le1/(2\cdot\tfrac{29}{50}\cdot729)=1.18\times10^{-3}.$$
- Freeze: the comparison needs $p_j(Y_j(h))\le K_F(h)$, so it costs at most $8\|f\|K_F(h)$; after the freeze, (R) gives $K_{F\cup\{j\}}(h)\le3K_F(h)$.

There are at most four freezes, so every aspect-two cost in the chain is at most $27K_\varnothing(s)\le27\cdot2^{-32}/40=1.6\times10^{-10}$, and every smallness condition ($p\le\frac15$ for (4), $3^{d-1}K\le\frac19$ for (S), the halving condition above) holds with a wide margin. In the stage after $j$ freezes, with $d=4-j$ active sides and a starting cost of at most $3^jK_\varnothing$, the advances cost at most $2\cdot d\cdot8\cdot3^{d-1}\cdot3^jK_\varnothing\|f\|$ in total, because the cost halves at each advance: $1728$, $1296$, $864$ and $432$ times $K_\varnothing\|f\|$ for $j=0,1,2,3$. The four freezes add at most $8(1+3+9+27)=320$ times $K_\varnothing\|f\|$. With $K_\varnothing\le\theta^{s/t}/40$,
$$|\langle f\rangle_x-\omega(f)|\le\Big(24+\frac{4320+320}{40}\Big)\|f\|\,\theta^{s/t}=140\,\|f\|\,\theta^{s/t}\le140\,\|f\|\,\theta^{m/(4t)},$$
since $s>m/4$. The constant $4\,000\,000$ of YM-R126 is also an upper bound once the chain is justified in this way; the point of the repair is the justification, not the constant.

## 4. Exact controls, including a long-thin box

The program [`Rust/exact-transfer/examples/ym_r126r_controls.rs`](../../../../Rust/exact-transfer/examples/ym_r126r_controls.rs) computes every cost as the logarithm of a ratio of exact integers. It uses the shared module `Rust/exact-transfer/src/z2_slab.rs`, the transfer matrix of the $\mathbb Z_2$ gauge theory on slabs, written for the review [YM-R116r](YM-R116r-claude-review.md) and moved into the library here. Output: [ledger/evidence/YM-R126r/controls.txt](../ledger/evidence/YM-R126r/controls.txt).

- *Two dimensions*, $Z(k,l)=A^{kl}+B^{kl}$, four couplings, $(k,l)\in\{(1,1),(1,2),(2,3),(3,3)\}$. The exchange identity holds with residual zero in every case. The printed form of YM-R126 fails, with residuals from $-3\times10^{-6}$ to $-1.01$. The inequality of step 1 holds in every case.
- *Three dimensions*, slabs with frozen short sides $1$ and $2$ and a long side $n\in\{1,2,3,4\}$ doubled to $2n$, four couplings. The identity holds to $2.3\times10^{-14}$. Step 1's inequality holds in both orders, a short and the long direction, and in the cube-like case $(1,1,n)$; the largest ratio $p_j(D_iX)/p_j(X)$ is $1.94$. These boxes have costs of order one, outside the small-cost regime of the chain, so they test the algebra only.
- *Long-thin.* On $(1,2,n)$ the cost of the short direction (period $1$ doubled to $2$) grows with the long side: from $1.22$ to $4.90$ at $(2,1)$ and from $1.36$ to $3.38$ at $(5,4)$, for $n=1$ to $8$. At $(5,1)$ it first falls ($0.706$, $0.350$, $0.311$) and then grows ($0.367$, $0.533$, $0.710$ at $n=4,6,8$). A proof that needed the cost of a short frozen direction on a long box would fail, which is why the chain never uses it.

## 5. What it supersedes, and what remains open

With the repair, YM-R126 supersedes the exclusion in item 6 of [YM-R119](YM-R119-limit-state-area-law.md), "convergence along boxes that are not dyadic", and the corresponding row (5) of the review YM-R119r: under the seed, the periodic states converge to the state $\omega$ of YM-R119 along every sequence of rectangular periodic boxes whose smallest side diverges, at the rate $140\,\theta^{m/(4t)}$, whatever the aspect ratios and the parity of the sides. The area law and the clustering of YM-R119 (Theorems 4 and 5) are statements about $\omega$ and are unchanged.

Still open, or outside the statement:

- A finite-volume area law of the multiplicative form of YM-R118 on boxes that are not dyadic. YM-R126 gives only the additive comparison, $\langle W\rangle_x\le\omega(W)+140\,\theta^{m/(4t)}$, which carries no information for loops of area $RT$ beyond about $7\,m\,t\log(1/\theta)$. This is the item "sides that are not dyadic" of YM-R118.
- The sharp comparison of costs off the grid, $p_1(\ell)\le(\ell/L)p_1(L)$, which YM-R114 left undecided, and the factor $b/h$ of YM-R120, item 5, which YM-R126 itself leaves open.
- Purity in a short direction with unlimited transverse volume. It is false in general by entropy, as Section 4 shows, and it is not needed.
- Other boundary conditions, uniqueness of the Gibbs state, a change of the bare coupling, the seed itself, and every continuum statement, as YM-R126 says.

## 6. The revised version `d6db0594`

The author revised the note at `d6db0594` (SHA-256 `0c382ddbb38184cb34414df367dd1994b3b686f4c91d51a1c4f48f077464f905`) and asked for a review of the revision and a record of the disposition of the first version.

**Disposition of the first version.** Its exchange identity was false (F1), and the propagation of cube costs that rested on it is withdrawn by the author and in this review. Its conclusion (1) is not affected, as Section 3 shows. The first version should not be cited for its proof.

**The revision is correct.** It follows the invariant of Section 3, the one-short costs $K(h)$ of the active directions with arbitrary frozen periods. Each step was checked.

- *Mixed rectangles.* With $Y$ the box before the last enlargement $D_j$, the exact identity gives $p_i(D_jY)\le2p_i(Y)+p_j(D_iY)$ after the term $-2p_j(Y)\le0$ is dropped. Here $D_iY=D_jW$, with $W$ the $j$-short rectangle that has the same $k-1$ enlargements and length $2h$ in $i$. By the induction and (S), $p_j(D_iY)\le\frac{29}{50}(3^{k-1}K)^2$, and so $p_i(D_jY)\le2A+\frac{29}{50}A^2\le3A$ with $A=3^{k-1}K$. The induction runs over the number of enlargements and holds for any subset of enlarged sides. It bounds the cross term by (S) instead of by the exchange of the axes $i,j$ used in (G) of Section 3, so it needs no symmetry at equal sides. Both routes are valid.
- *Advance.* $K(2h)\le\frac{29}{50}(27K)^2\le729K^2$, as in Section 3 with $d=4$.
- *Freeze.* $p_i(X_b)\le\frac b{2h}\big(p_i(X)+\frac12p_j(D_iX)\big)$, with $p_j(D_iX)=p_j(D_jY_j(h))\le\frac{29}{50}K^2$ by (S). This is sharper than the bound by (M) in Section 3, and it gives the factor $3$.
- *Chain and constant.* The thresholds $729\cdot27K_0<\frac12$ and $27\cdot27K_0<\frac19$ hold with $K_0\le2^{-32}/40$, and the stages are at most four. The per-stage bound $9\cdot8\cdot27\cdot3^jK_0$ follows from at most four comparisons of cost $27K$ per advance, the halving, and one freeze, and $24+1944=1968<2000$. The constant is larger than the $140$ of Section 3 only because it uses $27K$ for every comparison; both are valid.
- *Scope.* The statements about other boundary conditions, couplings, continuum fields, the sharp width factor and short directions with unbounded transverse periods are the same as in the first version and correct.

The revision is accepted. With the repair of Section 3 it is a second, independent proof of the same statement.

## Labels

| Statement | Label |
|---|---|
| F1: the printed identity is false; the correct identity; the gap in step 1 | the identity is algebra, **reproduced** on exact data; the gap is a reading |
| Section 6: the revision `d6db0594` checked step by step | a paper review by a second family; **reproduced** as a paper argument |
| The repaired chain and the constant 140 | a paper proof by a second family; **conjectured** under the program's rule until a third reader checks it |
| The controls of Section 4 | **reproduced**: exact integer computation |
| Section 5 | a reading of YM-R114, YM-R118, YM-R119, YM-R120 and YM-R126 |

## Evidence

- Controls: from `Rust/exact-transfer`, `cargo run --offline --release --example ym_r126r_controls` (a few seconds); output [ledger/evidence/YM-R126r/controls.txt](../ledger/evidence/YM-R126r/controls.txt).
- The one-side growth lemma (G) is Lemma 1 of [YM-R112](YM-R112-seed-area-law-all-sides.md), as quoted in Section 2 of YM-R119; its proof is repeated above with the correct identity.
