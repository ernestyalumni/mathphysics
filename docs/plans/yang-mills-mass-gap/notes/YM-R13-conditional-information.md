# A sufficient estimate using one-link conditional laws

**Conjectured.** Proposed proof on paper for strictly positive, normalized densities on finite-dimensional compact product spaces, with the positive reference measures used in C23. This is a route to an upper bound on the slice information in YM-R13. A numerical estimate of a conditional law has exploratory status. No cutoff-uniform Wilson estimate is known.

## An upper bound that keeps discarded information

Let X,Y be opposite slices and A=A(X), B=B(Y) be coarse coordinates. Write the remaining fine coordinates as U and V. Suppose (A,U) and (B,V) determine their original slices. Choose any normalized reconstruction laws R(du|A) and S(dv|B) with the required positive densities. Relative entropy and the chain rule give

    I(X;Y) ≤ I(A;B) + E_AB KL(P(U,V|A,B) ∥ R(U|A) S(V|B)).

Indeed the right side equals KL(P_XY ∥ P_A P_B R S). Subtracting I(X;Y) gives KL(P_X ∥ P_A R) + KL(P_Y ∥ P_B S). With the true same-side reconstruction laws these terms vanish. An exact block transformation of partition functions by itself gives no bound on this conditional remainder. A bound on the information of a retained set of operators has the opposite direction from the upper estimate needed here.

Factor the two reconstruction laws into successive coordinate conditionals in a fixed order, with each reference depending only on its own side. In each context, P is the true one-coordinate conditional law and Q is the corresponding reference law. Put f=log(dQ/dP). If its essential range has width δ, then

    KL(P ∥ Q) ≤ δ²/8.

For a proof, E_P exp(f)=1. Therefore KL(P ∥ Q)=log E_P exp(f−E_P f). Hoeffding's bounded-variable lemma gives the displayed inequality. Equivalently, along the exponentially tilted interpolation the log normalizer has second derivative equal to a variance, at most δ²/4. Integrating the second-order remainder gives the same constant. For binary reference probabilities (1/2,1/2) and true probabilities (1/2+h,1/2−h), the relative entropy is 2h²+O(h⁴), while δ²/8=2h²+O(h⁴).

By the conditional chain rule, one can bound the reconstruction term by (1/8) times the sum of the *expected squared conditional widths*, with the expectation taken under the true context law. At several deterministic blocking scales use this argument one scale at a time and sum their remainders. For a single scale without coarse data, exposing the whole first slice and then the links Y_j of the second gives

    I(X;Y) ≤ (1/8) Σⱼ E[δⱼ(X, prefixⱼ)²],

where the prefix in the context consists of previously exposed second-slice links. The reference can be the actual conditional law of Y_j given that prefix alone. The first-slice reconstruction then contributes zero. Thus a sum at most 1/20 on the whole box gives I≤1/160 and κ≤1/80. One can first remove tree-gauge coordinates as in the [boundary information note](YM-R13-boundary-information.md).

## What a Wilson proof would have to bound

The variation here is over candidate values of a single link with the past and the opposite full slice fixed. It is a difference between *normalized conditional* log densities. An unconditional plaquette expectation, a correlator of a chosen pair of loops, or a partition-function identity for a single coarse box gives no such estimate. Measuring only low momenta or only coarse fields can miss the entire reconstruction term. A uniform proof has to control the sum over the growing number of transverse degrees of freedom at a bounded physical separation. In a Coulomb comparator even the nonzero long-wavelength modes can leave a finite information cost.

## Binary computation

For bit j with fixed first boundary x and already exposed prefix c, let w₀,w₁ be the two unnormalized joint masses, summed over the remaining bits. Let v₀,v₁ be their sums over x. The conditional width is the absolute log of (w₁v₀)/(w₀v₁). The context probability is (w₀+w₁)/Z. Exact integer block sums can therefore test the local upper estimate independently of the trace computation. A finite-group control does not establish the corresponding SU(2) conditional density bound.

On the 22 finite Z₂ controls, the chain sum reconstructed the earlier joint information within 10⁻¹⁰ in every case. Eight cases passed I≤1/160 and also passed its conditional-width estimate. Seven of those were the rank-one control. The nontrivial passing case was the (2,1,1) slice at a/b=2/3, n=16, with I=0.00110609 and summed upper estimate 0.00129273. At (2,2,1), a/b=1/2, n=8, the same estimate was 7.4155 against I=0.8879. Its loss can be large away from the small-information regime. The secondary log-odds calculations use floating arithmetic and the fixed low-bit-first ordering. [Results](../ledger/evidence/YM-R13/z2-conditional.tsv) · [Calculation](../ledger/evidence/YM-R13/check_conditional.py).

**Kernel-checked.** `YMFormal.replica_conditional_entropy_oscillation` proves the single-law constant 1/8 from Hoeffding's lemma for a probability measure, an almost surely bounded log likelihood and normalized exponential moment. The conditional chain rule and the multi-link assembly in this note are on paper.

## Proof-worker evidence

**Reproduced.** Each of three hosted workers received the same immutable Lean statement for each of five research tasks using Pi with low thinking. The local offline Lean 4.35 checker evaluated submitted proof terms. First-round acceptances were five of five for Gemini 4 Neon, three for Kimi K3.1 Pro, and one for DeepSeek V4 Pro. Each of the six unsuccessful submissions received a single feedback attempt with diagnostics and a task-specific hint. Kimi repaired both submissions and DeepSeek repaired zero of four. The initial shared hint for the positive-radius problem named a nonexistent lemma. The feedback corrected it. The production file incorporates independently checked arguments. The five selected tasks, hints and available feedback limit any inference about model performance on other problems. [All fifteen judgments](../ledger/evidence/YM-R13/model-proofs.tsv).
