# N41F5 — A directed invariant Gram certificate for signed row moments

**Status.** Alternative prospective certificate. It complements the verified cap-one Bernstein cover and F4 total-color reduction 3ac27a2f1. This is a standard Gram/sum-of-squares approach specialized to the finite ancestor matrix functions and the actual signed moment inequalities. It provides no new numerical sign or full-spin proof. For exact coefficient rounding and tail transfer see C0r/C0s separately.

## 1. Hermitian Gram form on the group

Let X(x) collect all three-ancestor matrix entry products of individual rim degree at most K, in the same order as the open-H coefficient functions. For each fixed triple n of original rim labels choose a positive rational Hermitian matrix G_n such that

\[
 X_n(x)^* G_n X_n(x)=d_n,\qquad d_n=\prod_i(n_i+1).
\]

In an orthonormal spin basis G_n=I because the representation matrices are unitary. In the rational nonorthonormal basis, G_n is the Hilbert--Schmidt metric obtained by conjugating to the unitary basis, with the applicable row/column binomial weights (or a rational real representation of the same Hilbert--Schmidt form). It can be verified from the exact metric identities of E0, including each nontrivial label. Product normalization follows for the three ancestor matrices. These identities hold for every x on the group, even if no coordinate chart is chosen.

The span of X is closed under complex conjugation: for each SU(2) irrep, complex conjugation is represented by a fixed dual matrix J on its matrix entries. In a rational exact representation basis this is a fixed rational or Gaussian-rational matrix. Here write \(\bar X=JX\), with \(J\bar J=I\). If an exact real signed row-moment polynomial has been written bilinearly as \(P(x)=X(x)^T B X(x)\), its Hermitian Gram form is

\[
 Q=\tfrac12(J^*B+B^*J),\qquad P(x)=X(x)^*QX(x).         \tag{1}
\]

Indeed \(X^T=(\bar X)^*=X^*J^*\), and taking the real part changes no real polynomial. The choice of Hermitian form is not unique. If the construction starts with a Hermitian Gram directly, (1) is unnecessary.

For a directed finite-cutoff sign, the lower polynomial must incorporate its finite coefficient error and its directed mean normalization bound. The threshold can already include the C0s normative omission allowance. For example, if M−epsilon is positive and the raw mean and U are enclosed with errors epsilon_M, epsilon_U, the lower polynomial for an e-test is

\[
 (1+E_K)(M_K-\epsilon_M)^2-U_K-\epsilon_U.
\]

Its degree is at most 2K per ancestor, and it is a quadratic form of X; constant shifts are represented by the constant-label coordinate. It is the same signed lower polynomial tested in a chart. Positivity of the lower mean is a hypothesis to be checked independently.

## 2. Group identities as exact Gram corrections

Let \(\widetilde G_n\) be G_n embedded in the full ancestor space, zero on the other label sectors. Any rational shifts \(\lambda_n\) satisfying

\[
 \sum_n\lambda_n d_n=0
\]

give a Hermitian Gram correction vanishing identically on the whole ancestor domain. Thus a sufficient certificate of P≥0 is

\[
 Q+\sum_n\lambda_n\widetilde G_n\succeq0.               \tag{2}
\]

There are only \((K+1)^3\) such shift variables, 27 at cap two. Both the true moment tensor and the identities are invariant under the common conjugation of all ancestors. If an alternative Gram representing the same invariant polynomial has been chosen, Haar averaging of the Hermitian operator preserves positivity and the polynomial. In total-color coordinates the averaged Hermitian form splits by R and can be tested on the multiplicity matrices, with the correct positive metric. The labels n and their sector metrics commute with conjugation. At cap two the largest multiplicity dimension is 204; the complete collection of full multiplicity squares has 96,068 entries. Verify positive semidefiniteness with a directed rational congruence or LDL factorization in every block, never solely from a floating eigenvalue.

The simplest fully rational preliminary bound is block diagonal dominance after Gram normalization. Suppose \(\hat Q\) is the Gram matrix in a Hilbert--Schmidt orthonormal basis for each label sector (this conceptual basis is not required for the arithmetic). Choose directed lower bounds \(a_n\le\lambda_{\min}(\hat Q_{nn})\), and directed upper bounds \(b_{nm}=b_{mn}\ge\|\hat Q_{nm}\|_{\rm op}\). For arbitrary positive rational weights \(w_n\), define

\[
 s_n=-a_n+\sum_{m\ne n}b_{nm}w_m/w_n.
\]

The block Cauchy--Schwarz inequality and \(2xy\le t x^2+t^{-1}y^2\) give \(\hat Q+\operatorname{diag}(s_n I_n)\succeq0\). Thus if \(\sum_n s_n d_n\le0\), increase one shift by the exact amount needed to enforce zero weighted sum in (2). The resulting Gram certificate is valid. All these norm bounds can be produced by exact comparisons in the original rational metric. They can be conservative: failure gives no sign verdict.

More flexibly allow rational Gram corrections from any exact kernel vector of the invariant coefficient-multiplication map. F4 provides a compact representation of this map, and the existing invariant polynomial conversion identifies its range. An exact invariant Gram certificate then consists of (i) linear equality of the represented polynomial coefficients to the directed lower input and (ii) positive semidefinite multiplicity blocks. A floating semidefinite solver may search for an approximate feasible point. Its result is only a candidate. If there exists a strictly positive definite Gram in the affine space, fix a rational right inverse of the coefficient map on its range, round the candidate and correct its exact polynomial residual using that right inverse. The correction tends to zero with the residual in finite dimension; hence sufficiently accurate rational solutions preserve any strict matrix margin. When only singular PSD certificates exist, this particular rounding argument is not sufficient and additional exact face constraints or another sign method may be needed.

## 3. Independent verification route

Prepare first a cap-one known-positive directed sign regression and a known counterexample from the two failed original allocations. Freeze both the signed polynomial input and any candidate-generation rules, using the established exact F1/F2 coefficient map rather than collecting new physical samples. A second reader independently computes the metric, Gram-to-invariant polynomial coefficients and rational positive-semidefinite checks. It must reject a mutated metric/identity or a negative rational witness. Candidate solver failure, matrix margin too small for rigorous rounding, or lack of an SOS representation are recorded as unresolved; they cannot overturn a separate valid Bernstein cover.

This approach may certify a uniform higher-cap sign without subdividing its chart domain, while the Bernstein approach remains a complete route for polynomials with a strict positive margin. The cap-two moments at a single ancestor are insufficient to build the actual uniform Gram. F4's all-ancestor multiplicity contractions or independently certified equivalent coefficients are necessary inputs. No solver, new measurement or physical signed proof is claimed in this note.

