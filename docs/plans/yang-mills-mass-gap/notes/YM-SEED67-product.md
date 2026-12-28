# YM-SEED67. When simultaneous one-coordinate readings preserve distinguishability

## Result

In a sequence of finite products let \(\mu=\bigotimes_{i=1}^N\mu_i\). Each coordinate has a centered real function \(u_i\) of unit variance. Let \(K=\bigotimes_i K_i\) be a product observation channel. At coordinate i there is a centered unit variance output statistic \(b_i\) under \(\mu_i K_i\). Assume
\[
     E_{\mu_i K_i}u_i b_i\ge r_0>0,\qquad
                     E u_i^4+E b_i^4\le C .                       \tag{1}
\]
Use \(P_i\) for integration in coordinate i alone and \(L_i\) for orthogonal projection in that coordinate onto \(\operatorname{span}\{1,u_i\}\) in the product reference space.

Compare two probabilities \(f^2\mu,g^2\mu\) with nonnegative square roots. For each of \(a=f,g\) assume
\[
 \begin{split}
   &\sum_i\|(1-P_i)a\|_2^2\le C,\qquad
                \max_i\|(1-P_i)a\|_2^2\longrightarrow0,\\
   &\sum_i\|(1-L_i)a\|_2^2\longrightarrow0 .                      \tag{2}
 \end{split}
\]
All norms here are in \(\mu\). I obtain the qualitative implication
\[
 \boxed{\displaystyle
    \|(f^2\mu)K-(g^2\mu)K\|_{\rm TV}\longrightarrow0
         \quad\Longrightarrow\quad
    \|f^2\mu-g^2\mu\|_{\rm TV}\longrightarrow0 .}                  \tag{3}
\]
All the coordinates are observed simultaneously. The input probabilities can have arbitrary dependence subject to (2). Only the reference law and the observation channel factor. The implication is uniform in dimension in the sequential sense of (1)–(3), without an effective modulus.

## Labels

**Conjectured** pending independent review. Paper only. An author-side reader independently derived the Gaussian part by decomposing homogeneous polynomials into products and directions with small tensor flattenings. We restrict those spaces to tensors with distinct indices and small coordinate slices to allow the original channel in (1). No priority claim.

## Evidence and dependencies

The proof below uses the Hermite expansion of Gaussian polynomials, proved in the needed form by the exponential generating identity, and basic Hilbert space and probability facts. The Wilson motivation is the individual conditional bit of SEED66e. No Wilson-specific assertion is used in the implication.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 96a539508:"$N/YM-SEED66e-label-bins.md" | grep -n '^###'
~~~

### 1. Square roots and bounded degrees

Choose a common \(0<r<r_0\). Independently at each coordinate keep the output with probability \(r/E[u_i b_i]\), otherwise refresh it from its reference marginal. The new output distance is no larger. Under the product reference the pairs \((u_i,b_i)\) after this step are independent across sites with common covariance matrix
\(\left(\begin{smallmatrix}1&r\\r&1\end{smallmatrix}\right)\).

In each coordinate split the Hilbert space into constants, the line of \(u_i\), and their orthogonal complement. Tensor these orthogonal splittings. For either square root a, let \(a_D\) be the projection on the span of
\[
             \prod_{i\in J}u_i,\qquad |J|\le D ,
\]
including the constant. Then
\[
 \|a-a_D\|_2^2
    \le\sum_i\|(1-L_i)a\|_2^2+C/(D+1),\qquad
 \max_i\sum_{J\ni i}|\widehat a_D(J)|^2\longrightarrow0 .          \tag{4}
\]
The first sum charges each component with an orthogonal complement at least once. The sum of the \((1-P_i)\) costs counts each nonconstant factor once. The coefficient sum in the second assertion counts a subset of the factors charged at i. No degree bound on the squared densities is used.

### 2. Replacement on a fixed list of polynomials

Consider finitely many multiaffine polynomials of bounded degrees with bounded coefficient square sums and maximum coordinate square sums going to zero as in (4). Each polynomial uses either the u coordinates alone or the b coordinates alone. Their joint laws have the same limiting bounded smooth tests as on independent **Gaussian pairs** of the same covariances.

Here are details also valid for limits along a free ultrafilter. For any centered variance-one variable x in the replacement with uniformly bounded fourth moment,
\[
                     E(A+xB)^4\le(A^2+C_1 B^2)^2
\]
for real constants A,B by expansion and Young's inequality. Conditioning and using the triangle inequality in second norm, then inducting on coordinates, gives
\(\|F\|_4^2\le\sum_J C_1^{|J|}|\widehat F(J)|^2\)
for a multiaffine polynomial on either list. This holds also on a partially replaced list and for the coefficient of a chosen coordinate as a polynomial on the others.

Replace pairs one at a time. Given the other pairs, the vector of test arguments is an offset plus a linear function of the current pair. Terms through degree two of a Taylor expansion at the offset cancel by the matched covariances after the refresh. For a test with bounded third derivatives the expected error at site i is at most \(C_2 t_i^{3/2}\), where \(t_i\) sums the coordinate square sums over the fixed list. This uses the fourth moment bound for the coefficient polynomials. The total tends to zero by \(\sum_i t_i=O(1)\) and \(\max_i t_i\to0\). By cutoff and smooth approximation the same conclusion holds for continuous tests of at most quadratic growth, using the uniform fourth moments. In particular it applies to squared polynomial weights times a bounded continuous test of the output polynomials.

### 3. The Hilbert spaces needed on the Gaussian side

Suppose (3) fails. Pass to a subsequence with input distance bounded below by a positive constant and fix a free ultrafilter on its index set. Below, limits and vanishing norms use this ultrafilter. Only scalar limits, Hilbert spaces of bounded sequences modulo vanishing norm, and ordinary finite-dimensional weak limits will be needed.

For each \(d\ge1\) form the Hilbert space \(\mathcal H_d\) of classes of real symmetric d-tensors t on the site indices with bounded Euclidean norm, zero on repeated indices, and
\[
               \max_i\|t(i,\cdot)\|_2\ \longrightarrow\ 0 .         \tag{5}
\]
Use inner product \(d!\lim\langle t,s\rangle\). This is a closed subspace of the Hilbert ultraproduct since maximum slice norm is Lipschitz in tensor norm and deleting repeated entries is an orthogonal projection. For clarity, completeness of the sequence construction follows by taking a Cauchy subsequence with successive distances \(<2^{-j}\). Choose uniformly bounded representatives by trimming norms outside sets of ultrafilter measure one. On nested sets of measure one where the first j successive bounds hold (enlarged by a factor two), use the last such representative up to the sequence index. The telescoping bounds give the limit class. Include constants at \(d=0\).

For independent standard Gaussian coordinates z, write \(I_d(t;z)\) for the sum of \(t(i_1,\ldots,i_d)z_{i_1}\cdots z_{i_d}\) over ordered tuples. The distinct-index convention gives exactly the above norm in the limit. The polynomial in (4) of homogeneous degree d is obtained by placing its unordered coefficient divided by \(d!\) on each ordering. Thus every homogeneous part of its Gaussian copy belongs to this space.

For \(0<a<d\) form products at total degree d by symmetrizing \(t_a\otimes t_{d-a}\) and deleting repeated indices. Deletion changes the tensor by vanishing norm. In fact, for any two positions in different factors the squared norm on their equality is bounded by
\[
             \sum_i \|t_a(i,\cdot)\|_2^2
                        \|t_{d-a}(i,\cdot)\|_2^2=o(1).
\]
The maximum slice of the product also tends to zero. Let \(\mathcal R_d\) be the orthogonal complement in \(\mathcal H_d\) of the closed linear span of all these products. For \(d=1\) take the whole space.

For \(t\in\mathcal R_d\) every flattening with \(a\) row indices and \(d-a\) column indices has operator norm tending to zero whenever \(0<a<d\). Otherwise, on a set of measure one the norm is at least some \(\eta>0\). Choose maximizing unit singular vectors with positive pairing there and zero elsewhere. Each is symmetric in its own slots and zero on repetitions by the singular vector equations. Each slice norm is at most \(\max_i\|t(i,\cdot)\|_2/\eta\) by contraction against the other unit vector. They therefore define admissible factors. Their product pairs with t by at least \(\eta\) in the limiting Euclidean inner product, a contradiction.

### 4. Generating the polynomial limits

We show two facts about the Gaussian calculation. First, every element of \(\mathcal H_d\), evaluated as a Gaussian polynomial sequence, can be approximated in limiting second norm by polynomials in finitely many elements of \(\mathcal R_j\), \(1\le j\le d\), of weighted degree at most d (an element at level j has weight j). Second, any finite collection from these \(\mathcal R_j\) on the two correlated Gaussian lists has a joint Gaussian limit.

For details extend \(I_j(t;z)\) temporarily to all symmetric tensors using the degree j coefficients of
\[
                   \exp(\langle z,x\rangle-|x|^2/2)
             =\sum_{j\ge0} I_j(x^{\otimes j};z)/j!
\]
and polarization. On distinct indices this is the previous polynomial. Multiplying two generating functions gives the generating function at the sum of the arguments times the exponential of their inner product. Comparing coefficients proves orthogonality and the factorial norm after expectation, and also the product formula
\[
 I_a(t) I_b(s)=
 \sum_{j=0}^{\min(a,b)} j!\binom aj\binom bj\,
    I_{a+b-2j}\big(\operatorname{Sym}(t\otimes_j s)\big),           \tag{6}
\]
where \(\otimes_j\) sums j paired indices. All contracted Euclidean norms are bounded by the product of norms by Cauchy. In particular every Gaussian polynomial of degree at most d has fourth norm bounded by a degree-dependent constant times its second norm, by applying (6) to its square.

Each nonconstant lower term on the right of (6) for factors in \(\mathcal H_a,\mathcal H_b\) is in the corresponding \(\mathcal H_{a+b-2j}\) after changes of vanishing norm. Every surviving slot has maximum slice norm tending to zero by contraction. Repetition of two surviving indices of the same factor gives zero. For slots of different factors the Euclidean norm squared restricted to their equality is at most
\(\sum_i\|t(i,\cdot)\|_2^2\|s(i,\cdot)\|_2^2\),
by Cauchy in the contracted indices. This also tends to zero after summing over the finitely many choices of slots and symmetrizing. Thus repeated entries can be deleted. Now use induction on d. Approximate the projection perpendicular to \(\mathcal R_d\) by a finite sum of top products. By (6) each top product is the product of its two polynomials minus lower terms, up to vanishing error. The lower terms and both factors admit the required approximations by induction. The fourth norm bound permits multiplication of the factor approximations in second norm. Adding the \(\mathcal R_d\) part proves the first fact.

For the second fact take standard Gaussian inputs \(z,z'\) with \(E z_i z_j'=r\,1_{i=j}\). For tensors from the indicated orthogonal complements, the joint moments of their polynomials are sums over pairings of slots in different factors. This follows by taking expectation of the product of the generating functions. Each pair across the lists carries a factor r. In a pairing diagram with a connected component of more than two factors, some factor connects to at least two others. Contract it first against one neighbor along **all** their common pairs. The Euclidean norm of the result is bounded by the vanishing operator norm of a nontrivial flattening of that factor times the Euclidean norm of its neighbor. Indeed the contraction is a matrix product, with Hilbert–Schmidt norm on the second matrix. All other contractions cost bounded norms, merging two vertices along all their common pairs each time. Such a diagram therefore vanishes. The remaining diagrams pair whole factors and give the Gaussian moments. Covariances within one list are the Hilbert inner products at equal degree and zero at different degrees. Across lists the equal-degree covariance is multiplied by \(r^d\).

All fixed absolute moments are bounded by the even moment expansions. Tightness and uniqueness from the Gaussian moments give joint convergence in distribution along the ultrafilter. In particular for a finite orthonormal list of these tensors, chosen orthonormally within degrees, the limiting pairs are independent across the list with law
\[
          (Z_j,Z_j')=(Z_j,r^{d_j}Z_j+
                             \sqrt{1-r^{2d_j}}\,W_j),             \tag{7}
\]
where all \(Z_j,W_j\) are independent standard normals and \(d_j\) is the degree.

### 5. Recovering the input law from bounded tests

Only countably many elements from the \(\mathcal R_j\) are needed to approximate the Gaussian copies of all \(f_D,g_D\) to arbitrary accuracy, by §4. Take an orthonormal list in each degree by applying Gram–Schmidt in order to the elements used, discarding dependencies. Each discarded vanishing norm is harmless at fixed degree by (6). Choose representatives \(t_j\) for the resulting countable list and realize (7) on one probability space.

For fixed D, approximating polynomials for the Gaussian copy of \(f_D\) give a Cauchy sequence in \(L^2(Z)\), since the second norms of all differences pass to the limit by the Gaussian moment calculation. Call the resulting function \(F_D(Z)\), and likewise \(G_D(Z)\) for \(g_D\). This construction preserves limiting second norms and differences, including across D. Moreover for any finite set J of the orthonormal list, on the original reference input and refreshed output,
\[
 \big(f_D(u),g_D(u),(I_{d_j}(t_j;b))_{j\in J}\big)
        \ \Longrightarrow\
                   \big(F_D(Z),G_D(Z),(Z'_j)_{j\in J}\big).        \tag{8}
\]
Here the output polynomials use the ordinary distinct-index sums. First use §2 on the displayed left list, since every representative has (5). On the Gaussian side approximate only the first two entries in second norm as above and use (7) on the finite list enlarged by the approximating variables. This proves (8) on bounded Lipschitz tests by taking the approximation error to zero. Uniform fourth moments give convergence also on continuous tests of at most quadratic growth. In particular, this argument never asks for a change of variables or independent pairs under either tilted input law.

By (4) the functions \(F_D,G_D\) have limits \(F,G\) in \(L^2(Z)\). For each input root a the estimate
\[
      \|a^2-a_D^2\|_{L^1(\mu)}\le2\|a-a_D\|_{L^2(\mu)}
\]
tends to zero in the successive limits, sequence index first and then D. The corresponding limiting squares also converge in first norm. Applying (8) to the absolute difference of squares gives
\[
                  \lim\int|f^2-g^2|\,d\mu=E|F^2-G^2| .            \tag{9}
\]
For any fixed real coefficients \(s_j\) on J, the expectation of the bounded output test
\(\exp(i\sum_{j\in J}s_j I_{d_j}(t_j;b))\)
against the difference of the two output laws tends to zero by hypothesis and the common refresh. Write that difference as a reference expectation with weight \(f^2-g^2\). Replace by \(f_D^2-g_D^2\), apply (8), and pass to the D limit. Thus
\[
                E[(F^2-G^2)e^{i\sum_{j\in J}s_j Z'_j}]=0 .
\]
By (7), conditioning on Z gives the nonzero factor
\(\exp(-\tfrac12\sum_{j\in J}(1-r^{2d_j})s_j^2)\)
times the same transform of \(F^2-G^2\) with frequencies \(r^{d_j}s_j\) on Z. Each multiplier of a frequency is strictly positive. Uniqueness of the Fourier transform of a finite signed measure gives
\(E[F^2-G^2\mid (Z_j)_{j\in J}]=0\).
Finite coordinate cylinders generate the sigma-field of Z, so \(F^2=G^2\) almost surely. This contradicts (9) and the chosen subsequence. The use of characteristic functions avoids any moment-determinacy assumption on nonlinear functions of Z.

## Not done / not checked

**GAP:** No numerical stability rate has been proved. In particular the factors \(r^{d_j}\) can be very small. A bound only on individual output marginals does not suffice in the test step. The hypotheses on the two square roots and the uniform correlation need separate verification in the Wilson experiment.

## Resume here

Take two conditional input laws at different true exterior readings, with reference the product of the same ordinary probe marginals for both. Establish (2) by estimating the conditional likelihood of each probe given the exterior and **all other probes**, and check that a pair with small output distance and large input distance would survive these estimates.
