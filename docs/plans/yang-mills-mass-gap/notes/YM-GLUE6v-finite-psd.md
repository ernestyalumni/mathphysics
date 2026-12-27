# YM-GLUE6v. Exact finite covariance certificate on the exterior convex hull

**Status.** Paper design and analytically predicted controls. No program was executed. The local identity is from GLUE6v at `2570dc8ff`, especially (1)–(5), with GLUE6j at `8a32c425f` for the variance odds. A finite-table certificate and a conditional bridge to continuous source and shell variables are derived below. Native Wilson table construction and uniform approximation bounds remain open.

## 1. Normalized data and the test space

Let the finite source alphabet be \(x_i\), the shell alphabet \(y_j\), and the immediate exterior family \(e_a\). All three sets are nonempty. If the input is a positive density table \(L(i,j)\) with positive reference weights \(h_i\) and \(k_j\) for source and shell, and exterior factor \(G_a(j)\), use the masses
\[
 Z_j=\sum_i h_i L(i,j),\qquad
 p_{ij}=h_i L(i,j)/Z_j,\qquad
 \nu_{aj}=\frac{k_j Z_jG_a(j)}{\sum_l k_l Z_l G_a(l)}.
\]
These are the finite version of GLUE6v (1). The same \(p\) is used for every exterior. The source-dependent factor in \(L\) remains in both \(p\) and \(Z_j\), and the shell-dependent factor in \(L\) remains in \(\nu_a\). For directly supplied exact rational mass tables verify \(p_{ij}>0\), \(\nu_{aj}\ge0\), \(\sum_i p_{ij}=1\), and \(\sum_j\nu_{aj}=1\). Wilson masses are strictly positive. Zero prior masses are also legitimate finite controls. Normalize once and use these exact masses throughout.

For a rational vector \(F_i=F(x_i)\in\mathbb Q^d\) define conditional means and covariance matrices (all operations over \(\mathbb Q\)) by
\[
 m_j=\sum_i p_{ij}F_i,\quad
 S_j=\sum_i p_{ij}(F_i-m_j)(F_i-m_j)^T,
\]
\[
 m_a=\sum_j\nu_{aj}m_j,\qquad
 W_a=\sum_j\nu_{aj} S_j,\qquad
 B_a=\sum_j\nu_{aj}(m_j-m_a)(m_j-m_a)^T.
\]
The test associated to \(f\in\mathbb R^d\) is \(f^T F(X)\). To cover the entire source space modulo constants for \(n\) source symbols take \(d=n-1\), \(F_i\) the indicator of each of the first \(n-1\) symbols. Adding a constant to a test changes neither covariance nor differences of means. This quotient requires no orthonormality. If features are dependent modulo constants, retain their null directions or compute a rational complement. Strict positivity of \(p\) makes every \(W_a\) positive definite on the full indicator quotient. The case \(n=1\) has zero odds. A proper feature subspace certifies the restricted supremum only.

For an exterior mixture \(\lambda\) the shell law is \(\nu_\lambda=\sum_a\lambda_a\nu_a\). Conditional source variance averaged over the shell is the quadratic form of \(W_\lambda=\sum_a\lambda_a W_a\). The covariance of conditional source means under the shell law is
\[
 B_\lambda=\sum_a\lambda_a B_a+
          \sum_a\lambda_a(m_a-m_\lambda)(m_a-m_\lambda)^T,
 \qquad m_\lambda=\sum_a\lambda_a m_a.
\]
The maximal-correlation odds on the full finite source quotient are \(\sup_{f\ne0} f^T B_\lambda f/(f^T W_\lambda f)\), by adjunction of the two conditional-expectation operators and total variance. With dependent features, interpret a positive numerator over zero denominator as infinity, and zero over zero as zero. Thus a proposed rational \(Q\ge0\) is a uniform bound exactly when \(QW_\lambda-B_\lambda\succeq0\) for every mixture.

## 2. Exact reduction to pairs

Set \(A_a=Q W_a-B_a\). The following checks for the finite exterior family are jointly necessary and sufficient:

1. \(A_a\succeq0\) for each exterior.
2. For each unordered distinct pair \(a,b\), with \(d_{ab}=m_a-m_b\),
   \[
   M_{ab}(u)=(1-u)A_a+u A_b-u(1-u)d_{ab}d_{ab}^{T}\succeq0
                   \quad(0\le u\le1).
   \]

Necessity follows from the single-exterior and two-exterior mixtures. For sufficiency, fix an arbitrary test vector \(f\), put \(s_a=f^TA_a f\) and \(c_a=f^T m_a\). The pair condition is equivalent to \(|c_a-c_b|\le\sqrt{s_a}+\sqrt{s_b}\). This follows by dividing the scalar pair inequality by \(u(1-u)\) and minimizing \(s_a/u+s_b/(1-u)\); the zero cases follow by the infimum at the boundary. The closed intervals \([c_a-\sqrt{s_a},c_a+\sqrt{s_a}]\) meet pairwise, so they have a common point \(c(f)\). Thus
\[
 \operatorname{Var}_{\lambda}(c_a)\le
      \sum_a\lambda_a(c_a-c(f))^2\le\sum_a\lambda_a s_a.
\]
Substitute the definition of \(s_a\) and the decomposition of \(B_\lambda\) from §1. This proves the desired inequality for every \(f\) and every mixture. The center can depend on the test, so no simultaneous vector-valued center is required.

This is GLUE6v (3)–(5) on a finite quotient, with the within-exterior covariance retained in \(A_a\).

## 3. One polynomial per pair, including singular directions

First check the endpoints \(A_a,A_b\) by exact symmetric elimination. At a positive diagonal pivot, congruence reduces positive semidefiniteness to the Schur complement. A negative diagonal is a negative coordinate witness. If all remaining diagonal entries are zero, the remaining block is positive semidefinite exactly when it is zero. A nonzero off-diagonal then gives a negative witness from the corresponding two coordinates with opposite or equal signs, chosen according to the entry. Recover a witness in the original test coordinates by the accumulated congruences.

Given positive semidefinite endpoints, let
\[
 K=\ker A_a\cap\ker A_b,
 \qquad A(u)=(1-u)A_a+u A_b.
\]
Compute a rational basis of \(K\) by Gaussian elimination on the vertically stacked endpoints. If \(d_{ab}^T k\ne0\) for a basis vector \(k\), the test \(k\) at \(u=1/2\) has \(k^T M_{ab}(1/2)k=-(d_{ab}^T k)^2/4<0\). This is a complete rational failure certificate.

Otherwise choose a rational matrix \(R\) whose columns form a complement of \(K\). It suffices to check the restriction to this complement because both endpoints and the rank-one correction annihilate \(K\). Put
\[
 U=R^TA_a R,\quad V=R^T A_b R,\quad g=R^T d_{ab},\quad
 L(u)=(1-u)U+uV.
\]
The rank \(r=\dim R\) is the rank of \(A(1/2)\). For \(0<u<1\), \(L(u)\succ0\). Indeed zero quadratic form of the positive combination forces its vector into the common kernel, which the complement excludes. If \(r=0\), the pair passes after the kernel test. Otherwise by Cauchy in the \(L(u)\)-quadratic form, with equality for \(L(u)^{-1}g\), the restricted pair test is equivalent to
\[
 1-u(1-u)g^T L(u)^{-1}g\ge0.
\]
Multiplication by \(\det L(u)>0\) gives the single rational polynomial
\[
 D_{ab}(u)=\det L(u)-u(1-u)g^T\operatorname{adj}(L(u))g.       \tag{A}
\]
Its degree is at most \(r+1\). Equivalently compute the determinant of the matrix \(L(u)-u(1-u)gg^T\); the rank-one determinant identity gives exactly (A), with no inversion or division in the polynomial ring. In particular, singular endpoints cause no loss of validity. The endpoints have been checked separately, and continuity implies that nonnegativity on \((0,1)\) is equivalent to nonnegativity on \([0,1]\). For a negative rational sample \(u\in(0,1)\), recover the rational test \(f=RL(u)^{-1}g\). Writing \(s=g^T L(u)^{-1}g\), its pair form is \(s[1-u(1-u)s]<0\).

Exact coefficients can be computed with fraction-free polynomial determinants or exact interpolation at \(r+2\) distinct rational points using the proved degree bound. Interpolation evaluates the determinant of the rank-one corrected matrix directly, so singular interpolation matrices remain meaningful. Clear a single positive common denominator to retain signs.

## 4. Certificate protocol and decision rule

The polynomial sign is a univariate, closed-interval question. There are two complementary exact options.

* **Bernstein cover.** From power coefficients \(a_j\) of degree at most \(N\), the degree-\(N\) Bernstein coefficients on \([0,1]\) are \(b_k=\sum_{j=0}^k a_j\binom{k}{j}/\binom{N}{j}\). All nonnegative coefficients certify the interval. A midpoint subdivision is exact by de Casteljau averaging. On every subinterval a negative point evaluation is a valid failure witness. A finite complete tree with all certified leaves proves PASS. Strictly positive polynomials eventually admit such a cover because on intervals of shrinking width the control coefficients converge uniformly to their point values. A zero in the interior can leave an unresolved leaf, particularly at a nondyadic tangent zero.
* **Exact sign completion.** Handle \(D\equiv0\) as PASS. Otherwise remove endpoint factors \(u^s(1-u)^t\), using the indicated sign convention; they are positive in the interior. Let \(P\) be the remaining polynomial, so \(P(0)P(1)\ne0\). If \(P(0)<0\), it fails near zero. If \(P(0)>0\), the sign is nonnegative throughout the interior exactly when \(P\) has no roots of odd multiplicity in \((0,1)\). Perform rational square-free factorization and apply Sturm root counts to each factor of odd multiplicity. Even-multiplicity factors are allowed to vanish. A negative region contains a rational witness that can be obtained by isolating real roots and sampling a rational point in a gap, or by dyadic refinement after the failure is proved. This procedure decides all rational inputs of finite degree, including identically zero and tangent cases.

A cheaper sufficient cover can operate on the quadratic matrix itself. Its degree-two Bernstein controls are \(A_a,(A_a+A_b-d_{ab}d_{ab}^T)/2,A_b\). If all three are positive semidefinite, that interval is certified by convexity of the cone. Exact midpoint subdivision uses the same averaging. Scalar (A) and the root test supply a complete alternative when the matrix cover is inconclusive.

Prospective public certificate structure (every rational written as a reduced numerator/positive denominator, with explicit declared dimensions and order):

- Input records `source, shell, exterior, features, Q, p, nu` and optional underlying density/measure weights for checking normalization. Record source data and design hashes.
- One endpoint record per exterior, either a rational congruence decomposition with nonnegative remaining blocks or a rational negative test vector.
- One record per unordered distinct pair with common-kernel basis, complement, rank, rational \(D\) coefficients and a sign proof. The sign proof is an exact midpoint tree (preorder split/leaf tags) or a square-free polynomial and Sturm root-count receipt; the identity-zero case has its own tag. A failed pair includes rational `u, f, fTMf`. Check the witness directly from the original moments. Every claimed basis and coefficient is independently reconstructible from the input.
- A missing pair, invalid mass table, incomplete cover, singular unresolved condition, arithmetic/resource exhaustion or missing sign proof cannot be marked PASS. Distinguish malformed input and unresolved computation from a mathematical failure with negative witness.

A primary prospective implementation could build (A) by determinant interpolation and use the scalar sign test. An independent implementation can recompute means/covariances as raw first and second moments, check endpoint and kernel identities, and use an independent determinant or principal-minor expansion with exact Sturm or Bernstein verification. Exact arithmetic is necessary for witness fidelity at tangencies. No implementation or run is registered here. A source freeze, fixture freeze and independent reader freeze would be required before a computational validation.

## 5. Analytic synthetic fixtures for a future registration

All probabilities below are rational. They are predictions obtained from the covariance identities.

### Two exterior families and between-exterior term

Let \(X,Y\in\{0,1\}\), \(P(X=1\mid Y=0)=1/4\), \(P(X=1\mid Y=1)=3/4\); use \(F=X\), the full quotient. For a shell prior with \(a=P(Y=1)\),
\[
 m_a=1/4+a/2,\quad W_a=3/16,\quad B_a=a(1-a)/4.
\]
Take exterior priors \(a=1/4,3/4\), so \(d_{ab}=-1/4\) and the maximal uniform odds are \(1/3\), reached at \(u=1/2\). The one-exterior odds are \(1/4\). Predicted checks:

- \(Q=3/10\) has positive endpoints \(3/320\), but the pair form at \(u=1/2\) is \(-1/160\). FAIL, test \(f=1\).
- \(Q=1/3\) gives \(D(u)=(2u-1)^2/64\) on the scalar quotient. PASS with a tangent zero, even though the middle degree-two Bernstein coefficient is negative. A single midpoint split certifies it.
- \(Q=1/4\) gives two zero endpoints and a nonzero mean difference. FAIL by the common-kernel test at \(u=1/2\), pair form \(-1/64\).

The within-exterior-only test would accept the first failure. It misses the variance between exterior means.

### Rare shell input inside every allowed exterior prior

Use the same source channel but exterior probabilities \(a=1/1000,1/200\). All allowed mixtures have \(a\in[1/1000,1/200]\); the odds are \((4/3)a(1-a)\), increasing on this interval. The exact worst odds equal \(199/30000<1/79\), attained at the second exterior. Predicted PASS at \(Q=1/100\) and \(Q=199/30000\); FAIL at \(Q=1/150-1/15000=99/15000\), by the second endpoint. The unrestricted shell odds of the same channel are \(1/3\). These fixtures concern rarity of a shell input uniformly inside each allowed prior. The probabilities assigned to the exterior labels themselves are arbitrary.

### Singular endpoints in two feature dimensions

Let \(X=(X_1,X_2),Y=(Y_1,Y_2)\) with conditionally independent coordinates from the same positive binary channel above. Each exterior makes \(Y_1,Y_2\) independent Bernoulli with parameters \((a_1,a_2)\). Take the feature vector \(F=(X_1,X_2)^T\). Thus \(W=(3/16)I\), \(B=\operatorname{diag}(a_1(1-a_1),a_2(1-a_2))/4\), and \(m_i=1/4+a_i/2\). Use \(Q=1/3\).

- Priors \((1/2,1/4),(1/2,3/4)\) produce both endpoints \(\operatorname{diag}(0,1/64)\) and \(d=(0,-1/4)^T\). The common null direction is annihilated. The quotient is the scalar tangent polynomial from the first fixture. PASS.
- Priors \((1/2,1/4),(1/4,1/2)\) give endpoints \(\operatorname{diag}(0,1/64),\operatorname{diag}(1/64,0)\) and \(d=(1/8,-1/8)^T\). Their common kernel is zero. On the interior, \(L=\operatorname{diag}(u,1-u)/64\), both \(\det L\) and the adjugate correction equal \(u(1-u)/4096\). Hence \(D\equiv0\), PASS.

These last two predictions apply to the declared two features. All scalar functions of the four source symbols would require the three-indicator quotient. An additional degenerate control is a constant source feature or constant channel; its zero odds pass at \(Q=0\). A malformed source column (e.g. positive entries summing to \(3/4\)) must be rejected by direct mass-input validation.

## 6. A conditional continuous-space bridge

The finite certificate applies to a finite alphabet with the declared full source quotient. A finite feature truncation of a continuous inverse form need not bound its norm from above (GLUE6v §3). One possible sufficient bridge is a joint-density comparison on source and shell cells over the entire allowed exterior domain.

For a finite partition of both Haar spaces into cells of positive reference measure, suppose each reference joint law \(\widehat\mu_e\) has a block-constant density with the finite masses \(\widehat\nu_{ej}\widehat p_{ij}\), divided by the corresponding product cell measures. Conditional inside a source cell the reference law is normalized restricted Haar, independent of the shell. All reference priors use the same \(\widehat p\). For any continuous source test, its averages in source cells give a finite table test of identical explained variance; its within-cell fluctuations add nonnegative residual variance. Every finite test can be attained by a cell-constant continuous-space measurable function. Thus the full reference odds equal the finite table odds for each exterior mixture.

Suppose for every actual exterior \(e\) there is a reference prior in the certified convex hull with a uniform joint-law bound
\[
  \kappa^{-1}\, d\widehat\mu_e \le d\mu_e \le \kappa\,d\widehat\mu_e,
              \qquad \kappa\ge1 .                                 \tag{B}
\]
For finite reference family coefficients choose measurable assignments in \(e\). Mixtures with the same exterior weights retain (B); the reference mixture remains in the certified hull. If \(f\) is a square-integrable real source test, total variance is \(\inf_c E[(f-c)^2]\), and residual variance is \(\inf_{g(Y)}E[(f-g(Y))^2]\). Thus total variance under the actual mixture is at most \(\kappa\) times reference total variance, while residual variance is at least \(\kappa^{-1}\) times reference residual variance. Consequently
\[
          \bar q_{\rm actual}+1\le\kappa^2(\bar q_{\rm ref}+1)
                                  \le\kappa^2(1+Q).              \tag{C}
\]
This includes all source tests. The approximation charge must be paid before comparing with a target odds threshold. For example an upper bound \(e^\eta\) on both the unnormalized density ratio and its reciprocal yields \(\kappa=e^{2\eta}\) after normalization and the factor \(e^{4\eta}\) in (C). Alternatively (B) can follow from independently certified normalized source and prior ratios, multiplying their ratio constants.

No bound of the form (B) has been established for the Wilson shell at the benchmark, no tensor/spin truncation error is supplied, and no estimate of the fifteen-cell joint conditional moment of GLUE6v (11) follows from these synthetic fixtures. The prospective finite certificate would be a tool for a local cost only once its input and approximation domains have been certified.
