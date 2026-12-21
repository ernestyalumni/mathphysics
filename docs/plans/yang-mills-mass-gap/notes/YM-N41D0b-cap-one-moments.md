# YM-N41 D0b. Exact cap-one common-frame moment formulas

Independent paper derivation from the D0 registration at 1ef9173a8, `ledger/evidence/YM-N41/common-frame-moment-registration.md`, and the corresponding N41 geometry. Cap one on the three **rim** factors, no cap on the radial frame law. The formula retains the one shared frame and the actual product magnetic measure. No code run, measurement, or comparison with another D0 reader.

## Result

- For arbitrary three input rim quaternions, the single-frame magnetic mean m(g) is a scalar polynomial of degree at most two in the four real coordinates of the common frame g. Its coefficient matrices are given explicitly below, together with closed formulas for the mean M and the same-frame independent-magnetic-replica moment Z.
- The unrotated second moments U and V reduce to a 5-by-5-by-5 coefficient tensor per g, and the first/second central magnetic moments. This gives exact rational polynomial contractions without introducing pairwise independently rotated frames.
- M and Z require temporal central moments only through alpha_2 and alpha_4, respectively. The unrotated U and V require at most alpha_4 and alpha_8. The magnetic indices are at most one for M,Z and two for U,V. These bounds concern the original D0 cap-one algebra. The physical omitted-rim-spins error and the isotropic inequality are outside this derivation.

## 1. Quaternion convention and nonshared frame integration

Use unit quaternions with q=(q0,qvec), conjugate qbar=(q0,-qvec), and the Euclidean inner product

\[
 \langle q,p\rangle=\operatorname{Re}(q\bar p).
\]

Let e=(1,0,0,0)^T. Multiplication is the usual Hamilton convention (i j=k); L(a) and R(a) denote left and right multiplication by a on R^4, so L(a)R(b)q=a q b. The fundamental character is chi_1(q)=2q0. Put

\[
 A=x_{12},\qquad B=x_{13},\qquad C=x_{23},\qquad
 t_j=\begin{cases}4\alpha_1^2&\text{rim }j\text{ active},\\0&\text{inactive},\end{cases}
\]

where j=a,b,c respectively. Thus p_1=1+t_j q0 for that rim, with the inactive choice giving one. Denote the temporal first/second quaternion moments by

\[
 \mu=\alpha_1 e,\qquad
 S=\frac{1-\alpha_2}{4}I+\alpha_2 ee^T .
 \tag{1}
\]

Indeed E q0=alpha_1 and E q0^2=(1+3 alpha_2)/4, by chi_2=4q0^2-1 and the normalized central moment E chi_n=(n+1) alpha_n. Conditional on q0 the vector direction is uniform on S^2, so E q_i^2=(1-alpha_2)/4 for each of the three imaginary coordinates, with cross moments zero.

In D0 the shared frame is g, and the nonshared radial variables are u=n_2, v=n_3, independent of it and each other. Put y_a=Y12, y_b=Y13, y_c=Y23, and define at fixed g and the three magnetic arguments

\[
 a=A\bar y_a\bar g,\qquad b=B\bar y_b\bar g,\qquad
 d=g\bar y_c\bar g,\qquad J_c=L(C)R(d).
\]

The three scalar rim terms are exactly

\[
 \operatorname{Re}(a\bar u)=a^Tu,\qquad
 \operatorname{Re}(b\bar v)=b^Tv,\qquad
 \operatorname{Re}(Cug\bar y_c\bar g\bar v)=v^T J_c u .
\]

In particular the orientation of 23 is C u d on the left of the inverse v; interchanging 2 with 3 there would reverse the input chord as well. No additional site rotation is inserted. The product before integrating u,v is (1+t_a a^T u)(1+t_b b^T v)(1+t_c v^T J_c u). At cap one each of u and v has degree at most two. Independence and (1) give the exact factorized evaluation

\[
 \boxed{H_g(x,Y)=(1+t_a\mu^Ta)(1+t_b\mu^Tb)
       +t_c(\mu+t_b S b)^T J_c(\mu+t_a S a).}                 \tag{2}
\]

The degree-three rim product contributes t_a t_b t_c b^T S J_c S a, including the correlations between the two paths via the third rim. In the second summand of (2), the first moments come from the 23 factor alone, the quadratic terms from combining 23 with one other rim, and the displayed triple product from activating all three. This is an unnormalized polynomial evaluation, so no positivity assumption on p_1 is used.

## 2. The true magnetic mean at fixed shared frame

The magnetic law in radial-tree gauge is the product of three normalized central densities exp(s q0)/z(s). Set beta=beta_1=c_1(s), the first magnetic representation coefficient in the D0 convention. For each y, E y=E ybar=beta e. Crucially (2) is multilinear in the three magnetic variables separately. They are independent in this **single** magnetic mean, so in (2) substitute

\[
                 a\mapsto\beta A\bar g,\quad
                 b\mapsto\beta B\bar g,\quad
                 J_c\mapsto\beta L(C).
\]

The last substitution follows from E(g ybar_c gbar)=beta times the unit quaternion; the input C remains. There is still one shared g in the two other factors. Consequently

\[
 \boxed{m(g)=(1+t_a\beta\mu^T A\bar g)(1+t_b\beta\mu^T B\bar g)
       +t_c\beta(\mu+t_b\beta S B\bar g)^T
                                L(C)(\mu+t_a\beta S A\bar g).} \tag{3}
\]

This formula already gives an efficient exact evaluation for one shared frame. To compute its two moments without a monomial expansion, write m(g)=d_0+ell^T g+g^T Qg with Q real symmetric. Define eta=(1-alpha_2)/4, zeta=alpha_2, alpha=alpha_1. Thus S=eta I+zeta ee^T. Write sym(T)=(T+T^T)/2, identifying the unit quaternions below with real columns. Direct expansion of (3) gives

\[
 \begin{split}
 d_0={}&1+t_c\beta\alpha^2 C_0
       +t_a t_b t_c\beta^3\eta^2\langle B,CA\rangle,\\
 \ell={}&\beta\alpha(t_a A+t_b B)\\
   &+t_a t_c\beta^2\alpha(\eta CA+\zeta C_0 A)
    +t_b t_c\beta^2\alpha(\eta\bar C B+\zeta C_0 B),\\
 Q={}&t_a t_b\beta^2\alpha^2\operatorname{sym}(AB^T)\\
   &+t_a t_b t_c\beta^3\big[
       \eta\zeta\operatorname{sym}(A(\bar C B)^T+B(CA)^T)
              +\zeta^2 C_0\operatorname{sym}(AB^T)\big].
 \end{split}                                                    \tag{4}
\]

For clarity the nontrivial triple cross term in (3) is t_a t_b t_c beta^3 times

\[
 \begin{split}
 \langle S(B\bar g),L(C)S(A\bar g)\rangle
  ={}&\eta^2\langle B,CA\rangle
   +\eta\zeta\big[(A^Tg)((\bar C B)^Tg)
                         +(B^Tg)((CA)^Tg)\big]\\
   &+\zeta^2 C_0(A^Tg)(B^Tg).
 \end{split}                                                    \tag{5}
\]

The first term uses invariance of the quaternion inner product under common right multiplication by gbar. The two linear mixed terms use
< B gbar,C >=< Cbar B,g > and Re(C A gbar)=< C A,g >. These orientations fix the signs in (4). In particular the constant part of (5) is eta^2 Re(C A Bbar), the oriented triangular rim loop, not Re(C B Abar) in general.

## 3. Closed M and Z

With all temporal central moments those of the actual common frame law, (4) immediately gives

\[
 M=d_0+\ell^T\mu+\operatorname{Tr}(QS).
\]

For Z the two full magnetic vectors and the two nonshared-frame pairs are independent, conditional on the same g. Hence Z=E_g m(g)^2, not the same-magnetic second moment V.

Write the coefficients in scalar/vector blocks as

\[
 \ell=(\ell_0,\ell_v),\qquad
 Q=\begin{pmatrix}q_{00}&h^T\\h&D\end{pmatrix},\qquad
 k_0=d_0+\operatorname{Tr}D/3,\quad
 k_1=\ell_0,\quad k_2=q_{00}-\operatorname{Tr}D/3 .
\]

Here D is real symmetric 3 by 3. For q0=x and g_vec=sqrt(1-x^2) n with uniform unit n on S^2, the conditional mean of m is k_0+k_1 x+k_2 x^2. Its fluctuation is sqrt(1-x^2) n dot (ell_v+2xh) plus (1-x^2)(n^T D n-Tr D/3). These terms are uncorrelated by odd parity. Using E n_i n_j=delta_ij/3 and E n_i n_j n_k n_l=(delta_ij delta_kl+delta_ik delta_jl+delta_il delta_jk)/15 gives the exact conditional variance

\[
 \frac{1-x^2}{3}|\ell_v+2xh|^2+
 \frac{2(1-x^2)^2}{15}
           \left(\operatorname{Tr}(D^2)-\frac{(\operatorname{Tr}D)^2}{3}\right).
\]

The scalar moments s_j=E_g g0^j needed here are

\[
 s_0=1,\quad s_1=\alpha_1,\quad s_2=(1+3\alpha_2)/4,\quad
 s_3=(\alpha_1+\alpha_3)/2,\quad
 s_4=(2+9\alpha_2+5\alpha_4)/16 .
\]

The last two follow from chi_3=8q0^3-4q0 and chi_4=16q0^4-12q0^2+1. Explicitly,

\[
 \boxed{M=k_0+k_1s_1+k_2s_2}
\]

and

\[
 \boxed{\begin{split}
 Z={}&k_0^2+2k_0k_1s_1+(k_1^2+2k_0k_2)s_2
                         +2k_1k_2s_3+k_2^2s_4\\
 &+\tfrac13\big[(1-s_2)|\ell_v|^2
           +4(s_1-s_3)\ell_v^T h+4(s_2-s_4)|h|^2\big]\\
 &+\tfrac{2}{15}(1-2s_2+s_4)
                  \big[\operatorname{Tr}(D^2)-(\operatorname{Tr}D)^2/3\big].
 \end{split}}                                                   \tag{6}
\]

All operations in (4),(6) are real rational for rational quaternion inputs and central moment fixtures. The conditional-direction proof of (6) is an algebraic formula for central moments, so it also specializes to the formal coefficient assignments of D0. Those formal assignments are not presumed probability laws.

### Two-rim and central controls

For rim 23 inactive, t_c=0, (3) reduces exactly to

\[
 m(g)=(1+\kappa_a A^Tg)(1+\kappa_b B^Tg),
 \qquad \kappa_j=t_j\beta\alpha.
\]

Thus M=1+alpha(kappa_a A_0+kappa_b B_0)+kappa_a kappa_b A^T S B. With only rim 12 active the M and Z formulas become respectively 1+kappa_a alpha A_0 and 1+2 kappa_a alpha A_0+kappa_a^2 A^T S A. This is consistent with the four-link active-loop electric coefficient alpha_1^4, since t_a=4 alpha_1^2 and kappa_a alpha=4 beta alpha_1^4. When all active magnetic weights are Haar, beta=0, (3) gives identically m(g)=1; hence M=Z=1. When temporal weights are Haar, t_a=t_b=t_c=0, and H_g=1, giving all the registered moment normalizations equal to one.

For another full-rim internal check set A=B=C=1. Then (5) reduces to eta^2+(2 eta zeta+zeta^2)g0^2. This agrees with ||S gbar||^2, since C=1 and A=B, and detects the constant triple term of (4). Simultaneous conjugation of A,B,C acts orthogonally on real quaternion coordinates and commutes with S, fixing e. The coefficients (4) transform covariantly in that one frame, leaving (6) unchanged. Independent chord conjugations are not used.

## 4. Unrotated U and V by a small exact coefficient tensor

The magnetic first moment beta alone cannot be used here: the two replicas have the same Y. Instead form a tensor multilinear in the **augmented** quaternion coordinates ξ(y)=(1,y0,y1,y2,y3)^T, with entry index 0 reserved for the constant and indices 1 through 4 for quaternion components 0 through 3. Put J=diag(1,-1,-1,-1) and for X=A or B define the 4-by-4 orthogonal matrix

\[
 L_X(g)=L(X)R(\bar g)J .
\]

It maps the quaternion column y to X ybar gbar. Let

\[
 \begin{array}{ll}
 a_0(g)=(1,t_a\mu^T L_A(g)),&
 a_1(g)=[\mu\mid t_a S L_A(g)],\\
 b_0(g)=(1,t_b\mu^T L_B(g)),&
 b_1(g)=[\mu\mid t_b S L_B(g)] .
 \end{array}
\]

Here a_0,b_0 are rows of length 5, and a_1,b_1 include one constant column and four quaternion columns. Let e_j denote the real quaternion basis j=0,1,2,3 (e_0=e) and define C_j(g)=L(C)R(g\bar e_j\bar g). Then the magnetic coefficient tensor T(g) of shape 5 by 5 by 5 is

\[
 \begin{split}
 T_{ij0}(g)&=a_{0i}(g)b_{0j}(g),\\
 T_{ij,k+1}(g)&=t_c\,b_{1,\cdot j}(g)^T C_k(g) a_{1,\cdot i}(g),
                                                    \qquad k=0,1,2,3.
 \end{split}                                                       \tag{7}
\]

In components, H_g=sum_ijk T_ijk(g) ξ_i(y_a) ξ_j(y_b) ξ_k(y_c) by (2). The second term has no additional constant slice in the third augmented factor; the scalar part of y_c itself is still the first quaternion coordinate. The coefficient tensor has at most 125 slots, degree at most four in g. Each a/b quaternion coefficient is linear in gbar, each C_k is quadratic, and the highest mixed product is quartic. The radial law has not been truncated. Inactive factors have only the constant slice in their own tensor index.

Write beta_2=c_2(s) and define the augmented magnetic Gram

\[
 \Gamma=\mathbb E[\xi(Y)\xi(Y)^T]=
 \begin{pmatrix}
        1&\beta e^T\\
        \beta e& (1-\beta_2)I/4+\beta_2 ee^T
 \end{pmatrix}.                                                    \tag{8}
\]

For two tensors P,Q define <P,Q>_mag = sum_{i j k i' j' k'} P_ijk Q_i'j'k' Gamma_ii' Gamma_jj' Gamma_kk'. Since the three distinct Y are independent under the true magnetic law, this factorized metric is exact for the shared-magnetic two-replica integrals. It does not make the three factors of H independent with respect to the shared g.

The unrotated moments are consequently

\[
 \boxed{U=\langle\overline T,\overline T\rangle_{\rm mag},
                 \quad \overline T=\mathbb E_g T(g),\qquad
         V=\mathbb E_g\langle T(g),T(g)\rangle_{\rm mag}.}       \tag{9}
\]

In U the independent g,g' allow averaging their complete tensors separately only after each of its three rims has been contracted as in (7). In V one shared g is retained inside the squared tensor. The two nonshared radial variable pairs have already been integrated independently in (2) for each replica, as required by the registration. A contraction averaging g separately for the two terms of V would instead compute U.

To evaluate (9) one may write each T_ijk(g) as a polynomial in the four shared coordinates of degree <=4. Then each averaged coefficient in U uses central moments through degree four, and the products in V use degree <=8. The existing D0 Cartesian moment formula supplies these exact rational integrals; in particular the necessary temporal moment symbols run to alpha_8, even though the physical rims have cap one. No tensor product of magnetic second moments beyond beta_2 is needed. Factorized application of the three 5-by-5 Grams along their respective tensor modes avoids a dense 125-by-125 matrix and automatically handles all off-diagonal mean/variance entries. This is a small exact representation both for rational CPU controls and a prospective modular implementation. It does not assert a numerical agreement or authorize a production run.

One Haar-magnetic unrotated check follows directly from (9) with only rim 12 active. In that case H_g=1+4 alpha_1^3 Re(A Ybar gbar), and averaging g for U gives 1+4 alpha_1^4 Re(A Ybar). The Haar linear term has zero mean and squared norm 1/4. Therefore U=1+4 alpha_1^8 and V=1+4 alpha_1^6, agreeing exactly with the registered fundamental one-rim formulas. A same-frame second replica that reused the nonshared u rather than independently integrating it would not have these powers.

The rotated moments U0,V0 require an additional **common** conjugating quaternion on the second replica's three Y together. They are outside the unrotated (8)--(9) calculation. In particular this metric must not be used with three independently averaged conjugations in their place.

## Status

Derivation only, for the exact cap-one common-frame moment problem. Scope includes all three active rims, all specified inactive subsets, arbitrary allowed input quaternions and both central moment tables. No source from the other D0 readers was used. The registered independent computation and full-rim approximation/tail and uniform configuration enclosure remain separate.
