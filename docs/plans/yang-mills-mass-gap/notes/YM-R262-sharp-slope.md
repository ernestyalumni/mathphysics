# YM-R262 | The next-period exponent for sign quotients

## Result

In the notation of YM-R258, with \(K_m=2\log S_m-\log S_{2m}\) and \(S_j=\mathrm{Tr}(T/\lambda_0)^j\), consider the endpoint feature from \(T^m\) on the opposite pair of the period-\(m\) ring, with covariance \(M_m\). Use
\[
 u_*=1/40,\qquad p_*=1-e^{-u_*},\qquad
 c_*=\operatorname{arcosh}(e^{u_*}),\qquad
 \beta_*=\frac1{c_*\tanh c_*}.
\]
Then
\[
                   20.16<\beta_*<20.17<\frac1{2p_*}.
\]
Even on a finite state space with strictly positive kernels forming a symmetric Markov semigroup at **all** positive real times, a uniform sufficient test
\[
        M_m<C e^{-\beta D}\quad\Longrightarrow\quad K_m<1/20,
           \qquad D=m\log(S_m/S_{m+1})
\]
with fixed \(C>0\) fails for every \(\beta<\beta_*\). A simultaneous sign quotient of independent binary chains gives the example. This rules out the coefficient \(20\) for general positive transfers. The condition \(D/m\to0\) can be imposed, even \(D^2/m\to0\).

For arbitrary simultaneous sign subgroups, varying with the box, the same example with \(c_N\downarrow c_*\) attains the sharp limiting rate under all the hypotheses of Section 3. The proof includes inhomogeneous coordinates, dependent quotient sectors and fixed products of such examples. Sharpness in the entire class of positive transfers remains open.

## Labels

**conjectured**. Independent paper argument for review. This concerns a general transfer inequality. The binary quotients have no asserted realization as Wilson fields. No measurements, formal verification or physical mass gap.

## Evidence

### 1. The simultaneous inversion quotient

Give \(N\) independent signs uniform law and identify \(x\) with \(-x\). Use the pushforward uniform law on the quotient. For \(0<z<1\) set
\[
 W_z(x,y)=\frac12\left(\prod_{i=1}^N(1+z x_i y_i)+
                              \prod_{i=1}^N(1-z x_i y_i)\right),
 \qquad H_N(z)=\frac{(1+z)^N+(1-z)^N}{2}.
\]
The kernel is invariant under the inversion of either endpoint. An orthonormal eigenbasis consists of the even Walsh products \(\prod_{i\in S}x_i\), \(S\) of even size, with eigenvalues \(z^{|S|}\). This follows by expanding both products, and the even characters form an orthonormal basis by lifting to the independent signs. In particular \(W_z W_v=W_{zv}\) in operator notation, and \(W_z\) is a strictly positive pointwise, positive definite symmetric Markov kernel. For \(0<\alpha<1\) take \(T=W_\alpha\), so that \(T^s=W_{\alpha^s}\) for every real \(s>0\). The top eigenvalue is one.

Take \(m=2r\ge4\) and put \(a=\alpha^m\). All one-slice marginals are uniform, \(S_j=H_N(\alpha^j)\), the opposite density is \(W_{\sqrt a}^2/H_N(a)\) using the pointwise square, and the normalized feature kernel is \(F_m=W_a/H_N(a)\). Consequently
\[
 M_m=\frac{\mathbb E[W_{\sqrt a}^2 W_a]-H_N(a)}{H_N(a)^2},
\]
with independent uniform endpoints inside the expectation. Multiplying the three factors and averaging each independent sign gives
\[
 \mathbb E[W_{\sqrt a}^2 W_a]=
   \tfrac18\sum_{\sigma,\tau,\omega=\pm1}
      (1+\sigma\tau a+(\sigma+\tau)\omega a^{3/2})^N .
\]
There are four terms with \(\sigma=-\tau\), and two each with the two remaining values. Thus
\[
           \boxed{\quad M_m=
             \frac{(1+a)^N}{2H_N(a)^2}
             \left[H_N\left(\frac{2a^{3/2}}{1+a}\right)-1\right].\quad}       \tag{1}
\]

### 2. The improved obstruction

Fix \(c>0\). Let \(N\to\infty\), choose even \(m\) with \((\log N)^2=o(m)\), and put \(a=c/N\), \(\alpha=a^{1/m}\) for sufficiently large \(N\). Then
\[
 \begin{split}
 K_m&=2\log H_N(c/N)-\log H_N(c^2/N^2)\longrightarrow2\log\cosh c,\\
 M_m&\sim\frac{e^c c^3}{N\cosh^2 c},\\
 D&=c\tanh c\log(N/c)+o(1).
 \end{split}                                                       \tag{2}
\]
The estimates are uniform in \(c\) on compact subsets of \((0,\infty)\), with the first difference from the limiting cost \(O(1/N)\) there by Taylor expansion of the two powers in \(H_N\). Here the state space has \(2^{N-1}\) points and the trace and covariance use the uniform quotient law. Only invariant functions can be lifted back for averaging against uniform cube measure. For the middle estimate, when \(z=2a^{3/2}/(1+a)\) the leading even term of \(H_N(z)-1\) is \(\binom N2 z^2\sim2c^3/N\) and the sum beginning at degree four is bounded by \((Nz)^4 e^{Nz}\). For the last estimate put \(G_N(v)=\log H_N(v/N)\) and \(h=\log(N/c)\). Then
\(D=m[G_N(c)-G_N(c e^{-h/m})]\).
On compact nonnegative \(v\)-intervals, \(G_N'(v)=\tanh v+O(1/N)\) by expanding \((1\pm v/N)^{N-1}\) and \((1\pm v/N)^N\). The mean value theorem now gives an error \(O_c(h/N+h^2/m)=o(1)\).

For any \(\beta<\beta_*\), choose \(c>c_*\) close enough that \(\beta c\tanh c<1\). Then \(M_m e^{\beta D}\to0\) while \(K_m>1/20\) eventually. The same limits for the ratio \(-\log M_m/D\) arbitrarily close to \(\beta_*\) follow from fixed \(c\downarrow c_*\). One can attain the limiting ratio with \(K_m>1/20\) eventually by taking \(c=c_*+1/\log N\), since the first-line error in (2) is \(O(1/N)\) uniformly near \(c_*\). For a prescribed \(C\) and \(\beta<\beta_*\), the necessary size of \(N\) may depend on both. There is no obstruction here to a dimension-dependent constant. At \(\beta=\beta_*\) one may instead choose \(c_N=c_*+N^{-1/2}\). Then \(K_m>1/20\) eventually by the uniform first-line error, and (2) gives
\[
       M_m e^{\beta_*D}\longrightarrow
                 e^{c_*} c_*^2/\cosh^2 c_*,
\]
since \((\beta_*c_N\tanh c_N-1)\log N\to0\). This only excludes constants strictly above that limit at equality. The formulas hold also in an iterated limit, first \(m\to\infty\) at fixed \(N\) with \(a=c/N\) unchanged, then \(N\to\infty\).

Here are elementary checks on the constant. For \(q=1-e^{-1/20}=\tanh^2 c_*\),
\[
 \frac1{20}-c_*\tanh c_*=
 \sum_{k\ge2}\frac{k-1}{k(2k-1)}q^k .
\]
This uses the series for \(-\log(1-q)\) and \(\sqrt q\,\operatorname{arctanh}\sqrt q\). With \(39/800<q<39/800+1/48000\) from the alternating exponential series, the right side lies between \(q^2/6+2q^3/15\) and \(q^2/[6(1-q)]\). Substituting the rational bounds proves \(20.16<\beta_*<20.17\). The strict inequality \(c_*\tanh c_*>2p_*\) also follows by multiplying by \(\cosh c_*\) and using \(c_*>2\tanh(c_*/2)\).

### 3. General sign quotients with bounded total activity

For each member of a sequence let \(G\) be any subgroup of the sign cube, acting by coordinate multiplication, and identify endpoints independently modulo \(G\). Let \(T\) be the quotient of independent one-coordinate kernels \(1+\alpha_i x_i y_i\), \(0<\alpha_i<1\), obtained by averaging over the group on one endpoint. Invariance of the product under simultaneous sign multiplication implies independent invariance of the quotient kernel. It is strictly positive. The retained Walsh sets are
\[
       {\cal C}=\{S:\ \prod_{i\in S}\chi_i(g)=1\text{ for every }g\in G\},
                 \qquad \chi_i(g)=g_i .
\]
Their eigenvalues are \(\prod_{i\in S}\alpha_i\). This again defines a positive Markov semigroup at every positive real time by taking each \(\alpha_i\) to that power. Let \(a_i=\alpha_i^m,\ a_S=\prod_{i\in S}a_i,\ Y_i=-\log a_i\), and \(Z=S_m=\sum_{S\in{\cal C}}a_S\). Suppose along the sequence
\[
 \max_i a_i\longrightarrow0,\qquad \sum_i a_i\le C_0<\infty,\qquad
  M_m\longrightarrow0,\qquad D/m\longrightarrow0,\qquad
                        \liminf K_m\ge1/20 .
\]
Then
\[
              \boxed{\quad
              \limsup\frac{-\log M_m}{D}\le\beta_* .\quad}          \tag{3}
\]
Here and below \(C_0\) is fixed, and neither the dimension nor the index of the subgroup needs a uniform bound. Fixed tensor products of sign quotients are sign quotients by product subgroups.

#### 3.1. The covariance enforces an energy cost

Put \(L=-\log M_m\). The diagonal of each power is constant. Expanding the opposite density and the feature kernel in Walsh products gives
\[
 M_m=\frac1{Z^2}\sum_{\substack{U,V\in{\cal C}\\ U\ne V}}
          \sqrt{a_U a_V}\,a_{U\mathbin{\triangle}V}
     \ \ge\ \frac2{Z^2}
                 \sum_{\substack{S\in{\cal C}\\S\ne\varnothing}} a_S^{3/2},
                                                                    \tag{4}
\]
where \(\triangle\) denotes symmetric difference. Indeed \(U=V\) gives the independent-slice term \(1/Z\). The two orders pairing each nonempty set with the empty set give the lower bound. In particular \(M_m>0\) eventually, since \(Z\ge e^{K_m/2}\). Also \(Z\le e^{C_0}\).

Use probabilities \(a_S/Z\) on the retained sets. Since \(Z\) is eventually bounded away from one, the nonempty sets have positive total weight and \(D>0\) eventually. Equation (4) together with \(D/m\to0\) implies \(L=o(m)\). In detail, the total probability of nonempty \(S\) with \(\sum_{i\in S}Y_i<L\) is at most \(Z e^{-L/2}/2\), hence there is a fixed positive probability of \(\sum_{i\in S}Y_i\ge L\). But
\[
          e^{-D/m}=\mathbb E_S\exp\!\left(-\frac1m\sum_{i\in S}Y_i\right)
                          \longrightarrow1 ,
\]
forcing \(L/m\to0\).

Split the coordinates into \(F=\{i:\chi_i=1\text{ identically}\}\) and its complement \(J\). Fix \(0<\varepsilon<1\). By (4), the sum of \(a_i\) over \(i\in F\) with \(Y_i<2(1-\varepsilon)L\) is \(O_{C_0}(e^{-\varepsilon L})\), since each singleton is retained. The expected number of these indices in \(S\) is at most that sum, by independence of the free choices in \(F\).

In \(J\), call the indices with \(Y_i<(1-\varepsilon)L\) the set \(B\). Every pair of different indices with the same character is retained. Applying (4) to such pairs in \(B\) bounds the sum of their \(a_i a_j\) by \(O_{C_0}(e^{-\varepsilon L})\). For \(g\) uniform on \(G\), character orthogonality therefore gives
\[
       \mathbb E_g\left(\sum_{i\in B}a_i\chi_i(g)\right)^2=o(1),
\]
since the diagonal sum is at most \(C_0\max a_i\). Write \(P(g)=\prod_i(1+a_i\chi_i(g))\). Expanding the product shows
\[
 Z\,\mathbb E_S|S\cap B|=
 \mathbb E_g\left[P(g)\sum_{i\in B}\frac{a_i\chi_i(g)}{1+a_i\chi_i(g)}\right]=o(1).
\]
For the last bound, \(0<P(g)\le e^{C_0}\) and the sum differs from \(\sum_{i\in B} a_i\chi_i(g)\) by at most \(2\sum_i a_i^2=o(1)\) eventually.

Now count each retained index outside these two exceptional sets with weight two in \(F\) and one in \(J\), writing \(H(S)\) for that count. Then \(\sum_{i\in S}Y_i\ge(1-\varepsilon)L H(S)\). The second moment of \(H(S)\) is bounded by \(4(C_0+C_0^2)e^{C_0}\), by summing over all subsets and using \(Z\ge1\). From \(-\log x\ge1-x\) for \(x>0\) and \(1-e^{-z}\ge z-z^2/2\) for \(z\ge0\), it follows that
\[
   \frac{D}{L}\ge(1-\varepsilon)
       \left(2\mathbb E_S|S\cap F|+\mathbb E_S|S\cap J|\right)-o(1). \tag{5}
\]
The quadratic error is \(O_{C_0}(L/m)\). This calculation does not require a uniform upper bound on individual \(Y_i/m\).

#### 3.2. The character moment bound

Put \(b=\sum_{i\in F}a_i\), \(X(g)=\sum_{i\in J}a_i\chi_i(g)\), \(z=\mathbb E_g e^X\). Then
\[
 \begin{split}
 \log Z&=b+\log z+o(1),\\
 \mathbb E_S|S\cap F|&=b+o(1),\\
 \mathbb E_S|S\cap J|&=\frac{\mathbb E_g X e^X}{z}+o(1).
 \end{split}                                                       \tag{6}
\]
Indeed \(\log P=b+X+O(\sum_i a_i^2)\) uniformly on \(G\), \(Z=\mathbb E_g P(g)\), and the same product expansion for counts as in Section 3.1 applies to \(J\). The free count has mean \(\sum_{i\in F} a_i/(1+a_i)\).

All integer moments of \(X\) are nonnegative, since each monomial has a nonnegative coefficient and character average zero or one. Its first moment vanishes. In particular \(z\ge1\), \(z_e=\mathbb E\cosh X\ge1\) and \(z_o=\mathbb E\sinh X\ge0\). For \(v\ge1\) put
\[
       f(v)=\operatorname{arcosh}(v)\sqrt{v^2-1}.
\]
This function is convex, since \(f'(\cosh c)=1+c\coth c\) is increasing for \(c>0\) by \(\sinh c\cosh c>c\), with limit two at zero. For \(1\le z\le3/2\), Jensen and the odd moments give
\[
 \mathbb E X e^X
     =\mathbb E X\sinh X+\mathbb E X\cosh X
     \ge f(z_e)+3z_o\ge f(z).
\]
The odd series begins in degree three after the vanishing first moment. Also \(f'(\cosh c)\le1+\cosh c\) by \(c\le\sinh c\), which justifies the last comparison since \(z=z_e+z_o\). If \(z>3/2\) the moment series directly gives \(\mathbb E X e^X\ge2(z-1)\), hence \(\mathbb E X e^X/z>2/3\).

For \(v\ge0\) define \(g(v)=f(e^v)e^{-v}=c\tanh c\), where \(v=\log\cosh c,\ c\ge0\). It is increasing and \(g'(v)=1+2c/\sinh(2c)\le2\), with the derivative interpreted by continuity at zero. Thus for \(z\le3/2\),
\[
             2b+\frac{\mathbb E X e^X}{z}
                   \ge2b+g(\log z)\ge g(b+\log z).
\]
For \(z>3/2\) the lower bound \(2/3\) already exceeds \(g(u_*)\). Since \(\log Z\ge K_m/2\), (6) proves that the limit inferior of the parenthesis in (5) is at least \(g(u_*)=1/\beta_*\). Let \(\varepsilon\) decrease to zero to obtain (3). In the simultaneous inversion example \(X\) is the two-valued sign of a fixed magnitude, so the even Jensen step is an equality and the odd contribution vanishes.

## Not done / not checked

GAP: The obstruction uses products and sign quotients. The matching upper rate in Section 3 requires bounded total activity and vanishing largest activity. It is a limsup along each such sequence, with no uniform constant obtained at equality, even within this class. It does not give that upper rate for arbitrary positive transfers. In the regime \(D^2/m\to0\) the universal exponent from YM-R258 leaves an interval from \(\beta_*\) to \(1/(2p_*)\). Indeed for \(\delta=1-e^{-D/m}\) the factor \((1-\delta/p_*)^{m/2}\) is \(e^{-D/(2p_*)+O(D^2/m)}\) at small \(D/m\). Nothing here gives an estimate of the actual Wilson slope or any low-energy projection.

## Resume here

A stronger obstruction would need to leave the sign-quotient class of Section 3 or change the activity regime. A stronger universal implication needs a counterpart to the normalized count and character moment bounds in (5)–(6) without a prescribed decomposition into binary coordinates.
