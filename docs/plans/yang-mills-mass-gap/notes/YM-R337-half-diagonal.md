# YM-R337 | The averaged opposite-slice diagonal at growing half periods

## Result

Let \(T\) have a continuous strictly positive real symmetric kernel on a compact metric space with full-support probability \(\sigma\). Assume it is positive semidefinite on \(L^2(\sigma)\). Write
\[
   \lambda=\|T\|,\quad S_j={\rm Tr}(T/\lambda)^j,\quad
   z_j=\log S_j,\quad K_j=2z_j-z_{2j}.
\]
Use the ordinary periodic law of length \(m=2g\) with integer \(g\ge2\). Denote the opposite states by \(X,Y\), their common marginal by \(\mu\), and their pair density relative to \(\mu\otimes\mu\) by \(q\). The transition \(Q(x,dy)=q(x,y)\mu(dy)\) is the actual regression on this ring. By \(Q^2(x,x)\) we mean the diagonal density relative to \(\mu\). Put
\[
      H_2=\int \log Q^2(x,x)\,d\mu(x)
         =\int\log\!\left(\int q(x,y)^2\,d\mu(y)\right)d\mu(x),
             \qquad \tau=S_g-1,\quad \epsilon=S_{2g}-1 .
\]
With an absolute constant \(C\), the proposed estimate is
\[
 \boxed{\quad \tfrac12 K_{2g}\le z_{2g}\le I(X:Y)\le H_2
              \le C\tau\left(e^{-g/512}+\epsilon^{1/8192}\right).
         \quad}                                                    \tag{1}
\]
The powers are conservative and all logarithms are natural unless a base is indicated. The transfer, alphabet and reference probability may vary with \(g\). In particular \(K_m\to0\) and bounded \(S_{m/2}\) imply \(H_2\to0\) when \(m\to\infty\). In this regime the averaged log diagonal and the thermal defect vanish together. At **each fixed** \(g\ge2\) there are sequences with \(K_{2g}\to0\), bounded \(S_g\) and
\[
                 \liminf H_2\ge\log(1+64^{-2g}/32).               \tag{2}
\]
Since \(z_m\le K_m\le 2z_m\) by nonnegativity and monotonicity of the log trace, \(K_m\to0\) is equivalent to \(\epsilon\to0\). The estimate for growing periods uses the original one-step transfer through its intermediate integer powers. Having only a positive half-period kernel loses this information.

## Labels

**conjectured**. Paper comparison following YM-R324 and YM-R331. Section 1 gives the finite-state obstruction. Sections 2–5 give the upper bound using a scalar holomorphic function and positivity of the earlier transition kernels. No measurement or formal replay.

## Evidence

### 1. A counterexample on a fixed period

Fix \(g\ge2\) and let \(N\to\infty\). Use \(N\) classes each containing \(g+1\) states of levels \(j=0,\ldots,g\). Let \(\rho=N^{-1/g}\) and assign probability
\[
            \pi(i,j)=\frac{\rho^{2j}}{N\sum_{\ell=0}^g\rho^{2\ell}},
                             \qquad 1\le i\le N.
\]
Set \(v=\sqrt\pi\) as a Euclidean unit vector. Let \(R\) be block diagonal, with each block \(\rho\) times the tridiagonal matrix of diagonal \(1/2\) and adjacent entries \(1/8\). Its spectrum lies in \([\rho/4,3\rho/4]\) by the quadratic form bound on adjacent products. Since
\[
            (Rv)_x/v_x\le \rho/2+(1+\rho^2)/8\le3/4,
\]
the matrix
\[
          W=R+\frac{(v-Rv)(v-Rv)^*}{\langle v,v-Rv\rangle}
\]
is strictly positive entrywise, positive definite and satisfies \(Wv=v\). Use \(\sigma=\pi\) and kernel \(T(x,y)=W_{xy}/(v_xv_y)\) relative to \(\pi\). In orthonormal coordinates \(T\) is \(W\). In transition probabilities it is the stochastic matrix \(W_{xy}v_y/v_x\). In particular the norm is one. By the min-max principle on the orthogonal complement of the rank-one update vector, all eigenvalues except the top one are at most \(3\rho/4\). Consequently
\[
         S_g-1\le(g+1)(3/4)^g,\qquad
         S_{2g}-1\le (g+1)(3/4)^{2g}/N .
\]
These imply \(K_{2g}\to0\).

Let \(x,y\) be levels zero and \(g\) of the same class. For a state \(i\) write \(D_i=(W^{2g})_{ii}\), now using a single index for its class and level. The top spectral term and the remainder give
\[
       \pi(i)\le D_i\le\pi(i)+N^{-2},
       \qquad D_x\le2/N,\quad D_y\le2/N^2 .
\]
The path along that class gives \((W^g)_{xy}\ge(\rho/8)^g=8^{-g}/N\) by entrywise positivity. Integrating a ring with two equal arms gives
\[
       \mu(\{i\})=D_i/S_{2g},\qquad
       Q(x,\{y\})=\frac{(W^g)_{xy}^2}{D_x}
                         \ge\frac{64^{-g}}{2N}.
\]
For all sufficiently large \(N\) the latter exceeds \(\mu(\{y\})\) by at least \(64^{-g}/(4N)\). The row identity
\[
         Q^2(x,x)=1+\sum_i
               \frac{(Q(x,\{i\})-\mu(\{i\}))^2}{\mu(\{i\})}
\]
therefore gives the lower bound \(1+64^{-2g}/32\) on every level-zero row. The total \(\mu\)-mass of these rows tends to one, and all remaining logs are nonnegative. This proves (2). The rare last level makes a contribution to the squared density of typical rows even though its probability tends to zero.

### 2. Normalization and a trace-weighted feature measure

For the rest of the note take a general transfer as in the result. The lower bounds in (1) follow from \(z_{4g}\ge0\), the two-slice case of YM-R331 (1), and Jensen under the conditional row probability. For completeness take a positive top eigenfunction \(\phi\) with \(\int\phi^2d\sigma=1\). It exists by compactness and replacing a top Rayleigh maximizer by its absolute value. The eigenvalue equation gives a continuous representative bounded away from zero. Strict positivity implies simplicity since a changing-sign top eigenfunction would strictly gain from taking the absolute value.

Put \(d\pi=\phi^2d\sigma\) and use the stochastic kernel
\[
                     p(x,y)=T(x,y)/(\lambda\phi(x)\phi(y))
\]
relative to \(\pi\), with operator \(P\). It is unitarily equivalent to \(T/\lambda\). Write \(p_j\) for the density of \(P^j\). The opposite pair law is \(p_g(x,y)^2d\pi(x)d\pi(y)/S_{2g}\). The mean log ratio of the conditional law of \(Y\) given \(X\) to \(p_g(X,y)d\pi(y)\) is
\(\mathbb E\log p_g(X,Y)-\mathbb E\log p_{2g}(X,X)\). Hence \(I(X:Y)\) is \(z_{2g}\) plus twice a divergence. The kernel is continuous and all ratios at fixed size are positive.

Let \(\Pi\) project onto constants in \(L^2(\pi)\) and write
\[
 \begin{gathered}
 B=P^g-\Pi,\quad b(x,y)=p_g(x,y)-1,\quad
 u_x=b(x,x),\quad v_x=\int b(x,y)^2d\pi(y),\\
 \int u_xd\pi(x)=\tau,\qquad \int v_xd\pi(x)=\epsilon,\qquad
          0\le B,\qquad\|B\|\le\min(1,\sqrt\epsilon).
 \end{gathered}                                                       \tag{3}
\]
We can assume \(\epsilon>0\) since otherwise the pair is independent.

Use a real orthonormal list \(\psi_j\) of eigenfunctions for the positive nonconstant spectrum of \(P\), with eigenvalues \(\beta_j>0\). Let \(D\) be diagonal with entries \(\beta_j^g\) on the feature space of square-summable sequences on this list. For \(u_x>0\) put
\[
      e_x=u_x^{-1/2}(\beta_j^{g/2}\psi_j(x))_j,\qquad
      c(x,y)=\langle e_x,e_y\rangle,\qquad d\nu(x)=u_xd\pi(x).
\]
The \(e_x\) are unit vectors and \(b(x,y)=\sqrt{u_xu_y}\,c(x,y)\). Values of \(e_x\) at \(u_x=0\) can be set to zero. To justify these identities, pair the two centered rows \(p(x,\cdot)-1,\ p(y,\cdot)-1\) through \(P^{g-2}\), using the identity at \(g=2\). Their coefficients are \(\beta_j\psi_j(x)\) and \(\beta_j\psi_j(y)\) by the continuous eigenfunction representatives. Any null-space part vanishes since \(Pf=0\) almost everywhere implies \(Pf=0\) everywhere by continuity and full support. This also justifies the trace integrals in (3).

Orthonormality and the Gram formula give
\[
 \int e_xe_x^*\,d\nu(x)=D,\qquad
      r_y:=v_y/u_y=\langle e_y,D e_y\rangle
                 =\int c(x,y)^2d\nu(x)\le\sqrt\epsilon .            \tag{4}
\]
Take \(r_y=0\) when \(u_y=0\). We have \(\nu(\text{whole space})=\tau\), and \(r_y>0\) for \(\nu\)-almost every \(y\). The two-state density relative to the actual ring marginal and its squared row norm are
\[
 \begin{aligned}
     d\mu(x)&=\frac{1+v_x}{1+\epsilon}d\pi(x),\qquad
     q(x,y)=\frac{(1+\epsilon)(1+b(x,y))^2}{(1+v_x)(1+v_y)},\\
     Q^2(x,x)&=\frac{1+\epsilon}{(1+v_x)^2}
                     \int\frac{(1+b(x,y))^4}{1+v_y}\,d\pi(y).
 \end{aligned}                                                       \tag{5}
\]

### 3. Isolating the difficult term

Define
\[
      J_x=\int\frac{b(x,y)^4}{1+v_y}\,d\pi(y),\qquad
      \int\frac{J_x}{u_x}d\pi(x)=
      \iint c(x,y)^4\frac{u_y}{1+v_y}\,d\nu(x)d\nu(y)\le\tau.        \tag{6}
\]
The quotient is zero at \(u_x=0\). For the inequality use (4), \(|c|\le1\) and \(r_yu_y=v_y\). In particular \(\int\sqrt{J_x}d\pi(x)\le\tau\) by Cauchy.

Expand (5) and use \(4b^3\le2b^2+2b^4\). The integral of the linear term divided by \(1+v_y\) is bounded in absolute value by \(4\sqrt{\epsilon v_x}\), using \(\int b(x,y)d\pi(y)=0\) and \((v_y/(1+v_y))^2\le v_y\). Dividing by \((1+v_x)^2\) and using \(\log(1+d)\le d\) on the lower-degree errors gives
\[
      H_2\le C\epsilon+
              \int\log\left(1+\frac{3J_x}{(1+v_x)^2}\right)d\mu(x).
                                                                    \tag{7}
\]
Indeed the remaining linear and quadratic errors integrate to at most \(4\epsilon+8\epsilon\), and \(\log(1+\epsilon)\le\epsilon\). The logarithm in (7) is bounded by \(C\sqrt{J_x}/(1+v_x)\). Thus \(H_2\le C\tau\) at all sizes since \(\epsilon\le\tau\).

Fix \(M\ge1\) and \(0<\delta\le1\), and let \(X_*=\{x:u_x\le M\}\). On its complement the square of the logarithm in (7) is at most \(C\sqrt{J_x}/(1+v_x)\), by the scalar bound \(\log^2(1+z^2)\le C z\) for \(z\ge0\). Therefore the cost of that complement is at most \(C\sqrt{\tau(\tau/M+\epsilon)}\) by Cauchy and (5). On \(X_*\) bound the logarithm by its argument less one. The cost is at most \(3M\int_{X_*}(J_x/u_x)d\pi(x)\). In (6) the part \(v_y<\delta\) costs at most \(\delta\tau\) before this factor. For the rest, \(u_y/(1+v_y)\le1/r_y\). Consequently
\[
 \begin{aligned}
    H_2&\le C\left(\epsilon+\sqrt{\tau(\tau/M+\epsilon)}
                                      +M\delta\tau+M I_*\right),\\
    I_*&=\int_{v_y\ge\delta}\int_{X_*}
                  c(x,y)^4\,d\nu(x)\frac{d\nu(y)}{r_y}.
 \end{aligned}                                                       \tag{8}
\]
The remaining cost involves the fourth power of the feature correlation even when \(x\) has bounded diagonal \(u_x\). A small total \(\epsilon\) alone has not removed it.

### 4. A scalar analytic comparison at intermediate powers

Use dyadic \(r=2^{-j}\), \(j\ge0\), and set
\[
       Y_r=\{y:v_y\ge\delta,\quad r/2<r_y\le r\}.
\]
Only finitely many \(Y_r\) are nonempty at fixed size since \(u\) is bounded. In each such bin \(r\le2\sqrt\epsilon\) and \(u_y\ge\delta/r\). Let \(E_r\) be the spectral projection of \(D\) onto \([\delta r,r/\delta]\). Put \(c_r(x,y)=\langle e_x,E_r e_y\rangle\). With \(0\le{\rm Re}\,z\le3/2\) set
\[
 \begin{aligned}
   f_r(x)&=\sqrt{u_x}\, e_x\otimes E_r e_x\otimes E_r e_x,\\
   F(z)&=\sum_r r^{-z}
        \left\langle{\bf1}_{X_*} f_r,\,
          (B^z\otimes I){\bf1}_{Y_r} f_r\right\rangle .
 \end{aligned}                                                       \tag{9}
\]
The inner product is in square-integrable tensor-valued functions for \(\pi\), linear in the second argument. In \(B^z\) use the real logarithm of each positive eigenvalue and set the null-space multiplier to zero even on the imaginary axis. Each summand is bounded on the closed strip at fixed size, continuous there and analytic inside by spectral expansion. The series of scalar spectral coefficients is absolutely summable by Cauchy, including the tensor multiplicity. The tensor powers ensure appropriate bounds at **both** edges of the strip.

At \(z=1\), using the kernel \(b\) gives
\[
         F(1)=\sum_r r^{-1}\int_{Y_r}\int_{X_*}
                         c(x,y)^2 c_r(x,y)^2\,d\nu(x)d\nu(y)\ge0 .
\]
For \(y\in Y_r\), decompose \(c=c_r+c_{\rm low}+c_{\rm high}\) by the three spectral intervals. By (4),
\[
  \int c_{\rm low}(x,y)^2d\nu(x)\le\delta r,\qquad
     |c_{\rm high}(x,y)|^2
       \le\|{\bf1}_{D>r/\delta}e_y\|^2\le\delta r_y/r\le\delta .
\]
Apply \(c^2\le3(c_r^2+c_{\rm low}^2+c_{\rm high}^2)\) to one factor in \(c^4\) in (8). The low part costs at most \(6\delta\) after division by \(r_y\), using \(|c|\le1\). The high part costs at most \(3\delta\) using (4). Therefore
\[
                       I_*\le6 F(1)+9\delta\tau.                   \tag{10}
\]

On \({\rm Re}\,z=0\) we have \(\|B^z\|\le1\). The bands of positive eigenvalues overlap at most \(2+2\log_2(1/\delta)\) times. Consequently
\[
   \sum_r\|{\bf1}_{X_*} f_r\|_2^2
        \le\int\sum_r\|E_re_x\|^2d\nu(x)
        \le (2+2\log_2(1/\delta))\tau,\qquad
   \sum_r\|{\bf1}_{Y_r} f_r\|_2^2\le\tau
\]
by disjointness in the second bound. Cauchy in (9) gives \(|F(z)|\le C\sqrt{1+\log(1/\delta)}\,\tau\).

On \({\rm Re}\,z=3/2\) the spectral kernel of \(B^z\) is
\[
                  \sqrt{u_xu_y}\,\langle e_x,D^{z-1}e_y\rangle .
\]
The formula follows by expanding in \(\psi_j\), with absolute convergence by Cauchy. After division by \(\sqrt{u_xu_y}\) its magnitude is at most \(\|D^{z-1}e_y\|=\sqrt{r_y}\). In each summand of (9) the tensor inner product contributes \(c\,c_r^2\) in the \(\nu\)-integral. Since \(\int |c_r|^2 d\nu(x)\le r_y\) by (4), that summand has magnitude at most
\[
                         r^{-3/2}\int_{Y_r}r_y^{3/2}d\nu(y)
                               \le\nu(Y_r).
\]
The three-lines bound now gives
\[
          |F(z)|\le C\sqrt{1+\log(1/\delta)}\,\tau
                         \quad (0\le{\rm Re}\,z\le3/2).             \tag{11}
\]
This use of the strip maximum principle also follows by multiplying \(F\) by \(e^{\eta z^2}\), taking expanding rectangles and then letting \(\eta\downarrow0\).

At a real grid point \(z=j/g\), \(1\le j\le g\), the spectral power \(B^z\) is exactly \(P^j-\Pi\). The integral of \(|p_j(x,y)-1|\) in \(x\) against \(\pi\) is at most two by positivity and the Markov property. This gives a different estimate. In the integral in (9) relative to \(\pi\otimes\pi\), bound \(|c\,c_r^2|\le1\), \(\sqrt{u_x}\le\sqrt M\), and use \(\sqrt{u_y}d\pi(y)\le\sqrt{r/\delta}\,d\nu(y)\) on \(Y_r\). Thus
\[
     |F(j/g)|\le 2\sqrt{M/\delta}
                     \sum_r r^{1/2-j/g}\nu(Y_r).
\]
In particular, for \(0<\epsilon\le1/4\),
\[
       |F(j/g)|\le C\tau\sqrt{M/\delta}\,\epsilon^{1/16}
                              \qquad(1/4\le j/g\le3/8).            \tag{12}
\]
This is where we need the earlier powers. For bounded \(\tau\), fixed \(M,\delta\) and \(\epsilon\to0\), the grid becomes dense in this interior interval as \(g\to\infty\). Any locally uniform subsequential limit in (11) then vanishes by (12) and analyticity. This already gives \(F(1)\to0\) by compactness of bounded analytic functions on smaller domains. Taking \(\delta\downarrow0\) and then \(M\to\infty\) in (8)–(10) proves the qualitative result.

### 5. An explicit interpolation bound

For completeness map the open strip in (11) to the unit disk by
\[
                    w=\tan\big(\pi(z-3/4)/3\big).
\]
This sends \(z=1\) to \(w_*=2-\sqrt3\), and \(z\in[1/4,3/8]\) to a real interval in \([-1/\sqrt3,0]\). For every such image \(w_i\),
\[
                 \left|\frac{w_*-w_i}{1-w_i w_*}\right|\le3/4 .
\]
The maximum on this larger interval occurs at \(-1/\sqrt3\).

Take an integer \(1\le n\le g/16\) and round each
\(1/4+(2i-1)/(16n)\), \(1\le i\le n\), upward to the grid of spacing \(1/g\). All nodes stay in \([1/4,3/8]\). Their images \(w_i\) satisfy
\(|w_i-w_j|\ge|i-j|/(16n)\) by the grid spacing error and the derivative of the tangent map. Regard \(F\) as a function on the disk. Its interpolation polynomial on these nodes has sup norm there at most \(512^n\max_i|F(z_i)|\), where \(z_i\) denotes the rounded node. Indeed the sum of the absolute Lagrange factors is at most
\[
                  \sum_{i=1}^n
               \frac{(32n)^{n-1}}{(i-1)!(n-i)!}
                  =\frac{(64n)^{n-1}}{(n-1)!}\le512^n .
\]
For \(n\ge2\) use \((n-1)!\ge((n-1)/e)^{n-1}\). Subtract the polynomial. The difference vanishes at the \(w_i\), so its value at \(w_*\) is bounded by \((3/4)^n\) times its sup norm. This follows by successively dividing by the factors \((w-w_i)/(1-w_iw)\) and applying the maximum principle on disks of radii tending to one. Thus (11)–(12) give
\[
     F(1)\le C\tau\left[
             (3/4)^n\sqrt{1+\log(1/\delta)}
                +512^n\sqrt{M/\delta}\,\epsilon^{1/16}\right].
                                                                    \tag{13}
\]
Here \(F(1)\) again uses the strip argument \(z=1\).

For \(0<\epsilon\le1/4\) choose
\[
       n=\left\lfloor\min\{g/16,\log(1/\epsilon)/256\}\right\rfloor ,
       \qquad M=e^{n/16},\qquad\delta=e^{-n/8}.
\]
If \(n\ge1\), insert (13) into (8)–(10). We have \(\tau\ge\sqrt\epsilon\), so \(\sqrt{\tau\epsilon}\le\tau\epsilon^{1/4}\). The factors \(M^{-1/2}, M\delta\) and \(M(3/4)^n\sqrt{1+\log(1/\delta)}\) are each at most \(Ce^{-n/32}\). For the last term,
\[
     512^n M^{3/2}\delta^{-1/2}\epsilon^{1/16}
                          \le e^{7n}\epsilon^{1/16}
                          \le \epsilon^{9/256}.
\]
Consequently \(H_2\le C\tau(e^{-n/32}+\epsilon^{9/256})\), giving (1) after removing the floor. If \(n=0\) or \(\epsilon>1/4\), use \(H_2\le C\tau\) from (7) since at least one of the factors in parentheses in (1) is then bounded below by an absolute positive number.

## Not done / not checked

GAP: Bounded \(S_g\) is an additional thermal premise when applying the equivalence to a sequence of Wilson rings. No such bound, or smallness of the opposite-slice information cost itself, is obtained here for the physical sequence. The constants are not designed for a numerical threshold. The fixed-period obstruction uses finite-state transfers. There is no continuum or mass-gap claim.

## Resume here

First check the distinction between transition probabilities and densities relative to \(\mu\) in Section 1. For the growing-period proof verify the trace measure in (4) and (6), the spectral overlap and two strip bounds in (9)–(11), and the exact identity \(B^{j/g}=P^j-\Pi\). The qualitative result through Section 4 can be reviewed independently of the numerical exponents in Section 5.
