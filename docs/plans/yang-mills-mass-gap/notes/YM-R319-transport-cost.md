# YM-R319 | Integrating the cubic error without a logarithmic loss

## Result

Use exactly the finite slice and assumptions of YM-R316 (1), with the same locality bounds. Thus \(\mathscr V\) is a translation-invariant linear subspace of real arrays with a fixed number of components and mean zero per component on a four-torus of \(W\) sites, lengths from \(b\) to \(2b\). Write \(D\) for the scalar lattice Laplacian on \(\mathscr V\), \(q=\dim\mathscr V\), \(\mathcal B=\{v:\langle v,Dv\rangle\le e^2\}\) on this subspace, with fixed \(e>0\). The action \(S\) is translation invariant, \(Q=S''(0)\), and \(S''(v)\succeq cD\) on \(\mathcal B\). The local terms have bounded size, incidence and third and fourth derivatives there. Use Lebesgue measure in the ordinary counting metric.

Let \(R(v)\) be any measurable log correction on \(\mathcal B\) with \(|R(v)|\le B\|v\|_2^2\). Set
\[
        G=(2\pi/t)^{q/2}(\det Q)^{-1/2},\qquad
        Z_{\mathcal U}=\int_{\mathcal U}
                       e^{-t(S(v)-S(0))+R(v)}\,dv .
\]
For either \(\mathcal U=\mathcal B\) or \(\mathcal U=\mathcal B\cap\{\|v\|_2\le a\}\) with fixed \(a>0\), and \(t\ge A W\) for a sufficiently large fixed \(A\), we obtain
\[
               \boxed{\quad |\log(Z_{\mathcal U}/G)|
                                     \le C W/t .\quad}             \tag{1}
\]
For the Gaussian \(g_{\mathcal U}\) of precision \(tQ\) conditioned on this same set, and the normalized probability \(\nu_{\mathcal U}\) of the integrand,
\[
                   D_{\rm KL}(g_{\mathcal U}\Vert\nu_{\mathcal U})
                                  \le C W/t .                       \tag{2}
\]
Only the displayed direction of relative entropy is asserted. Both domains are invariant under \(v\mapsto-v\). The constants may depend on \(e,a,B,c\), the number of components and the local bounds. The improvement over YM-R316 (2) is the upper comparison. It pays a squared gradient in the **reference Gaussian**. There the two remaining Gaussian factors of a quadratic coordinate multiply inside a single Fourier convolution with the Green kernel.

## Labels

**conjectured**. Paper argument using triangular rearrangement by successive conditional quantiles, a one-sided transport estimate for the free energy, and Gaussian fourth moments. These are finite-dimensional arguments. No measurement, formal replay or stochastic sampling.

## Evidence

### 1. A transport inequality on the ellipsoid

Write \(E_0(w)=t\langle w,Qw\rangle/2\) and \(V(v)=t(S(v)-S(0))-B\|v\|_2^2\). Use the full ellipsoid \(\mathcal B\) in this section. With \(A\) large, \(V''\succeq\kappa tD\) there for \(\kappa=c/2\), since \(\|D^{-1}\|\le C b^2\) and we impose \(t\ge4BC b^2/c\) as well as the Gaussian probability bound after (5). Write \(G_{\mathcal B}=\int_{\mathcal B}e^{-E_0}\), and let \(\mathbb E_0\) be expectation under its normalized density. Then
\[
 \log\frac{\int_{\mathcal B}e^{-V}}{G_{\mathcal B}}
       \le \mathbb E_0(E_0-V)
          + \frac{1}{2\kappa t}\mathbb E_0
                       \|D^{-1/2}\nabla(E_0-V)\|^2 .                \tag{3}
\]
Gradients use the linear slice throughout.

Here are details of the boundary sign in (3). Take orthonormal coordinates on the slice diagonalizing \(D\). The zero-dimensional case is trivial. In positive dimension map the interior of the ellipsoid to itself by a triangular map \(T\) which sends the first normalized density to the second, the two potentials being \(E_0,V\) in that order. First match the distribution functions of coordinate one. At step \(j\), match the conditional distribution functions in coordinate \(j\), given the previous source coordinates on the left and their images on the right. At each interior prefix the next coordinate lies in an open interval. The conditional densities are strictly positive there and smooth in the interior of the prefix and coordinate variables. Indeed all remaining coordinates can be rescaled by the square root of the remaining quadratic budget to a fixed ellipsoid. For the conditional distribution function one may likewise rescale the next coordinate to \((-1,1)\), with integrable endpoint weight from the remaining dimension. Differentiation on compact interior sets of prefixes then uses bounded derivatives of the original positive densities. Thus \(T\) is smooth in the interior with positive diagonal derivatives. Multiplication of these derivatives gives the ratio of the source density at \(w\) to the target density at \(T(w)\).

Consequently the log ratio on the left of (3) equals
\[
             \mathbb E_0\,[E_0(w)-V(T(w))+\log\det T'(w)] .
\]
Since the Jacobian is triangular with positive diagonal, \(\log\det T'\le {\rm div}(T-{\rm id})\). Also
\[
          \mathbb E_0\,{\rm div}(T-{\rm id})
                \le\mathbb E_0\langle\nabla E_0,T-w\rangle .         \tag{4}
\]
To verify it, integrate first on \(r\mathcal B\), \(0<r<1\), with the same normalized Gaussian density. The exterior unit normal \(n\) at \(w\in\partial(r\mathcal B)\) supports \(\mathcal B\) at \(w/r\). Thus
\(\langle T(w)-w,n\rangle\le(r^{-1}-1)\langle w,n\rangle\).
For normalized density \(\rho_0\), the integral of \(\langle w,n\rangle\rho_0\) on this boundary equals \(\int_{r\mathcal B}(q-\langle w,\nabla E_0\rangle)\rho_0\le q\). The upper bound on the boundary integral thus tends to zero at every fixed finite dimension. The trace \({\rm div}\,T\) is nonnegative, so monotone convergence applies to it, and the other volume terms have limits by boundedness. This proves (4) without assuming boundary differentiability of the transport. Finally use
\[
       V(T)\ge V(w)+\langle\nabla V(w),T-w\rangle
                             +(\kappa t/2)\|D^{1/2}(T-w)\|^2
\]
and maximize the remaining linear minus quadratic expression at each \(w\). This proves (3).

### 2. Reduction to the gradient of the cubic term

Put \(F=S-S(0)-\langle v,Qv\rangle/2\). The linear term vanishes by translation invariance and mean zero. We use the estimates of YM-R316 Sections 1 and 3 for the full Gaussian of precision \(tQ\), denoting expectation there by \(\mathbb E_g\):
\[
 \mathbb E_g\|v\|_2^2+\mathbb E_g\langle v,Dv\rangle\le C W/t,
 \qquad \mathbb E_g |v_\alpha|^{2k}\le C_k t^{-k}                   \tag{5}
\]
for each ambient scalar coordinate \(\alpha\). These follow from \(Q\succeq cD\), \({\rm Tr}\,D^{-1}\le C W\), the bounded diagonal of the extended inverse in dimension four and Gaussian moments. Each domain in the Result therefore has probability at least \(1-CW/t\ge1/2\). Even nonnegative moment bounds can be used under either restriction with a factor two. Symmetry eliminates the cubic Taylor term in the mean of \(F\), and bounded incidence gives a remaining error \(C\sum_\alpha |v_\alpha|^4\). Hence
\[
       |\mathbb E_0(E_0-V)|\le C W/t .
\]
The additional quadratic in \(V\) costs at most \(C b^2 W/t^2\) in the last term of (3), by (5). This is at most \(C W/t\).

Write \(F_3\) for the homogeneous cubic Taylor term on the slice. The bounded fourth derivatives and bounded incidence give
\[
     \|\nabla F-\nabla F_3\|^2
                          \le C\sum_\alpha |v_\alpha|^6
                              \quad(v\in\mathcal B).
\]
Indeed the local gradient errors are bounded by the cubes of the norms of the local restrictions, and orthogonal projection onto the slice can only decrease the norm. Thus
\(t\mathbb E_0\|D^{-1/2}(\nabla F-\nabla F_3)\|^2\le C b^2 W/t^2\).
By positivity we can estimate the remaining cubic-gradient square in the unrestricted Gaussian at the same factor two. It suffices to show
\[
            \mathbb E_g\|D^{-1/2}\nabla F_3(v)\|^2
                              \le C W/t^2 .                          \tag{6}
\]

### 3. Three Green factors

We can write \(F_3\) on the slice as a linear combination of monomials summed over translations:
\[
                \sum_x v_{x,i}v_{x+y,j}v_{x+z,l} .
\]
The sum of the absolute coefficients of this combination is bounded independently of the torus. Indeed the local Taylor terms before averaging have total coefficient norm \(O(W)\) by bounded incidence and local size. Average the polynomial over all \(W\) translations, which does not change the restriction to the slice. Collect each resulting orbit sum by its two offsets. Uniform control does not require the offsets to be small. Taking the derivative of the restriction means projecting the ambient derivative. By the triangle inequality in the Gaussian second norm it is enough to treat an ambient component
\(Y_x=v_{x+y,j}v_{x+z,l}\). Shifts and coinciding entries are both allowed.

Let \(\lambda_k=4\sum_i\sin^2(\pi k_i/N_i)\), \(P(k)=1/\lambda_k\) for \(k\ne0\), and \(P(0)=0\). Use the unitary Fourier transform. The projection onto \(\mathscr V\) is a contraction in each frequency and removes frequency zero. The centered real Gaussian has translation-invariant covariance since \(Q\) commutes with translations on the slice. Therefore
\[
 \mathbb E_g[\widehat v_i(k)\overline{\widehat v_j(l)}]
      ={\bf1}_{k=l}\Sigma_{ij}(k),\qquad
              0\preceq\Sigma(k)\preceq C t^{-1}P(k) I .
\]
In particular \(|\Sigma_{jl}(k)|^2\le\Sigma_{jj}(k)\Sigma_{ll}(k)\). Without conjugation the matching condition is \(k=-l\), by reality. For \(k\ne0\),
\[
       \widehat Y(k)=W^{-1/2}\sum_p c_{k,p}
                          \widehat v_j(p)\widehat v_l(k-p),
                  \qquad |c_{k,p}|=1 .
\]
In the Gaussian fourth moment of its squared modulus the internal pairing in one copy vanishes because \(k\ne0\). The two pairings between copies force the other summation index to be \(p\) or \(k-p\), respectively. These are counted separately even when equal. Thus
\[
       \mathbb E_g|\widehat Y(k)|^2
                 \le \frac C{Wt^2}\sum_p P(p)P(k-p).
\]
The required squared gradient is bounded by the sum with multiplier \(P(k)\). On this finite frequency group
\[
        \sum_{k,p} P(k)P(p)P(k-p)
                         \le \left(\sum_k P(k)^{3/2}\right)^2
                         \le C W^2 .                              \tag{7}
\]
For the first inequality use Hölder with three factors, each the square root of one of the three pair products. Each cubed sum is \((\sum P^{3/2})^2\) by relabeling. For the second use centered frequency shells with at most \(C(1+j)^3\) points at radius \(j\) and \(P(k)^{3/2}\le C b^3/|k|^3\). Their sum is at most \(Cb^4\). This proves (6). In particular the Hessian trace containing \(D^{-2}\) in YM-R316 (7) need not be used in the Gaussian argument.

### 4. Both domains and the entropy direction

Equations (3) and (5)–(7) give the upper bound with \(V\) on the full ellipsoid. Indeed \(Z_{\mathcal U}\le\int_{\mathcal B} e^{-V}\) and \(G_{\mathcal B}\le G\), so this controls either domain and every permitted \(R\). For the lower bound take expectation under the Gaussian conditioned on the desired domain, use \(\log\Pr_g(\mathcal U)\ge -C W/t\) and Jensen on \(\exp[-t F+R]\). The mean exponent has absolute value at most \(C W/t\) by the same symmetry and moment calculation as in Section 2. This proves (1). In fact
\[
 D_{\rm KL}(g_{\mathcal U}\Vert\nu_{\mathcal U})
     =\log(Z_{\mathcal U}/G)-\log\Pr_g(\mathcal U)
                              +\mathbb E_{g_{\mathcal U}}(tF-R),
\]
which gives (2) directly. Smoothness of the measurable correction has not been used.

## Not done / not checked

GAP: the comparison is on a single translation-invariant linear slice with uniform curvature on the indicated domain. The same argument does not cover an unrestricted gauge integral or a position-dependent background. The result says nothing about the derivative of a pressure error, a continuum limit or a mass gap.

## Resume here

Use (1) at each constant background with a uniform lower bound by \(cD\) throughout the ellipsoid, the stated local derivative bounds, and a two-sided log-Jacobian bound with \(B\) independent of the volume. Keep separate estimates for the volume of the remaining backgrounds.
