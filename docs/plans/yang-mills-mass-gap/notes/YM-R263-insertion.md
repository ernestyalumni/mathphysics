# YM-R263 | A local Wilson insertion and the response to changing the period

## Result

Take the unconditioned fundamental \(SU(2)\) Wilson field, spatial sides \(2m\), \(V=(2m)^3\) spatial sites and even time length \(m\ge4\). Use \(t>0\) and impose the common bound in Section 4 when invoking its constant. Keep the spatial box and coupling \(t\) fixed throughout each comparison. With projected transfer \(T\), top eigenvalue \(\lambda_0\), \(Z_j={\rm Tr}\,T^j\) and \(S_j=Z_j/\lambda_0^j\), put
\[
               D=m\log(S_m/S_{m+1}),\qquad
               K_j=2\log Z_j-\log Z_{2j}.
\]
Two kinds of information suffice for bounds on these quantities.

* An ordinary-ring experiment chooses period \(n\) or \(n+2h\) by a fair bit and reveals just two opposite spatial slices. Denote the mutual information in nats by \(I(n,h)\).
* In a local deformation of an \(n\)-ring put \(h\) consecutive insertions in each half, in mirror positions. A price \(S\) in one half is the sum of \(hV\) bounded local magnetic and electric differences, with the factor \(t\) included. Let \(X,Y\) be the two ordinary slices bounding that half. At deformation parameter \(s\) write
\[
       C_s={\rm Var}_s(\mathbb E_s[S\mid X,Y]),\qquad
       R(n,h)=\int_0^1\frac{C_s}{{\rm Var}_s S+C_s}\,ds ,
\]
with a zero ratio for zero denominator. This tests one scalar conditional mean. The estimates below also give a one-bit interpretation of its normalization.

Here are two direct tests for the trace. For \(q=m,2m,4m,\ldots\) let
\[
                J=\sum_q\left(2I(q,q)+I(2q,q)\right).
\]
Then
\[
       \boxed{\qquad 2J\le K_m,\qquad
                     K_m\le-2\log(1-2J)\quad(2J<1).\qquad}         \tag{1}
\]
In particular \(J<(1-e^{-1/40})/2\) suffices for \(K_m<1/20\). For the local test take \(m\) divisible by eight and use \(h=q/4\),
\(n=q+i h\) or \(2q+i h\) for \(0\le i\le6\). For any \(\gamma>0,\ 0<A\le1\), the implication is
\[
 \boxed{\quad
 R(n,h)\le\frac{A}{C nV}\left(\frac m n\right)^\gamma
       \text{ on these inputs}
       \quad\Longrightarrow\quad
 K_m\le \frac{20 A}{1-2^{-\gamma}} .\quad}                         \tag{2}
\]
The constant \(C\) uses only a uniform **ordinary** plaquette estimate and an elementary one-link integral, given in Section 4. No such plaquette estimate for the deformed ensembles is assumed. The extra decay in \(m/n\) pays for the long time periods at the same spatial size.

For the one-step slope \(D\) we give a finite list of periods, with no top eigenvalue in the test. For example, \(R(n,h)\le Ah/(C n^2 V)\) on the list in Section 5 gives \(D\le13A+\eta\) for any prescribed \(\eta>0\), taking a power of two \(H\ge\max(4,2\sqrt A)\), \(m\ge2H\) and the dyadic stopping period \(Q\ge\max(2,24mtV/\eta)\) there. There is no need for decay of \(A\) in the physical multiplier in this last statement. A slope bound by itself does not prove a trace bound. YM-R258 combines it with a projected observable on the actual field.

## Labels

**conjectured**. Paper argument for independent review. Uses the positive transfer of YM-R215, the ordinary face estimate of YM-R174 and the relative slope problem of YM-R258. The mirrored Gram method is related to YM-R155. Here the variation inserts extra time layers at fixed bare coupling. No measurements or formal replay. The conditional response and length-bit estimates in the physical regime remain open.

## Evidence

### 1. A fair length bit on ordinary rings

Write \(f(n)=\log Z_n\) and
\[
            B(n,h)=f(n)-2f(n+h)+f(n+2h)\ge0 .
\]
Here \(n\ge4\) is even and \(h\ge1\) is an integer. Nonnegativity follows by Cauchy–Schwarz on powers of the nonnegative transfer spectrum. For the length-bit experiment the two probability densities on slice pairs against product Haar are
\[
          p_0(x,y)=T^{n/2}(x,y)^2/Z_n,\qquad
          p_1(x,y)=T^{n/2+h}(x,y)^2/Z_{n+2h}.
\]
The powers have positive kernels. Thus the square roots have a fixed positive sign and
\[
             {\cal A}=\int\sqrt{p_0p_1}
                   =\frac{Z_{n+h}}{\sqrt{Z_n Z_{n+2h}}}
                   =e^{-B(n,h)/2}.                                \tag{3}
\]
These laws include all spatial center sectors, with site gauges projected as in the Wilson transfer.

For completeness let \(\nu\) be the midpoint law with density \((p_0+p_1)/2\), and \(a=(p_0-p_1)/(p_0+p_1)\). Then
\[
       I(n,h)=\mathbb E_\nu k(a),\quad
       k(a)=\frac{(1+a)\log(1+a)+(1-a)\log(1-a)}2,\qquad
       1-{\cal A}=\mathbb E_\nu(1-\sqrt{1-a^2}).
\]
The even functions extend continuously to \(\pm1\). For \(0\le a<1\),
\(k'(a)=\operatorname{arctanh}a\) lies between \(a\) and \(a/\sqrt{1-a^2}\) by comparing their derivatives from zero. Consequently
\[
          \tfrac12(1-\sqrt{1-a^2})\le a^2/2
                        \le k(a)\le 1-\sqrt{1-a^2}.
\]
In particular
\[
                  I(n,h)\le1-e^{-B(n,h)/2}\le2I(n,h).              \tag{4}
\]
One can strengthen the right inequality of (4) to \(1-e^{-B/2}\le I/\log 2\). Indeed the difference \(k(a)-(\log2)(1-\sqrt{1-a^2})\) vanishes at 0 and 1. At \(a=\tanh u,\ u>0\) its derivative in \(a\) has the sign of \(u/\sinh u-\log2\), decreasing through zero once. The difference is therefore nonnegative. The weaker constant in (4) suffices below.

If \(I(n,h)\le1/4\), this gives \(B(n,h)\le8I(n,h)\), by \(-\log(1-x)\le x/(1-x)\). The experiment requires ordinary normalized rings only. Computing the information can itself be difficult.

### 2. A local path with a normalized endpoint

Use positive plaquette price \(c_p=1-\operatorname{ReTr}(U_p)/2\) in \([0,2]\) and face factor \(e^{-t c_p}\). For a spatial layer \(x\) write \(P(x)\) for its sum of magnetic prices. For temporal links \(u\) between \(x\) and \(y\), write \(E(x,u,y)\) for the sum of the three electric prices per spatial site. In quaternion coordinates this is the sum over spatial links \(e\) of
\(1-x_e\cdot(u\cdot y)_e\), where \(u\) acts as a site rotation on \(y\). Define \(a(x)=e^{-tP(x)/2}\). Thus
\[
             T(x,y)=a(x)a(y)\int e^{-t E(x,u,y)}\,du .
\]
All link measures are probability Haar. This kernel is symmetric, strictly positive and positive semidefinite by the tensor exponential series and the commuting site-gauge projection before conjugation by \(a\).

Replace a marked crossing \(x,y\) by one additional spatial layer \(z\) and two temporal layers \(u,v\). Use the kernel
\[
 \begin{split}
 L_s(x,y)=a(x)a(y)\int\exp\big\{-t\big[&
 E(x,u,z)+(1-s)E(x,uv,y)\\
                   &+s(E(z,v,y)+P(z))\big]\big\}\,du\,dv\,dz ,
                      \quad 0\le s\le1 .
 \end{split}                                                       \tag{5}
\]
Here \(uv\) is sitewise composition of the temporal links. The direct price uses a temporal rectangle of width two in the enlarged graph. All prices are local and gauge invariant. The step is oriented. In the other half the orientation will be reversed. In particular no symmetry or operator positivity of \(L_s\) for intermediate \(s\) is required.

Put \(j(t)=\int_{SU(2)} e^{-t(1-\operatorname{ReTr}g/2)}dg\). At \(s=0\) change variables to \(w=uv\) and \(\widetilde z=u\cdot z\). These Haar changes separate \(u\) and give independent \(\widetilde z_e\) around \(x_e\) at coupling \(t\). At \(s=1\) the new magnetic weight joins two ordinary half weights. Thus exactly
\[
                      L_0=j(t)^{3V}T,\qquad L_1=T^2 .
\]
The scalar at zero will cancel. The fixed first electric term in (5) keeps the extra links coupled even at zero.

Let \(P_b,E_b\) denote the corresponding local sums of three prices based at a spatial site \(b\). The derivative of the negative log of the integrand per site is
\[
 d_b=t\left(P_b(z)+E_b(z,v,y)-E_b(x,uv,y)\right)\in[-6t,12t].
                                                                    \tag{6}
\]
The direct rectangle enters with a minus sign. The derivative of the log weight is \(-d_b\).

### 3. The conditional derivative on two distant slices

Assume \(h\le n/4\). Set \(l=\lfloor(n/2-h)/2\rfloor\) and \(k=n/2-h-l\). For the first half use the kernel
\[
                        U_s=T^l L_s^h T^k .
\]
The second half uses \(U_s^*\), so the joint normalization is the squared Hilbert–Schmidt norm \(\|U_s\|_{\rm HS}^2\). On both halves count marks in the orientation from the slice \(X\) at the first boundary to the slice \(Y\) at the second. Equivalently the backward half has inverted time links in these coordinates. Both halves have \(l,k\) ordinary steps between the marked band and its bounding slices, respectively. The smaller distance is at least \(\lfloor n/8\rfloor\).

Let \(S\) be the sum of (6) over all \(hV\) site and slot indices in the first half, and \(S'\) its mirror. Under the normalized law at common parameter \(s\), the two halves are conditionally independent with identical conditional distributions given \(X,Y\). Indeed their internal links are disjoint and every factor belongs to one half after assigning the ordinary spatial half weights. The direct rectangle stays inside its marked crossing. In particular
\[
     C_s={\rm Cov}_s(S,S')={\rm Var}_s(\mathbb E_s[S\mid X,Y])\ge0.
                                                                    \tag{7}
\]
There is no pointwise sign asserted for covariances of distinct individual plaquettes.

Set \(u_s=U_s/\|U_s\|_{\rm HS}\). Its positive kernel is the square root of the density of \(X,Y\). Differentiating with endpoints fixed gives
\[
       \partial_s\log U_s(X,Y)=-\mathbb E_s[S\mid X,Y],\qquad
       \partial_s\log\|U_s\|_{\rm HS}=-\mathbb E_s S,\qquad
       \|\partial_s u_s\|_{\rm HS}^2=C_s .
\]
Bounded prices at each finite input justify all differentiations. The endpoints of \(u_s\) are the square roots in (3), since the positive factor \(j(t)^{3Vh}\) cancels. Put \({\cal L}(n,h)=\int_0^1\sqrt{C_s}\,ds\). Then the chord is at most the length, so
\[
             2(1-e^{-B(n,h)/2})\le{\cal L}(n,h)^2,\qquad
             B(n,h)\le 2{\cal L}(n,h)^2
                         \quad\text{if }{\cal L}(n,h)^2\le1.        \tag{8}
\]
The second inequality again uses \(-\log(1-x)\le x/(1-x)\). In fact \(B\le{\cal L}^2/(1-{\cal L}^2/2)\) in the same range, giving \(B\le(8/7){\cal L}^2\) when \({\cal L}^2\le1/4\). In the opposite direction \(B(n,h)\ge0\) is automatic. One can also mark the halves with different parameters \(s,v\). Their normalization is \(\langle U_s,U_v\rangle_{\rm HS}\), so the mixed derivative of its log is \({\rm Cov}_{s,v}(S,S')\). Integrating over the unit square gives exactly \(B(n,h)\). The diagonal construction (8) needs only identical parameters.

In the tested conditional mean one can first take the interior conditional expectation of \(S\) given any larger set of coordinates containing \(X,Y\), by the tower property. Adding any correction that depends only on that half and has zero conditional expectation given \(X,Y\) preserves (7) for the mirrored marks. For example a weighted divergence in a strictly interior Haar link integrates to zero by integration by parts with the full local Gibbs weight. The variance normalization in the next section is for the original derivative mark.

There is a one-bit interpretation of the ratio defining \(R(n,h)\). At fixed \(s\) let a bit have conditional probability \((1+\epsilon(S-\mathbb E_s S))/2\) of one given the full field. It is fair, and this is valid for all sufficiently small positive \(\epsilon\) at fixed finite inputs. Its information about the full field is \(\mathbb E_s k(\epsilon(S-\mathbb E_s S))\) and the information about the boundaries uses the conditional mean in the same formula. Since \(k(z)=z^2/2+O(z^4)\) at zero, the ratio of the latter information to the **sum** of both tends to \(C_s/({\rm Var}_s S+C_s)\) when the denominator is positive. This is a test of the transmission of the specified price, with no supremum over other observables.

### 4. Paying for the ordinary price variance

Here is the exact ordinary plaquette hypothesis. On the two periodic Wilson rings of periods \(n\) and \(n+2h\) at the same spatial size and \(t\), suppose
\[
       t\,\mathbb E c_p\le C_P
          \qquad\text{for every positive plaquette }p.             \tag{9}
\]
For uniform conclusions use a common \(C_P\) for all such inputs. At \(t\ge1\), periods at least three and \((\log t)/(2m)\le A_0\), YM-R174 (4) gives (9) with \(C_P=2C_{1/2,A_0}\). Indeed the quaternion real part there equals the fundamental real trace divided by two. Use a single face at exponential parameter \(1/2\) and Jensen. For \(0<t<1\) take \(C_P=2\) by the deterministic price bound. In the volume estimate of that note one can take any fixed spatial direction of length \(2m\) as the direction in which the seam is dropped. Thus this bound works also for arbitrarily long time periods at the given spatial size. It covers \(t\sim a_0\log M,\ m=LM\) at fixed \(L\) on fine meshes. No estimate of this type for the intermediate weights in (5) is used.

Write \(\alpha=\mathbb E_t(\operatorname{ReTr}g/2)\) for one link with density \(e^{-t(1-\operatorname{ReTr}g/2)}/j(t)\). Then \(0\le\alpha<1\) by symmetry before tilting. One can take \(C_J=3/2\) in \(t(1-\alpha)\le C_J\) for every \(t>0\). In fact \(w=1-\operatorname{ReTr}g/2\) has density proportional to \(e^{-tw}w^{1/2}(2-w)^{1/2}\) on \([0,2]\) by the sphere area formula. Integrate the derivative of \(e^{-tw}w^{3/2}(2-w)^{1/2}\) over this interval. Both endpoint terms vanish and the integrable square root derivative yields
\[
               t\,\mathbb E_t w
                    =\tfrac32-\tfrac12\mathbb E_t[w/(2-w)]
                    \le\tfrac32 .
\]

At \(s=0\), condition on the original Wilson field including \(w=uv\). Each \(\widetilde z_e\) has quaternion mean \(\alpha x_e\), and distinct links in a magnetic face are independent under this extra conditional draw. Inversion of a unit quaternion is linear conjugation. Thus the conditional mean of (6) is
\[
       t\left[3(1-\alpha^4)+3(1-\alpha)
                     +\alpha^4 P_b(x)-(1-\alpha)E_b(x,w,y)\right]. \tag{10}
\]
In particular the electric term left after centering has a small **negative** coefficient relative to \(t\). At a flat old configuration with both old prices zero the conditional mean is nonnegative, coming from the added link fluctuations. The estimate \(\mathbb E_0 d_b\le 15 C_J+3C_P\) follows from (9). At \(s=1\) discard the two nonnegative prices in (6) to get a lower bound. Each direct rectangle price is at most twice the sum of the two electric plaquette prices, by the triangle inequality on unit quaternions and the identity \(1-x\cdot y=|x-y|^2/2\). Therefore \(\mathbb E_1 d_b\ge-12C_P\).

Differentiate the first-half mean in the joint law. The mark \(S\) is independent of \(s\) as a function of the field and the log-weight derivative is \(-S-S'\). This gives the exact sign and an integrated estimate
\[
 \begin{split}
 -\partial_s\mathbb E_s S&={\rm Var}_s S+C_s,\\
 \int_0^1({\rm Var}_s S+C_s)\,ds
        &=\mathbb E_0 S-\mathbb E_1 S\le C h V,\qquad
                C=15(C_J+C_P),\\
 {\cal L}(n,h)^2&\le C hV R(n,h).
 \end{split}                                                       \tag{11}
\]
The last step is Cauchy–Schwarz, including the zero-variance case. This bounds the integrated variance of the whole insertion by a constant per marked site. It leaves the squared conditional mean in (7) to be controlled. In particular an order-one bound on the variance fraction does not suffice at physical sizes.

### 5. Moving secants for an adjacent-step bound

Keep the transfer fixed. Let \(d_{n,q}=(f(n)-f(n+q))/q\) and \(\bar d_{n,q}=d_{n,q}+\log\lambda_0\), so that \(\bar d_{n,q}=(\log S_n-\log S_{n+q})/q\ge0\) and \(D=m\bar d_{m,1}\). Two exact identities are
\[
 \begin{split}
 \bar d_{m,1}-\bar d_{m,2}&= B(m,1)/2,\\
 \bar d_{n,q}-\bar d_{n+q,2q}
           &=\frac{2B(n,q)+B(n+q,q)}{2q}.
 \end{split}                                                       \tag{12}
\]
The numerator of the second line is \(2f(n)-3f(n+q)+f(n+3q)\). Put \(n_q=m+q-2\) for \(q=2,4,8,\ldots\). Since \(n_{2q}=n_q+q\), for any power of two \(Q\ge2\),
\[
  D=\frac m2 B(m,1)
     +m\sum_{2\le q<Q}\frac{2B(n_q,q)+B(n_q+q,q)}{2q}
     +m\bar d_{n_Q,Q},                                             \tag{13}
\]
where the sum is dyadic. The kernel bounds \(e^{-12tV}\le T(x,y)\le1\) follow by counting the three magnetic and three electric prices per site, with the magnetic halves combined. Hence \(\lambda_0\ge e^{-12tV}\) by the constant trial function, and \(Z_2\le1\). The last term in (13) lies between zero and \(24mtV/Q\), by \(S_{n_Q}\le S_2\). For tolerance \(\eta>0\) choose the least power of two \(Q\ge\max(2,24mtV/\eta)\). This needs no estimate of the ground state or its eigenvalue as an input.

Here is the finite test list. Take a power of two \(H\ge4\) with \(m\ge2H\). Include \((m,1)\). For each term \(B(n,q)\) in the sum in (13), with \(n=n_q\) or \(n_q+q\), put
\[
          h=\max(2,q/H),\qquad d=q/h .
\]
Both \(h\) and \(d\) are integers, \(h\) is even, \(d\le H\), and \(h/n\le1/H\) since \(n\ge\max(m,q)\). Include \((n+i h,h)\) for \(0\le i\le2d-2\). Indeed
\[
                 B(n,q)=\sum_{i,j=0}^{d-1} B(n+(i+j)h,h)           \tag{14}
\]
by applying the telescoping first difference twice. Every listed first argument is even, at least \(m\), and the second argument is at most one quarter of it. There are at most \(1+4H\log_2 Q\) inputs, each with a scalar bit test or a one-dimensional integral over the deformation parameter.

Suppose for \(0<\theta\le1\) and \(A>0\) that on this list
\[
       R(n,h)\le\frac{A}{C nV}(h/n)^\theta,\qquad
                H\ge\max(4,(4A)^{1/(1+\theta)}).                   \tag{15}
\]
By (11), \({\cal L}^2\le A(h/n)^{1+\theta}\le1/4\). Thus (8) and (14) give
\[
            B(n,q)\le2 A H^{1-\theta}(q/n)^{1+\theta}
\]
for the terms in the sum of (13). The initial term has \(B(m,1)\le2A/m^{1+\theta}\). Substitution yields
\[
 D\le \eta+A H^{1-\theta}
       \left[m^{-\theta}
          +3\left(\frac1{1-2^{-\theta}}+2\right)\right].            \tag{16}
\]
In fact for \(q\le m\), \(m q^\theta/n_q^{1+\theta}\le(q/m)^\theta\). For \(q>m\) it is at most \(m/q\). Summing these two geometric bounds proves (16).

At \(\theta=1\) this gives \(D\le13A+\eta\). One may directly assume \({\cal L}^2\le A(h/n)^2\) instead of (15) then. Using \(I(n,h)\le A(h/n)^2\) with the same list and \(H\) gives \(D\le52A+\eta\), since (4) replaces \(2A\) by \(8A\). At fixed \(A,\eta\) and physical scaling the list uses \(O_A(1+\log M)\) inputs. If \(A=A(L)=o(L)\), (16) at \(\theta=1\) permits the sublinear slope hypothesis in YM-R258, with its separate low-projection condition still required. All estimates must hold together on the chosen meshes.

#### A version beginning slightly below \(m\)

One can omit the power of \(h/n\) in (15) for a slope test using also rings of length at least \((1-\rho)m\), \(0<\rho\le1/2\). Take dyadic \(H\ge\max(4,4A)\) and \(m\ge4H/\rho\). Put \(q_0=2H\lfloor\rho m/(2H)\rfloor\), so \(\rho m/2\le q_0\le\rho m\). By convexity of \(f\), \(\bar d_{m,1}\le\bar d_{m-q_0,q_0}\). Apply (12) starting at \(q_0\), doubling \(q\) each time with \(n_q=m-2q_0+q\). End at the first such \(Q\ge24mtV/\eta\). Use (14) with \(h=q/H,\ d=H\) and the two base periods \(n_q,n_q+q\). Now \(n_q\ge q,\ n_q\ge m/2\) and \(h\) is even. Assuming \(R(n,h)\le A/(C nV)\) on this list gives \(B(n,q)\le2AH q/n\). The resulting estimate is
\[
                  D\le\eta+3AH\left[4+2\log_2(2/\rho)\right].
\]
Indeed there are at most \(1+\log_2(2/\rho)\) terms with \(q\le m\), each with \(m/n_q\le2\), and \(\sum_{q>m}m/q\le2\). Only the deformation or bit comparisons use the shorter periods. No value of a shorter-ring pressure relative to the ground level is assumed.

### 6. Direct trace test by summing the curvature

In this section \(q=m,2m,4m,\ldots\), still at the original spatial size \(2m\) in each direction. The exact identity is
\[
             K_q-K_{2q}=2B(q,q)+B(2q,q).                            \tag{17}
\]
In fact both sides are \(2f(q)-3f(2q)+f(4q)\). Each term on the right is nonnegative. For the sign and the limiting term, let \(\alpha_i\) be the transfer eigenvalues divided by \(\lambda_0\), counted with multiplicity. The positive kernel gives a simple top level. Replacing any sign-changing real maximizer of the Rayleigh quotient by its absolute value strictly increases its quadratic form. A nonnegative maximizing eigenfunction is strictly positive by the eigenvalue equation, excluding a second orthogonal maximizer. Thus \(\alpha_0=1\), \(0\le\alpha_i<1\) otherwise, and \(\sum_i\alpha_i^2<\infty\). At each fixed box \(S_q=\sum_i\alpha_i^q\to1\) by dominated convergence. Since \(S_{2q}\le S_q\), we have
\[
                   0\le\log S_q\le K_q\le2\log S_q\longrightarrow0 .
\]
The ground contribution is one and the excited contribution approaches zero in the normalized trace, so no negative residual can offset a positive curvature term. Summing (17) gives
\[
                 K_m=\sum_{q=m,2m,\ldots}
                              \big[2B(q,q)+B(2q,q)\big].            \tag{18}
\]
No limit in spatial volume or coupling has been exchanged with this sum.

By (4), \(B(n,h)\ge2I(n,h)\) since \(1-e^{-x}\le x\) for \(x\ge0\). This proves \(2J\le K_m\). If \(2J<1\), multiply the lower bounds \(e^{-B(n,h)/2}\ge1-2I(n,h)\) from (4), repeating each term with its multiplicity in (18). A finite product of factors \(1-a_i\) with \(0\le a_i\le1\) is at least \(1-\sum a_i\) by induction. Passing to the limit gives \(e^{-K_m/2}\ge1-2J\), proving (1). Using the sharper comparison in Section 1 gives \(K_m\le-2\log(1-J/\log2)\) for \(J<\log2\). For example \(I(q,q),I(2q,q)\le A(m/q)^\gamma\) with \(\gamma>0\) gives \(J\le3A/(1-2^{-\gamma})\).

For the local comparison (2), assume \(8\mid m\). For each \(q\) use \(h=q/4\), and apply (14) with \(d=4\) at \(n=q,2q\). The inputs \(n'=n+i h,\ 0\le i\le6\) are even and \(h/n'\le1/4\). The premise of (2) and (11) give
\[
              {\cal L}(n',h)^2
                      \le A\frac h{n'}(m/n')^\gamma\le1/4 .
\]
Thus (8) and the sixteen terms in (14) give
\[
              B(n,q)\le32 A\frac h n(m/n)^\gamma
                            =8A\frac q n(m/n)^\gamma .
\]
The two terms with multiplicities in (18) cost at most
\((16+4/2^\gamma)A(m/q)^\gamma\le20A(m/q)^\gamma\). This proves (2). At the finite cutoff \(Q=2^k m\) the analogous upper bound is \(20A(1-2^{-k\gamma})/(1-2^{-\gamma})+K_Q\). Using the improved factor \(8/7\) after (8) replaces \(20\) by \(80/7\) in either bound. In particular \(A<(1-2^{-\gamma})/400\) suffices for \(K_m<1/20\). Both (1) and (2) avoid any full-field low-projection hypothesis.

One may use a finite stopping period \(Q=2^k m\) by adding \(K_Q\) to the partial sum in (18). Here is a coarse unconditional tail estimate at each finite box. Put \(b=e^{-12tV}\) and normalize the positive ground function \(\psi\) in \(L^2\) of slice Haar. Since \(b\le T(x,y)\le1\), \(\lambda_0\ge b\) and \(\psi(x)\le1/\lambda_0\) by the integral equation and Cauchy–Schwarz. The reversible transition with density \(T(x,y)/(\lambda_0\psi(x)\psi(y))\) against \(\psi(y)^2dy\) is at least \(b^2\). It is therefore \(b^2\) times projection onto constants plus \(1-b^2\) times a reversible Markov contraction if \(b<1\). The case \(b=1\) is the constant kernel. This transition is unitarily equivalent to \(T/\lambda_0\) by multiplication by \(\psi\). Hence every excited ratio is at most \(1-b^2\). It follows that
\[
        K_Q\le 2(S_Q-1)\le
             2\exp\!\left(24tV-(Q-2)e^{-24tV}\right).
\]
For example \(Q\ge2+e^{24tV}(24tV+\log(2/\eta))\) suffices for a residual at most \(0<\eta<1\). Such a period can be enormous. The polynomial stopping period for the slope in Section 5 alone cannot be inserted here. For example a two-state Markov kernel \(1+(1-\varepsilon)xy\) on equiprobable signs has \(S_n=1+(1-\varepsilon)^n\). Along any sequence with \(\varepsilon Q\to0\), both \(K_m\) and \(K_Q\) tend to \(\log2\) for \(Q\ge m\), even though the sum before the cutoff tends to zero. This example concerns general transfers. The finite Wilson tail above uses its own kernel lower bound, without an assumed physical seed.

#### The physical burden

Take \(m=LM\) and \(t\sim a_0\log M\), \(a_0>0\). In (2) one may restrict to fixed multipliers divisible by eight. If a common \(\gamma>0\) and \(A=A(L)\to0\) work on arbitrarily fine meshes at each of arbitrarily large fixed multipliers, then at one such fixed multiplier the actual trace satisfies \(K_m<1/20<\log(53/50)\) on those meshes. The bound must cover all listed periods together on each hit, or a finite truncation with a controlled residual. An estimate for each fixed dyadic offset on unrelated subsequences does not give this conclusion. More generally the geometric majorant can be replaced by summable bounds whose sum is sufficiently small, using the same calculation before summing.

At \(n\) comparable to \(m\) the regression fraction required by (2) is of order \(A(L)/(nV)\). Baseline fluctuations of the local insertion are paid by (11), but the information reaching two distant slices must be smaller by this additional factor. For example, in a single spatial position the conditional mean of (6) may be controlled in second norm and summed by the triangle inequality. Without cancellations this would require a typical integrated error of order \(\sqrt{A(L)}/(n V)\) per site when \(h\) is proportional to \(n\). The actual test allows cancellation in the sum over sites and slots. There is no inference from small unconditional plaquette means to such a prediction estimate. Neither the small-step comparison nor the one-bit entropy ceiling of \(\log 2\) supplies decay for the long periods.

## Not done / not checked

GAP: The required conditional response, or the ordinary opposite-slice ability to distinguish lengths, has not been bounded on the Wilson trajectory. The direct criterion requires control of all large time scales at a fixed spatial size. The slope criterion has a shorter list but needs a further estimate such as the projected feature of YM-R258. These are finite sufficient conditions. No continuum construction, physical mass gap or uniqueness has been established.

## Resume here

Test (7) after conditioning the insertion price inside the marked band and subtracting local divergences there. A useful bound must suppress the information carried by its spatial sum, with a uniform argument for the long-time tail in (18). If using ordinary length bits, first control the total information over dyadic scales before taking a fine-mesh limit.
