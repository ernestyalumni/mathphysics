# YM-SEED71qvzxpy. Shorter lists of electric spins in the full Wilson thermal count

## Result

Consider the ordinary four-dimensional SU(2) Wilson transfer T on the site-invariant space at coupling t, on a spatial torus of volume \(V=(2m)^3\), with m even and \(c_0t\le\log m\le C_0 t\). Fix any \(a>0\). For all large t there is a nonnegative bounded multiplier F in the electric spin basis such that the transfer
\[
                     T_F=F^{1/2}T F^{1/2}
\]
has the following properties.

* The multiplier depends only on the link representation dimensions \(n_e=2j_e+1\). It preserves every allowed intertwiner on a retained list, with the same scalar weight on all of them. On a specified set of \(k=2V-O(V/\log t)\) links at most \(\exp(C V\log\log t)\) different lists of dimensions occur in the support of F.
* On all \(3V\) links together at most \(\exp[\frac12 V\log t+O(V\log\log t)]\) dimension lists occur. Including invariant tensors gives rank at most \(\exp[2V\log t+O(V\log\log t)]\).
* For the sorted eigenvalues of the two transfers, padded by zeros and counting multiplicities,
\[
  \boxed{\displaystyle
     \sum_i|\lambda_i(T_F)^m-\lambda_i(T)^m|
                    \le m^{-a}\operatorname{Tr} T^m,\qquad
     \left|\log\frac{1+S_m(T_F)}{1+S_m(T)}\right|\le m^{-a} ,}      \tag{1}
\]
where \(1+S_m(T)=\operatorname{Tr}T^m/\|T\|^m\). In the sum one may instead sort within each of the eight global center sectors and add the eight errors. The construction applies the same F at every time step.

**Labels.** Conjectured paper derivation pending independent review. Source-claims are the ordinary positive Wilson transfer and the ordinary face comparison in PU (3). We use the usual SU(2) Peter–Weyl decomposition, the character formula and the multiplicity-one angular momentum addition rule. The point of this version of the compression is the form of the retained states in the electric basis. It is a different objective from minimizing rank over general bases.

**Evidence.** From the repository root the following locate the inputs and the precursor. Both ancestry checks passed. The electric convention is in PS §1 and the comparison in PU §1, as used for the every-step parity estimate of PX §14.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git merge-base --is-ancestor b9e052a16 HEAD
git merge-base --is-ancestor 711c3d1da HEAD
nl -ba "$N"/YM-SEED71qvzxps*.md | sed -n '43,50p'
nl -ba "$N"/YM-SEED71qvzxpu*.md | sed -n '44,61p'
nl -ba "$N"/YM-SEED71qvzxpx*.md | sed -n '630,649p'
~~~

The estimates below are analytical. There was no numerical run.

**Not done / not checked.** The multiplier can be large and is not a projection in general. The estimates concern the spectrum and do not identify transfer eigenvectors across the change. No small value of \(S_m(T_F)\) has been established. The count test and the continuum problem remain open.

## 1. An electric factor with analytic rows

Use real four-component unit quaternions and probability Haar measure. Let
\(c(U)=1-\operatorname{Re}U=|1-U|^2/2\)
and \(M(x)=\exp[-(t/2)\sum_{f\ {\rm spatial}}c_f(x)]\). Take the full raw Haar space, with the site gauge projection \(\Pi\), and let D be the electric convolution with the site projection included. Its unrestricted one-link kernel is \(\exp[-t(1-x\cdot y)]\). The gauge projection commutes with unrestricted convolution. The physical nonzero spectrum is that of \(T=MDM\).

We use a concrete factor \(D=\Phi\Phi^*\). In an auxiliary product standard Gaussian probability space with four independent real coordinates \(\xi_e\) per spatial edge let the unprojected row be
\[
                \Phi_{\rm raw}(x,\xi)
                  =\prod_e\exp(\sqrt t\,x_e\cdot \xi_e-t).
\]
Integrate the product of two rows to obtain the unrestricted kernel. Take \(\Phi=\Pi\Phi_{\rm raw}\), averaging on the x argument. All the rows admit analytic continuation under link rotations
\[
                   x_e\mapsto \exp(z_e h_e)x_e
\]
with fixed imaginary quaternion units \(h_e\) and complex scalar parameters \(z_e\). Use complex-bilinear dots and the complex-linear extension of quaternion conjugation for reversed links. In particular unit quaternions remain of bilinear square one. The Gaussian integral converges locally uniformly with all fixed derivatives on this finite lattice. These rows define analytic Hilbert–Schmidt operators. The auxiliary space avoids any need to apply a complex translation as a bounded operator on arbitrary raw wave functions.

Set \(A=M\Phi\), \(B=A^*A\). Then \(T=AA^*\), so their nonzero spectra coincide. A complete center plane flip acts also on the Gaussian variables by changing the signs on those links. This intertwines A with the physical flip, since the complete flip commutes with \(\Pi\) and M. Thus all comparisons using \(A^*F A\) below respect the three center bits whenever F commutes with those flips.

## 2. Choosing the independent link positions

Write \(b=\lceil\log t\rceil\), and decompose the spatial graph into disjoint rectangular vertex boxes with each side between b and \(2b\), using open internal edges. In each box use the axial spanning tree consisting of all edges in direction 1, the direction-2 edges on the first 1-face, and direction-3 edges on the first 1,2-line. Let K consist of the internal nontree edges, hence
\[
                    |K|=k=2V-O(V/b).
\]
No interbox or tree edges are shifted. Consider real left translations on any \(S\subset K\), of angles \(\theta_e\in[-\pi,\pi]\) about arbitrary axes. Write x' for the result. Let G contain all spatial squares touching S, including those at the boundary. Then
\[
         \sum_{e\in S}\theta_e^2
           \le C b^4 \sum_{f\in G}\{c_f(x)+c_f(x')\}.               \tag{2}
\]
Indeed choose the tree gauge that makes tree links identity. It is the same for x and x'. A chord in direction 2 is compared to its tree counterpart by a strip in direction 1. A chord in direction 3 needs the strip in direction 1 and then a strip in direction 2 on the first face. In each strip identity tree links give an ordered product of faces or inverses. Thus the chord difference is at most a sum of \(C b\) face differences, with bounded multiplicity in a given filling. Untouched faces make zero contribution. On each remaining face its difference is bounded by the sum of the two chords from identity. The different choice of starting vertex for a strip can always be handled by writing the strip directly with the common positive or negative orientation in tree gauge. Concretely a strip step replaces a transverse edge by its neighbor using the plaquette with the two longitudinal tree edges equal to identity. There is no transport by a varying nontree path. Its cost is therefore at most \(\sqrt{2c_f(x)}+\sqrt{2c_f(x')}\) at a touched step. At an untouched step the two transverse edges are the same in both configurations. The squared displacement of a translated edge is at least \(4\theta_e^2/\pi^2\), unchanged by the common tree gauge. Cauchy over a strip and the crude bound \(C b^3\) on chords in its box prove (2).

## 3. Spin oscillations in a Schatten norm

For a real vector \(\theta\) supported on S let \(U_\theta\) denote pullback by the above rotations. We will estimate the analytic continuation of \(A^* U_\theta A\). Put \(s=|S|\). For each complex z in the polydisc of radii \(t^{-1/2}\) about these angles write \(z=\alpha+i\eta\). Use \(M_G\) for M with the faces in G deleted. The real magnetic price from (2) gives
\[
       M(x)|M(\exp(z h)x)|
        \le M_G(x)M_G(\exp(\alpha h)x)
                \exp\left[-ct b^{-4}\sum_{e\in S}\theta_e^2+Cs\right].
                                                                    \tag{3}
\]
For the real angles \(\alpha\), the circle distance to zero controls the chord, and its square is at least half \(\theta_e^2\) minus \(t^{-1}\). For the imaginary parts, each affected face has vanishing first variation of its real part along purely imaginary directions at a real point. Its second variation is bounded on the unit strip by a constant times the sum of the squared speeds on its links. Multiplying by t and using bounded incidence costs \(Cs\). Unaffected faces are unchanged. This proves (3).

Write \(\Phi_{i\eta}(x,\xi)=\Phi(\exp(i\eta h)x,\xi)\). The kernel of \(\Phi_{i\eta}\Phi_{i\eta}^*\) is pointwise bounded in absolute value by \(e^{Cs}D(x,y)\). To see this, integrate the Gaussian variables with fixed independent site rotations on the two arguments. The unshifted kernel is positive before the site averages. In the shifted kernel the first endpoint has the complex shift and the second has its complex conjugate. The real part of each affected bilinear dot differs from its original value by at most \(C\eta_e^2\), by Taylor expansion with purely imaginary linear term. The real site rotations are isometries. Sum over edges and integrate the site rotations. Consequently, by using the kernel integral of the p-th power, for every integer \(p\ge6\)
\[
     \|M_G\Phi_{i\eta}\|_{2p}
              \le e^{Cs}\{\operatorname{Tr}(M_G D M_G)^p\}^{1/(2p)} .
\]
Use this with (3) and the identical estimate for the unshifted row. The analytic operator \(A^*U_z A\) factors as the adjoint of \(M_G\Phi\), a multiplication by the ratio in (3) with its phase retained, the real unitary \(U_\alpha\), and \(M_G\Phi_{i\eta}\), in that order. The real and imaginary rotations have the same axes. Schatten Hölder and PU (3) for the erased spatial faces repeated at each time yield
\[
  \|A^*U_z A\|_p
      \le e^{-ct b^{-4}\sum_{e\in S}\theta_e^2+Cs}
                                  J(t)^{-|G|}\|B\|_p .            \tag{4}
\]
Here \(|G|\le4s\), and \(J(t)\ge c(1+t)^{-3/2}\).

Average the real rotations over the independent uniform axes. On the representation of dimension n the single-edge average is the scalar \(\sin(n\theta)/(n\sin\theta)\), by conjugation invariance and the SU(2) character formula. Multiply by \(\sin\theta\) and differentiate once to obtain \(\cos(n\theta)\). Do this independently on all s edges. The identity is valid at zero and at \(\pi\) by continuity. For rigor the real averaged scalar expression times the s sines has bounded mixed difference quotients on the full spin decomposition, since each factor \(\sin(n\theta)/n\) is 1-Lipschitz. This identifies the differentiated sandwich by dominated convergence, including unbounded spin lists. The complex estimate (4) and Cauchy's formula on the s circles cost at most \((C\sqrt t)^s\) including the sine factors. If \(N_e\) denotes the representation dimension operator, we conclude
\[
 \boxed{\displaystyle
     \left\|A^*\prod_{e\in S}\cos(\theta_e N_e) A\right\|_p
        \le (Ct^7)^s e^{-ct b^{-4}\sum_{e\in S}\theta_e^2}\|B\|_p .} \tag{5}
\]
All estimates needed below can be restricted to even \(p\ge6\). Constants are independent of p. This use of averaging and differentiation is what allows restrictions on physical spin labels, including those surviving site gauge averaging.


## 4. A positive multiplier with few residues

Choose q a power of two with
\[
          \frac{\sqrt t}{2(\log t)^4}<q\le\frac{\sqrt t}{(\log t)^4}.
\]
This is possible for all large t. For an element \(u\) of \((\mathbb Z/q)^K\) take the representative angles \(2\pi u_e/q\) in \([-\pi,\pi]\). Each nonzero entry in (5) pays at most
\[
            (Ct^7)e^{-ct/(b^4q^2)}\le e^{-c'(\log t)^4}
\]
for large t. To make the sum of nontrivial terms small across the volume use the following elementary subgroup.

Divide K into groups of at most \(\lceil t^2\rceil\) positions, taking groups of that full size except possibly the last. Let \(d=\lceil t/(\log t)^2\rceil\). In each group form a binary matrix whose every nonempty sum of fewer than d distinct columns is nonzero over \(\mathbb F_2\). For a group of length l one can take \(O(d\log(2+l))\) rows. Indeed choose columns successively outside the set of all sums of at most \(d-2\) preceding columns, including the empty sum. There are at most \((2+l)^d\) forbidden possibilities at any step, so a row count larger than \(d\log_2(2+l)\) suffices. This is a finite prescription. If \(l<d\) one may instead use the identity.

Use the same entries 0 and 1 as a matrix modulo q. Any nonzero vector in its kernel has at least d nonzero coordinates. Otherwise multiply it by a power of two to make its order exactly two. The resulting nonzero vector has each coordinate zero or \(q/2\), and would give a forbidden binary sum. Let \(\mathcal R\) be the direct product of these kernels and let \(\mathcal R^\perp\) denote its annihilator for the usual character pairing. Counting the possible values of the checks gives
\[
        |\mathcal R^\perp|\le q^{O((1+k/t^2)d\log t)}
                         \le \exp(O(V/t)).
\]
The last inequality uses the assumed exponential growth of m in t. This argument needs no field structure for \(\mathbb Z/q\).

Define a diagonal multiplier by
\[
     F_0(n)=\sum_{u\in\mathcal R}
                 \prod_{e\in K}\cos(2\pi u_e n_e/q)
           =|\mathcal R|\,
              \mathbb P_\sigma\{(\sigma_e n_e)_{e\in K}
                                  \bmod q\in\mathcal R^\perp\},     \tag{6}
\]
where the signs are independent and fair. The equality is character orthogonality after expanding the cosines. Thus \(0\le F_0\le q^k\), with at most \(2^k|\mathcal R^\perp|\) different residue lists. For each group, summing the penalties in (5) over nonzero vectors in its kernel costs at most
\[
        \sum_{j\ge d}
         \{\lceil t^2\rceil q\,e^{-c'(\log t)^4}\}^j
                             \le e^{-c'' t(\log t)^2}.
\]
Take the product of one plus these estimates over all groups, and subtract one. There are \(\exp(O(t))\) groups. By (5) and the triangle inequality, uniformly over the indicated p,
\[
           \|A^* F_0 A-B\|_p
                  \le \exp[-c''' t(\log t)^2]\|B\|_p .             \tag{7}
\]
The identity term of (6) supplied B. The weight on a retained list accounts for all signs in (6). Replacing it by a unit weight would require another estimate.

## 5. Cutting off the total spin

The cutoff here concerns the spin content of \(M\Phi\), which includes the magnetic multiplier. We estimate it directly. Define
\[
            H(n)=\sum_e(n_e-1),\qquad
            s_*=\sqrt{\log t/t}.
\]
We claim the Hilbert–Schmidt mass beyond \(H(n)>R\) satisfies
\[
       \|1_{\{H>R\}}A\|_2^2
                  \le\exp[-s_*R+C V\log t].                       \tag{8}
\]

Apply the imaginary rotations of size \(s_*\) about independent axes to every link in the output of A. The squared Hilbert–Schmidt norm of these shifted rows is at most \(\exp(CVt s_*^2)\). Indeed the real part comparison in §3 applies directly to all magnetic faces and to the diagonal of the projected Gaussian product. The unshifted \(M\le1\) and \(D(x,x)\le1\). This bound holds at every choice of axes. On a component of spin dimension n, an imaginary rotation has eigenvalues \(\exp(s_* l)\) with \(l=-(n-1),-(n-3),\ldots,n-1\), up to reversal. Averaging its squared norm over axes gives the scalar
\[
            \frac1n\sum_l e^{2s_* l}
                                \ge\tfrac14 e^{s_*(n-1)} .
\]
At least a quarter of the weights have \(l\ge(n-1)/2\). These statements follow on the finite representation by diagonalizing one axis and conjugating. For the analytic rows the identity on each finite component follows by continuation from real translations, pairing first against its matrix coefficients. Orthogonality and summing nonnegative terms justify passing to all components. Averaging independently over the links therefore gives (8), with \(4^{3V}\) included in the constant.

For a denominator bound, the Rayleigh quotient against the constant function of norm one gives
\[
                              \|B\|_\infty\ge e^{-C V\log t}.
\]
In the integral for the quotient restrict both spatial arrays and the one temporal layer to balls of radius \(t^{-1/2}\) around the identity. There are \(O(V)\) links, each ball costs at most \(C\log t\) in negative log probability, and the face prices are bounded by a constant on this event. Choose a large enough fixed \(C_*\) and put
\[
               R=C_* V\sqrt{t\log t},\qquad F=F_0\,1_{\{H\le R\}} .
\]
By positivity and \(F_0\le q^k\), the trace norm of \(A^*(F_0-F)A\) is at most \(q^k\|1_{\{H>R\}}A\|_2^2\). Using (8), this is at most \(e^{-V\log t}\|B\|_\infty\). Combined with (7), for all sufficiently large t we have
\[
       \|A^*F A-B\|_p\le \epsilon_t\|B\|_p,\qquad
                  \epsilon_t=e^{-c t(\log t)^2}.                  \tag{9}
\]
The same holds at \(p=\infty\) by taking the limit along even powers.

## 6. From one step to the count and the size of its lists

Write \(B_F=A^*F A\), isospectral away from zero to \(F^{1/2}AA^*F^{1/2}\). The comparison preserves sectors by §1. Equation (9) gives \(|\|B_F\|/\|B\|-1|\le\epsilon_t\). Telescope at \(p=m\) as in PX §14.2, with Schatten Hölder for all m factors, to find
\[
           \|B_F^m-B^m\|_1\le[(1+\epsilon_t)^m-1]\operatorname{Tr}T^m.
\]
For positive compact operators the sum of absolute differences of sorted eigenvalues is bounded by the trace norm of the difference, by the min–max argument in PX §14.2. Apply this in each global sector. For \(\delta_t=(1+\epsilon_t)^m-1<1\) we have
\[
 \frac{1-\delta_t}{(1+\epsilon_t)^m}
     \le \frac{1+S_m(T_F)}{1+S_m(T)}
     \le\frac{1+\delta_t}{(1-\epsilon_t)^m}.
\]
Since \(\log m=O(t)\), both \(\delta_t\) and \(m\epsilon_t\) are smaller than every fixed inverse power of m. This proves (1).

For the list count, at fixed residues write the \(n_e\) on K as representatives in \(1,\ldots,q\) plus q times nonnegative integers. The sum of those integers is at most \(R/q\). There are at most
\[
     2^k|\mathcal R^\perp|
       \binom{k+\lfloor R/q\rfloor}{k}
                           \le \exp(C V\log\log t)
\]
possible lists on K, by the elementary bound \(\binom{k+l}{k}\le[e(1+l/k)]^k\). On the remaining \(u=3V-k=V+O(V/\log t)\) edges the analogous bound is
\(\binom{u+\lfloor R\rfloor}{u}\le\exp[\frac12 V\log t+O(V\log\log t)]\).

Finally each fixed representation list contributes a tensor product over sites of local invariant spaces, after regrouping the two end factors of each Peter–Weyl link. At each site order the six incident dimensions \(d_1,\ldots,d_6\). Couple the first pair and successively add the next factors. The first three intermediate dimensions admit at most \(d_2,d_3,d_4\) choices respectively. The penultimate one is forced to equal \(d_6\) to reach an invariant. The multiplicities at each coupling are one. Thus the invariant dimension is at most \(d_2d_3d_4\) per site. The sum of these selected dimensions over all sites is bounded by \(2(R+3V)\) since every link has two ends. Arithmetic–geometric mean bounds the total invariant multiplicity per list by
\[
                   \left(\frac{2(R+3V)}{3V}\right)^{3V}
                  \le\exp[\tfrac32 V\log t+O(V\log\log t)].
\]
This proves the stated rank estimate.

**Resume here.** Equation (9) exploits separation under rotations on the chords after fixing the tree. The tree dimensions and the local coupling multiplicities still carry the leading powers in the count of available basis vectors. A further reduction would have to address those variables or bound their contribution to the normalized thermal trace. The present estimate does not identify how many states remain thermally important.


## 7. All chords with an exponential rather than a logarithmically growing cost per site

A different construction gives the following stronger version. There is a spanning tree with \(k=2V+1\) complementary edges and a nonnegative multiplier F for which
\[
\begin{array}{rl}
 \#\text{dimension lists on those k links}&\le e^{CV},\\
 \#\text{dimension lists on all links}&\le e^{CV}t^{(V-1)/2},\\
 \operatorname{rank}T_F&\le e^{CV}t^{2V}.
\end{array}                                                       \tag{10}
\]
Moreover both errors in (1), the first as a fraction of \(\operatorname{Tr}T^m\), are bounded by \(e^{-aV}\) for any fixed \(a>0\) with C chosen accordingly. The selection in this section is by a finite probabilistic existence argument. The earlier proof used specific binary checks on smaller groups. The present proof uses no claim that the retained spin lists have small total multiplicity beyond (10).

### 7.1. A scale for each nonwrapping chord

Use the open spatial cube of side \(2m\) and enclose it in the corner of a dyadic cube of side less than \(4m\). Clip the nested dyadic boxes to the open cube, discarding empty children. Recursively join each parent's child trees with actual nearest-neighbor edges along a spanning tree of the child adjacency graph. This graph is connected because the clipped parent is a rectangular product and so are the subdivisions. Start with individual vertices and leave out all periodic wrapping edges. The final tree restricts to a connected tree on each of the clipped boxes.

K now denotes the set of **all** edges outside this tree. For a nonwrapping chord e, let \(r_e\) be the dyadic side of the smallest box containing its endpoints. At most \(C V/r\) edges are assigned scale r, since such an edge crosses a child dividing plane inside a parent. There are \(O((m/r)^3)\) possible parents up to absolute constants, each with \(O(r^2)\) crossing edges. Hence
\[
                    \sum_{e\ {\rm nonwrap}}\log(2r_e)\le CV .
\]
There are \(O(m^2)\) wrapping edges, and we impose no rotational penalty on those.

Take arbitrary real shifts on K. The tree gauge is common to x and its shifted array x'. For a chord at scale r the fundamental loop has length at most \(C r^3\) and fills by at most \(C r^6\) squares with repetitions in its box. To see this, sort its directed unit steps by coordinate, exchanging adjacent steps in different axes. At any exchange the fourth corner of the exchange square is still in the box. The relative order within each axis is fixed. The final single-axis closed runs cancel. The resulting product triangle bound applies separately to both configurations and is unaffected by parallel transports. In tree gauge the loop chord itself is the fundamental loop product or its inverse. Even charging every filling occurrence by the largest square chord in the box gives
\[
      \theta_e^2\le C r^{12}\sum_{f\ {\rm in\ box}}
                                      [c_f(x)+c_f(x')].
\]
Here \(|\theta_e|\le\pi\) is the absolute rotation angle. There are at most \(C r^3\) edges per box. Multiplying by \(r^{-18}\), then summing the disjoint boxes at each scale and the convergent dyadic series \(\sum_r r^{-3}\), gives
\[
        \sum_{e\in K}\omega_e\theta_e^2\le
              C\sum_f[c_f(x)+c_f(x')],\qquad
        \omega_e=\begin{cases}r_e^{-18}&\text{nonwrap},\\
                              0&\text{wrap}.\end{cases}           \tag{11}
\]
This bound charges the full action, avoiding any restriction on the transports used in the two fillings.

### 7.2. A weighted version of the analytic estimate

Let \(M_{1/2}\) be the magnetic multiplier with every spatial coupling halved. For real central angles \(\theta\) on K and zero angles elsewhere, take complex z on **all** links with \(|\operatorname{Re}z_e-\theta_e|\le t^{-1/2}\) and \(|\operatorname{Im}z_e|\le2t^{-1/2}\). There is a uniform estimate
\[
       M(x)|M(\exp(z h)x)|
       \le M_{1/2}(x)M_{1/2}(\exp((\operatorname{Re}z)h)x)
             \exp\left[CV-ct\sum_{e\in K}\omega_e\theta_e^2\right].
                                                                    \tag{12}
\]
To justify the real perturbation, first use (11) at exactly \(\theta\), so no tree edge moves. A real perturbation of size \(1/\sqrt t\) per edge changes any plaquette chord by at most \(4/\sqrt t\). Thus the old sum of prices is bounded by twice the perturbed sum plus \(CV/t\) in unscaled units. Apply (11) to the half of the two magnetic weights left over after extracting \(M_{1/2}\). The imaginary parts cost \(CV\) as in §3.

For integer \(p\ge6\) even, repeat the two-factor estimate for (4), using the comparison in PU (3) at half strength for all spatial faces. Its loss is at most \(2^{9V/2}\) after the p-th root, since \(J(t/2)/J(t)\le 2^{3/2}\) and the number of spatial faces per slice is \(3V\). The electric comparison in §3 for the imaginary shifts costs \(e^{CV}\). Use the same factorization with the real unitary outside the imaginary row. We get
\[
              \|A^* U_z A\|_p\le
                   e^{CV-ct\sum\omega_e\theta_e^2}\|B\|_p .       \tag{13}
\]
Average axes and differentiate the product with one sine per edge on radius \(1/\sqrt t\) about \(\theta_e\) or \(\theta_e\pm i/\sqrt t\). On each circle \(\sqrt t|\sin z_e|\le C(1+\sqrt t|\theta_e|)\). Let
\[
         L_\theta=\prod_{e\in K}\cos(\theta_e N_e),\qquad
         H_*=\prod_{e\ {\rm all}}\cosh(N_e/\sqrt t).
\]
Then for either \(H=I\) or \(H=H_*\),
\[
     \|A^* H L_\theta A\|_p
            \le e^{CV}\|B\|_p
                   \prod_{e\in K}
                   (1+\sqrt t|\theta_e|)\,e^{-ct\omega_e\theta_e^2}.
                                                                    \tag{14}
\]
Here the product includes both factors for each e. For \(H_*\), average over the two imaginary centers independently at every edge, using the identity for the half-sum of the two complex cosines. To justify the unbounded multipliers, first use the finite-component identities of §3. In the full sandwich their analytic series converge locally absolutely in trace norm. In fact the argument of §5 applies at any fixed positive imaginary radius on a fixed finite lattice, giving \(\sum_n e^{s\sum n_e}\|P_n A\|_2^2<\infty\) for every fixed \(s>0\), where \(P_n\) is the projection to a dimension list. The constant for this finiteness claim may depend on the lattice and s. Thus the real cosine sandwich continues to the stated complex centers. All uniform constants in (14) come from (12)–(13) and Cauchy's formula.

### 7.3. Summing the frequencies and choosing the subspace

Take q a prime comparable to \(\sqrt t\), using [Bertrand's postulate](https://mathworld.wolfram.com/BertrandsPostulate.html). For \(u\in\mathbb F_q^k\) again use the central representatives of \(2\pi u_e/q\) and write \(b(u)\) for the product on the right in (14) without \(e^{CV}\|B\|_p\). Then
\[
                             \sum_u b(u)\le e^{C'V}.              \tag{15}
\]
For each nonwrapping edge the one-coordinate sum is bounded by
\[
          C\sum_{j\ge0}(1+j)\exp(-c j^2/r_e^{18})
                         \le C' r_e^{18},
\]
by comparison with a Gaussian integral. The logarithms sum to \(O(V)\) by §7.1. Each wrapping edge contributes at most \(Ct\), so all wrapping terms cost \(O(m^2\log t)=O(V)\) in the logarithm.

For any fixed \(b_0>0\), choose \(r=\lceil C_{b_0} V/\log q\rceil\) independent uniform linear tests over \(\mathbb F_q\). A nonzero frequency belongs to their common kernel \(\mathcal R\) with probability \(q^{-r}\). Choosing the constant large enough ensures that for some such kernel,
\[
              e^{CV}\sum_{0\ne u\in\mathcal R}b(u)
                       \le e^{-(b_0+2)V}.                         \tag{16}
\]
Indeed the expected left side is at most \(e^{(C+C')V}q^{-r}\), which can be made smaller than half the right side. The constant C is that of (14). This single comparison works for all the powers p and both choices of H. The annihilator size is at most \(q^r\le e^{C_{b_0}' V}\). Take \(F_0\) from (6) with this K and \(\mathcal R\). For \(H=I\) we have the estimate (7) with error \(e^{-(b_0+2)V}\). For \(H=H_*\) the zero term is bounded by \(e^{CV}\|B\|_p\), and all others together cost at most \(e^{-(b_0+2)V}\|B\|_p\). In particular
\[
                         \|A^* H_* F_0 A\|_p\le 2e^{CV}\|B\|_p.   \tag{17}
\]

### 7.4. Cutting down the lists and comparing

On \(\sum_e n_e>C_* V\sqrt t\) we have \(H_*\ge2^{-3V}e^{C_*V}\). Both \(F_0\) and \(H_*\) are nonnegative in the same spin decomposition. Set \(F=F_0\,1_{\{\sum_e n_e\le C_*V\sqrt t\}}\). Positive operator ordering and min–max applied to (17) give
\[
                 \|A^*(F_0-F)A\|_p
                        \le 2^{3V+1}e^{(C-C_*)V}\|B\|_p .
\]
Thus (9) holds with error \(e^{-b_0 V}\) for sufficiently large fixed \(C_*\). Section 6 gives both errors in (1) at most \(e^{-aV}\) by taking \(b_0>a+1\). This uses \(\log m=o(V)\), and the constants in (10) can depend on a.

The number of retained residues on K is at most \(2^k q^r\le e^{CV}\). The sum of the nonnegative quotient integers is \(O(V\sqrt t/q)=O(V)\), giving at most \(e^{CV}\) lists on K. The \(V-1\) tree links have sum \(O(V\sqrt t)\) and give at most \(e^{CV}t^{(V-1)/2}\) further choices. The invariant-tensor bound in §6 now gives \(e^{CV}t^{3V/2}\). This proves (10).

**Resume here.** The same finite transfer is used at every step, with no known bound below the desired threshold on its normalized excitation count. The remaining large factors in this representation come from the tree dimensions and the invariant tensors, as well as the exponential constant in the chord list count. Even a further reduction of rank would require a separate bound on the low eigenvalues relative to the top.
