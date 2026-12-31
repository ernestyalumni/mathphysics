# YM-SEED71qvzxpy. Shorter lists of electric spins in the full Wilson thermal count

**Reading guide.** The opening result concerns dimension lists in §§1–6. Section 7 reduces the number of lists on the \(2V+1\) links outside a spanning tree to \(e^{CV}\). For the thermal count, §§8–10 give a separate approach that starts from §1. Section 8 selects complete interior spin-network labels with polynomial local rank and total rank at most \(e^{C_a V}\). Section 9 gives polynomial bit cost in m and the input length of rational t for constructing the local data of a finite approximation. Section 10 estimates the error in the original thermal density at one open cut. A bound on the normalized trace of the entire interacting transfer remains open.

**Short cylinders.** Sections 11–12 keep the polynomial local cost and reduce the logarithm of the total rank to \(o(V)\) under either of the stated short-trace inputs. Equation (33) gives the leading upper bound from OL, while (32) uses the first OH width. Section 13 proves that an unweighted projection to the same sparse spin lists would lose the vacuum. The two half cylinders in (40) give a nearly isometric encoding of a fixed physical energy interval.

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

**Labels.** Conjectured paper derivation pending independent review. Source-claims are the ordinary positive Wilson transfer and the ordinary face comparison in PU (3). We use the usual SU(2) Peter–Weyl decomposition, the character formula and the multiplicity-one angular momentum addition rule. The additional inputs to §§11–12 are given in §11.5. The point of this version of the compression is the form of the retained states in the electric basis. It is a different objective from minimizing rank over general bases.

**Evidence.** From the repository root the following locate the inputs and the precursor. Both ancestry checks passed. The electric convention is in PS §1 and the comparison in PU §1, as used for the every-step parity estimate of PX §14.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git merge-base --is-ancestor b9e052a16 HEAD
git merge-base --is-ancestor 711c3d1da HEAD
nl -ba "$N"/YM-SEED71qvzxps*.md | sed -n '43,50p'
nl -ba "$N"/YM-SEED71qvzxpu*.md | sed -n '44,61p'
git show 711c3d1da:"$N"/YM-SEED71qvzxpx-winding-operators.md | nl -ba | sed -n '630,649p'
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


## 7. A bound exponential in volume for all chords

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


## 8. A product of local filters on complete spin networks

Here is a different result. It uses the ordinary face comparison and §1, independently of the frequency selection of §§2–7. It keeps the choice of local invariant tensors as part of the compression. The error in (1) is \(m^{-a}\) for every prescribed fixed a. The total rank bound is now \(e^{C_a V}\). The filter is a product of local nonnegative weights and the block ranks are at most \(m^{C_a}\). The weights may exceed one. The proof gives finite-dimensional existence and a sampling law conditional on local trace data. It does not give a complexity bound for finding those weights or contracting the global transfer. The earlier OS result uses a different basis. This construction works in a spin-network basis with the original site constraints.

### 8.1. Blocks and factors

Partition each spatial period into intervals of lengths from \(\ell=\lceil t^{1/3}\rceil\) to \(2\ell\). Assign each positive link to the block of its tail, including links between blocks. A block b has \(v_b\asymp t\) sites and \(3v_b\) assigned links. A site is interior to b if all its incident links are assigned to b. The other endpoints incident to assigned links will be called boundary sites of b. There are \(O(v_b^{2/3})\) of them.

Use \(D_{\rm raw}\) for the product electric convolution without projection. At each block use the partial projection \(\Pi_b\) onto invariance at its interior sites. Write \(D_b\) for the product of its electric convolutions with just this projection. Write \(M_b\) for the magnetic half weight from faces with all four links assigned to b, and
\[
               T_b=M_b D_b M_b,\qquad L_b=\operatorname{Tr}T_b .
\]
Identity temporal rungs at boundary sites implement this partial projection. In particular \(M_b\) is invariant at the interior sites. The link Hilbert space for b factors into the two representation ends of each assigned edge after fixing all link dimensions. At interior sites choose orthonormal bases of invariant tensors. For each dimension list and each choice of these interior basis vectors let \(P_i\) project onto their product, leaving all boundary end factors at those dimensions free. Thus \(\sum_i P_i=\Pi_b\), and every \(P_i\) commutes with every site rotation, including rotations at boundary sites. It also commutes with individual link flips.

We will use
\[
                    L_b\le e^{Cv_b}\|T_b\|,\qquad
                    \|T_b\|\ge e^{-Cv_b}(1+t)^{-9v_b/2}.           \tag{18}
\]
For the lower bound temporarily omit \(\Pi_b\). The strictly positive continuous kernel has a simple positive top eigenfunction invariant at interior sites by uniqueness and commutation. Indeed positivity of the kernel makes taking the absolute value strictly improve a sign-changing real top eigenfunction, and two independent top eigenfunctions would give a sign-changing linear combination. The norm is therefore unchanged by projection. Use the normalized indicator of all \(3v_b\) links lying within \(t^{-1/2}\) of identity in the raw Rayleigh quotient. Its squared normalization cancels one of the two ball volumes. All prices together are \(O(v_b)\), giving the lower bound.

For the upper bound on \(L_b\), the diagonal electric kernel integrates the interior temporal rungs. Keep only the electric factors along a spanning tree on the interior sites, which form a rectangular product. Integrating off the leaves costs \(J(t)\) per edge, uniformly in x. The remaining spatial integral of \(M_b^2\) is at most
\(J(t)^{\,2v_b-O(v_b^{2/3})}\).
Indeed use the axial tree of §2 in the open box, fixing tree links to identity by site rotations in this magnetic integral. Every internal chord uses one distinct pivot square of its strip. The squares along the first axis give successive differences, and on the first face the squares along the second axis do the same for direction 3. Integrating in reverse order costs \(J(t)\) per chord. All unused factors are at most one and all unused links have probability Haar measure. Thus
\[
               L_b\le J(t)^{\,3v_b-O(v_b^{2/3})}.
\]
Since \(J(t)\le C(1+t)^{-3/2}\) and \(v_b^{2/3}\log(2+t)=o(v_b)\), (18) follows.

### 8.2. Boundary functions to be included in the local approximation

For a spatial square f whose links lie in different blocks, expand its magnetic half weight into a sum of products of one-link functions of modulus at most one. The sum of absolute coefficients is at most \(C(1+t)^3\). One explicit expansion uses
\[
             e^{-t/2}\sum_{j\ge0}\frac{(t/2)^j}{j!}
                         \left(\frac{\operatorname{Tr}_2 U_f}{2}\right)^j .
\]
For a fixed j the power is a convex combination of normalized characters of dimensions \(n\le j+1\), by tensoring the defining representation and counting dimensions. Write a normalized character as the trace of the four representation matrices divided by n. There are \(n^4\) products with coefficients \(1/n\), also for reversed edges by using adjoint matrices. The Poisson third moment gives the stated bound. The total coefficient weight with \(j>t^2/100\) is at most \(e^{-c t^2\log t}\) for large t by the factorial bound \(j!\ge(j/e)^j\). Use the displayed terms separately, without collecting equal terms. Their absolute coefficient sum is at least one by evaluation at identity.

For any fixed positive power p at most one, the sum of the absolute coefficients raised to p is polynomial in t. Indeed, after collecting the multiplicities of each dimension for each j, there are at most \( (j+1)^5 \) terms of that j, each bounded by its Poisson weight. For \(j>4t\) the factorial bound gives a geometric tail even after raising to p, and for \(j>t^2/100\) the tail still costs \(e^{-c_p t^2\log t}\). The sum is at least one since the original absolute sum is at least one and each coefficient is at most one.

Normalize the fourth roots of the absolute coefficients to a probability distribution independently at each crossing face. A block b sees only \(O(v_b^{2/3})\) such faces. Denote the resulting product of the functions on its assigned links by \(u_\alpha\), and its probability law by \(\pi_b\). The index \(\alpha\) includes all the needed summation labels. Thus \(\|u_\alpha\|_\infty\le1\). For the left side of the sandwich one can conjugate these functions, since the whole magnetic factor is real.

### 8.3. Choosing few local projections

Suppress b for a paragraph, and put
\[
       Y_{i,\alpha}=P_i u_\alpha M_b D_b^{1/2},\qquad
       s_i=\mathbb E_\alpha\|Y_{i,\alpha}\|_2^2,\qquad
       \sum_i s_i\le L_b .
\]
These norms are Hilbert–Schmidt. Regard \(G_i=(Y_{i,\alpha}^*Y_{i,\beta})_{\alpha,\beta}\) as a vector in the Hilbert space of Hilbert–Schmidt operators with squared norm averaged over two independent drawings from \(\pi_b\). Then
\[
                        \|G_i\|\le s_i                            \tag{19}
\]
by the product bound and independence. This single vector covers all pairs of boundary monomials in their squared mean. It does not presume that boundary data at adjacent blocks are independent.

Omit indices with any \(n_e> t^2\). The sum of \(s_i\) omitted is at most \(e^{-c t^2}\) for large t. Here are details to justify a cutoff independent of the outside.

* For \(M_b D_b^{1/2}\) on the output side, inspect a single link e. Its squared Hilbert–Schmidt mass at \(n_e>t^2/2\) is at most \(C e^{-t^2/2+Ct}\). One may use the Gaussian factor of §1 with interior projection in place of \(D_b^{1/2}\), since the two squared norms after every output projection have the same trace. The proof of §5 with imaginary radius one on just e costs \(e^{Ct}\), by bounded incidence and the electric diagonal comparison. The averaged exponential weight is at least \(e^{n_e-1}/4\).
* If all incident crossing terms have \(j\le t^2/100\), multiplication by \(u_\alpha\) raises an edge dimension by at most \(4t^2/100\), by angular momentum addition. Thus projection onto any too-large list after multiplication costs at most the preceding large-spin tail summed over links, since \(u_\alpha\) is a contraction. For any larger j use its preceding probability bound and \(L_b\le1\). This proves the omission bound.

Let \(s=\sum_{\rm kept}s_i\). For \(s>0\), sample indices independently with probabilities \(s_i/s\) over positive kept weights. Use \(J_b\) drawings and the multiplier
\[
          F_b=\frac{1}{J_b}\sum_{\rm draws}\frac{s}{s_i}\,P_i .
\]
If \(s=0\), use the zero operator. The analogous average of the vectors \(G_i\) is unbiased for their kept sum. Each weighted vector has norm at most s by (19), so the expected squared error is at most \(L_b^2/J_b\). Choose \(J_b=\lceil e^{C_K v_b}\rceil\) with \(C_K\) large. By (18), (19) and the omission bound, some choice satisfies
\[
  \left(\mathbb E_{\alpha,\beta}
     \|D_b^{1/2} M_b \bar u_\alpha(F_b-\Pi_b)
                    u_\beta M_b D_b^{1/2}\|_2^2\right)^{1/2}
                         \le e^{-K v_b}\|T_b\| .                 \tag{20}
\]
Here K can be any fixed positive number. The local rank is at most
\(J_b(t^2)^{C v_b^{2/3}}\le e^{C_K' v_b}\)
since only end factors at the boundary remain free in each selected index. In particular the filter does not fix a gauge orientation on a boundary.

### 8.4. Reassembling the true transfer

Let \(F=\prod_b F_b\) on the raw space. To compare spectra work with the two electric-side operators
\[
        D^{1/2}M F M D^{1/2},\qquad D^{1/2}M^2 D^{1/2},
\]
where D includes the full site projection. They have the same respective nonzero spectra as \(F^{1/2}T F^{1/2}\) and T by product reversal, preserving center sectors. Expand the difference in nonempty marked sets I of blocks using \(F_b=\Pi_b+(F_b-\Pi_b)\). The all-unmarked term is exact. For a term indexed by I the unmarked projections may be omitted, since \(M D^{1/2}\) has invariant range and these projections commute with the marked factors. Keep \(\Pi_b\) in the marked differences. This is important once boundary monomials replace the invariant magnetic factors.

On the two outer ends drop the site projections only at the boundary vertices of the marked blocks. This upper bounds each Schatten norm because they are orthogonal projections commuting with the electric convolution. The enlarged electric operator then factors into the \(D_b\) for \(b\in I\) and one electric operator \(D_0\) on the remaining edges. Indeed each remaining site projection uses links of just one factor. Factor the magnetic half into the \(M_b\), the \(M_0\) of faces entirely on the remaining links, and the crossing faces touching at least one marked block. There are at most \(C\sum_{b\in I}v_b^{2/3}\) such faces.

Use the two independent boundary expansions of §8.2 for the last faces. For each term the unmarked operator has Schatten p norm at most
\(\|M_0D_0M_0\|_p\)
by Hölder on \(D_0^{1/2} M_0\), the bounded multiplication in the middle and \(M_0D_0^{1/2}\). For each marked factor the p norm is at most the Hilbert–Schmidt norm for \(p\ge2\).

To sum the terms, use (20) pointwise at cost \((\pi_b(\alpha)\pi_b(\beta))^{-1/2}\) for block b. A single face label can occur in several neighboring blocks, including three at a corner. Even using the upper bound four, for either magnetic expansion the total loss per face is at most
\[
            \sum_\nu |c_\nu|\pi(\nu)^{-2}
                =\left(\sum_\nu|c_\nu|^{1/4}\right)^2
                   \sum_\nu |c_\nu|^{1/2}
                \le C(1+t)^C,
\]
where \(\nu\) ranges over nonzero terms of that face. This explains the fourth roots in §8.2. Thus each nonempty I contributes in Schatten p norm at most
\[
   \exp\left[-K\sum_{b\in I}v_b+
              C\log(2+t)\sum_{b\in I} v_b^{2/3}\right]\,
            \|M_0D_0 M_0\|_p\prod_{b\in I}\|T_b\|_p               \tag{21}
\]
using \(\|T_b\|\le\|T_b\|_p\).

It remains to compare the last product to the original \(\|T\|_p\). Its p-th power is an ordinary integral with the listed crossing magnetic faces removed in all p layers, and temporal rungs at the dropped boundary sites fixed to identity in all p steps. Relax the pins by restricting each such rung to a chord ball of radius \(1/t\) about identity. The log integrand varies by at most a constant per relaxed rung, by bounded incidence and the Lipschitz bound for each unscaled face price. Haar volume costs at most a factor \(C t^3\) per rung. Therefore the pinned integral is at most the unpinned one times \(\exp[Cp\log(2+t)\sum_{b\in I}v_b^{2/3}]\). PU (3) on the resulting ordinary p-ring removes the remaining comparison at the same order of cost. Taking the p-th root, this only enlarges C in (21) when replacing the product of norms by \(\|T\|_p\).

For all sufficiently large t the relative bound in (21) is now at most \(\prod_{b\in I} e^{-K v_b/2}\). Summing over the nonempty sets gives at most
\[
              \prod_b(1+e^{-K v_b/2})-1 .
\]
Since \(v_b\ge t\), \(\log m\le C_0t\) and the number of blocks is at most V, this is at most \(m^{-a-2}\) for sufficiently large fixed K. The estimates are uniform in even \(p\ge6\), hence also at infinity by passage to the limit. The power telescope in §6 proves (1). The product rank is at most \(e^{C_a\sum_b v_b}=e^{C_a V}\). The filter has a diagonal description on the full physical spin network by restricting its action to invariant tensors at the remaining boundary sites. Those invariant tensors were never selected or frozen in the local choices.

### 8.5. Finite selection by successive conditional averages

For completeness the selection need not sample from the infinite boundary expansions. In the proof of (20) restrict all the face terms while selecting to \(j\le t^2\) and retain their original fourth-root probabilities as subprobabilities. The conditional mean argument for these finite vectors uses exactly the same bounds. The squared norm error target can be enforced deterministically by successively choosing the next index that minimizes the remaining conditional mean squared error of the finite average. Such a choice exists by averaging over the finite distribution. This uses real local Gram data. It gives no bit-cost guarantee.

There is a small issue in extending those selections to the infinite tail. For very small \(s_i\) the weights could be very large. Before the deterministic choice discard every kept index with finite-vector \(s_i<e^{-C'v_b\log t}\). There are at most \(e^{C v_b\log t}\) original indices under the dimension cutoff, by counting all link matrix coefficients. Choose \(C'\) sufficiently large in terms of this bound, (18) and K. By (19) this additional omission costs at most a fixed small fraction of the target in (20). The resulting norm of \(F_b\) is at most \(e^{C'v_b\log t}\), since \(s\le L_b\le1\). For any boundary pair the norm in (20) before squaring is at most \(L_b(1+\|F_b\|)\) by the Hilbert–Schmidt product estimate. Under the full probability the omitted boundary pairs have mass at most \(e^{-c t^2\log t}\) by §8.2, absorbing this factor and giving the required conclusion with slack by starting at K increased by one. The local operator \(T_b\) and its magnetic multipliers are still the exact continuous ones.

**Resume here.** The filters in §8 select complete interior spin-network indices using local data. The estimate controls the full thermal multiplicity through repeated use of that filter. Determining the actual normalized trace of the interacting block transfer, including the boundary tensors, is the next separate problem. No smallness of that trace follows from the rank bound.


## 9. A finite prescription for the local data

Assume t rational. There is a finite transfer satisfying (1), with the local rank and total rank bounds of §8, for which the **local tensor description** can be constructed in bit cost polynomial in m and the input length of t. The polynomial depends on a and the scaling bounds. A spatial block has \(m^{O(1)}\) retained local dimension and the indices between spatial neighbors have combined size \(\exp[O(t^{2/3}\log t)]=m^{o(1)}\) per adjacent pair. This statement concerns the construction of the data. It gives no such cost for the eigenvalues of the whole array.

### 9.1. First approximate the unfiltered transfer

For \(c=t\) on electric faces and \(c=t/2\) on each spatial half use
\[
                 p_c(u)=
           \frac{\sum_{j=0}^{d}[c(1+u)]^j/j!}
                {\sum_{j=0}^{d}(2c)^j/j!},
                \qquad d=\lceil t^2\rceil .
\]
The argument u is the real quaternion part of a face product. These functions are positive and at most one. Their relative errors against \(e^{-c(1-u)}\) are bounded by \(\eta=e^{-c' t^2\log t}\) uniformly for large t by the exponential series tail. The single-link electric convolution is positive semidefinite because all powers of the defining normalized character have nonnegative character coefficients. Let \(T_*\) denote the resulting transfer. It preserves the same plane symmetries.

On one step the kernel is within factors \(e^{\pm CV\eta}\) of the original pointwise. The norm ratio is between the same bounds by taking nonnegative functions in the Rayleigh quotients. In particular \(\log(1+S_m)\) changes by \(O(mV\eta)\). For the full list, the pointwise comparison on the half-time kernels gives
\[
       \|T_*^{m/2}-T^{m/2}\|_2
            \le(e^{CmV\eta}-1)\sqrt{\operatorname{Tr}T^m}.
\]
Squaring and using Hilbert–Schmidt Hölder gives relative trace-norm error \(O(mV\eta)\) for the powered operators. Both estimates are smaller than any specified inverse power of m. This comparison precedes the insertion of possibly large local weights.

### 9.2. Local estimates with finite labels

Use §8 with \(T_*\) in place of T. The slopes of the logarithms of the replaced face factors are bounded by \(c\) in u by differentiating their finite sums. The comparisons for (18) hold with fixed enlarged constants by termwise multiplicative control of the raw Rayleigh quotient and projected diagonal. In §8.4, for the comparison of the ordinary erased integral with the ordinary full integral, first use the uniform comparison to true weights in each, then PU (3). Taking p-th roots adds at most \(e^{CV\eta}\) to the bound as a multiplicative factor, uniformly in p. All other steps in (21) go through with the following finite substitutions.

* Expand a crossing half face in normalized characters and then matrix entries as in §8.2. The coefficients on normalized characters are nonnegative, rational and sum to one by evaluation at identity. Dimensions are at most \(d+1\). Use a uniform distribution over the nonzero individual matrix terms. There are polynomially many per face and the sum of absolute coefficients is polynomial in t, so \(\sum_\nu |c_\nu|\pi(\nu)^{-2}\) is still polynomial.
* The range of \(D_b^{1/2}\) has degree at most d in each link representation, writing degree for dimension minus one. This follows from the finite electric polynomial and commutation with partial site averaging. Multiplication by \(M_b\) and \(u_\alpha\) adds at most \(4d\) per link since each incident spatial square occurs once. One may include all dimensions at most \(10d+1\) in the local selection, with no tail error. The individual factor \(P_i\) is taken as in §8.1, leaving boundary end factors free.
* Consequently the \(G_i,s_i\) of §8.3 are finite data. Their total \(\tau=\sum_i s_i\le L_b\), and \(\|G_i\|\le s_i\) exactly as before. Indices with \(s_i=0\) have zero vector.

### 9.3. Deterministic choices by prefix sums

Write \(G=\sum_i G_i\). Start with the zero vector E. At the next draw, if \(\tau>0\), choose \(s_i>0\) satisfying
\[
                 \operatorname{Re}\langle E,\tau G_i-s_iG\rangle
                                      \le0.                        \tag{22}
\]
Update \(E\leftarrow E+\tau G_i/s_i-G\). The expressions on the left sum to zero before a choice, and the zero-weight indices contribute zero. The squared norm of the updated E grows by at most \(4\tau^2\). After J choices the average error is at most \(2\tau/\sqrt J\). Use \(F_b=J^{-1}\sum_{\rm draws}(\tau/s_i)P_i\). In the zero case use zero. Choose \(J=2^{C_K v_b}\) with large fixed integer \(C_K\) as in §8.3, so (20) holds.

For each local index i give the link dimensions first and then, in a fixed order, the intermediate dimensions coupling the six ends at each interior site to the singlet. Successively fix a prefix of this list. At each step choose a continuation with positive sum of the \(s_i\)'s and nonpositive partial sum of (22). Such a continuation exists by the same summation argument. There are only polynomially many possible next labels in t. The procedure requires sums over prefixes, not a table of all indices.

### 9.4. Exact local trace arithmetic

Here are details justifying the prefix operations. For an index set I specified by a prefix, use \(P_I=\sum_{i\in I}P_i\) and
\[
        R_{I,\alpha\beta}=M_b\bar u_\alpha P_I u_\beta M_b .
\]
Suppress the stars on the polynomial factors. The required numbers are
\[
 \sum_{i\in I}s_i=\mathbb E_\alpha\operatorname{Tr}(R_{I,\alpha\alpha}D_b),
 \quad
 \left\langle\sum_{i\in I}G_i,\sum_{j\in J'} G_j\right\rangle
      =\mathbb E_{\alpha,\beta}\operatorname{Tr}
              (R_{I,\alpha\beta}^*D_b R_{J',\alpha\beta}D_b).
                                                                    \tag{23}
\]
In (23) the inner product is conjugate-linear in the first entry. These formulas follow by cycling the square roots. They cover the full sum, individual previous choices and each candidate prefix in (22).

Each trace is a contraction on a fixed number of copies of the spatial block with bounded local incidence. We give a rational implementation argument.

1. Use the symmetric power of the defining two-dimensional representation in the unnormalized monomial basis. Its polynomial matrix entries and the diagonal binomial metric or its inverse are rational over the complex numbers with rational real and imaginary parts. Matrix entries of the normalized basis differ by ratios of square roots of binomial coefficients. In (23) each choice of a boundary monomial occurs paired with its conjugate. These normalization constants therefore enter squared and are rational. On each closed face the ratios also telescope. Polynomial character coefficients can be obtained by the ordinary recursion for multiplication by the defining character, or by the polynomial identity for SU(2) characters. All these finite operations involve dimensions \(O(d)\).
2. An edge kernel at prescribed dimension n is \(n\operatorname{Tr}_n(x y^{-1})\). The projections selecting the intermediate labels are rational matrices as well. On the tensor of at most six end factors use the quadratic Casimir for each nested partial tensor product. With imaginary quaternion generators the negative sum of their squares has eigenvalue \(l(l+2)\) in degree l, as follows from the symmetric power representation. Lagrange interpolation on degrees from 0 to the sum of the incident degrees selects a prescribed intermediate label. These nested Casimirs commute by the invariance of each earlier Casimir under simultaneous rotations. Impose degree zero on the final interior tensor. Unspecified labels are summed by the identity in their allowed decomposition. Boundary ends have no such projection. This realizes each prefix using edge and vertex tensors of dimensions polynomial in t. Even if an edge dimension is not yet fixed, its single shared value is summed locally at the two ends.
3. Alternatively viewed as link integrals, every variable in these contractions occurs in a bounded number of polynomial factors of degree polynomial in t. Haar integration of quaternion monomials gives zero for an odd exponent in any coordinate. For even powers \(2k_i\) the moment is \(\prod_i(1/2)_{k_i}/(2)_{\sum k_i}\), obtained by normalizing a four-dimensional standard Gaussian by its independent radius. This evaluates the local integrals by rational arithmetic. Vertex integrations in \(D_b\) have the same form. The polynomial factors, edge end spaces and integration tables have polynomial bit length in t and the input length of t. For instance binomial coefficients and factorials have that property, and the Casimir interpolation uses a polynomial number of factors with integer eigenvalue differences. A common denominator for the entries of an individual local tensor can be obtained by multiplying its polynomially many denominators.
4. Sweep a spatial coordinate, keeping the bounded number of adjacent layers touched by a local factor. A prefix places constraints on the existing edge and vertex labels and introduces no long bonds. The number of indices cut is \(O(v_b^{2/3})\), each of polynomial size in t. Even enumerating all boundary monomials of the two copies costs \(\exp[O(v_b^{2/3}\log t)]\). A common denominator for a partial contraction divides the product of the included tensor denominators, and the number of terms has logarithm \(O(v_b\log(2+t))\). Thus the bit lengths per contraction stay polynomial. Ratios in previous selections can be kept with a product of at most J extra denominators when evaluating (22). There are \(J=e^{O(t)}=m^{O(1)}\) selections per block and only a polynomial number of prefix operations per selection and previous label. This gives the asserted polynomial bit bound.

### 9.5. Retained transfer

Keep the selected local spaces with their boundary factors. One may represent the positive spectrum using \(F T_*\) on their product instead of introducing square roots of the rational weights. On positive retained weights it is similar to \(F^{1/2}T_*F^{1/2}\). A local rational basis of each selected subspace follows by column selection on its rational projectors. Equivalently couple each fixed internal label successively using rational invariant subspaces and the induced positive metrics. In detail, for a fixed list the local space is a product of rank-one interior invariant factors and open boundary factors. Select one nonzero rational vector at each interior rank-one projection, retaining its scalar norm in the metric. There is no need to construct the tensor matrix of all unselected lists. Distinct lists are orthogonal. The remaining transfer entries are given by the same polynomial face and electric tensors. Boundary-site projections and crossing face labels involve \(O(v_b^{2/3})\) links per block. A bounded number of neighboring blocks can meet a face. One may copy its summation index along a bounded tree of neighboring blocks, so the size estimate on shared indices is unchanged. Once the label lists and boundary choices are fixed, the construction of each local tensor uses the same sweep as in §9.4.

Taking the accuracy in §8.4 with a increased by two leaves room for §9.1 and the triangle inequality for sorted lists. This proves the stated finite version for the true Wilson target.

**Resume here.** This construction bounds the size of a local description. It has not been implemented. The whole block network still has exponentially many states. A proof controlling its normalized spectrum at physical sizes would be a distinct result.

## 10. Keeping the original state at a cut

The same estimate yields an approximation of the thermal density on the original space. This is useful when the physical observable has no simple expression in the selected labels.

Write \(A=MD^{1/2}\), so \(T=AA^*\), and put \(B=A^*A,\ B_F=A^*F A\). Section 8.4 gives
\[
       \|B_F-B\|_m\le\epsilon\|B\|_m,\qquad
       \epsilon\le m^{-a-2},\qquad Z_m=\|B\|_m^m .
\]
Leave one cut unfiltered. The positive operator on that cut is
\[
          L=A B_F^{m-1} A^*=T(FT)^{m-1}.
\]
In the power telescope use Schatten exponent \(2m\) for each outer factor and m for each of the \(m-1\) interior factors. Since \(\|A\|_{2m}^2=\|B\|_m\), this gives
\[
   \frac{\|L-T^m\|_1}{Z_m}
      \le\epsilon\sum_{j=0}^{m-2}(1+\epsilon)^j
      =(1+\epsilon)^{m-1}-1.                                      \tag{24}
\]
Normalization at the cut costs at most twice this bound in trace norm, by the trace inequality and positivity of L. The two outer factors return the state to the original space. The argument does not identify individual eigenvectors of the compressed transfer.

More generally choose a subset I of the m cuts and a contraction \(J_i\) on each chosen cut, in cyclic order. At these cuts use \(A^*J_i A\) in both traces. At all other cuts compare \(B_F\) to B. This compares the physical trace with insertions to the trace with the same insertions and F on every unused cut. By Hölder, \(\|A^*J_i A\|_m\le\|B\|_m\). Telescoping the unused cuts gives absolute error at most
\[
                    [(1+\epsilon)^{m-|I|}-1]Z_m .
\]
This bound is uniform over the chosen contractions. With the ordinary partition functions in the respective denominators, the error is \(O(m\epsilon)\) by (1) with the slack of §8.4. The original normalized inserted trace has modulus at most one, again by Hölder.

For §9 apply these arguments first to the starred factors. For (24) add the trace-norm comparison of §9.1. For the inserted traces put \(\delta=e^{CV\eta}-1\) as in §9.1. Before filtering, the self-adjoint difference has kernel bounded in modulus by \(\delta T(x,y)\) on the raw space with the site averages included. Since m is even, its m-th Schatten power is its cyclic trace of length m. Taking absolute values in this integral yields \(\|T_*-T\|_m\le\delta\|T\|_m\). A second telescope, with operator norm at most one for each insertion, costs at most \([(1+\delta)^m-1]Z_m\). Both comparisons retain the prescribed inverse-power accuracy. No estimate here charges a large filter norm against a kernel truncation error.

**Resume here.** With the cut left open the approximation controls cyclic correlations of bounded insertions, including projections with arbitrary multiplicities. An inserted operator may itself be expensive to represent. The missing estimate for the physical count is a bound on the trace outside the leading eigenstate after the interacting blocks are joined.

## 11. Filtering at separated time slices

The suggestion to use a short cylinder on each side of a selected cut came from the second Codex review. In this section t is rational and we use the finite polynomial factors of §9. The only new analytical input is an upper bound on ordinary **periodic** short traces. We specify two options in §11.5. Their conclusions here are conditional on the corresponding paper estimates.

Let h be even, \(6\le h\ll m\), and let the spatial blocks have side lengths in \([\ell,2\ell]\), volume \(v_b\) and surface order \(d_b=v_b^{2/3}\). Take h and \(\ell\) at most polynomial in t, with
\[
       h\ell^2\log(2+t)=o(t),\qquad
       z_b^{\rm per}(h)=
       \log\operatorname{Tr}
          (T_b^{\rm per}/\|T_b^{\rm per}\|)^h=O(t)                 \tag{25}
\]
uniformly, where \(T_b^{\rm per}\) uses the **original** Wilson weights and the three periodic lengths of block b. Assume \(\ell\to\infty\). No divisibility of m by h is needed.

Given a fixed accuracy exponent a, there is a product of nonnegative local weights F on the same complete spin-network labels as in §8 for which
\[
 \begin{split}
       k&=\lfloor m/h\rfloor,\qquad r=m-kh,\qquad
       L=T_*^{h/2}F T_*^{h/2},\\
       W&=T_*^{r/2} L^k T_*^{r/2},\\
       \|W-T^m\|_1&\le m^{-a} Z_m,\qquad
       \left|\log\frac{\operatorname{Tr}W/\|W\|}{1+S_m(T)}\right|
                     \le m^{-a}.                                 \tag{26}
 \end{split}
\]
Local ranks and the local construction cost are polynomial in m, with polynomial dependence on the input length of t for the cost. More precisely, if \(U_b\ge z_b^{\rm per}(h)\) are prescribed upper bounds of order t, the product rank can be taken to satisfy
\[
           \log\operatorname{rank} W
               \le \sum_b\left(2U_b+C_a t+o(t)\right).             \tag{27}
\]
For the construction use simple computable upper bounds as specified below. Constants in \(C_a\) may use the scaling bounds on m. They are independent of constant multiples used to enlarge \(\ell\) in (25). All comparisons include the full sector multiplicities.

### 11.1. Estimating the block price

Write \(H_b=M_{b,*}D_{b,*}M_{b,*}\) for the finite block operator with only the interior site projection. We claim that
\[
       \log\frac{\operatorname{Tr}H_b^h}{\|H_b\|^h}
           \le z_b^{\rm per}(h)
                 +O\big(h d_b\log(2+t)+h v_b\eta\big),             \tag{28}
\]
with the Taylor error \(\eta\) of §9.1.

Identify the assigned links with the links of the periodic box by relabeling the far endpoints of the outward positive bonds. All internal faces stay the same. The additional periodic faces wrap across the boundary. At an interior vertex no relabeling affects the incident links. Thus \(H_b\) has the periodic spatial wrap faces omitted and temporal rungs at the remaining boundary sites fixed to identity. For its h-ring trace, relax these fixed rungs by the radius \(1/t\) argument in §8.4. Use the uniform polynomial comparison on this block, then PU (3) on the ordinary periodic box for the deleted faces. This bounds the log numerator of (28) by the periodic log numerator plus the indicated error. There are \(O(hd_b)\) relaxed rungs and deleted faces in the ring.

For the norm first insert the missing periodic site averages in the electric factor. They commute with all the electric convolutions and the existing interior averages, so this decreases the quadratic form. The resulting operator has nonnegative kernel. Inserting the missing spatial half weights, each between zero and one, can only decrease its norm by the positive-kernel Rayleigh principle. The last operator is the periodic polynomial transfer. Its norm is at least \(e^{-Cv_b\eta}\|T_b^{\rm per}\|\) by the uniform kernel comparison. This proves (28). In particular its error is \(o(t)\).

### 11.2. One marked block

Let \(q=h/2\). Expand the crossing spatial half weights at both ends of each of the q steps on one side of the selected cut. Use the finite boundary expansions of §9.2 and denote the monomial multipliers on b by \(u_{\alpha,j},v_{\alpha,j}\), one on either end of step j. The block factor is
\[
       C_\alpha=\prod_{j=1}^{q}(u_{\alpha,j} H_b v_{\alpha,j}).
\]
The order runs from the selected cut to the outer end in the written matrix product. On the other side use the adjoint expansion. All multipliers are contractions. Hölder with exponent h for each \(H_b\) gives
\[
        \|C_\alpha\|_2^2\le\operatorname{Tr}H_b^h .
\]
Use the product label law over the \(O(h d_b)\) incident half faces. Set \(Y_{i,\alpha}=P_i C_\alpha\) and define \(G_i,s_i,\tau\) by §§8.3 and 9.2. Now \(\tau\le\operatorname{Tr}H_b^h\). The output at the selected cut has degree \(O(t^2)\) on each edge because the final electric convolution already imposes the finite cutoff and only the adjacent magnetic half and its crossing multipliers follow it. All projections in the sum are therefore covered by the dimension cutoff of §9.2.

For any fixed K choose J a power of two with
\[
                   \log J=2U_b+2(K+1)t+O(1).
\]
By (28), the same selection rule (22) yields
\[
  \left(\mathbb E_{\alpha,\beta}
     \| C_\alpha^*(F_b-\Pi_b) C_\beta \|_2^2\right)^{1/2}
                \le 2\tau/\sqrt J
                \le e^{-Kt}\|H_b\|^h .                            \tag{29}
\]
Boundary dimensions cost \(\exp[O(d_b\log(2+t))]\) per selected label. This gives the local contribution to (27). Rounding an upper bound on \(\log J\) upward to an integer number of binary digits changes the fixed slack by at most a constant.

### 11.3. Returning to the actual ring

Put \(p=m/h\). For a nonempty marked set I in the expansion of \(F-\prod_b\Pi_b\), relax the boundary site projections of its marked blocks. To justify this over q steps, let \(\widehat T\) use only the remaining site projections and P be the product of all dropped ones. The gauge invariance of the **unexpanded** full magnetic factor gives
\(T_*^q=P\widehat T^q=\widehat T^q P\).
Hence in the sandwich the two copies of P can be moved to the outside and dropped for an upper norm bound. The unmarked \(\Pi_b\)'s were already omitted as in §8.4. Keep the marked \(\Pi_b\)'s inside \(F_b-\Pi_b\).

After expanding the crossing faces, the factor on the remaining links on either side has \(2p\)-norm at most \(\|H_0\|_{hp}^{q}\) by Hölder. Here \(H_0\) is the remaining one-step operator with only the retained projections and its internal faces. For each marked block bound the p-norm by the Hilbert–Schmidt norm, since \(p\ge2\). Use (29) pointwise with inverse square roots of the label probabilities. The counting of §8.4 pays the same polynomial cost per half face, including at corners. Thus the norm of this term is at most
\[
      \exp\!\left[C h\log(2+t)\sum_{b\in I}d_b-Kt|I|\right]
            \|H_0\|_{hp}^h \prod_{b\in I}\|H_b\|_{hp}^h .         \tag{30}
\]
The product of norms raised to p is an ordinary integral at length \(hp=m\), with just the described spatial deletions and boundary pins. Perform the comparison of §8.4 and §9.2. The p-th root costs another factor
\(\exp[C h\log(2+t)\sum_{b\in I} d_b+C h V\eta]\)
relative to \(\|T_*^h\|_p\). This explains why p itself need not be an integer. Since \(h V\eta=o(1)\), (25) and summation over marked sets give
\[
           \|L-T_*^h\|_p\le\epsilon\|T_*^h\|_p,\qquad
                   \epsilon\le m^{-a-3}
\]
for K large enough. The construction is independent of p. Repeating the norm comparison at \(p'=j/h\) for even integers \(j\to\infty\) gives the same inequality at infinity.

Telescope \(L^k-(T_*^h)^k\) between the two remaining powers in W. Use exponent p on the k factors and \(2m/r\) on the outer two when \(r>0\). Their reciprocal exponents sum to one. This yields
\[
 \|W-T_*^m\|_1\le [(1+\epsilon)^k-1]\operatorname{Tr}T_*^m .
\]
The identical telescope in operator norm has \(\|T_*\|^m\) on the right in place of the trace. This latter comparison matters even if the thermal count is large. Apply §9.1 to obtain (26) with the stated slack. The trace-norm comparison holds on the original space, and the sum of absolute sorted eigenvalue errors over sectors follows as in §6.

### 11.4. Local computation

For a prefix projection \(P_I\) the summed vector now has components \(C_\alpha^*P_I C_\beta\). Use the two direct trace formulas
\[
 \sum_{i\in I}s_i=\mathbb E_\alpha\operatorname{Tr}(C_\alpha^*P_I C_\alpha),\qquad
 \left\langle\sum_{i\in I}G_i,\sum_{j\in J'}G_j\right\rangle
  =\mathbb E_{\alpha,\beta}\operatorname{Tr}
       (C_\beta^*P_I C_\alpha C_\alpha^*P_{J'} C_\beta).
\]
The local arithmetic of §9.4 still applies. The number of temporal layers is now \(O(h)\). Sweeping a spatial coordinate cuts \(O(hd_b)\) indices of polynomial dimension in t. Enumerating the boundary terms also takes at most \(\exp[O(h d_b\log(2+t))]\) choices. Both costs are \(e^{o(t)}\). The bit lengths are polynomial in the input length and t per contraction, since \(hv_b\) is polynomial in t. With \(J=e^{O(t)}\) the successive selections still cost polynomially in m.

To represent the nonzero spectrum, let \(X_s=F^{1/2}T_*^s F^{1/2}\) on the selected product space. Write \(D_0=F^{1/2}T_*^{h/2}\) temporarily, so \(L=D_0^*D_0\). Cycling the end factors of W gives the nonzero eigenvalues of \(X_h^{k-1}X_{h+r}\), counting multiplicities. Indeed the middle product is \((D_0D_0^*)^{k-1}\) and \(D_0T_*^rD_0^*=X_{h+r}\). On the support of F a simultaneous similarity replaces \(X_s\) by \(FT_*^s\) restricted to that support. The two required elementary tensors have temporal depth less than \(2h\) and obey the same width estimate. This representation also proves (27). None of these constructions diagonalizes their global product.

### 11.5. Two quantitative choices

The inputs used separately below can be located at these pins. Both are ancestors of the present worktree.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show f19b5105d:"$N"/YM-SEED71qvzxol-short-thermal-asymptotic.md | sed -n '1,32p'
git show 35ddf9a72:"$N"/YM-SEED71qvzxoh-all-polynomial-widths.md | sed -n '1,36p;173,181p'
~~~

* **OL (2).** Fix rational \(0<\beta<1/26\), take even \(h\sim t^\beta\) and \(\ell=\lceil C t^{1/3}h\rceil\) for a fixed large integer C. Use any fixed OL exponent between \(\beta\) and \(1/26\). Then \(h\ell^2\log(2+t)=o(t)\) and \(z_b^{\rm per}(h)=(\pi^2/15+o(1))v_b/h^3\) uniformly. For any fixed \(\xi>0\) take \(U_b=u v_b/h^3\) with rational \(\pi^2/15<u<\pi^2/15+\xi/4\). Since \(\sum_b t\le V/(C^3 h^3)\), first fixing K and then choosing C large gives
\[
              \log\operatorname{rank} W
                    \le (2\pi^2/15+\xi)V/h^3.                     \tag{31}
\]
The polynomial cost depends on \(\xi\). To get \(2\pi^2/15+o(1)\) by letting C grow would require revisiting that cost.
* **OH, preliminary width .10.** Use only its bound (1) at the first width, as stated at the end of OH §5. Set \(h=2\lceil3\lfloor t^{1/10}\rfloor/4\rceil\) and \(\ell\asymp t^{1/3}h/(\log t)^{1/3}\). Then \(h\ell^2\log(2+t)=O(t^{29/30}(\log t)^{1/3})=o(t)\). The bound \(z_b^{\rm per}(h)\le C v_b\log(t)/h^3\) gives \(U_b=C't\) for a sufficiently large fixed integer \(C'\). This yields
\[
               \log\operatorname{rank} W
                       \le C_a V\, \frac{\log t}{t^{3/10}} .       \tag{32}
\]
Only an asymptotic upper bound is claimed. One can use the binary length of \(\lceil t\rceil\) for the logarithm in the choice of spatial length. In both options the number of binary digits specifying J can be rounded up with fixed slack using rational constants. These choices need no computation of a block vacuum.

The gain in (31) and (32) is that the logarithm of the product rank is \(o(V)\) with a **local spin-network construction**. Global spectral truncation bounds such as OH §6 have a different scope and can give smaller total ranks.

**Resume here.** To pass the physical test using (26), it would suffice to bound \(\log(\operatorname{Tr}W/\|W\|)\) by \(\log(1.030)-m^{-a}\). The local rank estimates still permit an unbounded number of thermally significant excitations. They supply no such inequality.

## 12. One short trace in the size bound

We can replace \(2U_b\) in (27) by \((1+2/n)U_b\) for any fixed even integer \(n\ge4\). The constant on t can depend on n. This sharpens (31) to
\[
       \boxed{\displaystyle
        \log\operatorname{rank} W\le(\pi^2/15+\xi)V/h^3}           \tag{33}
\]
for each fixed \(\xi>0\) under the same OL input. The selection is deterministic and still has polynomial local construction cost. No claim of a lower bound on rank is made.

### 12.1. A finite matrix estimate

For self-adjoint finite matrices E and Y we use
\[
   \operatorname{Tr}(E+Y)^n\le
    \operatorname{Tr}E^n + n\operatorname{Tr}E^{n-1}Y
      +c_n\left(\operatorname{Tr} E^{n-2}Y^2+
                               \operatorname{Tr}Y^n\right).       \tag{34}
\]
One may take \(c_n=n^2 2^n\). Here is a proof accounting for noncommutation. For real x and y the Taylor remainder of \(x^n\) about y is at most
\(n^2(x-y)^2(|y|^{n-2}+|x|^{n-2})\).
Take x in an eigenbasis of \(E+Y\), y in one of E, weight each pair by the squared modulus of the overlap and sum. The linear term becomes the one in (34). Each factor \((x-y)^2\) times the squared overlap is the squared modulus of the corresponding matrix entry of Y between the two bases. Thus the remainder is bounded by
\[
       n^2\left(\operatorname{Tr} E^{n-2}Y^2
                    +\|(E+Y)^dY\|_2^2\right),\qquad d=n/2-1.
\]
For \(0\le j\le d\) write \(b_j=\||E|^jY\|_{n/(j+1)}\). These numbers are log convex. For \(1\le j<d\), factor \(Y^*|E|^{2j}Y\) as
\((|E|^{j-1}Y)^*(|E|^{j+1}Y)\)
and use Hölder at exponent \(n/(2j+2)\) to get \(b_j^2\le b_{j-1}b_{j+1}\). Consequently \(b_j\le b_0^{1-j/d}b_d^{j/d}\), with zero cases by continuity. The same norms apply to \(E^jY\).

Each word in \((E+Y)^dY\) factors into runs \(E^{j_i}Y\) with \(\sum_i(j_i+1)=n/2\). Its Hilbert–Schmidt norm is bounded by \(\prod_i b_{j_i}\). Put \(\theta=\sum_i j_i/d\in[0,1]\). The product is at most
\[
                   (b_0^{n/2})^{1-\theta} b_d^\theta .
\]
There are \(2^d\) words, \(b_0^n=\operatorname{Tr}Y^n\) and \(b_d^2=\operatorname{Tr} E^{n-2}Y^2\). This proves (34) with the indicated integer constant.

### 12.2. Combining the boundary data into positive matrices

In the finite setting of §11.2 view the array \(G_i\) as a matrix on a direct sum of input spaces by including its probability factors,
\[
      (G_i)_{\alpha\beta}
       =\sqrt{\pi_b(\alpha)\pi_b(\beta)}\, C_\alpha^*P_i C_\beta .
\]
Here and below the label set contains only positive probabilities. All these operators are supported in a common finite-dimensional space by the link degree cutoffs. Each matrix is positive semidefinite and has trace \(s_i\). Let
\[
   G=\sum_i G_i,\qquad \tau=\operatorname{Tr}G,\qquad
   \Lambda_b=\|H_b\|^h,\qquad R=\max(1,\tau/\Lambda_b).
\]
Then \(\|G\|\le\Lambda_b\). Indeed the map from the direct sum sending \((f_\alpha)\) to \(\sum_\alpha\sqrt{\pi_b(\alpha)} C_\alpha f_\alpha\) has norm at most \(\max_\alpha\|C_\alpha\|\le\|H_b\|^{h/2}\), and G inserts \(\Pi_b\) between this map and its adjoint. By (28), \(\log R\le U_b+o(t)\).

For \(\tau>0\) let \(X_i=\tau G_i/s_i\) on positive labels. Start at \(E=0\). At each step choose an i with \(s_i>0\) for which
\[
  \operatorname{Tr}\big[
       (n E^{n-1}+2c_n\tau E^{n-2})(\tau G_i-s_i G)
                    \big]\le0,\qquad E\ \leftarrow\ E+X_i-G .      \tag{35}
\]
The test is real. Its left sides sum to zero and vanish at zero labels. The zero case \(\tau=0\) needs no draws.

For \(Y=X_i-G\), positivity and the trace bounds yield
\(Y^2\le 2\tau(X_i+G)\)
in quadratic forms and \(\operatorname{Tr}Y^n\le(2\tau)^n\) by the trace norm. Use (35) to replace \(X_i\) by G in the linear term and the term with \(E^{n-2}X_i\) **together** in the upper bound (34). Thus
\[
 \operatorname{Tr}(E+Y)^n
       \le\operatorname{Tr} E^n+
             4c_n\tau\operatorname{Tr} E^{n-2}G+c_n(2\tau)^n .
\]
The trace in the middle is at most
\((\operatorname{Tr} E^n)^{1-2/n}
  (\operatorname{Tr}G^{n/2})^{2/n}\)
by Hölder, and \(\operatorname{Tr}G^{n/2}\le\tau\Lambda_b^{n/2-1}\). With \(f_j=\operatorname{Tr}(E_j/\Lambda_b)^n\) after j choices,
\[
           f_{j+1}\le f_j+
             C_n(R^{1+2/n} f_j^{1-2/n}+R^n).
\]
Sum up to a maximizing index among \(0,\ldots,J\) and call the maximum f. Either \(f\le2 C_n J R^n\) or \(f^{2/n}\le2 C_n J R^{1+2/n}\). In particular for \(J\ge R\),
\[
 \frac{\|E_J\|_n}{J\Lambda_b}
      \le C_n'\left(\frac{R}{J^{1-1/n}}+
                   \frac{R^{1/2+1/n}}{\sqrt J}\right)
      \le 2C_n'\frac{R^{1/2+1/n}}{\sqrt J}.                        \tag{36}
\]

### 12.3. Cost and assembly

Take
\[
              \log J=(1+2/n)U_b+2(K+1)t+O(1)
\]
and the same weights as in §11.2. By (36), \(\|E_J/J\|_n\le e^{-Kt}\Lambda_b\) for large t. Its \((\alpha,\beta)\) block is exactly
\(\sqrt{\pi_b(\alpha)\pi_b(\beta)}\,C_\alpha^*(F_b-\Pi_b)C_\beta\).
Every block is obtained by left and right contractions. Thus for \(p\ge n\) the p-norm of the unweighted block has the upper bound used in (30), with the same two inverse square root factors. The remainder of §11.3 is unchanged since \(m/h\to\infty\). This step uses the individual blocks of the matrix and requires no coupling assumption on the labels of adjacent blocks.

Choice (35) uses only traces linear in the candidate \(G_i,s_i\), so prefix sums work exactly as in §9.3. On expanding E, the trace consists of products of at most n matrices arising from prefix projections, previous selections or the full set. There are at most \((J+1)^{O(n)}\) terms per prefix. In each cyclic trace every label contributes its two square roots as a single rational probability. Each monomial on that label occurs with its conjugate. The same rational computation as in §11.4 now uses \(O(nh)\) layers. The index width is \(O(nhd_b)\), and the denominator products for the finitely many previous weights may be raised to power n. For fixed n these are polynomial local bit costs in m and the input length of t. No spectral norm, vacuum vector or eigenbasis is required in the selection rule.

Finally in the OL choice of §11.5, first fix n and the rational u so that
\((1+2/n)u<\pi^2/15+\xi/2\).
Choose the side multiplier C large enough to absorb the remaining multiple of t per block. This proves (33). The number of global states allowed by (33) is still exponentially large in \(V/h^3\).

**Resume here.** The estimate (36) uses the ordinary short-cylinder trace and controls the sign and neutral subspaces together. A next question is whether the contraction of the selected labels over long time can be bounded relative to its leading eigenvalue with an error independent of volume. Equation (26) specifies the accuracy needed at the physical time.

## 13. The cost of a plain spin cutoff and a map back to physical states

For context, [Mihajlovic, §41](https://arxiv.org/html/2611.11534v1) discusses fidelity under a hard electric cutoff for a Hamiltonian with a vacuum plaquette estimate. Here we work directly with the isotropic Wilson **transfer**. We allow arbitrary sparse lists with no upper bound on the dimensions. The following proof uses (14), independently of that Hamiltonian argument, OL and OH.

### 13.1. The number of typical dimension lists

Measure the dimensions X on the nonwrapping chords of §7.1. Their number of coordinates is \(k'=2V+1-O(m^2)\). For a prescribed list x write \(P_x\) for its projection with every other label unrestricted. For all p in (14) and at infinity,
\[
    \|A^*P_x A\|_p\le \Theta\|B\|_p,\qquad
             \Theta=\exp(CV)t^{-V}.                               \tag{37}
\]
Here A and B are the factors of §1. Indeed at each measured edge use the cosine orthogonality formula
\[
        1_{\{N_e=x_e\}}=\frac{2}{\pi}
           \int_0^\pi \cos(x_e\theta)\cos(N_e\theta)\,d\theta .
\]
Dimensions are positive integers. For all other angles set \(\theta=0\). By (14) the one-coordinate factor after integration is at most
\[
      C\int_0^\pi(1+\sqrt t\,\theta)
             e^{-ct r_e^{-18}\theta^2}\,d\theta
                         \le C r_e^{18}/\sqrt t.
\]
The product costs at most \(\Theta\) by the summable logarithms in §7.1 and \(m^2\log t=O(V)\). Pass to infinity by the Schatten limits. In particular \(\|P_x T P_x\|\le\Theta\|T\|\).

Write \(\lambda=\|T\|\), \(U=T/\lambda\), \(M_j=\operatorname{Tr}U^j\) and \(\rho=U^m/M_m\). Hölder on the cyclic product in the auxiliary space gives
\[
        \Pr_\rho(X=x)\le\Theta,\qquad
        \mathbb E_\rho\exp\!\left[\sum_e N_e/\sqrt t\right]
                                                        \le e^{CV}. \tag{38}
\]
For the second bound use (14) at zero with \(H_*\), and \(e^v\le2\cosh v\) on each edge. Both conclusions hold for the vacuum by taking arbitrarily large even time on the same spatial lattice. Equivalently for a unit top vector use \(AA^*\psi=\lambda\psi\) and the corresponding operator norms. The moment implies that except on a set of probability at most \(e^{-V}\), one of at most \(e^{CV} t^V\) lists suffices. Indeed sum the positive dimensions up to \(C'V\sqrt t\) and bound the number of lists by \(\binom{\lfloor C'V\sqrt t\rfloor}{k'}\). Thus the logarithm of the least number carrying half the probability is \(V\log t+O(V)\). The Shannon entropy has the same estimate. For its upper bound compare to the product over the measured edges of the distributions proportional to \(e^{-n/\sqrt t}\) on the positive integers and use Jensen in (38).

### 13.2. An observer with the entire purifying system

The probability of guessing X from a purification of the thermal state is at most \(\exp(C' V)t^{-V}\), even with an arbitrary quantum measurement. In the canonical purification, the reference state for outcome x including its probability is the transpose of \(\sqrt{\rho}P_x\sqrt{\rho}\). By (37), \(\|U^{1/2}P_x U^{1/2}\|\le\Theta\), so
\[
            \sqrt{\rho}P_x\sqrt{\rho}
                     \le \frac{\Theta}{M_m}U^{m-1}.
\]
Sum its pairing with the transposed effects of any guessing measurement. Since the effects sum to the identity, success is at most \(\Theta M_{m-1}/M_m\). Every other purification gives the same bound by isometry on the reference. Log convexity of power sums and \(M_m\ge1\) give
\[
            M_{m-1}/M_m\le M_1^{1/(m-1)}\le e^{CtV/(m-1)} .
\]
For the last step \(\operatorname{Tr}T\le1\) by the diagonal kernel and \(\lambda\ge e^{-CtV}\) by the constant trial function. The typical list bound shows that even a guess independent of the reference achieves at least \(e^{-C V} t^{-V}\). These are estimates of the leading logarithm.

### 13.3. Failure of the unweighted projection

For any orthogonal projection P supported on D such lists, (37) implies
\[
       \|P T P\|\le D\Theta\lambda,\qquad
       \operatorname{Tr}(\rho P)\le D\Theta,\qquad
       \|P\,1_{\{U\ge u\}}\|^2\le D\Theta/u\quad (u>0).            \tag{39}
\]
Use the positive ordering by the sum of the list projections, then \(U\ge u\,1_{\{U\ge u\}}\) for the final inequality. Thus a plain projection retaining the labels of §7 or §§8–12 has exponentially small squared overlap with the vacuum and every unit superposition in a fixed upper band. In §§8–12 each selected index specifies the link dimensions and the number of possible tuples of indices is at most \(e^{CV}\). This statement concerns the selected product space prior to applying any outer factors.

There is also a price for the weights. If a nonnegative bounded multiplier F supported on those D lists satisfies
\(\|F^{1/2} T^h F^{1/2}\|\ge\lambda^h/2\)
for any integer \(h\ge1\), then
\[
                     \|F\|\ge(2D\Theta)^{-1}.
\]
Indeed \(U^h\le U\) and (39) applies to the support. For §7 this matches the leading term \(V\log t\) in the log upper bound from \(q^{2V+1}\) in (6). The lower bound is for a multiplier compared directly to the true T. The finite construction uses \(T_*\) inside its large weights.

The same lower bound applies to the actual finite weights of §11 with \(T_*\) and \(\lambda_*=\|T_*\|\). It is useful to check this directly, since an additive approximation error can be much larger than \(\Theta\). Repeat (12)–(14) for \(H=I\). The polynomial electric kernel \(p_t(x\cdot y)\) has a finite feature row by using the tensor powers of \((1,x)\) of degrees 0 through the Taylor cutoff with the positive coefficients split into square roots. Average the row over site rotations as in §1. For each of the complex arguments u in this proof, \(|u|\le C\) and \(\operatorname{Re}u\ge-1-C/t\) by bounded incidence and the imaginary radius \(O(t^{-1/2})\). The exponential of \(c(1+u)\) has modulus bounded below by a positive constant for \(c=t,t/2\). The absolute Taylor tail at degree \(\lceil t^2\rceil\) is at most \(e^{-c' t^2\log t}\), by the factorial bound. The relative comparison therefore holds before the gauge averages, even for the row kernel at two complex endpoints with conjugate shifts. In the upper estimates of §7.2 one can bound the absolute values by the real Wilson comparisons there with an extra factor \(e^{CV\eta'}\), \(\eta'=e^{-c't^2\log t}\), absorbed by adjusting C. The real norm and trace denominators compare by §9.1. This proves (37) and (39) on replacing T by \(T_*\). Now \(\|L\|\ge(1-\epsilon)\lambda_*^h\) by §11.3, and L and the weighted sandwich have the same norm. In particular the finite local construction requires \(\log\|F\|\ge V\log t-O(V)\) in aggregate. Large norms can be represented with finite bit lengths. This lower bound alone says nothing about the cost of a different algorithm.

### 13.4. Recovering states by the two half cylinders

Use §11 with a increased to leave slack. Define
\[
             R=F^{1/2}(T_*/\lambda_*)^{h/2},\qquad C=RR^* .
\]
The operator R takes values in the selected product space. For any prescribed fixed \(A_0>0\) the accuracy can be chosen to give
\[
                 \|R^*R-U^h\|\le m^{-A_0}=\delta .                \tag{40}
\]
Indeed §11.3 compares \(R^*R\) to \((T_*/\lambda_*)^h\) directly. The pointwise kernel comparison and positivity give \(\|T_*-T\|\le(e^{CV\eta}-1)\lambda\) by pairing against absolute values of the test vectors. Telescope the two normalized h-th powers, both contractions. This use of the true transfer comparison occurs outside the weights.

Let \(P_E=1_{\{U\ge e^{-E/m}\}}\) for fixed \(E>0\). Then
\[
      \|(R^*R-I)P_E\|\le \delta+1-e^{-Eh/m}.
\]
Hence R preserves inner products on this entire energy interval to that accuracy and its adjoint recovers the vectors there to the same norm error. If an exact isometry on this subspace is desired, use the polar factor of \(RP_E\) restricted to its initial space. Its difference from \(RP_E\) on that space is bounded by the displayed right side for large m, by taking square roots of the compressed positive operator. This assertion does not require a spectral separation inside the interval.

The elementary transfer also obeys for \(j\ge1\)
\[
         \|C^jR-R U^{hj}\|
               \le \sqrt{1+\delta}\,[(1+\delta)^j-1].
\]
Use \(C^jR=R(R^*R)^j\) and telescope. In particular at \(j\le m/h\) this is small for \(A_0>1\). These estimates distinguish the recovery using R and its adjoint from direct projection, whose limitation is (39). The normalization by \(\lambda_*\) in this interpretation is analytical. It is unnecessary for constructing the local tensors. Neither the vacuum nor the number of low-energy labels is supplied as input to the selection.

**Resume here.** On the physical energy interval, (40) gives the action of the compressed transfer on the encoded subspace. This does not determine its dimension or the total thermal weight above that interval. In particular the spin-list uncertainty of §13.1 is a property of the measurement in an individual state as well as in the thermal mixture. It cannot be counted as thermal entropy.
