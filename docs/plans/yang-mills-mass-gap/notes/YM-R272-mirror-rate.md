# YM-R272 | A quantitative bound for the projected Wilson force

## Result

Take the ordinary Wilson field and the opposite force of YM-R266 and YM-R269. Thus the box has time period \(m\) even, spatial sides \(2m\), \(V=(2m)^3\) spatial sites and fundamental \(SU(2)\) coupling \(t\). Write \(X\) for a spatial slice, \(Z\) for the opposite slice and \(G^+\) for the forward step gradient at \(X\). Set
\[
         \Gamma=\mathbb E\left|\mathbb E[G^+\mid X,Z]
                                      -\mathbb E[G^+\mid X]\right|^2 .
\]
For each fixed integer \(p\ge1\) we obtain, for all sufficiently large \(t,m\),
\[
 \boxed{\qquad
    \frac{\Gamma}{tV}\le C_p
        \left(t^{-p/(3p+1)}+m^{-4p/(p+1)}\right) .
 \qquad}                                                           \tag{1}
\]
There is no required relation between \(t\) and \(m\). Constants and the minimum interior box size \(\ell_0(p)\) may depend on \(p\). For \(p=1\) the two terms are \(t^{-1/4}\) and \(m^{-2}\). Taking larger fixed \(p\) gives powers arbitrarily close to \(1/3\) and \(4\), without either endpoint asserted.

The proof uses one embedded box, a conditional square with a spatial predictor, and a bound on the part of the field invisible to interior link variations. A shorter proof of a weaker rate is in Section 7. On a physical sequence \(t\sim a_0\log M,\ m=LM\), (1) alone falls short of the volume power in the trace criterion of YM-R266.

## Labels

**conjectured**. Paper argument with a parallel Codex derivation for independent review. Uses the ordinary moment bound YM-R267 (2), obtained there from YM-R161b (1) and YM-R174 (1), and the finite transfer identity and Gaussian calculation in YM-R269. No numerical measurements, formal verification or physical mass-gap claim.

## Evidence

### 1. Interior links and the common frame

Use a box \(B=\{0,\ldots,\ell-1\}^4\) embedded in the torus, with
\[
             \ell\le\min(m/4,t^{1/4}).
\]
Take \(\ell\) sufficiently large depending only on the fixed orders below. Use a rooted tree from zero with paths in increasing coordinate order, **time first**. Write \(g_x\) for the path transport. For every link \(e=(x,y)\) with ends in \(B\), and every internal positive face \(f\) based at \(x\), put
\[
   \widehat U_e=g_x U_e g_y^{-1},\qquad
   \widehat U_f=g_x U_f g_x^{-1},\qquad
   F_f=\sqrt t\,\operatorname{Im}\widehat U_f .
\]
Use three fixed orthonormal imaginary quaternion components. All cochain norms below are Euclidean sums without volume normalization. Denote the full link-to-face incidence operator of the open box by \(d_B\).

By YM-R267 (2), \(\|\widehat U_f-1\|_{L^s}\le C_s/\sqrt t\) for every fixed \(1\le s<\infty\), uniformly over faces. Appending one positive link to the ordered path to its tail requires at most \(3\ell\) interchanges to give the ordered path to its head. Each interchange costs at most one face chord distance by bi-invariance. Thus
\[
     \|\widehat U_e-1\|_{L^s}\le C_s\ell/\sqrt t,\qquad
     \mathbb E\|F\|^2\le C\ell^4.
\]
For \(z_e=\sqrt t\,\operatorname{Im}\widehat U_e\) we also have
\[
       F=d_B z+\rho,\qquad
       (\mathbb E\|\rho\|^2)^{1/2}\le C\ell^2\,\ell^2/\sqrt t .      \tag{2}
\]
Expand the four factors of the face as one plus their deviations. The linear imaginary terms give the oriented curl, including the sign of each inverse. Products of two or more deviations cost \(O(\ell^2/t)\) in second norm before scaling, by the fourth moments and the deterministic bound two on each deviation. Sum squares over \(O(\ell^4)\) faces.

A relative link is any internal link not tangent to a boundary facet. For a link in direction \(i\) this means that all three transverse coordinates belong to \(\{1,\ldots,\ell-2\}\). Every face incident to a relative link belongs to the box. Let \(d\) denote \(d_B\) on relative links, extending by zero on all other links, and let \(\Pi\) be the orthogonal projection on its range. Put \(Q=I-\Pi\).

We will use a right inverse \(D\) of \(d\) on this range, extended by zero on the orthogonal complement, with
\[
                     dD=\Pi,\qquad \|D\|_{\rm op}\le C\ell .        \tag{3}
\]
Here is a direct proof, one color at a time. For a relative link field \(u\) write \(N=\ell-1\), \(x\) for the spatial coordinates and \(j\) for time. Put
\[
     g(x)=\sum_{j=0}^{N-1}u_0(j,x),\qquad
     v(j,x)=\sum_{a=0}^{j-1}u_0(a,x)-(j/N)g(x).
\]
These scalar potentials have no relation to the group transports. The first vanishes on the spatial boundary, and \(v\) vanishes on the entire boundary. Subtract the link gradient of \(v\) from \(u\) to get another relative field \(u'\) with the same curl and \(u'_0=g/N\). In each spatial direction the difference \(\partial_i g\) is minus the time sum of \((du)_{0i}\), because the spatial links vanish at the bottom and top. Thus
\(\|\nabla_s g\|\le\sqrt N\|du\|\), \(\|g\|\le C\ell\|\nabla_s g\|\) by summing from a spatial boundary, and
\(\|u'_0\|\le C\ell\|du\|\), \(\|\nabla_s u'_0\|\le\|du\|\).
Now \(\partial_0 u'_i=(du)_{0i}+\partial_i u'_0\). Summing from the bottom where \(u'_i=0\) gives \(\|u'\|\le C\ell\|du\|\). All differences here are forward differences on their available intervals. Taking the minimum-norm preimage gives (3).

### 2. A Ward estimate in trace norm

Let \(C_F=\mathbb E[F F^{\mathsf T}]\). Use \(\|\cdot\|_1\) for the trace norm of a matrix, also for rectangular matrices. We claim
\[
        \|(C_F-I)\Pi\|_1\le C\ell^4\,\ell^2/\sqrt t .              \tag{4}
\]
For a relative link \(e=(x,y)\) and color \(a\), vary it by left multiplication infinitesimally by \(g_x^{-1}a g_x\), and write \(\partial_{e,a}\) for this vector field. The ordered path to \(x\) does not use \(e\), so this field has zero Haar divergence. Every path is monotone and every prefix is the prescribed path to its endpoint. Write \(S\) for the total positive Wilson action before multiplication by \(t\). For every scalar input column define the error \(R\) by
\[
           \sqrt t\,\partial_{e,a} S=(d^* F)_{e,a}+R_{e,a}.
\]
Exactly the incident faces occur in this derivative. In the common frame the direct derivative of each face product inserts \(a\) or \(-a\) at the varied link, with the adjacent hatted link factors. Replacing those factors by one has error \(O(\ell/\sqrt t)\) in each fixed moment norm, in particular in fourth norm. The derivative of a face's conjugating path has zero effect on its price. By differentiating \(|\widehat U_f-1|^2/2\), the price derivative multiplied by \(\sqrt t\) is therefore its signed \(F_f\) component up to \(O(\ell/\sqrt t)\) in second norm. In particular
\[
                      (\mathbb E\|R\|^2)^{1/2}
                               \le C\ell^2\,\ell/\sqrt t .
\]

For each column, Haar integration by parts in the full law gives the matrix equality
\[
          (C_F-I)d
             =\mathbb E[t^{-1/2}\partial F]-d-\mathbb E[F R^{\mathsf T}].
                                                                    \tag{5}
\]
The derivative matrix has output rows indexed by scalar faces and columns by the indicated link variations. There is a potential nonlocal term here, because \(\partial F\) differentiates the conjugating paths. If the path to the base of a face contains \(e\), its prefix before \(e\) is exactly the path to \(x\) in the tree, and the occurrence is forward. Thus \((\partial_{e,a}g_{\rm base})g_{\rm base}^{-1}=a\) in this case and is zero otherwise. The contribution is the imaginary part of a commutator with \(a\) after removing the factor \(\sqrt t\). Its expectation vanishes exactly, since a common conjugation at the root leaves the law invariant and hence \(\mathbb E\widehat U_f\) is real. No independence between the frame and that face is needed.

The remaining expectation minus \(d\) in (5) has \(O(\ell^4)\) possible nonzero entries with size \(O(\ell/\sqrt t)\), by the direct insertion calculation. Bound its trace norm by the sum of the entry magnitudes. For the last term in (5) use
\[
       \|\mathbb E[F R^{\mathsf T}]\|_1
         \le(\mathbb E\|F\|^2)^{1/2}(\mathbb E\|R\|^2)^{1/2}
         \le C\ell^4\,\ell/\sqrt t .
\]
This rank-one estimate inside the expectation avoids a dense entry count. Multiplying (5) by (3) proves (4). In particular
\[
             C_F=\Pi+Q C_F Q+E,\qquad
                    \|E\|_1\le C\ell^4\,\ell^2/\sqrt t ,            \tag{6}
\]
by expanding in the two orthogonal projections and using the transpose of (4).

### 3. Harmonic terms in the open box

Let \(C_\infty\) be the compression to the internal faces of the infinite-lattice orthogonal curl projection, with all three colors as in YM-R267. Then
\[
                       C_\infty=\Pi+H,\qquad 0\preceq H\preceq I .
\]
Indeed a relative link field extended by zero to the lattice has exactly its internal curl, zero on every other face. The compression therefore fixes the range of \(\Pi\), and it is a positive contraction. Every face field in the range of \(H\) has zero next exterior derivative on each elementary cube of the box. This follows because the infinite projection has values in the closure of exact curls and the identities on each fixed cube pass to that closure. Also \(d^* H=0\).

Similarly, for every realized field, put \(h=Q d_B z\) from (2). This is a difference of two exact box curls, and \(d^* h=0\). We have
\[
         Q F=h+Q\rho,\qquad \mathbb E\|h\|^2\le C\ell^4              \tag{7}
\]
by (2) and \(\ell^2\le\sqrt t\). No such closure is asserted for the nonlinear field \(F\) itself.

Each scalar component of a field in the range of \(H\), and of \(h\), is lattice harmonic away from the boundary. Indeed the sum of the two products of exterior difference and its adjoint on faces is the scalar positive nearest-neighbor Laplacian componentwise. On the full lattice this follows by exterior multiplication by \((e^{ik_j}-1)_j\) and contraction by its conjugate, whose anticommutator is the squared symbol norm. The resulting stencil is the same in the box wherever the incident cubes and links are interior, in particular at distance at least two lattice steps from all boundary facets. For fixed \(p\) choose \(\ell_0(p)\) so the nested central margins used below accommodate all these stencils and their iterated differences. The two products vanish there by the preceding closed and coclosed identities.

Here are the interior estimates used below. Fix nested central subboxes with distance from each other and the outer boundary at least a fixed positive fraction of \(\ell\). For a scalar harmonic component \(u\) and fixed difference order \(j\),
\[
          \|\nabla^j u\|_{\rm inner}\le C_j\ell^{-j}\|u\|_{\rm box},
              \qquad
          |u(x)|\le C\ell^{-2}\|u\|_{\rm box}
                         \quad(x\text{ in a central subbox}).       \tag{8}
\]
The first inequality for \(j=1\) follows by summation by parts against \(\chi^2 u\) with a smooth lattice cutoff \(\chi\) supported in the harmonic region, equal to one on a slightly smaller box. In the sum over unordered neighboring sites use
\[
 (u_x-u_y)(\chi_x^2 u_x-\chi_y^2 u_y)
     =(\chi_x u_x-\chi_y u_y)^2-u_x u_y(\chi_x-\chi_y)^2 .
\]
The differences of the cutoff are \(O(1/\ell)\). Iterate on nested boxes since differences are harmonic further inside. Fixed fractions for the intermediate margins can depend on \(j\). For a cutoff sampled from a smooth compactly supported function in coordinates scaled by \(\ell\), the same bounds hold on all of \(\mathbb Z^4\) for \(\chi u\) extended by zero, by the product rule for differences. For the second estimate use such a cutoff equal to one near the test site, with the first bound through order three. With \(\omega(k)=\sum_{j=0}^3|e^{ik_j}-1|^2\), Parseval bounds
\(\int(1+\ell^2\omega)^3|\widehat{\chi u}|^2\) by \(C\|u\|_{\rm box}^2\).
Also \(\int(1+\ell^2\omega)^{-3}\le C\ell^{-4}\) in dimension four by comparison with the Euclidean squared frequency. Fourier inversion and Cauchy–Schwarz give (8).

In particular every central diagonal entry of \(H\) is at most \(C\ell^{-4}\). Apply (8) to the image of any unit vector under \(H^{1/2}\), which is a contraction with range in the harmonic subspace just described, and square the supremum of the indicated coordinate.

### 4. A spatial predictor suppressing the harmonic part

Use the spatial Fourier multiplier of YM-R269. In spatial frequency \(k\in[-\pi,\pi]^3\), write
\[
  \kappa=\sum_{i=1}^3|e^{ik_i}-1|^2,\qquad
  \sigma=\sqrt{\kappa(\kappa+4)},\qquad
  {\cal P}(k)=-\frac{\sigma}{2\kappa}d_s(k)^*,\qquad
  {\cal P}_R(k)={\cal P}(k)(1-e^{-R^2\kappa})^p \quad (1\le R\le\ell).
\]
Here \(d_s\) is the spatial link-to-face curl. Set the multipliers to zero at the excluded point \(k=0\). Their norms are bounded by \(\sqrt{\kappa+4}/2\) and they act identically on each color. Use normalized Haar frequency integrals.

Use a scalar smooth cutoff \(\eta\) on the input face bases, sampled in coordinates divided by \(\ell\), equal to one on \([1/3,2/3]^4\) and supported inside \((1/4,3/4)^4\). Take the output bases \(O\) in \([3/8,5/8]^4\) in the same coordinates, with all three spatial directions at each such site. Define \(K\) on box face fields by retaining the spatial faces, multiplying by \(\eta\), extending by zero and convolving on each spatial slice separately with \({\cal P}_R\), then restricting to these outputs. Take \(0\le\eta\le1\). Use the coefficients of the convolution on \(\mathbb Z^3\) with finite input and output restrictions, with no periodization. Thus \(\|K\|_{\rm op}\le2\) uniformly in the parameters. For the field \(h\) in (7),
\[
                        \|K h\|\le C_p(R/\ell)^{2p}\|h\| .         \tag{9}
\]
Indeed \((1-e^{-R^2\kappa})^p\le R^{2p}\kappa^p\), and the \(p\)-th power of the positive spatial Laplacian on \(\eta h\) has norm at most \(C_p\ell^{-2p}\|h\|\) by (8) and the cutoff product rule.

We need two bounds for this predictor applied instead to the Gaussian curl with covariance \(C_\infty\). For a spatial link output in the full infinite field, the mean square difference between the predictions with \({\cal P}\) and \({\cal P}_R\) is at most \(C_p R^{-4}\). In fact the equal-time spatial face covariance has multiplier \(d_s d_s^*/\sigma\) by the temporal integral in YM-R267 (7). Its norm is bounded by \(C|k|\). Since \(1-(1-u)^p\le p u\) on \([0,1]\), the error is bounded by a constant times
\[
                  p^2\int |k| e^{-2R^2\kappa(k)}\,dk\le C_p R^{-4}.
                                                                    \tag{10}
\]
All such infinite Gaussian convolutions are well defined in second norm by square summability of the rows and the projection bound on the covariance.

The second bound concerns cutting off the input of \({\cal P}_R\) by \(\eta\). Let \(a_R(x)\) be its matrix of spatial convolution coefficients. Then
\[
      \sum_{|x|\ge c\ell}\|a_R(x)\|_{\rm HS}^2
               \le C_{c,p}\ell^{-4p} R^{4p-3}
               \le C_{c,p}(R/\ell)^{4p}\qquad(c>0).                \tag{11}
\]
To check this, derivatives of order \(j\) of \({\cal P}\) away from zero are bounded by \(C_j|k|^{-j}\), using \({\cal P}=-\tfrac12\sqrt{\kappa+4}\,\kappa^{-1/2}d_s^*\) and \(\kappa\) comparable to \(|k|^2\). For \(R|k|\le1\), derivatives of order \(j\le2p\) of \((1-e^{-R^2\kappa})^p\) are bounded by \(C_p R^{2p}|k|^{2p-j}\). Factor it as \(R^{2p}\kappa^p\) times a smooth function of \(R^2\kappa\) with bounded derivatives there, and use \(|\partial^a\kappa|\le C_a |k|^{2-a}\) near zero. For \(R|k|\ge1\) the corresponding bound is \(C_p|k|^{-j}\) by exponential decay in \(R^2\kappa\). The product rule gives a bound \(C_p R^{2p}\) for the order \(2p\) derivatives of \({\cal P}_R\) on the small ball and \(C_p|k|^{-2p}\) outside it. These are weak derivatives as well. In the small ball all lower order derivatives decay at least as \(O_{p,R}(|k|^{2p-j})\), so integration by parts outside a shrinking ball leaves no boundary terms. The lower derivatives extend continuously through zero up to order \(2p-1\). Since \(4p>3\), the integrated square of the derivatives of order \(2p\) is at most \(C_p R^{4p-3}\) in three dimensions. Parseval proves (11).

At each output of \(K\), the omitted or attenuated inputs on the same time slice are at spatial distance at least \(c\ell\) for an absolute \(c>0\) and all sufficiently large \(\ell\). The Gaussian covariance has norm at most one. Thus (11) bounds the second moment of the error at that output caused by the cutoff. Together with (10), the total squared prediction error per output compared with \({\cal P}\) is at most
\[
                      C_p\big(R^{-4}+(R/\ell)^{4p}\big).            \tag{12}
\]

### 5. Comparing the two arm forces

Define the local linear maps on the box faces with the outputs in \(O\) by
\[
    (L^+ F)_i(j,x)= F_{0i}(j,x)-\tfrac12(d_s^*F_s)_i(j,x),
    \qquad
    (L^- F)_i(j,x)=-F_{0i}(j-1,x)-\tfrac12(d_s^*F_s)_i(j,x).
\]
Here \(F_s\) denotes spatial faces and \(j\) is time. Both maps have bounded operator norm by the fixed incidence counts. On a relative spatial link
\[
                       (L^++L^-)/2=-d^*/2                           \tag{13}
\]
after restricting the latter to the same outputs. This sign follows from the negative occurrence of the spatial link in the upper mixed face and the positive occurrence in the lower one. Put \(A_\pm=L^\pm-K\) and \(D_0=(L^+-L^-)/2\).

For the actual nonlinear field identify each output tangent vector by left multiplication at the base and rotate its imaginary quaternion coordinates by \(\operatorname{Ad}g_{(j,x)}\). The scaled forces in this frame are \(L^\pm F\) up to an error of at most \(C\ell/\sqrt t\) in second norm per component, by the direct incidence estimate of Section 2 and the magnetic half weights. Both time directions use the same frame. Use \(K F\) as the scaled predictor in that frame. After undoing the output rotation this is a function of the current spatial slice alone. Indeed all input paths in its row have the same temporal prefix as the output path. This common rotation cancels because \(K\) acts identically on the three colors and never mixes time slices. The remaining paths are entirely spatial in the output slice. A time-dependent choice of unrelated color frames at the inputs would not have justified this step.

Apply (2) of YM-R269 at each output in its original frame and then compute its scalar products in the rotated frame. The output rotation itself can depend on temporal links. Only the scalar product after summing colors is unchanged by that rotation. Sum over the three spatial directions and all colors at each central site. The variance contribution from \(\Gamma\) is \(\Gamma/(tV)\) per site by translation invariance, and the extra predictor error is nonnegative. The estimate of the force approximation and Cauchy–Schwarz give
\[
        |O|\frac{\Gamma}{tV}
        \le {\rm Tr}(A_+ C_F A_-^*)+C\ell^4\,\ell/\sqrt t ,         \tag{14}
\]
where \(|O|\) counts sites, comparable to \(\ell^4\). Indeed \((\mathbb E\|A_\pm F\|^2)^{1/2}\le C\ell^2\), and the second norm of either summed vector error is at most \(C\ell^2\,\ell/\sqrt t\). The product of the two errors is absorbed by the same bound in (14) since \(\ell^2\le\sqrt t\).

The Gaussian term has the bound
\[
      {\rm Tr}(A_+ C_\infty A_-^*)
                       \le C_p\ell^4\big(R^{-4}+(R/\ell)^{4p}\big). \tag{15}
\]
Here \(C_\infty\) is the compression of the infinite projection. Compute with the full Gaussian field and zero-extended coefficients of the finite maps. As in YM-R269 (4)–(6), both limiting linear forces have the common spatial prediction \({\cal P} F_s\). Their residuals are uncorrelated with each other and with every linear test of the spatial faces at that time. Explicitly the transverse link potential at frequency \(k\) has time covariance \(z^{|i-j|}/\sigma\) times the transverse projection, where \(z=(2+\kappa-\sigma)/2\). The two residuals use \(A_{j\pm1}-zA_j\) in that potential and opposite, distinct white longitudinal terms. Their cross covariance is zero since \(z^2-2z^2+z^2=0\). The common part is \(-\sigma A_j/2\), equal to (6) of YM-R269 on the spatial curl. Consequently the expected mirrored residual product with \(K\) equals the squared difference from the common spatial prediction at each output. Apply (12). This argument uses only the Gaussian covariance in the comparison term.

### 6. Controlling the signs and choosing the scales

For a positive semidefinite matrix \(B\) in the face space the identity for the cross trace is
\[
     {\rm Tr}(A_+ B A_-^*)=
      \|((L^++L^-)/2-K) B^{1/2}\|_{\rm HS}^2
                           -\|D_0 B^{1/2}\|_{\rm HS}^2 .             \tag{16}
\]
The mixed terms cancel in real trace. Use (6) in (14) and substitute \(\Pi=C_\infty-H\). The error \(E\) in (6) costs at most \(C\ell^4\,\ell^2/\sqrt t\) by the bounded norms of \(A_\pm\). For the **subtracted** covariance \(H\) the upper bound from (16) is
\[
              -{\rm Tr}(A_+ H A_-^*)\le\|D_0 H^{1/2}\|_{\rm HS}^2
                                                 \le C\ell^4\ell^{-4}.
\]
Indeed \(D_0\) uses only a fixed number of central face coordinates per output. Their diagonal entries of \(H\) obey Section 3, and the off-diagonal entries obey the geometric mean bound by positivity.

For the **added** covariance \(Q C_F Q\), the first term in (16) suffices. By (13), \(d^* Q=0\), and hence
\[
 \begin{split}
    {\rm Tr}(A_+ Q C_F Q A_-^*)&\le \mathbb E\|K QF\|^2\\
        &\le C_p\ell^4\left((R/\ell)^{4p}+\ell^4/t\right).
 \end{split}
\]
The last bound uses (7), (9), (2) and the norm of \(K\). This is the step that suppresses a possible harmonic background in the actual field without assuming any uniform thermodynamic control on its spectrum. Merely dropping the covariance difference by a positive ordering in the cross trace would not be justified.

Since \(\ell^2/\sqrt t\le1\), (14)–(16) give
\[
       \boxed{\qquad
       \frac{\Gamma}{tV}\le C_p
         \left(\frac{\ell^2}{\sqrt t}+\ell^{-4}
                         +R^{-4}+(R/\ell)^{4p}\right).\qquad}       \tag{17}
\]
Take \(R=\ell^{p/(p+1)}\), and take the integer part of
\(\min(m/4,t^{(p+1)/(12p+4)})\) for \(\ell\). The last two powers in (17) both become \(\ell^{-4p/(p+1)}\). The first is at most \(t^{-p/(3p+1)}\). This proves (1).

### 7. Shorter comparison using the first action estimate

A weaker rate follows without the harmonic estimates or the modified spatial multiplier. Here we use the quantitative first estimate in YM-R161b (1), at \(T=t,\ b=m,\ W=mV\), in the form \(t\mathbb ES/W\le9/2+C/\min(m,\lfloor t^{1/12}\rfloor)\). The limit alone would not imply the displayed rate. Put \(a=\min(m,\lfloor t^{1/12}\rfloor)\) and use \(\ell=\lfloor a/4\rfloor\) for large inputs. Then
\[
               \frac{\Gamma}{tV}\le C/a .                          \tag{18}
\]
To see this, the rank of \(\Pi\) is \(9\ell^4+O(\ell^3)\). There are \(4\ell^4+O(\ell^3)\) relative links before counting colors, and the kernel of the relative curl consists of gradients of vertex functions constant on the boundary. Indeed a curl-free link field integrates along paths in the box to such a potential by elementary interchanges and cancellations. The boundary graph is connected. This gives \((\ell-2)^4\) kernel dimensions per color. Also
\[
  {\rm Tr}\,C_\infty\le 9\ell^4,\qquad
  {\rm Tr}\, C_F\le (9+C/a)\ell^4 .
\]
The first inequality uses the infinite projection diagonal per site of YM-R267 Section 3. The second uses \(|F_f|^2\le2t c_f\), translation invariance of the six face means and YM-R161b (1) at the given coupling. Missing boundary faces can only lower these traces. It follows that \({\rm Tr}\,H=O(\ell^3)\), and by (6) also \({\rm Tr}(Q C_F Q)=O(\ell^3)\). Each is positive semidefinite. Thus \(\|C_F-C_\infty\|_1=O(\ell^3)\) by (6).

Use the unmodified multiplier \({\cal P}\) with the same input cutoff as in Section 4. Its first derivatives have at most \(C/|k|\) singularity, hence belong to the second norm in dimension three. They are weak derivatives by integration outside a shrinking ball since the multiplier is bounded. Parseval gives a squared row tail of order \(\ell^{-2}\) beyond \(c\ell\). This alone bounds the Gaussian error in (15) by \(C\ell^4\ell^{-2}\). The trace-norm comparison now pays \(C\ell^3\) in (14) by the bounded multiplier norms, proving (18). The sharper estimate (17) uses different bounds on the added and subtracted parts.

## Not done / not checked

GAP: The estimate is on the projected force \(\Gamma\) normalized by \(tV\). The constants depend on the fixed order of the multiplier. No power law in the mesh follows by letting that order depend on the input. At \(t\sim a_0\log M,\ m=LM\) even (1) leaves an inverse logarithmic upper bound, far above the \(O(1/(MV))\) scale needed with a trial gap of order \(t/M\). A physical trace test would also need a certified trial gap and small predictor error, or the low-subspace input of YM-R266. No physical mass gap, continuum construction or uniqueness is established.

## Resume here

The remaining losses in (17) are local. They include the accumulated frame error in (5) and the nonlinear remainder in (2). To reach physical lengths one would need a bound on the response that persists far beyond the growing but subphysical boxes used here.
