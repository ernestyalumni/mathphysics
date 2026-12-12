# YM-R158s | A polynomial trial recovering the flat transverse count

## Result

On the neutral periodic fundamental \(SU(2)\) strip of YM-R158s,
write \(W=b(2b)^3\), \(S=\sum_p(1-\tau_p)\) and
\(\mathcal X=(X_0,X_{b/2})\). Use probability Haar and weight
\(e^{-tS}\) with \(t\ge1\). The two cuts retain just the spatial
links at those times. There are absolute constants \(C_0>0,\ C_1>1\)
such that for any integer \(k\ge2\) with \(b\ge 16k+16\),
\[
 \frac{t^2}{W}\mathbb E_t\operatorname{Var}_t(S\mid\mathcal X)
 \ \ge\
 \frac92-C_0 k^{-4}
 -C_1^k\left(\frac1b+\sqrt{\frac{\log(2t)}{t}}\right).               \tag{1}
\]
Here and below \(b\ge512\) is divisible by four. The same lower
bound holds for \((t^2/W)(\operatorname{Var}_t S-4g^2)\), where
\(g=24b^4\sqrt{C_b^{\rm opt}}\) as in YM-R155 (8), by the cut
inequality of YM-R158s. In particular
\[
 \liminf_{\substack{b\to\infty\\t\to\infty}}
 \frac{t^2}{W}\left(\operatorname{Var}_t S-4g^2\right)\ge\frac92 .
\]
There is no relation between the two rates in this assertion.
For example \(k=\lfloor c\log\min(b,t)\rfloor\) with a fixed
sufficiently small \(c>0\) gives an error
\(O(\log^{-4}\min(b,t))\) on the joint tail.

## Labels

**conjectured**. Paper argument pending independent review. The coefficient
\(9/2\) comes from three transverse directions and three colors.
This is a lower bound on a conditional variance. An upper bound
on the total variance with a sufficiently small remainder is missing.

## 1. A test field in the conditional law

Let \(I\) contain all links except those in \(\mathcal X\). Work with
the intrinsic gradient \(D=\nabla S\) and Hessian \(H=\nabla^2 S\)
in those variables on the product of unit three-spheres, holding
the cuts fixed. For the metric and Haar convention see the
interior divergence calculation of YM-R158s. Write \(\mathbb E\)
for \(\mathbb E_t\). For a smooth tangent vector field \(Y\) in
the variables in \(I\), define
\[
 R_Y=t\langle Y,D\rangle-\operatorname{div}Y .
\]
The interior product at fixed cut values is compact without boundary. All integrations by parts take place on it. Integration by parts gives
\(\mathbb E[F R_Y\mid\mathcal X]=
  \mathbb E[\langle\nabla F,Y\rangle\mid\mathcal X]\)
for every smooth \(F\). In particular \(R_Y\) is conditionally
centered. Using the squared error of the trial \(R_Y/(2t)\) for
\(S-\mathbb E[S\mid\mathcal X]\) gives
\[
 t^2\mathbb E\operatorname{Var}(S\mid\mathcal X)
  \ge t\mathbb E\langle D,Y\rangle-\tfrac14\mathbb E R_Y^2
  =\mathbb E\operatorname{div}Y-\tfrac14\mathbb E R_Y^2.               \tag{2}
\]
A second integration by parts gives
\[
 \mathbb E R_Y^2
  =\mathbb E\big[\operatorname{Tr}((\nabla Y)^2)
                        +2|Y|^2+t H(Y,Y)\big].                         \tag{3}
\]
The trace of the square need not be the squared norm. To check the
formula use \(\mathbb E R_Y^2=\mathbb E\langle\nabla R_Y,Y\rangle\)
and a normal orthonormal frame at a point. The term
\(tD_j Y^i\nabla_i Y^j\), with repeated indices summed, integrates
to \(\nabla_j(Y^i\nabla_i Y^j)\). Expanding and subtracting
\(Y^i\nabla_i\nabla_jY^j\) leaves the trace of the square and
\(\operatorname{Ric}(Y,Y)=2|Y|^2\) by the derivative commutator
\(\nabla_j\nabla_iY^j-\nabla_i\nabla_jY^j=\operatorname{Ric}_{ki}Y^k\).
The term differentiating the gradient of \(S\) gives \(tH(Y,Y)\).

## 2. Uniform estimates for polynomial fields

Suppose \(P\) is a real polynomial of degree at most \(2k\)
whose sum of absolute coefficients is at most \(C^k\), for one
fixed \(C\ge2\). Put
\[
       Y=P(H)D,\qquad Q(z)=zP(z),\qquad F(z)=2Q(z)-Q(z)^2 .
\]
In this proof \(C_*\) may increase by a fixed factor from line
to line. It is independent of \(b,t,k\) once \(C\) is fixed.
We claim
\[
 t^2\mathbb E\operatorname{Var}(S\mid\mathcal X)
    \ge \tfrac12\mathbb E\operatorname{Tr}F(H)
                        - C_*^k W/\sqrt t .                           \tag{4}
\]

Here are the uniform bounds needed for differentiating the field.
Each Hessian block row has one diagonal block of norm at most six
and at most 18 other blocks of norm at most one. These are the
single-link and common-plaquette blocks of the interior divergence
calculation. Symmetry and the block row sums give
\(\|H\|_{\rm op}\le24\). Also
\[
     \mathbb E |D|^2=t^{-1}\mathbb E\Delta S\le72W/t
\]
by the link Laplacian formula. For a product orthonormal frame
\((e_a)\) supported on individual links and any tangent vector \(v\),
\[
             \sum_a|(\nabla_{e_a}H)v|^2\le C_*|v|^2.                  \tag{5}
\]
Indeed a third covariant derivative of one plaquette term acts
only on its four links. All its components are uniformly bounded on
the same compact four-link product. Each link is in six plaquettes.
For a fixed \(e_a\) this bounds the squared output by an absolute
constant times the sum of squared input components on the union
of those six faces. Each input link occurs a bounded number of
times in this sum over \(a\). Product geometry adds no derivatives
on other links.

For a polynomial \(B\) of degree \(O(k)\) and coefficient sum
at most \(C_*^k\), let \(L_B(v)=(\nabla_v B(H))D\). The product rule
for \(H^j\) gives terms
\(H^r(\nabla_v H)H^{j-1-r}\), \(0\le r<j\). Apply (5) to
\(H^{j-1-r}D\), bound \(H^r\) by \(24^r\), then sum the
Hilbert–Schmidt norms. It follows that
\(\|L_B\|_{\rm HS}\le C_*^k|D|\). Thus
\[
 \begin{split}
 \nabla(B(H)D)&=B(H)H+L_B,\\
 \big|\mathbb E\operatorname{div}(B(H)D)
                 -\mathbb E\operatorname{Tr}(B(H)H)\big|
             &\le C_*^k W/\sqrt t ,
 \end{split}                                                          \tag{6}
\]
using dimension at most \(12W\) and Cauchy–Schwarz.
For \(B=P\), the first line and
\(\|Q(H)\|_{\rm HS}\le C_*^k\sqrt W\) give
\[
 \left|\mathbb E\operatorname{Tr}((\nabla Y)^2)
                       -\mathbb E\operatorname{Tr}(Q(H)^2)\right|
       \le C_*^k W/\sqrt t,\qquad \mathbb E|Y|^2\le C_*^k W/t .
\]
In fact the cross error is at most
\(2\|Q(H)\|_{\rm HS}\|L_P\|_{\rm HS}\) and the quadratic error
is at most \(\|L_P\|_{\rm HS}^2\). Finally
\[
  t\mathbb E H(Y,Y)
      =\mathbb E\operatorname{div}\big(P(H)^2H D\big)
      =\mathbb E\operatorname{Tr}(Q(H)^2)+O(C_*^k W/\sqrt t)
\]
by (6) with \(B(z)=zP(z)^2\). Equations (2) and (3) now prove (4).

## 3. Local comparison with the flat Hessian

Denote the full Hessian on all links by \(H_{\rm all}\) and
its value at the identity field by \(H_0\). We show
\[
 \left|\mathbb E\operatorname{Tr}F(H)-\operatorname{Tr}F(H_0)\right|
   \le C_*^k W\left(\frac1b+\sqrt{\frac{\log(2t)}{t}}\right).          \tag{7}
\]
First extend \(H\) by zero on the \(6V\) cut links. This is
\(\Pi H_{\rm all}\Pi\) for the orthogonal projection to the
interior tangent coordinates. Its difference from \(H_{\rm all}\)
has rank at most \(36V\), twice the omitted dimension. Both
operators have norm at most 24. Telescoping powers, with each
difference term of rank at most \(36V\), costs at most \(C_*^k V\)
in the polynomial trace. There is no contribution from the zero
extension because \(F(0)=0\).

For the local comparison we need only
\[
 \sup_p \mathbb E(1-\tau_p)\le C_*\,\log(2t)/t.                       \tag{8}
\]
For completeness, restricting the \(4W\) links to the identity
balls of radius \(t^{-1/2}\) gives a partition lower bound
\(e^{-48W}(c_* t^{-3/2})^{4W}\) with \(c_*>0\). Each plaquette
cost is at most \(8/t\) there by the triangle inequality.
Convexity of the log partition from zero bounds the mean per face
by \(-\log Z_b(t)/(6Wt)\). Translation invariance within each
orientation and nonnegativity of costs lose at most a factor six
when passing to an individual face. This proves (8).

A diagonal link block of \(F(H_{\rm all})\) involves products of
at most \(4k+2\) Hessian blocks along closed walks of links.
Nonzero off-diagonal blocks require a common face. In maximum
coordinate distance the base of the next link changes by at most
one. All plaquettes used in these products are contained in a
coordinate box of radius \(4k+4\) about the starting base,
including the plaquettes used by the diagonal blocks. This box
lifts without identification to an ordinary lattice box since
\(b\ge16k+16\).

For each starting link separately choose a gauge in this local
box. From the lower corner go to each vertex in increasing axis
order by positive steps. Use the corresponding path products
as vertex transformations, extending by arbitrary transformations
outside. The transformed link from \(x\) to \(x+e_i\) is the loop
around the two chosen paths joined by that edge. Moving the final
\(i\)-step left past the higher-index suffix requires at most
\(3(8k+8)\) elementary swaps. Each swap changes the path product
by a plaquette up to conjugation or inversion. Thus by the triangle
inequality in quaternion chord distance and (8), every link used
in the products satisfies
\[
        \mathbb E|U_\ell^{\rm gauge}-1|
              \le C_* k\sqrt{\log(2t)/t}.
\]
Here \(|U_p-1|^2=2(1-\tau_p)\). The paths are deterministic.
Their bounds need neither independence nor a restriction to a
typical event.

A fixed vertex transformation acts by a product isometry on all
links and preserves \(S\). Thus the trace of each diagonal link
block of a Hessian polynomial is gauge invariant. One may choose
the transformation at each configuration after taking the
derivatives. No derivative of a gauge choice enters (7). In fixed
smooth invariant frames each individual Hessian block is Lipschitz
in the bounded number of link variables of its faces, by smoothness
on a compact product and the comparison of arc and chord distance
on a sphere. It differs in expected norm from the flat block by
at most \(C_* k\sqrt{\log(2t)/t}\) in the chosen gauge. Telescope
each walk product against its flat value using the uniform block
bounds. There are at most \(19^j\) walks of length \(j\) per
starting link. The number of factors, the walk count and the
coefficient sum are absorbed into \(C_*^k\). Summing over the
\(4W\) starting links proves (7).

This argument uses the lattice side length only to embed the
finite path box. It requires no injectivity radius for a
gauge-fixed configuration space and no logarithm of a link.
A flat field can have nontrivial holonomies around the torus.
Such a field is exactly trivial in each of the local gauges just
used. Large winding paths do not occur in the polynomial trace
under the displayed size restriction.

## 4. A polynomial with a fourth-power error in dimension four

For \(\lambda\in[0,16]\) let \(\cos\theta=1-\lambda/8\), and put
\[
  r_k(\lambda)=
   \left(\frac{\sin(k\theta/2)}{k\sin(\theta/2)}\right)^4,\qquad
  Q(\lambda)=1-r_k(\lambda),\qquad P(\lambda)=Q(\lambda)/\lambda .
\]
Use continuous values at zero. These functions have polynomial
extensions. Indeed
\[
 r_k(\lambda)=\left[
  k^{-2}\left(k+2\sum_{j=1}^{k-1}(k-j)T_j(1-\lambda/8)\right)
                \right]^2
\]
by squaring the modulus of a geometric sum and then squaring the
result. Here \(T_j\) is the Chebyshev polynomial with
\(T_j(\cos\theta)=\cos(j\theta)\). Its recurrence
\(T_{j+1}=2zT_j-T_{j-1}\) bounds the absolute coefficient sum
after substitution \(z=1-\lambda/8\) by \(4^j\) by induction.
Thus \(r_k\) has degree at most \(2(k-1)\) and absolute coefficient
sum at most \(C^k\) for one absolute \(C\). Since \(r_k(0)=1\),
\(P\) satisfies the polynomial hypotheses of section 2 after
enlarging \(C\). The selected \(F\) is \(1-r_k^2\).
For \(0<\lambda\le16\) the geometric sum bound and
\(\sin(\theta/2)=\sqrt{\lambda}/4\) yield
\[
          0\le r_k(\lambda)^2\le
               \min\left(1,\frac{4^8}{k^8\lambda^4}\right).           \tag{9}
\]
This scalar bound is used only for \(H_0\). The random Hessian
may have negative eigenvalues.

At the identity the quadratic form of \(H_0\) is the sum of
squared linearized plaquette curls in the three Lie algebra
coordinates. In fact \(1-\tau_p\) has quadratic term one half
of the squared norm of the oriented link sum. For lattice
momenta \(p_\mu=2\pi j_\mu/L_\mu\) on sides
\((L_0,L_1,L_2,L_3)=(b,2b,2b,2b)\), let \(v_\mu=e^{ip_\mu}-1\).
The curl in each color is \(\xi\mapsto v\wedge\xi\).
Its squared norm is
\(|v|^2|\xi|^2-|\langle v,\xi\rangle|^2\).
Thus at each nonzero momentum the eigenvalues are zero three
times and \(\lambda_p=4\sum_\mu\sin^2(p_\mu/2)\) nine times.
All twelve are zero at \(p=0\). Complexification preserves the
trace of the real operator. Since \(F(0)=0\),
\[
      \operatorname{Tr}F(H_0)=9W-9\sum_p r_k(\lambda_p)^2 .
\]

Choose centered integer representatives \(j_\mu\) of the momenta.
For \(m=\max_\mu |j_\mu|\), the sine chord bound gives
\(\lambda_p\ge 4m^2/b^2\). There are at most \(C_*(1+m)^3\)
points at each \(m\), by taking a difference of two integer
four-cube counts. For \(m\le b/k\), the trivial part of (9)
including the value at zero costs \(O((b/k)^4)\). For
\(m>b/k\), (9) costs at most
\(C_*(b/k)^8\sum_{m>b/k}m^{-5}=O((b/k)^4)\).
Consequently \(\operatorname{Tr}F(H_0)\ge9W-C_*W/k^4\).
Combining this with (4) and (7) proves (1). Taking
\(c\log C_1<1/4\) gives the stated logarithmic error.

## Scope

The result removes a specified amount of action variance using
smooth fields supported in the interior. The proof neither takes
a global weak-coupling chart nor exchanges a fixed-box expansion
with a large-volume limit. In particular a proof that the total
variance has the same leading coefficient would still allow a
remainder large compared to one. No estimate sufficient for the
physical width criterion of YM-R155b follows here.

## Not done / not checked

GAP: no uniform physical bound on the remaining response. The reference to the cut inequality in YM-R158s is to notes/YM-R158s-cut-variance.md §1. The other calculations in this packet are alternatives, each applied to the same underlying variance. This packet originated in a parallel Codex calculation. It has no new lattice measurements or formal replays.
