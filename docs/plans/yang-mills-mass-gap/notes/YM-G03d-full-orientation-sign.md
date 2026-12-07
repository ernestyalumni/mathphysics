# YM-G03d. The sign and size of both face-orientation Hessian eigenvalues

## Result

For every finite periodic isotropic SU(2) Wilson lattice with $L\ge3$ and $\beta>0$, let $a=-h_0$ be the magnitude of a single original-frame face curvature. The full original-frame Hessian at zero source has two eigenvalues, each in every color and at every vertex. They satisfy
$$
 a/2\le-h_\parallel\le a,\qquad a\le-h_\perp\le3a/2 .
$$
In particular $w=\mathbb E(\operatorname{Im}P_{01}\cdot\operatorname{Im}P_{02})\ge0$, and the Hessian is strictly negative definite. The companion uniform bounds on $a$ now control every face direction. For an ordinary one-link coboundary its curvature magnitude is $3(-h_\parallel)+3a$, between $9a/2$ and $6a$. These estimates include the unscaled microscopic source as well as its Hessian divided by $\beta$ when $L^3\ge\log\beta$ and $\beta$ is sufficiently large.

**Conjectured** under the program ledger convention for these paper arguments pending independent review. The proof uses Gauss' law on a physical slice for the perpendicular-ray sign and ordinary axial reflection positivity for the opposite-ray sign.

## 1. Two sources in a single temporal slab

Use direction zero for Euclidean time and fix one vertex $x$ of the lower spatial slice. For a spatial outward ray $r$ based at $x$, let $V_r,U_r$ be its upper and lower link, inverted when $r$ points backward. Write $c_x,c_y$ for the temporal threads at its endpoints. Define
$$
 P_r=c_x V_r c_y^{-1} U_r^{-1},\qquad
 F_r=\beta\tau(P_r X),\qquad \tau=\operatorname{Tr}_{\rm fund}/2
$$
for a unit imaginary quaternion $X$. Both forward and backward source insertions are $\tau(P_r\exp(tX))$ at the same original vertex $x$. The backward ray uses the reversed spatial face based at $x$. It is an auxiliary observable and is generally different from the standard positive face insertion based at $x-\hat j$.

For two distinct rays, the two geometric plaquettes are distinct at $L\ge3$. Their source parameters occur in separate Wilson factors. Each $F_r$ has zero expectation by vertex gauge invariance. Thus the mixed second derivative of $\log Z$ at zero is $\mathbb E(F_rF_s)$ with no same-plaquette second derivative term. Program conventions are as in YM-G03c section 1.

After the common upper-slice change $V_e\mapsto c_x V_e c_y^{-1}$ on each positively oriented link $e=(x,y)$ (using its own endpoints), one integrates the unsourced gauge-invariant propagation as in YM-G03c. At a positive ray the sourced kinetic trace is $\tau(hVU^{-1})$ and gives a left translation $V\mapsto hV$ on the positive link. At a negative ray represented by positive coordinates $V,U$ on the incoming link, the corresponding expression is
$$
 \tau(hV^{-1}U)=\tau(Vh^{-1}U^{-1}),
$$
by conjugate inversion and cyclicity. It translates $V\mapsto Vh^{-1}$ on that incoming link. This calculation accounts for both the edge end and the sign, without a transport of the color at $x$.

Write $T_r$ for the resulting self-adjoint generator, with the same unitary convention for every ray. A common change of sign of the generators has no effect here. The six operators are the left generators on outgoing positive links and the negative right generators on incoming positive links. Operators at distinct rays commute. With $\rho=A^LP/\operatorname{Tr}(A^LP)$ as in the companion note, the sourced trace is $\operatorname{Tr}[\rho\exp(itT_r)\exp(iuT_s)]$. Gauge projectors can appear on both outside ends of this single slab since $P\rho=\rho P=\rho$. There is no gauge projection between the two commuting translations. A projection placed there would remove color correlations. Factorial decay of the Wilson kinetic coefficients gives finite generator second moments. Consequently
$$
 \mathbb E(F_rF_s)=-\operatorname{Tr}(\rho T_r T_s)\qquad(r\ne s).
$$

## 2. Gauss' law at the common spatial vertex

The generator of a vertex gauge transformation at $x$ in color $X$ is $\sum_r T_r$. It annihilates the range of $\rho^{1/2}$ since that range is physical. Signed permutations of the spatial axes about $x$, including edge inversion under a coordinate reflection, preserve the plain physical transfer. They permute these outward gauge generators. For fixed color put
$$
 a=\operatorname{Tr}(\rho T_{1,+}^2)=-h_0,\quad
 b=\operatorname{Tr}(\rho T_{1,+}T_{1,-}),\quad
 c=\operatorname{Tr}(\rho T_{1,+}T_{2,+}).
$$
The same $c$ holds for all four perpendicular rays relative to $1,+$. Taking the Hilbert–Schmidt inner product of $T_{1,+}\rho^{1/2}$ with $(\sum_r T_r)\rho^{1/2}$ gives $a+b+4c=0$. Cauchy–Schwarz gives $|b|\le a$, so $c\le0$ without any reflection positivity argument.

For the two forward rays in directions one and two, the original faces are precisely $P_{01}$ and $P_{02}$ at the same vertex. Color averaging gives $\mathbb E(F_{1,+}F_{2,+})=\beta^2 w/3$, as $\tau(PX)=-\operatorname{Im}P\cdot X$. Thus $w=-3c/\beta^2\ge0$. From the YM-G03c eigenvalue formulas,
$$
 -h_\parallel=a+2c=(a-b)/2,\qquad -h_\perp=a-2c=(3a+b)/2 .
$$
Already the second lies above $a$. The next step bounds the first from below by $a/2$.

## 3. Opposite outward rays and axial reflection

Reflect the spatial coordinate $j=1$ about the layer containing $x$, by $x_1\mapsto-x_1$. This keeps the temporal direction, the tail $x$, the temporal base thread, and the chosen color fixed. It sends the positive oriented plaquette word to exactly the backward oriented word $P_{1,-}$ of section 1. The observable $F_{1,+}$ is real and is supported on the positive closed half, including its boundary links in the fixed layer. Its reflected observable is $F_{1,-}$. For the plain positive Wilson measure,
$$
 \mathbb E(F_{1,+}F_{1,-})\ge0.
$$

In detail, view direction one as the slice direction for this inequality only. If $L=2m$, condition on the links in the two fixed layers $0,m$. The remaining two open halves have reflected identical weights. Integration of the real observable on one half and its reflection on the other produces a square for every choice of the boundary links. If $L=2m+1$, condition on the links in the fixed layer zero. Integrate each half up to the two endpoint layers $m,-m$. The remaining single slab between those layers has the ordinary physical Wilson kernel. With half spatial weights at its ends this kernel is $W K P W$, a positive operator on all slice functions, since $K$ is positive and commutes with $P$. The reflected half amplitudes coincide after identifying their endpoint coordinates. Their contraction is therefore $\langle f,W K P Wf\rangle\ge0$ at each fixed starting layer. Boundary magnetic weights may equivalently be split between the half amplitudes. This covers $L=3$ as well. The observable's fixed color at the starting layer requires positivity on arbitrary half amplitudes, which the displayed positive operator supplies.

Section 1 now identifies the left side as $-b$. Hence $-a\le b\le0$. Substitution proves both intervals in the result. The full block decomposition over base vertices, colors and the two orientation eigenspaces comes from YM-G03c section 2. This improves the fixed-box large-$\beta$ sufficient condition in the earlier corollary.

## Checks and scope

At its first nonzero order YM-G03c gives $-h_\parallel=2\beta^6/1024$ and $-h_\perp=6\beta^6/1024$. These give $a=4\beta^6/1024$, $b=0$, and $c=-\beta^6/1024$ at that order, including the factor of four in Gauss' law. The finite quaternion-group check in the G03d evidence directory independently evaluates the two reflected signed insertions in their original vertex frames on even and odd periodic tubes. Its purpose is to test the signs, parity and positivity of the seam contraction. The analytic result above uses SU(2).

The source is the original independent-frame right insertion. This result concerns its local Hessian. An infrared comparison using transported sources or other norms, and a physical mass-gap proof, require distinct estimates.
