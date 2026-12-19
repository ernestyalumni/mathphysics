# YM-LEM8 — Uniform all-function Gaussian collar screening by fiber localization

## Proposed result

For the finite periodic Maxwell Gaussian energy quotient, factor-two straight paths or the linear block average of Hexagon v7 have a collar screening constant that decays exponentially in the number of fine layers, uniformly in the size of the fitting cube, its offset, and the torus. For the tower of linear block averages, the same estimate holds uniformly in the scale index, conditional on the source's uniform effective-curvature-kernel theorem. No upper bound on the all-function layer loss is used or proved here.

The estimate concerns the same conditional canonical pencil as YM-LEM7 and YM-LEM7s. It supplies an analytic screening upper bound at all sizes, instead of extrapolating a maximum observed by a single power iteration. Constants are conservative. Conjectured pending independent review. Paper only. Source: Hexagon v7 Thms 330, 347, 336 (effective upper), and the theorem "the effective form is local" (main.tex:25699 onward); linear finite quotient conventions of YM-LEM7 at a1d99bc3.

## 1. Exact coordinate lift

Work on a finite fitting fine torus of side 2L and coarse side L. The field is real on links, energy Q(a)=sum_p |da_p|². Quotient by gradients and flat directions in each constrained energy space, as in the exact Gaussian conditional problem. The block tree gauge fixes the inner tree links by gauge transformations identity at block roots. Straight paths and the source's projected-map linearization are given in that gauge.

Let c=V(a) be the coarse link field. A local lift R c places c_{y,mu} on all eight crossings of the pair (y,mu), and zero on all inside links. Both maps give V(Rc)=c. Its exact fine energy is 4 Q_c(c): only the fine plaquettes crossing two block boundaries have nonzero flux, with four transverse copies of every coarse plaquette (source Prop 335(ii) and its proof). For the linear average Q_c(Va)<=Q(a) by the sixteen translated square identity in Prop 335(i). For the straight path Cauchy–Schwarz on each four-face square gives Q_c(Va)<=4 Q(a), since each fine face occurs at most once in these grid squares of its orientation. Consequently
```
Q(Rc) <= A S(c),     S(c) = inf_{Va=c} Q(a),
A=4 for the average, A=16 for straight paths.
```
These periodic statements follow by the same translation counts (fitting boxes have L sufficiently large).

Write a=Rc+L_f z, with z the remaining independent inside links and seven nonroot crossings per pair of the zero-coarse fiber, in tree gauge. For the path map L_f just inserts zero at the root crossing. For the average, the linear root crossing in the zero coarse fiber is
```
g_{y,mu}= -sum_{a!=0} z_a -(1/2)sum_{a!=0}(u_a+w_a).
```
This follows from differentiating the projected average of the two paths at every transverse offset (source 32948–32956; each inside u/w belongs to the same direction in adjacent blocks). It also follows from the linear path-sum formula, where the root has coefficient 1/8. Tree links that occur in this expression are zero. L_f is local: a variable based in block y affects active link bases only in that block and its predecessor in its own direction. In both cases ||z||²<=||L_f z||²<=22||z||². For the latter bound a root row has squared coefficient norm <=7+14/4=10.5, each nonroot crossing appears once, and each inside link in at most two rows.

## 2. Uniformly coercive fiber and the minimizing extension

The symmetric finite matrix D=L_f^* Q L_f satisfies
```
d_min I <= D <= d_max I,   d_min=1/224, d_max=528 .
```
The source Thm 330 gives the fiber gap 1/52 for zero linear averages in tree gauge, and Thm 347 at v=I, linearized at the identity, gives 1/224 for zero straight paths. Their proofs are local counts and apply to the periodic fitting torus as well. The upper bound uses ||L_f||²<=22 and ||Q||<=24 by four links per plaquette and six plaquettes per link. The notation Q also denotes its symmetric matrix. Define b=L_f^* Q Rc; the minimizer is z_*=-D^{-1} b, and completion of the square gives
```
Q(Rc+L_f z)=S(c)+(z-z_*)^*D(z-z_*),    ||b||<=sqrt(d_max Q(Rc))
                                                    <=4 sqrt(d_max S(c)).
```
In particular the forcing is measured by coarse energy, not by the potentially large norm of a gauge representative.

The matrix D has range at most three coarse blocks in max-distance of base blocks. Indeed L_f changes base positions by at most one, Q links sharing one plaquette change by at most one block, and L_f^* changes by at most one. R has support in base blocks of c. The forcing b is supported within two coarse blocks of the support of c.

Set K=d_max/d_min, q=(sqrt K-1)/(sqrt K+1). For k>=1 the Chebyshev residual
```
r_k(x)=T_k((d_max+d_min-2x)/(d_max-d_min)) /
        T_k((d_max+d_min)/(d_max-d_min))
```
has r_k(0)=1 and |r_k(x)|<=2q^k on [d_min,d_max]. Thus p_{k-1}(x)=(1-r_k(x))/x is a polynomial of degree at most k-1 and
```
||D^{-1}-p_{k-1}(D)|| <= (2/d_min) q^k.
```
If a target set is at distance d>3(k-1) from supp b, p_{k-1}(D)b vanishes there. This is an elementary finite-matrix approximation bound, with no inverse-decay assertion from observed eigenvalues.

## 3. A collar comparison of conditional energies

Let V' be a fitting fine cube of side N at an arbitrary fine origin, and V'' its inner cube with j fine layers removed on all faces. Let T'' denote the touched coarse links (for straight paths, paths with a link based in V''; for the average, pairs whose declared two-block domain intersects V''). Freeze the coarse exterior c_{E\T''}; coarse fluctuations v are supported in T''. The effective energy S_T(v) is the restriction of S, with null gradients removed in this constrained space.

For j sufficiently large, a v supported in T'' has base blocks in the blocks intersecting V'' expanded by one. Thus b=L_f^*Q Rv is supported within three blocks of those intersecting V''. Let Omega be the union of coarse blocks entirely contained in V' after removing their first layer along each coordinate. Keeping z only in Omega ensures that L_f z has all fine link bases inside V': the predecessor of every kept block is still in V' and all other contributions are in its own block. Rv likewise has bases inside V' if j is large. The periodic max-distance between Omega^c and supp b is at least floor(j/2)-6. This follows by comparing the first even block wholly contained in each outer interval with the first block intersecting the corresponding inner interval (difference at least floor(j/2)-1), removing one first layer and allowing the three-block expansion. The same bound holds at the opposite faces. The torus fitting assumption prevents shorter wrap-around paths into this support.

For integers j>=14 take k=max(1,ceil((floor(j/2)-6)/3)). Then 3(k-1)<floor(j/2)-6. Localize the minimizing extension by
```
z_loc=1_Omega z_*(v),    a_loc=Rv+L_f z_loc .
```
This a_loc has zero fine exterior, exactly V(a_loc)=v, and satisfies the frozen coarse exterior. Since the discarded tail of z_* has norm <=(2/d_min) q^k ||b||, completion of the square gives
```
S_T(v) <= S_T^loc(v) <= Q(a_loc)
                    <= [1+64 K² q^(2k)] S_T(v).
```
Here S_T^loc is the infimum of fine energy with fine exterior and coarse exterior both fixed (as fluctuations). The left inequality drops a constraint. If S_T(v)=0 then Q(Rv)=0, b=0, and the localized extension also has zero energy. Hence the two constrained energies have exactly the same nullspace. Global minimization may gauge-fix the inner tree because the map is defined in that gauge and its coarse values are unchanged by a transformation identity at coarse roots. In the localized construction the fine field is already in tree gauge and vanishes outside V', so no gauge transformation of the exterior is required. This distinction is important for matching the actual fine-exterior conditioning.

On the common positive coarse quotient the conditional Gaussians have covariance inverses of these effective energies, since a constrained quadratic Gaussian integration over its fiber gives the minimizing quadratic form as its marginal precision. Consequently
```
C_E >= C_W >= (1+η_j)^(-1) C_E,  η_j=64 K² q^(2k) .
```
Equivalently, for every physical coarse linear observable the ratio of conditional variances retained after adding the fine exterior is at least (1+η_j)^(-1). This is precisely the ratio in YM-LEM7 E1 on the conditional innovation space. By Gaussian second quantization (conditional Gebelein), the conditional maximal correlation has squared norm
```
ε_c(j)² <= η_j/(1+η_j).
```
For smaller j use the trivial bound one. This is uniform over coarse values, torus size, fitting cube size, offset class, and arbitrary real square-integrable functions of the Gaussian coarse physical observables centered on the inner coarse exterior. Product independent color components have the same norm. The statement uses the constrained energy-quotient Gaussian law, not a nonlocal gauge-fixed prescription in which conditioning on gauge-dependent variables would change its definition.

## 4. Uniform extension to the tower of linear block averages

The source's effective-form theorems give Q<=H_k=S_k<=256 Q at every scale k, and its theorem on the effective kernel (main.tex:25699–25717) writes
```
H_k=d^* diag(K_{k,P}) d,
|kernel K_{k,P}(x)| <= C exp(-η |x|_1),
```
with C,η independent of k. These statements hold on a finite periodic torus by evaluating the same Fourier alias symbols at the discrete torus momenta: the finite sums over aliases at each coarse momentum are the same finite-dimensional minimizations as in the proof of the source. The real-space kernels periodize the exponentially decaying coefficients, and their distance-weighted row/column sums are bounded by the infinite-lattice sums. At zero coarse momentum both curvatures and the effective energy vanish. Using gauge-fixing before each linear average changes its output only by a coarse gradient (average of a fine gradient telescopes to the coarse gradient of the block mean); residual block-constant gauges realize any prescribed coarse gradient. Thus the gauge-invariant effective energies of the iterated linear maps are those of the source's symbols.

At the next step use the same R,L_f, now in the energy H_k, with
```
D_k=L_f^* H_k L_f >= d_min I,  ||D_k||<=256 d_max,
H_k(Rv)<=1024 Q_c(v)<=1024 S_{k+1}(v).
```
The first estimates use the previous blockgap and the uniform form comparison. Let b_k=L_f^* d^* diag(K) dRv. The matrices L_f,d,R are local with bounded row and column sums and norms, uniformly at every scale. For a distance weight W_i=exp(λ dist(i,S_0)), with S_0 the base blocks supporting dRv, each local operator has uniformly bounded weighted norm, and the same is true of K by the exponential kernel bound and the Schur test for 0<λ<η/2. Hence ||W b_k||<=C_2||dRv||<=2 C_2 sqrt(S_{k+1}(v)); the weight on b's coordinate space is understood by its block bases. The matrix D_k has a uniformly exponential kernel by its local factors and K. For λ small enough uniformly in k,
```
||W D_k W^-1-D_k|| <= d_min/2.
```
Indeed its entries are bounded by |(D_k)_{ij}|(exp(λ dist(i,j))-1), whose row and column sums tend to zero uniformly as λ down to zero by exponential domination. The inverse Neumann comparison yields ||W D_k^-1 W^-1||<=2/d_min. It follows that the minimizing fiber coordinate z_* has weighted norm <=(4 C_2/d_min) sqrt(S_{k+1}(v)). Discarding z outside Omega now costs at most C_3 exp(-2 λ dist(Omega^c,S_0)) S_{k+1}(v). The fine-support and exact coarse-value constraints are the same as in Section 3; the energy need not have finite range for the square-completion argument. Hence the covariance comparison and exponential screening remain uniform in k for linear averaged towers.

## Remaining step

The all-function layer loss (L) for the induced Gaussian coarse field requires decay of the conditional canonical correlation between opposite lost layers. The above uses the gapped constrained *fiber*, whereas that layer correlation lives in the generally massless *coarse marginal*. It does not prove the layer estimate; mere comparability of coarse quadratic energies is insufficient to transfer all-function layer constants. A proof of that estimate, with appropriate treatment of gauge-null modes at the boundary, would combine with this screening through Lemma 7 and give the desired Gaussian averaged scaling. None of these linear statements establishes the corresponding nonlinear Wilson input at rising beta_W.
