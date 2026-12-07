# YM-G03e. Recovering the physical plaquette from a positive average of face-source responses

## Result

At every finite bare Wilson coupling $\beta>0$ there is an explicit central probability measure $\omega_\beta$ on SU(2), independent of lattice geometry, with the following pointwise identity. For $x=\tau(P)$, $z_d(\beta)=2I_d(\beta)/\beta$, $u_d=(\log z_d)'$, and $J_\beta=u_2-u_1>0$,
$$
 x-u_1=-J_\beta\int S_{\beta,h}(x)\,\omega_\beta(dh).
$$
Here $S_{\beta,h}$ is the original locally orbit-averaged single-face response minus one, divided by $1-\tau(h)$. At $h=1$ its continuous value is the YM-G03e second-derivative observable $O_p$. For two distinct-base faces, a bound on the normalized connected response throughout the indicated angle average therefore bounds the physical connected plaquette correlation. The single angle $h=1$ alone lacks that implication. This construction supplies the comparison measure and its normalization. A growing-coupling estimate on the response under that measure is still required.

**Conjectured** under the program ledger convention for this paper argument pending independent review. **Reproduced** for the radial and angular calculations below.

## 1. Conditional Brownian exit law lowers a Wilson face coupling

Identify $SU(2)$ with the unit sphere in $\mathbb R^4$ by quaternion coordinates. For $0<r<\beta$ start standard Brownian motion at $r(1,0,0,0)$ and stop at its first exit time $\sigma$ from the radius-$\beta$ ball. Write the exit position as $\beta H$. Define $\nu_{r,\beta}$ to be the angular exit law reweighted by $\exp(-\sigma/2)$ and divided by $\mathbb E\exp(-\sigma/2)$. It is a central probability measure: rotations fixing the starting ray include the SU(2) conjugations.

For fixed $P$, $x\mapsto e^{\langle x,n(P)\rangle}$ with $n(P)$ the unit quaternion $P^{-1}$ solves $\Delta f=f$. Its value at $\beta H$ is $e^{\beta\tau(PH)}$. The stopped process multiplied by $e^{-t/2}$ is a bounded martingale in the ball, so optional stopping gives $\mathbb E[e^{-\sigma/2}e^{\beta\tau(PH)}]=e^{r\tau(P)}$. Integrating $P$ with probability Haar identifies the survival normalization as $z_1(r)/z_1(\beta)$. Thus
$$
 \int e^{\beta\tau(Ph)}\,\nu_{r,\beta}(dh)
   =\frac{z_1(\beta)}{z_1(r)}\,e^{r\tau(P)}.
$$
In particular averaging a face insertion by this law reduces its coupling from $\beta$ to $r$ exactly, up to the stated scalar.

The radial solution for a degree-$(d-1)$ harmonic on $S^3$ is proportional to $I_d(s)/s$. Indeed the radial equation is $f''+3f'/s-(d^2-1)f/s^2=f$, and this solution is regular at zero. Evaluating its killed martingale and dividing by the dimension-one result gives
$$
 p_d(r,\beta):=\int\frac{\chi_d(h)}d\,d\nu_{r,\beta}
       =\frac{I_d(r)/I_1(r)}{I_d(\beta)/I_1(\beta)}.
$$
The normalized character is a zonal spherical harmonic and equals one at identity.

## 2. A normalized limiting angle law

For $w(h)=1-\tau(h)$ define the probabilities
$$
 d\omega_{r,\beta}=\frac{w(h)}{1-p_2(r,\beta)}\,d\nu_{r,\beta}.
$$
The denominator is positive since $I_2/I_1$ is strictly increasing. By the fundamental tensor product rule, $\tau(h)\chi_d(h)=(\chi_{d+1}(h)+\chi_{d-1}(h))/2$ with $\chi_0=0$. For fixed $d$ one has $p_d(\beta-\epsilon,\beta)=1-\epsilon(u_d-u_1)+O_d(\epsilon^2)$. Therefore as $r\uparrow\beta$ the normalized character moments of $\omega_{r,\beta}$ converge to
$$
 \widehat\omega_\beta(d)=
 \frac{\frac{d+1}{2d}u_{d+1}+\frac{d-1}{2d}u_{d-1}-u_d}{J_\beta}.
$$
The $d-1$ term is omitted at $d=1$. In particular $\widehat\omega_\beta(1)=1$. The compact space of probability measures is weakly sequentially compact, and central characters span a dense space of continuous class functions. Thus the whole family converges weakly to a unique central probability $\omega_\beta$.

If $\theta$ is the eigenangle of $h$, the original orbital insertion is
$$
 L_{\beta,h}(x)=e^{-\beta x(1-\cos\theta)}
     \operatorname{sinhc}\big(\beta\sqrt{1-x^2}\sin\theta\big),
 \qquad S_{\beta,h}(x)=\frac{L_{\beta,h}(x)-1}{1-\cos\theta}.
$$
Here $\operatorname{sinhc}(z)=\sinh(z)/z$ with value one at zero. Taylor expansion gives $S_{\beta,1}(x)=-\beta x+\beta^2(1-x^2)/3$, and the extension is continuous jointly on the compact $(h,x)$ domain at fixed $\beta$. The central law in section 1 also averages the orbital insertion. Consequently
$$
 [1-p_2(r,\beta)]\int S_{\beta,h}(x)\,d\omega_{r,\beta}
   =\frac{z_1(\beta)}{z_1(r)}e^{(r-\beta)x}-1.
$$
Put $r=\beta-\epsilon$, divide by $\epsilon$, and use weak convergence. The right derivative from this difference is $u_1-x$, and $(1-p_2)/\epsilon\to J_\beta$. This proves the pointwise result.

## 3. Exact connected observable and a four-dimensional benchmark

At distinct base vertices, write $Z(h,k)$ for the original fixed-frame partition with the two marked faces. The mixed response is experimentally and analytically determined by the difference
$$
 \mathcal K_\beta(h,k;p,q)=
 \frac{Z(h,k)/Z(1,1)-Z(h,1)Z(1,k)/Z(1,1)^2}{(1-\tau h)(1-\tau k)}
 =\operatorname{Cov}(S_{\beta,h}(x_p),S_{\beta,k}(x_q)).
$$
One uses continuous limits on the identity axes. The equality uses independent gauge-orbit integration at the two bases. Boundedness at fixed $\beta$ permits Fubini, so
$$
 \operatorname{Cov}(x_p,x_q)=J_\beta^2\iint\mathcal K_\beta(h,k;p,q)\,
                     d\omega_\beta(h)\,d\omega_\beta(k).
$$
This holds on each finite Wilson lattice. A decay bound for $\iint|\mathcal K_\beta|\,d\omega_\beta d\omega_\beta$ is sufficient; a pointwise bound over all angles is stronger.

For all $\theta$ and $|x|\le1$ one has $|S_{\beta,h}(x)|\le C_\beta$ with $C_\beta=\beta e^{2\beta}+(\beta^2/3)e^{3\beta}$. In fact $|e^{-\beta wx}-1|\le\beta e^{2\beta}w$, while $|\operatorname{sinhc}(z)-1|\le z^2 e^{|z|}/6$ by integrating the centered exponential over a uniform variable on $[-1,1]$. Apply $\sin^2\theta\le2w$. The genuine periodic four-dimensional cylinder comparison in the companion paper now gives, for two temporal faces at lag $1\le n<N$, $L,N\ge4$, and $0<\beta<0.168312837$,
$$
 |\mathcal K_\beta(h,k;p,q)|\le2 C_\beta^2
       [\theta_{\rm strip}^{1-n}+\theta_{\rm strip}^{1-(N-n)}],
$$
where $\theta_{\rm strip}>1$ is the admissible R96 strip constant. Here each normalized insertion off the seam depends on two spatial links, including at angle zero. Multiplying by $J_\beta^2$ gives a physical finite-volume plaquette bound with these constants. This high-temperature example shows the all-angle premise on an actual four-dimensional Wilson ensemble.

## 4. Angle and physical scales

For the scalar susceptibility coefficient $J_\beta=3/(2\beta^2)+O(\beta^{-3})$. The mean of the angle weight is $1-\widehat\omega_\beta(2)$, and in fact
$$
 \int(1-\tau h)d\omega_\beta(h)=\frac{5}{2\beta^2}+O(\beta^{-3}).
$$
For transparency, put $\mu=4d^2$. The fixed-order large-argument Bessel expansion or its radial Laplace expansion yields
$$
 u_d=1-\frac{3}{2\beta}
     +\frac{\mu-1}{8\beta^2}+\frac{\mu-1}{8\beta^3}
     -\frac{(\mu-1)(\mu-25)}{128\beta^4}+O_d(\beta^{-5}).
$$
At $d=1,2,3$ the numerator $2u_2-5u_1/4-3u_3/4$ is $(15/4)\beta^{-4}+O(\beta^{-5})$, while $J_\beta=(3/2)\beta^{-2}+O(\beta^{-3})$. Since $2\theta^2/\pi^2\le1-\cos\theta\le\theta^2/2$, the root-mean-square eigenangle is of order $1/\beta$. This statement concerns the normalization measure. Large responses at rare angles can still matter to its weighted integral as $\beta$ varies.

For one explicit physical target let the candidate centered local scalar have normalization $\mathcal E_\delta=Z_{\mathcal E}(\beta)(1-x-\mathbb E[1-x])/(\delta^4 g_{\rm bare}^2)$, where $\delta$ is the lattice spacing and $g_{\rm bare}^2=4/\beta$. A multiplicative renormalization and the existence of this continuum observable are separate inputs. On physical separations $R=\delta\,\mathrm{dist}(p,q)\ge R_0>0$, a sufficient all-angle premise for bounded exponential scalar correlations is
$$
 \iint |\mathcal K_\beta|\,d\omega_\beta d\omega_\beta
     \le C(R_0)\frac{\delta^8 g_{\rm bare}^4}{Z_{\mathcal E}(\beta)^2J_\beta^2}\,e^{-mR}.
$$
The prefactor's explicit factor is asymptotic to $(64/9)\delta^8\beta^2/Z_{\mathcal E}^2$, and the required rate in lattice units is $m\delta$. This is a sufficient scale and a target for a Wilson-specific bound, not an assertion along the physical running trajectory. Even such a scalar result would still require control of the other physical sectors and a continuum construction for a mass-gap proof.

## Reproduction

Run `python3 angle_mixture.py` in the G03e evidence directory and compare with `angle-checks.txt`. It reconstructs the finite-radius angular average using the characters of its positive exit law and then tests the limiting pointwise identity against independent angular quadrature of the original orbital insertion. It also checks the predicted second-moment and derivative scales. The exact probability and covariance conclusions above follow from the finite-radius martingale and compact weak convergence.
