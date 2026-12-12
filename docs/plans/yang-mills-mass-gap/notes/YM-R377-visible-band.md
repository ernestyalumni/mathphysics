# YM-R377 | A finite band of visible heat energies for moving periodic rows

## Result

Assume the transfer shift YM-R366 (1). We give a finite sufficient test for \(K_m<1/20\) using one energy cutoff on each of a list of unconditioned Wilson rings of different time periods. All spatial periods in the list are \(2m\). The bare parameter \(t\) is unchanged. The test uses only the visibility of the low energies in a **single spatial slice**. No uniform gap or high-energy counting premise is required.

Use even \(m\), the usual fundamental \(SU(2)\) Wilson law with unit round link metrics and probability Haar. Write \(T\) for the positive projected transfer at this spatial size and coupling,
\[
       A=T/\|T\|,\quad S_h={\rm Tr}\,A^h,\quad z_h=\log S_h,
                     \qquad K_m=2z_m-z_{2m}.
\]
For an even time period \(h\ge4\), let \(\mathcal L_h\) be the nonnegative heat generator for the equilibrium energy \(\mathbb E_h|df|^2\) on **all** links. Write \(X\) for the time-zero spatial slice with law \(\rho_h\) and \(J_h\) for the isometry lifting its functions to the field. Define
\[
 B_h(\lambda)=J_h^*{\bf1}_{(0,\lambda]}(\mathcal L_h)J_h,\qquad
                N_{2,h}(\lambda)={\rm Tr}\big(B_h(\lambda)^2\big).
\]
The square is taken **after** compression, and constants are omitted in the energy band. All nonconstant sectors are eligible. Section 1 specifies the allowed symmetry projections. Section 4 also gives a criterion from a single stochastic pair law on each tested ring.

Take an upper bound \(Z_*\ge1/40\) on \(z_h\) for \(m/2\le h\le m\) at these spatial periods. Fix
\[
 R_j=2^j/40,\qquad J=\lceil\log_2(40Z_*)\rceil,\quad
               0\le j\le J,\qquad d=89,\qquad c_*=1440\sinh 2.
\]
Choose positive weights \(w_j\) with \(\sum_{j=0}^J w_j\le1\) and \(m w_j\ge8d\). Set
\[
    k_j=\left\lfloor\frac{m w_j}{4d}\right\rfloor,\qquad
    \lambda_j=\frac{c_*t}{k_j^2}(1+R_j/4),\qquad
                h_{\rm start}=m-2d\sum_{j=0}^J k_j .
\]
Start at \(h_{\rm start}\), visit stages \(j=J,J-1,\ldots,0\) in that order, and in each stage increase the period \(d\) times by \(2k_j\). Test after each increase. Assume all the tested periods are at least four and \(h_{\rm start}\ge2\). The sufficient estimate is
\[
 \boxed{\qquad
     \log(1+N_{2,h}(\lambda_j))<R_j/2
           \quad\text{on each tested period in stage }j
              \quad\Longrightarrow\quad K_m<1/20 .
       \qquad}                                                      \tag{1}
\]
There are only \(d(J+1)\) tests and no selection based on the unobserved \(z_h\).

At \(m=LM\) a bounded smaller physical reference gives \(Z_*=O(L^3)\) by YM-R165. Uniform weights then require at most the scale
\[
             \lambda_j\le C\,\frac{t}{M^2}
                     \frac{(1+R_j)\log^2(2+L)}{L^2}.
\]
One can instead remove the logarithm of \(L\) at every fixed threshold, at the expense of replacing its square by \(\log^{2+\epsilon}(2+R_j)\) for any fixed \(\epsilon>0\). Section 5 gives more choices and the version without a reference.

## Labels

**conjectured**. Paper implication from YM-R366 (1). The smaller reference version separately uses YM-R165 (1). Compare YM-R226, YM-R230 and the compressed count of YM-R302. The input here is the squared compression on several unconditioned rings at one spatial geometry. We use the actual opposite-pair law in deriving its thermal weight. We have no estimate of the required counts on the physical family. No measurements, formal replay or physical gap assertion.

## Evidence

### 1. The heat spectral measure of an actual conditional row

Use the notation of the result at fixed \(h=2r\). The ring has spatial fields \(X_i\) and opposite observation \(Y=X_r\). Spatial probability Haar is \(\sigma\). The cyclic transfer product gives
\[
 \frac{d\rho_h}{d\sigma}(x)=\frac{A^h(x,x)}{S_h},\qquad
 q_h(x,y)=\frac{d\mathbb P_h(X,Y)}{d(\rho_h\otimes\rho_h)}(x,y)
        =\frac{S_h A^r(x,y)^2}{A^h(x,x)A^h(y,y)} .
\]
Let \(s_x(y)=\sqrt{q_h(x,y)}\) in \(L^2(\rho_h)\). This is a unit vector built from the physical conditional law of \(Y\) at given \(X=x\). Its Gram kernel is
\[
      F_h(x,x')=\frac{A^h(x,x')}{\sqrt{A^h(x,x)A^h(x',x')}} .
\]
We use \(F_h\) also for the integral operator relative to \(\rho_h\). Multiplication by \(\sqrt{d\rho_h/d\sigma}\) carries it to \(A^h/S_h\), so it is positive, has trace one, and has operator norm \(e^{-z_h}\). No field heat eigenfunction has been identified with a transfer eigenfunction.

For a Borel set \(E\subset[0,\infty)\) define
\[
 \beta_h(E)= {\rm Tr}\left(F_h J_h^*{\bf1}_E(\mathcal L_h)J_h\right).
\]
This is a probability measure, equivalently the spectral measure of \(s_X\) in the Hilbert space of field functions with values in the output space \(L^2(\rho_h)\). For the equivalence write the kernel \(F_h\) as the integral of the positive rank-one operators of \(x\mapsto s_x(y)\) against \(\rho_h(dy)\). The integrated squared norm is one. In particular, for the observation \(X(u)\) after stationary heat time \(u\),
\[
      \mathbb E_h F_h(X,X(u))
         =\int e^{-u\xi}\,d\beta_h(\xi).
                                                                    \tag{2}
\]
The two variables in this last expectation come from **stochastic** evolution of the field. The conditional density used to construct \(F_h\) comes from **Euclidean** separation \(h/2\) in one ring.

The test in (1) is valid as written with full \(J_h\) and full heat. It also suffices to take \(J_h\) from functions of the spatial site orbit and the heat on invariant functions even under reflection around time zero. Indeed \(s_X(y)\) has those symmetries for each fixed \(y\), by independent site averaging in the projected kernels and because only the time-zero spatial field enters. The isometries of the product metric preserving the action commute with the heat. The projection onto constants on the retained spaces is always included in \(\beta_h\). None of these observations permits removing spatial center sectors. Ellipticity on a compact connected product with smooth positive weight gives discrete energies, finite band ranks and only the constants at zero. The same properties on the retained spaces follow by restriction.

### 2. A small transfer shift forces a large visible band

Fix \(1\le k<h/2\). Put
\[
   u=k^2/(c_*t),\qquad z=z_h,\qquad
            b=11(z_{h-2k}-z_h)\ge0 .
\]
The assumed comparison YM-R366 (1) says the left side of (2) is at least \(e^{-b}\). For \(\lambda=(1+b)/u\), split the spectral integral at \(\lambda\). With \(p=\beta_h([0,\lambda])\),
\[
           e^{-b}\le p+(1-p)e^{-1-b},\qquad
           p\ge\frac{e^{-b}(1-e^{-1})}{1-e^{-1-b}}\ge e^{-2b}.
                                                                    \tag{3}
\]
For the last step \(e^b(1-e^{-1})-(1-e^{-1-b})\) vanishes at zero and has positive derivative for \(b\ge0\). Keeping the factor \(1-p\) is useful at small \(z\).

Let \(P_{\rm c}\) be projection onto constants on the slice, and put \(R=P_{\rm c}+B_h(\lambda)\). It is a positive contraction, the compression of the whole band including zero, and \(B_h(\lambda)\) annihilates the constants. By Hilbert–Schmidt Cauchy,
\[
     e^{-2b}\le {\rm Tr}(F_h R)
          \le\sqrt{ {\rm Tr}\,F_h^2}\sqrt{{\rm Tr}\,R^2}
          \le e^{-z/2}\sqrt{1+N_{2,h}(\lambda)} .
\]
The last inequality uses \({\rm Tr}\,F_h=1\) and \(\|F_h\|=e^{-z}\). Thus
\[
                  \log(1+N_{2,h}(\lambda))\ge z-4b.                \tag{4}
\]
With the unsquared visible count one would instead get \(z-2b\) from the operator norm bound. That count is larger term by term.

In stage \(j\) suppose \(R_j\le z_h\le2R_j\). If \(z_{h-2k_j}\le(89/88)z_h\), then \(b\le z_h/8\le R_j/4\), hence \((1+b)/u\le\lambda_j\). The visible count is nondecreasing because enlarging the spectral band increases the compression in positive operator order, and the trace of a square is increasing in this order. This follows by expanding the square and taking the trace of the positive increment and its cross term against the earlier operator. By (4) we then have \(\log(1+N_{2,h}(\lambda_j))\ge R_j/2\). The strict inequality in (1) excludes exactly this case.

### 3. The deterministic list

The starting period is even and at least \(m/2\), and the last period is \(m\). At every application \(h-2k_j\ge h_{\rm start}\ge2\). Since \(A\) has spectrum in \([0,1]\), \(z_h\) is nonincreasing in \(h\). Start stage \(J\) with \(z_{h_{\rm start}}\le Z_*\le2R_J\). For any stage beginning with \(z\le2R_j\), suppose the terminal value is at least \(R_j\). Every tested period in the stage then has a value in the interval of Section 2. Thus each step decreases the value by a factor strictly below \(88/89\). This is impossible, since
\[
                   89\log(89/88)\ge1>\log 2.
\]
The terminal value is strictly below \(R_j\), which equals \(2R_{j-1}\) when \(j>0\). Induction gives \(z_m<1/40\) and \(K_m\le 2z_m<1/20\). The argument does not assume simultaneous diagonalization of generators from different periods.

### 4. Ways to certify the band bound

The estimates below are analytic tests. A sample of a few low eigenfunctions alone gives no upper bound on the omitted contribution.

**Conditional means.** Let \(\{\psi_a\}\) be an orthonormal basis for the field heat energies in \((0,\lambda]\), in the chosen spaces. Write \(v_a(x)=\mathbb E_h[\psi_a\mid X=x]\), with the orbit observation if that version is used. Then
\[
  B_h(\lambda)=\sum_a v_a\otimes v_a^*,\qquad
  N_{2,h}(\lambda)=\sum_{a,b}|\langle v_a,v_b\rangle_{\rho_h}|^2 .
\]
This is basis independent. A bound on \(\sum_a\|v_a\|^2\), or on the rank of the field band, suffices by \(0\preceq B_h(\lambda)\preceq I\).

**One pair under stochastic heat.** Let \(q^{\rm heat}_{h,\theta}\) be the density of the two selected slice observations at stationary heat times zero and \(\theta>0\), relative to their product of marginals. Define their chi-square divergence
\[
              \chi_h^2(\theta)=
                \iint |q^{\rm heat}_{h,\theta}-1|^2\,d\rho_h\,d\rho_h .
\]
For orbit observations read \(\rho_h\) here as their common marginal. The compressed heat is \(J_h^*e^{-\theta\mathcal L_h}J_h\) and has this pair density as kernel. Subtracting \(P_{\rm c}\) gives squared Hilbert–Schmidt norm \(\chi_h^2(\theta)\). Functional calculus and compression give
\[
  0\preceq B_h(\lambda)\preceq
         e^{\theta\lambda}(J_h^*e^{-\theta\mathcal L_h}J_h-P_{\rm c}),
          \qquad
     N_{2,h}(\lambda)\le e^{2\theta\lambda}\chi_h^2(\theta).
\]
All heat kernels at positive time here are Hilbert–Schmidt, for example by ellipticity and compactness before compression. At a given stage one sufficient test is
\[
      \theta_j=R_j/(8\lambda_j),\qquad
      \chi_h^2(\theta_j)<e^{-R_j/4}(e^{R_j/2}-1).
\]
This replacement can charge high energies too. It is one route to (1), with no claim of equivalence. The law in this test differs from the opposite-slice density \(q_h\) of Section 1.

**Limited sums of eigenvalues.** An alternative to (1) uses only the largest eigenvalues of \(B_h(\lambda_j)\). For a finite rank positive operator \(D\) write \(\mathcal K_D(s)\) for the sum of its \(\lfloor s\rfloor\) largest eigenvalues plus the fractional part of \(s\) times the next eigenvalue, with zeros appended. At each tested period it suffices to have
\[
                \mathcal K_{P_{\rm c}+B_h(\lambda_j)}(e^{2R_j})
                                            <e^{3R_j/4}.           \tag{5}
\]
Indeed in the alternative excluded in Section 2, (3) implies
\[
 e^{-2b}\le {\rm Tr}\big(F_h(P_{\rm c}+B_h(\lambda_j))\big)
          \le e^{-z}\mathcal K_{P_{\rm c}+B_h(\lambda_j)}(e^z).
\]
For the upper bound use an eigenbasis of the operator in parentheses. The diagonal weights of \(F_h\) are nonnegative, sum to one and are at most \(e^{-z}\). Allocating mass to the largest eigenvalues first maximizes this sum. Thus the sum in (5) is at least \(e^{z-2b}\ge e^{3R_j/4}\). This suffices for the induction, without having to deduce (1) from (5).

For example with \(\alpha_j=(e^{3R_j/4}-1)/(2(e^{2R_j}-1))\), it suffices that fewer than \((e^{3R_j/4}-1)/2\) nonconstant eigenvalues of \(B_h(\lambda_j)\) exceed \(\alpha_j\). Charge each of these by one, the constant by one, and the remaining nonconstant mass by at most \(\alpha_j(e^{2R_j}-1)\). This criterion tolerates any number of smaller eigenvalues. The cutoff first selects energies, then this test counts the large eigenvalues of their compressed projection.

### 5. Reference choices and allocating the periods

When using (1) or (5), upper bounds on the required cutoffs can replace the exact cutoffs. For (5) this follows from the variational maximum over the diagonal weights just used, or the positive order for partial sums. The rounding convention gives
\[
             \lambda_j\le 64 c_*d^2\,\frac{t}{m^2}
                                      \frac{1+R_j/4}{w_j^2}.        \tag{6}
\]

**With one bounded reference.** Let \(m=LM\) be even, \(L\ge2b_0\), and suppose the smaller torus at time \(b_0 M\) and spatial sides \(2b_0 M\) has cost \(K_{b_0M}\le B\) at the same bare parameter. Assume \(b_0 M\) integral. For \(m/2\le h\le m\), YM-R165 (1) gives
\[
             z_h\le 2z_h-z_{2h}\le (2L/b_0-1)^3 B .
\]
Thus take \(Z_*=\max(1/40,(2L/b_0-1)^3 B)\). For fixed \(b_0>0,\ B<\infty\) there are \(O_{b_0,B}(\log(2+L))\) tested periods, with thresholds from \(1/40\) through \(O_{b_0,B}(1+L^3)\). Each fixed eligible \(L\) admits the floor requirements for sufficiently large \(M\).

Uniform weights \(w_j=1/(J+1)\) give the first cutoff scale in the result. For any fixed \(\epsilon>0\) one may use weights proportional to \((j+1)^{-1-\epsilon/2}\), normalized by the infinite sum. Then \(w_j^{-2}\le C_\epsilon\log^{2+\epsilon}(2+R_j)\), proving the second scale. Another option uses weights proportional to
\[
              [(j+1)\log^{1+\epsilon/2}(j+2)]^{-1}.
\]
They are summable by the integral test and give an upper bound on \(w_j^{-2}\) by a constant times
\(\log^2(2+R_j)\log^{2+\epsilon}(2+\log(2+R_j))\).
These are allocations chosen in advance. Removing the logarithmic dependence on \(L\) at small fixed \(R_j\) can increase the required energy range at the largest \(R_j\). The statements use the list corresponding to the chosen weights.

For the physical application choose one eligible fixed multiplier \(L\) and arbitrarily fine meshes at which the reference and all the required band tests hold together. The conclusion is \(K_m<1/20\) on that sequence. A bound on the reference **density** alone cannot be substituted for this \(B\).

**Without a separate reference.** At fixed \(L\), \(t\asymp\log M\), use \(Z_*=\max(1/40,12t(2m)^3)\). The diagonal step is at most one, and the constant trial gives \(\|T\|\ge e^{-12t(2m)^3}\) by bounding each of the \(6(2m)^3\) face prices by two. The continuous positive kernel trace formula then gives \(z_h\le z_1\le12t(2m)^3\). In this case the stage count is \(O(\log m)\) and the highest threshold reaches order \(t m^3\). The stated weights still meet the rounding requirement eventually, since the smallest weights decay at most polynomially in the number of stages. This version avoids a second spatial geometry at the cost of a much wider band.

## Not done / not checked

GAP: The moving row estimate is a separate paper input. Neither the visible counts, the chi-square test nor the limited sums have been bounded at the required physical sizes. The period list uses different full generators, even though its physical transfer is fixed. Estimates on one ring alone do not give all the other estimates in (1). A low-energy count controls only the stated finite transfer implication under these hypotheses. No mass gap, uniqueness of continuum limits or construction of the field follows here.

## Resume here

Check the thermal weighting of the heat spectrum in (2) and the retained \(1-p\) in (3). For each stage, an upper bound on the compressed projection or its largest eigenvalue sums is enough. Seek a uniform estimate for the selected ring family, with the operator order and all spatial center sectors preserved.
