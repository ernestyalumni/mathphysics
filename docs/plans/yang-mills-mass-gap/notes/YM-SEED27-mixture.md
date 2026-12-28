# YM-SEED27. Subtracting the common Wilson response at successive complete skins

## Result

Fix the actual prefix Z on a later skin K. Use one force-biased input probability \(\lambda\) after conditioning on Z. In (2) we subtract the mixture contribution from the relative entropy drops through complete skins. There is a second subtraction. It retains just the information in a binary observation of a component of the earlier inward force. With this subtraction the estimate of the surviving force square, and also of every successive drop, is accurate within a factor \(1/(1-t^2)\) at any chosen observation strength \(0<t<1\). All comparisons keep the original field.

We also give an additive test of those drops on the actual Wilson law. It uses conditional projections on small sets of links under their interacting densities. When the first input skin is adjacent to the earlier skin, the test yields an explicit all-coupling absolute loss
\[
       V-[|E[H\mid\mathcal E,K]|^2]\ \ge\
          \frac{[\mathcal B]}{2\cdot10^{10}(1+\beta)^2}.             \tag{1}
\]
Here \(\mathcal B\) in §4 is the sum of squared local coefficients of the inward force contracted with the actual Poisson field, combining coincident one-link contributions first. The bound is uniform in the farther width and uses no volume factor on the right. Its crude guaranteed **fraction** of V can still vanish. The proof pays the first transition once. Subsequent terms test the same propagated prediction on later skins.

An obstruction in §6 applies even after the first mixture subtraction. On a growing microscopic sequence of Wilson doublings, the surviving input information exceeds the useful absolute budget for the entropy test, uniformly over the earlier force on its active histories. The obstruction allows a distant prefix away from the comparison squares. It does not give a lower bound on the surviving directional prediction.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED19, SEED20, SEED22 and SEED26 and the earlier inputs used there. The PI supplied the coherent relative entropy identity. Same-family collaborators checked the plaquette geometry and the local variance constants. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED18b-doubling SEED19-field SEED20-jump SEED20b-swaps \
    SEED22-information SEED26-capacity
do
    git show 97c4e23d3:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Keep one law through all comparisons

Use SEED20 (1) on the ordinary periodic SU(2) Wilson field of periods \(4s,8s,8s,8s\). A skin consists of the positive links anchored on the vertex boundary of the indicated cube. Keep \(\mathcal D=(t_{\rm obs},B_Y,C,\sqrt{t_{\rm obs}}U+G)\), \(\mathcal E=(\mathcal D,R)\), the bracket \([f]=\tfrac12\int E[\sigma^2 f]\,dt_{\rm obs}\), the same earlier full R at h and the earlier Poisson field \(v_0\). At distance \(w\ge1\) inward from R let J be the full input skin. Choose complete nested skins
\[
               J=T_0,\quad T_1,\ \ldots,\ T_n=K,\qquad n\ge1
\]
strictly farther inward with each step. K is the raw endpoint at l or a full separator before it. Keep any fixed subset Z of its raw readings. Work at the history \(\mathcal H=(\mathcal E,Z)\). Treat \(T_n\) as its suffix given Z. Let
\[
 \begin{split}
 H&=E[v_0(K^--E[K^-\mid R])\mid\mathcal E,J],\qquad V=[|H|^2],\\
 A&=H-E[H\mid\mathcal H],\qquad a=E[|A|^2\mid\mathcal H],\qquad
 P_Z=[|E[H\mid\mathcal H]|^2],\\
 m_i&=E[A\mid\mathcal H,T_i],\qquad d_i=E[|m_i|^2\mid\mathcal H].
 \end{split}
\]
Here \(K^-\) is the inward score on R. The actual conditional input law is \(\mu=\mathcal L(J\mid\mathcal H)\). On \(a>0\) use \(d\lambda=(a+|A|^2)d\mu/(2a)\) of SEED26 throughout. All zero-variance histories have zero directional price and can use \(\lambda=\mu\). The ordinary prediction uses \(\mu\) even when its entropy representation uses \(\lambda\).

Write \(q_{i,u}\) for the conditional law of \(T_i\) given the history and \(J=u\). Complete separation, with Z pinned on the inward side, gives common transitions \(L_i\) with \(q_{i+1,u}=q_{i,u}L_i\). In particular \(m_0=A,\ d_0=a\), and \(E[m_i\mid\mathcal H,T_{i+1}]=m_{i+1}\). Put \(p_i=\int q_{i,u}d\lambda(u)\). Starting at any positive index choose a positive reference with finite comparisons, for example the true marginal at that index, and propagate \(Q_{i+1}=Q_iL_i\). Use
\[
 F_i=\int D(q_{i,u}\Vert Q_i)d\lambda(u),\qquad
 G_i=D(p_i\Vert Q_i),\qquad I_i=I_\lambda(J;T_i).
\]
All information quantities are at the fixed history, with natural logs. The finite-cutoff densities are strictly positive, and bounded above and below on the raw free coordinates. At \(i=0\) the law at fixed input is a point mass. We **exclude** that index from the full-input entropy differences.

The chain rule gives
\[
 \begin{split}
 F_i-G_i&=I_i,\\
 (F_i-F_{i+1})-(G_i-G_{i+1})
        &=I_i-I_{i+1}=I_\lambda(J;T_i\mid T_{i+1}).                 \tag{2}
 \end{split}
\]
Indeed the first drop is the mean relative entropy of the reverse conditional of \(T_i\) given \(T_{i+1}\) under \(q_{i,u}L_i\) against that under \(Q_i L_i\), averaged over \(\lambda(du)q_{i+1,u}\). The second uses \(p_i L_i\) in place of \(q_{i,u}L_i\), averaged over \(p_{i+1}\). The forward factors in the joint comparison cancel. Independent reference choices at different layers preserve both algebraic identities. The separate reverse interpretations require coherence. One can start with the pushed mixture from SEED26 at the first index where its geometry applies.

### 2. Isolating the force within the same mixture

Define the raw vector \(Y_0=v_0 K^-\) with real components r. Choose nonnegative \(b_r\), fixed by \(\mathcal E\), such that \(|Y_{0,r}|\le b_r\). One choice is \(6\beta\sum_{e\in R}|v_{0,r,e}|\) by the six incident faces, with tangent norms on the unit spheres. Put \(B^2=\sum_r b_r^2\), omitting zero rows. If B vanishes use a dummy row and a fair sign, with zero directional costs.

Under the single \(\lambda\) experiment draw an auxiliary indicator D at J with
\[
               \Pr(D=1\mid J)=a/(a+|A|^2).
\]
At zero a take an independent fair indicator. Then \(\Pr(D=1)=1/2\) and the accepted input law is exactly \(\mu\). On acceptance choose r with probability \(b_r^2/B^2\) and output a sign S with conditional mean
\[
                 t\, E[Y_{0,r}\mid\mathcal E,J]/b_r .
\]
Use fixed dummy readings on rejection. All auxiliary variables can be drawn independently of the downstream transitions given J. On acceptance the sign may equivalently be read on the earlier side of J with mean \(tY_{0,r}/b_r\), since J separates every free link of the inward score from the farther readings. This remains valid for \(w=1\) when the score is already known at J and R. Denote the combined reading by \(D_*=(D,r,S)\).

For \(i>0\) the additional subtraction is
\[
 C_i=I_i-I_\lambda(J;T_i\mid D_*)-I_\lambda(D;T_i)
                 =\tfrac12 I_\mu(S;T_i\mid r).                    \tag{3}
\]
The equality follows by the Markov property through J and independence of the row choice on acceptance. On the right use the stated active row distribution. For \(i=0\) use only this finite right side. The same chain rule for drops gives
\[
 C_i-C_{i+1}=\tfrac12 I_\mu(S;T_i\mid r,T_{i+1})\qquad(0\le i<n).
\]
Thus the tag removes input information unrelated to the signed force and retains the same prefix law. It uses an exact thinning of the fixed mixture, with no fresh force bias at later skins.

Put \(j(x)=((1+x)\log(1+x)+(1-x)\log(1-x))/2\). For the row r define \(x_i=E_\mu[S\mid r,T_i]\) and \(x_*=E_\mu[S\mid r]\). Their difference is \(t\,m_{i,r}/b_r\). Also \(E_\mu[x_i\mid r,T_{i+1}]=x_{i+1}\). The Bernoulli entropy differences are the corresponding Jensen gaps for j. Since \(1\le j''(x)\le1/(1-t^2)\) on \([-t,t]\), the quadratic bounds give
\[
 \begin{split}
 d_i&\le U_i:=4B^2 C_i/t^2\le d_i/(1-t^2),\\
 d_i-d_{i+1}&\le U_i-U_{i+1}\le(d_i-d_{i+1})/(1-t^2).             \tag{4}
 \end{split}
\]
Both factors of two in (4) are needed, one for the indicator and one for the quadratic Jensen coefficient. In particular
\[
 [|E[H\mid\mathcal E,K]|^2]
  =P_Z+[d_n]\le
   \min\{P_Z+[U_n],\ V-(1-t^2)[U_0-U_n]\}.                          \tag{5}
\]
The errors against the actual square are at most \(t^2(V-P_Z)/(1-t^2)\) and \(t^2(V-P_Z)\), respectively. There is no count of layers. At infinite observation time use (4) before integrating. The subtractions defining \(C_i\) are pointwise at the history. Integrating unrelated entropy terms separately against an infinite measure could be invalid.

### 3. A lower test for each absolute drop

For any step i, choose a collection of one- or two-link blocks on \(T_i\), disjoint with no plaquette meeting two blocks. Let O contain the history and **all** raw links except those in this collection. In particular \(T_{i+1}\) is given. Under the ordinary conditional law at O the blocks are independent, each with its actual Wilson conditional density. This is because the fixed history adds no weight depending on a free link once these other links are fixed. Use the accepted branch in §2, with auxiliary readings integrated out.

For each block b take a finite vector \(f_b\) of tests of that block, with coefficients allowed to depend on O and centered at O. Let
\[
  G_b=E[f_b f_b^\top\mid O],\qquad
  D_b=E[m_i f_b^\top\mid O],\qquad
  L_i^{\rm test}=E\!\left[\sum_b\operatorname{tr}
                (D_bG_b^\dagger D_b^\top)\ \middle|\ \mathcal H\right].
\]
Use the inverse on the range and zero on the kernel. Conditional orthogonality and projection give
\[
 d_i-d_{i+1}
   = E[|m_i-m_{i+1}|^2\mid\mathcal H]
   \ge E[\operatorname{Var}(m_i\mid O)\mid\mathcal H]
   \ge L_i^{\rm test}.                                             \tag{6}
\]
Vector variance means the trace of the covariance. Disjointness alone would not imply the second inequality for the sum. One may maximize over different legal collections after evaluating their conditional bounds. For each fixed collection the contribution also has the variational formula
\[
 L_i^{\rm test}=\sup_{\phi}\,
 E\!\left[2 A\cdot E[\phi\mid\mathcal H,T_i]-|\phi|^2
                         \ \middle|\ \mathcal H\right],              \tag{7}
\]
where \(\phi\) is a sum of vector linear combinations of the \(f_b\) with O-measurable matrix coefficients and finite second moment. Complete the square at O and use the conditional expectation defining \(m_i\). Truncating coefficients on the sets where their norms are large gives the same supremum. The inner projection in (7) matters because O contains links nearer to J. Replacing it by \(\phi\) itself is generally unjustified.

Equations (5)–(7) use one fixed incoming H. In particular
\[
              [|E[H\mid\mathcal E,K]|^2]
                      \le V-\sum_{i=0}^{n-1}[L_i^{\rm test}] .       \tag{8}
\]
At a step with multiple available lower tests, including \((1-t^2)(U_i-U_{i+1})\), one may use their maximum. Adding them for the same transition would need a further orthogonality argument.

### 4. The first step when \(w=1\)

Here J is the next inward skin from R. We make (6) quantitative. Write the cube of R in coordinates \([0,m-1]^4\), so J uses \([1,m-2]^4\). Use the large nonwrapping sides in SEED19. A face with R links and strictly inward links has only J links on the inward part. Indeed the cyclic sequence of anchors is \(x,x+e_i,x+e_j,x\). If the minimal anchor x lies on R, at most one positive step reaches a strictly interior anchor, by moving off a unique lower wall. In the mixed case the other step stays on R. If x is interior, hitting R requires at least one upper coordinate at \(m-2\). The two x-anchored edges are then in J and any further interior edge is also in J. The only other possibility, an exterior x, cannot meet both sides.

Thus the free edges are a contiguous run of one, two or three sides. At fixed \(\mathcal E\), for one real row of \(Y_0=v_0 K^-\), write its variable part as
\[
       \sum_{e\ {\rm single}} b_e\cdot U_e
         +\sum_{F\ {\rm multiple}} b_F\cdot W_F,\qquad
          W_F=U_{e_1}^{\pm1}\cdots U_{e_k}^{\pm1},\quad k=2,3 .     \tag{9}
\]
Each F is a face with at least two J edges. Differentiating a fixed R factor inserts a fixed quaternion. Cyclicity of the real part puts all fixed factors outside the run. The coefficient includes \(\beta\), the row and the signed derivatives at every fixed R link in that face. Combine all single contributions on a given e, using linearity of conjugation on real coordinates. This combination is essential. Centering changes only the constant. Since \(Y_0\) is now known given \(\mathcal E,J\), (9) is also the variable part of \(A=m_0\).

Define \(\mathcal B\) as the sum over rows of
\[
                    S_1+S_2=\sum_e|b_e|^2+\sum_F|b_F|^2 .
\]
These coefficients are determined by the earlier field alone, without Z or the farther reading. Write \(D^{(r)}=E[(m_{0,r}-m_{1,r})^2\mid\mathcal H]\) for the loss of a row. Use \(r_*=(10\sqrt{1+\beta})^{-1}\). We use two single-block lower bounds proved in §5. With the entire complement fixed, a one-link affine test \(d\cdot U\) has variance at least \(r_*^4 |d|^2/512\). On two cofacial links an interaction \(U^\top B V\) with B a scalar times an orthogonal matrix, plus any separate affine terms, has variance at least \(r_*^4\|B\|_{\rm op}^2/144\).

For each multiple face select the two x-anchored links. They determine that face uniquely. No other face contains both, so given the other links the resulting interaction matrix is \(|b_F|\) times an orthogonal matrix, by norm multiplicativity of quaternions. This also holds if the third factor of the run is fixed. All other contributions are affine in one selected link or constant. Color these pairs to avoid a shared link or any plaquette meeting two pairs of a color. At most 19 links are equal or cofacial to a given link. Each belongs to at most six selected pairs. Thus the closed conflict neighborhood of a pair has size at most \(2\cdot19\cdot6=228\), and greedy coloring uses at most 228 colors. Conditional on a color's complement the row is a sum of independent pair functions and a constant. Formula (6) with all affine and bilinear coordinates, followed by summing the bounds over colors, gives
\[
                         S_2\le228\cdot144\,r_*^{-4}D^{(r)} .
\]

Color single links by the same rule using at most 19 colors. Their conditional affine coefficients \(d_e\) include contributions of multiple faces. Each such contribution has norm \(|b_F|\). Hence
\[
 \begin{split}
 \sum_e E[|d_e|^2\mid\mathcal H]&\le19\cdot512\,r_*^{-4}D^{(r)},\\
 S_1&\le2\sum_e E[|d_e|^2\mid\mathcal H]+36 S_2 .
 \end{split}
\]
Indeed each link has at most six incident faces and a multiple face contributes at most three times. Combining,
\[
 S_1+S_2\le(2\cdot19\cdot512+37\cdot228\cdot144)\,r_*^{-4}D^{(r)} .
\]
After summing rows this proves the lower bound \(\mathcal B/(2\cdot10^{10}(1+\beta)^2)\) on \(d_0-d_1\) at the fixed history, giving (1). If N is the number of terms in (9), counted over the common set of supports, then \(a\le N\mathcal B\) by testing the variance against the constant term and using Cauchy. Thus the crude relative rebate can be as small in the estimate as order \(1/(N(1+\beta)^2)\), with \(N=O(s^3)\). This reasoning requires no inequality between \(\mathcal B\) and the entire squared norm of \(v_0\). For \(w>1\) this first raw loss may have already occurred before J. It cannot be subtracted again from the smaller V.

### 5. A local estimate with the interaction kept

Use probability Haar on one or two copies of the unit three-sphere. In a conditional law with density p as above the log density has one-coordinate linear fields of norm at most \(6\beta\) at fixed neighbors. Its intrinsic Hessian has operator norm at most \(12\beta\). Indeed each diagonal block is a scalar of magnitude at most \(6\beta\), and the mixed derivative comes from at most one shared face of coefficient \(\beta\), restricted to the two tangent spaces. The absolute Laplacian is at most \(36\beta\). Integration by parts therefore gives
\[
             E_p|\nabla\log p|^2=-E_p\Delta\log p\le36\beta .
\]
At least half the mass has gradient norm at most \(6\sqrt{2(1+\beta)}\). Around such a center use independent uniform angular balls of radius \(r_*\) in each coordinate. The log density drop at any point of that product is at most \(12/10+12/100<\log4\) by the geodesic Taylor bound. The ball kernel is symmetric for Haar by equal volumes. Integrating the product-ball laws against p restricted to good centers thus gives a subprobability of density at most \(4p\). Testing against squared distance to the p mean shows that the p variance dominates one eighth the minimum variance on these balls.

At radius \(r\le1/10\) the angular variable \(\theta\) of a uniform ball has density proportional to \(\sin^2\theta\). Relative to \(3\theta^2/r^3\) it is at least \(.99^2\). Tangent variance in each direction is \(E\sin^2\theta/3\ge .99^4 r^2/5\ge r^2/6\). Radial variance is \(\operatorname{Var}(\cos\theta)\). Compare two independent angles using
\(\left|\cos x-\cos y\right|\ge .99|x^2-y^2|/2\)
and the two density bounds to obtain at least \(.99^6(3/175)r^4\ge r^4/64\). Here \(3r^4/175\) is the comparison variance of \(\theta^2/2\). This proves the affine bound.

For the interaction, center U and V separately under the two independent ball laws. The centered bilinear product is orthogonal to all the affine terms and constants. Its variance is
\(\operatorname{tr}(\operatorname{Cov}(U)B\operatorname{Cov}(V)B^\top)\).
After rotation the two tangent three-planes in four dimensions intersect in dimension at least two. Using their tangent covariance lower bounds gives variance at least \(2r_*^4\|B\|_{\rm op}^2/36\) on the ball product. Dividing by eight proves the stated pair inequality for the original interacting law.

### 6. What can survive the first subtraction in the actual Wilson law

Fix a complete threshold \(T_i,\ i>0\), at integer distance d from J, with \(s\ge C(d+3)\), \(\beta>0\). Use the positive time facet and the constants of SEED20 §§4–5. Suppose N comparison patches fit, with their lower readings disjoint from Z when \(i=n\). At an earlier threshold the terminal pins are strictly deeper. We may also condition on all of \(T_{i+1}\) for a drop. Then
\[
 \begin{split}
          I_i&\ge N\tau(\beta,d)^2,\\
          I_i-I_{i+1}&\ge N\tau(\beta,d)^2\qquad(i<n),             \tag{10}
 \end{split}
\]
at each fixed \(\mathcal H\), where \(\tau=e^{-2\beta m_*-12\beta}/(64 C_*)\) uses the removed face count \(m_*\) and test bound \(C_*\) of that construction. With no exclusions \(N\ge c(s/(d+3))^3\). In (10) N and \(\tau\) refer to the distance to the **earlier** of the two thresholds in the second line. The entropy drops can thus be large even while the retained information is also large. There is no uniform lower estimate on \(\tau\) here as d grows.

We give the change to the comparison because (10) uses a mixture on both sides. First work under \(\mu\), optionally at fixed \(T_{i+1}\). Compare the joint law of \(J,T_i\) to the product of its two marginals at these exact pins. The product can be generated by taking two independent Wilson fields at the pins and reading J on one and \(T_i\) on the other. Augment the lower reading by the first strictly deeper layer, or just its still unpinned part. Under both comparison laws this uses the same conditional kernel given \(T_i\) by complete separation. It leaves their relative entropy unchanged. If \(T_{i+1}\) is that layer, the required deeper data are supplied by the pins.

Test one comparison center after another. On J use the normalized real trace X of the upper spatial square. On \(T_i\) and its backward layer use the three bounded tests \(F_0,F_1,F_2\) of SEED20 (7). Their construction removes the spatial factors at a level together with the upward factors on its integration edges and accounts for the backward faces at the bottom. The error in reproducing the three powers of the upper trace after weighting by the common \(D_d\) is at most
\(d\delta e^{2\beta m_*}\) per power, for
\(\delta=e^{-4\beta m_*-12\beta}/(64d)\), where \(D_d\ge e^{-2\beta m_*}\).
These identities can be conditioned on previous disjoint patches, since every integration edge at levels zero through \(d-1\) remains free. On the positive facet a still deeper pin can supply a backward factor but fixes no such spatial integration edge. In the endpoint case discard any patch whose lower support meets Z. Centers spaced \(2d+6\) with the margin of SEED20 keep the integration and earlier test supports separate.

Under the joint law the conditional expectation of
\(F_2-2X F_1+X^2 F_0\)
has magnitude at most \(4d\delta e^{2\beta m_*}\). Under the product, the X in the observable is from the first field. The identity in the second field yields the conditional expectation of \(D_d(X'-X)^2\) up to the same error, with \(X'\) the upper trace in that second field. One edge of the first upper square is free even given the other links of the first field and all of the second. No previous test uses it. Its conditional law dominates \(e^{-12\beta}\) times Haar. Haar trace has mean zero and second moment \(1/4\). The resulting conditional gap is at least \(e^{-2\beta m_*-12\beta}/8\). Since the observable is bounded by \(4C_*\), the conditional total variation is at least \(\tau\). Apply Pinsker and the chain rule to the sequence of readings and use data processing. This proves ordinary information at least \(2N\tau^2\), also conditionally when the extra deeper pins are fixed.

Finally label the two branches of \(\lambda\), the ordinary half and the squared-force half. The branch is independent of all later readings given J. By the chain rule the information under \(\lambda\) dominates one half of the ordinary information. For the conditional drop apply the same chain rule **including** \(T_{i+1}\) in the conditioning and then average over its law. The ordinary branch has total probability one half, although its posterior weight at a specific \(T_{i+1}\) need not be one half. This proves (10).

For a concrete obstruction take no Z, K the full endpoint at \(l=2h\), \(w=\lfloor h/2\rfloor\), \(d=h-w\), fixed wall parameter \(b\ge2\) and infinite observation time. Use the SEED20 §5 diagonal sequence with \(\beta=(10(2h)^{10})^{80}\) and s chosen large enough at each h for the SEED18b window and \(N\tau^2\ge2h\). The exact mixture survivor has \(I_n\ge2h\) uniformly, so the entropy upper test \(4[a I_n]\) is at least \(8h V\). Even clipping it at V fails the step target there since SEED20 §5 gives
\(\liminf V/W_h\ge16/65>1/7\).
Meanwhile \(W_l/W_h\to1/16\). This tests the first subtraction alone. Neither the actual Poisson survivor nor the tag estimate (4) is bounded from below by that information comparison. The diagonal choice permits arbitrarily large s at each h and does not give a physical-width obstruction.

## Not done / not checked

**GAP:** For physical widths the remaining question is whether the tag information or the local losses give an **absolute** cost at most \(W_h/7\) up to the weighted errors of SEED19 (20). For example with the above K it is sufficient to have \(P_Z+[U_n]\le W_h/7\), or \(\sum_i[L_i^{\rm test}]\ge V-W_h/7\). Projection from the full skin down to any later prescribed reading only decreases the predicted square. A large raw-input information is compatible with a small tag information. The incoming \(V/W_h\) remains a separate requirement. At \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) retain the issued fits, cutoff first at fixed outer index and then the same prescribed outer returns. No result here settles the remaining masks or implies a continuum gap.

## Resume here

Study how much of the propagated \(m_i\) is seen by the conditional projections of §3 on blocks of increasing width. The response of the raw local expression (9) is available at the first adjacent step only. A later comparison must pay for undoing the propagation or use the true conditional mean in (7).
