# YM-R188 | A finite Wilson record by stopping at the first separating cells

## Result

Use the periodic four-dimensional fundamental \(SU(2)\) Wilson law, \(t/\log M\to a>0\), time \(m=LM\), spatial periods \(2m\) and spatial volume \(V=(2m)^3\). Fix the positive integer \(L\). For each \(D>0\) we construct a finite random record \(S_X\) in a collar of the time-zero spatial field \(X\). Its maximum encoding length in bits is
\[
       C V\, t^{-3/160}(\log t)^{7/4}=o(V).
\]
The only field observations reported are fixed-precision wall and cap labels of selected **successful** cells. The record includes their locations through a bounded exploration transcript. No failed cell requires a more precise field value. There is one exceptional symbol \(\bot\). Conditional on any other record of positive probability, \(X\) is exactly independent of the exterior, including the two outer spatial slices. The probability of \(\bot\) and the **total** residual mutual information with that exterior given \(S_X\) are both \(O(M^{-D})\).

The record is randomized. Some selected labels can lie several cells away from time zero. The assertion concerns screening after conditioning on these labels and the exploration transcript. It leaves open the total information shared by two such records near opposite times. We give the resulting conditional test for the six-percent bound in section 5.

## Labels

**conjectured**. Paper argument using the one-cylinder comparison of YM-R183, positive splitting of YM-R186 and price moment of YM-R177. It uses integrated densities, without a claim of efficient sampling. The exact countable alphabet in YM-R186 already gives an approximate finite alphabet by truncation. Here the output uses only the coarse labels, the search decisions and the possible exceptional symbol. No level refinements enter even before truncation. No simulation or formal replay.

## Evidence

### 1. A slab with two spatial ends

Use probability Haar on positive links. Put \(c_p=1-\operatorname{Re}U_p\) for unit quaternions. Use
\[
 \ell=\lfloor t^{1/40}/2\rfloor,\quad R=2\ell,\quad
 h=\lceil R^{1/4}(\log t)^{3/4}\rceil,\quad
 N=R^3(h+1),\quad s=N\log t/t,\quad \eta=C_*t^{-1/20}.
\]
Here \(C_*\) is sufficiently large and fixed. As in YM-R186, cut each spatial circle into intervals of lengths in \([\ell,R]\), with \(n\asymp V/R^3\) spatial cells in all. A spatial vertex is on a wall if a coordinate is an interval endpoint. A spatial link touching the strict interior of a cell belongs to that cell. The remaining spatial links and the temporal links based at wall vertices are called wall links.

Use the two strips from time zero to times \(\pm qh\), where the integer \(q\) will be chosen and \(2qh<m\). Divide each into \(q\) layers of height \(h\), numbered from time zero out. When traversing in the negative time direction, invert temporal links. The two strips meet only at time zero. Take as a slab cell a closed spatial cell times one closed time interval of height \(h\). Keep all spatial fields at layer ends and all wall links. In a cell \(\alpha\) denote its nonwall spatial end data by \(a_\alpha,b_\alpha\) in outward order, and its wall history by \(W_\alpha\). In this note the ends at times zero and \(\pm qh\) are also layer ends.

Give each elementary face in the closed strips to one incident slab cell. A shared spatial face is thus paid for only once. Integrate every other interior variable of each cell. The result for the retained variables and exterior is proportional to
\[
             L_{\rm ext}\prod_{\alpha}L_\alpha(W_\alpha,a_\alpha,b_\alpha).
                                                                   \tag{1}
\]
Every Haar variable is integrated once. The exterior depends on the strips only through the spatial ends at \(\pm qh\). A face meeting two cells is either confined to a wall or contained in a spatial end. Thus the difference between the full closed-cylinder action in YM-R183 and the assigned action is a sum of functions of the wall and of each spatial end separately, given the wall. In particular, at a fixed wall the four-endpoint cross ratio of \(L_\alpha\) is **exactly** that of the compact integral \(H\) of YM-R183. Each \(L_\alpha\) is positive and continuous. Adjacent factors in (1) can share many raw variables.

### 2. One binary mark per queried cell

Use the mesh of YM-R186 on \(W_\alpha\), of coordinate width \(2^{-\lceil4\log_2 t\rceil}\), and a fixed representative \(\bar W_\alpha\) in each wall cell. Use the same coding for a shared link wherever it occurs. At this representative take the YM-R183 tag on the inner end \(a_\alpha\) only. This tag fixes bins of width \(t^{-4}\) for the projected spatial modes \(\sqrt\lambda\le A\log t/h\) in the relative, tree-framed chart. Use fixed tie rules. The tag is a function of \(a_\alpha\) alone once the wall label is specified.

Suppress \(\alpha\). At fixed wall and tag labels write \(L^0(a,b)=L(\bar W,a,b)\). Let \(E,B\) be the projections onto the respective ends of all paths at the representative wall with full closed-cylinder price at most \(s\) and inner end in the closed tag. The product \(E\times B\) is the one in YM-R183 section 3. Its cross ratio for \(L^0\) lies in \([e^{-\eta},e^\eta]\) by that note's (8). This includes the determinant and nonlinear errors, even for exchanged ends without a given cheap path. For all raw data with the specified wall label,
\[
         e^{-\delta_t} L^0\le L\le e^{\delta_t} L^0,\qquad
         \delta_t=CtNt^{-4}=o(\eta).
\]
This follows by bounding the change in each face before integration. The same unmultiplied price change \(O(N t^{-4})\) applies to the full closed cylinder.

As in YM-R186, put \(p_*(b)\) proportional to \(\mathbf1_B(b)\max_{a'\in E} L^0(a',b)\), with respect to end Haar. Define
\[
 \begin{split}
       G(a,b)&=e^{-2\eta}\mathbf1_E(a)
                  \left(\int_B L^0(a,b')\,db'\right)p_*(b),\\
       D_\alpha(W,a,b)&=L(W,a,b)-G(a,b).
 \end{split}                                                       \tag{2}
\]
In the empty or zero-normalizer case put \(G=0\). Otherwise, maximizing the cross-ratio inequalities at one point and integrating at the other proves
\[
 e^{-3\eta-\delta_t}\le G/L\le e^{-\eta+\delta_t}
              \quad\text{on } E\times B,\qquad
 0\le G\le L\quad\text{everywhere}.
\]
For example with \(f(b)=\mathbf1_B(b)\max_{a'\in E}L^0(a',b)\), apply
\(L^0(a,b')f(b)\le e^\eta L^0(a,b)f(b')\) on \(B\times B\) and its reverse. The sets are compact, the labels are finite and the functions measurable as in YM-R183. If \(E\ne\varnothing\) and the normalizer is zero, the event \(b\in B\) with those labels has probability zero by strict positivity and absolute continuity.

Given the path, mark a cell successful with probability \(G/L\) and failed otherwise, using separate private draws. The mark uses only retained data. In the joint density a success replaces \(L\) by \(G\), and a failure replaces it by \(D_\alpha\). For fixed labels a success is a product of two functions, one per nonwall end, with no dependence on remaining true wall values. The label indicators themselves are a product of one-link wall indicators and one inner-end indicator. For a failure we keep the whole factor \(D_\alpha\), with the labels used in computing (2) understood as functions of its arguments. We need not record them.

Write \(F_\alpha\) for failure. For any \(k\) distinct cells,
\[
             \Pr\left(\bigcap_{\alpha\in J}F_\alpha\right)
                           \le \rho^k,\qquad \rho=C\eta,\quad |J|=k.    \tag{3}
\]
Indeed if the full price of the original closed cell is at most \(s/2\), replacing the walls gives a witness of price at most \(s\) in the appropriate closed tag. Thus the conditional failure probability is at most \(C\eta+\mathbf1_{H_\alpha}\) almost surely, where \(H_\alpha\) is the event of full price above \(s/2\). Any original face occurs in at most four closed cells. A temporal face has at most two transverse spatial coordinates on grid lines. A spatial face can belong to two adjacent time intervals and at most two spatial cells. Hence for \(j\) specified high-price events the price on the union of at most \(CjN\) distinct faces exceeds \(js/8\). Apply YM-R177 (1) with exponent \(t/2\), or YM-R174 on the stated physical trajectory. This gives \(e^{-cjN\log t}\) as a probability upper bound. Expand the product of the conditional failure probabilities using independence of the private draws and absorb the exponential term into \(\rho\). This does not assert domination after conditioning on particular field labels.

### 3. An adaptive exploration

Join distinct slab cells whenever their closed boxes intersect. In each spatial coordinate at most three intervals have this property. Taking account of time as well gives maximum degree \(\Delta\le80\), including the seam at time zero. Use the following fixed exploration, with deterministic tie breaking.

1. Start a queue with all \(2n\) cells incident to time zero. Query a cell only once.
2. On success, record that decision and its wall and inner-end labels. Do not add any neighbors.
3. On failure, record just the failure decision. Add all its as yet unlisted neighbors to the queue.
4. Emit \(\bot\), in place of the entire transcript, if a failed cell touches an outer layer end at time \(\pm qh\) or the number of failed cells reaches \(n\). Otherwise emit the transcript when the queue empties.

The positions are recovered by running the same queue on the recorded decisions. No address of order \(\log V\) is necessary. At most \((2+\Delta)n\) cells are queried, even for an aborted search. One may sample marks lazily because the draws are independent conditional on the path. For probability estimates they may instead all be prepared before the search.

The exceptional probability satisfies, for all large \(t\),
\[
     p_\bot\le 2n\, \Delta^{q-1}\rho^q
                      +2^{(2+\Delta)n}\rho^n .                     \tag{4}
\]
Indeed a reached failure in the outermost layer has a chain of distinct failed predecessors to the initial queue. There are at least \(q\) cells on it since the layer index changes by at most one. Count its first \(q\) cells and apply (3). For the other event, every binary sequence of at most \((2+\Delta)n\) decisions ending with the \(n\)-th failure determines its queried positions. Pad by successes to the common maximum. There are at most \(2^{(2+\Delta)n}\) such sequences, and for each one the \(n\) required failures are on a specified set. We can ignore the required successes and apply (3). This avoids inferring any conditional probability bound at an adaptively selected cell.

A successful cell uses at most
\[
       C\left[R^2(h+1)\log t+
                      (1+R\log t/h)^3\log t\right]
\]
bits in addition to the decision. The first term pays for the local wall history even when shared values are repeated. The second is the number of tagged modes times the bit width of a coefficient from YM-R183. The finite code includes a leading bit to signal \(\bot\). Use known fixed widths within each transcript and pad unused positions if desired. Its maximum length is at most
\[
  1+C V\left[\frac{h\log t}{R}+\frac{(\log t)^4}{h^3}
                                   +\frac1{R^3}\right]
             \le C' V R^{-3/4}(\log t)^{7/4}.                      \tag{5}
\]
The bound is independent of \(q\). Private fair bits needed to decide each Bernoulli mark have expectation at most two assuming exact probabilities, as in YM-R183. The search does not require a coordinate refinement of any end or wall. In particular the private bits do not function as a shared seed.

### 4. Screening at a nonexceptional transcript

Consider one complete nonexceptional record of positive probability. The recorded decisions specify disjoint sets of queried failures, queried successes and unqueried cells, denoted \(\mathcal F,\mathcal P,\mathcal U\). There is no adjacency between \(\mathcal F\) and \(\mathcal U\). No failure touches an outer end and no unqueried cell touches time zero.

The joint density for this record is obtained from (1) by the following operations.

* Replace a queried failed factor by \(D_\alpha\) of its actual arguments.
* Replace a queried successful factor by \(G\) at the specified labels, times the indicators specifying those labels.
* Leave every unqueried factor equal to \(L_\alpha\).

Indeed, the identities of subsequent queries and the decision to stop are deterministic functions of the preceding binary outcomes. There are no further constraints on the fields or on unqueried marks. Summing over those marks restores the unqueried factors. This is the point of including the search history.

Take as units each nonwall spatial vector of an individual spatial cell on a layer end and each raw wall link separately. Every unit containing a source variable or incident to \(\mathcal F\) goes on the source side. Every unit incident to \(\mathcal U\), to the exterior or to an outer end goes on the exterior side. The preceding three geometric facts make these two assignments disjoint. Assign remaining units arbitrarily. A queried success gives a product of unary functions in these units. In particular the inner tag indicator no longer couples an end to an unobserved wall since its **representative** wall is specified. Shared raw wall links stay single integration variables. The two sides therefore carry separate nonnegative factors in the record density. After normalization and integration this proves
\[
       X\ \perp\ {\rm exterior}\ \mid S_X=\sigma
                         \quad(\sigma\ne\bot).                      \tag{6}
\]
The exterior here includes the original fields outside the collar and the two full outer end slices. Fields integrated out from the interiors in (1) are not part of this exterior.

For any observation \(U\) of the exterior with its own independent randomness, the whole residual information satisfies
\[
 I(X;U\mid S_X)\le p_\bot
     \left[C V\log(2+t)+\log(1/p_\bot)\right]=:\varepsilon_X,       \tag{7}
\]
with value zero at \(p_\bot=0\). To see this, the unmarked joint law of \(X,U\) is bounded by \([C(1+t)^{3/2}]^{3V}\) times slice Haar times the marginal law of \(U\). This follows by successive disintegration using the uniform one-link tilt estimate from YM-R183. The conditional law for \(\bot\) is dominated by the same product reference with the constant divided by \(p_\bot\), since taking a subevent only decreases the joint measure before normalization. Its mutual information is at most its divergence to this product reference. Other outcomes have zero conditional information by (6). The probability of an exceptional symbol alone would not be sufficient for this conclusion.

### 5. Absolute accuracy and the physical test

Given \(D>0\) take, for example,
\[
        q=\left\lceil 40(D+9)\frac{\log M}{\log t}\right\rceil.
\]
Eventually \(\Delta\rho\le t^{-1/40}\), and the second term in (4) is exponentially small in \(n\). Since \(n\le C_L M^3\), \(p_\bot=O(M^{-D-6})\) and (7) is \(O(M^{-D})\), using monotonicity of \(p\log(1/p)\) near zero. Also \(qh=o(m)\). The physical length multiplier and the desired error are chosen before the sequence of meshes.

Take \(m\) even and use two such collars at times zero and \(m/2\) with independent randomization. Write \(Y\) for the opposite spatial slice, \(P\) for the joint law of the records and the two slices, and \(Q\) for the law obtained by retaining the record pair and resampling the two slices independently from their respective one-record conditional laws. The other collar, including its search decisions, is an allowed exterior observation. By the chain rule,
\[
 \begin{aligned}
 D_{\rm KL}(P\Vert Q)
   &=I(X;S_Y\mid S_X)+I(Y;X,S_X\mid S_Y)
                      \le\varepsilon_X+\varepsilon_Y=:\varepsilon,\\
 I(X;Y)&\le I(S_X;S_Y)+\varepsilon .
 \end{aligned}                                                       \tag{8}
\]
For the second line, adjoining both records only increases the information, and the increase over the record information is exactly the divergence on the first line.

Write \(k\) for minus log affinity of two copies against the swap of second sides. For the physical transfer \(T\), let \(Z_j=\operatorname{Tr}T^j\) at spatial periods \(2m\), and \(K_m=2\log Z_m-\log Z_{2m}\). The opposite law has density \(T^{m/2}(x,y)^2/Z_m\) relative to slice Haar, so \(k(X,Y)=K_m\). As in YM-R177, data processing, \(k\le2I\) and the square-root distance bound under (8) give
\[
    K_m\le2I(S_X;S_Y)+2\varepsilon,\qquad
    e^{-K_m}\ge e^{-k(S_X,S_Y)}-2\sqrt{2\varepsilon}.                 \tag{9}
\]
Indeed, the norm of the difference of the two-copy square roots is at most \(\sqrt{2\varepsilon}\) since squared Hellinger distance without a half is at most relative entropy. The swap preserves norm. Taking the two record-to-slice kernels under \(Q\) cannot lower the affinity.

Thus \(I(S_X;S_Y)\le1/80\) or \(k(S_X,S_Y)\le1/40\) gives \(K_m\le1/20\) eventually on its hits. In particular \(50Z_m^2\le53Z_{2m}\). Conversely, the adaptive exploration does not require access outside its own collar. Conditional on the four spatial end slices the two records are generated by separate kernels. Use the product majorant of YM-R183 (17) with \(b=2qh,\ d=m/2-b,\ 1\le u\le d\). It gives
\[
       2I(S_X;S_Y)\le4(2m/u-1)^3 K_u(t),
\]
where \(K_u(t)\) uses spatial periods \(2u\) and time \(u\). In detail the two length-\(d\) kernels in the four-slice density are bounded by products of the square roots of their diagonal entries by positivity. The majorizing mass is at most \(S_d^2/S_m\), with \(S_j=Z_j/\|T\|^j\). Here the \(S_j\) all have spatial periods \(2m\). By positive semidefiniteness and normalization, \(S_m\ge1\) and \(1\le S_{2d}\le S_d\), giving \(\log S_d\le 2\log S_d-\log S_{2d}=K(d;m)\). The spatial comparison of YM-R165 is \(K(d;m)\le(2m/u-1)^3 K_u(t)\), changing to spatial periods \(2u\).

At frequent six-percent hits with \(m_0=L_0M\ge512\) take \(m=3600m_0\), \(u=m/3\) at the same parameter. Then \(u\le d\) eventually. The YM-R134L growth bound as used in YM-R168 gives \((1699/100)K_u(t)\le (99/100)^{1200}\le 1/400^2\). Both record tests follow. The fixed-length existential versions of the three tests are therefore equivalent after resizing, subject to the cited inputs. No step uses a multiplier diverging along the mesh sequence.

## Not done / not checked

GAP: the records themselves may remain strongly correlated. The absolute error applies to the cost of screening **given** a record. It does not show that the mutual information of opposite records is small. This distinction persists even if the failure clusters are extremely dilute. The proof uses the short-cylinder estimate, joint moment and transfer comparisons cited above. There is no physical seed or mass-gap proof.

## Resume here

Compare the correlation of these coarse random records with that of deterministic labels in the full buffer. An argument based on rare failure paths alone must also deal with the correlations of the success labels and the adaptive search decisions.
