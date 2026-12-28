# YM-SEED32. Paying the fine bits of the outer Wilson skin once

## Result

Fix the actual dyadic order in §1. At chord diameter \(\delta\) per link the total information in **all** the finer bits about the whole complement of Y, even with the original early list and flux label kept, is at most
\[
           \mathfrak e(\delta)=
           \frac92 m\beta\delta^2(\sqrt3+\sqrt\beta\,\delta)^2.      \tag{1}
\]
Here m is the number of late Y links. This is an ordinary Wilson bound. The key is to compare the small cells in the direction from the full complement to the outer links. Product Haar on the cells is only a reference measure. We pay one conditional entropy per late link and then average its local sensitivity using an actual Wilson face moment.

The same amount pays the entire omitted target of the alternating test, summed over every interior skin with its physical weight. Thus \(m\beta\delta^2=o(1)\) suffices to stop the tree. The remaining finite test (7) concerns only earlier splits. It can still be very large. At \(\beta\ge1\) and fine enough resolution the retained label entropy given the initial data is \(3m\log(1/(\sqrt\beta\,\delta))+O(m+1)\) nats. That entropy is distinct from its information about a distant skin.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED14, SEED18, SEED29–31b and their cited inputs. The PI suggested keeping one complement throughout each subtree. This note prices that information without requiring a bound on the worst likelihood ratio of the whole cell. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED14-late SEED18-ibp SEED29-parallel \
         SEED30-alternating SEED31b-binary
do
    git show 681c1d060:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The order

Work with the unselected periodic Wilson law of SEED30 §1, periods \(4s,8s,8s,8s\), inverse coupling \(\beta>0\), face cost \(c_f=1-\operatorname{Re} U_f\) in unit quaternions. Keep \(Y=\partial_{j_0},\ j_0=\lceil3s/4\rceil\), \(R_i=\partial_{j_0-i}\), \(D=j_0-\lfloor s/4\rfloor\), \(H\le i\le D-1\) with \(2\le H\le D-3\). The one-anchor skins include all positive links with tail on the respective box boundary. Put
\[
       \bar Y=(B_Y,C(Y)),\qquad U=Y\setminus B_Y,\qquad
       \Xi=\text{all links outside the Y list}.
\]
Here U means the raw vector of the m late links of SEED14 §2. Keep its early wall and stem list \(B_Y\), and keep the original finite physical label C. The full \(\Xi\) includes the argument of every \(\bar X\) and \(R_i\) reading. Use zero costs when \(m=0\).

Fix the geometric choices of the Y construction before revealing any values. Use facet order by normal direction and then sign, negative first. Use lexicographic order of the lower vertices of tiles and of cells within them. Use the SEED14 late list in each retained cell, with horizontal layers first in increasing height and terminal vertical jumps in increasing transverse distance from the rim. Break remaining ties by anchor and then direction. All nonlisted links are already early. Each late link has an elementary square with its other three entries earlier in this order, by the same construction. Call this the link order.

Beginning at the most significant bit, reveal one binary digit of every coordinate before proceeding to the next digit position. Within a level take links in the link order and quaternion entries in real, first, second, third imaginary order. Use the dyadic bins of \([-1,1]\) with half-open intervals, closing the rightmost at 1. Let \(J_l\) be the first l complete levels. The intersection of the four bins per link with the unit sphere has diameter at most
\(\delta_l=4\cdot2^{-l}\).
Discard null cells only. This is one tree for all the skins. Use its original conditional probabilities, including C, in every divergence test.

### 2. Reverse the information comparison

Set \(\delta=\delta_l\). The first step is a single identity using that C is a function of \(B_Y,U\),
\[
 \begin{split}
 I(\Xi;U\mid\bar Y,J_l)
 &= I(\Xi;U\mid B_Y,J_l)-I(\Xi;C\mid B_Y,J_l)\\
 &\le I(\Xi;U\mid B_Y,J_l).
 \end{split}                                                       \tag{2}
\]
This step concerns the averaged fine information alone. It allows a product reference before adding C. At fixed \(B_Y,J_l\) use probability Haar restricted to each of the m one-link cells, with product denoted by \(\lambda\). The right side is bounded above by
\[
 E\,D(P_{U\mid\Xi,B_Y,J_l}\Vert\lambda)
 \ \le\ \sum_{e\in U} E\,D(P_{U_e\mid\Xi,B_Y,J_l,U_{\ne e}}
                                          \Vert\lambda_e).          \tag{3}
\]
The first surplus is the nonnegative divergence of the marginal U law given \(B_Y,J_l\) from the reference, averaged over these data. The second inequality uses the chain rule and convexity on including every other late value in each conditional. In particular the cells at this step have no further joint constraint from C.

In each term the only varying log weight is minus \(\beta\) times the six incident face costs. For a single face fix the actually sampled value with product W. Products \(W_1,W_2\) obtained by changing just this link within its cell satisfy \(|W_j-W|\le\delta,\ |W_1-W_2|\le\delta\), by isometry also for an inverse occurrence. Since \(c(W)=|W-1|^2/2\),
\[
       |c(W_1)-c(W_2)|\le\delta(\sqrt{2c(W)}+\delta).
\]
The log weight thus has oscillation at most
\(r_e=\beta\delta\sum_{f\ni e}(\sqrt{2c_f}+\delta)\).
For a tilt with log oscillation r, divergence from the reference is at most \(r^2/8\). Indeed integrate the second derivative of the log normalizer against the interpolation parameter from zero to one, using the variance bound \(r^2/4\). The oscillation bound holds for **each** representative of the one-link cell. We may therefore average the resulting estimate using the original sampled link.

By SEED29 §4 at the unconditioned Wilson law \(E\exp(t\beta c_f)\le(1-t)^{-3/2}\) for \(0<t<1\). Taking the derivative at zero gives \(E c_f\le3/(2\beta)\). Minkowski in the original law gives
\[
        \|r_e\|_2\le6\beta\delta(\sqrt{3/\beta}+\delta).
\]
Substitute into (2)–(3) to obtain
\[
                    I(\Xi;U\mid\bar Y,J_l)\le\mathfrak e(\delta).
                                                                    \tag{4}
\]
No uniform conditional face moment is used. The common complement is essential. In particular for a fixed i the chain rule first splitting off \(R_i\) gives
\[
 I(R_i;U\mid\bar Y,J_l)+I(\Xi;U\mid R_i,\bar Y,J_l)
                    = I(\Xi;U\mid\bar Y,J_l).
\]
The second term bounds the arrival-weighted sum of child informations against the same hidden field after pinning \(R_i\). The first bounds the target for that skin. We do not sum this identity unweighted over i.

### 3. Only the earlier splits remain in the sufficient test

Write \(W_i^\circ=I(R_i;Y\mid\bar Y)\) and \(W_i^l=I(R_i;J_l\mid\bar Y)\). With the actual positive weights of SEED30 (9) put
\[
 \mathcal R^a=\sum_{i=H}^{D-2}
                  \frac{(i+1)^3-i^3}{s^3} W_i^a,\qquad a=\circ,l .
\]
All fine-bit contributions to the difference are nonnegative by the chain rule. By (4),
\[
   0\le\mathcal R^\circ-\mathcal R^l
        \le\frac{(D-1)^3-H^3}{s^3}\,\mathfrak e(\delta).            \tag{5}
\]
In particular these are total charges, even if many fine bits individually have nonzero response. Let \(\mathcal J_l\) be the lower test from SEED31b (9) restricted to exactly the finite tree ending at \(J_l\). Its nodes have the identical arrival laws as in any continuation. One may also optimize the scalar fields as in (14) there. With the original \(\bar X\), sum the alternating bound, project from the last full skin and pay the omitted information in (1) of SEED31b using (4) instead. This gives
\[
 \boxed{\displaystyle
 I(\bar X;Y\mid\bar Y)\le
  \left(\frac{s}{D-1}\right)^3
      \{(H/s)^3 W_H^l+\mathcal R^l-\mathcal J_l\}
                   +\mathfrak e(\delta).}                         \tag{6}
\]
Equation (5) is a second explanation of the same allowance. In (6) we pay it once.

Let \(g=g(s)\to\infty\) with \(g\ge1\). At \(m\ge1\) use
\[
 l=\left\lceil\log_2\max(2,4g\sqrt{m\beta})\right\rceil .
\]
Then \(m\beta\delta_l^2\le1/g^2\) and (1) is \(O(g^{-2})\). Under the SEED18 §5 starting conditions \(W_H^l\le W_H^\circ\) pays the initial term. The remaining sufficient input is
\[
                    \boxed{(\mathcal R^l-\mathcal J_l)_+=o(1).}    \tag{7}
\]
For instance the relative version uses SEED31b (11) on the interior indices and these earlier nodes alone. One can also omit a whole node in the lower test if its contribution to the target is accounted for. The full \(W_i^\circ\) and the derivative energy of a different experiment are not replacements for the corresponding paired quantities in \(\mathcal J_l\).

### 4. The retained entropy

To gauge the number of bits that remain, use the ordinary Shannon entropy in nats. For \(m\ge1,\ \beta\ge1,\ 0<\delta_l\le1/\sqrt\beta\), there are absolute constants \(C_1,C_2\) such that
\[
 \begin{split}
 3m\log(1/(\sqrt\beta\,\delta_l))-C_1m-\log|\operatorname{range} C|
  &\le \mathsf H(J_l\mid\bar Y)\\
  &\le3m\log(1/(\sqrt\beta\,\delta_l))+C_2m .
 \end{split}                                                       \tag{8}
\]
For the lower bound first leave C out. At a single link given all other links the Wilson density against probability Haar is proportional to \(\exp(b\,w\cdot u)\) for some unit w and \(0\le b\le6\beta\). Integrate over a geodesic ball of radius \(1/\sqrt\beta\) about w. Its measure is at least \(c\beta^{-3/2}\) by the Haar factor \(\sin^2\theta\), and the weight there is at least \(e^{-3}\) times its maximum. Thus the density is at most \(C_0\beta^{3/2}\). A cell of chord diameter \(\delta_l\le1\) has Haar measure at most \(C_0\delta_l^3\) by the same radial density. The entropy of the one-link bin is at least minus the log of the maximum mass. Conditioning on all other links can only lower its entropy compared with conditioning on the previous bins and early list. Sum by the chain rule, then pay the label entropy once.

For the upper bound use that same chain rule, reading **completed link bins** in link order. This is a calculation of the entropy of a single vector. It does not change the bit histories used in (6). At a late link e the fresh square has three previously available neighbors in the link order. Choose a unit representative for each of their known bins, keeping exact early values. Let w be the link closing the resulting square to identity. By the product telescope,
\[
              |U_e-w|\le\sqrt{2c_f}+3\delta_l .
\]
The right side has second moment at most \(C_0/\beta\) in the actual law. The integer \(j=\lfloor\sqrt\beta\,|U_e-w|\rfloor\) thus has uniformly bounded entropy, by comparison with the probability mass proportional to \(e^{-j}\) on nonnegative integers.

Given earlier bins and j, the new bin lies in a list of size at most
\[
                  C_0\big(1+(j+1)/(\sqrt\beta\,\delta_l)\big)^3 .
\]
Indeed in a chord ball of radius r a maximal \(\delta_l\)-separated set on the sphere has at most \(C_0(1+r/\delta_l)^3\) points by packing disjoint half-radius balls. The enlarged ball has Haar measure at most \(C_0(r+\delta_l)^3\), also valid for large r. Each covering ball of radius \(\delta_l\) meets a bounded number of grid cubes of side \(\delta_l/2\) in four dimensions. Taking the mean log of the list size and adding the cost of j proves the upper bound. Neither estimate in (8) needs a conditional small-curvature assertion at each earlier bin.

For the choice in §3 at \(\beta\ge1\) the entropy is therefore
\[
          \tfrac32m\log m+3m\log g+O(m+\log|\operatorname{range} C|).
\]
This counts uncertainty in the outer data. It is not a lower bound on the signal that reaches a physical inner surface. The sufficient stopping depth can still leave many such data to process.

## Not done / not checked

**GAP:** The estimate (4) removes the fine part of the information test. It does not estimate the derivative costs of those nodes or prove (7) for the retained nodes. Keep the SEED18 starting conditions, including \(b\log(2b)=o(H)\), \(s\ge(10H^{10})^4,\ \beta\ge(10H^{10})^{80}\). In the issued family \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) the limit takes the cutoff first at fixed outer index, followed by the same outer returns. Only the middle term of SEED16 (15) is under study. Other terms and the continuum gap remain open.

## Resume here

For the derivative costs in a fine subtree, work first at a fixed coarse reading without C. Reveal C before its descendants as extra nodes solely for an upper estimate, and then drop its nonnegative charges. Compare the posterior likelihood ratios on the common complement to one on the product cell. The geometry in (3) suggests a moment estimate with scale \(m\beta\delta_l^2\).
