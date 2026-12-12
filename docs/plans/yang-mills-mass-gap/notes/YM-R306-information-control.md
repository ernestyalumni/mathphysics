# YM-R306 | A coded Markov ring with fast ordinary heat information and persistent bounded dependence

## Result

This is a counterexample to an abstract route from **ordinary** stationary heat mutual information to weak dependence of opposite equilibrium slices. It uses actual periodic Markov transmissions and a local continuous-path reversible heat on a weighted metric graph. The heat is local on the metric graph. Its branches label entire ring configurations. This geometry differs from Wilson's product of link metrics.

For every even \(m=2r\ge4\) there is a finite strictly positive symmetric positive definite stochastic transfer \(T\), with the ordinary periodic law
\[
 \mu(x_0,\ldots,x_{m-1})=\frac1{\operatorname{Tr}T^m}
       \prod_{i=0}^{m-1}T(x_i,x_{i+1}),\qquad x_m=x_0.
\]
Write \(X_i=x_i\), \(C_i=(X_i,X_{-i})\) for \(0\le i\le r\), with a single copy at \(0,r\). The full stationary space has an additional independent radial coordinate. For any \(t>0\) the reversible heat below has all the following properties.

1. For \(\pi=\operatorname{Law}(X_0,X_r)\) and \(Q=\operatorname{Law}(X_0)\otimes\operatorname{Law}(X_r)\),
\[
         \|\pi-Q\|_{\rm TV}\longrightarrow1,\qquad
         1-\sum\sqrt{\pi Q}\longrightarrow1.                          \tag{1}
\]
2. Let \(I_{\rm all}(s)\) be ordinary mutual information of the full stationary heat endpoints, \(I_{\rm obs}(s)\) that of the same single slice or the same \(C_i\) observed at both ends. Write \(d=\sqrt{ts}/m\). For every \(\eta>0\),
\[
       I_{\rm all}(s)\le C_\eta d^{-2-\eta},\qquad
       I_{\rm obs}(s)\le C d^{-2}.                                    \tag{2}
\]
The observation excludes the auxiliary radius. Both informations tend to zero as \(m\to\infty\), uniformly for \(s\ge c_*m^2/(t\log^2m)\) at any fixed \(c_*>0\). This includes the entire proposed interval up to \(m^2/t\). For every \(p>2\) the full bound can also be written as \(d^{-p}\) times a bounded function of \(md^2\) tending to zero at infinity. The observed bound has this property at \(p=2\).
3. Let \(A\) be any finite label drawn from \(X_0\), with positive priors \(\pi_a\), and \(h_{a,i}(C_i)=\Pr(A=a\mid C_i)/\pi_a\). For **every** \(0\le u<v\le r\) there is a simultaneous family of positive full-field likelihoods \(H_a\) satisfying
\[
 \begin{split}
   &\sum_a\pi_a H_a=1,\qquad
       \mathbb E[H_a\mid C_i]=h_{a,i}(C_i)\quad(v\le i\le r),\\
   &\mathcal E(\sqrt{H_a})\le \frac{t}{(v-u)^2}
       [\operatorname{Ent}h_{a,u}-\operatorname{Ent}h_{a,v}].
 \end{split}                                                         \tag{3}
\]
The energy uses the generator of the same full heat as (2). The constant one can be replaced by **any fixed positive constant** by slowing the heat by that factor, preserving (2) with changed constants. The predictions include the actual terminal label joint law, with no error in total variation. The same construction works for individual slices at every separation \(1\le j\le r\) with the source drawn from the first of them and the second as terminal.

Consequently even simultaneous square-root energy lifts for all finite labels from a single initial \(X_0\), at each Markov restart of that label and with the exact entropy-loss budget, do not generally convert a multiscale ordinary heat information profile into small terminal total variation. This conclusion concerns the listed inputs. It leaves open the use of further Wilson structure, in particular its product link metric, separate coordinates at different levels and the differentiated Gaussian-cut identities.

## Labels

**conjectured**. Paper argument for review. Inspired by the distinction in YM-R229 between the ordinary heat information and the mean log return. The example below preserves the actual label transmissions through a ring and has a bounded-loss obstruction. No simulation or numerical test.

## Evidence

### 1. The transfer and its sparse increments

All additions in this section are binary. Put \(G=\mathbb F_2^{m/2}\), \(c=2^{-32}\), \(p=c/m\), \(b=1-2p\). Choose a linear map \(L:\mathbb F_2^m\to G\) such that \(L^*\alpha\) has Hamming weight at least \(m/16\) for every nonzero \(\alpha\in G\). This implies surjectivity. For existence choose a uniform binary matrix. For each nonzero \(\alpha\), \(L^*\alpha\) is a uniform \(m\)-bit word. At most \(2^{m h_2(1/16)}\) words have weight at most \(m/16\), where \(h_2\) is binary entropy in bits. This follows by bounding each word's probability below by \(2^{-m h_2(1/16)}\) under independent bits of parameter \(1/16\). Since \(h_2(1/16)<1/2\), a union bound over the fewer than \(2^{m/2}\) nonzero choices bounds the failure probability by \(2^{m(h_2(1/16)-1/2)}<1\) for **every** positive even \(m\). When \(m/16\) is not integral the word count uses the floor, so no asymptotic slack is required. Other information quantities use natural logs.

Let \(\xi\) be a vector of \(m\) independent Bernoulli \(p\) bits. Use the transition
\(T(x,y)=\Pr(L\xi=y+x)\).
All entries are strictly positive by surjectivity. Its character eigenvalues are \(b^{|L^*\alpha|}>0\), so it is symmetric positive definite. Equivalently, take \(X_0\) uniform on \(G\), and \(m\) independent vectors \(\xi_i\) as above conditioned on the closure event
\[
                \mathcal C=\left\{L\sum_i\xi_i=0\right\}.
\]
Keep \(X_0\) independent of the conditioned vectors and use increments \(X_{i+1}+X_i=L\xi_i\). Telescoping the increments gives exactly the ring law in the Result. Every \(X_i\) is uniform and independent of the full increment list.

Before conditioning, each bit of the parity of any segment of at most \(m\) increments is one with probability at most \(c\), independently across bits. These are the raw bits before applying \(L\). As events,
\[
   \{\textstyle\sum_i\xi_i=0\}\subset
   \{L\textstyle\sum_i\xi_i=0\}=\mathcal C.
\]
The left event has probability at least \((1-c)^m\), by independence of the \(m\) raw parity bits. We only use this lower bound for the denominator, conditioning throughout on the right event. Thus the first \(r\) increments have parity of weight above \(m/16\) with conditional probability at most
\[
                 \frac{2^m c^{m/16}}{(1-c)^m}
                          =[1/(2(1-c))]^m .
\]
It follows that \(X_0+X_r\) lies with probability tending to one in the image of the Hamming ball of radius \(m/16\). For independent arguments this event has probability at most \(2^{m(h_2(1/16)-1/2)}\). This proves the total variation statement. Cauchy on the event and its complement bounds the affinity by the sum of the square roots of the two error probabilities, giving (1).

We also need the entropy of the full list \(\omega=(X_0,\ldots,X_{m-1})\). Conditioning on closure does not increase the probability that any particular raw bit is one. In fact for the sum \(W\) of all **other** projected raw bits the Fourier coefficients of its distribution are nonnegative products of \(1,b\), hence \(\Pr(W=z)\le\Pr(W=0)\) by Fourier inversion. Closure requires \(W=0\) when the bit is zero and \(W=Le_j\) when it is one. Bayes gives the claim. By subadditivity,
\[
             H(\omega)\le(m/2)\log 2+m^2 h(p)
                         \le C m\log(em),                            \tag{4}
\]
where \(h(p)\) is binary entropy in nats.

### 2. Entropy lost on the actual two-arm Markov path

Under the ring law the pairs \(C_i\) form a Markov path by cutting the two arcs. Write \(D_i=X_i+X_{-i}\), with \(D_0=D_r=0\). Equivalently \(C_i=(X_i,D_i)\). Since \(D_i\) is determined by increments, a label from \(X_0\) is independent of \(D_i\). For each fixed positive-prior label, write \(h_i(x,d)\) for its likelihood at \(C_i\). It has mean one in the uniform variable \(x\) at **each** possible \(d\).

For \(j=v-u\), fix \(D_u=d_0,D_v=d_1\) of positive joint probability. The parity vectors of the two intervening segments of \(j\) increments are denoted \(P,Q'\). Before the conditioning they are independent with independent bit biases \(b^j\), with bias meaning expectation of \((-1)^{\rm bit}\). Their conditional law here is exactly that law subject to \(L(P+Q')=d_0+d_1\). Indeed the inner arc, the two intervening segments and the remaining outer arc use disjoint increment lists. The three conditions are the prescribed inner parity syndrome, the prescribed outer syndrome and the displayed intervening syndrome. Together these impose the closure and the two prescribed \(D\)'s, also when one or both outside lists are empty. The variable \(X_u\) remains uniform and independent of all increments.

Given the entire unprojected sum \(P+Q'\), the bits of \(P\) are independent. A bit has bias
\[
       \beta_j=\frac{2b^j}{1+b^{2j}}\quad\text{for an even sum bit},
       \qquad 0\quad\text{for an odd one}.
\]
This is the elementary two-bit conditional distribution. It can be sampled by adding to a common independent vector of bias \(\beta_j\) a fresh uniform bit at each odd position, leaving the other positions untouched. Thus the transition from \(X_u\) to \(X_v=X_u+LP\) at fixed \(d_0,d_1\) acts by
\[
                       S_j^{\,j}\,M_{d_0,d_1},
\]
where \(S_j\) adds a projected independent-bit vector of bias \(\beta_j^{1/j}\). The second factor adds independent extra noise obtained by mixing over the conditioned sum. These are commuting symmetric doubly stochastic convolutions. This factorization concerns the genuine conditional ring transition over this segment.

Since \(j\le m/2\),
\[
 1-b^j\ge(2cj/m)b^{j-1}\ge cj/m,\qquad
 1-\beta_j=\frac{(1-b^j)^2}{1+b^{2j}}\ge\frac{c^2j^2}{2m^2}.
\]
By the minimum character weight the norm \(\lambda_j\) of \(S_j\) on centered functions is at most
\(\beta_j^{m/(16j)}\le e^{-c^2j/(32m)}\).
In particular
\[
                 1-\lambda_j^2\ge\gamma\, j/m,\qquad
                          \gamma=c^2/32 .                            \tag{5}
\]

For a nonnegative likelihood \(f\) of mean one under the uniform law write
\(\mathcal V(f)=\operatorname{Var}\sqrt f=1-(\mathbb E\sqrt f)^2\).
For one stationary step \(U,W\) of \(S_j\) and \(g=S_jf\),
\[
 \begin{split}
  \operatorname{Ent} f-\operatorname{Ent}g
      &\ge\mathbb E(\sqrt{f(U)}-\sqrt{g(W)})^2\\
      &\ge\mathbb E\operatorname{Var}(\sqrt{f(U)}\mid W)
       \ge(1-\lambda_j^2)\mathcal V(f).
 \end{split}
\]
For the first inequality use \(a\log(a/b')-a+b'\ge(\sqrt a-\sqrt{b'})^2\), with conditional expectation \(g(W)\) of \(f(U)\). The last is the centered \(L^2\) contraction. Both entropy and \(\mathcal V\) are nonincreasing under a doubly stochastic channel by Jensen. Telescoping the \(j\) steps and adding the last noise gives, with \(g_{d_0,d_1}=M_{d_0,d_1}S_j^j h_u(\cdot,d_0)\),
\[
 \operatorname{Ent} h_u(\cdot,d_0)-\operatorname{Ent}g_{d_0,d_1}
                 \ge \frac{\gamma j^2}{m}\mathcal V(g_{d_0,d_1}).
\]

The Markov property and the conditional uniformity above show that \(h_v(\cdot,d_1)\) is the conditional average of the \(g_{d_0,d_1}\) over \(d_0\) given \(d_1\). The function \(\mathcal V\) is convex in the likelihood by concavity of the geometric mean in the double integral for \((\mathbb E\sqrt f)^2\). Convexity of both entropy and \(\mathcal V\) gives
\[
 \operatorname{Ent} h_u-\operatorname{Ent} h_v
       \ge\frac{\gamma j^2}{m}\mathbb E_{D_v}
                             \mathcal V(h_v(\cdot,D_v)).
\]
For \(z_{d_1}=\mathbb E_x\sqrt{h_v(x,d_1)}\in[0,1]\), we have
\(1-(\mathbb E z)^2\le2\mathbb E(1-z^2)\). Consequently
\[
          \boxed{\displaystyle
          \operatorname{Ent} h_u-\operatorname{Ent} h_v\ge
                  \frac{\gamma j^2}{2m}\operatorname{Var}_\mu\sqrt{h_v}.}
                                                                         \tag{6}
\]
This uses only a sender from \(X_0\). No claim is made for arbitrary senders of both coordinates at an interior level.

For a single terminal field \(X_j\) and a sender from \(X_0\), use the two full complementary segment parities of lengths \(j,m-j\) conditioned on their projected sum zero. The even-sum bit bias in the first is
\((b^j+b^{m-j})/(1+b^m)\), and the odd-sum bias is
\((b^j-b^{m-j})/(1-b^m)\), between zero and the even bias. The even bias is at most \(\beta_j\), since \((b^j+y)/(1+b^jy)\) increases with \(y\) and \(b^{m-j}\le b^j\). Thus the same \(S_j^j\) factors out by adding independent extra bit noise conditioned on the full sum, with bias equal to the ratio to \(\beta_j\). The preceding proof gives (6) for these two individual fields as well, with no need for the factor two.

### 3. The finite refresh control

Choose \(0<\lambda\le\gamma/(8\pi^2)\). On the finite ring configurations let the auxiliary heat refresh the full configuration from \(\mu\) at rate \(\lambda t/m\). Thus at heat time \(s\), writing \(a=\lambda t s/m\), it retains its input with probability \(e^{-a}\) and otherwise draws independently. Its generator has energy
\[
                 \mathcal E(f)=(\lambda t/m)\operatorname{Var}_\mu f .
\]
Take \(H_a=h_{a,v}(C_v)\) in (3), using the label subscript separately from elapsed heat time. These likelihoods have pointwise prior mean one and project to \(h_{a,i}\) at every later \(C_i\) by the actual Markov path. Equation (6) gives the energy estimate directly. By exposing the independent retention decision at the receiver,
\[
       I_{\rm all}(s)\le e^{-a} H(\omega),\qquad
       I_{\rm obs}(s)\le e^{-a} m\log 2 .
\]
With (4) these imply (2) by the scale calculation in Section 5. This first version uses jumps and refreshes all sites together.

### 4. Continuous local heat with the same visible ring

Here is a version with continuous paths and a local Dirichlet form. Use the metric star with one edge \([0,1]\) for each \(\omega\), identifying all edges only at radius zero. The stationary measure is \(\mu(\omega)\nu(dz)\), with \(z\) the radius and
\[
 w(z)=\begin{cases}\varepsilon&0\le z\le\varepsilon,\\
                    1&\varepsilon<z\le1,\end{cases}\qquad
   \nu(dz)=w(z)\,dz/Z,\qquad Z=1-\varepsilon+\varepsilon^2 .
\]
The parameter \(0<\varepsilon\le1/2\) is fixed below for each \(m\). The hub has zero mass. Read off the full configuration from the branch except at the hub, where one can give the observations arbitrary values. The visible ring law is unchanged.

On edgewise \(H^1\) functions with common value at zero, take the closed form
\[
        \mathcal E(F)=\frac{\lambda t}{m}\sum_\omega\mu(\omega)
                              \int |F_\omega'(z)|^2\,d\nu(z).
\]
At fixed size the weights are strictly positive, the trace constraint is closed, and continuous piecewise linear functions are dense both uniformly in continuous functions and in the form domain for its form norm. Truncations decrease energy and the form is strongly local. This is ordinary one-dimensional diffusion on a finite metric graph, with matching weighted flux at the interface and at the hub, and reflecting outer ends. Equivalently run the reflecting radial diffusion of weight \(w\), preserving the starting branch until the first hub visit and assigning a fresh independent branch of law \(\mu\) to each subsequent radial excursion from zero. The path is continuous in the graph metric even when excursions accumulate at the hub. The semigroup description below verifies this realization.

#### 4.1. An exact simultaneous lift

The discrete likelihoods at \(v\ge1\) have a common lower bound over every physical label and every prior at this \(m\). Indeed all joint probabilities of \(X_0\) and any possible \(C_v\) are positive, and
\[
    \frac{\Pr(A=a\mid C_v)}{\pi_a}\ge
        \min_x \frac{\Pr(X_0=x\mid C_v)}{\Pr(X_0=x)} .
\]
The same holds for a single terminal slice at positive separation. Take the minimum \(\beta_*>0\) over all these finite possibilities, including translates. Choose \(\varepsilon^2\le\beta_*/4\). Define
\[
 B(z)=\begin{cases}
        \sin^2(\pi z/(2\varepsilon))&z\le\varepsilon,\\
        1&z>\varepsilon,
       \end{cases}
 \qquad \bar B=\int B\,d\nu=1-\Delta,\qquad
       \Delta=\varepsilon^2/(2Z)\le\varepsilon^2.
\]
For each terminal likelihood \(h=h_{a,v}\) set
\[
          H(\omega,z)=1+\frac{B(z)}{\bar B}(h(\omega)-1).
\]
All labels share this choice. Every \(H\) is one at the hub, has conditional mean \(h\) given the branch, and the prior mean is one at every point. Write \(g=1-B+Bh\). Since \(g\ge\beta_*\) with \(\beta_*\le1\), one has \(H=(g-\Delta)/\bar B>0\) and \(g-\Delta\ge g/2\). All required predictions follow from the branch mean as before.

On \(0<z<\varepsilon\), \(|B'|^2=\pi^2 B(1-B)/\varepsilon^2\). The inequality
\((\sqrt h+1)^2 B(1-B)\le g\)
follows by subtracting the left side to get \((B\sqrt h-(1-B))^2\). Thus
\[
 |\partial_z\sqrt H|^2=\frac{|B'|^2(h-1)^2}{4\bar B(g-\Delta)}
           \le\frac{\pi^2}{\varepsilon^2}(\sqrt h-1)^2.
\]
The derivative is zero outside this interval of mass \(\varepsilon^2/Z\le2\varepsilon^2\). Since \(\mathbb E_\mu(\sqrt h-1)^2\le2\operatorname{Var}_\mu\sqrt h\),
\[
    \mathcal E(\sqrt H)\le
       \frac{4\pi^2\lambda t}{m}\operatorname{Var}_\mu\sqrt h
       \le\frac{8\pi^2\lambda}{\gamma}\frac{t}{j^2}
                       [\operatorname{Ent}h_u-\operatorname{Ent}h_v].
\]
This proves (3) with the same heat and the same gate for every such source-slice sender. For the two-arm construction the lifted family is invariant under the permutation of branches induced by time reversal about the sender, since the physical likelihoods on the ordered pairs are symmetric in the two arms.

#### 4.2. A stationary heat calculation

Let \(L_N,L_D\) denote the nonnegative radial generators of \(\int|f'|^2d\nu\) with respectively a free value at zero and value zero there. The far end is free in both. Write \(K_N,K_D\) for their heat kernels relative to \(\nu\) at elapsed parameter \(a=\lambda t s/m>0\). The branch average of a field function belongs to the \(N\) sector. Its remainder, of zero branch mean at each radius, vanishes at the hub and belongs to the \(D\) sector. This is an orthogonal decomposition for both the norm and the form. Hence the transition kernel relative to \(\mu\otimes\nu\) is
\[
   K_N(z,z')+
              \big({\bf1}_{\{\omega=\omega'\}}/\mu(\omega')-1\big)K_D(z,z').
                                                                         \tag{7}
\]
The \(D\) kernel describes radial paths killed upon reaching zero, hence \(0\le K_D\le K_N\). For a direct radial construction take the scale coordinate \(\sigma(z)=\int_0^z du/w(u)\). In this coordinate the form is \(Z^{-1}\int|\partial_\sigma f|^2d\sigma\) with speed density \(w^2/Z\). A reflecting Brownian motion with generator \(\partial_\sigma^2\) run with the inverse of the clock \(\int_0^u w(z(\sigma_v))^2\,dv\) has this speed and continuous paths, with absorption in place of reflection at zero for the killed kernel. At each fixed \(m\) the clock density is bounded above and away from zero. The radial paths avoiding zero retain the branch and all others have a fresh conditional branch, as (7) specifies.

Uniformly in \(\varepsilon\),
\[
        |f(z)-f(0)|^2\le
         \left(\int_0^1 \frac{Z}{w}\right)\int|f'|^2\,d\nu
                       \le 2\int|f'|^2\,d\nu .
\]
Thus the first \(D\) energy and the first nonconstant \(N\) energy are at least \(1/2\). The stationary retention probability
\[
          R(a)=\langle 1,e^{-aL_D}1\rangle_{L^2(\nu)}
                    \le e^{-a/2}
\]
is the average of the conditional retention \(K_D/K_N\) against the stationary radial pair. Given the two radii the branch pair has marginals \(\mu,\mu\), and equals its first draw with that retention or is refreshed independently. Expose the decision to bound the conditional information. The chain rule gives
\[
 I_{\rm all}(s)\le I_{\rm rad}(a)+R(a) H(\omega),\qquad
 I_{\rm obs}(s)\le R(a)m\log 2.                                       \tag{8}
\]
The second inequality follows also by integrating (7) in the two radii.

For the radial term, Jensen and symmetry give
\[
 I_{\rm rad}(a)=\int K_N\log K_N\,d\nu\,d\nu
                       \le\log\operatorname{Tr}e^{-2aL_N}.
\]
To bound the trace remove the continuity constraint at \(\varepsilon\), obtaining two free intervals of lengths \(\varepsilon,1-\varepsilon\). The weight on each is constant, hence the eigenvalues there are \(n^2\pi^2/\text{length}^2\), \(n=0,1,\ldots\). The variational principle bounds the original trace at any \(a>0\) above by their sum, at most \(2+C/\sqrt a\) by integration. For \(a\ge1\) use the nonconstant gap to get
\(\operatorname{Tr}e^{-2aL_N}-1\le e^{-a/2}\operatorname{Tr}e^{-aL_N}\).
Combining the two ranges,
\[
 I_{\rm rad}(a)\le C e^{-a/2}(1+\log_+(1/a)).
\]
All constants here are independent of the narrow gate and of the number of branches.

### 5. Time scales and the exceptional diagonal

For either heat version put \(y=md^2=ts/m,\ a=\lambda y\). Equations (4) and (8) give
\[
 \begin{aligned}
 I_{\rm all}(s)&\le C e^{-\lambda y/2}
        \big(1+\log_+(1/(\lambda y))+m\log(em)\big),\\
 I_{\rm obs}(s)&\le m\log 2\, e^{-\lambda y/2}.
 \end{aligned}
\]
Since \(m\log(em)\le C_p m^{p/2}\) for \(p>2\), the first bound is at most \(d^{-p}\) times
\[
          C_p y^{p/2} e^{-\lambda y/2}
                       (1+\log_+(1/(\lambda y))).
\]
The second is at most \(d^{-2}\) times \(y\log 2\,e^{-\lambda y/2}\). These profiles are bounded and vanish at infinity, proving (2). For all \(s\ge c_*m^2/(t\log^2m)\), \(y\ge c_*m/\log^2m\) and the original upper bounds tend to zero uniformly. If a two-limit convention \(m=LM\) with \(M\) a growing integer is preferred, replace each profile by its supremum over \(y\ge ts/M^2\) for \(M\ge L\). This is permitted since \(ts/m\ge ts/M^2\) there. The resulting profile is bounded and vanishes as \(ts/M^2\to\infty\).

The logarithmic diagonal of the heat compressed to an individual visible slice is large in the same examples. For the graph take \(f(z)=z\) in the \(D\) form domain, so \(0\le f\le1\), \(\int|f'|^2d\nu=1\) and \(\|f\|^2\ge1/8\) from \([1/2,1]\). Positivity and spectral Jensen yield
\[
       R(a)\ge\langle f,e^{-aL_D}f\rangle
                 \ge \|f\|^2 e^{-a/\|f\|^2}\ge e^{-8a}/8 .
\]
The finite refresh retention \(e^{-a}\) satisfies this lower bound too. A single slice is uniform on \(2^{m/2}\) states. Its two heat observations are a retained copy or an independent refresh, hence the mean log relative diagonal at \(s=m^2/t\) is
\[
     \log\big(1+(2^{m/2}-1)R(\lambda m)\big)
             \ge (m/2)\log 2-8\lambda m-\log 8.
\]
This grows linearly with \(m\) for the stated \(\lambda\). Thus the small ordinary information in (2) coexists with a large return at exactly the scale in question.

### 6. Implication for restart arguments

Write \(I_i=I(A:C_i)\). For a nonempty list \(\mathcal J\) of levels let \(\Gamma_{\mathcal J}(\theta)\) be the supremum of the mean over \(i\in\mathcal J\) of the prior-averaged projected entropies minus \(\theta\) times the prior-averaged square-root energy. The ensemble ranges over probability likelihoods in the square-root form domain with pointwise prior mean one. For \(u<w\le v\le r\), take any nonempty list \(\mathcal J\subseteq[w,v]\). Applying (3) at \(w\) yields one ensemble for the entire list. Its mean projected entropy there is at least \(I_v\) by data processing. Its energy is at most \(t(I_u-I_v)/(w-u)^2\). Consequently for any \(0<q<1\),
\[
             I_v\le q I_u+(1-q)\Gamma_{\mathcal J}
                   \left(\frac{q(w-u)^2}{(1-q)t}\right).
\]
This implies, for example, a genuine interior-observation restart with \(w\) a midpoint. It is compatible with the small ordinary information (2) and the large bounded dependence (1). The example also has a polynomial starting budget \(I_0\le(m/2)\log 2\). An argument using these transmission and energy properties alone therefore cannot replace the entropy or return input with the ordinary heat profile, even if the desired final error is bounded.

## Not done / not checked

GAP: This is a control for a broader class. Neither auxiliary heat is the product round-link Wilson generator. The finite heat has jumps. The continuous heat changes the visible configuration via a common hub, the branch observations can be discontinuous there, and its geometry depends on the entire ring. There is no assertion of a uniformly elliptic diffusion on a fixed smooth product, an independent spatial-coordinate gradient estimate, a Wilson Gaussian split or the precise local score identities for each cut. The two-arm argument covers labels drawn from one initial slice at all later restarts, with time translates allowed. It makes no claim for arbitrary labels of a later pair or for a pinned conditional heat. The example does not rule out a result using additional Wilson input, and establishes no conclusion about a physical mass gap.

## Resume here

A positive Wilson argument based on ordinary stationary mutual information would need to exploit something beyond the simultaneous prediction and energy bounds in (3). Possible points of distinction include the disjoint support of link gradients at separated cuts, and continuity of the original slice observations in the same product metric that drives the heat.
