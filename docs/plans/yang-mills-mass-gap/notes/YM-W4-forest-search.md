# YM-W4. A forest gauge for the block variables: no twelve-partner forest exists; the best counts found

Claude Fable 5.2 (tracker name `claude-fable52-w4`), December 18, 2026. Assigned by the acting PI. Continues [YM-W3](YM-W3-beyond-dobrushin.md) (commit `aed37caa`, an earlier commit of this branch), E4. Source: Hexagon 2610.00341v7 (`main.tex:line`, printed numbers). Conditions, claims, searches, decision rules and predictions were committed before the programs that test them existed: [registration.md](../ledger/evidence/YM-W4/registration.md), commit `6f314f79`, with addenda at `0df42e9a` and `fb26e601`. The program is mine; no subagent.

## Result

**No.** A set of fixed links that contains exactly one link of every coarse path cannot have the count of the line field, at any period.

1. **Non-existence (on paper, any period).** Let $F$ be a periodic set of links without cycles in $\mathbb Z^4$ that contains exactly one link of every coarse path. Then some free link has at least thirteen free partners (Theorem 3'); in particular $F$ does not have one link in every plaquette (Theorem 3). The obstruction is at the coarse sites: the eight path links at a coarse site pairwise share plaquettes unless they are collinear, so the fixed ones among them waste at least four pairs of partners per coarse site, and a set without cycles has no link to spare.
2. **A ceiling below $\frac13$ for the whole class.** In every such gauge the mean number of free partners of a free link is at least $\frac{620}{49}\approx12.65$, so the weighted Dobrushin condition of the source's Theorem 2, with its coefficients, fails for $\beta\ge\frac{49}{155}\approx0.3161$ (Proposition 5). No choice of forest reaches $\frac13$ for the block variables by a single-link argument.
3. **What exists (period two, exact).** With $K(F)$ the largest number of free partners of a free link: $K=15$ is attained and $K\le14$ is excluded by a complete search, both for finite trees and in the wider class in which a tree without a coarse site may be infinite. The decay lemma of the source then holds for the block variables with $\xi=15\beta/4$, that is for $\beta<\frac4{15}\approx0.267$ instead of $\frac29\approx0.222$; in the weighted form, with the spectral radius $13.52$ of the forest found, for $\beta<0.296$.
4. **Period four is open between thirteen and fifteen.** The arrangement that wastes least at a coarse site (two straight fixed segments crossing there) alternates along the coarse lines and has period four, not two. A local search at period four found nothing below fifteen; that proves nothing.
5. **The measure conditioned on all block variables.** There the marked links are frozen and a smaller count $K'$ applies. $K'\ge12$ at every period on paper. At period two $K'=15$ for finite trees and $K'=14$ in the wider class, both exact. At period four the local search found nothing below fifteen for $K'$ either.
6. **Plaquette blocks.** The source's Theorem 3 ($0.348$) is built on the triples of free links of the line field, so it needs one fixed link in every plaquette and is excluded in the same way. A block argument on a compatible forest is a different computation and was not done.

For the question of the packet: the range of (L) and of screening across a collar moves from $\beta<\frac29$ to $\beta<\frac4{15}$ (or $0.296$ weighted) with the forest found, subject to the steps of E6 that are not written; $\frac13$ is out of reach of this route.

## Labels

- **source-claims**: Theorems 1 to 3, Lemma 9, Lemmas 116 and 117 and Theorem 118 of the source, read in their statements and, for Lemma 117 and Theorem 118, their proofs.
- **conjectured**: Lemmas 1 and 2, Theorems 3 and 3', Proposition 5, the bound $K'\ge12$, and Lemma 4 with its consequences (mine, on paper, no second reader).
- **reproduced**: the exhaustive results at period two (complete searches by one program of mine, with the checks of E8; the exclusion of $K\le14$ for finite trees by two search procedures of that program that share only the lattice tables; the other exclusions by one). The sets found are verified by direct construction on a torus of side four.
- **inconclusive**: period four (local search only).

## Evidence

### E1. Conditions

Links of $\mathbb Z^4$ are $(x,\mu)$; partners share a plaquette, and a link has eighteen. The coarse path of the coarse site $2y$ in direction $\nu$ has the first link $(2y,\nu)$ and the second link $(2y+e_\nu,\nu)$. $F$ is the set of links fixed to the identity; the free link of a path is its *marked* link.

- (C1) exactly one link of every coarse path is in $F$;
- (C2) every plaquette contains a link of $F$;
- (C3) $F$ has no cycle in $\mathbb Z^4$;
- (C4) $F$ is periodic, its components are finite trees, and each contains at most one coarse site;
- (C4') $F$ is periodic without cycles, and each tree contains at most one coarse site (a tree without a coarse site may be infinite);
- $K(F)$: the largest number of free partners of a free link;
- $K'(F)$: the largest number of partners that are neither fixed nor marked, over the links that are neither.

Why one coarse site per tree: the block variable must be the value of the marked link after the gauge transformation, so the transformation is the identity at the coarse sites, and it is determined along a tree from one such point. Why finite trees in (C4): on a torus an infinite periodic tree closes up and its holonomy cannot be removed. The source uses its line field in boxes (`main.tex:2397`), where (C4') is the condition.

### E2. No forest with (C1) has one link in every plaquette

**Lemma 1.** Under (C1) there are, per coarse site on average, at least four pairs of partners inside $F$. In particular some plaquette contains two links of $F$.

*Proof.* At a coarse site $z$ let $A_z$ be the directions $\nu$ with $(z,\nu)\in F$ and $B_z$ the directions $\mu$ with $(z-e_\mu,\mu)\in F$. Two of these links with different directions share a plaquette: $(z,\nu),(z,\mu)$ the one at $z$; $(z-e_\nu,\nu),(z-e_\mu,\mu)$ the one at $z-e_\mu-e_\nu$; $(z,\nu),(z-e_\mu,\mu)$ the one at $z-e_\mu$. Two with the same direction are collinear. So they form $\binom{n_z}{2}-\lvert A_z\cap B_z\rvert\ge g(n_z)$ pairs of partners, with $n_z=\lvert A_z\rvert+\lvert B_z\rvert$ and $g(n)=\binom n2-\lfloor n/2\rfloor$. Every path gives its fixed link to exactly one coarse site, so $n_z$ has mean four. The function $g$ is convex on $\{0,\dots,8\}$ (its increments are $0,0,2,2,4,4,6,6$), so the mean of $g(n_z)$ is at least $g(4)=4$. A path link touches one coarse site, so pairs at different coarse sites are different. $\square$

Equality needs $A_z=B_z$ of size two at every coarse site: two straight fixed segments cross there. Along a coarse line the paths then alternate between first and second link fixed, so the pattern has period four. At period two the marking is the same at every coarse site, $A_z\cap B_z=\emptyset$, and there are six pairs.

**Lemma 2.** A periodic set $F$ with (C3) has at most one link per site. With (C2) in addition it has exactly one link in every plaquette.

*Proof.* In a box the links of $F$ with both ends inside form a forest, so there are fewer of them than sites; a periodic set has then at most one link per site. Six plaquettes per site and six plaquettes per link give at most one link of $F$ per plaquette on average, and (C2) makes it exactly one. $\square$

**Theorem 3.** No periodic set of links satisfies (C1), (C2) and (C3), at any period. $\square$

### E3. Thirteen at least, and the ceiling

Write $f$ for the number of links of $F$ per site and $p$ for the number of pairs of partners inside $F$ per site. Each link of $F$ has eighteen partners, so the number of ordered pairs (free link, fixed partner) is $18f-2p$ per site, and there are $4-f$ free links per site.

**Theorem 3'.** No periodic set without cycles that satisfies (C1) has $K(F)\le12$, at any period.

*Proof.* $K\le12$ means at least six fixed partners for every free link: $6(4-f)\le18f-2p$, that is $f\ge1+p/12$. By Lemma 1, $p\ge\frac14$; by Lemma 2, $f\le1$. $\square$

For $K\le13$ the same count reads $f\ge(20+2p)/23$, which (C1) does not contradict: thirteen is not excluded on paper at a general period. At period two two fixed links at a site are never collinear, a spanning tree of the sixteen site classes has at least fourteen pairs of adjacent links, and $5\cdot49>270-28$: $K\ge14$ there on paper; the search gives fifteen.

**Proposition 5 (ceiling for the class).** Under (C1) and (C4'), the mean number of free partners of a free link is at least $\frac{620}{49}\approx12.65$. Hence the spectral radius of the free-partner graph is at least that, and the weighted Dobrushin condition with the coefficient $\beta/4$ for every pair of free partners (the setting of the source's Theorem 2, `main.tex:1755–1762`) fails for $\beta\ge\frac{49}{155}\approx0.3161$.

*Proof.* The mean is $\bigl(18(4-f)-(18f-2p)\bigr)/(4-f)=(72-36f+2p)/(4-f)$, decreasing in $f$ and increasing in $p$. A tree that contains a coarse site is finite (a periodic infinite tree contains every one of its sites infinitely often), so there is at least one finite tree per coarse site and $f\le\frac{15}{16}$; and $p\ge\frac14$. This gives $38.75/3.0625=\frac{620}{49}$. The spectral radius of a symmetric non-negative matrix is at least its mean row sum. $\square$

The same computation for the links that are neither fixed nor marked (inert links at most $\frac{19}{16}$ per site, and $24$ pairs of partners among the eight path links at a coarse site, $\frac32$ per site) gives $K'\ge12$ and a mean of at least $\frac{172}{15}\approx11.47$.

### E4. The searches at period two (exact) and period four (local)

Program [`ym_w4_forest_search.rs`](../../../../Rust/exact-transfer/examples/ym_w4_forest_search.rs); outputs in `ledger/evidence/YM-W4/`. The period-two cell has 64 link classes, 16 site classes and one coarse site class; a marking chooses which link of each of the four paths is fixed.

**Exact covers** (`forest-search-output.txt`, `covers-output.txt`). The cell has exactly eight sets with one link in every plaquette, the number the source gives for its direction fields (`main.tex:2297–2299`). All eight have one outgoing link at every site, so they are the source's direction fields, whose links form straight lines (its Lemma 9). None contains exactly one link of a coarse path (each contains both links or neither), as YM-W3 E4 said of the source's table.

**The least counts** (`addendum-output.txt`, `wider-output.txt`). Complete searches over the sixteen markings, with the number of nodes visited:

| class | count | excluded | attained |
|---|---|---|---|
| finite trees (C4) | $K$ | $\le13$ (102 637), $\le14$ (1 660 017) | $15$ |
| finite trees (C4) | $K'$ | $\le11$ (17 168), $\le12$ (63 152), $\le13$ (275 680), $\le14$ (4 901 360) | $15$ |
| wider class (C4') | $K$ | $\le12$ (8 991), $\le13$ (126 270), $\le14$ (2 564 016) | $15$ |
| wider class (C4') | $K'$ | $\le11$ (34 400), $\le12$ (130 176), $\le13$ (735 264) | $14$ |

With no link fixed off the paths (the gauge of Lemma 116 alone) $K=K'=18$.

**A forest with $K=15$ under (C4)**, as classes $(x;\mu)$ of the period-two cell: $(0000;0)$, $(0000;1)$, $(0000;2)$, $(0000;3)$, $(1100;0)$, $(1100;2)$, $(1010;2)$, $(1010;3)$, $(0110;1)$, $(1001;3)$, $(0101;1)$, $(0011;1)$, $(1011;1)$, $(0111;0)$, $(1111;2)$. It is a spanning tree of the sixteen site classes. On the torus of side four it is a forest with one fixed link on every coarse path and one coarse site per tree; its 784 free links have between ten and fifteen free partners (10: 16, 11: 96, 12: 80, 13: 208, 14: 176, 15: 208). Spectral radius of the free-partner graph $13.5189$; its $K'$ is also fifteen. The other sets found are listed in the outputs.

**Period four** (`forest-search-output.txt`, `addendum-output.txt`). Local search with restarts under (C4): no forest with $K\le14$ in 300 s and none with $K\le13$ in 600 s. For the conditioned count: none with $K'\le14$, $\le13$ or $\le12$ in 600 s each. The cell has 1024 link classes; this is not a proof of anything.

### E5. The count for the fully conditioned measure

In the proof of the source's Lemma 117 (i) the matrix $\mathbf C$ has rows and columns in the set $V$ of links that are integrated, and the bound used is "Each column of $\mathbf C$ and the vector $\mathbf c$ have sums at most $18\mathfrak c=\xi$, since a link has eighteen partners" (`main.tex:9216–9218`). When all block variables are conditioned on, as in the fiber inequality (Theorem 118, where $V=E'_0\cap V'_{x'}$ and the path links are frozen, `main.tex:9264–9272`), the marked links are not in $V$. The column sums are then at most $K'(F)\,\mathfrak c$ and $\mathbf c$ still has sum at most $18\mathfrak c$.

Where the block variables of a region are integrated, as in YM-W2 (there $V_0$ contains the marked links of the region $S$), the marked links are in $V$ and $K(F)$ is the count. So $K'$ serves the fiber inequality (F), and $K$ serves (L) and the screening across a collar.

### E6. The decay lemma in a forest gauge, and what is not written

**Lemma 4 (reading of the source's proof).** Let $F$ satisfy (C1) and (C4), and consider the specification $\gamma^0$ of the Wilson measure with the links of $F$ set to the identity. Then Lemma 117 of the source holds for it

- with $\xi=K(F)\,\beta/4$ in place of $18\,\beta/4$, for every finite $V$ of free links;
- with $\xi'=K'(F)\,\beta/4$ and the bound of (i) multiplied by $18/K'(F)$, when $V$ contains no path link;
- in the weighted form, with any $\xi>\rho\,\beta/4$, $\rho$ the spectral radius of the graph of partners inside the class of links concerned, and the bounds multiplied by the ratio of the largest to the smallest entry of a positive periodic vector $w$ with $\frac\beta4Aw\le\xi w$.

*Proof.* The coefficient $C^0_{ee'}\le\mathfrak c=\beta/4$ is a supremum over the other links, so it holds with some of them equal to the identity, and a fixed link is a constant, not a row or a column. In the proof of (i) the column sums of $\mathbf C$ over $V$ are then at most $K\mathfrak c$, or $K'\mathfrak c$; the rest of (i) and all of (ii) use only that number. For the weighted form sum against $w$ in place of the constant vector. $\square$

Ranges, with $\beta=\beta_W$ of the source:

| count | value | range |
|---|---|---|
| eighteen (Lemma 116 alone; YM-W2) | $18$ | $\beta<\frac29=0.2222$ |
| $K$, forest of E4 | $15$ | $\beta<\frac4{15}=0.2667$ |
| the same, weighted | $13.52$ | $\beta<0.2959$ |
| ceiling of the class (Proposition 5) | $12.65$ | $\beta<0.3161$ |
| line field, not available here | $12$ | $\beta<\frac13$ |

For the conditioned count at period two under (C4): $K'=15$, spectral radius $12.71$ for the set found, $\beta<0.315$ weighted.

**What remains between Lemma 4 and a statement about the block variables.**

1. *Lemma 116 for the forest.* The source's lemma uses a gauge transformation that is non-trivial only at the inner points of the paths. For $F$ it is non-trivial at every site that is not the root of its tree: the product of the links of $F$ from the root. The proof of Lemma 116 (`main.tex:9146` onward) should go through with "path" replaced by "tree", for functions invariant under the gauge transformations away from the coarse sites; I have not written it.
2. *Locality of the dictionary.* Theorems 118 to 120 and the propositions of YM-W2 pass between $\sigma$-algebras of original links in cubes and of gauge-fixed links. With trees the gauge-fixed links of a cube depend on original links of the trees that meet it. The cubes have to be unions of trees, or the trees cut at the faces, which raises the count there. Not examined.
3. *The weighted form in YM-W2.* Proposition 1, Theorem 2 and Proposition 3 of YM-W2 used $\xi<1$ through Lemma 117 (ii); with weights their constants change by the factor of Lemma 4. Not rewritten.
4. *The torus.* Under (C4) there is nothing to add. In the wider class the closed lines need one free link each.
5. YM-W2 itself is still **conjectured**; this note inherits that.

### E7. Plaquette blocks

The source's Theorem 3 takes as a block the three free links of a plaquette: "The free links of the line field split into such triples with period two [...] and each link keeps ten outside partners" (`main.tex:1765–1768`). That partition exists because every plaquette has exactly one fixed link, which Theorem 3 above excludes with (C1). In the first forest found the 96 plaquette classes contain no fixed link (31), one (43), two (19) or three (3), and a free link has up to fifteen free partners. Blocks could still be formed from the plaquettes with one fixed link, but the number $\alpha(\beta_W)$ of the source is computed for ten outside partners, and with up to thirteen outside I see no reason to expect a range beyond that of item 3 of the Result. Not computed.

### E8. Registration, predictions, departures, checks

| # | prediction | outcome |
|---|---|---|
| 1 | at least eight exact covers at period two, none with (C1) | held: exactly eight, none |
| 2 | $K=14$ attained at period two | **failed**: $K\le14$ excluded, $K=15$ |
| 3 | spectral radius of the best period-two forest between 13 and 14 | held ($13.52$; $13.78$ for the first forest found) |
| 4 | period four: no $K\le13$ within the budget | held (also none with $K\le14$) |
| 5 | no $K\le14$ at period two, search complete | held |
| 6 | $K'\le12$ excluded and $K'=13$ attained at period two | first half held; second **failed** ($K'=15$) |
| 7 | period four: local search does not find $K'=12$ | held (nothing below fifteen found) |
| 8 | no link fixed off the paths: $K'=18$ | held |
| 9 | Part A rerun with the corrected test: same counts | held |
| 10 | wider class: $K=14$ attained, $K\le13$ excluded | first half **failed** ($K=15$); second held |
| 11 | wider class: $K'\le12$ excluded, $K'=14$ attained | held |

**Departures.** (a) The first run was stopped by me after about two minutes (Part A done, the local search for $K\le14$ at period two had found nothing in about 90 s) to add the exhaustive backtracking, and restarted; its partial output was overwritten. (b) In the run kept, the backtracking was applied to $K=13,14,15$ in turn with a limit of 240 s each, and Part C searched $K\le14$ as well. (c) Theorem 3', Proposition 5 and the count $K'$ were found after the first registration; $K'$ and the wider class were registered as addenda before their programs existed. (d) The checks G and H below were added without registration; they test the program, not a prediction.

**A correction.** The test for cycles in $\mathbb Z^4$ of the first run accepted a component of the cell with two independent cycles of independent windings. Such a component has cycles in $\mathbb Z^4$ (a commutator has winding zero). The corrected test allows at most one cycle per component, of non-zero winding. Part A rerun with it gives the same lines (`covers-output.txt`).

**Checks of the exhaustive search with propagation** (`solver-checks-output.txt`).

- *Against the first program.* $K\le13$ under (C4) is excluded by the first backtracking program (no propagation, 246 365 863 nodes) and by the search with propagation (102 637 nodes). $K\le14$ under (C4) is excluded by both as well: the first program, given a limit of 3000 s in place of the 240 s of the first run, completes over the sixteen markings without a forest (3 066 142 389 nodes, 17 minutes), in agreement with the 1 660 017 nodes of the search with propagation. The exclusions of $K'$ and those in the wider class rest on the search with propagation alone.
- *Injection.* A random part of a known set is imposed and the search must complete it: 3000 trials for each of four cases, all completed and verified, none refuted.
- *Symmetry.* The reflection of one direction preserves the partner structure and exchanges the two links of that path, so the sixteen markings are equivalent; all sixteen were searched.
- *Controls on paper.* $K\le12$ and $K'\le11$ are excluded by the searches, as Theorem 3' and E3 require; $K\le13$ at period two as the count requires.
- Every set reported is verified from the definitions on a torus of side four (finite trees) or on the components of the cell (wider class), by code that does not share the search's bookkeeping.
- *Calibration of the local search* (`calibration-output.txt`). On values known to be attained it succeeds at once: at period four $K\le15$ after 5.9 s and $K'\le15$ after 8.4 s; at period two every case in under 0.1 s. Its failures at fourteen and below in 300 to 600 s are therefore not an artifact of a search that finds nothing; they are still not a proof.

Reproduce, from `Rust/exact-transfer`: `cargo run --release --example ym_w4_forest_search` (about 21 minutes, one core), then the same with the argument `covers`, `addendum` (30 minutes), `wider`, `checks` (17 minutes) or `calibrate`. The outputs kept were written by successive builds of the one file, as the registration required each part to be run before the next was written. The committed program gives `covers-output.txt`, `wider-output.txt` and the period-two part of `addendum-output.txt` again line for line, node counts included; the lines of `forest-search-output.txt` and of the period-four parts that stop at a time limit depend on the machine.

## Not done / not checked

- No other model family has read the proofs or rerun the searches.
- Period four: no exhaustive search; $K\in\{13,14,15\}$ and $K'\in\{12,\dots,15\}$ are open there. Periods other than two and four were not looked at.
- The search minimized $K$, not the spectral radius; the least spectral radius in the class lies between $12.65$ and $13.46$.
- Lemma 116 for a forest, the locality of the dictionary and the weighted form of the statements of YM-W2 (E6, items 1 to 3) are not written.
- Block arguments on a compatible forest (E7).
- Gauges that are not of the form "a set of links fixed to the identity" were not considered.

## Questions for the PI

1. Is $\beta<\frac4{15}$ (or $0.296$ weighted) worth the three unwritten steps of E6, given that the ceiling of the route is $0.316$ and that the seed results of the program (YM-R129, YM-R428c) concern couplings from $0.33$ to $0.66$? My reading is that this route is now measured and should be set aside, as the probe route was, unless (L) at $\beta$ slightly above $\frac29$ has a use I do not see.
2. If it is kept: a search at period four seeded with the alternating arrangement of Lemma 1, minimizing the spectral radius, is the natural next computation (about an hour).
3. The finite-box Dobrushin–Shlosman condition for block variables, which is queued, does not have this ceiling: it conditions on boxes, not single links. Should it move up?

## Resume here

The branch is complete for the packet. To continue: (i) period four with a seeded search (Lemma 1 gives the seed: $A_z=B_z$ of size two, alternating along coarse lines); (ii) Lemma 116 for a forest, written out; (iii) a cross-family rerun of the complete searches at period two from the definitions in E1, without reading the program.
