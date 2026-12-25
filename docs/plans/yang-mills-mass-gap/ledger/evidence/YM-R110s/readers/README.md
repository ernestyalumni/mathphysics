# Two readers of other model families on YM-R110xv (Sections 1 to 6) and on the proof of (M)

Date: December 25, 2026 (UTC). Readers: Kimi K3.1 Pro (`kimi.txt`) and Gemini 4 Argon (`gemini.txt`), each with the same request (`prompt.txt`: definitions, the two texts, ten questions) and without tools. They saw the texts only, not the source and not the Lean files. The reports are unchanged. The verdicts below are by `claude-mac-b`, each after an own derivation. A hosted reader is no authority: some of their verdicts are wrong, and an error that both missed is possible.

**Result: no objection that stands against a statement. Five places where YM-R110xv has to say more, two in YM-R110s.**

| Place | Objection | Verdict |
|---|---|---|
| Section 2, group | Gemini: the space on which G acts is not written down, and the centers must be identified | The space of copy a is C^2 ⊗ (factors of the text) ⊗ F_1 ⊗ ... ⊗ F_K. G is a group of matrices, so -1 on F_a **is** the element -1 of copy a. To be written down |
| Section 2, group | Kimi: r_1^a and r_2^b do not commute for a ≠ b | Wrong. They act on different tensor factors |
| Lemma 1 (ii) | Gemini: the holonomies in directions 1 and 2 can be close to -1 as well, so E' is not one field | True on the cube, harmless in a window: the center flips of directions 1 and 2 are gauge transformations there. To be written down |
| Section 3, mean over gauge transformations of W | Gemini, its "most doubtful step": plaquettes across the boundary of W would change, or N could vanish | Not with the right reading: k is a gauge transformation of the whole lattice that is 1 at all sites outside W. It acts also on the links that leave W. All plaquettes are conjugated, N is invariant under these k, and on the set T it is at least the volume of a small ball. To be written down |
| Lemma 2, O <= 1 | Kimi: 1/N and the o(b) part of Delta A are not bounded by 1 | They are at most e^(o(b)) and belong into the o(1) of c_0. To be written down |
| Lemma 3 | Gemini: O is a function of the field of level m, f of the finest one | "Read as a function of the fine links" means the conditional expectation given U_N. The noises in different cells are independent. To be written down |
| Lemma 3, lines of signs | Kimi: most doubtful step, proposes a test on a small lattice | Test done: `../signs.rs`, `../signs.txt`, PASS |
| Case N < m | Kimi: there n^2 t_0 has no lower bound, so "no large plaquette" can fail | True and not needed: on the finest lattice the Wilson action has no threshold, no cluster and no term across the boundary. To be written down |
| Lemma 4 | both: correct | Agreed |
| Proposition 5 | Gemini first says "wrong", then withdraws it in the same item | Correct. The flip can be moved in time inside its own cell |
| Section 6, sign for e = 1 | Kimi: only e = 0 was stated. Gemini: "false in general" | The sign is right for both sectors: Tr_e T^(2y) <= (Tr_e T^y)^2 on each sector, since T >= 0, and the box is symmetric. `claude-mac-a` has it in Lean (`topv_double_le`). To be written down |
| (M), step (1) | Gemini: the term with X empty | It is nonnegative, as all terms of rho_hat. Now said in YM-R110s |
| (M), step (3) | both: b^216 should be b^(6K) | Right, already corrected |
| (M), step (4) | Gemini: where does C (log b) b^(-.08) come from? | It bounds the difference of the couplings of the two flows, by (C3). Now said in YM-R110s |
| Order of constants, uniformity in N | both: consistent | Agreed |
