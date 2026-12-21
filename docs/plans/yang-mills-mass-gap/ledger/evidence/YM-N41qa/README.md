# YM-N41qa generic offline arithmetic controls

The signed CRT adapter passed the synthetic checks. Both original
combined candidates failed. No sparse product is approved.

| Source freeze | Candidate | Result |
|---|---|---|
| `e458e8a4d` | Original Qwen 9B | Exit 1, see `outcome.md` |
| `202b30080` | Original Qwen 27B | Exit 1, see `second/outcome.md` |
| `134f64914` | 9B CRT with Codex import and tie wrapper | Exit 0 |

The only passing entry point is `narrow/centered.py` function
`centered_crt(residues, moduli)`. Its full source SHA-256 is
`c4e06af5d120014d19c190776912fcad58a4935deb7f4a3ec95fc8396b80c436`.
The harness verifies the model function against the first 23 lines
of the unmodified candidate. The import and midpoint convention are
separate Codex contributions. Output from the registered run follows.

```text
CRT 2030 positive/zero/negative representatives and 8 rejections
additional uniqueness checks 162
PASS
```

Reproduce from this directory with `cd narrow` and
`python3 -I -B check.py`. Run only under the project's coordination
rules. The two other check scripts intentionally reproduce failures.

## Resume here

Independent review should check the adapter boundary and verify
the signed range of any intended caller. A modulus product alone
does not establish that range. There was no run on physical data,
independent reduction of a research result or paper acceptance.
The synthetic tests cover a repaired local-model component only.
