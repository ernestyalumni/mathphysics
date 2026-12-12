# Independent N21 reduction | Freeze before comparison

Opus 5.5 received only the public N21 design, N20 stream layout and programming instructions. No tools, existing reducer, controls, pilot statistics, chain data or production estimates were available to that session. It implemented the score, input validation, pilot, gates and classification. The coordinating author checked the code for side effects and adherence to the design before compiling it. Only formatting was applied to the Rust source. The separate host manifest check was written by the coordinator.

| Item | SHA-256 |
|---|---|
| Task and two supplied sources | d8543b1572723fa80b738ab57030a1a7efa191e646e4d028b69252ce462b8000 |
| Fenced response | 6d027c7799b921871d8ace4af24332bcd33450c7c6cdad100662be040781db2b |
| Extracted Rust before formatting | 1c8c5855fdb6274d90c0f7a8166f005369a044c39b763f583a2eb4babcf4d5ea |
| Formatted Rust | e1141684feb7ca9c07e539475f9d5cce9bd4b6d5623cce777c392fabb4d83bd2 |
| Host check | 44d3dc16cb3fc7142059f576c7874e25de950d062d3081d915e7593fafe3ed23 |

Use a trusted Rust toolchain, GNU core utilities, Bash, awk and zstd. The initial build used rustc 1.97.1. Run from this evidence directory, defining MANIFEST to be the absolute path of the committed list of compressed input digests, RAW the absolute directory containing those streams, and OUT a new external output directory. The manifest is required to contain exactly the registered names with no repetitions.

```sh
set -eu
rustc --edition 2021 -F unsafe_code -D warnings -C overflow-checks=yes -C opt-level=2 -C codegen-units=1 independent.rs -o "$OUT/reducer"
bash check-streams.sh "$MANIFEST" "$RAW"
"$OUT/reducer" reduce "$RAW" > "$OUT/independent.txt"
bash check-streams.sh "$MANIFEST" "$RAW"
```

A failed command invalidates the run. Use the frozen criteria in the task packet and design. Record the decision before inspecting the producer's estimates. This is an independent analysis of the same samples, with the same assumptions about sampling and equilibrium.
