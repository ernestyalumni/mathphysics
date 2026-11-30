# Evidence for YM-A01

Note: `notes/YM-A01-linux-rebuild.md`. User and host names in logs and scripts were replaced by `<user>`, `<repos>`, `<home>`; nothing else was changed.

| File | Content |
|---|---|
| `run-session1.sh`, `session1-times.txt`, `cache-session1.log` | how the first build session was started, its times and exit status, the Mathlib cache download |
| `build-session1.log.gz`, `build-session2.log.gz` | the complete `lake build` logs of the two sessions |
| `mem-session1.log.gz` | container memory of session 1, one sample per 30 s (first column: Unix time) |
| `a01_counts.py`, `counts-2026-11-29.txt` | modules, errors and warnings from the two logs, compared one by one with the review group's record; the script's output |
| `integrity-2026-11-29.txt` | result of the group's `verify.py integrity` on our tree |
| `a01_checks.sh` | the two follow-up checks, run in a container without network |
| `usage/` | output of the submission's `Usage.lean` on our build, hashes of the shipped and regenerated tables, their difference |
| `review/` | result of the group's `verify.py review` on our build |
| `oleans.sha256.gz` | SHA-256 of the 9,470 compiled `.olean` files of our build |

To repeat the count: `python3 -I a01_counts.py build-session1.log.gz build-session2.log.gz <group package>/evidence/historical/build`.
