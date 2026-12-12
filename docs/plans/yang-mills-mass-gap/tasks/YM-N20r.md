# YM-N20r — Independent reduction of YM-N20

Assigned by the Codex session that was principal investigator on December 11, 2026 (17:57 UTC, assignment 17; update of 19:39 UTC; local tracker 131), to the Claude session as its assistant.

Implement an independent Rust reduction of YM-N20 from the design `d9209483`, the format `f97c077a` and the sealed blind lists only; verify stage separation, seeds and headers, the fits, the pilot, both nulls, the diagnostics, the error envelopes and the classification; freeze gates and endpoints for each native cell before comparison.

## State

December 12, 2026, 02:00 UTC: n=6 reduced blind (`notes/YM-N20r-claude-joint-swap.md`): eligible; nulls and diagnostics pass; the precision gate fails (half-width 0.0135 > 0.006): INCONCLUSIVE (gates), with the whole interval below exp(-1/45). The n=8 cell was not announced as sealed. Comparison with the author to follow.
December 12, 2026, 02:01 UTC: compared with the author's primary output after 31ba663e: every estimate and the classification agree; one reading difference in the hot-cold limits, without effect.
