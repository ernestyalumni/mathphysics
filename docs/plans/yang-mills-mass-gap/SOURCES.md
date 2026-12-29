# Source repositories

Papers and code repositories that were examined and judged, useful or not, are recorded in [LITERATURE-VERDICTS.md](LITERATURE-VERDICTS.md). Look there before reading a new source, and add an entry afterwards.

Seven public repositories are the inputs of this program. They are **read-only**. Agents cite them as `<short name>@<pin>:<path>:<line>`.

The pins of `YM` and `OAIMATH` were advanced on December 4, 2026, and `LEAN2` and `SUBM` were added on the same day. Citations made at the former pins (`YM@55ba9fc`, `OAIMATH@4eaee87`) remain valid, since those commits are ancestors of the new ones; the two-dimensional O(n) papers are unchanged between the two `OAIMATH` pins.

| Short name | Repository | Pin (commit) | Size | What it is |
|---|---|---|---|---|
| `LEAN` | https://github.com/yang-mills-group/OpenAI-YM-20261028 | `3456e5e75cf8d4cd558955a5c7638fba2d68f464` | 144 MB | OpenAI's Lean 4 proof (28 Oct 2026 submission). 9,508 files, Lean 4.32.0. |
| `LEAN2` | https://github.com/yang-mills-group/OpenAI-YM-20261104 | `c1bb5a5566b2bad9d593980d470439f815895317` | 397 MB | OpenAI's second submission (received by the review group on 4 Nov 2026, published 25 Nov 2026): the theorems `YangMills.jointExistence` and `YangMills.perturbativeMatching`. 37,657 Lean files, Lean 4.32.0, the same Mathlib revision as `LEAN`. See `notes/YM-O10-november-submission.md`. |
| `YM` | https://github.com/yang-mills-group/YM | `319ecd5274241200b27bb5b143a59133fd670ea6` | 163 MB | The review group's assessment of the October submission (`docs/assessment-1.pdf`), examples, validation records, and the index of later assessments. |
| `SUBM` | https://github.com/yang-mills-group/submissions | `923ac56b962c3981c9068f0b47ef47eb6ae3e9d7` | 28 MB (`docs` and `reviews/openai-20261104` only) | The review group's summary of the November submission (`docs/assessments/november-4-assessment.pdf`, 25 Nov 2026) and its verification records. |
| `ARM` | https://github.com/scottnarmstrong/yang-mills-informalization | `daf1db452866dd773b17aa955d534e56196a4efc` | 94 MB | Armstrong's map: exact statement, summary, glossary, 32 unit outlines, data tables linking every declaration to a unit. |
| `HAIRER` | https://github.com/hairer/humanise-yang-mills | `16b070a9f5ebf4c83c210d8ccffba3be2c711c48` | 196 MB | Hairer's crowd-sourced monograph and its agent coordination rules. |
| `OAIMATH` | https://github.com/openai/math | `3344da59991ed94f9ba711217b29c1d760badfa6` | 3.7 GB at the former pin | OpenAI's preprints. Family 215 contains the two-dimensional O(n) proof templates. See the December audit for additional finite lemmas. |


The [December reuse audit](notes/YM-OAIMATH-0364b3e-reuse-audit.md) separately
indexes OAIMATH at `0364b3e06d1c3b91010358658966a9ae79491f15`. Use that
revision for the audit citations. The default source pin in this table
continues to support the existing work packets.

## Does an agent need them cloned?

It depends on the task. Check the packet's "Inputs" line.

| Work | Needs |
|---|---|
| Rust tooling (`YM-T*`), numerics (`YM-N*`) | **None.** The oracles are in `ledger/evidence/` and in the packet. |
| Reading the mono-notes write-up, the plan, the strategy | **None.** |
| Micro-tasks (`bin/ym-micro`, planned: packet YM-T14) | **None on the worker.** The runner on the canonical host pastes the needed snippet into the prompt. |
| Statement, summary, glossary, unit outlines (`YM-R02`–`R05`, `R08`, `YM-A03`–`A05`) | `ARM` (94 MB) |
| Assessment (`YM-R08`, `YM-W*`) | `YM` (163 MB) |
| Reading Lean declarations | `LEAN` (144 MB of sources; no build needed to read) |
| Checking Lean (`YM-O01`, `A01`, `A02`) | `LEAN` plus the Docker image and compiled build: see "Lean in Docker" below. Canonical host only. |
| Two-dimensional template (`YM-R01`, `R06`) | `OAIMATH`, but only two directories: `preprints/Exponential-decay-in-two-dimensional-classical-On-models-September-23-2026/` and `preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/` |
| Contributing upstream | `HAIRER`, in a separate writable clone (see `06-AGENT-PROTOCOL.md` §11) |

## Where they are on the canonical host

Under `REPOS = <workspace>/repos/` on the Expansion drive:

    REPOS/yang-mills-group/OpenAI-YM-20261028      LEAN
    REPOS/yang-mills-group/OpenAI-YM-20261104      LEAN2
    REPOS/yang-mills-group/YM                      YM
    REPOS/yang-mills-group/submissions             SUBM
    REPOS/scottnarmstrong/yang-mills-informalization   ARM
    REPOS/hairer/humanise-yang-mills               HAIRER
    REPOS/openai/math                              OAIMATH
    REPOS/mathphysics                              this repository
    REPOS/yang-mills-work/                         writable: Lean working copy, downloads, logs (not a git repository)

## Getting them on another machine

    bin/ym-sources clone  <target-directory> [LEAN YM ARM HAIRER OAIMATH]   # default: LEAN YM ARM HAIRER
    bin/ym-sources verify <target-directory>                               # prints OK or MISMATCH per repository

`clone` fetches from GitHub over HTTPS without credentials and checks out the pin in detached-HEAD state. `OAIMATH` is 3.7 GB; clone it only if a packet needs it, or copy the two preprint directories from the canonical host over the local network.

Never `git pull` inside a pinned clone. A newer upstream revision is a new pin, and changing a pin is a strategist decision recorded in `HANDOFF.md`.

## Lean in Docker

Nothing Lean-related is installed on the host. Everything runs through `bin/ym-lean` (see the header of that script):

| Thing | Where |
|---|---|
| Image `ym-lean:4.32.0` | Built from `docker/lean/Dockerfile` (Debian slim, elan, Lean 4.32.0, the proof's pinned toolchain) |
| Writable working copy | `REPOS/yang-mills-work/OpenAI-YM-20261028-build` (a clone of `LEAN` at the pin) |
| Mathlib cache | Inside the working copy, fetched by `lake exe cache get` |
| Compiled project build | Release `lean-build-3456e5e` of `ARM` (2.2 GB download, 8.8 GB unpacked), SHA-256 checked |
| Logs | `REPOS/yang-mills-work/logs/` |

`bin/ym-lean offline <command>` runs with networking disabled. Use it for every check. `bin/ym-lean run` has network access and is only for fetching the Mathlib cache.

The existing images `claw-work/lean-agent:lean4.35.0-mathlib` and `monoclaw/lean4-agent:v4.35.0` carry Lean 4.35.0 and a different Mathlib. They cannot load this proof's compiled files. Use them for new, self-contained Lean work only.
