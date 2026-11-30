# Evidence for YM-A02

Note: `notes/YM-A02-isolated-comparator.md`. Nothing here contains a user name, a host name or a network address; where a log had one, it was replaced by `<user>`, `<host>`, `<repos>`, `<home>` or `<mac-home>`, and nothing else was changed.

## Scripts

| File | Runs where | Does |
|---|---|---|
| `../../../docker/a02/Dockerfile` | host, `docker build` | image `ym-a02:1`: our Lean image plus `landrun`, nanoda, Lean 4.34.0 and 4.35.0 |
| `run_a02_docker.sh` | host | starts one container without network or capabilities and with a memory cap |
| `run_a02.sh` | container | controls and targets through Comparator |
| `nanoda_standalone.sh` | container | Comparator's sandboxed build and export, export saved to a file, then nanoda alone |
| `nanoda_bigmem.sh` | a machine with more memory, no container | nanoda on a copied export |
| `nanoda_progress.sh`, `nanoda-progress.patch` | container | a diagnostic build of nanoda that prints each declaration; names the one it does not finish |
| `isolation_check.sh` | container | probes what `landrun` denies |
| `controls/kernel_14576/`, `controls/kernel_14576_closed/` | — | the two controls built from the reproducer of Lean issue 14576 |

To repeat a run: build the pinned tools into a work directory `tools/` (revisions in `receipts/tools.txt`), put a built copy of the submission in `submission/`, then for example

    YM_WORK=<work directory> YM_GROUP=<the review group's package> YM_A02_NANODA=off \
      ./run_a02_docker.sh 4.35.0 <run name> prepare submission acceptance ope

## Receipts (`receipts/`)

| File | Content |
|---|---|
| `tools.txt` | revisions, toolchains, SHA-256 of every binary, image identifiers |
| `isolation-2026-11-29.txt` | output of `isolation_check.sh` |
| `summary-controls-4.34.0.tsv`, `summary-controls-4.35.0.tsv`, `controls-*.log` | six controls on each judge, with nanoda |
| `summary-targets-4.35.0-leankernel.tsv`, `comparator-*-leankernel-4.35.0.log.gz` | the three targets, Lean 4.35.0 kernel, complete logs |
| `summary-targets-4.35.0-with-nanoda.tsv`, `comparator-submission-with-nanoda-4.35.0.log.gz` | the first attempt, in which nanoda was killed for lack of memory |
| `host-oom-2026-11-29T0400Z.txt` | the host kernel's record of that kill |
| `oleans-unchanged-2026-11-30.txt` | the project's compiled files after all runs against the hash list taken before |
| `nanoda-standalone-linux/` | attempt 2: export statistics, nanoda killed at the 16 GB limit |
| `nanoda-standalone-mac/` | attempt 3: memory samples every 30 s, a stack sample, the note left on that machine |
| `nanoda-progress/` | attempt 4: the diagnostic run; `progress-run.log` ends with the unfinished declarations |
| `export-record-types.txt` | how many records of each kind the export holds |

The export itself (3.2 GB) is not in the repository; its SHA-256 is in `nanoda-standalone-linux/standalone.log`.
