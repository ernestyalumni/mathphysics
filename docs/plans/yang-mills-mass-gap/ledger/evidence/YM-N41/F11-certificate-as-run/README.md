# F11 independent verifier: the versions that were run

Three branches changed `f11_independent_certificate.py` independently. A textual merge of these changes compiles, but no run used it. This folder keeps each version as it was run; the last part of a file name is its git blob id.

| File | First commit on the original branch | Role |
|---|---|---|
| `f11_independent_certificate.333d1d79a7.py` | 2aebcdb31 | independent chart replay, before the native repacking |
| `f11_independent_certificate.db225eef63.py` | 2cd8df5c2 | the same with exact native tensor repacking (`f11_native_repack.py`) |
| `f11_independent_certificate.66c12f2c3f.py` | 54b231749 | the same as the first, with an optional leaf checker for the blossom replay (`f11_blossom.py`) |
| `f11_independent_controls.e750bc4874.py` | 251f01b6a | synthetic controls for the first and third versions |
| `f11_independent_controls.e910065a35.py` | 2cd8df5c2 | synthetic controls with the repacking test |

One level up, `f11_independent_certificate.py` is the third version, which `f11_blossom.py` imports, and `f11_independent_controls.py` is the last one.
To repeat a run with another version, copy that file over the name without the blob id, in a separate folder that also holds the native helper files.
