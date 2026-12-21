# YM-N39c-claude result receipt

Registration 7d6288bd1 with addenda A1 (9fb8c6bf9), A2 (22082bbb6), A3 and A4 (e6e0a2456, which also freezes the
reducer that produced every row below). CUDA program and oracle frozen at 9b602ce0c and unchanged since.
Inputs (N38e and N39, not recomputed): `features.csv` SHA256 213c0bffcc16d64634324f3ea9b9c10df45814afd8ce8f829f115d4819138684,
`states.csv` eabd3fbfe65bfcadfc9ee0724e3856971bdbe808c30c19565a607894ada637d7, N39 `reduced-full.csv`
522a4220f305b674d0f593b8f1a2b9b13c0845d013d4067f31f7902c72fe6870; N39b `pencils.csv` for the comparison.

## Commands (from the example directory; build directory outside the repository)

    cargo build --release --offline --example ym_n39c_oracle --example ym_n39c_reduce
    ym_n39c_oracle selftest ; ym_n39c_oracle exact                       # -> exact-result.txt (before any GPU use)
    nvcc -O3 -std=c++17 -arch=sm_86 -fmad=false gram39c.cu -o gram39c
    gram39c moments > moments_desktop.txt ; ym_n39c_reduce moments moments_desktop.txt   # -> moments-check.txt
    for B in 0 1/10 1/2:
      ym_n39c_reduce jobs B features.csv states.csv reduced-full.csv jobs_B.txt
      gram39c gram features.csv jobs_B.txt > gpu_B_desktop.txt
      ym_n39c_reduce reduce B features.csv states.csv reduced-full.csv jobs_B.txt gpu_B_desktop.txt pencils.csv rows_B.csv
    ym_n39c_oracle nodal features.csv jobs_B.txt gpu_B_desktop.txt JOBIDS   # beta 0: 0; 1/10: 0 17; 1/2: 12 17

Every Rust step ran on one core at nice 19 under `ulimit -v 524288` (host RSS of the GPU program 101 MB, device memory
230.5 MB for 18 jobs, GPU wall time 19.6 s per stage). Hardware claims were recorded and released in the coordination file.

## Hashes (SHA256)

| file | hash |
|---|---|
| `gram39c` (desktop build, CUDA 13.0) | 5550d2368fed724448945d90f6503366519bd4f75556dbaabadd886d31515a3c |
| `gram39c.cu` | b1a9068c69d9898ca980ae67b374d46248e28d4ac5601cfa7df5c78da235adfa |
| `jobs_0.txt` | 0fd34b1dd7982138add51b05ff2b90a3d10337f6d3b0fca56256d69b596e9aca |
| `jobs_1_10.txt` | f35a8c26c8929bab3ff0c938ac37a221499e370dd0495b6a5f76a4af01045a7e |
| `jobs_1_2.txt` | a230845a151b9b5e25ad952a1e4b983f065ec1425bd7276e37c494c6d0380ed9 |
| GPU stream, beta 0 (3.7 MB, 81216 lines) | 075f86bc39ec113e6e21f50e7d41cc1cbb5a7255a8ed9098cd564a876d7ab848 |
| GPU stream, beta 1/10 | 9c4b1bb98fb5f094123466d5a37fffde50e264ed91faca0cbccebc95ddbdbb5e |
| GPU stream, beta 1/2 | 9fedc224bec4a0efdeb92d4273dc963a7579cbefccc2cf5656f30998d83223cc |
| GPU moment table (1365 lines) | 645bbfeed88697064ff18692caa8d543e9456e01e2e6aa7f32e927b0ef002d76 |
| `rows-beta0.csv` | 850c9624ef250264d8aedff1ba1b3f37e5ae11b4ed4b2b74ea6900706fdd7725 |
| `rows-beta1_10.csv` | 43f3c9338dbc89cdf56ad11eb90d084887d0e25272a28b8c20552e5c7b049139 |
| `rows-beta1_2.csv` | 3f72e9cef37c94bed312a815a6cc879b0167ae42724b23cdb7ba62f0d1dd7ca4 |

The GPU streams (hexadecimal binary64 endpoints of all 1128 upper entries of four matrices per job) stay outside git; they
are the input for an independent reduction by another model family. The laptop RTX 3070 (CUDA 12.6, same source, built
there with the same flags) produced the same SHA256 for the moment table and for all three stage streams.

## Gates and guards

- Exact check (`exact-result.txt`): 120 distinct nodes of exact norm 1, sign closure, all 1365 monomials through degree 11
  equal their Haar values in Z[phi]; negative control: 84 of 84 even degree-12 monomials are not integrated exactly.
- GPU moment table (`moments-check.txt`): 1365 vectors, 0 failures, widest interval 1.2e-15.
- G1: exact N39 S inside (intersecting) the GPU weight-h^2 sum at every entry, widths 5.5e-13 (Haar), 7.2e-13 (1/10), 2.1e-12 (1/2).
- G2: no violation at any of 54 jobs (largest absolute residual of Ghat c_t - m: 1.4e-12 at beta 1/10, 1.1e-5 at beta 1/2, all
  inside the Cauchy-Schwarz bound).
- G3: all constant identities hold in intervals at 54 jobs.
- G4: largest null-vector defect 5.6e-13 (1/10, tolerance 1e-10) and 6.9e-9 (1/2, tolerance 1.5e-6).
- G7: def_1, def_2 at most 3.6e-12 (1/10) and 6.9e-9 (1/2); the exchanged products are off by 0.445 and 0.802 (1/10) and
  0.935 and 14.4 (1/2), so an exchange of the two ancestors would be detected (the exchanged defect exceeds 100 times the tolerance by a factor at
  least 6e3); at Haar the exchange is
  invisible (all four defects equal, 5.5e-13).
- Preconditions (A1.3): no abort. Largest eps: 1.09e-7 (1/10), 1.96e-4 (1/2); numerators certified positive.

## Rows

`rows-beta*.csv`: one row per beta, P, pin, q0 (108 rows). Columns: eps^2 (upward, 12 decimals; the log gives
scientific notation), N39b deltas, `full_eta` and `centered_eta` (least passing ladder value, descending ladder 1/50,
1/1000, 1/10^5, 1/10^7, 0; "UNRES" if 1/50 fails), `centered_eta_m_direction`, the formula floor of N35Cr C2,
guard columns, H budget of this packet and of N39b, the controls.
