# R485 core build seal

Registration 49272d13. Direct CUDA source dda2b713,
independently derived Kimi CPU reader 2befd63b,
and comparison add3fe8f. All were frozen before runs.
Readers compute each mesh for one dimension through
the same three-argument CLI. Two RTX builds use sm_86
and the corresponding local cuBLAS and cuSOLVER. The
independent ARM64 reader uses strict C++17 with -O3.

| Object | SHA-256 |
|:---|:---|
| CUDA source | 891aa3ab8864cb1d61a4a1c85888802cb0995383ed00fed0b848ef1df4e066b4 |
| Desktop RTX binary | 4ec9b4ba99ce2459e0743205315cc74dd0878a0d79f19d71ac64978352d5894c |
| Laptop RTX binary | 3455c1e8110a3ac2dd3826d9f3db162de90da8339235ea169529f759cf08acea |
| Independent ARM source | 009681317695e2a6fc37195b16bdc674ba5bc880b2d99a9e934a1ca7988bce85 |
| Independent ARM binary | 48c2e765e1919894822c3440ef12ee105d3afb9bf4e770d78f23d452314d3ea5 |
| Comparator | be509baf1512cba8f07ec116f5c036aa92476f8cbaedbf46bf76c07a86b5751b |

Phase, longitudinal, transverse and classical responses
remain distinct. The core decision requires the exact
disk and pure-gradient controls within tolerance and
the same registered fields across the readers.
