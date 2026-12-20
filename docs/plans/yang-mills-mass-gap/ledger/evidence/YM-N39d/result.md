# YM-N39d directed weighted Gram receipt

Registration af88963d3 and primary source freeze d4bf852db. The independent Opus local-moment plus signed endpoint CPU source was frozen by the second PI before the primary calculations, and its Mac output matched completely. That separate review evidence retains its source and output. The input real primitive features and raw norms are the N38e files with hashes:

- features.csv 213c0bffcc16d64634324f3ea9b9c10df45814afd8ce8f829f115d4819138684
- states.csv eabd3fbfe65bfcadfc9ee0724e3856971bdbe808c30c19565a607894ada637d7

Reproduction commands (run beside the N39d source, INPUT naming the N38e evidence folder, OPUS the independently generated Gram CSV):

    nvcc -std=c++17 -O3 -arch=sm_86 gram.cu -o n39d_gram
    python3 -s moments.py > local.csv
    python3 -s contract.py prepare "$INPUT/features.csv" local.csv > prepared.txt
    ./n39d_gram prepared.txt > desktop.csv
    python3 -s contract.py recover "$INPUT/features.csv" desktop.csv "$INPUT/states.csv" --reference "$OPUS" > gram.csv

Executable SHA256 54e3b10d339926d50587ecc88fed35bc6f00f2dc958bed4294c33e1c5134cf3a. Prepared input SHA256 1d22562a55662a84e7b6359eefcdbb3d23c1276d816fff41196915c1b658869a (47 states, 1838 monomials, 9 primes). All preparations, CUDA runs and exact CPU reductions returned 0 under their registered capped claims. Laptop reused the same frozen executable and prepared input, with matching hashes. Hardware claims were recorded and released at 16:47–16:50 UTC, December 20, 2026.

| Output | Records | SHA256 uncompressed |
|---|---:|---|
| local.csv | 350 | d69e37efe15e5dbf1e3cd9ebc022660935ed35cf103887f1f532a48b3bf93f4b |
| desktop.csv | 50760 | 539452e43278d08471ccc77b641ca944c2ce56c88f7ca6a5699c7dc0d76f0b39 |
| gram.csv | 5640 | 8d0b5a13d9b213cce2da7e6bfc958ede56ca4b5c885e7117315bf802a10cf90f |

Retain the complete residue stream as lossless desktop.csv.gz, created with gzip -n -9; decompress for replay and hash comparison. The complete gram.csv is retained uncompressed for downstream use. The local and Gram CSVs are byte-identical to independently computed Mac Opus outputs. The full laptop residue CSV is byte-identical to desktop. All 5640 intervals have width below 1e-12 (maximum rounded-up width 1.688e-22); Haar exact raw norm enclosures and orthogonality pass. The registered predictions held.
