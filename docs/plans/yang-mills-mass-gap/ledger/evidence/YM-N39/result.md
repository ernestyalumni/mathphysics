# YM-N39 arithmetic receipt

Registration ce4fbc74c; independent CUDA and rational CRT freeze e2269c02d on the N39 branch. The separately frozen N38e feature basis is identified by the following hashes (the files are in the N38e evidence folder; do not substitute normalized spin-network coefficients).

- features.csv SHA256 213c0bffcc16d64634324f3ea9b9c10df45814afd8ce8f829f115d4819138684 (1838 monomials)
- states.csv SHA256 eabd3fbfe65bfcadfc9ee0724e3856971bdbe808c30c19565a607894ada637d7 (47 states)
- gram.csv SHA256 522a4220f305b674d0f593b8f1a2b9b13c0845d013d4067f31f7902c72fe6870 (3384 upper entries)

The N39 sources were frozen before viewing the N38e Gram. The independent Opus reader was frozen before the full acquisition according to the second PI; its Mac result independently matches the entire 3384-entry Gram CSV SHA256 above. See the separately maintained N38e review receipt for that source and run. The N37 regression independently compares to the N37 Opus-Mac moment table.

Reproduction commands (relative to the N39 source folder, where INPUT names a directory with the N38e feature, state and Gram files, and N37 names the earlier evidence folder):

    nvcc -std=c++17 -O3 -arch=sm_86 gram.cu -o n39_gram
    python3 -s regression_features.py > regression.csv
    python3 -s contract.py prepare regression.csv > regression.txt
    python3 -s contract.py prepare "$INPUT/features.csv" > full.txt
    ./n39_gram regression.txt > desktop-regression.csv
    python3 -s contract.py compare regression.csv desktop-regression.csv "$N37/opus-mac.csv" --regression > reduced-regression.csv
    ./n39_gram full.txt > desktop-full.csv
    python3 -s contract.py compare "$INPUT/features.csv" desktop-full.csv "$INPUT/gram.csv" --states "$INPUT/states.csv" > reduced-full.csv

The frozen executable SHA256 d8b9867d36c26391f2a0f975837a0a3374f546b566cf0d3e073079149e7ed681. Prepared input hashes:

- generated regression.csv c29a627862be3daa3f73ef95169b989704b7b617aff2a21e7a5fb1a578028eea
- regression.txt f4eb0584ad79a0103df6b725f2ca3994c5c5590bf174589072ce1f0b132292ae
- full.txt dec131c54de1f89b289d84188e40b9350608b8220870c11221f3b8b182734058

The registered nice-19 CPU preparation and compile returned 0, with the prescribed host virtual-memory/time caps. Regression kernel, full kernel, exact CPU comparators and both laptop replays returned 0, with the registered 120-second caps. Laptop used binary replay only. Separate hardware claims/releases are in STATUS, December 20, 2026 16:24–16:31 UTC.

| CSV | Rows excluding header | SHA256 |
|---|---:|---|
| desktop-regression.csv | 216 | cb59096c36cd031140f48cb0bc8b74f176a01036c3e746f1e04abe468c536fd9 |
| reduced-regression.csv | 108 | e241a14afa18cbe8b9d6aada338ae6b44417ce3a3f4bb638f1d6cfec58ea9fdd |
| desktop-full.csv | 10152 | 616cf9188094b21b111503f25091fd4644171cc26470dd26398e2740a7110378 |
| reduced-full.csv | 3384 | 522a4220f305b674d0f593b8f1a2b9b13c0845d013d4067f31f7902c72fe6870 |

Both laptop residue CSVs were byte-identical and retained only by hash. Both comparisons and the 47-state Haar norm/orthogonality and exact strict positive-definiteness tests passed. The preregistered prediction was met.
