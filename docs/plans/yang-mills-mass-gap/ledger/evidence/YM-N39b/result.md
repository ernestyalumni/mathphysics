# YM-N39b frozen normalized pencil receipt

Registration 05cef8424; primary source freeze 4b099fbb2. The independent Grok source (separate N37N38r review evidence, ledger/evidence/YM-N37N38r/n39b_grok_pencil.py) was frozen before either calculation by the second PI; that review also retains its matching CSV. Feeds are the N38e raw features.csv SHA256 213c0bffcc16d64634324f3ea9b9c10df45814afd8ce8f829f115d4819138684, states.csv SHA256 eabd3fbfe65bfcadfc9ee0724e3856971bdbe808c30c19565a607894ada637d7, and N39 reduced-full.csv SHA256 522a4220f305b674d0f593b8f1a2b9b13c0845d013d4067f31f7902c72fe6870. See the respective evidence folders.

Run under the registered nice-19 one-core claim, cap 262144 KiB virtual memory and 120 s:

    python3 -s pencil.py "$INPUT/features.csv" "$INPUT/states.csv" "$N39/reduced-full.csv" > pencils.csv

The desktop source returned 0. The separate independently authored Grok Mac reader returned 0 and its CSV compared byte-for-byte. Both have 108 data rows with SHA256 abc2097e73c03223e5cce01cd328f19699c4e077c36125769177ce7366df8984. One identical file is retained. All 108 constant identity and directed complete matrix certificates passed, including the tighter trial q0=1/15 at the prescribed defect 1/50. The Hellinger budget passes 36 Haar rows, fails 72 nonzero-coupling rows. All predictions met. The desktop hardware claim was recorded and released at 16:39 UTC, December 20, 2026; no GPU.
