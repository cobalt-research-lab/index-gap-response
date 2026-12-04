#!/bin/sh
# Re-fetch the A-38 experimental source files (total < 1 MB) and verify checksums against the freeze record.
# Usage: sh scripts/expt2/fetch_sources.sh   (from any directory). RII, Matbench and JARVIS: sh scripts/fetch_data.sh
set -e
cd "$(dirname "$0")/../.."
D=data/raw/expt2_sources
mkdir -p $D/shannon2017 $D/nezamabadi2025
# Shannon et al. 2017 Am. Mineral. deposit AM-17-96144 (MSA). The server answers only over plain http.
curl -fsSL --max-filesize 20000000 -o $D/shannon2017/AM-17-96144.zip \
  "http://www.minsocam.org/MSA/AmMin/TOC/2017/Sep2017_data/AM-17-96144.zip"
(cd $D/shannon2017 && unzip -o -j -q AM-17-96144.zip AM-17-96144/6144Table.xlsx AM-17-96144/6144TableNotes.pdf)
# Nezamabadi et al. 2025 Eur. J. Mineral. 37, 889 (CC BY 4.0), table spreadsheets
for i in 1 2 3 4; do
  curl -fsSL --max-filesize 5000000 -o $D/nezamabadi2025/ejm-37-889-2025-t0$i.xlsx \
    "https://ejm.copernicus.org/articles/37/889/2025/ejm-37-889-2025-t0$i.xlsx"
done
shasum -a 256 -c <<SUMS
3943486f39c86f52ca691705e97e3807988e9c4efd65799350c7300540b7101e  $D/shannon2017/AM-17-96144.zip
3bb8543132986a080133000474db6a873e0f075bf38f99bb851dcd3555de67d4  $D/shannon2017/6144Table.xlsx
fa842e914653eba30d91ede58fd46f1b347c0fdcb0f2129c6f2e8644e9325e75  $D/shannon2017/6144TableNotes.pdf
7bc80e223ce11030875b7892dad592afb8d5653e6fb2eda725439c1814fbf9c9  $D/nezamabadi2025/ejm-37-889-2025-t01.xlsx
e4069258d2de16f323a71428cc711315d06928c1c4672ecb1b320855b34f35b2  $D/nezamabadi2025/ejm-37-889-2025-t02.xlsx
f40f129666111e61c74c82e6d4aacc7bc55514bc3ca52175969d29b3c23b1ba7  $D/nezamabadi2025/ejm-37-889-2025-t03.xlsx
9317e51e5dd75652c58ed6d1c972946f50578726122458139e334ae19e4d11df  $D/nezamabadi2025/ejm-37-889-2025-t04.xlsx
SUMS
