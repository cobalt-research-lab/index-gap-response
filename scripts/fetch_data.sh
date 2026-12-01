#!/bin/sh
# Re-fetch the exact raw inputs of the frozen study (total ~61 MB) and verify checksums.
# Usage: sh scripts/fetch_data.sh   (may be run from any directory; paths are relative to the project root).
# Each source has its own folder. The Matbench file (37 KB) is kept in the repository as the reference copy,
# because the server may regenerate it; it is downloaded only if it is missing or its checksum does not match.
set -e
cd "$(dirname "$0")/.."
mkdir -p data/raw/jarvis_dft3d data/raw/refractiveindex_info data/raw/matbench_expt_gap
curl -fsSL -o data/raw/jarvis_dft3d/jdft_3d-9-24-2025.json.zip "https://ndownloader.figshare.com/files/64391379"
SHA=e6d15e364f70de1cad8a96a20f75689f2fba8b21
curl -fsSL -o data/raw/refractiveindex_info/rii-db-$SHA.tar.gz "https://codeload.github.com/polyanskiy/refractiveindex.info-database/tar.gz/$SHA"
MB=data/raw/matbench_expt_gap/matbench_expt_gap.json.gz
MB_SHA=783e7d1461eb83b00b2f2942da4b95fda5e58a0d1ae26b581c24cf8a82ca75b2
if [ -f "$MB" ] && echo "$MB_SHA  $MB" | shasum -a 256 -c - >/dev/null 2>&1; then
  echo "$MB: reference copy present (checksum OK); not downloaded"
else
  curl -fsSL -o "$MB" "https://ml.materialsproject.org/projects/matbench_expt_gap.json.gz"
fi
shasum -a 256 -c <<SUMS
f9e0a3309f0000d5de1ec9e49c93963109ea45e63f451103f8f6595d2eabf7f5  data/raw/jarvis_dft3d/jdft_3d-9-24-2025.json.zip
fcfe11b5e12a7e6a9c82566027c6e4cc2b8011c1c06cf66959f8b4c5154b5c3d  data/raw/refractiveindex_info/rii-db-$SHA.tar.gz
$MB_SHA  $MB
SUMS
