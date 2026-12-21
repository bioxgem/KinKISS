#!/usr/bin/env bash
# 用內附範例（35 SS、10 個 cluster、33 個 PDB）跑一次；不需要連網。
cd "$(dirname "$0")"
python3 kinkiss_3axis.py \
  --ss-table example/example_35SS_ss_table.xlsx \
  --pdb-dir example/pdb_files \
  --cache-dir example/pdbe_cache --offline \
  --title "MoBEK 35 SS  →  10 clusters" \
  --out example/expected_output/example_35SS_3axis.svg
