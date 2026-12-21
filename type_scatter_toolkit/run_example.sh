#!/usr/bin/env bash
# 用內附範例（869 個 SS、143 個 cluster）跑一次；不需要連網。
cd "$(dirname "$0")"
python3 kinkiss_type_scatter.py \
  --ss-table example/example_per_SS_869.xlsx \
  --n-type1 1975 --n-type2 222 \
  --xlim 100 --ylim 52 --zoom 10,12 \
  --out example/expected_output/example_type1_vs_type2.svg
