#!/usr/bin/env bash
set -e
gcc -O3 -march=native -std=c11 -fopenmp main.c params.c solv_calc.c cm5.c -lm -o unisolv
echo "Built ./unisolv successfully (with exact cm5pac 2015 support)."
gcc -O3 -std=c11 -static -fopenmp main.c params.c solv_calc.c cm5.c -lm -o unisolv-linux-x86_64
strip unisolv-linux-x86_64
file unisolv-linux-x86_64

