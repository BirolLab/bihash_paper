# bihash_paper

Benchmark harness, analysis scripts, and runtime plots for **biHash: bisulfite-aware recursive nucleotide hashing** (implemented in [btllib](https://github.com/BirolLab/btllib) v1.8.0).

Raw benchmark outputs (`uniformity_seq_1000101nt.fa`, normalized hash files, per-*k* logs, and RAM logs) are archived on Zenodo *(DOI placeholder)*.

## Contents

- `benchmark_cpp/` — C++17 benchmark source (`bihash_benchmark.cpp`), comparator implementations, `Makefile`, and `meson.build`.
- `scripts/` — Benchmark runner (`run_benchmarks.sh`, `transpose.awk`) and Python stats scripts (`calc_hash_stats.py`, `ks.py`, `box.py`, `ram.py`).
- `bihash.R` — Generates runtime plots (PDF and 300-dpi PNG) in `figures/` from `kResults.tsv`.
- `kResults.tsv` — Runtime benchmark results across *k* = 26–250 (1 000 000 × 250-nt sequences).
- `ram_comparison_results.tsv` — Peak memory (MB) across *k* = 50, 150, and 250 on a 1 000 101-nt sequence.

## Dependencies

**C++ & Python (Linux):**
```bash
conda create -n bihash_bench -c bioconda -c conda-forge btllib=1.8.0 compilers meson ninja python=3.10 numpy scipy matplotlib pandas
conda activate bihash_bench
```

**R (runtime plots):**
```r
install.packages(c("ggplot2", "readr", "dplyr", "stringr", "remotes"))
remotes::install_github("hughjonesd/ggmagnify")
```

## Build & Run Benchmarks

Build `bihash_benchmark` with Make (uses `$CONDA_PREFIX` by default, or pass `BTLLIB_PREFIX=/path/to/btllib`):
```bash
cd benchmark_cpp
make
cd ..
```

Or with Meson:
```bash
cd benchmark_cpp
meson setup build -Dbtllib_prefix="$CONDA_PREFIX"
ninja -C build
cd ..
```

Run benchmarks:
```bash
bash scripts/run_benchmarks.sh runtime
bash scripts/run_benchmarks.sh ram
bash scripts/run_benchmarks.sh uniformity
```

If `data/uniformity_seq_1000101nt.fa` from Zenodo is present, `uniformity` reuses it directly; otherwise it simulates a new 1 000 101-nt sequence.

## Plots & Stats

Regenerate runtime plots:
```bash
Rscript bihash.R
```

Recompute stats from archived Zenodo outputs (`data/normalized_hashes/` and `data/raw_ram_logs/`):
```bash
python3 scripts/ks.py --input-dir data/normalized_hashes
python3 scripts/box.py --input-dir data/normalized_hashes --output-pdf figures/bihash_normality_qq_plots.pdf
python3 scripts/ram.py --input-dir data/raw_ram_logs --output ram_comparison_results.tsv
```

