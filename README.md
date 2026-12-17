# bihash_paper

Benchmark harness, raw benchmark outputs, analysis scripts, and plots for **biHash: bisulfite-aware recursive nucleotide hashing** (implemented in [btllib](https://github.com/BirolLab/btllib) v1.8.0).

This repository is archived on Zenodo (https://doi.org/10.5281/zenodo.25309329).

## Contents

- `benchmark_cpp/` — C++17 benchmark source (`bihash_benchmark.cpp`), comparator implementations, `Makefile`, and `meson.build`.
- `data/` — Simulated uniformity sequence (`uniformity_seq_1000101nt.fa`), normalized hash outputs (`normalized_hashes/`), raw per-*k* runtime files (`raw_runtime/`), and GNU `/usr/bin/time` peak RAM logs (`raw_ram_logs/`).
- `scripts/` — Benchmark runner (`run_benchmarks.sh`, `transpose.awk`) and Python stats scripts (`calc_hash_stats.py`, `ks.py`, `box.py`, `ram.py`).
- `biHash_fig2.R` — Generates Main Fig. 2 dinucleotide runtime plot (PDF and 300-dpi PNG) in `figures/` from `kResults.tsv`.
- `biHash_supp_figS1.R`, `biHash_supp_figS2.R` — Generate Supplementary Figs. S1 (3-base runtime) and S2 (2-base runtime) in `figures/`.
- `biHash_fig3.R` — Generates Main Fig. 3 dinucleotide hash uniformity histograms (`A–D`) in `figures/`.
- `biHash_supp_figS3.R`, `biHash_supp_figS4.R`, `biHash_supp_figS5.R` — Generate Supplementary Figs. S3 (3-base C→T), S4 (3-base G→A), and S5 (2-base) histograms in `figures/`.
- `kResults.tsv` — Runtime benchmark results across *k* = 26–250 (1 000 000 × 250-nt sequences).
- `ram_comparison_results.tsv` — Peak memory (MB) across *k* = 50, 150, and 250 on a 1 000 101-nt sequence.

## Dependencies

**C++ & Python (Linux):**
```bash
conda create -n bihash_bench -c bioconda -c conda-forge btllib=1.8.0 compilers meson ninja python=3.10 numpy scipy matplotlib pandas
conda activate bihash_bench
```

**R (runtime and histogram plots):**
```r
install.packages(c("ggplot2", "readr", "dplyr", "cowplot", "remotes"))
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

If `data/uniformity_seq_1000101nt.fa` is present, `uniformity` and `ram` reuse it directly; otherwise they simulate a new 1 000 101-nt sequence.

## Plots & Stats

Regenerate runtime plots (Fig. 2, Supplementary Figs. S1–S2) and histogram plots (Fig. 3, Supplementary Figs. S3–S5):
```bash
Rscript biHash_fig2.R
Rscript biHash_supp_figS1.R
Rscript biHash_supp_figS2.R
Rscript biHash_fig3.R
Rscript biHash_supp_figS3.R
Rscript biHash_supp_figS4.R
Rscript biHash_supp_figS5.R
```

Recompute stats from `data/normalized_hashes/` and `data/raw_ram_logs/`:
```bash
python3 scripts/ks.py --input-dir data/normalized_hashes
python3 scripts/box.py --input-dir data/normalized_hashes --output-pdf figures/bihash_normality_qq_plots.pdf
python3 scripts/ram.py --input-dir data/raw_ram_logs --output ram_comparison_results.tsv
```

