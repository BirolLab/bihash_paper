#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MODE="${1:-}"

if [[ -n "${BIHASH_BIN:-}" ]]; then
  BIN="${BIHASH_BIN}"
elif [[ -x "./benchmark_cpp/bihash_benchmark" ]]; then
  BIN="./benchmark_cpp/bihash_benchmark"
elif [[ -x "./benchmark_cpp/build/bihash_benchmark" ]]; then
  BIN="./benchmark_cpp/build/bihash_benchmark"
elif command -v bihash_benchmark >/dev/null 2>&1; then
  BIN="$(command -v bihash_benchmark)"
else
  echo "bihash_benchmark not found. Build it first: cd benchmark_cpp && make" >&2
  exit 1
fi

run_runtime() {
  mkdir -p data/raw_runtime
  local ks=(26 50 74 98 122 146 170 194 218 238 242 246 250)
  for idx in "${!ks[@]}"; do
    local k="${ks[$idx]}"
    echo "runtime k=${k}"
    if [[ "$idx" -eq 0 ]]; then
      "${BIN}" -j 48 -q 1000000 -l 250 -g 1000 -t 100000 -h 1 -k "${k}" ./ \
        | grep -A1 biHash-CG | awk -f "${SCRIPT_DIR}/transpose.awk" | sed "s/\$/\t${k}/" > "data/raw_runtime/k${k}.txt"
    else
      "${BIN}" -j 48 -q 1000000 -l 250 -g 1000 -t 100000 -h 1 -k "${k}" -i seqs.fa \
        | grep -A1 biHash-CG | awk -f "${SCRIPT_DIR}/transpose.awk" | sed "s/\$/\t${k}/" > "data/raw_runtime/k${k}.txt"
    fi
  done
  cat data/raw_runtime/k*.txt > kResults.tsv
}

run_uniformity() {
  mkdir -p data/normalized_hashes
  if [[ -f "data/uniformity_seq_1000101nt.fa" ]]; then
    cp data/uniformity_seq_1000101nt.fa seqs.fa
    "${BIN}" -j 48 -q 1 -l 1000101 -g 5000000 -t 100 -z -k 102 -a 0 -y 1 -i seqs.fa | tail -n +5 > data/normalized_hashes/bihash_normalized_hash_CG.txt
  else
    "${BIN}" -j 48 -q 1 -l 1000101 -g 5000000 -t 100 -z -k 102 -a 0 -y 1 ./ | tail -n +5 > data/normalized_hashes/bihash_normalized_hash_CG.txt
    cp seqs.fa data/uniformity_seq_1000101nt.fa
  fi

  "${BIN}" -j 48 -q 1 -l 1000101 -g 5000000 -t 100 -z -k 102 -a 1 -y 2 -i seqs.fa | tail -n +5 > data/normalized_hashes/bihash_normalized_hash_CC.txt
  "${BIN}" -j 48 -q 1 -l 1000101 -g 5000000 -t 100 -z -k 102 -a 2 -y 3 -i seqs.fa | tail -n +5 > data/normalized_hashes/bihash_normalized_hash_CA.txt
  "${BIN}" -j 48 -q 1 -l 1000101 -g 5000000 -t 100 -z -k 102 -a 3 -y 4 -i seqs.fa | tail -n +5 > data/normalized_hashes/bihash_normalized_hash_CT.txt
  "${BIN}" -j 48 -q 1 -l 1000101 -g 5000000 -t 100 -z -k 102 -a 5 -y 5 -i seqs.fa | tail -n +5 > data/normalized_hashes/bihash_normalized_hash_3base_CT.txt
  "${BIN}" -j 48 -q 1 -l 1000101 -g 5000000 -t 100 -z -k 102 -a 6 -y 6 -i seqs.fa | tail -n +5 > data/normalized_hashes/bihash_normalized_hash_3base_GA.txt
  "${BIN}" -j 48 -q 1 -l 1000101 -g 5000000 -t 100 -z -k 102 -a 4 -y 7 -i seqs.fa | tail -n +5 > data/normalized_hashes/bihash_normalized_hash_2base.txt

  for tag in CG CA CC CT 3base_CT 3base_GA 2base; do
    python3 "${SCRIPT_DIR}/calc_hash_stats.py" "data/normalized_hashes/bihash_normalized_hash_${tag}.txt" 1000 \
      > "data/normalized_hashes/bihash_normalized_hash_${tag}_stats.txt"
  done
  python3 "${SCRIPT_DIR}/ks.py" --input-dir data/normalized_hashes
  python3 "${SCRIPT_DIR}/box.py" --input-dir data/normalized_hashes
}

run_ram() {
  mkdir -p data/raw_ram_logs
  local -A alg_ids=(
    [biHashCG]=0 [biHashCC]=1 [biHashCA]=2 [biHashCT]=3
    [biHash2base]=4 [biHash3baseCT]=5 [biHash3baseGA]=6
    [CityHash]=7 [MurmurHash]=8 [xxHash]=9 [RabinKarp]=10
  )
  local first_run=1
  if [[ -f "seqs.fa" ]] && [[ "$(grep -c '^>' seqs.fa)" -eq 1000000 ]]; then
    first_run=0
  fi
  for name in biHashCG biHashCA biHashCC biHashCT biHash3baseCT biHash3baseGA biHash2base CityHash MurmurHash xxHash RabinKarp; do
    local id="${alg_ids[$name]}"
    for k in 50 150 250; do
      echo "ram ${name} k=${k}"
      if [[ "$first_run" -eq 1 ]]; then
        "${BIN}" -j 48 -q 1000000 -l 250 -g 1000 -t 100000 -a "${id}" -h 1 -k "${k}" -r ./ > /dev/null
        first_run=0
      fi
      /usr/bin/time -pv -o "data/raw_ram_logs/ramTest${name}k${k}h1.log" \
        "${BIN}" -j 48 -q 1000000 -l 250 -g 1000 -t 100000 -a "${id}" -h 1 -k "${k}" -i -r seqs.fa > /dev/null
    done
  done
  python3 "${SCRIPT_DIR}/ram.py" --input-dir data/raw_ram_logs --output ram_comparison_results.tsv
}

case "${MODE}" in
  runtime)    run_runtime ;;
  uniformity) run_uniformity ;;
  ram)        run_ram ;;
  all)        run_runtime; run_ram; run_uniformity ;;
  *)
    echo "Usage: bash $0 {runtime|uniformity|ram|all}" >&2
    exit 1
    ;;
esac
