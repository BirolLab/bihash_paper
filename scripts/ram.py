import argparse
import os
import re
import pandas as pd


def parse_ram_from_log(filepath):
    with open(filepath, "r", encoding="utf-8") as f:
        content = f.read()
    match = re.search(r"Maximum resident set size \(kbytes\): (\d+)", content)
    if match:
        return round(int(match.group(1)) / 1000.0, 2)
    return None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", default=os.path.join("data", "raw_ram_logs"))
    parser.add_argument("--output", default="ram_comparison_results.tsv")
    args = parser.parse_args()

    pattern = re.compile(r"ramTest(.*?)k(\d+)h1\.log")

    name_map = {
        "biHashCG": "biHash-CG",
        "biHashCA": "biHash-CA",
        "biHashCC": "biHash-CC",
        "biHashCT": "biHash-CT",
        "biHash3baseCT": "biHash-3base-CT",
        "biHash3baseGA": "biHash-3base-GA",
        "biHash2base": "biHash-2base",
        "bsHashCG": "biHash-CG",
        "bsHashCA": "biHash-CA",
        "bsHashCC": "biHash-CC",
        "bsHashCT": "biHash-CT",
        "bsHashDirCT": "biHash-3base-CT",
        "bsHashDirGA": "biHash-3base-GA",
        "bsHashBI": "biHash-2base",
        "CityHash": "CityHash",
        "MurmurHash": "MurmurHash",
        "xxHash": "xxHash",
        "RabinKarp": "Rabin-Karp",
    }

    col_order = [
        "biHash-CG", "biHash-CA", "biHash-CC", "biHash-CT",
        "biHash-3base-CT", "biHash-3base-GA", "biHash-2base",
        "CityHash", "MurmurHash", "xxHash", "Rabin-Karp",
    ]

    data = []
    for filename in sorted(os.listdir(args.input_dir)):
        match = pattern.match(filename)
        if not match:
            continue
        algo_raw, k_str = match.group(1), match.group(2)
        ram_mb = parse_ram_from_log(os.path.join(args.input_dir, filename))
        data.append({
            "Algorithm": name_map.get(algo_raw, algo_raw),
            "k": int(k_str),
            "RAM_MB": ram_mb,
        })

    if not data:
        print(f"No ramTest*k*h1.log files found in {args.input_dir}")
        return

    df = pd.DataFrame(data)
    pivot_df = df.pivot(index="k", columns="Algorithm", values="RAM_MB").sort_index()
    ordered_cols = [c for c in col_order if c in pivot_df.columns] + [
        c for c in pivot_df.columns if c not in col_order
    ]
    pivot_df = pivot_df[ordered_cols]
    pivot_df.to_csv(args.output, sep="\t", float_format="%.2f")
    print(pivot_df)


if __name__ == "__main__":
    main()
