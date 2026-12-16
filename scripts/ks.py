import argparse
import os
import numpy as np
from scipy import stats


def perform_ks_test(input_dir):
    files = [
        ("bihash_normalized_hash_CG.txt", "Dinucleotide-CG"),
        ("bihash_normalized_hash_CA.txt", "Dinucleotide-CA"),
        ("bihash_normalized_hash_CC.txt", "Dinucleotide-CC"),
        ("bihash_normalized_hash_CT.txt", "Dinucleotide-CT"),
        ("bihash_normalized_hash_3base_CT.txt", "3-base (C-to-T)"),
        ("bihash_normalized_hash_3base_GA.txt", "3-base (G-to-A)"),
        ("bihash_normalized_hash_2base.txt", "2-base"),
    ]

    print(f"{'Module':<20} | {'File Name':<38} | {'K-S Statistic':<13} | {'P-Value':<10}")
    print("-" * 90)

    for filename, label in files:
        file_path = os.path.join(input_dir, filename)
        if not os.path.exists(file_path):
            print(f"{label:<20} | {filename:<38} | not found")
            continue

        data = np.loadtxt(file_path)
        d_stat, p_val = stats.kstest(data, "uniform")
        print(f"{label:<20} | {filename:<38} | {d_stat:<13.5f} | {p_val:<10.4f}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", default=os.path.join("data", "normalized_hashes"))
    args = parser.parse_args()
    perform_ks_test(args.input_dir)


if __name__ == "__main__":
    main()
