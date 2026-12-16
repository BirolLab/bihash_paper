import argparse
import math
import scipy.stats as stats


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("input", help="normalized hash values file")
    parser.add_argument("bin", type=int, nargs="?", default=1000, help="expected count per bin")
    args = parser.parse_args()

    num_bins = 1000
    bins = [0] * num_bins
    hash_values = []

    with open(args.input, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            val = float(line)
            bin_idx = math.floor(val * 1_000_000 / args.bin)
            if bin_idx >= num_bins:
                bin_idx = num_bins - 1
            bins[bin_idx] += 1
            hash_values.append(val)

    avg = sum(bins) / len(bins)
    std = (sum((x - avg) ** 2 for x in bins) / len(bins)) ** 0.5

    print(f"Average: {avg}")
    print(f"Standard deviation: {std}")
    print(f"KS test: {stats.kstest(hash_values, 'uniform')}")


if __name__ == "__main__":
    main()
