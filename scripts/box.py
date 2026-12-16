import argparse
import math
import os
import matplotlib.pyplot as plt
import numpy as np
import scipy.stats as stats


def plot_qq(data, ax, label_name, show_x_label=True, show_y_label=True):
    stats.probplot(data, plot=ax)
    lines = ax.get_lines()
    if lines:
        lines[0].set_rasterized(True)
    ax.set_title("", weight="bold", fontsize=14)
    ax.set_xlabel("Theoretical Quantiles" if show_x_label else "", weight="bold", fontsize=10)
    ax.set_ylabel(f"Sample Quantiles {label_name}" if show_y_label else "", weight="bold", fontsize=10)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", default=os.path.join("data", "normalized_hashes"))
    parser.add_argument("--output-pdf", default=os.path.join("figures", "bihash_normality_qq_plots.pdf"))
    parser.add_argument("--n-test", type=int, default=1000)
    args = parser.parse_args()

    file_mapping = [
        ("bihash_normalized_hash_CG.txt", "Dinucleotide-CG"),
        ("bihash_normalized_hash_CA.txt", "Dinucleotide-CA"),
        ("bihash_normalized_hash_CC.txt", "Dinucleotide-CC"),
        ("bihash_normalized_hash_CT.txt", "Dinucleotide-CT"),
        ("bihash_normalized_hash_3base_CT.txt", "3-base (C-to-T)"),
        ("bihash_normalized_hash_3base_GA.txt", "3-base (G-to-A)"),
        ("bihash_normalized_hash_2base.txt", "2-base"),
    ]

    fig, axs = plt.subplots(2, len(file_mapping), figsize=(24, 8))
    any_loaded = False

    for idx, (filename, title) in enumerate(file_mapping):
        file_path = os.path.join(args.input_dir, filename)
        if not os.path.exists(file_path):
            print(f"Skipping {file_path}: not found")
            continue

        any_loaded = True
        with open(file_path, "r", encoding="utf-8") as f:
            hash_values = [float(line.strip()) for line in f if line.strip()]

        z0, z1 = [], []
        for i in range(0, len(hash_values) - 1, 2):
            u1 = max(hash_values[i], 1e-10)
            u2 = hash_values[i + 1]
            r = math.sqrt(-2.0 * math.log(u1))
            theta = 2.0 * math.pi * u2
            z0.append(r * math.cos(theta))
            z1.append(r * math.sin(theta))

        z0_arr = np.array(z0)
        z1_arr = np.array(z1)

        n_test = min(args.n_test, len(z0_arr))
        z0_sub = z0_arr[:n_test]
        z1_sub = z1_arr[:n_test]

        d_z0, p_ks = stats.kstest(z0_arr, "norm")
        w_z0, p_sw0 = stats.shapiro(z0_sub)
        w_z1, p_sw1 = stats.shapiro(z1_sub)
        corr_coef, _ = stats.pearsonr(z0_sub, z1_sub)
        se_corr = math.sqrt((1.0 - corr_coef**2) / (n_test - 2))

        print(f"[{title}]")
        print(f"  KS (full Z0): D={d_z0:.5f}, p={p_ks:.4f}")
        print(f"  Shapiro-Wilk (n={n_test}): Z0 W={w_z0:.4f} (p={p_sw0:.4f}), Z1 W={w_z1:.4f} (p={p_sw1:.4f})")
        print(f"  Pearson (n={n_test}): r={corr_coef:.5f} +/- {se_corr:.5f}")

        show_y_label = idx == 0
        plot_qq(z0_arr, axs[0, idx], "Z\u2080", False, show_y_label)
        plot_qq(z1_arr, axs[1, idx], "Z\u2081", True, show_y_label)
        axs[0, idx].set_title(title, weight="bold", fontsize=12)

    if any_loaded:
        out_dir = os.path.dirname(args.output_pdf)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        plt.tight_layout()
        plt.savefig(args.output_pdf, dpi=300, bbox_inches="tight")


if __name__ == "__main__":
    main()
