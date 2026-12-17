#!/usr/bin/env Rscript

suppressWarnings(suppressMessages({
  library(ggplot2)
  library(cowplot)
}))

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
  }
  getwd()
}

repo_dir <- get_script_dir()
cli_args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(cli_args) >= 1) cli_args[1] else file.path(repo_dir, "data", "normalized_hashes")
output_dir <- file.path(repo_dir, "figures")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

make_hist_plot <- function(filepath, nbins = 1000) {
  if (!file.exists(filepath)) {
    stop("Input file not found: ", filepath)
  }

  values <- scan(filepath, quiet = TRUE)
  breaks <- seq(0, 1, length.out = nbins + 1)
  h <- hist(values, breaks = breaks, right = FALSE, include.lowest = TRUE, plot = FALSE)

  df_bins <- data.frame(bin_mid = h$mids, counts = h$counts)
  expected <- length(values) / nbins
  avg_count <- mean(df_bins$counts)
  pop_sd <- sqrt(mean((df_bins$counts - avg_count)^2))

  cat(sprintf("%s: mean=%.2f, sd=%.2f\n", basename(filepath), avg_count, pop_sd))

  ggplot(df_bins, aes(x = bin_mid, y = counts)) +
    geom_col(width = 1 / nbins, fill = "skyblue", color = NA) +
    geom_hline(yintercept = expected, color = "red", linetype = "dashed", linewidth = 0.7) +
    scale_x_continuous(breaks = c(0, 0.25, 0.50, 0.75, 1.00), labels = c("0.00", "0.25", "0.50", "0.75", "1.00")) +
    scale_y_continuous(breaks = c(0, 300, 600, 900), limits = c(0, 1160)) +
    labs(x = "Normalized Hash Values", y = "Count") +
    theme_bw(base_size = 11) +
    theme(
      axis.title = element_text(face = "bold"),
      axis.text = element_text(color = "black"),
      panel.grid.minor = element_blank()
    )
}

dinuc_files <- c(
  CG = "bihash_normalized_hash_CG.txt",
  CA = "bihash_normalized_hash_CA.txt",
  CC = "bihash_normalized_hash_CC.txt",
  CT = "bihash_normalized_hash_CT.txt"
)

dinuc_plots <- lapply(dinuc_files, function(f) make_hist_plot(file.path(data_dir, f)))

fig3 <- plot_grid(
  plotlist = dinuc_plots,
  ncol = 2,
  labels = c("A", "B", "C", "D"),
  label_size = 13,
  label_fontface = "bold",
  align = "hv"
)

w_in <- 190 / 25.4
h_in <- 165 / 25.4

ggsave(file.path(output_dir, "bihash_dinucleotide_hist.pdf"), fig3, device = cairo_pdf, width = w_in, height = h_in, units = "in", dpi = 300)
ggsave(file.path(output_dir, "bihash_fig3.pdf"), fig3, device = cairo_pdf, width = w_in, height = h_in, units = "in", dpi = 300)
ggsave(file.path(output_dir, "bihash_dinucleotide_hist.png"), fig3, width = w_in, height = h_in, units = "in", dpi = 300)
