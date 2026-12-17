#!/usr/bin/env Rscript

suppressWarnings(suppressMessages({
  library(ggplot2)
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

infile <- file.path(data_dir, "bihash_normalized_hash_3base_CT.txt")
if (!file.exists(infile)) {
  stop("Input file not found: ", infile)
}

nbins <- 1000
values <- scan(infile, quiet = TRUE)
breaks <- seq(0, 1, length.out = nbins + 1)
h <- hist(values, breaks = breaks, right = FALSE, include.lowest = TRUE, plot = FALSE)

df_bins <- data.frame(bin_mid = h$mids, counts = h$counts)
expected <- length(values) / nbins
avg_count <- mean(df_bins$counts)
pop_sd <- sqrt(mean((df_bins$counts - avg_count)^2))

cat(sprintf("%s: mean=%.2f, sd=%.2f\n", basename(infile), avg_count, pop_sd))

p <- ggplot(df_bins, aes(x = bin_mid, y = counts)) +
  geom_col(width = 1 / nbins, fill = "skyblue", color = NA) +
  geom_hline(yintercept = expected, color = "red", linetype = "dashed", linewidth = 0.9) +
  scale_x_continuous(breaks = c(0, 0.25, 0.50, 0.75, 1.00), labels = c("0.00", "0.25", "0.50", "0.75", "1.00")) +
  scale_y_continuous(breaks = c(0, 300, 600, 900), limits = c(0, 1160)) +
  labs(x = "Normalized Hash Values", y = "Count") +
  theme_bw(base_size = 14) +
  theme(
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    panel.grid.minor = element_blank()
  )

w_in <- 160 / 25.4
h_in <- 150 / 25.4

ggsave(file.path(output_dir, "bihash_3base_CT_hist.pdf"), p, device = cairo_pdf, width = w_in, height = h_in, units = "in", dpi = 300)
ggsave(file.path(output_dir, "bihash_sup_figS3.pdf"), p, device = cairo_pdf, width = w_in, height = h_in, units = "in", dpi = 300)
ggsave(file.path(output_dir, "bihash_3base_CT_hist.png"), p, width = w_in, height = h_in, units = "in", dpi = 300)
