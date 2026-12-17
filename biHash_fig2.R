#!/usr/bin/env Rscript

suppressWarnings(suppressMessages({
  library(ggplot2)
  library(readr)
  library(ggmagnify)
  library(dplyr)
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
input_tsv <- file.path(repo_dir, "kResults.tsv")
output_dir <- file.path(repo_dir, "figures")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

if (!file.exists(input_tsv)) {
  stop("Input file not found: ", input_tsv)
}

alg_colors <- c(
  "biHash-CA"  = "#009E73",
  "biHash-CC"  = "#56B4E9",
  "biHash-CG"  = "#E69F00",
  "biHash-CT"  = "#332288",
  "CityHash"   = "#D55E00",
  "MurmurHash" = "#0072B2",
  "Rabin-Karp" = "#CC79A7",
  "xxHash"     = "#222222"
)

dinuc_variants <- c("biHash-CA", "biHash-CC", "biHash-CG", "biHash-CT")
comparators <- c("CityHash", "MurmurHash", "Rabin-Karp", "xxHash")

df <- read_delim(
  input_tsv,
  delim = "\t",
  col_names = c("algorithm", "cpu_time_s", "k"),
  col_types = cols(
    algorithm = col_character(),
    cpu_time_s = col_double(),
    k = col_double()
  ),
  trim_ws = TRUE
) %>%
  filter(algorithm %in% c(dinuc_variants, comparators)) %>%
  mutate(algorithm = factor(algorithm, levels = c(dinuc_variants, comparators)))

pd <- position_dodge(width = 0.5)
zoom_area <- c(xmin = 240, xmax = 250, ymin = 0, ymax = 3.5)
zoom_placement <- c(xmin = 25, xmax = 110, ymin = 4.5, ymax = 11.5)

p <- ggplot(df, aes(x = k, y = cpu_time_s, color = algorithm, group = algorithm)) +
  geom_line(linewidth = 0.9, position = pd) +
  geom_point(size = 1.6, position = pd) +
  scale_color_manual(values = alg_colors, drop = TRUE) +
  scale_y_continuous(breaks = c(0, 10, 20, 30), labels = c("0", "10", "20", "30")) +
  expand_limits(y = c(0, 30)) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.98, 0.98),
    legend.justification = c("right", "top"),
    legend.background = element_rect(fill = alpha("white", 0.92), color = "grey80", linewidth = 0.3),
    legend.margin = margin(4, 6, 4, 6),
    legend.key.width = unit(1.5, "lines"),
    legend.key.height = unit(0.75, "lines"),
    axis.title = element_text(face = "bold", size = 14),
    axis.text = element_text(size = 12, color = "black"),
    legend.title = element_text(face = "bold", size = 10.5),
    legend.text = element_text(size = 9.5),
    panel.grid.minor = element_blank()
  ) +
  labs(x = expression(bolditalic(k)), y = "CPU Time (s)", color = "Algorithm") +
  geom_magnify(from = zoom_area, to = zoom_placement, shadow = FALSE, linewidth = 0.4, proj.linetype = "dashed")

w_in <- 190 / 25.4
h_in <- 150 / 25.4

ggsave(file.path(output_dir, "bihash_dinucleotide_runtime.pdf"), p, device = cairo_pdf, width = w_in, height = h_in, units = "in", dpi = 300)
ggsave(file.path(output_dir, "bihash_fig2.pdf"), p, device = cairo_pdf, width = w_in, height = h_in, units = "in", dpi = 300)
ggsave(file.path(output_dir, "bihash_dinucleotide_runtime.png"), p, width = w_in, height = h_in, units = "in", dpi = 300)
