library(ggplot2)
library(readr)
library(ggmagnify) # remotes::install_github("hughjonesd/ggmagnify")
library(dplyr)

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
  "biHash-CA"    = "#009E73",
  "biHash-CC"    = "#56B4E9",
  "biHash-CG"    = "#E69F00",
  "biHash-CT"    = "#332288",
  "biHash-3base" = "#009E73",
  "biHash-2base" = "#009E73",
  "CityHash"     = "#D55E00",
  "MurmurHash"   = "#0072B2",
  "Rabin-Karp"   = "#CC79A7",
  "xxHash"       = "#222222"
)

create_pub_magnified_plot <- function(data, zoom_from, zoom_to) {
  pd <- position_dodge(width = 0.5)

  p <- ggplot(data, aes(x = k, y = cpu_time_s, color = algorithm, group = algorithm)) +
    geom_line(linewidth = 0.9, position = pd) +
    geom_point(size = 1.6, position = pd) +
    scale_color_manual(values = alg_colors, drop = TRUE) +
    scale_y_continuous(
      breaks = c(0, 10, 20, 30),
      labels = c("0", "10", "20", "30")
    ) +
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
      plot.title = element_text(face = "bold", size = 14),
      axis.title = element_text(face = "bold", size = 14),
      axis.text = element_text(size = 12, color = "black"),
      legend.title = element_text(face = "bold", size = 10.5),
      legend.text = element_text(size = 9.5),
      panel.grid.minor = element_blank()
    ) +
    labs(
      x = expression(bolditalic(k)),
      y = "CPU Time (s)",
      color = "Algorithm"
    )

  p + geom_magnify(
    from = zoom_from,
    to = zoom_to,
    shadow = FALSE,
    linewidth = 0.4,
    proj.linetype = "dashed"
  )
}

df_all <- read_delim(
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
  mutate(algorithm = case_when(
    algorithm == "biHash-3base-CT" ~ "biHash-3base",
    TRUE                           ~ algorithm
  ))

dinuc_variants <- c("biHash-CA", "biHash-CC", "biHash-CG", "biHash-CT")
comparators <- c("CityHash", "MurmurHash", "Rabin-Karp", "xxHash")

df_dinuc <- df_all %>%
  filter(algorithm %in% c(dinuc_variants, comparators)) %>%
  mutate(algorithm = factor(algorithm, levels = c(dinuc_variants, comparators)))

df_3base <- df_all %>%
  filter(algorithm %in% c("biHash-3base", comparators)) %>%
  mutate(algorithm = factor(algorithm, levels = c("biHash-3base", comparators)))

df_2base <- df_all %>%
  filter(algorithm %in% c("biHash-2base", comparators)) %>%
  mutate(algorithm = factor(algorithm, levels = c("biHash-2base", comparators)))

zoom_area      <- c(xmin = 240, xmax = 250, ymin = 0, ymax = 3.5)
zoom_placement <- c(xmin = 25,  xmax = 110, ymin = 4.5, ymax = 11.5)

p_dinuc <- create_pub_magnified_plot(df_dinuc, zoom_area, zoom_placement)
p_3base <- create_pub_magnified_plot(df_3base, zoom_area, zoom_placement)
p_2base <- create_pub_magnified_plot(df_2base, zoom_area, zoom_placement)

fig_width_in  <- 190 / 25.4
fig_height_in <- 150 / 25.4

save_pub_figure <- function(plot_obj, stem) {
  ggsave(
    filename = file.path(output_dir, paste0(stem, ".pdf")),
    plot = plot_obj,
    device = cairo_pdf,
    width = fig_width_in,
    height = fig_height_in,
    units = "in",
    dpi = 300
  )

  ggsave(
    filename = file.path(output_dir, paste0(stem, ".png")),
    plot = plot_obj,
    width = fig_width_in,
    height = fig_height_in,
    units = "in",
    dpi = 300,
    type = "cairo"
  )
}

save_pub_figure(p_dinuc, "bihash_dinucleotide_runtime")
save_pub_figure(p_3base, "bihash_3base_runtime")
save_pub_figure(p_2base, "bihash_2base_runtime")
