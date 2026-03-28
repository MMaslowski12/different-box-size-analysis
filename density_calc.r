# Overlay density profiles for multiple box sizes + middle density vs box size.
library(ggplot2)

# Project dir: BOX_TEST_ROOT from run_pipeline.sh (spaces-safe); else Rscript --file=...
set_proj_wd <- function() {
  e <- Sys.getenv("BOX_TEST_ROOT", "")
  if (nzchar(e) && dir.exists(e)) {
    setwd(e)
    return(invisible(TRUE))
  }
  ca <- commandArgs(trailingOnly = FALSE)
  fp <- NA_character_
  fe <- grep("^--file=", ca, value = TRUE)
  if (length(fe)) fp <- sub("^--file=", "", fe[1])
  if (is.na(fp) || !nzchar(fp)) {
    j <- match("--file", ca)
    if (!is.na(j) && j < length(ca)) fp <- ca[j + 1L]
  }
  if (!is.na(fp) && nzchar(fp)) {
    d <- dirname(fp)
    if (dir.exists(d)) setwd(d)
  }
  invisible(TRUE)
}
set_proj_wd()

out_dir <- "box_size_outputs"
files <- sort(Sys.glob(file.path(out_dir, "box_*A.dat")))
if (!length(files)) {
  stop("No dat files in ", out_dir, " — run ./run_box_sizes.sh first (or point out_dir to your folder).")
}

# Load one run; columns x_center, n_oxygens, density, box_A.
read_box_dat <- function(path) {
  box_A <- as.numeric(sub("^box_([0-9]+)A\\.dat$", "\\1", basename(path)))
  d <- read.table(path, header = FALSE, comment.char = "#")
  names(d) <- c("x_center", "n_oxygens", "density")
  d$box_A <- box_A
  d
}

all <- do.call(rbind, lapply(files, read_box_dat))

# Central 50% of distinct box sizes (drop smallest/largest quartile of sizes → fewer curves)
bx_sorted <- sort(unique(all$box_A))
n_sizes <- length(bx_sorted)
n_drop_each <- floor(n_sizes * 0.25)
if (n_drop_each * 2L >= n_sizes) {
  keep_box_A <- bx_sorted
} else {
  keep_box_A <- bx_sorted[(n_drop_each + 1L):(n_sizes - n_drop_each)]
}
all_mid50 <- all[all$box_A %in% keep_box_A, , drop = FALSE]

# Green = smaller box, red = larger box; thinner marks when many sizes
gradient_breaks <- function(bx) {
  bx <- sort(unique(bx))
  if (length(bx) <= 8) bx else seq(min(bx), max(bx), by = 5)
}

make_overlay <- function(dat, x_breaks, subtitle = NULL) {
  p <- ggplot(dat, aes(x = x_center, y = density, color = box_A, group = factor(box_A))) +
    geom_point(size = 1.5, alpha = 0.82) +
    geom_line(linewidth = 0.32, alpha = 0.88) +
    scale_color_gradient(
      low = "#1a9850",
      high = "#d73027",
      name = "Box\n(Å)",
      breaks = gradient_breaks(dat$box_A)
    ) +
    scale_x_continuous(name = "Centro en X (Å)", breaks = x_breaks) +
    scale_y_continuous(name = "Densidad (molec/Å³)") +
    theme_minimal() +
    theme(
      panel.background = element_rect(fill = "#F0F0F0", color = NA),
      plot.background = element_rect(fill = "#F8F8F8", color = NA),
      panel.grid.major = element_line(color = "white", linewidth = 0.5),
      panel.grid.minor = element_line(color = "white", linewidth = 0.3),
      axis.title = element_text(face = "bold", size = 12),
      axis.text = element_text(size = 10),
      legend.position = "right"
    )
  if (!is.null(subtitle)) p <- p + labs(subtitle = subtitle)
  p
}

plot_overlay_full <- make_overlay(all, seq(-50, 50, by = 10), NULL)
plot_overlay_mid50 <- make_overlay(
  all_mid50,
  seq(-50, 50, by = 10),
  sprintf(
    "Solo tamaños centrales: %d–%d Å (%d de %d lados, 50%% central)",
    min(keep_box_A), max(keep_box_A), length(keep_box_A), n_sizes
  )
)

# Row nearest x_center == 0 per box (middle plateau sample)
mid <- do.call(rbind, lapply(split(all, all$box_A), function(df) {
  df[which.min(abs(df$x_center)), , drop = FALSE]
}))

plot_middle <- ggplot(mid, aes(x = box_A, y = density)) +
  geom_point(color = "#2E86AB", size = 3.5, alpha = 0.9) +
  geom_line(color = "#2E86AB", linewidth = 0.6, alpha = 0.7) +
  scale_x_continuous(name = "Box side (Å)", breaks = pretty(mid$box_A, n = 8)) +
  scale_y_continuous(
    name = "Densidad en centro (molec/Å³)",
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.06))
  ) +
  theme_minimal() +
  theme(
    panel.background = element_rect(fill = "#F0F0F0", color = NA),
    plot.background = element_rect(fill = "#F8F8F8", color = NA),
    panel.grid.major = element_line(color = "white", linewidth = 0.5),
    axis.title = element_text(face = "bold", size = 12)
  )

med_center <- median(mid$density)
mid$pct_of_median <- 100 * mid$density / med_center

plot_middle_pct <- ggplot(mid, aes(x = box_A, y = pct_of_median)) +
  geom_hline(yintercept = 100, linetype = "dashed", color = "#666666", linewidth = 0.4) +
  geom_point(color = "#2E86AB", size = 3.5, alpha = 0.9) +
  geom_line(color = "#2E86AB", linewidth = 0.6, alpha = 0.7) +
  scale_x_continuous(name = "Box side (Å)", breaks = pretty(mid$box_A, n = 8)) +
  scale_y_continuous(name = "% densidad centro (mediana = 100%)") +
  labs(subtitle = sprintf("Mediana baseline = %.6f molec/Å³", med_center)) +
  theme_minimal() +
  theme(
    panel.background = element_rect(fill = "#F0F0F0", color = NA),
    plot.background = element_rect(fill = "#F8F8F8", color = NA),
    panel.grid.major = element_line(color = "white", linewidth = 0.5),
    axis.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(size = 10, color = "#555555")
  )

ggsave("density_overlay_full.png", plot_overlay_full, width = 9, height = 5, dpi = 150, bg = "white")
ggsave("density_overlay_mid50.png", plot_overlay_mid50, width = 9, height = 5.2, dpi = 150, bg = "white")
ggsave("density_middle.png", plot_middle, width = 7, height = 5, dpi = 150, bg = "white")
ggsave("density_middle_pct.png", plot_middle_pct, width = 7, height = 5, dpi = 150, bg = "white")
