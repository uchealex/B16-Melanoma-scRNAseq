# Plotting helpers for the B16 melanoma scRNA-seq project.

save_plot <- function(plot_object, filename, width = 8, height = 6, dpi = 180) {
  ggplot2::ggsave(
    filename = filename,
    plot = plot_object,
    width = width,
    height = height,
    dpi = dpi
  )
}
