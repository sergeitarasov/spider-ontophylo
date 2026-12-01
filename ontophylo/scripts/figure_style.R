# Shared, readable typography for the input audit.
library(ggplot2)
figure_font <- "Arial"
font_match <- systemfonts::match_fonts(figure_font)
stopifnot(grepl("Arial", font_match$path, ignore.case = TRUE))
figure_text_mm <- 9 / ggplot2::.pt
cell_colours <- c("Scored" = "#0072B2", "Missing (?)" = "#E69F00",
                  "Gap / inapplicable (-)" = "#A6A6A6")

theme_audit <- function() {
  theme_classic(base_family = figure_font, base_size = 10) +
    theme(axis.text = element_text(size = 9, colour = "#222222"),
          axis.title = element_text(size = 10),
          legend.text = element_text(size = 9), legend.title = element_blank(),
          strip.text = element_text(size = 10),
          strip.background = element_blank(),
          plot.margin = margin(5, 7, 5, 5, unit = "mm"))
}

save_audit_figure <- function(plot, filename, width_mm, height_mm) {
  ggsave(filename, plot, device = cairo_pdf, family = figure_font,
         width = width_mm, height = height_mm, units = "mm", bg = "white")
  ggsave(sub("[.]pdf$", ".png", filename), plot, device = png, type = "cairo",
         width = width_mm, height = height_mm, units = "mm", dpi = 180, bg = "white")
}
