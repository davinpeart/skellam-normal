# ---------------------------------------------------------------------------
# Site palette for bayesplot + ggplot. Source this at the top of the PPC script.
# Slate family, lightest -> darkest, matching davinpeart.github.io tokens.
# ---------------------------------------------------------------------------

library(bayesplot)
library(ggplot2)

slate <- c(s1 = "#EEF2F5", s2 = "#C6D4DE", s3 = "#94AEC0",
           s4 = "#5E86A0", s5 = "#345C77", s6 = "#1E3A4C")
brick <- "#A8423A"          # chrome only — never inside a plot
ink   <- "#14171A"
muted <- "#6B727C"
line  <- "#E4E7EA"

# bayesplot expects six values: light, light_highlight, mid, mid_highlight,
# dark, dark_highlight.
#
# Shifted one step darker than the raw slate ramp: slate-1 (#EEF2F5) is nearly
# white and ppc_bars uses `light` for the observed-data bars, which left the
# reference the faintest thing on the plot. Starting at slate-2 keeps y clearly
# present without competing with the y_rep points.
ppc_scheme <- c(slate[["s2"]], slate[["s3"]], slate[["s4"]],
                slate[["s5"]], slate[["s6"]], "#14252F")
color_scheme_set(ppc_scheme)

# quiet theme consistent with the site's document register
theme_site <- function(base_size = 11) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = line, linewidth = 0.3),
      axis.text        = element_text(colour = muted, size = base_size - 2),
      axis.title       = element_text(colour = ink,   size = base_size - 1),
      strip.text       = element_text(colour = ink,   size = base_size - 1, hjust = 0),
      legend.text      = element_text(colour = muted, size = base_size - 2),
      legend.title     = element_blank(),
      plot.title       = element_text(colour = ink, size = base_size + 1, hjust = 0),
      plot.background  = element_rect(fill = "white", colour = NA),
      panel.background = element_rect(fill = "white", colour = NA)
    )
}
bayesplot_theme_set(theme_site())

# ---------------------------------------------------------------------------
# Gaussian y_rep -> integer probabilities by continuity correction.
# P(Y = k) = Phi((k + 0.5 - mu)/sigma) - Phi((k - 0.5 - mu)/sigma)
# Draw-wise: round each replicate to the nearest integer, which is the same
# operation applied to samples rather than to the density.
# ---------------------------------------------------------------------------
discretize_yrep <- function(yrep) round(yrep)
