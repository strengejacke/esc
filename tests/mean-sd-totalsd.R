library(esc)

set.seed(1)
g1 <- rnorm(50, 7, 2)
g2 <- rnorm(60, 9, 3)
pooled <- sqrt((49 * var(g1) + 59 * var(g2)) / 108)
expected <- (mean(g1) - mean(g2)) / pooled

# the pooled sd is recovered exactly from the full sample sd
res <- esc_mean_sd(
  grp1m = mean(g1), grp1n = 50, grp2m = mean(g2), grp2n = 60,
  totalsd = sd(c(g1, g2))
)
stopifnot(isTRUE(all.equal(res$es, expected, tolerance = 1e-12)))

# a missing totalsd falls back to the group standard deviations
by_group <- esc_mean_sd(
  grp1m = 7, grp1sd = 2, grp1n = 50, grp2m = 9, grp2sd = 3, grp2n = 60
)
with_na <- esc_mean_sd(
  grp1m = 7, grp1sd = 2, grp1n = 50, grp2m = 9, grp2sd = 3, grp2n = 60,
  totalsd = NA
)
stopifnot(isTRUE(all.equal(with_na$es, by_group$es, tolerance = 1e-12)))
