library(esc)

# The standard deviation is the standard error multiplied by sqrt(n).
from_se <- esc_mean_se(
  grp1m = 7, grp1se = 1.5, grp1n = 50,
  grp2m = 9, grp2se = 1.8, grp2n = 60
)
from_sd <- esc_mean_sd(
  grp1m = 7, grp1sd = 1.5 * sqrt(50), grp1n = 50,
  grp2m = 9, grp2sd = 1.8 * sqrt(60), grp2n = 60
)
stopifnot(isTRUE(all.equal(from_se$es, from_sd$es, tolerance = 1e-12)))
stopifnot(isTRUE(all.equal(from_se$var, from_sd$var, tolerance = 1e-12)))

within_se <- esc_mean_se(
  grp1m = 7, grp1se = 1.5, grp1n = 50,
  grp2m = 9, grp2se = 1.8, grp2n = 60, r = .5
)
within_sd <- esc_mean_sd(
  grp1m = 7, grp1sd = 1.5 * sqrt(50), grp1n = 50,
  grp2m = 9, grp2sd = 1.8 * sqrt(60), grp2n = 60, r = .5
)
stopifnot(isTRUE(all.equal(within_se$es, within_sd$es, tolerance = 1e-12)))
