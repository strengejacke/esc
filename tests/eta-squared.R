library(esc)

# eta squared of two groups with equal size is the squared point-biserial r
# (Cohen 1988: f^2 = eta^2 / (1 - eta^2) and f = d / 2).
d <- c(0.2, 0.5, 1, 2)
stopifnot(isTRUE(all.equal(eta_squared(d = d), d^2 / (d^2 + 4), tolerance = 1e-12)))
stopifnot(isTRUE(all.equal(eta_squared(d = d), pearsons_r(d = d)^2, tolerance = 1e-12)))
stopifnot(isTRUE(all.equal(eta_squared(f = d / 2), eta_squared(d = d), tolerance = 1e-12)))

# the conversion is invertible
stopifnot(isTRUE(all.equal(cohens_d(eta = eta_squared(d = d)), d, tolerance = 1e-12)))

# confidence limits are on the eta squared scale and enclose the estimate
res <- convert_d2etasq(d = 0.7, se = 0.5, grp1n = 70, grp2n = 80)
stopifnot(res$ci.lo < res$es, res$es < res$ci.hi)
stopifnot(isTRUE(all.equal(res$ci.lo, res$es - qnorm(.975) * res$se, tolerance = 1e-12)))
stopifnot(isTRUE(all.equal(res$ci.hi, res$es + qnorm(.975) * res$se, tolerance = 1e-12)))
