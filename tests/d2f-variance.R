library(esc)

# f = d / 2, so Var(f) = Var(d) / 4
res <- convert_d2f(d = 0.2, se = 0.1, totaln = 50)
stopifnot(isTRUE(all.equal(res$es, 0.1, tolerance = 1e-12)))
stopifnot(isTRUE(all.equal(res$var, 0.01 / 4, tolerance = 1e-12)))
stopifnot(isTRUE(all.equal(res$se, 0.05, tolerance = 1e-12)))
stopifnot(isTRUE(all.equal(res$ci.hi - res$ci.lo, 2 * qnorm(.975) * 0.05, tolerance = 1e-12)))

# variance and standard error input agree
res_v <- convert_d2f(d = 0.2, v = 0.01, totaln = 50)
stopifnot(isTRUE(all.equal(res_v$se, res$se, tolerance = 1e-12)))

# esc_*() with es.type = "f" and the odds ratio conversion use the same scale
d <- esc_t(t = 2.5, grp1n = 50, grp2n = 60)
f <- esc_t(t = 2.5, grp1n = 50, grp2n = 60, es.type = "f")
stopifnot(isTRUE(all.equal(f$var, d$var / 4, tolerance = 1e-12)))

or <- convert_d2or(0.7, se = 0.5)
via_or <- convert_or2d(or$es, se = or$se, es.type = "d")
via_or_f <- convert_or2d(or$es, se = or$se, es.type = "f")
stopifnot(isTRUE(all.equal(via_or_f$es, via_or$es / 2, tolerance = 1e-12)))
stopifnot(isTRUE(all.equal(via_or_f$var, via_or$var / 4, tolerance = 1e-12)))
