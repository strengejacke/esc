library(esc)

# The pre-test and post-test means are equal in the first group.
inputs <- list(
  pre1mean = 3.52, pre1sd = 0.56, post1mean = 3.52, post1sd = 0.65, grp1n = 34,
  pre2mean = 3.5, pre2sd = 0.61, post2mean = 3.81, post2sd = 0.67, grp2n = 40,
  es.type = "g"
)
default <- do.call(esc_mean_gain, inputs)
stopifnot(is.finite(default$var), default$var > 0, is.finite(default$se))

explicit <- do.call(esc_mean_gain, c(inputs, list(grp1r = 0.5, grp2r = 0.5)))
unspecified <- do.call(esc_mean_gain, c(inputs, list(grp1r = NA, grp2r = NULL)))
stopifnot(identical(default, explicit), identical(default, unspecified))

mixed <- do.call(esc_mean_gain, c(inputs, list(grp2r = 0.7)))
both <- do.call(esc_mean_gain, c(inputs, list(grp1r = 0.5, grp2r = 0.7)))
stopifnot(identical(mixed, both), identical(default$es, mixed$es), mixed$var < default$var)

# Gain standard deviations still require corresponding correlations.
gain_inputs <- list(gain1mean = 1.5, gain1sd = 1, grp1n = 40, gain2mean = 0.7, gain2sd = 0.8, grp2n = 50)
gain_only <- suppressWarnings(do.call(esc_mean_gain, gain_inputs))
gain_with_correlations <- do.call(esc_mean_gain, c(gain_inputs, list(grp1r = 0.5, grp2r = 0.5)))
stopifnot(is.na(gain_only$var), is.finite(gain_with_correlations$var))
