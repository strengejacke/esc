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

# Opt-in gain direction: post-test minus pre-test gives a positive effect
# when the first group increases more than the second (issue #6).
issue <- list(
  pre1mean = 7.56, pre1sd = 3.2, post1mean = 24.65, post1sd = 3.5, grp1n = 20,
  pre2mean = 7.5, pre2sd = 3.5, post2mean = 7.9, post2sd = 3.6, grp2n = 20,
  es.type = "g"
)
old <- do.call(esc_mean_gain, issue)
new <- do.call(esc_mean_gain, c(issue, list(gain.direction = "post-pre")))
stopifnot(old$es < 0, all.equal(new$es, -old$es), all.equal(new$var, old$var))
stopifnot(identical(old, do.call(esc_mean_gain, c(issue, list(gain.direction = "pre-post")))))
swapped <- do.call(esc_mean_gain, list(
  pre1mean = 7.5, pre1sd = 3.5, post1mean = 7.9, post1sd = 3.6, grp1n = 20,
  pre2mean = 7.56, pre2sd = 3.2, post2mean = 24.65, post2sd = 3.5, grp2n = 20,
  es.type = "g", gain.direction = "post-pre"
))
stopifnot(all.equal(swapped$es, -new$es))
# gain scores supplied directly are not changed
direct <- list(gain1mean = 1.5, gain1sd = 1, grp1n = 40, grp1r = .5,
               gain2mean = .7, gain2sd = .8, grp2n = 50, grp2r = .5)
stopifnot(identical(do.call(esc_mean_gain, direct),
                    do.call(esc_mean_gain, c(direct, list(gain.direction = "post-pre")))))
