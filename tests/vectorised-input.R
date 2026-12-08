library(esc)

# Vectors of studies, as taken from a data frame, return one result per study.
one <- esc_mean_gain(
  pre1mean = 1, pre1sd = 1, post1mean = 2, post1sd = 1, grp1n = 20,
  pre2mean = 1, pre2sd = 1, post2mean = 1, post2sd = 1, grp2n = 20
)
two <- esc_mean_gain(
  pre1mean = c(1, 1), pre1sd = c(1, 1), post1mean = c(2, 2), post1sd = c(1, 1),
  grp1n = c(20, 20), pre2mean = c(1, 1), pre2sd = c(1, 1),
  post2mean = c(1, 1), post2sd = c(1, 1), grp2n = c(20, 20)
)
stopifnot(length(two$es) == 2, all.equal(two$es, rep(one$es, 2)))

t_one <- esc_t(t = 2, totaln = 40)
t_two <- esc_t(t = c(2, 2), totaln = c(40, 40))
stopifnot(length(t_two$es) == 2, all.equal(t_two$es, rep(t_one$es, 2)))

rpb <- esc_rpb(r = c(0.2, 0.3), grp1n = c(20, 20), grp2n = c(20, 25))
stopifnot(length(rpb$es) == 2)

chi <- esc_chisq(chisq = c(2, 3), totaln = c(40, 50))
stopifnot(length(chi$es) == 2)

# Total standard deviation, including the negative variance fallback.
tot <- esc_mean_sd(
  grp1m = c(1, 5), grp1n = c(20, 20), grp2m = c(1, 3), grp2n = c(20, 20),
  totalsd = c(2, 0.1)
)
stopifnot(length(tot$es) == 2)

# Conversions to other effect size types, as in esc_2x2() and esc_bin_prop().
for (type in c("or", "logit", "f", "eta", "cox.or")) {
  vec <- esc_t(t = c(2, 3), totaln = c(40, 50), es.type = type)
  one <- esc_t(t = 3, totaln = 50, es.type = type)
  stopifnot(length(vec$es) == 2, isTRUE(all.equal(unname(vec$es[2]), unname(one$es))))
}

x2 <- esc_2x2(grp1yes = c(30, 20), grp1no = c(50, 40), grp2yes = c(40, 30), grp2no = c(45, 50))
stopifnot(length(x2$es) == 2)

bp <- esc_bin_prop(prop1event = c(0.3, 0.4), grp1n = c(50, 60), prop2event = c(0.5, 0.3), grp2n = c(60, 50))
stopifnot(length(bp$es) == 2)
