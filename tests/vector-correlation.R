library(esc)

coef <- c(-0.3, 0.5, 0.6)
sdy <- c(2, 3, 4)
grp1n <- c(25, 30, 40)
grp2n <- c(20, 37, 45)
study <- c("a", "b", "c")

for (convert in list(esc_B, esc_beta)) {
  actual <- convert(coef, sdy, grp1n, grp2n, es.type = "r", study = study)
  expected <- lapply(seq_along(coef), function(i) {
    convert(coef[i], sdy[i], grp1n[i], grp2n[i], es.type = "r", study = study[i])
  })
  stopifnot(isTRUE(all.equal(
    as.data.frame(actual),
    do.call(rbind, lapply(expected, as.data.frame))
  )))
}

se <- c(0.2, NA, 0.3)
v <- c(100, 0.09, NA)
actual <- convert_d2r(coef, se = se, v = v, grp1n = grp1n, grp2n = grp2n, study = study)
expected <- lapply(seq_along(coef), function(i) {
  convert_d2r(coef[i], se = se[i], v = v[i], grp1n = grp1n[i], grp2n = grp2n[i], study = study[i])
})
stopifnot(isTRUE(all.equal(as.data.frame(actual), do.call(rbind, lapply(expected, as.data.frame)))))

partial <- convert_d2r(coef, v = c(0.04, NA, 0.09), grp1n = grp1n, grp2n = grp2n)
stopifnot(length(partial$es) == 3L, is.na(partial$var[2]), is.finite(partial$es[2]))

recycled <- convert_d2r(coef, se = se, v = 0.09, grp1n = grp1n, grp2n = grp2n, study = study)
stopifnot(isTRUE(all.equal(recycled, actual)))

se_only <- convert_d2r(d = 0.3, se = 0.2, grp1n = 25, grp2n = 20)
variance_ignored <- convert_d2r(d = 0.3, se = 0.2, v = stop("unused variance"), grp1n = 25, grp2n = 20)
stopifnot(identical(se_only, variance_ignored))
