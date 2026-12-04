library(esc)

messages <- character()
actual <- withCallingHandlers(
  pearsons_r(d = 1, or = 2),
  warning = function(condition) {
    messages <<- c(messages, conditionMessage(condition))
    invokeRestart("muffleWarning")
  }
)
stopifnot(
  identical(messages, "Supply only one effect size argument."),
  identical(actual, pearsons_r(or = 2))
)

local({
  options(warn = 2)
  stopifnot(identical(pearsons_r(d = c(0, 1)), c(0, pearsons_r(d = 1))))
})
