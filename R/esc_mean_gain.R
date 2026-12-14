#' @title Compute effect size from Mean Gain Scores and Standard Deviations
#' @name esc_mean_gain
#'
#' @description Compute effect size from Mean Gain Scores and Standard
#'   Deviations for pre-post tests.
#'
#' @param pre1mean The mean of the first group at pre-test.
#' @param pre1sd The standard deviation of the first group at pre-test.
#' @param post1mean The mean of the first group at post-test.
#' @param post1sd The standard deviation of the first group at post-test.
#' @param grp1n The sample size of the first group.
#' @param gain1mean The mean gain between pre and post of the first group.
#' @param gain1sd The standard deviation gain between pre and post of the first
#'   group.
#' @param grp1r The (estimated) correlation of pre-post scores for the first
#'   group.
#' @param pre2mean The mean of the second group at pre-test.
#' @param pre2sd The standard deviation of the second group at pre-test.
#' @param post2mean The mean of the second group at post-test.
#' @param post2sd The standard deviation of the second group at post-test.
#' @param grp2n The sample size of the second group.
#' @param gain2mean The mean gain between pre and post of the second group.
#' @param gain2sd The standard deviation gain between pre and post of the second
#'   group.
#' @param grp2r The (estimated) correlation of pre-post scores for the second
#'   group.
#'
#' @param gain.direction Direction of the gain scores that are computed from
#'   pre-test and post-test means. \code{"pre-post"} (default) computes
#'   pre-test minus post-test, as in earlier versions. \code{"post-pre"}
#'   computes post-test minus pre-test, so that a larger increase in the first
#'   group gives a positive effect size. Gain scores given in \code{gain1mean}
#'   and \code{gain2mean} are used unchanged.
#'
#' @inheritParams esc_beta
#' @inheritParams esc_mean_sd
#'
#' @return The effect size \code{es}, the standard error \code{se}, the variance
#'         of the effect size \code{var}, the lower and upper confidence limits
#'         \code{ci.lo} and \code{ci.hi}, the weight factor \code{w} and the
#'         total sample size \code{totaln}.
#'
#' @references Lipsey MW, Wilson DB. 2001. Practical meta-analysis. Thousand Oaks, Calif: Sage Publications
#'             \cr \cr
#'             Wilson DB. 2016. Formulas Used by the "Practical Meta-Analysis Effect Size Calculator". Unpublished manuscript: George Mason University
#'
#' @note If \code{es.type = "r"}, Fisher's transformation for the effect size
#'   \code{r} and their confidence intervals are also returned.
#'
#' @details For this function, either the gain scores of mean and sd
#'   (\code{gain1mean} and \code{gain1sd} for the first group and
#'   \code{gain2mean} and \code{gain2sd} for the second group) must be
#'   specified, or the pre-post values (\code{pre1mean}, \code{post1mean},
#'   \code{pre1sd} and \code{post1sd} and the counterpart arguments for the
#'   second group).
#'   \cr \cr
#'   The contrast is the first group's mean gain minus the second group's mean
#'   gain. When you provide pre-test and post-test means, each gain is computed
#'   as pre-test minus post-test. A larger increase in the first group therefore
#'   gives a negative standardized mean difference. Use pre-test minus post-test
#'   for both groups when supplying mean gains directly to reproduce this sign.
#'   Set \code{gain.direction = "post-pre"} to compute post-test minus pre-test
#'   instead.
#'   \cr \cr
#'   If the pre-post standard deviations are available, no correlation value
#'   is required. Each omitted correlation defaults to \code{0.5}, as in
#'   \href{https://www.campbellcollaboration.org/calculator/d-gain-scores-prepost-sds}{Wilson's calculator}.
#'   Supply \code{grp1r} or \code{grp2r} to use a different correlation for
#'   that group. The correlation affects the estimated variance. When only
#'   the gain-score standard deviation is available for a group, supply its
#'   correlation.
#'
#' @examples
#' # effect size of mean gain scores, with available pre-post values
#' esc_mean_gain(pre1mean = 13.07, pre1sd = 11.95, post1mean = 6.1,
#'               post1sd = 8.33, grp1n = 78, pre2mean = 10.77, pre2sd = 10.73,
#'               post2mean = 8.83, post2sd = 9.67, grp2n = 83)
#'
#' # use a pre-post correlation of .7 for each group
#' esc_mean_gain(pre1mean = 13.07, pre1sd = 11.95, post1mean = 6.1, grp1r = .7,
#'               post1sd = 8.33, grp1n = 78, pre2mean = 10.77, pre2sd = 10.73,
#'               post2mean = 8.83, post2sd = 9.67, grp2n = 83, grp2r = .7)
#'
#' # effect size based on gain scores for mean and sd. note that the
#' # pre-post correlations must be given
#' esc_mean_gain(gain1mean = 1.5, gain1sd = 1, grp1n = 40, grp1r = .5,
#'               gain2mean = .7, gain2sd = .8, grp2n = 50, grp2r = .5)
#'
#' # Compare Hedges' g for the same gain contrast using two pooled SDs.
#' g_both <- esc_mean_gain(
#'   pre1mean = 3.34, pre1sd = 1.76, post1mean = 3.28, post1sd = 2.07,
#'   grp1n = 34,
#'   pre2mean = 3.81, pre2sd = 1.79, post2mean = 8.43, post2sd = 0.83,
#'   grp2n = 34, es.type = "g"
#' )$es
#' gain_contrast <- (3.34 - 3.28) - (3.81 - 8.43)
#' post_sd <- sqrt(mean(c(2.07, 0.83)^2)) # Equal group sizes
#' df <- 34 + 34 - 2
#' g_post <- (1 - 3 / (4 * df - 1)) * gain_contrast / post_sd
#' c(pre_and_post = g_both, post_only = g_post)
#'
#' @section Standardization:
#' For independent groups with pre-test and post-test standard deviations,
#' this function averages the two variances within each group, pools the
#' group variances with weights proportional to their degrees of freedom,
#' and takes the square root. Cohen's \code{d} divides the difference in
#' mean gains by this pooled standard deviation. Hedges' \code{g} applies
#' a small-sample correction.
#'
#' Pooling only post-test variances can give a different standardized
#' estimate for the same mean gain contrast, as the example shows.
#' \href{https://www.campbellcollaboration.org/calculator/equations}{Wilson's formula reference}
#' describes the alternative denominators.
#'
#' @export
esc_mean_gain <- function(pre1mean, pre1sd, post1mean, post1sd, grp1n, gain1mean, gain1sd, grp1r,
                          pre2mean, pre2sd, post2mean, post2sd, grp2n, gain2mean, gain2sd, grp2r, r,
                          es.type = c("d", "g", "or", "logit", "r", "f", "eta", "cox.or", "cox.log"), study = NULL,
                          gain.direction = c("pre-post", "post-pre")) {
  es.type <- match.arg(es.type)
  gain.direction <- match.arg(gain.direction)

  # check if arguments are complete
  if ((missing(gain1mean) || is.null(gain1mean) || anyNA(gain1mean)) &&
      ((missing(pre1mean) || is.null(pre1mean) || anyNA(pre1mean)) ||
       (missing(post1mean) || is.null(post1mean) || anyNA(post1mean)))) {
    warning("Either `pre1mean` and `post1mean` or `gain1mean` must be specified.", call. = F)
    return(esc_generic(es = NA, v = NA, es.type = es.type, grp1n = NA, grp2n = NA, info = NA, study = NA))
  }

  # check if arguments are complete
  if ((missing(gain2mean) || is.null(gain2mean) || anyNA(gain2mean)) &&
      ((missing(pre2mean) || is.null(pre2mean) || anyNA(pre2mean)) ||
       (missing(post2mean) || is.null(post2mean) || anyNA(post2mean)))) {
    warning("Either `pre2mean` and `post2mean` or `gain2mean` must be specified.", call. = F)
    return(esc_generic(es = NA, v = NA, es.type = es.type, grp1n = NA, grp2n = NA, info = NA, study = NA))
  }

  # check if arguments are complete
  if ((missing(gain1sd) || is.null(gain1sd) || anyNA(gain1sd)) &&
      ((missing(pre1sd) || is.null(pre1sd) || anyNA(pre1sd)) ||
       (missing(post1sd) || is.null(post1sd) || anyNA(post1sd)))) {
    warning("Either `pre1sd` and `post1sd` or `gain1sd` must be specified.", call. = F)
    return(esc_generic(es = NA, v = NA, es.type = es.type, grp1n = NA, grp2n = NA, info = NA, study = NA))
  }

  # check if arguments are complete
  if ((missing(gain2sd) || is.null(gain2sd) || anyNA(gain2sd)) &&
      ((missing(pre2sd) || is.null(pre2sd) || anyNA(pre2sd)) ||
       (missing(post2sd) || is.null(post2sd) || anyNA(post2sd)))) {
    warning("Either `pre2sd` and `post2sd` or `gain2sd` must be specified.", call. = F)
    return(esc_generic(es = NA, v = NA, es.type = es.type, grp1n = NA, grp2n = NA, info = NA, study = NA))
  }

  missing_grp1r <- missing(grp1r) || is.null(grp1r) || anyNA(grp1r)
  missing_grp2r <- missing(grp2r) || is.null(grp2r) || anyNA(grp2r)

  if (missing_grp1r &&
      (missing(pre1sd) || is.null(pre1sd) || anyNA(pre1sd) ||
       missing(post1sd) || is.null(post1sd) || anyNA(post1sd))) {
    warning("`grp1r` must be specified.", call. = F)
    return(esc_generic(es = NA, v = NA, es.type = es.type, grp1n = NA, grp2n = NA, info = NA, study = NA))
  }

  if (missing_grp2r &&
      (missing(pre2sd) || is.null(pre2sd) || anyNA(pre2sd) ||
       missing(post2sd) || is.null(post2sd) || anyNA(post2sd))) {
    warning("`grp2r` must be specified.", call. = F)
    return(esc_generic(es = NA, v = NA, es.type = es.type, grp1n = NA, grp2n = NA, info = NA, study = NA))
  }

  # Wilson's calculator assumes a correlation of 0.5 when only marginal SDs are available.
  if (missing_grp1r) grp1r <- 0.5
  if (missing_grp2r) grp2r <- 0.5

  # compute sd for group 1
  if (missing(pre1sd) || missing(post1sd) || is.null(pre1sd) || is.null(post1sd))
    grp1sd <- gain1sd / sqrt(2 * (1 - grp1r))
  else
    grp1sd <- sqrt((pre1sd^2 + post1sd^2) / 2)

  # compute sd for group 2
  if (missing(pre2sd) || missing(post2sd) || is.null(pre2sd) || is.null(post2sd))
    grp2sd <- gain2sd / sqrt(2 * (1 - grp2r))
  else
    grp2sd <- sqrt((pre2sd^2 + post2sd^2) / 2)


  # compute mean gain scores for groups 1 and 2
  if (gain.direction == "post-pre") {
    if (missing(gain1mean)) gain1mean <- post1mean - pre1mean
    if (missing(gain2mean)) gain2mean <- post2mean - pre2mean
  } else {
    if (missing(gain1mean)) gain1mean <- pre1mean - post1mean
    if (missing(gain2mean)) gain2mean <- pre2mean - post2mean
  }

  info = "mean gain score"

  # compute pooled standard deviation
  if (!missing(r)) {
    # pooled sd, within-subject
    sd_pooled <- sqrt(grp1sd^2 + grp2sd^2 - (2 * r * grp1sd * grp2sd))
    info = "mean gain score (within-subject)"
  } else {
    sd_pooled <- sqrt((grp1sd^2 * (grp1n - 1) + grp2sd^2 * (grp2n - 1)) / (grp1n + grp2n - 2))
  }

  # compute effect size d
  es <- (gain1mean - gain2mean) / sd_pooled

  # compute variance
  v <- (2 * (1 - grp1r)) / grp1n + (2 * (1 - grp2r)) / grp2n + es^2 / (2 * (grp1n + grp2n))

  # return effect size
  esc_generic(
    es = es,
    v = v,
    grp1n = grp1n,
    grp2n = grp2n,
    es.type = es.type,
    info = info,
    study = study
  )
}
