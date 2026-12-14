# ==============================================================================
# transfer-project.R -- projection of the reference sample through a transfer
# model, and the cross-check of the projection on directly observed scales
# ==============================================================================

#' Project the reference sample through a transfer model
#'
#' For every posterior draw of the transfer model, the predictive
#' distribution of the outcome is computed for every reference respondent:
#' the distribution of the unobserved part of the score under the parameters
#' of the draw, shifted by the respondent's observed part and placed on the
#' attainable scores. The weighted mixture of these distributions is the
#' score distribution of the population in that draw. The result is the draw
#' frame of the outcome.
#'
#' With `type = "distribution"` (the default since normpipe 1.1.0) every
#' respondent enters a draw with the whole predictive distribution. The
#' spread of the predictive distribution is part of the population
#' distribution and not an uncertainty about it, so the norm band then
#' contains the sampling error of the reference sample
#' (`bootstrap_weights`) and the uncertainty of the model parameters, and
#' nothing else. The rows of the draw frame are pseudo-respondents: one row
#' per combination of the carried variables (`vars`) and attainable score in
#' every draw, whose weight is the summed weight of the respondents of that
#' combination times their probability of the score. The respondents
#' themselves (`id`, the carried variables, `weight`) are kept in the
#' attribute `"persons"` of the frame, from which the norm functions take
#' `n` and `n_eff`.
#'
#' With `type = "draws"` one score per respondent is drawn in every posterior
#' draw (the behaviour of normpipe 1.0.0). These draws are what a posterior
#' predictive check of the model needs. A norm band computed from them also
#' contains the randomness of the drawn scores and is too wide for a norm
#' value (Reiter, 2008, Biometrika, 95, 933-946).
#'
#' @param fit Transfer model ([transfer_model()]).
#' @param pred_frame Prediction frame of the reference sample: `id`, the
#'   covariates of the model (e.g. `age`, `gender`), `weight`, the bridge
#'   columns and `sample`; or a list of such
#'   frames, one per completed data set of the reference sample
#'   ([impute_items()]), over which the posterior draws are spread evenly.
#' @param s Scale specification ([get_scale()]).
#' @param n_draws Number of posterior draws.
#' @param level Level of `sample` at which the reference sample is projected:
#'   a donor sample, or `"average"` (the mean of the sample effects over all
#'   donor samples). Default: the level already set in `pred_frame`.
#' @param bootstrap_weights If `TRUE`, the reference weights are replaced in
#'   every posterior draw by `weight x Exp(1)` (Bayesian bootstrap), so that
#'   the norm band contains the sampling uncertainty of the reference sample
#'   as well as the uncertainty of the transfer model.
#' @param vars Columns of `pred_frame` that the draw frame carries (the
#'   variables of the norm groups); default: every column that is neither a
#'   bridge score, `id`, `weight` nor `sample`. With `type = "distribution"`
#'   the frame has one row per combination of their values and attainable
#'   score in every draw, so they should take few distinct values (e.g. age
#'   in years).
#' @param type `"distribution"` (default): every respondent enters with the
#'   whole predictive distribution. `"draws"`: one drawn score per respondent
#'   and posterior draw (see Details).
#' @param shift Shift of the predicted location in residual standard
#'   deviations of the model (the latent standard deviation of a cumulative
#'   model, `sigma` of a gaussian or skew-normal model), for sensitivity
#'   analyses of the assumption that the donors' model holds in the
#'   reference population. Positive values give higher scores. Default 0;
#'   only with `type = "distribution"`, and not for the beta-binomial family.
#' @return Draw frame (see [direct_frame()]); with `type = "distribution"`
#'   with the attribute `"persons"` (see Details).
#' @section Lifecycle:
#' Stable since normpipe 1.0.0: the name, the arguments and the documented
#' parts of the result are kept; later versions only add to them. The
#' arguments `type` and `shift` were added in normpipe 1.1.0; the change of
#' the default from drawn scores to predictive distributions is listed in
#' NEWS.md under "Changes to results".
#' @export
project_outcome <- function(fit, pred_frame, s, n_draws = 500, level = NULL,
                            bootstrap_weights = FALSE, vars = NULL,
                            type = c("distribution", "draws"), shift = 0) {
  if (!requireNamespace("brms", quietly = TRUE)) stop("brms is not installed.")
  type <- match.arg(type)
  stopifnot(is.numeric(shift), length(shift) == 1, is.finite(shift))
  if (shift != 0 && type == "draws") stop("`shift` needs type = \"distribution\".")
  lv_all <- levels(fit$data$sample) %||% unique(as.character(fit$data$sample))
  fam <- stats::family(fit)$family
  is_count <- fam %in% count_families
  info <- fit$normpipe
  if (is.null(info))
    stop("This transfer fit has no record of the observed items (made before normpipe 0.2.4); refit it.")
  known <- info$known_items
  bb <- if (is_count) bb_scale(s, known = known, values = info$range_units)
  if (length(lv_all) < 2) level <- NULL            # no sample effect in the model
  if (!is.null(level) && !identical(level, "average") && !level %in% lv_all)
    stop("Projection level '", level, "' is not a donor sample (",
         paste(lv_all, collapse = ", "), ").")
  frames <- if (inherits(pred_frame, "data.frame")) list(pred_frame) else pred_frame
  # brms returns the draws in ascending order of their ids whatever the order
  # of `draw_ids`; parameters taken from the draws by hand (thresholds, alpha)
  # are aligned with them by sorted ids
  ids <- sort(sample(seq_len(brms::ndraws(fit)), min(n_draws, brms::ndraws(fit))))
  M <- min(length(frames), length(ids))
  chunk <- split(ids, rep(seq_len(M), length.out = length(ids)))
  if (type == "distribution")
    return(project_distribution(fit, frames, chunk, s, fam = fam, info = info, bb = bb, level = level,
                                lv_all = lv_all, bootstrap_weights = bootstrap_weights, vars = vars,
                                shift = shift))
  pp <- do.call(rbind, map(seq_len(M), \(m) {
    pf <- frames[[m]]
    if (fam == "beta_binomial") pf$y_trials <- bb$trials
    if (identical(level, "average")) {
      x <- predict_average_level(fit, pf, levels = lv_all, ids = chunk[[m]])
    } else {
      if (!is.null(level)) pf$sample <- factor(level, levels = lv_all)
      x <- brms::posterior_predict(fit, newdata = pf, draw_ids = chunk[[m]])  # draws x persons
    }
    if (is_count) {
      if (fam == "cumulative") x <- x - 1L                      # category 1..K+1 -> sum 0..K
      x <- x + bb$offset
      if (length(known)) x <- x + observed_part(pf, info, wt = rep(1, length(known)), D = nrow(x))
      x * bb$unit_per_sum                                       # summed units -> raw metric
    } else if (length(known)) {
      # latent rest, censored at its bounds, plus the observed part
      pmin(pmax(x, info$rest[["min"]]), info$rest[["max"]]) + observed_part(pf, info, D = nrow(x))
    } else x
  }))
  draws_to_frame(pp, frames[[1]], s, bootstrap_weights, vars = vars)
}

# ---- projection with whole predictive distributions --------------------------------
#
# In posterior draw d, respondent i has the predictive distribution p_id over
# the attainable scores (the distribution of the unobserved rest under the
# parameters of the draw, shifted by the observed part). The score
# distribution of the population in that draw is sum_i w_id p_id / sum_i w_id
# with w_id = weight_i x Exp(1). Respondents with the same values of the
# carried variables are summed, so that a draw has one row per combination
# of these values and attainable score.

#' Inverse link of a cumulative model and the standard deviation of its
#' latent variable (for `shift`)
#' @noRd
cumulative_link <- function(link) {
  switch(link,
    logit = list(inv = stats::plogis, sd = pi / sqrt(3)),
    probit = , probit_approx = list(inv = stats::pnorm, sd = 1),
    cloglog = list(inv = \(x) 1 - exp(-exp(x)), sd = pi / sqrt(6)),
    cauchit = list(inv = stats::pcauchy, sd = NA_real_),
    stop("Link '", link, "' of the cumulative family is not supported by the projection."))
}

#' Category probabilities of a cumulative model (persons x categories)
#'
#' P(y <= k) = F(disc * (threshold_k - mu)); a shift of the latent variable
#' by `shift` latent standard deviations (sd / disc) moves the argument of F
#' by -shift * sd.
#' @param mu,disc Vectors over the persons. @param thr Thresholds.
#' @noRd
pmf_cumulative <- function(mu, disc, thr, link = "logit", shift = 0) {
  lk <- cumulative_link(link)
  if (shift != 0 && is.na(lk$sd))
    stop("`shift` is not defined for the link '", link, "' (no latent standard deviation).")
  eta <- outer(disc, thr) - disc * mu
  if (shift != 0) eta <- eta - shift * lk$sd
  cdf <- lk$inv(eta)
  cbind(cdf, 1) - cbind(0, cdf)
}

#' Probabilities of the attainable scores for a continuous rest (persons x
#' grid)
#'
#' The score is the rest (censored at its bounds when items are observed)
#' plus the observed part, snapped to the nearest attainable score (ties go
#' up, as in snap_to_grid()). `cdf(b)` gives P(rest < b) for a persons x
#' boundaries matrix `b`, with the parameters of the persons recycled along
#' its rows.
#' @noRd
pmf_continuous <- function(cdf, obs, grid, rest = NULL) {
  J <- length(grid)
  mid <- (grid[-1] + grid[-J]) / 2
  b <- outer(-obs, mid, `+`)                       # boundaries on the scale of the rest
  p <- cdf(b)
  # a boundary at a bound of the rest (up to rounding error) counts as tied
  if (!is.null(rest)) { p[b <= rest[["min"]] + TICK_TOL] <- 0; p[b > rest[["max"]] + TICK_TOL] <- 1 }
  cbind(p, 1) - cbind(0, p)
}

#' Distribution function of the skew normal of brms (mean `mu`, standard
#' deviation `sigma`, skewness parameter `alpha`, one value per draw)
#'
#' brms::pskew_normal() integrates numerically per value; here the
#' standardised distribution function is tabulated once and interpolated by a
#' monotone cubic spline (error below 1e-7).
#' @noRd
skew_normal_cdf <- function(mu, sigma, alpha) {
  delta <- alpha / sqrt(1 + alpha^2)
  omega <- sigma / sqrt(1 - 2 / pi * delta^2)
  xi <- mu - omega * delta * sqrt(2 / pi)
  z <- seq(-10, 10, by = 0.005)
  f <- stats::splinefun(z, brms::pskew_normal(z, xi = 0, omega = 1, alpha = alpha), method = "monoH.FC")
  \(b) {
    x <- (b - xi) / omega
    p <- f(pmin(pmax(x, -10), 10))
    p[x <= -10] <- 0; p[x >= 10] <- 1
    pmin(pmax(p, 0), 1)
  }
}

#' Combinations of the carried variables: index per person and one row per
#' combination
#' @noRd
person_groups <- function(pred_frame, vars = NULL) {
  vars <- vars %||% grep("^(id|weight|sample|y_trials|br_.*|bi_.*)$", names(pred_frame),
                         value = TRUE, invert = TRUE)
  carried <- as_tibble(map(set_names(intersect(vars, names(pred_frame))), \(v) {
    x <- pred_frame[[v]]
    if (is.factor(x) || is.character(x)) as.character(x) else x
  }))
  if (!ncol(carried)) return(list(g = rep(1L, nrow(pred_frame)), groups = tibble(.rows = 1), carried = carried))
  key <- do.call(paste, c(unname(as.list(carried)), sep = "\r"))
  g <- match(key, unique(key))
  list(g = g, groups = carried[!duplicated(key), , drop = FALSE], carried = carried)
}

#' Parameters of the predictive distribution of the rest for a set of
#' posterior draws
#'
#' @return List with `mu` (linear predictor of the location, draws x persons)
#'   and the other parameters of the family: `disc` (draws x persons), `thr`
#'   (draws x thresholds) and `link` for the cumulative family, `phi` for the
#'   beta-binomial, `sigma` (and `alpha`, per draw) for the censored families.
#' @noRd
rest_parameters <- function(fit, pf, ids, fam, level = NULL, lv_all = NULL) {
  nd <- pf
  if (identical(level, "average")) {
    # mean of the linear predictor over the donor levels; the other
    # parameters at the first level, as in predict_average_level()
    mu <- Reduce(`+`, map(lv_all, \(lv) {
      nd$sample <- factor(lv, levels = lv_all)
      brms::posterior_linpred(fit, newdata = nd, dpar = "mu", draw_ids = ids)
    })) / length(lv_all)
    nd$sample <- factor(lv_all[1], levels = lv_all)
  } else {
    if (!is.null(level)) nd$sample <- factor(level, levels = lv_all)
    mu <- brms::posterior_linpred(fit, newdata = nd, dpar = "mu", draw_ids = ids)
  }
  dpar <- function(name) brms::posterior_linpred(fit, newdata = nd, dpar = name, transform = TRUE, draw_ids = ids)
  draws_of <- function(variable, regex = FALSE)
    unclass(brms::as_draws_matrix(fit, variable = variable, regex = regex))[ids, , drop = FALSE]
  c(list(mu = mu), switch(fam,
    cumulative = list(disc = dpar("disc"), thr = draws_of("^b_Intercept\\[", regex = TRUE),
                      link = stats::family(fit)$link),
    beta_binomial = list(phi = dpar("phi")),
    gaussian = list(sigma = dpar("sigma")),
    skew_normal = list(sigma = dpar("sigma"), alpha = draws_of("alpha")[, 1]),
    stop("Family '", fam, "' is not supported by the projection.")))
}

#' Weight of every (combination x attainable score) in every draw
#'
#' @param par Parameters of the rest ([rest_parameters()]).
#' @param obs Observed part (draws x persons; summed units for the count
#'   families, raw metric otherwise).
#' @param weight Weights of the persons. @param g Combination of every
#'   person (1..G).
#' @return Matrix (G x scores, combinations running fastest) x draws.
#' @noRd
distribution_weights <- function(par, obs, weight, g, G, s, fam, bb = NULL, rest = NULL,
                                 bootstrap_weights = FALSE, shift = 0) {
  grid <- s$grid; J <- length(grid); n <- length(weight); D <- nrow(par$mu)
  stopifnot(ncol(par$mu) == n, nrow(obs) == D, ncol(obs) == n, length(g) == n)
  is_count <- fam %in% count_families
  if (fam == "beta_binomial" && !requireNamespace("extraDistr", quietly = TRUE))
    stop("extraDistr is not installed.")
  vapply(seq_len(D), \(d) {
    w <- weight * (if (isTRUE(bootstrap_weights)) stats::rexp(n) else 1)
    if (is_count) {
      # rest sum 0..K, plus offset and observed sum, in units of the raw metric
      p <- if (fam == "cumulative")
        pmf_cumulative(par$mu[d, ], par$disc[d, ], par$thr[d, ], par$link, shift) else {
        m_d <- stats::plogis(par$mu[d, ]); phi <- par$phi[d, ]
        matrix(extraDistr::dbbinom(rep(0:bb$trials, each = n), size = bb$trials,
                                   alpha = m_d * phi, beta = (1 - m_d) * phi), nrow = n)
      }
      sc <- outer(obs[d, ] + bb$offset, seq_len(ncol(p)) - 1, `+`) * bb$unit_per_sum
      j <- match(snap_to_grid(as.vector(sc), s), grid)
      sm <- rowsum(as.vector(w * p), (j - 1L) * G + g, reorder = FALSE)
      out <- numeric(G * J)
      out[as.integer(rownames(sm))] <- sm[, 1]
      out
    } else {
      sig <- par$sigma[d, ]; loc <- par$mu[d, ] + shift * sig
      cdf <- if (fam == "gaussian") \(b) stats::pnorm(b, loc, sig) else
        skew_normal_cdf(loc, sig, par$alpha[d])
      p <- pmf_continuous(cdf, obs[d, ], grid, rest = rest)
      out <- matrix(0, G, J)
      sm <- rowsum(w * p, g, reorder = TRUE)               # combinations present x grid
      out[as.integer(rownames(sm)), ] <- sm
      as.vector(out)
    }
  }, numeric(G * J))
}

#' Draw frame of pseudo-respondents from the predictive distributions
#' @noRd
project_distribution <- function(fit, frames, chunk, s, fam, info, bb, level, lv_all,
                                 bootstrap_weights = FALSE, vars = NULL, shift = 0) {
  if (shift != 0 && fam == "beta_binomial")
    stop("`shift` is not defined for the beta-binomial family (no residual standard deviation).")
  known <- info$known_items
  is_count <- fam %in% count_families
  base <- frames[[1]]; n <- nrow(base)
  pg <- person_groups(base, vars); G <- nrow(pg$groups)
  W <- do.call(cbind, map(seq_along(chunk), \(m) {
    pf <- frames[[m]]; D <- length(chunk[[m]])
    stopifnot(nrow(pf) == n)
    if (fam == "beta_binomial") pf$y_trials <- bb$trials
    par <- rest_parameters(fit, pf, chunk[[m]], fam, level = level, lv_all = lv_all)
    obs <- if (length(known))
      matrix(observed_part(pf, info, wt = if (is_count) rep(1, length(known)) else info$w, D = D), nrow = D) else
      matrix(0, D, n)
    distribution_weights(par, obs, base$weight, pg$g, G, s, fam, bb = bb,
                         rest = if (length(known)) info$rest,
                         bootstrap_weights = bootstrap_weights, shift = shift)
  }))
  distribution_frame(W, pg, base, s$grid)
}

#' Long draw frame from the weights per (combination x score) and draw
#'
#' Rows whose weight is negligible in every draw (below 1e-14 of the total
#' weight) are left out.
#' @param W Matrix (combinations x scores, combinations running fastest) x draws.
#' @noRd
distribution_frame <- function(W, pg, base, grid) {
  G <- nrow(pg$groups); D <- ncol(W)
  keep <- which(apply(W, 1, max) > 1e-14 * max(colSums(W)))
  gi <- (keep - 1L) %% G + 1L; ji <- (keep - 1L) %/% G + 1L
  n <- length(keep)
  meta <- bind_cols(tibble(id = paste0("proj_", gi)), pg$groups[gi, , drop = FALSE])
  fr <- bind_cols(meta[rep(seq_len(n), times = D), , drop = FALSE],
                  tibble(weight = as.vector(W[keep, , drop = FALSE]),
                         shape = NA_real_,
                         .draw = rep(seq_len(D), each = n),
                         score = rep(grid[ji], times = D)))
  attr(fr, "persons") <- bind_cols(tibble(id = base$id), pg$carried, tibble(weight = base$weight))
  fr
}

#' Draw frame from a draws x persons matrix of latent predictions
#'
#' Snaps the predictions to the attainable scores and, optionally, draws a
#' Bayesian-bootstrap weight per person and draw.
#' @noRd
draws_to_frame <- function(pp, pred_frame, s, bootstrap_weights = FALSE, vars = NULL) {
  n <- nrow(pred_frame); D <- nrow(pp)
  stopifnot(ncol(pp) == n)
  w <- rep(pred_frame$weight, times = D)
  if (isTRUE(bootstrap_weights)) w <- w * stats::rexp(n * D)
  vars <- vars %||% grep("^(id|weight|sample|y_trials|br_.*|bi_.*)$", names(pred_frame),
                         value = TRUE, invert = TRUE)
  carried <- map(set_names(intersect(vars, names(pred_frame))), \(v) {
    x <- pred_frame[[v]]
    rep(if (is.factor(x) || is.character(x)) as.character(x) else x, times = D)
  })
  bind_cols(tibble(id = rep(pred_frame$id, times = D)), as_tibble(carried),
            tibble(weight = w,
                   shape = 1,
                   .draw = rep(seq_len(D), each = n),
                   score = snap_to_grid(as.vector(t(pp)), s)))
}

#' Posterior predictions at the average of the sample effects
#'
#' The linear predictor of the mean is averaged over all donor levels of
#' `sample` (equal weights) in every posterior draw; the other distributional
#' parameters (and the thresholds of the cumulative model) are taken from the
#' same draw. Returns draws on the scale of `posterior_predict()`.
#' @noRd
predict_average_level <- function(fit, pred_frame, n_draws = NULL, levels, ids = NULL) {
  # sorted: brms returns the draws in ascending order of their ids, and the
  # thresholds and alpha below are taken from the draws by these ids
  ids <- sort(ids %||% sample(seq_len(brms::ndraws(fit)), min(n_draws, brms::ndraws(fit))))
  mu <- Reduce(`+`, map(levels, \(lv) {
    nd <- pred_frame; nd$sample <- factor(lv, levels = levels)
    brms::posterior_linpred(fit, newdata = nd, dpar = "mu", draw_ids = ids)
  })) / length(levels)
  nd <- pred_frame; nd$sample <- factor(levels[1], levels = levels)
  fam <- stats::family(fit)$family
  if (fam == "cumulative") {
    # category (1..K+1, as posterior_predict) by inversion of
    # P(y <= k) = logistic(disc * (threshold_k - mu))
    disc <- brms::posterior_linpred(fit, newdata = nd, dpar = "disc", transform = TRUE, draw_ids = ids)
    thr <- unclass(brms::as_draws_matrix(fit, variable = "^b_Intercept\\[", regex = TRUE))[ids, , drop = FALSE]
    u <- matrix(stats::runif(length(mu)), nrow(mu), ncol(mu))
    out <- matrix(1L, nrow(mu), ncol(mu))
    for (k in seq_len(ncol(thr))) out <- out + (u > stats::plogis(disc * (thr[, k] - mu)))
    return(out)
  }
  if (fam == "beta_binomial") {
    mu <- stats::plogis(mu)
    phi <- brms::posterior_linpred(fit, newdata = nd, dpar = "phi", transform = TRUE, draw_ids = ids)
    if (!requireNamespace("extraDistr", quietly = TRUE)) stop("extraDistr is not installed.")
    out <- extraDistr::rbbinom(length(mu), size = pred_frame$y_trials[1], alpha = mu * phi, beta = (1 - mu) * phi)
    return(matrix(out, nrow(mu), ncol(mu)))
  }
  sig <- brms::posterior_linpred(fit, newdata = nd, dpar = "sigma", transform = TRUE, draw_ids = ids)
  if (fam == "gaussian") {
    out <- stats::rnorm(length(mu), mu, sig)
  } else if (fam == "skew_normal") {
    alpha <- brms::as_draws_matrix(fit, variable = "alpha")[ids, 1]
    alpha <- matrix(alpha, nrow(mu), ncol(mu))
    out <- brms::rskew_normal(length(mu), mu = mu, sigma = sig, alpha = alpha)
  } else stop("Family '", fam, "' is not supported for the average projection level.")
  matrix(out, nrow(mu), ncol(mu))
}

#' Prediction frames of the reference sample for a fitted transfer model
#'
#' One frame per completed item data set of the reference sample, built from
#' the reference scores and items alone; the factor levels of `gender` and
#' `sample` come from the fit, `sample` is set to its reference (first)
#' level. Respondents without age, or with a gender the fit does not know,
#' are left out (they cannot be projected).
#'
#' @param ref_scores Scores of the reference sample (`id`, `age`, `gender`,
#'   `weight`).
#' @param ref_ids Ids of the rows of the item data sets.
#' @param items_list List of item data sets (one per completed data set, or a
#'   single data frame).
#' @param fit Transfer model.
#' @param inst Instrument.
#' @return List of prediction frames.
#' @noRd
prediction_frames <- function(ref_scores, ref_ids, items_list, fit, inst) {
  if (inherits(items_list, "data.frame")) items_list <- list(items_list)
  s_lv <- levels(fit$data$sample) %||% unique(as.character(fit$data$sample))
  # covariates: the variables of the norm groups; a categorical one that is
  # in the model takes the model's levels
  covs <- intersect(group_sources(inst), names(ref_scores))
  lv <- map(set_names(intersect(categorical_sources(inst), covs)), \(v)
    levels(fit$data[[v]]) %||% unique(as.character(fit$data[[v]])))
  ok <- rep(TRUE, nrow(ref_scores))
  for (v in covs) ok <- ok & !is.na(ref_scores[[v]])
  for (v in names(lv)) ok <- ok & (!length(lv[[v]]) | as.character(ref_scores[[v]]) %in% lv[[v]])
  map(items_list, \(items) {
    pf <- bind_cols(ref_scores %>% select(all_of(c("id", covs, "weight"))),
                    bridge_scores(items, inst)[match(ref_scores$id, ref_ids), ])[ok, ]
    for (v in names(lv)) if (length(lv[[v]])) pf[[v]] <- factor(as.character(pf[[v]]), levels = lv[[v]])
    if (length(s_lv)) pf$sample <- factor(s_lv[1], levels = s_lv)
    pf
  })
}

#' Cross-check of the projection on a directly observed scale
#'
#' Compares the norms of a directly observed scale with the norms obtained
#' when the same scale is projected through the transfer module without its
#' own bridge items (`transfer$crosscheck`). [run_norming()] writes the
#' result of all cross-check outcomes to `transfer_crosscheck.csv`.
#'
#' @param direct,projected Outputs of [norms_all_cells()] for the direct and
#'   the projected norms of the same scale.
#' @param inst Instrument (for the name of the norm scale; default `T`).
#' @return Tibble with the cell variables (`NA` for the overall table),
#'   `raw`, `T_direct`, `T_lo_direct`, `T_hi_direct`, `T_projected`,
#'   `T_lo_projected`, `T_hi_projected`, `difference` (projected minus
#'   direct) and `inside` (the projected point value lies in the band of the
#'   direct norms).
#' @section Lifecycle:
#' Stable since normpipe 1.0.0: the name, the arguments and the documented
#' parts of the result are kept; later versions only add to them.
#' @export
crosscheck_table <- function(direct, projected, inst = NULL) {
  nn <- if (is.null(inst)) "T" else norm_name(inst)
  direct <- rename_norm(direct, nn, "T"); projected <- rename_norm(projected, nn, "T")
  cv <- if (!is.null(direct$cells)) names(direct$cells)[seq_len(match("raw", names(direct$cells)) - 1)] else character(0)
  flat <- function(x) {
    ov <- x$overall
    if (!is.null(ov)) for (v in cv) ov[[v]] <- NA_character_
    bind_rows(if (!is.null(x$cells)) mutate(x$cells, across(all_of(cv), as.character)), ov) %>%
      mutate(raw_key = round(.data$raw, 8)) %>%
      select(all_of(c(cv, "raw_key", "raw", "T", "T_lo", "T_hi")))
  }
  out <- inner_join(flat(direct), select(flat(projected), -"raw"),
                    by = c(cv, "raw_key"), suffix = c("_direct", "_projected")) %>%
    select(-"raw_key") %>%
    mutate(difference = .data$T_projected - .data$T_direct,
           inside = .data$T_projected >= .data$T_lo_direct & .data$T_projected <= .data$T_hi_direct)
  rename_norm(out, "T", nn)
}
