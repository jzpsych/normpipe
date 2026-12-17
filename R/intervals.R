# ==============================================================================
# intervals.R -- individual intervals on the T metric
#
# Score-conditional intervals: per reporting cell the
# weighted score distribution (all draws of the draw frame pooled) is carried
# onto the latent metric as the population prior, the summed-score EAP gives
# the posterior of the trait per attainable score, and the expected-score
# curve together with the norm table of the cell maps it onto T.
#
# Integrated intervals: the same computation repeated under
# joint draws of item parameters (draw_model_params) and norm-level draws
# (the draw frame: Bayesian bootstrap of the direct route, or transfer
# posterior draws). The draws of the frame are divided into as many sets as
# there are parameter draws; a set gives the prior (its draws pooled), and
# every single draw of the set gives one norm table. The T posteriors under
# all norm tables are mixed on a common T grid, so that the mixture has one
# component per draw of the frame.
#
# Both intervals place their limits in the same way: a posterior on the latent
# grid is a set of masses per grid cell, its cumulated mass is reached at the
# upper edge of a cell, and quantiles are interpolated linearly in between
# (grid_quantile, grid_upper_edges in irt.R).
# ==============================================================================

#' Population prior on the latent grid from a weighted score distribution
#'
#' Every attainable score s stands for a latent interval (s - h/2, s + h/2]
#' on the expected-score curve; its weighted mass is spread uniformly over the
#' theta interval that the curve assigns to it (floor and ceiling intervals
#' closed at the ends of the grid).
#' @noRd
score_dist_to_theta_prior <- function(scores, w, esc, resolution) {
  th <- esc$theta; n <- length(th)
  edges <- c(th[1] - (th[2] - th[1]) / 2, (th[-1] + th[-n]) / 2, th[n] + (th[n] - th[n - 1]) / 2)
  h <- resolution
  keep <- !is.na(scores) & !is.na(w)
  s <- round(scores[keep] / h) * h
  mass <- tapply(w[keep], round(s, 8), sum)
  vals <- as.numeric(names(mass))
  wt <- numeric(n)
  for (i in seq_along(vals)) {
    lo_s <- vals[i] - h / 2; hi_s <- vals[i] + h / 2
    th_lo <- if (lo_s <= min(esc$mean_score)) edges[1] else approx(esc$mean_score, esc$theta, xout = lo_s, rule = 2)$y
    th_hi <- if (hi_s >= max(esc$mean_score)) edges[n + 1] else approx(esc$mean_score, esc$theta, xout = hi_s, rule = 2)$y
    overlap <- pmax(0, pmin(edges[-1], th_hi) - pmax(edges[-(n + 1)], th_lo))
    if (sum(overlap) <= 0) { k <- which.min(abs(th - (th_lo + th_hi) / 2)); overlap[k] <- 1 }
    wt <- wt + mass[[i]] * overlap / sum(overlap)
  }
  wt / sum(wt)
}

#' theta -> T through the expected-score curve and a norm table (raw, T)
#' @noRd
make_Tmap <- function(esc, norm_tab) {
  function(theta) {
    m <- approx(esc$theta, esc$mean_score, xout = theta, rule = 2)$y
    approx(norm_tab$raw, norm_tab$T, xout = m, rule = 2)$y
  }
}

#' Split a frame into the reporting cells (list: cell key -> subset), with the
#' overall table last
#' @noRd
split_cells <- function(fr, inst) {
  fr <- add_groups(fr, inst)
  cv <- cell_vars(inst)
  out <- list()
  if (length(cv)) {
    sub <- fr[in_groups(fr, inst, cv), , drop = FALSE]
    cells <- distinct(sub, across(all_of(cv))) %>% arrange(across(all_of(cv)))
    for (r in seq_len(nrow(cells))) {
      key <- cell_key(cells[r, , drop = FALSE])
      sel <- rep(TRUE, nrow(sub))
      for (v in cv) sel <- sel & as.character(sub[[v]]) == as.character(cells[[v]][r])
      out[[key]] <- sub[sel, ]
    }
  }
  if (isTRUE(inst$groups$overall) || !length(cv)) out$overall <- fr
  out
}

cell_key <- function(row) paste(map_chr(row, as.character), collapse = " ")

#' Norm table of one cell from a norms_all_cells() result
#' @noRd
norm_table_of_cell <- function(nm, key, inst) {
  if (key == "overall") return(nm$overall)
  cv <- cell_vars(inst)
  keys <- apply(as.data.frame(nm$cells[cv]), 1, \(r) paste(r, collapse = " "))
  nm$cells[keys == key, ]
}

#' Individual intervals on the norm scale
#'
#' `conditional_tables()` gives score-conditional intervals for fixed item
#' parameters and norm values: per reporting cell the weighted score
#' distribution, pooled over the draws of the draw frame, is carried onto the
#' latent metric as the population prior, the summed-score EAP gives the
#' posterior of the trait for every summed score, and the expected-score
#' curve together with the norm table of the cell maps it onto the norm scale
#' (T by default; the columns carry the name of the norm scale of the
#' instrument).
#'
#' `integrated_intervals()` repeats this computation under joint draws of the
#' item parameters ([draw_model_params()]) and of the norm values (the draws
#' of the draw frame), and mixes the resulting posteriors on a common grid of
#' standard scores. The draws of the frame are divided into as many sets as
#' there are parameter draws. Within a set the prior is the score
#' distribution pooled over its draws, and the norm table that maps the
#' posterior onto the norm scale is computed from every draw in turn, so
#' that the mixture has one component per draw of the frame and carries the
#' full variability of the norm values. The limits of both intervals are
#' interpolated within the latent grid and, for the integrated interval,
#' within the grid of standard scores, so that they are not rounded to grid
#' points.
#' The resulting intervals contain both measurement error and the
#' uncertainty of the norms.
#'
#' For a graded response scale the posterior per summed score is computed
#' exactly. For scales with several blocks (bifactor and composite models)
#' the posterior of the true score is a Monte Carlo approximation with
#' `n_mc` draws per summed score. `integrated_intervals()` takes
#' `uncertainty$n_mc` draws (default 1500) under every parameter draw.
#' `conditional_tables()` is computed once, at the point estimates, and
#' takes as many draws as the integrated interval has in total
#' (`uncertainty$n_mc` times `uncertainty$n_param_draws`), so that the limits
#' of both intervals carry the same Monte Carlo error. [run_norming()] runs
#' both functions with a fixed seed per scale, so that their results are
#' reproducible; called directly, they use the current random-number state.
#'
#' `marginal_reliability()` returns the marginal reliability of the summed
#' score in the reference population from the overall conditional table.
#'
#' @param blocks Block list of the scale ([make_blocks()]) at the point
#'   estimates.
#' @param s Scale specification ([get_scale()]).
#' @param fr Draw frame; `conditional_tables()` pools its draws for the
#'   prior.
#' @param nm Norm tables of the scale ([norms_all_cells()]).
#' @param inst Instrument ([read_instrument()]).
#' @param sum_scores Summed values (integer units) at which to tabulate;
#'   default all attainable sums, or about 61 evenly spaced ones for long
#'   scales.
#' @param probs Lower and upper quantile of the interval.
#' @param n_mc Monte Carlo draws per summed score for scales with several
#'   blocks; default from the instrument (see Details).
#' @param ... Passed to the summed-score EAP computation (e.g. `gh_points`).
#' @return `conditional_tables()`: named list (one element per cell key,
#'   `"overall"` last) of tibbles with `sum_score`, `raw`, `theta_eap`,
#'   `theta_lo`, `theta_hi`, `tau_eap`, `tau_sd`, `p_marg`, `T_eap`, `T_lo`,
#'   `T_hi`. `integrated_intervals()`: the same list structure with
#'   `sum_score`, `raw`, `T_eap`, `T_lo`, `T_hi`.
#' @section Lifecycle:
#' Stable since normpipe 1.0.0: the name, the arguments and the documented
#' parts of the result are kept; later versions only add to them.
#' @export
conditional_tables <- function(blocks, s, fr, nm, inst, sum_scores = NULL,
                               probs = inst$uncertainty$probs,
                               n_mc = NULL, ...) {
  nm <- norm_internal(nm, inst)
  n_mc <- n_mc %||% mc_draws_conditional(inst)
  esc <- expected_score_curve(blocks, s)
  gh <- statmod::gauss.quad.prob(21, "normal")
  prep <- map(blocks, block_prep, grid = esc$theta, gh = gh)
  sum_scores <- sum_scores %||% eap_sum_rows(s)
  cells <- split_cells(fr, inst)
  out <- imap(cells, \(sub, key) {
    ntab <- norm_table_of_cell(nm, key, inst)
    prw <- score_dist_to_theta_prior(sub$score, sub$weight, esc, s$step)
    tab <- eapsum_table(blocks, s, esc$theta, prw, sum_scores = sum_scores,
                        probs = probs, prep = prep, n_mc = n_mc, ...)
    Tmap <- make_Tmap(esc, ntab)
    tab %>% mutate(T_eap = Tmap(.data$theta_eap), T_lo = Tmap(.data$theta_lo),
                   T_hi = Tmap(.data$theta_hi))
  })
  norm_public(out, inst)
}

#' @rdname conditional_tables
#' @param blocks_fun Function `function(models)` returning the block list for
#'   one parameter draw of the scale's model(s).
#' @param model_draws List of parameter draws ([draw_model_params()]); for
#'   composite scales a list of named lists of component models.
#' @param T_grid Grid of standard scores on which the per-draw posteriors
#'   are mixed; default mean +/- 4 sd of the norm scale in steps of sd / 100
#'   (10 to 90 in steps of 0.1 for T).
#' @param clamp Percentile clamp of the transformation to the norm scale.
#' @param convention Percentile convention (`"midpoint"` or `"cumulative"`),
#'   see [weighted_norms()].
#' @export
integrated_intervals <- function(blocks_fun, model_draws, s, fr, inst,
                                 sum_scores = NULL, probs = inst$uncertainty$probs,
                                 T_grid = norm_grid(inst$norm_scale),
                                 clamp = inst$uncertainty$pctl_clamp,
                                 convention = inst$uncertainty$pctl_convention %||% "midpoint",
                                 n_mc = NULL, ...) {
  n_mc <- n_mc %||% mc_draws(inst)
  n_param <- length(model_draws)
  sum_scores <- sum_scores %||% eap_sum_rows(s)
  draw_ids <- sort(unique(fr$.draw))
  chunks <- split(draw_ids, cut(seq_along(draw_ids), n_param, labels = FALSE))
  gh <- statmod::gauss.quad.prob(21, "normal")
  theta <- seq(-6, 6, length.out = 241)
  cells <- split_cells(fr, inst)
  acc <- map(cells, \(x) matrix(0, length(T_grid), length(sum_scores)))
  n_comp <- map(cells, \(x) 0L)
  for (r in seq_len(n_param)) {
    bl <- blocks_fun(model_draws[[r]])
    prep <- map(bl, block_prep, grid = theta, gh = gh)
    esc <- expected_score_curve(bl, s, grid = theta, prep = prep)
    for (key in names(cells)) {
      sub <- cells[[key]] %>% filter(.data$.draw %in% chunks[[r]])
      # prior: the draws of the set pooled; posterior of the trait per summed score
      pw <- score_dist_to_theta_prior(sub$score, sub$weight, esc, s$step)
      ep <- eapsum_table(bl, s, esc$theta, pw, sum_scores = sum_scores,
                         return_posterior = TRUE, prep = prep, n_mc = n_mc, ...)
      cdf <- apply(ep$post, 2, cumsum)
      # norm table: one per draw of the set, each a component of the mixture
      for (one in split(sub, sub$.draw)) {
        p <- wecdf_at(one$score, one$weight, s$grid, convention)
        Tmap <- make_Tmap(esc, tibble(raw = s$grid, T = pctl_to_norm(p, clamp, inst$norm_scale)))
        # the cumulated posterior belongs to the upper edges of the grid cells
        T_theta <- Tmap(grid_upper_edges(ep$theta))
        for (j in seq_along(sum_scores))
          acc[[key]][, j] <- acc[[key]][, j] +
            approx(x = T_theta, y = cdf[, j], xout = T_grid,
                   yleft = 0, yright = 1, ties = "ordered")$y
        n_comp[[key]] <- n_comp[[key]] + 1L
      }
    }
  }
  out <- imap(acc, \(A, key) map_dfr(seq_along(sum_scores), \(j) {
    mix <- A[, j] / n_comp[[key]]
    tibble(sum_score = sum_scores[j], raw = sum_to_raw(sum_scores[j], s),
           T_eap = sum((head(T_grid, -1) + tail(T_grid, -1)) / 2 * diff(mix)) + T_grid[1] * mix[1],
           T_lo = mixture_quantile(T_grid, mix, probs[1]),
           T_hi = mixture_quantile(T_grid, mix, probs[2]))
  }))
  norm_public(out, inst)
}

#' Quantile of a distribution function tabulated on a grid, linear between
#' the grid points
#' @noRd
mixture_quantile <- function(grid, cdf, p) {
  i <- which.max(cdf >= p)
  if (i == 1L || cdf[i] < p) return(grid[i])
  grid[i - 1] + (p - cdf[i - 1]) / (cdf[i] - cdf[i - 1]) * (grid[i] - grid[i - 1])
}

#' @rdname conditional_tables
#' @param eap_overall Overall table of a `conditional_tables()` result.
#' @export
marginal_reliability <- function(eap_overall) {
  d <- eap_overall %>% filter(!is.na(.data$tau_eap), !is.na(.data$tau_sd), .data$p_marg > 0)
  w <- d$p_marg / sum(d$p_marg)
  m <- sum(w * d$tau_eap)
  vb <- sum(w * (d$tau_eap - m)^2); vw <- sum(w * d$tau_sd^2)
  vb / (vb + vw)
}
