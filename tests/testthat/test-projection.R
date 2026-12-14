# Projection of transfer outcomes with whole predictive distributions
# (project_outcome(type = "distribution")). The functions that turn the
# parameters of a posterior draw into the weights of the attainable scores are
# tested here without Stan; the last test fits two small models and compares
# with brms (only when NORMPIPE_STAN_TESTS is set, it compiles two models).

proj_inst <- function() read_instrument(system.file("instruments/demo7/demo7_transfer.yml", package = "normpipe"))

# hand-made parameters of a cumulative model for the rest of full_a
# (items 3 and 4, each 0..6: rest sum 0..12, observed items 1 and 2)
cum_case <- function(n = 240, D = 30, seed = 4, disc = 1) {
  set.seed(seed)
  inst <- proj_inst(); s <- get_scale(inst, "full_a")
  pf <- tibble::tibble(id = seq_len(n), age = sample(20:59, n, TRUE), gender = sample(c("f", "m"), n, TRUE),
                       weight = stats::rgamma(n, 4, 4))
  x <- stats::rnorm(n)
  thr0 <- seq(-3, 3, length.out = 12)
  par <- list(mu = matrix(1.5 * x, D, n, byrow = TRUE) + stats::rnorm(D, 0, 0.15),
              disc = matrix(disc, D, n),
              thr = matrix(thr0, D, 12, byrow = TRUE) + stats::rnorm(D * 12, 0, 0.05),
              link = "logit")
  par$thr <- t(apply(par$thr, 1, sort))
  obs <- matrix(sample(0:12, n, TRUE), D, n, byrow = TRUE)          # observed sum of items 1 and 2
  bb <- bb_scale(s, known = c(1L, 2L), values = c(min = 0, max = 12))
  list(inst = inst, s = s, pf = pf, par = par, obs = obs, bb = bb, pg = person_groups(pf))
}
cum_frame <- function(cs, bootstrap_weights = FALSE, shift = 0) {
  W <- distribution_weights(cs$par, cs$obs, cs$pf$weight, cs$pg$g, nrow(cs$pg$groups), cs$s, "cumulative",
                            bb = cs$bb, bootstrap_weights = bootstrap_weights, shift = shift)
  distribution_frame(W, cs$pg, cs$pf, cs$s$grid)
}
# one drawn score per person and draw from the same parameters (draws x persons)
cum_draws <- function(cs) {
  D <- nrow(cs$par$mu); n <- ncol(cs$par$mu)
  u <- matrix(stats::runif(D * n), D, n); k <- matrix(0L, D, n)
  for (j in seq_len(ncol(cs$par$thr))) k <- k + (u > stats::plogis(cs$par$disc * (cs$par$thr[, j] - cs$par$mu)))
  (k + cs$bb$offset + cs$obs) * cs$bb$unit_per_sum
}

test_that("category probabilities of the cumulative model follow the thresholds, disc and the link", {
  mu <- c(-1, 0, 2); disc <- c(1, 0.5, 2); thr <- c(-1, 0, 1.5)
  p <- pmf_cumulative(mu, disc, thr)
  expect_equal(dim(p), c(3, 4)); expect_equal(rowSums(p), rep(1, 3))
  expect_equal(p[2, ], diff(c(0, stats::plogis(0.5 * (thr - 0)), 1)))
  expect_equal(pmf_cumulative(mu, disc, thr, "probit")[3, 1], stats::pnorm(2 * (-1 - 2)))
  # a shift of one latent SD (pi / sqrt(3) / disc) equals the same change of mu
  expect_equal(pmf_cumulative(mu, disc, thr, shift = 1), pmf_cumulative(mu + pi / sqrt(3) / disc, disc, thr))
  expect_equal(pmf_cumulative(mu, disc, thr, "probit", shift = -0.5), pmf_cumulative(mu - 0.5 / disc, disc, thr, "probit"))
  # positive shifts give higher categories
  expect_gt(sum(pmf_cumulative(mu, disc, thr, shift = 0.5) %*% 0:3), sum(p %*% 0:3))
  expect_error(pmf_cumulative(mu, disc, thr, "cauchit", shift = 0.5), "latent standard deviation")
  expect_error(pmf_cumulative(mu, disc, thr, "loglog"), "not supported")
})

test_that("a continuous rest is censored at its bounds, shifted by the observed part and snapped to the grid", {
  grid <- seq(0, 6, by = 0.25); rest <- c(min = 0, max = 3)
  mu <- c(0.2, 1.5, 2.9); sig <- c(0.6, 0.4, 0.8); obs <- c(0, 1.25, 3)
  p <- pmf_continuous(\(b) stats::pnorm(b, mu, sig), obs, grid, rest = rest)
  expect_equal(dim(p), c(3, length(grid))); expect_equal(rowSums(p), rep(1, 3))
  # no mass below obs + min or above obs + max; the point masses of the censored rest sit on the bounds
  expect_true(all(p[2, grid < 1.25] == 0) && all(p[2, grid > 4.25] == 0))
  expect_equal(p[1, 1], stats::pnorm(0.125, 0.2, 0.6))
  expect_equal(p[3, grid == 6], 1 - stats::pnorm(2.875, 2.9, 0.8))
  expect_equal(p[2, grid == 2.75], stats::pnorm(1.625, 1.5, 0.4) - stats::pnorm(1.375, 1.5, 0.4))
  # the same from drawn values
  set.seed(1); R <- 2e5
  s <- list(grid = grid)
  for (i in 1:3) {
    x <- snap_to_grid(pmin(pmax(stats::rnorm(R, mu[i], sig[i]), 0), 3) + obs[i], s)
    expect_equal(as.vector(table(factor(x, levels = grid))) / R, p[i, ], tolerance = 0.02)
    expect_lt(max(abs(as.vector(table(factor(x, levels = grid))) / R - p[i, ])), 0.005)
  }
  # without observed items the rest is not censored: the tails go to the ends of the grid
  q <- pmf_continuous(\(b) stats::pnorm(b, 5.8, 0.5), 0, grid)
  expect_equal(q[length(grid)], 1 - stats::pnorm(5.875, 5.8, 0.5))
  # the tabulated skew normal equals brms
  skip_if_not_installed("brms")
  b <- matrix(seq(-1, 4, length.out = 30), 3, 10, byrow = TRUE)
  f <- skew_normal_cdf(mu, sig, 3)
  expect_equal(f(b), matrix(brms::pskew_normal(as.vector(b), mu = rep(mu, 10), sigma = rep(sig, 10), alpha = 3), 3),
               tolerance = 1e-6)
})

test_that("the frame of predictive distributions holds the weighted mixture per combination and score", {
  inst <- proj_inst(); s <- get_scale(inst, "full_a")
  # 3 persons, 2 combinations, rest sum 0..12 out of two thresholds set far apart: categories 0, 6 (never), 12
  pf <- tibble::tibble(id = c("a", "b", "c"), age = c(30, 30, 41), gender = c("f", "f", "m"), weight = c(1, 2, 4))
  pg <- person_groups(pf)
  expect_equal(pg$g, c(1L, 1L, 2L)); expect_equal(nrow(pg$groups), 2)
  thr <- c(0:5 * 1e-9, 50 + 0:5 * 1e-9)                      # rest 0 or 6 with probability 1 / 2 each
  par <- list(mu = matrix(c(0, 0, 0), 1, 3), disc = matrix(1, 1, 3), thr = matrix(thr, 1), link = "logit")
  obs <- matrix(c(0, 4, 12), 1, 3)                           # observed sums: scores (rest + obs) / 4
  bb <- bb_scale(s, known = c(1L, 2L), values = c(min = 0, max = 12))
  W <- distribution_weights(par, obs, pf$weight, pg$g, 2, s, "cumulative", bb = bb)
  fr <- distribution_frame(W, pg, pf, s$grid)
  expect_equal(sum(fr$weight), 7); expect_true(all(fr$score %in% s$grid)); expect_true(all(is.na(fr$shape)))
  p0 <- 0.5; p6 <- 0.5
  at <- function(g, score) sum(fr$weight[fr$id == paste0("proj_", g) & abs(fr$score - score) < 1e-9])
  expect_equal(at(1, 0), 1 * p0, tolerance = 1e-6)           # person a: 0 / 4 or 6 / 4
  expect_equal(at(1, 1), 2 * p0, tolerance = 1e-6)           # person b: 4 / 4 or 10 / 4
  expect_equal(at(1, 1.5), 1 * p6, tolerance = 1e-6); expect_equal(at(1, 2.5), 2 * p6, tolerance = 1e-6)
  expect_equal(at(2, 3), 4 * p0, tolerance = 1e-6); expect_equal(at(2, 4.5), 4 * p6, tolerance = 1e-6)
  expect_equal(unique(fr$age[fr$id == "proj_2"]), 41); expect_equal(unique(fr$gender[fr$id == "proj_1"]), "f")
  expect_equal(attr(fr, "persons"), tibble::tibble(id = pf$id, age = pf$age, gender = pf$gender, weight = pf$weight))
})

test_that("norms from predictive distributions equal the mean of norms from drawn scores, with a narrower band", {
  cs <- cum_case(); inst <- cs$inst; s <- cs$s
  fr <- cum_frame(cs)
  nm <- weighted_norms(fr, s, inst, cells = character(0))
  # percentile ranks per draw, averaged over many sets of drawn scores
  set.seed(8)
  one <- function() {
    f <- draws_to_frame(cum_draws(cs), cs$pf, s)
    vapply(split(f, f$.draw), \(x) wecdf_at(x$score, x$weight, s$grid), numeric(length(s$grid)))
  }
  P_drawn <- Reduce(`+`, replicate(150, one(), simplify = FALSE)) / 150
  P_dist <- vapply(split(fr, fr$.draw), \(x) wecdf_at(x$score, x$weight, s$grid), numeric(length(s$grid)))
  expect_lt(max(abs(P_drawn - P_dist)), 0.01)
  # band with the Bayesian bootstrap: narrower than from drawn scores, same centre
  set.seed(9); frb <- cum_frame(cs, bootstrap_weights = TRUE)
  set.seed(9); fd <- draws_to_frame(cum_draws(cs), cs$pf, s, bootstrap_weights = TRUE)
  nb <- weighted_norms(frb, s, inst, cells = character(0)); nd <- weighted_norms(fd, s, inst, cells = character(0))
  mid <- nb$pctl_med > 0.05 & nb$pctl_med < 0.95
  expect_lt(stats::median((nb$pctl_hi - nb$pctl_lo)[mid]), 0.85 * stats::median((nd$pctl_hi - nd$pctl_lo)[mid]))
  expect_lt(max(abs(nb$pctl_med - nd$pctl_med)), 0.05)
  expect_lt(max(abs(nb$pctl_med - nm$pctl_med)), 0.03)
  # n and n_eff are those of the respondents, not of the rows
  expect_equal(unique(nb$n), nrow(cs$pf)); expect_equal(unique(nb$n_eff), kish_neff(cs$pf$weight))
  cells <- weighted_norms(frb, s, inst)
  pp <- add_groups(cs$pf, inst)
  ref <- dplyr::summarise(dplyr::group_by(pp, .data$gender, .data$age_group),
                          n = dplyr::n(), n_eff = kish_neff(.data$weight), .groups = "drop")
  got <- dplyr::distinct(cells, .data$gender, .data$age_group, .data$n, .data$n_eff)
  got <- dplyr::left_join(got, ref, by = c("gender", "age_group"), suffix = c("", "_ref"))
  expect_equal(got$n, got$n_ref); expect_equal(got$n_eff, got$n_eff_ref)
  # a positive shift lowers the percentile rank of every score
  nsh <- weighted_norms(cum_frame(cs, shift = 0.5), s, inst, cells = character(0))
  expect_true(all(nsh$pctl_med <= nm$pctl_med + 1e-12)); expect_lt(mean(nsh$pctl_med), mean(nm$pctl_med) - 0.02)
})

test_that("a bridge that predicts perfectly gives the norms of the observed scores (limiting case)", {
  # disc very large: every predictive distribution is a single score
  cs <- cum_case(disc = 1e9); inst <- cs$inst; s <- cs$s
  fr <- cum_frame(cs)
  k <- matrix(0L, nrow(cs$par$mu), ncol(cs$par$mu))
  for (j in seq_len(ncol(cs$par$thr))) k <- k + (cs$par$mu > cs$par$thr[, j])
  fo <- draws_to_frame((k + cs$bb$offset + cs$obs) * cs$bb$unit_per_sum, cs$pf, s)
  cols <- c("raw", "pctl_med", "pctl_lo", "pctl_hi", "T", "T_lo", "T_hi", "n", "n_eff")
  a <- norms_all_cells(fr, s, inst); b <- norms_all_cells(fo, s, inst)
  expect_equal(a$overall[cols], b$overall[cols], tolerance = 1e-8)
  expect_equal(a$cells, b$cells, tolerance = 1e-8)
  # norms along age: the kernel takes the respondents from "persons" and weights the rows by their own age
  ca <- weighted_norms_continuous(fr, s, inst, values = c(25, 40, 55))
  cb <- weighted_norms_continuous(fo, s, inst, values = c(25, 40, 55))
  expect_equal(ca, cb, tolerance = 1e-8)
})

test_that("the compact form keeps the scores once and the respondents; cells and intervals accept the frame", {
  cs <- cum_case(n = 120, D = 6); inst <- cs$inst; s <- cs$s
  set.seed(2); fr <- cum_frame(cs, bootstrap_weights = TRUE)
  cp <- frame_compact(fr)
  expect_equal(ncol(cp$score), 1); expect_equal(dim(cp$weight), c(nrow(cp$meta), 6))
  expect_equal(cp$persons, attr(fr, "persons"))
  back <- frame_long(cp)
  expect_equal(attr(back, "persons"), attr(fr, "persons"))
  expect_equal(norms_all_cells(back, s, inst), norms_all_cells(fr, s, inst))
  # a frame of observed scores is stored as before
  fo <- draws_to_frame(cum_draws(cs), cs$pf, s)
  co <- frame_compact(fo)
  expect_null(co$persons); expect_equal(dim(co$score), c(120, 6))
  expect_equal(dplyr::arrange(frame_long(co), .data$.draw, .data$id)$score, dplyr::arrange(fo, .data$.draw, .data$id)$score)
  # the cells of the frame carry all of its weight
  sp <- split_cells(fr, inst)
  expect_equal(sum(sp$overall$weight), sum(fr$weight))
  expect_equal(sum(vapply(sp[names(sp) != "overall"], \(x) sum(x$weight), 0)), sum(fr$weight))
})

test_that("project_outcome() equals brms for a cumulative and a gaussian model (needs Stan)", {
  skip_if_not(nzchar(Sys.getenv("NORMPIPE_STAN_TESTS")), "set NORMPIPE_STAN_TESTS to run the tests that fit models")
  skip_if_not_installed("brms")
  inst <- proj_inst(); s <- get_scale(inst, "full_a")
  sim <- simulate_reference(inst, N = 300, seed = 3)
  don <- list(meta = dplyr::mutate(sim$meta, sample = rep(c("quota", "clin"), length.out = 300)), items = sim$items)
  df <- transfer_donor_frame(don, inst)
  ref <- simulate_reference(inst, N = 150, seed = 5)
  rs <- tibble::tibble(id = ref$meta$id, age = ref$meta$age, gender = ref$meta$gender,
                       weight = stats::rgamma(150, 4, 4))
  for (fam in c("cumulative", "gaussian")) {
    fit <- suppressWarnings(fit_transfer("full_a", df, s, inst, family = fam, chains = 1, iter = 400,
                                         refresh = 0, seed = 1))
    pf <- prediction_frames(rs, ref$meta$id, list(ref$items), fit, inst)[[1]]
    pg <- person_groups(pf); G <- nrow(pg$groups); J <- length(s$grid)
    for (lv in list(NULL, "clin")) {
      set.seed(7); fr <- project_outcome(fit, pf, s, n_draws = 12, level = lv)
      set.seed(7); ids <- sort(sample(seq_len(brms::ndraws(fit)), 12))
      nd <- pf; if (!is.null(lv)) nd$sample <- factor(lv, levels = levels(pf$sample))
      obs <- observed_part(pf, fit$normpipe, wt = if (fam == "cumulative") rep(1, 2) else fit$normpipe$w)
      for (d in c(1, 12)) {
        got <- dplyr::filter(fr, .data$.draw == d)
        if (fam == "cumulative") {
          ep <- brms::posterior_epred(fit, newdata = nd, draw_ids = ids)      # draws x persons x categories
          sc <- outer(obs, seq_len(dim(ep)[3]) - 1, `+`) / 4
          want <- tapply(as.vector(pf$weight * ep[d, , ]), list(rep(pg$g, dim(ep)[3]), as.vector(sc)), sum)
        } else {
          # by simulation from brms' own predictive draws of the rest
          set.seed(d); R <- 400
          x <- brms::posterior_predict(fit, newdata = nd[rep(seq_len(nrow(nd)), R), ], draw_ids = ids[d])
          x <- snap_to_grid(pmin(pmax(as.vector(x), fit$normpipe$rest[["min"]]), fit$normpipe$rest[["max"]]) +
                              rep(obs, R), s)
          want <- tapply(rep(pf$weight, R) / R, list(rep(pg$g, R), x), sum)
        }
        want[is.na(want)] <- 0
        have <- tapply(got$weight, list(as.integer(sub("proj_", "", got$id)), got$score), sum)
        have[is.na(have)] <- 0
        cum <- function(m) { full <- numeric(J); names(full) <- s$grid
                             full[match(round(as.numeric(colnames(m)), 6), round(s$grid, 6))] <- colSums(m); cumsum(full) / sum(full) }
        expect_lt(max(abs(cum(have) - cum(want))), if (fam == "cumulative") 1e-10 else 0.01)
        if (fam == "cumulative") expect_equal(sum(have), sum(pf$weight))
      }
    }
    # the average level lies between the donor samples
    m <- vapply(list("quota", "average", "clin"), \(lv) {
      set.seed(7); f <- project_outcome(fit, pf, s, n_draws = 12, level = lv)
      stats::weighted.mean(f$score, f$weight)
    }, 0)
    expect_true(m[2] > min(m[c(1, 3)]) - 1e-9 && m[2] < max(m[c(1, 3)]) + 1e-9)
    # one drawn score per respondent is still available
    set.seed(7); fd <- project_outcome(fit, pf, s, n_draws = 12, type = "draws")
    expect_equal(nrow(fd), 12 * nrow(pf)); expect_null(attr(fd, "persons"))
    expect_error(project_outcome(fit, pf, s, n_draws = 12, type = "draws", shift = 0.2), "distribution")
  }
})
