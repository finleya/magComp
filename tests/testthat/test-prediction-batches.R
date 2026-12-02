batch_test_fit <- function(component = "full", chains = 2L, nested = FALSE,
                           process = "none", point = FALSE)
{
  set.seed(1)
  units <- data.frame(id = 1:8, x = seq(-1, 1, length.out = 8),
    east = rep(c(0, 0.5, 1, 1.5), each = 2), north = rep(c(0, 0.3), each = 2, times = 2),
    year = rep(0:1, 4), stand = rep(1:4, each = 2), area = seq(0.05, 0.2, length.out = 8),
    baf = rep(c(2, 4), 4))
  rows <- merge(units, expand.grid(A = c("a", "b", "c"), B = 1:3))
  rows$B <- ordered(rows$B)
  rows$count <- rpois(nrow(rows), exp(1 + rows$x / 2))
  data <- do.call(magCompData, list(data = rows, unit = "id", tree_count = "count",
    categories = if(nested) c("A", "B") else "A",
    design = if(point) pointSampling(baf) else fixedArea(area)))
  mag <- ~ x
  leading <- ~ x
  child <- ~ x
  if(process != "none"){
    space <- if(process == "time") "nngp(east, north, year, cov_model = 'sep_exp'" else
      paste0(process, "(east, north")
    mag <- as.formula(paste0("~ x + iid(stand, name = 'group') + ", space, ", name = 'space')"))
    leading <- as.formula(paste0("~ x + factor_iid(stand, K = 1, name = 'group') + factor_",
      space, ", K = 2, name = 'space')"))
    child <- as.formula(paste0("~ x + x:factor_", space, ", K = 1, name = 'space')"))
  }
  comp <- leading
  if(nested){
    parent <- as.formula(paste("A", paste(deparse(leading), collapse = " ")))
    conditional <- as.formula(paste("B | A", paste(deparse(child), collapse = " ")))
    comp <- magCompComposition(parent, conditional)
  }
  magComp(data, magnitude = if(component == "composition") NULL else mag,
    composition = if(component == "magnitude") NULL else comp,
    family = if(point) pointBasalArea() else fixedAreaStems(),
    priors = if(component == "composition") magCompPriors() else
      magCompPriors(magnitude = list(size = c(shape = 2, rate = 0.1))),
    control = magCompControl(n_samples = 48, n_burn = 8, n_thin = 2,
      n_chains = chains, chain_seeds = seq_len(chains), verbose = FALSE))
}

test_that("batching preserves selected draws, metadata, and optional effects", {
  for(chains in 1:2) for(component in c("magnitude", "composition", "full")){
    fit <- batch_test_fit(component, chains, nested = TRUE, process = "nngp")
    before <- serialize(fit, NULL)
    args <- list(object = fit, newdata = fit$data$unit_data, n_draws = 7,
                 summary = "samples", keep_effects = TRUE)
    expected <- do.call(predict, args)
    for(size in c(1, 3, 7, 100)){
      actual <- do.call(predict, c(args, list(batch_size = size)))
      expect_equal(actual$metadata, expected$metadata)
      for(q in expected$metadata$type) expect_equal(actual[[q]], expected[[q]])
      expect_equal(samples(actual), samples(expected))
      expect_equal(samples(actual, type = "combined"), samples(expected, type = "combined"))
      expect_equal(attr(samples(actual, start = 2, thin = 2), "sample_info")$draw_ids,
                   actual$metadata$sample_ids[c(2, 4, 6)])
    }
    expect_identical(serialize(fit, NULL), before)
    one <- predict(fit, fit$data$unit_data[1,,drop = FALSE], summary = "samples",
                    batch_size = 1, n_draws = 3)
    expect_equal(one$metadata$n_draws, 3 * chains)
    expect_equal(one$metadata$unit_ids, fit$data$unit_levels[1])
  }
})

test_that("batched observations use matching size and composition draws", {
  for(chains in 1:2) for(point in c(FALSE, TRUE)){
    fit <- batch_test_fit(chains = chains, point = point)
    n <- 7L
    ids <- as.integer(floor((seq_len(n) - 0.5) * 20 / n) + 1L)
    mu <- predict(fit, fit$data$unit_data, n_draws = n, summary = "samples")
    counts <- array(0L, c(8L, 3L, n, chains))
    means <- array(mu$count, dim(counts))
    prob <- array(mu$proportion, dim(counts))
    size <- array(fit$backend$nb_size_samples, c(1L, 20L, chains))
    set.seed(1)
    for(first in seq(1, n, by = 3)) for(ch in seq_len(chains))
      for(s in first:min(first + 2, n)) for(i in 1:8){
        total <- rnbinom(1, size = size[1,ids[s],ch], mu = sum(means[i,,s,ch]))
        counts[i,,s,ch] <- rmultinom(1, total, prob[i,,s,ch])
      }
    set.seed(1)
    observed <- predict(fit, fit$data$unit_data, target = "observation",
                         n_draws = n, batch_size = 3, summary = "samples")
    expect_equal(as.numeric(observed$count), as.numeric(counts))
    expect_type(observed$count, "integer")
    expect_equal(observed$density, sweep(observed$count, 1, fit$data$sampler_area, "/"))
    total <- apply(counts, c(1, 3, 4), sum)
    expect_equal(as.numeric(observed$magnitude), as.numeric(total / fit$data$sampler_area))
    expect_equal(observed$metadata$n_positive_draws, setNames(rowSums(matrix(total > 0, 8)), fit$data$unit_levels))
    set.seed(1)
    again <- predict(fit, fit$data$unit_data, target = "observation",
                     n_draws = n, batch_size = 3, summary = "samples")
    expect_identical(observed, again)
    set.seed(1)
    density <- predict(fit, fit$data$unit_data, target = "observation", type = "density",
                       n_draws = n, batch_size = 3, summary = "samples")
    expect_identical(density$density, observed$density)
  }
})

test_that("batched summaries pool draws and handle zero totals, rather than averaging quantiles", {
  for(component in c("magnitude", "composition", "full")) for(chains in 1:2){
    fit <- batch_test_fit(component, chains)
    new <- fit$data$unit_data
    new$area <- c(1e-10, 0.001, 0.005, 0.1, 0.2, 0.3, 0.4, 0.5)
    args <- list(object = fit, newdata = new, target = "observation", n_draws = 7, batch_size = 3)
    if(component == "composition"){
      args$total_count <- c(0, 0, 1, 2, 3, 4, 5, 6)
      args$type <- c("proportion", "density", "count")
    }
    set.seed(1)
    draws <- do.call(predict, c(args, list(summary = "samples")))
    set.seed(1)
    means <- do.call(predict, args)
    set.seed(1)
    quantiles <- do.call(predict, c(args, list(summary = "quantile", probs = c(0.025, 0.5, 0.975))))
    table <- summary(draws)
    for(q in draws$metadata$type){
      rows <- table[table$quantity == q,]
      expect_equal(as.numeric(means[[q]]), rows$mean)
      expect_equal(as.numeric(quantiles[[q]]), as.numeric(as.matrix(rows[,c("q2_5", "q50", "q97_5")])))
    }
    expect_equal(means$metadata$n_positive_draws, draws$metadata$n_positive_draws)
    expect_equal(means$metadata$zero_total_probability, draws$metadata$zero_total_probability)
    expect_true(all(matrix(draws$count, nrow = nrow(new))[1,] == 0))
    if(component != "magnitude") expect_true(all(is.na(means$proportion[1,])))
    if(component != "composition"){
      links <- data.frame(id = c(new$id, new$id[1]), stand = c(rep(1:2, 4), 2), ha = 1)
      stand <- standSummary(draws, links, unit = id, group = stand, represented_area = ha, summary = "samples")
      expect_equal(stand$metadata$sample_ids, draws$metadata$sample_ids)
      expect_equal(unique(summary(stand)$n_draws), 7 * chains)
      expect_true(all(is.finite(summary(stand)$mean)))
    }
  }
})

test_that("new shared inputs and space-time effects remain aligned across batches", {
  for(process in c("gp", "nngp", "time")){
    fit <- batch_test_fit(nested = TRUE, process = process)
    new <- fit$data$unit_data[c(1, 1, 1, 1),]
    new$id <- 21:24
    new$east[3:4] <- 0.7
    new$north[3:4] <- 0.2
    new$year[3:4] <- 2
    new$stand[3:4] <- 5
    set.seed(1)
    pred <- predict(fit, new, summary = "samples", n_draws = 7, batch_size = 3, keep_effects = TRUE)
    raw <- samples(pred)
    combined <- samples(pred, type = "combined")
    info <- attr(combined, "info")
    for(i in 1:4){
      row <- which(info$component == "magnitude" & info$unit == as.character(new$id[i]))
      expected <- exp(combined[[row]] + new$x[i] * raw$magnitude$coefficients["x",,])
      expect_equal(as.numeric(pred$magnitude[i,,]), as.numeric(expected))
    }
    for(q in c("magnitude", "proportion")){
      values <- matrix(pred[[q]], nrow = 4)
      expect_equal(values[1,], values[2,])
      expect_equal(values[3,], values[4,])
    }
    expect_equal(dim(raw$composition$blocks[["B|A"]]$terms$space$scores), c(4L, 1L, 7L, 2L))
    set.seed(1)
    observed <- predict(fit, new, target = "observation", summary = "samples", n_draws = 7, batch_size = 3)
    expect_true(any(observed$count[3,,,] != observed$count[4,,,]))
  }
})

test_that("draw batching preserves joint GP and NNGP conditional covariance", {
  for(process in c("gp", "nngp")){
    fit <- batch_test_fit(component = "magnitude", chains = 1, process = process)
    # Freeze the posterior so an independent conditional-Gaussian calculation
    # checks the distribution of new effects, especially cross-location covariance.
    fit <- magComp:::magcomp_subset_prediction_draws(fit, rep(1L, 4000))
    fit$backend$magnitude_process_effect_samples$space[] <- 0
    fit$backend$magnitude_process_variance_samples$space[] <- 1
    fit$backend$magnitude_process_covariance_samples$space[] <- 1
    new <- fit$data$unit_data[1:2,]
    new$id <- 21:22
    new$east <- c(0.7, 0.75)
    new$north <- c(0.2, 0.25)
    coords <- rbind(fit$magnitude$process_terms[[2]]$coords, as.matrix(new[,c("east", "north")]))
    R <- exp(-as.matrix(dist(coords)))
    obs <- seq_len(nrow(coords) - 2)
    unseen <- tail(seq_len(nrow(coords)), 2)
    covariance <- R[unseen,unseen] - R[unseen,obs] %*% solve(R[obs,obs], R[obs,unseen])
    set.seed(1)
    pred <- predict(fit, new, type = "magnitude", summary = "samples", batch_size = 137, keep_effects = TRUE)
    effects <- samples(pred, type = "effects")$magnitude$terms$space$effects
    expect_lt(max(abs(rowMeans(effects))), 0.05)
    expect_lt(max(abs(cov(t(effects)) - covariance)) / max(diag(covariance)), 0.10)
  }
})

test_that("invalid batch sizes fail and an unsplit call preserves seeded output", {
  fit <- batch_test_fit()
  for(size in list(0, -1, NA_real_, NaN, Inf, 1.5, TRUE, "3", numeric(0), c(1, 2)))
    expect_error(predict(fit, fit$data$unit_data, batch_size = size), "batch_size must be")
  set.seed(1)
  expected <- predict(fit, fit$data$unit_data, target = "observation", summary = "samples")
  for(size in c(20, 100)){
    set.seed(1)
    expect_identical(predict(fit, fit$data$unit_data, target = "observation",
                             summary = "samples", batch_size = size), expected)
  }
})
