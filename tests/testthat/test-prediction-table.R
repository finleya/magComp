test_that("long tables preserve category definitions and every draw", {
  for(nested in c(FALSE, TRUE)){
    fit <- magcomp_prediction_draws(batch_test_fit(nested = nested), 3)
    fit$data$category_ordered["B"] <- TRUE
    pred <- fitted(fit, target = "observation", type = c("density", "count"),
                   summary = "samples")
    before <- .Random.seed
    tab <- as.data.frame(pred, type = "density")
    expect_identical(.Random.seed, before)
    expect_named(tab, c("unit", if(nested) c("A", "B") else "A", "chain", "draw", "density"))
    expect_identical(tab$density, as.vector(pred$density))
    expect_identical(unique(tab$draw), pred$metadata$sample_ids)
    expect_identical(unique(tab$chain), pred$metadata$chain_ids)
    expect_identical(levels(tab$A), fit$data$category_levels$A)
    if(nested) expect_true(is.ordered(tab$B))
    # Match each labeled row against its original array position independently.
    category <- if(nested) paste(tab$A, tab$B, sep = ":") else as.character(tab$A)
    index <- cbind(match(tab$unit, dimnames(pred$density)[[1]]),
                   match(category, dimnames(pred$density)[[2]]),
                   match(tab$draw, pred$metadata$sample_ids),
                   match(tab$chain, pred$metadata$chain_ids))
    expect_identical(tab$density, pred$density[index])
    expect_identical(as.data.frame(tibble::as_tibble(pred, type = "density")), tab)
    expect_error(as.data.frame(pred), "select one available quantity")
    expect_identical(as.data.frame(pred, type = "count")$count, as.vector(pred$count))

    areas <- data.frame(id = fit$data$unit_levels, stand = rep(c("west", "east"), 4),
                        area = seq_len(8))
    for(type in c("density", "total", "proportion")){
      agg <- standSummary(pred, areas, id, stand, area, type = type, summary = "samples")
      long <- as.data.frame(agg)
      expect_identical(agg$metadata$category_table, pred$metadata$category_table)
      expect_identical(long[[type]], as.vector(agg[[type]]))
      # Sums across categories and summaries across chains match array arithmetic.
      total <- aggregate(long[[type]], long[c("unit", "draw", "chain")], sum)
      original <- apply(agg[[type]], c(1, 3, 4), sum)
      ix <- cbind(match(total$unit, agg$metadata$unit_ids),
                  match(total$draw, agg$metadata$sample_ids),
                  match(total$chain, agg$metadata$chain_ids))
      expect_equal(total$x, original[ix])
    }
  }
})

test_that("selection precedes expansion and keeps ordered category levels", {
  fit <- magcomp_prediction_draws(batch_test_fit(nested = TRUE), 4)
  pred <- fitted(fit, type = "density", summary = "samples")
  full <- as.data.frame(pred)
  sub <- as.data.frame(pred, units = c(8, 2), categories = list(A = "b", B = c("1", "3")))
  expected <- full[full$unit %in% c("8", "2") & full$A == "b" & full$B %in% c("1", "3"), ]
  sort_rows <- function(x) x[order(x$chain, x$draw, x$A, x$B, x$unit), ]
  expect_equal(unname(as.matrix(sort_rows(sub))), unname(as.matrix(sort_rows(expected))))
  expect_identical(unique(sub$unit), c("8", "2"))
  expect_identical(levels(sub$B), levels(full$B))
  expect_equal(nrow(as.data.frame(pred, units = character())), 0)
  expect_equal(nrow(as.data.frame(pred, categories = character())), 0)
  expect_equal(as.data.frame(pred, categories = "b:1")$density,
               as.vector(pred$density[, "b:1", , ]))
  expect_error(as.data.frame(pred, units = "absent"), "unknown unit")
  expect_error(as.data.frame(pred, categories = list(B = "absent")), "unknown category")
  expect_error(as.data.frame(pred, categories = list(absent = "b")), "original category")
  expect_error(as.data.frame(pred, units = c(1, 1)), "unique")
  expect_error(as.data.frame(pred, units = NA), "nonmissing")
  expect_error(as.data.frame(fitted(fit, type = "density")), "retained draws")
})

test_that("magnitude, composition, and single-chain objects convert consistently", {
  for(component in c("magnitude", "composition")){
    fit <- magcomp_prediction_draws(batch_test_fit(component = component, chains = 1L, point = TRUE), 1)
    quantity <- if(component == "magnitude") "magnitude" else "proportion"
    pred <- fitted(fit, type = quantity, target = "observation", summary = "samples")
    tab <- as.data.frame(pred)
    expect_identical(tab[[quantity]], as.vector(pred[[quantity]]))
    expect_true(all(tab$chain == "chain1"))
    expect_identical(unique(tab$draw), pred$metadata$sample_ids)
    if(component == "magnitude"){
      expect_named(tab, c("unit", "chain", "draw", "magnitude"))
      areas <- data.frame(id = fit$data$unit_levels, ha = 1)
      agg <- standSummary(pred, areas, id, represented_area = ha, summary = "samples")
      expect_named(as.data.frame(agg), c("unit", "chain", "draw", "density"))
    }else{
      pred$proportion[1, , 1] <- NA_real_
      pred$proportion[2, 1, 1] <- 0
      expect_identical(as.data.frame(pred)$proportion, as.vector(pred$proportion))
    }
  }
})

test_that("category labels need no parsing and conflicting column names are repaired", {
  fit <- magcomp_prediction_draws(batch_test_fit(nested = TRUE), 4)
  pred <- fitted(fit, type = "density", summary = "samples")
  dict <- pred$metadata$category_table
  levels(dict$A) <- c("a:one", "b two", "c")
  names(dict) <- c("unit", "density")
  pred$metadata$category_table <- dict
  tab <- as.data.frame(pred)
  expect_named(tab, c("unit", "unit.1", "density.1", "chain", "draw", "density"))
  expect_identical(levels(tab$unit.1), c("a:one", "b two", "c"))
  pred$metadata$category_table <- NULL
  old <- as.data.frame(pred)
  expect_named(old, c("unit", "category", "chain", "draw", "density"))
  expect_identical(old$density, tab$density)
})

test_that("prediction batching carries the same category dictionary", {
  fit <- magcomp_prediction_draws(batch_test_fit(nested = TRUE), 4)
  grid <- fit$data$unit_data
  grid$prediction_id <- seq_len(nrow(grid))
  set.seed(1)
  pred <- predict(fit, grid, unit = prediction_id, type = "density", target = "observation",
                  summary = "samples", n_draws = 4, batch_size = 2)
  tab <- tibble::as_tibble(pred)
  expect_identical(tab$density, as.vector(pred$density))
  expect_identical(pred$metadata$category_table,
                   fitted(fit, type = "density", summary = "samples")$metadata$category_table)
})


test_that("aggregating only magnitude from a full model adds no category column", {
  fit <- batch_test_fit()
  pred <- fitted(fit, type = "magnitude", summary = "samples")
  areas <- data.frame(id = fit$data$unit_levels, ha = 1)
  agg <- standSummary(pred, areas, id, represented_area = ha, summary = "samples")
  expect_named(as.data.frame(agg), c("unit", "chain", "draw", "density"))
  expect_equal(as.data.frame(agg)$density, as.vector(agg$density))
})
