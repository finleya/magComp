test_that("explicit prediction IDs label draws without changing their values", {
  for(component in c("magnitude", "composition", "full")) for(chains in 1:2){
    fit <- batch_test_fit(component, chains, nested = TRUE)
    grid <- fit$data$unit_data
    grid$prediction_id <- rev(seq_len(nrow(grid))) + 100L
    for(target in c("expected", "observation")) for(batch in list(NULL, 3L)){
      args <- list(object = fit, newdata = grid, target = target,
        summary = "samples", n_draws = 7, batch_size = batch)
      if(component == "composition") args$total_count <- seq_len(nrow(grid))
      set.seed(1)
      original <- do.call(predict, args)
      rng <- .Random.seed
      set.seed(1)
      labeled <- do.call(predict, c(args, list(unit = "prediction_id")))
      expect_identical(.Random.seed, rng)
      expect_identical(labeled$metadata$unit_ids, as.character(grid$prediction_id))
      for(quantity in original$metadata$type){
        expect_identical(unname(labeled[[quantity]]), unname(original[[quantity]]))
        expect_identical(dimnames(labeled[[quantity]])[[1]], as.character(grid$prediction_id))
      }
    }
    expect_identical(
      predict(fit, grid, unit = prediction_id, type = if(component == "composition") "proportion" else "magnitude"),
      predict(fit, grid, unit = "prediction_id", type = if(component == "composition") "proportion" else "magnitude")
    )
    grid$id <- NULL
    expect_identical(predict(fit, grid, unit = prediction_id)$metadata$unit_ids,
                     as.character(grid$prediction_id))
    grid$prediction_id <- paste0("cell_", grid$prediction_id)
    expect_identical(predict(fit, grid, unit = prediction_id)$metadata$unit_ids,
                     grid$prediction_id)
  }
})

test_that("explicit IDs align named totals and area-weighted summaries", {
  fit <- batch_test_fit("composition", nested = TRUE)
  grid <- fit$data$unit_data
  grid$prediction_id <- seq_len(nrow(grid)) + 100L
  totals <- setNames(11:18, grid$prediction_id)
  set.seed(1)
  pred <- predict(fit, grid, unit = prediction_id, total_count = rev(totals),
                  target = "observation", type = c("count", "density"),
                  summary = "samples", n_draws = 7)
  set.seed(1)
  reference <- predict(fit, grid, total_count = unname(totals),
                       target = "observation", type = c("count", "density"),
                  summary = "samples", n_draws = 7)
  expect_identical(unname(pred$count), unname(reference$count))

  # A cell can contribute the same draws, with different areas, to two stands.
  areas <- data.frame(prediction_id = c(108:101, 101),
                      stand = c(rep(1:2, each = 4), 1), area = seq_len(9) / 100)
  actual <- standSummary(pred, areas, unit = prediction_id, group = stand,
                          represented_area = area, summary = "samples")
  areas$id <- grid$id[match(areas$prediction_id, grid$prediction_id)]
  expected <- standSummary(reference, areas, unit = id, group = stand,
                            represented_area = area, summary = "samples")
  expect_identical(actual$density, expected$density)
  expect_identical(actual$metadata$represented_area, expected$metadata$represented_area)
  expect_identical(actual$metadata$aggregation$unit_ids, as.character(grid$prediction_id))
  expect_setequal(summary(pred)$unit, as.character(grid$prediction_id))
})

test_that("prediction labels preserve repeated process inputs and retained effects", {
  for(process in c("gp", "nngp", "time")){
    fit <- batch_test_fit(nested = TRUE, process = process)
    grid <- fit$data$unit_data[c(1, 1, 2, 3), ]
    grid$east <- grid$east + 0.05
    grid$prediction_id <- c(4L, 2L, 1L, 3L)
    args <- list(object = fit, newdata = grid, summary = "samples",
                  target = "observation", keep_effects = TRUE,
                  n_draws = 5, batch_size = 2)
    set.seed(1)
    original <- do.call(predict, args)
    rng <- .Random.seed
    set.seed(1)
    pred <- do.call(predict, c(args, list(unit = "prediction_id")))
    expect_identical(.Random.seed, rng)
    expect_identical(unname(pred$density), unname(original$density))
    for(type in c("effects", "combined")){
      actual <- samples(pred, type = type)
      expected <- samples(original, type = type)
      expect_identical(unlist(actual, use.names = FALSE),
                       unlist(expected, use.names = FALSE))
      if(type == "combined"){
        info <- attr(actual, "info")
        expect_setequal(info$unit, as.character(grid$prediction_id))
      }else{
        expect_identical(dimnames(actual$magnitude$terms$group$effects)[[1]],
                         as.character(grid$prediction_id))
      }
    }
    expect_setequal(summary(pred)$unit,
                    as.character(grid$prediction_id))
    expect_identical(predict(fit, grid, unit = prediction_id, type = "magnitude",
      summary = "mean")$metadata$unit_ids, as.character(grid$prediction_id))
    expect_identical(predict(fit, grid, unit = prediction_id, type = "magnitude",
      summary = "quantile")$metadata$unit_ids, as.character(grid$prediction_id))
  }
})

test_that("explicit prediction ID errors are clear and defaults stay compatible", {
  fit <- batch_test_fit("magnitude")
  grid <- fit$data$unit_data
  expect_identical(predict(fit, grid), predict(fit, grid, unit = NULL))
  grid$id <- rep("plot", nrow(grid))
  expect_identical(predict(fit, grid)$metadata$unit_ids, make.unique(grid$id))
  expect_error(predict(fit, grid, unit = id), "must be unique")
  expect_error(predict(fit, grid, unit = prediction_id), "column not found")
  expect_error(predict(fit, grid, unit = c(id, x)), "one column")
  expect_error(predict(fit, grid, unit = ""), "one column")
  grid$prediction_id <- seq_len(nrow(grid))
  grid$prediction_id[1] <- NA
  expect_error(predict(fit, grid, unit = prediction_id), "missing IDs")
  grid$prediction_id <- c("", letters[2:nrow(grid)])
  expect_error(predict(fit, grid, unit = prediction_id), "empty IDs")
  grid$prediction_id <- as.list(seq_len(nrow(grid)))
  expect_error(predict(fit, grid, unit = prediction_id), "must be a vector")
  grid$prediction_id <- matrix(seq_len(nrow(grid)), ncol = 1)
  expect_error(predict(fit, grid, unit = prediction_id), "must be a vector")
  grid$id <- NULL
  rownames(grid) <- paste0("row", seq_len(nrow(grid)))
  expect_identical(predict(fit, grid)$metadata$unit_ids, rownames(grid))
  rownames(grid) <- NULL
  expect_identical(predict(fit, grid)$metadata$unit_ids, paste0("new", seq_len(nrow(grid))))
})
