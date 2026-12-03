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
