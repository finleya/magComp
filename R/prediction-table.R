# The last category varies fastest in the output count matrix. Store its
# dictionary once so conversion never has to parse combined category labels.
magcomp_prediction_categories <- function(data)
{
  if(!length(data$category_names)) return(NULL)
  out <- expand.grid(rev(data$category_levels), KEEP.OUT.ATTRS = FALSE,
                     stringsAsFactors = FALSE)
  out <- out[data$category_names]
  for(name in data$category_names)
    out[[name]] <- factor(out[[name]], levels = data$category_levels[[name]],
                          ordered = data$category_ordered[[name]])
  rownames(out) <- colnames(data$counts)
  out
}

as.data.frame.magCompPrediction <- function(x, row.names = NULL, optional = FALSE,
                                          ..., type = NULL, units = NULL,
                                          categories = NULL)
{
  magcomp_check_prediction_args(list(...), "as.data.frame")
  meta <- x$metadata
  if(!identical(meta$summary, "samples"))
    stop("error: conversion requires retained draws; use summary = 'samples'")
  if(is.null(type) && length(meta$type) == 1L) type <- meta$type
  if(!is.character(type) || length(type) != 1L || is.na(type) ||
     !type %in% meta$type)
    stop("error: type must select one available quantity: ", paste(meta$type, collapse = ", "))

  values <- x[[type]]
  magnitude <- type == "magnitude"
  labels <- if(magnitude) "total" else dimnames(values)[[2L]]
  dictionary <- if(magnitude) NULL else meta$category_table
  if(is.null(dictionary)){
    # Older saved predictions retain their combined labels. Magnitude has no
    # category variable; its scalar count/density outputs also need none.
    dictionary <- if(magnitude || "category_table" %in% names(meta) ||
                     !"composition" %in% meta$components)
      data.frame(row.names = labels) else
      data.frame(category = factor(labels, levels = labels), row.names = labels)
  }
  dictionary <- dictionary[labels, , drop = FALSE]

  select_labels <- function(requested, available, field){
    if(is.null(requested)) return(seq_along(available))
    if(!is.atomic(requested) || anyNA(requested) || anyDuplicated(requested))
      stop("error: ", field, " must contain unique, nonmissing labels")
    index <- match(as.character(requested), available)
    if(anyNA(index)) stop("error: unknown ", field, " label(s)")
    index
  }
  u <- select_labels(units, meta$unit_ids, "unit")
  if(is.list(categories)){
    if((length(categories) && is.null(names(categories))) || anyDuplicated(names(categories)) ||
       any(!names(categories) %in% names(dictionary)))
      stop("error: named category selections must identify original category columns")
    keep <- rep(TRUE, length(labels))
    for(name in names(categories)){
      selected <- select_labels(categories[[name]], levels(dictionary[[name]]), "category")
      keep <- keep & dictionary[[name]] %in% levels(dictionary[[name]])[selected]
    }
    j <- which(keep)
  }else{
    j <- select_labels(categories, labels, "category")
  }

  # Subset the array before repeating any labels. Preserve singleton axes.
  index <- lapply(dim(values), seq_len)
  index[[1L]] <- u
  if(!magnitude) index[[2L]] <- j
  values <- do.call(`[`, c(list(values), index, list(drop = FALSE)))
  if(magnitude && !length(j)) values <- numeric(0)
  nu <- length(u)
  nj <- length(j)
  ns <- meta$n_samples
  nc <- meta$n_chains
  category_rows <- rep(rep(j, each = nu), times = ns * nc)
  out <- list(unit = rep(meta$unit_ids[u], times = nj * ns * nc))
  for(name in names(dictionary))
    out[[length(out) + 1L]] <- dictionary[[name]][category_rows]
  names(out) <- c("unit", names(dictionary))
  out <- c(out, list(chain = rep(meta$chain_ids, each = nu * nj * ns),
                    draw = rep(rep(meta$sample_ids, each = nu * nj), times = nc)))
  out[[length(out) + 1L]] <- as.vector(values)
  names(out)[length(out)] <- type

  # Keep the bookkeeping/value names intact when a category has the same name.
  reserved <- c("unit", "chain", "draw", type)
  repaired <- make.unique(c(reserved, names(dictionary)))
  names(out)[seq_along(dictionary) + 1L] <- tail(repaired, ncol(dictionary))
  class(out) <- "data.frame"
  attr(out, "row.names") <- .set_row_names(length(values))
  if(!is.null(row.names)) rownames(out) <- row.names
  out
}

as_tibble.magCompPrediction <- function(x, ..., type = NULL, units = NULL,
                                       categories = NULL)
{
  tibble::as_tibble(as.data.frame(x, type = type, units = units,
                                 categories = categories), ...)
}
