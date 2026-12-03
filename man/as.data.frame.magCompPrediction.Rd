\name{as.data.frame.magCompPrediction}
\alias{as.data.frame.magCompPrediction}
\alias{as_tibble.magCompPrediction}
\title{Convert response draws to a long table}
\description{
Arrange retained response draws from \code{fitted()}, \code{predict()}, or
\code{standSummary()} as a data frame or tibble for grouped calculations.
Conversion preserves values and draw alignment; it does not generate new draws.
}
\usage{
\method{as.data.frame}{magCompPrediction}(x, row.names = NULL,
  optional = FALSE, ..., type = NULL, units = NULL, categories = NULL)

\method{as_tibble}{magCompPrediction}(x, ..., type = NULL,
  units = NULL, categories = NULL)
}
\arguments{
\item{x}{A \code{magCompPrediction} object created with \code{summary = "samples"}.}
\item{row.names}{Optional row names for the data frame.}
\item{optional}{Accepted for compatibility with \code{as.data.frame()}. Column names are described below.}
\item{...}{For \code{as_tibble()}, arguments passed to \code{tibble::as_tibble()}
  after conversion, such as \code{.name_repair}. No additional arguments are
  used by the data-frame method.}
\item{type}{One quantity stored in \code{x}, such as \code{"density"},
  \code{"magnitude"}, or \code{"proportion"}. May be omitted when \code{x}
  contains only one quantity.}
\item{units}{Optional vector of unit IDs to include, matched by value rather
  than row position. Numeric IDs are matched as character labels.}
\item{categories}{Optional vector of combined category labels, or a named list
  selecting levels of the original category columns, for example
  \code{list(species = "pine", dbh_class = c("10-20", "20-30"))}.
  Omitted category columns include all levels.}
}
\value{
One row per unit, category combination, retained draw, and chain, with columns
\code{unit}, the original category variables, \code{chain}, \code{draw}, and
one value column named by \code{type}. Category variables retain their factor
levels and ordered status. Magnitude quantities have no category columns.

\code{unit} contains character labels: prediction IDs for location results,
reporting-group IDs for \code{standSummary()}, or \code{"all"} for a pooled
summary. \code{chain} retains chain labels, including for a single chain.
\code{draw} identifies the position within the original retained chain,
including when prediction uses a subset. The pair \code{chain}, \code{draw}
identifies a joint draw across units and categories.

Rows follow array storage order: unit varies fastest, then category,
then draw, then chain. Requested unit and combined-category ordering is
preserved; named category selections follow the model's category order.
Zero and missing values are retained.

If a category column conflicts with \code{unit}, \code{chain}, \code{draw},
or the value-column name, numeric suffixes are added to category-column names
using \code{make.unique()}. Saved predictions from older versions without
category metadata instead supply a single \code{category} column with the
combined labels.
}
\details{
Arrays remain the native storage. Long tables repeat labels and need more
memory. Aggregate location draws with \code{standSummary()} before converting
when only stand or forest results are needed. \code{units} and \code{categories}
subset the array before expansion. The tibble method requires the optional
\pkg{tibble} package; the data-frame method uses base R.

Keep \code{chain} and \code{draw} in the grouping variables while computing
margins, totals, proportions, or diversity. Summarize across draws only after
these calculations. For diversity of a stand's pooled distribution, sum its
category densities within each draw, normalize, and apply the diversity
function. Averaging diversity calculated separately at prediction cells
answers a different question about average local diversity.

Use \code{summary(x)} for means and intervals, and \code{samples(fit)} for
parameter and latent-effect draws.
}
\examples{
\dontrun{
forest <- standSummary(predictions, data = grid, unit = prediction_id,
                       represented_area = area, summary = "samples")
long <- as.data.frame(forest, type = "density")

# With tidyverse: sum species within each DBH class and joint draw.
library(dplyr)
forest_dbh <- tibble::as_tibble(forest, type = "density") |>
  group_by(unit, dbh_class, chain, draw) |>
  summarise(density = sum(density), .groups = "drop")

forest_dbh |>
  group_by(unit, dbh_class) |>
  summarise(mean = mean(density),
            q2_5 = quantile(density, 0.025),
            q97_5 = quantile(density, 0.975), .groups = "drop")

# Select before expanding all stand/category draws.
tibble::as_tibble(stands, type = "density", units = c("north", "south"),
                  categories = list(species = "pine"))
}
}
\seealso{\code{\link{magCompPrediction}}, \code{\link{standSummary}},
\code{\link[=summary.magCompPrediction]{summary}}, \code{\link{samples}}.}
