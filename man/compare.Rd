\name{compare}
\alias{compare}
\alias{comparison_data}
\alias{comparison_data,Bertrand-method}
\alias{comparison_data,Cournot-method}
\alias{comparison_data,CounterfactualPath-method}
\alias{comparison_state}
\alias{comparison_bertrand}
\title{Compare solved market outcomes}
\description{Read predictions from saved equilibria. Multiple inputs report final levels
side by side. A single input compares each stage with its initial equilibrium.}
\usage{
compare(..., outcomes = c("price", "quantity", "profit", "consumer_welfare",
  "government_revenue"), market = TRUE, reference = c("auto", "initial",
  "previous", "final"), tier = NULL, scenario = NULL,
  index = c("paasche", "laspeyres"), from = NULL, to = NULL)
comparison_data(object, request)
comparison_bertrand(object, request)
comparison_state(id, price, quantity = NULL, profit = NULL,
  government_revenue = NULL, active = TRUE, market = "market",
  tier = "single", weight = quantity, price_unit = "price", margin = NULL)
}
\arguments{
\item{...}{A solved result or path, named results, or a named list.}
\item{outcomes}{Any subset of the defaults, or product-level \code{"margin"}.}
\item{market}{Aggregate within market and tier. FALSE keeps products. For the state constructor supply market identifiers.}
\item{reference}{Use final predictions, changes from each object's initial state,
or changes from the preceding step. Auto selects final for multiple objects and initial otherwise.}
\item{tier}{Optional tier identifier.}
\item{scenario}{One label or a named character vector indexed by input names.}
\item{index}{For changes, weight both prices by target or reference quantities respectively.}
\item{from,to}{Optional reference and target integers or unique step labels instead of reference. Zero is initial.}
\item{object,request}{Extension interface. A result and the collector's options list.}
\item{id,price,quantity,profit,government_revenue,active,weight,price_unit,margin}{Product identifiers, prices, quantities, variable profits, fiscal receipts, activity flags, basket weights, price units and fractional margins.}
}
\details{
Supports differentiated Logit and CES Bertrand, Cournot and monopolistic competition,
nested Bertrand, AIDS, second-score Logit auctions (conditional prices), homogeneous Cournot and Stackelberg, paths and registered extensions.
Use comparable units and scales. Product identifiers are local to each object.
With several named results, the default price column gives levels.
Use \code{reference = "initial"} for percentage changes from each baseline,
or \code{reference = "previous"} for incremental changes along a path.
After entry a Paasche index needs the entrant's missing baseline price.
Final market prices are unit values using each final sales mix. For changes,
pre and post are weighted mean prices for one fixed basket. A missing required
price makes the index unavailable. Quantities, variable profits and government
revenue are totals over active products. Joint plant profit is market-only.
Consumer welfare is minus monetary compensating variation, never a level.
Final tables label this change from each object's own initial state.
Unavailable scope, scale or endpoint pairs yield missing values. Multi-step
welfare is evaluated directly for supported unchanged-demand logit paths only.
No compensation is added across steps. Percent changes require positive baselines.
}
\value{A long data frame keyed by object, step, reference_step, market, tier,
entity and outcome. Step 0 is the original baseline. Final levels refer to the
same step and have only post populated. Inspect pre, post, delta, pct, basis,
unit, status and reason. Draw-based extensions report means of within-draw
statistics and requested and valid counts. The print method shows selected
measures. Extension methods return lists of pre and post state data frames and
optional scalar welfare, or collections of steps or draws.}
\examples{
fit <- specify("logit", "bertrand", prices = c(2, 2.2), ownerPre = c("A", "B"),
  parameters = list(alpha = -1, meanval = c(2.3, 2.4)))
deal <- counterfactual(ownership = c(Prod2 = "A"), label = "Merger")
path <- simulate(fit, add_step(deal, costs = c(Prod2 = -.10), label = "Savings"))
compare(path)
compare(deal = result_at(path, 1), savings = final_result(path), reference = "initial")
compare(deal = result_at(path, 1), savings = final_result(path), market = FALSE)
}
