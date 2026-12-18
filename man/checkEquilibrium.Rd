\name{checkEquilibrium}
\alias{checkEquilibrium}
\alias{checkEquilibrium,ANY-method}
\title{Check stored market equilibria}
\usage{
checkEquilibrium(object, level = c("basic", "full"), tolerance = 1e-6)
}
\arguments{
\item{object}{A structural fit, model result or counterfactual path.}
\item{level}{Use \code{"full"} to also differentiate own-portfolio profits.}
\item{tolerance}{Positive numerical tolerance.}
}
\description{Inspect stored market outcomes without fitting or solving again.
Use \code{\link{calcDiagnostics}} separately to compare fitted and observed moments.}
\details{
A fit supplies the baseline, a model result supplies both stages, and a path
supplies its initial state and each successive outcome. Checks cover
differentiated Bertrand models (Logit, CES, nested, BLP, Linear and LogLin),
differentiated Cournot and monopolistic competition, and Logit capacity limits.
Homogeneous Cournot and Stackelberg checks compare stored prices to inverse
demand and test plant output against physical marginal costs, excluding
numerical boundary penalties. These penalties can leave economic residuals
above tolerance even after solver convergence. Tariffs reduce retained
marginal revenue. At capacity, positive outputs must earn the same
nonnegative marginal profit and zero outputs may earn no more. Stackelberg
leaders anticipate the joint local response of interior followers. Binding
follower constraints, shared leader-follower ownership or a singular system
make this response unavailable.
For differentiated second-score auctions and bargaining, the payment
identity compares stored payments with the model-implied level margin.
It does not test strategic deviations. Compatible trade models use
effective costs and retained revenue.

Stationarity compares actual and implied level margins divided by the maximum
of one, absolute price and absolute cost per active product. Capacity models
use feasibility and the solver's complementarity conditions instead.
The full check perturbs each wholly owned portfolio with rivals fixed under
unconstrained Bertrand pricing. It reports the largest absolute profit gradient
and largest own-profit Hessian eigenvalue. Logit profits use unit market size
and CES profits use unit expenditure. A near-zero eigenvalue is inconclusive.
Passing these local checks does not establish uniqueness or global optimality.
}
\value{A data frame with stage, check, product or portfolio, value, tolerance,
status and message. Only \code{pass} denotes a passed check. Other statuses
are \code{fail}, \code{error}, \code{inconclusive}, \code{not_run} and
\code{unavailable}. Unsupported models report unavailable.}
\seealso{
For a comparison with \code{\link{calcDiagnostics}}, see \dQuote{Calibration fit and diversion} in \code{vignette("Workflow", package = "antitrust")}.
For batch screening, see \dQuote{Merger screens across synthetic markets} in \code{vignette("Models", package = "antitrust")}.
}
\examples{
fit <- calibrate("logit", "bertrand", prices = c(2, 2.2, 2.5),
  shares = c(.35, .25, .20), margins = c(.40, .35, .30),
  ownerPre = LETTERS[1:3], insideSize = 100)
result <- simulate(fit, counterfactual(ownership = c("A", "A", "C")))
checks <- checkEquilibrium(result, "full")
checks[checks$stage == "post", ]
}
