\name{setRetention}
\alias{setRetention}
\alias{getRetention}
\title{Product revenue retention}
\usage{
setRetention(object, retentionPre = NULL, retentionPost = NULL)

getRetention(object, pre = TRUE)
}
\arguments{
\item{object}{An antitrust model or \code{AntitrustFit}.}
\item{retentionPre, retentionPost}{Positive finite product-level revenue retention vectors. Scalars are recycled and named vectors are matched to product labels.}
\item{pre}{Use the state immediately before the selected step (TRUE, the default)
or its outcome (FALSE).}
}
\value{\code{setRetention()} returns the updated object. \code{getRetention()} returns one retention factor per product.}
\description{
A seller that pays an ad valorem charge on its sales keeps only part of the price buyers pay. Revenue retention records the fraction the seller keeps on each product. A factor of one means that the seller receives the full price, and a factor above one represents a subsidy.
}
\details{
For a fitted market, supply \code{revenueRetentionPre} to \code{\link{calibrate}} or \code{\link{specify}} and \code{revenueRetentionPost} to \code{\link{simulate}}. The default is one for each product. An omitted argument preserves the stored factor. On a new model, the post-merger factors inherit their pre-merger values.

\code{setRetention()} changes the stored factors. Ownership, demand and costs are handled separately. If you change retention directly on a fitted legacy model, refresh its \code{mcPre} and \code{mcPost} slots with \code{\link{calcMC}} before calling \code{\link{calcPrices}}. The price solver uses those stored costs.
}
