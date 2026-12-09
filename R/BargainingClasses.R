#' @title \dQuote{Bargaining} Classes
#' @name Bargaining-Classes
#' @aliases Bargaining-class
#' @include AuctionClasses.R
#'
#' @description These classes store the buyer's bargaining power over each
#'   of the k products before and after the merger. The demand model
#'   determines where buyers would turn if agreement failed. The bargaining
#'   methods use those alternatives, ownership and bargaining power to
#'   determine the negotiated price.
#' @section Objects from the Class:
#' Objects can be created by calls of the form \code{new("Bargaining", ...)}.
#' @slot bargpowerPre A length k vector of pre-merger bargaining power parameters.
#' @slot bargpowerPost A length k vector of post-merger bargaining power parameters.
#' @slot prices A length k vector of observed prices.
#' @slot margins  A length k vector of observed margins.


#' @rdname Bargaining-Classes
#' @export
setClass(
  Class = "Bargaining",
  contains = "Bertrand",
  representation = representation(
    bargpowerPre = "numeric",
    bargpowerPost = "numeric",
    prices = "numeric",
    margins = "numeric",
    priceStart = "numeric"
  ),
  prototype = prototype(
    bargpowerPre = numeric(),
    priceStart = numeric()
  ),
  validity = function(object) {
    nprods <- length(object@prices)

    if (length(object@margins) != nprods) {
      stop("'margins' and 'prices' must have the same length")
    }

    if (
      !(all(object@margins > 0, na.rm = TRUE) &&
        all(object@margins <= 1, na.rm = TRUE))
    ) {
      stop("elements of vector 'margins' must be between 0 and 1")
    }

    if (
      !(all(object@bargpowerPre >= 0, na.rm = TRUE) &&
        all(object@bargpowerPre <= 1, na.rm = TRUE))
    ) {
      stop("elements of vector 'bargpowerPre' must be between 0 and 1")
    }

    if (
      !(all(object@bargpowerPost >= 0, na.rm = TRUE) &&
        all(object@bargpowerPost <= 1, na.rm = TRUE))
    ) {
      stop("elements of vector 'bargpowerPost' must be between 0 and 1")
    }

    if (nprods != length(object@priceStart)) {
      stop("'priceStart' must have the same length as 'prices'")
    }
  }
)


#' @rdname Bargaining-Classes
#' @export
setClass(
  Class = "BargainingLogit",
  contains = "Logit",
  representation = representation(
    bargpowerPre = "numeric",
    bargpowerPost = "numeric"
  ),
  prototype = prototype(
    bargpowerPre = numeric()
  ),
  validity = function(object) {
    if (
      !(all(object@bargpowerPre >= 0, na.rm = TRUE) &&
        all(object@bargpowerPre <= 1, na.rm = TRUE))
    ) {
      stop("elements of vector 'bargpowerPre' must be between 0 and 1")
    }

    if (
      !(all(object@bargpowerPost >= 0, na.rm = TRUE) &&
        all(object@bargpowerPost <= 1, na.rm = TRUE))
    ) {
      stop("elements of vector 'bargpowerPost' must be between 0 and 1")
    }
  }
)

#' @rdname Bargaining-Classes
#' @export
setClass(
  Class = "Bargaining2ndLogit",
  contains = "Auction2ndLogit",
  representation = representation(
    bargpowerPre = "numeric",
    bargpowerPost = "numeric"
  ),
  prototype = prototype(
    bargpowerPre = numeric()
  ),
  validity = function(object) {
    if (
      !(all(object@bargpowerPre >= 0, na.rm = TRUE) &&
        all(object@bargpowerPre <= 1, na.rm = TRUE))
    ) {
      stop("elements of vector 'bargpowerPre' must be between 0 and 1")
    }

    if (
      !(all(object@bargpowerPost >= 0, na.rm = TRUE) &&
        all(object@bargpowerPost <= 1, na.rm = TRUE))
    ) {
      stop("elements of vector 'bargpowerPost' must be between 0 and 1")
    }
  }
)


#' @rdname Bargaining-Classes
#' @export
setClass(
  Class = "BargainingLogitALM",
  contains = "BargainingLogit",
  representation = representation(
    parmsStart = "numeric"
  ),
  prototype = prototype(
    normIndex = NA,
    control.slopes = list(
      factr = 1e7
    )
  ),
  validity = function(object) {
    nMargins <- length(object@margins[!is.na(object@margins)])

    if (nMargins < 2 && is.na(object@mktElast)) {
      stop("At least 2 elements of 'margins' must not be NA in order to calibrate demand parameters")
    }

    if (!isTRUE(all.equal(unname(as.vector(object@shareInside)), 1))) {
      stop("sum of 'shares' must equal 1")
    }

    if (length(object@parmsStart) != 2) {
      stop("'parmsStart' must a vector of length 2")
    }
    return(TRUE)
  }
)

#' @rdname Bargaining-Classes
#' @export
setClass(
  Class = "BargainingCES",
  contains = "CES",
  representation = representation(
    bargpowerPre = "numeric",
    bargpowerPost = "numeric"
  ),
  prototype = prototype(
    bargpowerPre = numeric()
  ),
  validity = function(object) {
    if (
      !(all(object@bargpowerPre >= 0, na.rm = TRUE) &&
        all(object@bargpowerPre <= 1, na.rm = TRUE))
    ) {
      stop("elements of vector 'bargpowerPre' must be between 0 and 1")
    }

    if (
      !(all(object@bargpowerPost >= 0, na.rm = TRUE) &&
        all(object@bargpowerPost <= 1, na.rm = TRUE))
    ) {
      stop("elements of vector 'bargpowerPost' must be between 0 and 1")
    }
  }
)

#' @rdname Bargaining-Classes
#' @export
setClass(
  Class = "Bargaining2ndCES",
  contains = "Auction2ndCES",
  representation = representation(
    bargpowerPre = "numeric",
    bargpowerPost = "numeric"
  ),
  prototype = prototype(
    bargpowerPre = numeric()
  ),
  validity = function(object) {
    if (
      !(all(object@bargpowerPre >= 0, na.rm = TRUE) &&
        all(object@bargpowerPre <= 1, na.rm = TRUE))
    ) {
      stop("elements of vector 'bargpowerPre' must be between 0 and 1")
    }

    if (
      !(all(object@bargpowerPost >= 0, na.rm = TRUE) &&
        all(object@bargpowerPost <= 1, na.rm = TRUE))
    ) {
      stop("elements of vector 'bargpowerPost' must be between 0 and 1")
    }
  }
)

#' @rdname Bargaining-Classes
#' @export
setClass(
  Class = "BargainingCESALM",
  contains = "BargainingCES",
  representation = representation(
    parmsStart = "numeric"
  ),
  prototype = prototype(
    parmsStart = numeric()
  ),
  validity = function(object) {
    nMargins <- length(object@margins[!is.na(object@margins)])

    if (nMargins < 2 && is.na(object@mktElast)) {
      stop("At least 2 elements of 'margins' must not be NA in order to calibrate demand parameters")
    }

    if (!isTRUE(all.equal(unname(as.vector(object@shareInside)), 1))) {
      stop("sum of 'shares' must equal 1")
    }

    if (length(object@parmsStart) != 2) {
      stop("'parmsStart' must a vector of length 2")
    }
    return(TRUE)
  }
)
