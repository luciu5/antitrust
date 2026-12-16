#' Construct a fitted model from a package-specific specification
#'
#' Use \code{calibrate_model()} with observations or \code{specify_model()}
#' with structural parameters. The specification class selects the constructor.
#' @param spec A specification from \code{\link{model_spec}} or a loaded extension.
#' @param ... Named inputs to the selected constructor. Choose demand, conduct,
#'   variant and policy when creating the specification.
#' @details These S3 generics preserve the fitted objects and simulation
#'   methods of the selected package. Load the package defining a saved
#'   specification before using it. Supported operations depend on the model.
#'   Calls returned by \code{update(fit, evaluate = FALSE)} identify the
#'   originating calibration function even if other packages are attached.
#' @return The selected constructor's fitted object. For antitrust models,
#'   an \code{AntitrustFit}.
#' @seealso \code{\link{calibrate}}, \code{\link{specify}}, \code{\link{supportedModels}}
#' @examples
#' spec <- antitrust::model_spec("logit", "bertrand")
#' fit <- calibrate_model(spec, prices = c(2, 2.2, 2.5),
#'   shares = c(.35, .25, .2), margins = c(.4, .35, .3),
#'   ownerPre = LETTERS[1:3])
#' known <- specify_model(spec, prices = c(2, 2.2, 2.5),
#'   parameters = list(alpha = -1.5, meanval = c(3, 2.5, 2)),
#'   ownerPre = LETTERS[1:3])
#' @export
calibrate_model <- function(spec, ...) {
    .check_construction_args(...length(), ...names())
    UseMethod("calibrate_model")
}

#' @rdname calibrate_model
#' @export
specify_model <- function(spec, ...) {
    .check_construction_args(...length(), ...names())
    UseMethod("specify_model")
}

.check_construction_args <- function(n, keys) {
    if (!n) return(invisible(NULL))
    if (is.null(keys) || anyNA(keys) || any(!nzchar(keys)) || anyDuplicated(keys))
        stop("Model inputs must have unique, nonempty names.")
    selectors <- intersect(keys, c("demand", "conduct", "policy", "variant", "interface"))
    if (length(selectors))
        stop("Set these fields only in the model specification: ", paste(selectors, collapse = ", "))
}

#' @export
calibrate_model.default <- function(spec, ...) {
    stop("No calibration method for '", class(spec)[1L],
         "'. Use a model specification and load the package that defines it.")
}

#' @export
specify_model.default <- function(spec, ...) {
    stop("No specification method for '", class(spec)[1L],
         "'. Use a model specification and load the package that defines it.")
}

#' @export
calibrate_model.antitrust_model_spec <- function(spec, ...) {
    calibrate(demand = spec, ...)
}

#' @export
specify_model.antitrust_model_spec <- function(spec, ...) {
    specify(demand = spec, ...)
}
