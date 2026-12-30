#' Make a design matrix full rank
#'
#' @description
#' When writing [user-defined methods][method_user] for use with
#' [weightit()], it may be necessary to take the potentially non-full rank
#' `covs` data frame and make it full rank for use in a downstream function.
#' This function performs that operation.
#'
#' @param mat a numeric matrix or data frame to be transformed. Typically this
#'   contains covariates. `NA`s are not allowed.
#' @param with.intercept `logical`; whether an intercept (i.e., a vector of 1s) should be
#'   added to `mat` before making it full rank. If `TRUE`, the intercept will be
#'   used in determining whether a column is linearly dependent on others.
#'   Regardless, no intercept will be included in the output.
#'
#' @returns
#' An object of the same type as `mat` containing only linearly
#' independent columns.
#'
#' @details
#' `make_full_rank()` calls [base::qr()] to find the rank and linearly
#' independent columns of `mat`, which are retained while others are dropped. If
#' `with.intercept` is set to `TRUE`, an intercept column is added to the matrix
#' before calling `qr()`. Note that dependent columns that appear later in `mat`
#' will be dropped first.
#'
#' See example at [`method_user`].
#'
#' @note
#' Older versions would drop all columns that only had one value. With
#' `with.intercept = FALSE`, if only one column has only one value, it will not
#' be removed, and it will function as though there was an intercept present; if
#' more than one column has only one value, only the first one will remain.
#'
#' @seealso [`method_user`], [model.matrix()]
#'
#' @examples
#' set.seed(1234)
#' n <- 20
#' c1 <- rbinom(n, 1, .4)
#' c2 <- 1 - c1
#' c3 <- rnorm(n)
#' c4 <- 10 * c3
#' mat <- data.frame(c1, c2, c3, c4)
#'
#' make_full_rank(mat) #keeps c1 and c3
#'
#' make_full_rank(mat, with.intercept = FALSE) #keeps c1, c2, and c3

#' @export
make_full_rank <- function(mat, with.intercept = TRUE) {

  if (is.data.frame(mat)) {
    if (!all_apply(mat, is.numeric)) {
      arg::err("all columns in {.arg mat} must be numeric")
    }

    mat <- as.matrix(mat)
    is.mat <- FALSE
  }
  else if (is.matrix(mat)) {
    if (!is.numeric(mat)) {
      arg::err("{.arg mat} must be a numeric matrix")
    }

    is.mat <- TRUE
  }
  else {
    arg::err("{.arg mat} must be a numeric matrix or data frame")
  }

  arg::arg_no_NA(mat)

  keep <- rep.int(TRUE, ncol(mat))

  #If intercept is to be included in check, add column of 1s
  if (with.intercept) {
    mat_qr <- qr(cbind(1, mat))
    keep[mat_qr$pivot[-seq_len(mat_qr$rank)] - 1L] <- FALSE
  }
  else {
    mat_qr <- qr(mat)
    keep[mat_qr$pivot[-seq_len(mat_qr$rank)]] <- FALSE
  }

  mat <- mat[, keep, drop = FALSE]

  if (is.mat) {
    return(mat)
  }

  as.data.frame(mat)
}
