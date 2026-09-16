fdrbench_packages <- c(
  "MASS", "Matrix", "mvtnorm", "survival", "ncvreg", "glmnet", "knockoff"
)

load_fdrbench_packages <- function(packages = fdrbench_packages) {
  unavailable <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(unavailable) > 0) {
    stop(
      "Install the missing packages before continuing: ",
      paste(unavailable, collapse = ", "),
      call. = FALSE
    )
  }
  invisible(lapply(packages, library, character.only = TRUE))
}
