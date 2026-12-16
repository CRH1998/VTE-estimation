################################################################################
#                           Surival multiplier bootstrap                       #
################################################################################
#                                                                              #
#  This script is used to construct the bootstrap-based test for the survival  #
#  U-statistic.                                                                #
#                                                                              #
################################################################################
#                                                                              #
#                               Dependencies                                   #
#                                                                              #
# This script does not depend on any other scripts                             #
################################################################################



# Literal integral implementation for independent numerical verification.
#' Title
#'
#' @param object object of class "survival_cf"
#' @param n_boot number of bootstrap replicates
#' @param alpha significance level for the test
#' @param distribution distribution of the multipliers for the multiplier bootstrap. 
#' Can be "normal" or "rademacher".
#' @param seed seed for the random number generator, for reproducibility
#' @param multipliers if supplied, a matrix of multipliers for the multiplier bootstrap. 
#' If NULL, multipliers will be generated according to the specified distribution.
#' @param return_boot boolean indicating whether to return the bootstrap statistics. 
#' If FALSE, only the test results are returned.
#'
#' @returns A list containing the test statistic, estimate, p-value, 
#' rejection decision, critical value, significance level, 
#' number of bootstrap replicates, distribution of multipliers, 
#' whether any observations were clipped, and optionally the bootstrap statistics.
#' @export
#'
#' @examples
multiplier_test <- function(object, n_boot = 999L, alpha = 0.05,
                            distribution = c("normal", "rademacher"),
                            seed = NULL, multipliers = NULL, return_boot = TRUE) {
  
  #-----------------------------------------------------------------------------
  # Check inputs
  #-----------------------------------------------------------------------------
  distribution <- match.arg(distribution)
  stopifnot(alpha > 0, alpha < 1)
  
  #-----------------------------------------------------------------------------
  # Sample n_boot*object$n multipliers for the multiplier bootstrap, if not supplied by the user.
  #-----------------------------------------------------------------------------
  if (is.null(multipliers)) {
    stopifnot(n_boot >= 1L, n_boot == as.integer(n_boot))
    multipliers <- # Select multipliers for the multiplier bootstrap.
      if (distribution == "normal") matrix(stats::rnorm(object$n * n_boot), object$n)
      else matrix(sample(c(-1, 1), object$n * n_boot, replace = TRUE), object$n)
  } else {
    stopifnot(is.matrix(multipliers), nrow(multipliers) == object$n,
              ncol(multipliers) > 0, all(is.finite(multipliers)))
    n_boot <- ncol(multipliers)
    distribution <- "user-supplied"
  }
  
  
  # Calculate the bootstrap statistics for each set of multipliers.
  boot <- quadratic_statistic(object, multipliers)
  
  # Plus-one Monte Carlo p-value; this does not imply exact finite-sample size.
  p_value <- (1 + sum(boot >= object$statistic)) / (n_boot + 1)
  
  # Order-statistic critical value aligned with that p-value (strict rejection).
  k <- ceiling((1 - alpha) * (n_boot + 1))
  critical <- if (k > n_boot) Inf else sort(boot, partial = k)[k]
  list(statistic = object$statistic, 
       estimate = object$estimate,
       p_value = p_value, 
       reject = p_value <= alpha,
       critical_value = critical, 
       alpha = alpha, 
       n_boot = n_boot,
       distribution = distribution, 
       clipped = any(object$diagnostics$clipped),
       bootstrap = if (return_boot) boot else NULL)
}