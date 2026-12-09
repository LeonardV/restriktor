\name{calculate_IC_weights}
\alias{calculate_IC_weights}
\alias{calc_ICweights}
\alias{print.goric_ICw}
\title{Calculating IC weights based on IC values (AIC, ORIC, GORIC(A), BIC, SIC, ...)}

\usage{
calculate_IC_weights(IC, hypo_names = NULL)
calc_ICweights(IC, hypo_names = NULL)

\method{print}{goric_ICw}(x, digits = max(3, getOption("digits") - 4), use_scientific = TRUE, \dots)

}
\arguments{
  \item{IC}{A numeric vector or one-column matrix with information criteria (AIC, ORIC, GORIC(A), BIC, SIC,
            \ldots) values of length 'NrHypos', where 'NrHypos' stands for the number of hypotheses/
            models. Missing values (\code{NA}) are not allowed.}
  \item{x}{an object of class \code{goric_ICw}.}
  \item{hypo_names}{Optional. Vector containing 'NrHypos' characters which will be used for labeling the
                    hypothesis. Default: the names of \code{IC} (for a matrix, its row names), 
                    if any; otherwise H1, H2, \ldots}
  \item{use_scientific}{If TRUE (default), a column of the output (IC values, IC weights, 
  or ratios of IC weights) is printed in scientific notation, but only when it contains a 
  non-zero value that would otherwise be printed as zero (given \code{digits}) or a value of 
  1e5 or larger. If FALSE, standard (fixed) notation is always used.}                  
  \item{digits}{the number of decimals to use when printing.}
  \item{\ldots}{no additional arguments for now.}
}
\value{
An object of class \code{goric_ICw}, a list with:
  \item{IC}{the (named) IC values.}
  \item{IC_weights}{the (named) IC weights, which quantify the relative strength of 
  the hypotheses/models: \eqn{\exp(-IC_m/2) / \sum_{m'} \exp(-IC_{m'}/2)}{exp(-IC_m/2) / sum(exp(-IC/2))} 
  (computed such that large differences in IC values do not give \code{NaN}).}
  \item{ratio_IC_weights}{a matrix with the ratios of IC weights: the IC weight of the 
  hypothesis in the row divided by that of the hypothesis in the column (\code{vs_<name>}).}
The \code{print} method shows these in one table.
}
\description{
This function transforms IC values into IC weights: IC values denote the ordering 
of hypotheses/models, while IC weights quantify the relative strength of hypotheses/models.
}

\examples{
IC <- c(1,2,3)
calculate_IC_weights(IC)


## PT weights 
# This examples shows how to calculate PT weights.
# Notably, one is interested in PT weights when the log-likelihood for two or more
# hypotheses are (approximately) equal.
# Then, the comparison between those hypotheses is solely based on the PT values.
# The IC weights will then equal the PT weights.
# In that case, there is support for the overlap (boundary) of these hypotheses.
# Thus, when the IC weights equal the PT weights for a (sub)set of hypotheses,
# then there is support for the overlap (boundary) of these hypotheses.

y <- rnorm(30)
group <- factor(rep(c("A","B","C"), each = 10))
fit.lm <- lm(y ~ -1 + group)
est <- coef(fit.lm)
VCOV_est <- vcov(fit.lm)
H1 <- "groupA < groupB < groupC"
results <- goric(est, VCOV = VCOV_est, hypotheses = list(H1), 
                 comparison = "complement", type = "gorica")
# The IC value is -2 x log-likelihood + 2 x PT, so the PT part of the IC is 2 x PT
# (this gives the same values as results$result$penalty.weights):
calculate_IC_weights(2 * results$result[,3])
}