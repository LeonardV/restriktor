\name{iht-methods}
\alias{conTest-methods}
\alias{iht-methods}
\alias{print.conTest}

\title{Methods for iht}
\description{Print function for objects of class \code{conTest}. 
}

\usage{
\method{print}{conTest}(x, digits = max(3, getOption("digits") - 2), \dots)
}

\arguments{
  \item{x}{an object of class \code{conTest}.} 
  \item{digits}{the number of significant digits to use when printing.}
  \item{\dots}{no additional arguments for now.}
}
  

\value{
The object \code{x}, invisibly. The function is called for its side effect: 
it prints the results of the hypothesis test(s). If the p-values are 
bootstrapped, the number of successful bootstrap draws is shown.
}
  
\examples{
  # unrestricted linear model for ages (in months) at which an 
  # infant starts to walk alone.
  
  # prepare data
  DATA <- subset(ZelazoKolb1972, Group != "Control")
  
  # fit unrestricted linear model
  fit.lm <- lm(Age ~ -1 + Group, data = DATA)
  
  # restricted linear model with restrictions that the walking 
  # exercises would not have a negative effect of increasing the 
  # mean age at which a child starts to walk. 
  fit.con <- restriktor(fit.lm, constraints = "GroupActive < GroupPassive < GroupNo")
  
  iht(fit.con)
}
  