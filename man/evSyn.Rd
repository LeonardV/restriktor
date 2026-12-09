\name{evSyn}
\alias{evSyn}
\alias{evsyn}
\alias{evSyn_est}
\alias{evSyn_LL}
\alias{evSyn_ICvalues}
\alias{evSyn_ICweights}
\alias{evSyn_ICratios}
\alias{evSyn_gorica}
\alias{evSyn_escalc}
\alias{print.evSyn}
\alias{print.summary.evSyn}
\alias{summary.evSyn}
\alias{evSyn_variability}
\alias{print.evSyn_variability}
\alias{plot.evSyn}
\alias{evSyn}
\alias{leave1studyout}
\alias{leave1studyout.evSyn}
\alias{leave1studyout.default}

\title{GORIC(A) Evidence synthesis}
\description{GORIC(A) evidence synthesis aggregates the evidence for theory-based 
hypotheses from multiple studies that may use diverse designs to investigate the 
same central theory.

Two approaches are available for combining studies: the added-evidence approach 
(default; recommended for combining conceptual replications) and the equal-evidence 
approach (motivated by a data-pooling perspective). The latter only equals 
data pooling when the studies render (nearly) the same estimates; see Details.

With \code{CI = TRUE} (or afterwards with \code{\link{evSyn_CI}}), confidence intervals are 
computed for the final (aggregated) results. This regards the confidence interval of the aggregated evidence, not of pooled parameter 
estimates (as done in meta-analysis). Since aggregated evidence changes with the combined sample size, the 
aggregated evidence and its interval may be at another location than the study-/analysis-specific 
evidence and their intervals (it is not a weighted average, as it is for pooled parameter estimates; 
so, unlike in a meta-analysis, the aggregated evidence does not need to lie in between the 
study-specific evidence).

The function \code{leave1studyout} performs a leave-one-study-out sensitivity (outlier) analysis 
on a fitted \code{evSyn} object: it re-runs the evidence synthesis S times, each 
time omitting one study, and reports which hypothesis is preferred in each 
reduced set.
}


\usage{
# I try to guess the input type.
evSyn(object, input_type = NULL, \ldots)

# The evSyn_xxx() functions below are internal functions: they are called by 
# evSyn() (depending on the type of input) and are NOT exported, so they 
# cannot be called directly. They are listed here to show which arguments 
# can be specified in evSyn() for each type of input (via its dots argument), 
# and their defaults.

# input: Parameter estimates and covariance matrix
evSyn_est(object, \ldots, VCOV = list(), hypotheses = list(),
          type_ev = c("added", "equal", "average"), 
          comparison = c("unconstrained", "complement", "none"),
          hypo_names = c(), priorICweights = NULL, priorICweights_study = FALSE,
          type = c("gorica", "goricac"), 
          order_studies = c("input_order", "ascending", "descending"),
          study_names = c(), study_sample_nobs = NULL, 
          study_nr_nuis_param = NULL, study_weights = NULL,
          penalty_factor = 2, CI = FALSE, CI_level = 0.95, CI_B = 1000L)

# input: Log-likelihood and penalty values
evSyn_LL(object, \ldots, PT = list(), type_ev = c("added", "equal", "average"),
         hypo_names = c(), priorICweights = NULL, priorICweights_study = FALSE,
         type = c("goric", "goricc", "gorica", "goricac"),
         order_studies = c("input_order", "ascending", "descending"),
         study_names = c(), study_weights = NULL, penalty_factor = 2)

# input: GORIC(A), ORIC, AIC values
evSyn_ICvalues(object, \ldots, type_ev = c("added", "average"), 
               hypo_names = c(), priorICweights = NULL, priorICweights_study = FALSE,
               type = c("goric", "goricc", "gorica", "goricac"), 
               order_studies = c("input_order", "ascending", "descending"), 
               study_names = c(), study_weights = NULL)

# input: AIC or ORIC or GORIC or GORICA weights; or (Bayesian) posterior 
# model probabilities
evSyn_ICweights(object, \ldots, type_ev = c("added", "average"), 
                hypo_names = c(), priorICweights = NULL, priorICweights_study = FALSE,
                type = c("goric", "goricc", "gorica", "goricac"),
                order_studies = c("input_order", "ascending", "descending"), 
                study_names = c(), study_weights = NULL)

# input: Ratio of AIC or ORIC or GORIC or GORICA weights; or 
# Bayes factors
evSyn_ICratios(object, \ldots, type_ev = c("added", "average"), 
               hypo_names = c(), priorICweights = NULL, priorICweights_study = FALSE,
               type = c("goric", "goricc", "gorica", "goricac"),
               order_studies = c("input_order", "ascending", "descending"), 
               study_names = c(), study_weights = NULL)

# input: result from the goric() function
# Note that this is a wrapper function for evSyn_LL.
evSyn_gorica(object, \dots, type_ev = c("added", "equal", "average"), 
             hypo_names = c(), priorICweights = NULL, priorICweights_study = FALSE,
             order_studies = c("input_order", "ascending", "descending"), 
             study_names = c(), study_weights = NULL,
             CI = FALSE, CI_level = 0.95, CI_B = 1000L)

# input: Result from the escalc() function from the metafor package (or a 
# regular data.frame using the same labelling). 
# Note that this is a wrapper function for evSyn_est.
evSyn_escalc(data, yi_col = "yi", vi_cols = "vi", study_sample_nobs = "ni", 
             type = NULL, cluster_col = c("trial", "study", "author", "authors", 
             "Trial", "Study", "Author", "Authors"), outcome_col = NULL, \ldots)

\method{print}{evSyn}(x, digits = max(3, getOption("digits") - 4), \dots)

\method{summary}{evSyn}(object, probs = c(0, .25, .50, .75, 1), 
        variability = isTRUE(object[["show_variability"]]), \dots)

evSyn_variability(object, probs = c(0, .25, .50, .75, 1))

\method{print}{evSyn_variability}(x, digits = max(3, getOption("digits") - 4), \dots)

\method{print}{summary.evSyn}(x, digits = max(3, getOption("digits") - 4), \dots)  

\method{plot}{evSyn}(x, output_type = "gorica_weights", xlab = NULL, 
xlab_unordered = NULL, angle_x = 30, \dots)

\method{leave1studyout}{evSyn}(object, \dots)
}

\arguments{
  \item{object}{Currently, the following objects can be processed:
    \itemize{
      \item a list of vectors with (standardized) parameter estimates (the \code{VCOV} argument is required);   
      \item a list of vectors with log-likelihood values (the \code{PT} argument is required);
      \item a list of vectors with GORIC(A) values;
      \item a list of vectors with GORIC(A) weights;
      \item a list of vectors with ratios of GORIC(A) weights (versus a reference hypothesis / central theory);
      \item a list of objects of class goric (output of \code{\link{goric}}, one per study), 
      for example, when the studies are analysed with \code{goric()} on fitted models (e.g., \code{lm} 
      or \code{lavaan} objects). Then, the log-likelihood and penalty values (and the penalty factor) of 
      these objects are used (as with the input type \code{"ll_pt"}). All objects should contain the same 
      hypotheses and the same safeguard hypothesis: it is checked that they 
      contain the same number of hypotheses (an error otherwise). If all objects contain the same 
      hypothesis names, the hypotheses are combined by name (so, they do not need to be in the same order; 
      the order of the first object is used). If the names of the hypotheses differ, a message is given 
      and the evidence is synthesized per position (that is, the first 
      hypotheses of all studies, the second ones, etc.);
      \item a data.frame of class escalc from the \pkg{metafor} package or a regular data.frame using the same labelling;
    }
    In the case of the first or last option, \code{evSyn} will calculate the GORICA (incl. log-likelihood and penalty) for each study using \code{goric}.
  
  Missing values (\code{NA}) are not allowed, and every study should contain the same number 
  of hypotheses. Infinite values are only possible when the IC weights can still be determined: 
  a log-likelihood value of \code{-Inf} or an IC value of \code{Inf} (the hypothesis then has an IC 
  weight of 0 in that study, and thus in the aggregated results), but not for every hypothesis (in 
  one study or another); a log-likelihood value of \code{Inf}, an IC value of \code{-Inf}, and 
  negative or infinite ratios of IC weights give an error. Likewise, an error is given when each 
  hypothesis has an IC weight (or a ratio of IC weights) of 0 in at least one study, since the 
  aggregated IC weights cannot be determined then.
  If the vectors with log-likelihood values, IC values, IC weights, or ratios of 
  IC weights are named in every study, the names determine which values belong together 
  (not the positions): the studies should then contain the same names, possibly in a 
  different order (the order of the first study is used). For log-likelihood values with penalty 
  values (\code{PT}), see \code{PT} for how these two are lined up. Likewise, sets of hypotheses (argument \code{hypotheses}) with the same 
  names in a different order are lined up by name. For a list of goric objects, the 
  objects should be based on the same \code{comparison}.
  With (standardized) parameter estimates as input, \code{Heq = TRUE} can be used when 
  there is one hypothesis which is compared to its complement (see \code{\link{goric}}).
  }
  
  \item{input_type}{
  \code{character} (a single character string) Specifies the type of input provided to the function. 
  The \code{evSyn_xxx()} functions mentioned below are internal functions (called by \code{evSyn}; not exported). 
  Valid options are:
  \describe{
    \item{\code{"est_vcov"}}{Indicates that the input consists of estimates and covariance matrices. Invokes the \code{evSyn_est()} function.}
    \item{\code{"ll_pt"}}{Indicates that the input consists of log-likelihoods and penalty values. Invokes the \code{evSyn_LL()} function.}
    \item{\code{"icvalues"}}{Indicates that the input consists of IC values. Invokes the \code{evSyn_ICvalues()} function.}
    \item{\code{"icweights"}}{Indicates that the input consists of information criterion (IC) weights. Invokes the \code{evSyn_ICweights()} function.}
    \item{\code{"icratios"}}{Indicates that the input consists of IC weights ratios (versus a reference hypothesis / central theory). Invokes the \code{evSyn_ICratios()} function. 
    The reference hypothesis does not have to be part of the set of hypotheses, nor to be the same in every study: if not all studies 
    contain a ratio of 1 for one and the same hypothesis, the ratios are rescaled to a common reference hypothesis from the set (with a message). 
    This does not affect the (cumulative and final) IC weights and their ratios.}
    \item{\code{"gorica"}}{Indicates that the input is a list of objects of class goric from the \code{goric} function 
    (of type gorica, goricac, goric, or goricc; \code{"goric"}, \code{"goricc"}, and \code{"goricac"} are accepted as well). 
    Invokes the \code{evSyn_gorica()} function.}
    \item{\code{"escalc"}}{Indicates that the input is of class escalc from the \pkg{metafor} package (or a regular data.frame using the same labelling). Invokes the \code{evSyn_escalc()} function.}
  }
  If \code{input_type} is \code{NULL}, the function attempts to infer the input type based on the structure of the \code{object} and other arguments. 
  For a list of numeric vectors without \code{VCOV} or \code{PT}: the input is treated as IC weights when the values 
  of each study sum to 1; as ratios of IC weights when each study contains a value of exactly 1 (the reference 
  hypothesis) and no negative values; and as IC values otherwise. Since IC values (and differences in IC values) 
  can contain a 1 as well, and rounded IC weights do not sum to exactly 1, a message is given when the type rests 
  on such an assumption; specify \code{input_type} to avoid a wrong guess.
}
  
  \item{VCOV}{a list of covariance matrices of the (standardized) parameter estimates 
  of interest.} 
  
  \item{PT}{a list of vectors with penalty values (one vector per study); required when 
  \code{object} contains log-likelihood values. The log-likelihood and penalty values of a 
  hypothesis in a study are kept together: 
  if both the log-likelihood values (\code{object}) and the penalty values are named (in every 
  study), they are lined up by name (the names should then be the same). 
  If only one of the two is named, the values are lined up by the names of that one (using the 
  order of the first study), and the values of the other one are taken to be in the same order per 
  study, so they are re-ordered in the same way (with a message when the order of a study is 
  changed). If the other one is named in some of the studies only, this cannot be done 
  unambiguously and an error is given. To avoid any ambiguity, use the same names in both (or no names).}
  
  \item{x}{an object of class \code{evSyn}}

  \item{type_ev}{type of evidence-synthesis approach: Added-evidence approach 
  (\code{type_ev = "added"}; default), Equal-evidence approach (\code{type_ev = "equal"}), or
  Average-evidence approach (\code{type_ev = "average"}). For combining (conceptual 
  replication) studies, the added-evidence approach is recommended; when the studies can 
  be pooled, one can additionally apply the GORIC(A) to meta-analyzed estimates. 
  The average-evidence approach is meant for multiple analyses of the same data 
  (e.g., a multiverse analysis). See details for more information. Notably, when the input is a list of i) GORIC(A) values, ii) GORIC(A) weights, 
  or iii) ratios of GORIC(A) weights, equal-evidence approach is not possible 
  (the added-evidence approach is then used instead).}

  \item{type}{If \code{"gorica"}, a proxy for the log-likihood is calculated by assuming that 
  the parameter estimates (of interest) are multivariate normally distributed. 
  %Then, either the unbiased covariance matrix of the estimates (based on 'N'; e.g., for an lm object) is used
  %or the biased one obtained via the vcov function (e.g., for a \code{lavaan} object). 
  %In the latter case, a corresponding message will be printed. 
  If \code{"goricac"}, then the small-sample-size correction is applied. 
  It should be a single character string. For a list of goric objects as input, the type is that of 
  the goric objects (the argument is then not needed; a type that differs from that of the objects gives an error).}

  \item{hypotheses}{When applying the same set of hypotheses to each study, 
  the syntax structure should be as follows: "hypotheses = list(H1, H2, \ldots)". 
  However, if a different set of hypotheses is applied to each study, the syntax 
  structure should be as follows: hypotheses = list(set1 = list(H11, H12), set2 = list(H21, H22)).
  See \code{\link{goric}} how to specify the hypotheses syntax or see the example 
  section below.}

  \item{comparison}{denotes the failsafe hypothesis; one can choose from "unconstrained", "complement", and "none".
  If "\code{none}", the model is only compared against the models provided by the user.
  By default, if one user-specified hypothesis, "\code{comparison = 'complement'}"; 
  if multiple user-specified hypotheses, "\code{comparison = 'unconstrained'}".
  Note that the complement can only be computed for one model/hypothesis at a time.} 

  \item{hypo_names}{character vector for labelling the hypotheses. By default, the
  names are set to H1, H2, \ldots; for a list of goric objects as input, the names of the 
  hypotheses in the first goric object are used (e.g., including \code{unconstrained} or 
  \code{complement} for the safeguard hypothesis).}

  \item{priorICweights}{vector of prior IC weights, which represent the prior belief for the specified hypotheses. 
  By default, equal prior IC weights are used (i.e., 1/(#hypotheses)). 
  (This argument was called \code{priorWeights} before; that name is still accepted, with a warning.) 
  The values are used in the order of the hypotheses; if the vector is named, e.g., 
  \code{c(H2 = .9, H1 = .1)}, the names determine to which hypothesis each value belongs 
  (the names should then be exactly the names of the hypotheses). 
  Notably, in case the prior IC weights do not sum to 1, they will be rescaled such that they do; 
  the prior IC weights thus reflect the relative a priori likeliness of the hypotheses, and can be seen as 
  prior model 'probabilities'/likeliness.
  %% For now, like this; if code changes, then perhaps:
  %In the case of ratios of IC weights ('icratios'), the ratio of prior weights should be given.
  %In that case, they do not sum to 1; and 
  %the ratio of weights for the reference hypothesis equals 1.
  Notably, the priorICweights will be used in the cumulative and final results of evidence synthesis.
  They will not be used in ordering the studies with 'order_studies' = \code{"ascending"} or \code{"descending"}; 
  this will be based equal a priori likeliness of the hypotheses.
  Notably, with quite unequal priorICweights (or study_weights), 
  the hypothesis used for sorting/ordering can differ from the one that is preferred in the final weighted result. 
  When the prior IC weights are unequal (i.e., specified by the user), they are shown in the print output 
  (as a column, e.g., \code{prior GORICA weights}, right before the final IC weights) and in the summary 
  (as a row right before the final IC weights). Notably, they are used in the cumulative and final (aggregated) IC weights and 
  their ratios, but not in the study-specific IC weights and ratios (nor in the measures of variability based on 
  these), the IC values, the log-likelihood and penalty values, and the log-likelihood weights. Hence, the 
  study-specific results reflect the data of each study only, and the prior IC weights are counted once in the 
  aggregated results (for the added approach with equal study weights, the final ratio of IC weights equals the 
  ratio of the prior IC weights times the product of the study-specific ratios of IC weights). 
  To also use them in the study-specific results, see \code{priorICweights_study}.}

  \item{priorICweights_study}{logical; only relevant with unequal prior IC weights (\code{priorICweights}). 
  If \code{FALSE} (default), the prior IC weights are only used in the cumulative and final (aggregated) 
  IC weights and their ratios; the study-specific IC weights and ratios of IC weights (and the measures of 
  variability and the plots based on these) then reflect the data of each study only. 
  If \code{TRUE}, the prior IC weights are also used in the study-specific IC weights and ratios of IC 
  weights, and thus in the measures of variability and the plots (\code{plot()}, \code{evSyn_forest()}) 
  based on these. Then, the study-specific results are on the same footing as the final ones, which can 
  make it easier to see how the final result comes about (e.g., when a hypothesis with a high prior IC 
  weight is preferred in the final result, but not in the separate studies based on the data only).
  In both cases, the cumulative and final IC weights use the prior IC weights only \emph{once} (not once 
  per study): these are not computed from the study-specific IC weights, but from the (weighted) sums 
  (or averages) of the IC values, to which the prior IC weights are added once. Hence, the final results 
  do not depend on this argument. The print output and the summary state which choice is used.}
  
  \item{output_type}{a plot option (a single character string). If "\code{gorica_weights}" (default), 
  a plot with the cumulative goric(a)
  weights and goric(a) weights per study is displayed. If "\code{ll_weights}",
  a plot with the cumulative log-likelihood weights and log-likelihood weights 
  per study is displayed.}
  
  \item{xlab_unordered}{a character vector specifying the original (unordered) 
  study labels. This argument should be used when studies have been re-ordered using
  \code{order_studies}. The labels will be reordered internally to match the 
  plotting order.}
  
  \item{angle_x}{numeric value specifying the angle (in degrees) of the x-axis 
  labels; by default, angle_x = 30. Useful when labels are long and overlap.}
  
  \item{study_names}{
  a character vector specifying the names or labels of the individual (unordered) studies.
  When provided, these names will be used throughout the output, including in 
  tables, summaries, and plots (in place of numeric study indices).
  The names must be unique (they identify the studies in the output and in the plots) and 
  non-missing; duplicated names give an error.
  If \code{NULL} (default), studies are automatically numbered 
  (1, 2, ..., S) following the order determined by \code{order_studies}.}

  \item{penalty_factor}{The penalty factor adjusts the penalty in the GORIC(A) formula
  (GORIC(A) = -2 x log-likelihood + penalty_factor x penalty); by default, 2. 
  It is used in all studies and in the evidence synthesis (see also \code{\link{goric}}). 
  For goric objects as input, the penalty factor used in these objects is used 
  (which must be the same for all objects).}

  \item{CI}{only for input consisting of (standardized) estimates and their covariance 
  matrices (input type \code{"est_vcov"} or \code{"escalc"}) or of goric objects 
  (input type \code{"gorica"}): if \code{TRUE}, confidence 
  intervals (CIs) of the aggregated evidence are computed, that is, for the final (aggregated) GORICA 
  values, GORICA weights, and ratios of GORICA weights, using \code{\link{evSyn_CI}} with the parametric 
  bootstrap (\code{method = "boot"}); for \code{type_ev = "average"} and for dependent studies 
  (\code{cluster}), the studies/analyses cannot be bootstrapped independently, and \code{method = "mc"} 
  of \code{\link{evSyn_CI}} is used instead (see there). They are printed as extra columns (lower and upper bound) for the 
  final weights in the print output, as extra rows in the final results of the summary, and, 
  for the ratios of weights, in the conclusion. Defaults to \code{FALSE}; the CIs can also be 
  computed afterwards with \code{evSyn_CI(object)}, see \code{\link{evSyn_CI}} for other options 
  (as \code{\link{goric_CI}} for \code{\link{goric}}). For \code{type_ev = "average"}, the CIs are 
  available as well: the analyses (of the same data) are then treated as dependent (by default, 
  fully dependent; see the argument \code{rho} of \code{\link{evSyn_CI}}, and its arguments 
  \code{data} and \code{fit_fun} for a joint bootstrap). They are not available for the other input types 
  (which contain no information about the sampling variability); then, a message is given (with 
  \code{cluster} and \code{dependence = "rve"}, CIs are also available for log-likelihood and penalty values as input). 
  The state of the random number generator is the same afterwards as without the CIs. 
  See also \code{\link{evSyn_forest}} for a forest-type plot of the study-specific and final 
  ratios of weights with their CIs (in that plot, no CI is shown for the final ratio when 
  \code{type_ev = "average"}).}

  \item{CI_level}{the confidence level of the CIs (default 0.95).}

  \item{CI_B}{the number of bootstrap draws (per study) used for the CIs (default 1000).}

  \item{study_sample_nobs}{a numeric vector specifying the sample size (\code{n}) 
  for each study; only needed if \code{type = "goricac"}. 
  In case the input is a escalc object (or a dataframe), it is inherited from the 
  'study_sample_nobs' column, which by default is labelled "ni".}
  
  \item{study_nr_nuis_param}{a numeric vector (or a scalar, if the same for all
  studies) specifying for each study the number of nuisance parameters, that
  is, the number of parameters in the study's model that are not in its
  estimate vector (e.g., the residual variance); only needed if
  \code{type = "goricac"}. See \code{nr_nuis_param} in \code{\link{goric}}.}
  
  \item{study_weights}{ 
  a numeric vector specifying the weight for each study; all weights must be larger than 0. 
  The weights are used in the (input) order of the studies; if the vector is named and 
  \code{study_names} is specified, the names determine to which study each weight belongs (otherwise the names are ignored, with a warning). 
  Only the relative sizes of the weights matter: the weights are not rescaled and 
  the results are the same for, for example, \code{c(1, 2, 1)}, \code{c(.25, .5, .25)}, 
  and \code{c(.75, 1.5, .75)}. 
  If the weights do not sum to 1 or S (the number of studies/analyses), 
  a message is given to make the user aware of this.
  It is in the same order as the studies/analyses in \code{object} 
  (i.e., the input order, also when \code{order_studies} changes the order of the studies in the output;
  so, do not re-order the study weights yourself). For example, with three studies, 
  \code{study_weights = c(1, 2, 1)} and \code{order_studies = c(3, 1, 2)}, the second study 
  has weight 2, and it is shown in the third row of the output.
  When the study weights are unequal, \code{summary()} shows them (rescaled to sum to 1) next to 
  the study-specific IC weights, in the order of the output.
  If \code{NULL} (default), all studies are assumed to have equal weight. 
  Note that study-specific sample size is already taken into account via 'VCOV'.
  When provided, the study weights will be used to conduct weighted evidence synthesis.
  %Weighted evidence synthesis is possible when the GORIC(A) values can be calculated.
  %That is, it is not possible when the input consists of IC weights or IC weights ratios
  %(i.e., 'input_type' = \code{"icweights"} or \code{"icratios"});
  %then, the study weights cancel out.
  Notably, the study weights will be used in the cumulative and final results of evidence synthesis, 
  namely in calculating the (cumulative and final) IC weights (and ratios of IC weights): 
  in the added-evidence approach, these are based on weighted sums of the IC values; 
  in the equal-evidence approach, on a weighted sum of the log-likelihood values and a weighted average of the penalty values; 
  and, in the average-evidence approach, on weighted averages of the IC values.
  When the input consists of IC weights or ratios of IC weights, the study weights act as powers of these.
  The study weights are not used in the IC values themselves (which thus still equal 
  -2 x log-likelihood + penalty_factor x penalty), nor in the log-likelihood and penalty values, 
  nor in the log-likelihood weights. 
  Hence, with unequal study weights, the IC weights are not the IC weights of the reported IC values. 
  They will not be used in the ordering of the studies/analyses itself (which happens if 'order_studies' = \code{"ascending"} or \code{"descending"}). 
  The re-ordering will be based on the height of support for each study, thus assuming equal study weights.
  Notably, with quite unequal study_weights (or priorICweights), 
  the hypothesis used for sorting/ordering can differ from the one that is preferred in the final weighted result. 
  }

  \item{order_studies}{
  either a i) character string or ii) numeric vector:
  i) A character string that determines how studies are ordered in the output and plots. 
  If \code{"input_order"} (default), studies are displayed in the order they were 
  provided. If \code{"ascending"} or \code{"descending"}, studies are ordered based 
  on the ascending or descending support for the preferred hypothesis, 
  respectively. 
  In this case, the order will be determined using equal a priori likeliness of the hypotheses
  and equal study weights.
  ii) A numeric vector with length the number of studies (S). 
  This vector then gives the ordering of studies to be used, which one could base on, 
  say, year of the study.
  Notably, when order_studies equals "input_order", the ordering 1:S is used.
  All study-specific and cumulative output is returned in this order; 
  the element \code{order_studies} of the output gives, for each row, the position of that study in the input 
  (see Value). Other arguments per study (e.g., \code{study_weights}) remain in the input order. 
  With a two-level evidence synthesis (\code{cluster} with \code{dependence = "cluster"}), the units in 
  the output are the clusters: \code{"ascending"} and \code{"descending"} then order the clusters, while a 
  numeric vector (which regards the studies) is not used (the clusters are then shown in their input 
  order, with a message).}
  
  \item{xlab}{a vector specifying custom labels for the x-axis (be aware that 
  study ordering may be changed based on \code{order_studies}). The length of 
  the vector must match the number of studies in the dataset. If not provided, 
  the x-axis labels default to a sequence from 1 to the number of studies 
  (possibly re-ordered based on \code{order_studies}).}

  \item{data}{an object of class "escalc" from the \pkg{metafor} package or a regular data.frame using the same labelling.}

  \item{cluster_col}{a character string specifying the column in \code{data} that 
  contains the cluster/study identifier. Observations within the same cluster/study should 
  share the same value in this column. 
  When not specified, the function looks for a column with one of the following names:
  "trial", "study", "author", "authors", "Trial", "Study", "Author", or "Authors" 
  (the first one found is used). This column should not contain missing values.
  }
  
  \item{outcome_col}{a column name in \code{data} containing the outcome 
  identifiers/labels for each observation within a cluster/study. 
  The hypothesis/-es should be based on this labelling.
  By default (i.e., if 'outcome_col' is null), the function assumes that the 
  parameter label used in the hypothesis is 
  "theta" 
  % ms juist via deze de labels voor de hypo opgeven!
  (one outcome variable); 
  when there is additionally a column called 'outcome', it will use that as the outcome identifier,
  employing its unique levels/values as the labels (more outcome variables).
  If 'outcome_col' is not null but user-specified, then the labeling should be based
  on the unique level(s)/value(s) in the corresponding data column.
  Notably, outcome_col is related to the labeling; 
  the column with estimates is referred to as 'yi_col' and is, 
  by default, set to "yi".
  Without an outcome column, there should be one row per study. 
  For more information, see Examples 6a to 6d below.
  }
  
  \item{yi_col}{a character string specifying the column in \code{data} that 
  contains the outcome values / estimates for each observation. 
  The default is \code{"yi"}.
  For more information, see Examples 6a to 6d below.
  }
  
  \item{vi_cols}{a character vector specifying the columns in \code{data} that 
  contain the variance and covariance values for each observation. The default is, 
  in the case of one outcome variable, \code{"vi"};
  in the case of multiple (namely, O) variables, \code{c("v1i", ..., "vOi")}.
  When specifying other column names for multiple outcomes, give one column per outcome 
  (otherwise, \code{"v1i"}, \ldots, \code{"vOi"} are used); 
  for studies with one outcome, the first element of \code{vi_cols} is used. 
  Hence, with multiple outcomes and the columns \code{"v1i"}, \ldots, \code{"vOi"} in the data, 
  \code{vi_cols} does not need to be specified. 
  With multiple outcomes, the O rows of a study and these O columns together form the covariance 
  matrix of its estimates: row j of a study contains the (co)variances of outcome j with the outcomes 
  of column 1, \ldots, O (so, the variance of outcome j is in column j). The rows of a study should 
  thus be in the same order as the (co)variance columns (as in escalc-type data, such as 
  \code{dat.berkey1998} in the \pkg{metadat} package); if they do not form a symmetric matrix, an 
  error is given.
  For more information, see Examples 6a to 6d below.
  }
  
  \item{digits}{the number of significant digits to use when printing.}

  \item{variability}{logical; in \code{evSyn} (passed via \code{...}): if \code{TRUE}, the measures 
  of variability over the studies (or analyses) and the corresponding conclusion are shown in the 
  print and summary output (see Value); defaults to \code{FALSE}. In \code{summary}, this can be 
  overruled. These measures can also be obtained afterwards with \code{evSyn_variability(object)}.}

  \item{probs}{numeric vector of (one or more) probabilities (in [0, 1]) for the percentiles 
  that are reported in the variability section of the summary (see Value); 
  by default, the minimum, first quartile, median, third quartile, and maximum. 
  For example, \code{probs = c(0, .025, .25, .50, .75, .975, 1)} adds a 95\% range; 
  notably, with a small number of studies, the 2.5\% and 97.5\% percentiles 
  lie (very) close to the minimum and maximum.}

  \item{\ldots}{This depends on the class of the object. For \code{evSyn}, the arguments of the 
  \code{evSyn_xxx} function used, and \code{variability} (see above), as well as \code{cluster} and 
  \code{dependence} for dependent studies: \code{cluster} is a vector with, for each study (in the input 
  order), the cluster it belongs to (e.g., studies with overlapping samples, or from the same lab or 
  cohort); \code{dependence} is \code{"cluster"} (default; two-level evidence synthesis) or \code{"rve"} 
  (robust variance estimation; this requires at least two clusters). See \emph{Dependent studies} in Details. Furthermore, \code{MI = TRUE} 
  (only with \code{type_ev = "average"}) indicates that the analyses are the analyses of \strong{multiple 
  imputed data sets}; the aggregated results are then those of the average approach, but the CIs 
  (\code{CI = TRUE} or \code{\link{evSyn_CI}}) are based on Rubin's rules. This is not meant for different 
  analyses of the same data (e.g., a multiverse analysis). Alternatively, the MI estimates (i.e., the estimates pooled over the imputed data sets) and their 
  covariance matrix (the total covariance matrix from Rubin's rules) can be used as input to 
  \code{\link{goric}}.
  Only for estimates and their covariance matrices as input (\code{evSyn_est} and \code{evSyn_escalc}),
  additional arguments are passed on to \code{\link{goric}} (e.g., \code{Heq} or \code{mix_weights}).
  The \code{evSyn_xxx} functions are internal (not exported): specify their arguments in \code{evSyn}.
  For the other types of input, an argument that is not an argument of the \code{evSyn_xxx} function used
  (e.g., a misspelled argument name, or \code{penalty_factor} with IC values as input) gives an error,
  instead of being ignored.}
}

\details{
\subsection{Dependent studies}{
The added- and equal-evidence approaches assume independent studies. With dependent studies (e.g., 
studies based on overlapping samples, or from the same lab or cohort), specify their clusters with 
\code{cluster} (via \code{...} in \code{evSyn}):
\itemize{
  \item \code{dependence = "cluster"} (default): two-level evidence synthesis. Within a cluster, the 
    evidence is averaged (average approach: (weighted) mean of the log-likelihood and penalty values, with 
    the study weights rescaled within the cluster); over the clusters, which are regarded as independent, 
    the evidence is combined with \code{type_ev} (added or equal; the cluster weights are the sums of 
    the study weights). This corrects the aggregated evidence itself (overlapping information is not 
    counted twice) and its CIs (see \code{\link{evSyn_CI}}, with the argument \code{rho}). The output then 
    shows the cluster-specific results.
  \item \code{dependence = "rve"}: the aggregated evidence is that of the studies as such (as without 
    \code{cluster}), but its CIs are based on robust variance estimation (cluster-robust; Hedges, Tipton, 
    & Johnson, 2010). These CIs are robust to unknown dependence within the clusters (and also include 
    the heterogeneity of the studies), but require a sufficient number of clusters (about 10 or more; 
    with fewer, a message is given, and with one cluster an error).
}
This is (for now) available for input consisting of estimates and their covariance matrices, of goric 
objects, or of log-likelihood and penalty values, and not for \code{type_ev = "average"} (then, all 
analyses are based on the same data anyway).
}

In the \strong{added-evidence} approach (default), evidence for a central hypothesis/theory 
from each study or dataset is cumulatively aggregated (Kuiper & Clapper, 2025). 
This means that for every new study, the log-likelihood and the penalty term are 
added to the cumulative totals. Stated differently, the (cumulative) IC weights 
are used as a priori weights for the next study. Hence (with equal prior IC weights and 
study weights), the final ratio of IC weights equals the product of the study-specific 
ratios. The aggregated evidence thus quantifies the support for the central theory being 
true in each of the studies; this is stronger than if the data were combined into 
a single study (when that would be possible).
\cr 
This approach is recommended for combining conceptual replications, that is, studies that 
address the same central theory but may differ in, for example, design, operationalization, 
or population. 
Notably, when (many) underpowered studies are combined, it can support the smallest, but 
incorrect, hypothesis. Therefore, also inspect the study-specific and cumulative 
log-likelihood weights (\code{LL_weights_m} and \code{Cumulative_LL_weights}, shown by 
\code{summary}): when the preferred hypothesis does not have the highest log-likelihood 
weight, the support for it stems from its smaller penalty, which may indicate 
underpowered studies (Kuiper, submitted).

The \strong{equal-evidence} approach is motivated by a data-pooling perspective: 
for every new study, the log-likelihood part (reflecting the fit of the hypothesis 
to the data) is added to the cumulative total, while the penalty part (reflecting the 
size of the hypothesis) is averaged. Because of this, this approach can only be used 
when there is information about the log-likelihood and penalty (and not only the IC 
values or weights).
With equal prior IC weights and study weights, the final ratio of IC weights of 
\eqn{H_m} versus \eqn{H_{m'}} equals that of the added-evidence approach divided by 
\eqn{\exp\{\frac{S-1}{S} \sum_s (PT_{s,m'} - PT_{s,m})\}}{exp((S-1)/S * sum_s (PT_{s,m'} - PT_{s,m}))}, with \eqn{S} the number of 
studies and \eqn{PT} the penalty values. Hence, when \eqn{H_m} is smaller than \eqn{H_{m'}} 
(e.g., an order-restricted hypothesis versus its complement or the unconstrained), the 
equal-evidence approach renders less support for \eqn{H_m}; for equally complex 
hypotheses, both approaches render the same results.
\cr
Notably, the equal-evidence approach renders the same results as the GORIC(A) on the 
pooled data (or, equivalently, on fixed-effect meta-analyzed estimates) only when 
the studies render (nearly) the same estimates. When the study-specific estimates 
differ (e.g., due to sampling variability), the summed fit part allows for 
study-specific parameter values, while this flexibility is not penalized (since the 
penalty is averaged). Then, it is biased towards the larger, failsafe hypothesis 
(unconstrained or complement), and more so when more studies are combined: with a 
few studies, it is a conservative approach; with many (small) studies, it can even 
prefer the failsafe when the central theory is true (Kuiper, submitted).
\cr
This bias decreases when the sample size per study increases: the study-specific 
estimates are then more often (and more clearly) in agreement with the true hypothesis 
and the fit differences grow with the sample size, such that the summed fit part favors 
the true hypothesis and the equal-evidence approach comes closer to data pooling. 
How large the sample size per study must be depends on the setting. For example, in a 
simulation with 20 studies, each with three ordered standardized regression coefficients 
(ratio 3:2:1, with a medium overall effect size: \eqn{R^2 \approx .13}{R^2 = .13}, i.e., 
\eqn{f^2 = .15}{f^2 = .15}; so, adjacent coefficients differ by only about .09), the true 
order-restricted hypothesis was preferred over its complement in 35\% of the replications 
with 85 observations per study, in 67\% with 150, and in all replications with 300 or more 
(Kuiper, submitted).
\cr
Therefore, inspect the study-specific and cumulative log-likelihood weights 
(\code{LL_weights_m} and \code{Cumulative_LL_weights}, shown by \code{summary}): 
when many studies render a lower log-likelihood weight for the central theory than for 
the failsafe (i.e., estimates not in agreement with the central theory), the studies are 
probably underpowered, and the equal-evidence results are then likely to be biased 
towards the failsafe.
\cr
Hence, when the studies can be pooled (i.e., have the same design and parameters), it is 
recommended to (additionally) apply the GORIC(A) to the meta-analyzed estimates (e.g., 
\code{goric} on an \code{rma} object from the \pkg{metafor} package; fixed-effect for 
common effects, random-effects for average effects), instead of using the 
equal-evidence approach.

The \strong{average-evidence} method can be conceptualized as a form of multiverse 
analysis. When faced with a single dataset, there are often numerous analytical 
choices available, such as handling missing data, selecting variables, or choosing 
statistical methods. Each choice can lead to a different analysis or model, creating 
a "multiverse" of possible outcomes.
\cr
For each of these analyses, evidence for your hypothesis/-es of interest can be 
calculated using IC values or weights, indicating how likely your hypothesis is. 
In some analyses, a hypothesis might obtain high support, while in others it might not. 
The average-evidence method aggregates the evidence for a hypothesis from all analyses, 
providing an average measure of evidence across all considered analyses.
\cr
Opt for the average-evidence approach when you want to combine evidence from 
multiple analyses on one dataset.

\strong{Leave-one-out sensitivity analysis.}
\code{leave1studyout} repeats the evidence synthesis S times, each time dropping 
one of the S studies. For each reduced set, the aggregated IC values per hypothesis 
are computed using the same \code{type_ev} (and the same priorICweights and study_weights) 
as in the original \code{evSyn} call:
\itemize{
  \item \code{"added"}: column sums of the IC matrix with study \emph{s} removed.
  \item \code{"equal"}: -2 x the column sums of the LL matrix + penalty_factor x the column means of the 
    PT matrix, both with study \emph{s} removed.
  \item \code{"average"}: column means of the IC matrix with study \emph{s} removed.
}
As in \code{evSyn}, the study weights (if specified) are used in calculating the 
aggregated IC weights, but not in the reported aggregated IC values.
The hypothesis with the highest aggregated IC weight 
is identified as the preferred hypothesis for that reduced set 
(with equal priorICweights and study weights, this is the one with the lowest aggregated IC value). 
\cr
When the input of \code{evSyn} consists of IC weights (\code{"icweights"}), 
the IC weights are aggregated directly (as in \code{evSyn}); 
no IC values are available and thus reported then.
When the input consists of ratios of IC weights (\code{"icratios"}), 
the aggregated differences in IC values versus the reference hypothesis are reported 
(instead of IC values).
\cr
Notably, when leaving a study out, the combined sample size lowers. 
Therefore, the maximum log-likelihood goes down and thus the IC values go up (become less negative).
Since the sample sizes of the studies may differ per study, the combined sample size 
for each of the S evidence syntheses may differ.
Therefore, it is not fair to compare the rendered IC values across the S evidence syntheses. 
Although research is needed, one can best compare the rendered IC weights.
\cr
This analysis can be used to detect influential 
studies and to assess the robustness of the overall conclusion.
}


\value{An object of class evSyn for which a print, summary and plot function is available. 
The output comprises, among other things, the cumulative and final evidence 
for the theory-based hypotheses. The print functions return their argument invisibly.

The output elements are in the same order for all types of input (elements that do not exist 
for a given type of input or \code{type_ev} are skipped): the settings (e.g., \code{type}, 
\code{type_ev}, \code{comparison}, \code{hypotheses}, \code{penalty_factor}, \code{priorICweights}), 
the studies (\code{n_studies}, \code{order_studies}, \code{study_names}, \code{study_weights}, and 
sample sizes), the study-specific values (\code{LL_m}, \code{PT_m}, \code{GORICA_m}) and then weights 
(\code{LL_weights_m}, \code{GORICA_weight_m}), the cumulative values (\code{Cumulative_LL}, 
\code{Cumulative_GORICA}) and then weights (\code{Cumulative_LL_weights}, 
\code{Cumulative_GORICA_weights}), the final ratios of weights (\code{Final_ratio_LL_weights}, 
\code{Final_ratio_GORICA_weights}), and the study-specific goric objects (\code{goric_studies}).

The study-specific and cumulative output follows the order of the studies set by \code{order_studies}. 
In particular (depending on the type of input, not all elements are available):
\describe{
  \item{\code{order_studies}}{an integer vector of length S (the number of studies) giving, 
    for each row of the study-specific output, the position of that study in the input. 
    It equals 1:S for \code{order_studies = "input_order"}.}
  \item{\code{study_names}}{the study names in the order of \code{$order_studies}.}
  \item{\code{GORICA_weight_m}, \code{LL_weights_m}, \code{GORICA_m}, \code{LL_m}, \code{PT_m}}{study-specific 
    S x H matrices (studies by hypotheses), with rows in the order of \code{$order_studies}.}
  \item{\code{Cumulative_GORICA_weights}, \code{Cumulative_LL_weights}}{(S + 1) x H matrices with the 
    cumulative results over the studies in the order of \code{$order_studies}; the last row 
    (\code{"Final"}) contains the final results (notably, the final row does not depend on the order).}
}
For confidence intervals for the final (aggregated) results (when the input consists of 
(standardized) estimates and their covariance matrices or of goric objects), see the argument \code{CI} and 
\code{\link{evSyn_CI}}; for a prediction interval for the ratio of weights in a new study, see 
\code{\link{evSyn_PI}}; for a forest-type plot of the study-specific and final ratios of 
weights with their CIs, see \code{\link{evSyn_forest}}.

With \code{variability = TRUE} (see above), the print output and the summary (with at least two 
studies/analyses) also contain measures of variability over the studies (or analyses); in the 
summary, these are stored in the element \code{variability}. These measures (and the conclusion 
below) can also be obtained with \code{evSyn_variability(object)}, which returns an object of class 
\code{evSyn_variability} (for which a print function is available). 
These are based on the study-specific IC weights (without the prior IC weights; see \code{priorICweights}) 
and compare the overall best hypothesis (i.e., the one with the highest final IC weight) 
with each other hypothesis:
\itemize{
  \item percentiles (see \code{probs}) of the study-specific IC weights per hypothesis 
    and of the study-specific ratios of IC weights (best versus each other hypothesis);
  \item the geometric mean of these ratios (cf. the gP-BF in Klaassen et al., 2018); 
    for the average-evidence approach, this equals the final ratio of IC weights;
  \item the evidence rate (ER; Klaassen et al., 2018): the proportion of studies 
    whose ratio favours the same hypothesis as the geometric mean 
    (i.e., > 1 when the geometric mean > 1). 
    An ER near 1 indicates homogeneous studies; Klaassen et al. regard ER >= .9 as sufficient;
  \item the stability rate (SR; Klaassen et al., 2018): the proportion of studies 
    whose ratio is more extreme than the geometric mean. 
    An SR around .5 (Klaassen et al. use .4 to .6) indicates that the ratios are evenly 
    spread around the geometric mean; below .5, a minority of studies with large ratios 
    inflates the geometric mean; above .5, a minority of studies with small ratios deflates it;
  \item the preference rate: the proportion of studies in which the overall best 
    hypothesis also has the highest study-specific IC weight.
}
With unequal study weights, the geometric mean, ER, SR, and preference rate are weighted 
(i.e., weighted geometric mean and weighted proportions); the percentiles are not.
Notably, when the best hypothesis overlaps with another one (e.g., the best hypothesis 
versus the unconstrained hypothesis when the estimates are in agreement with the best one), 
the ratio of IC weights has an upper bound (determined by the difference in penalties), 
so that many studies may obtain the same (maximum) ratio; ER and SR should then be 
interpreted with care.
When log-likelihood values are available, the number of studies in which the 
best and the other hypothesis have the same log-likelihood value (column \code{Ceiling}) is reported as well.

Based on these measures, the summary also gives a conclusion (element \code{variability$conclusion}), 
using the cut-off values suggested by Klaassen et al. (2018): ER >= .90 and .40 <= SR <= .60 
(which are subjective guidelines, not strict rules). As for the \code{goric} output, this is done in two steps:
first, the best hypothesis is compared with the failsafe hypothesis (unconstrained or complement), 
to check whether it is not weak (if the failsafe is the best, all order-restricted hypotheses are weak); 
second, if it is not weak, it is compared with the other order-restricted hypotheses in the set. 
For each comparison, the final ratio of IC weights is given, together with the ER and SR verdicts 
and, if applicable, the number of studies in which the ratio reached its maximum (ceiling).
If there is no failsafe hypothesis in the set (i.e., no hypothesis labelled 'Unconstrained' or 'Complement'), 
it is assumed that the hypotheses in the set together cover all possibilities (i.e., the full parameter space); 
if not, a failsafe hypothesis should be added to the set (preferably the default one). With fewer than 10 studies, a note is given that ER >= .90 then requires 
that all studies point in the same direction.

\code{leave1studyout.evSyn} returns a named list with the following components:
\describe{
  \item{\code{OverallGorica} (or \code{OverallGoric}, \code{OverallGoricc}, 
    \code{OverallGoricac})}{a numeric matrix of dimension S x H (studies by 
    hypotheses) containing the aggregated IC values when the corresponding study 
    is left out. Row names are of the form \code{"Leave Study <nr> out:"} (or 
    \code{"Leave Analysis <nr> out:"} for \code{type_ev = "average"}) when no study names are 
    specified, and \code{"Leave study nr. <nr> called '<study name>' out:"} otherwise; the rows are 
    in the order of the studies in the \code{evSyn} object (see \code{order_studies}). 
    Not available when the input of \code{evSyn} consists of IC weights; 
    when it consists of ratios of IC weights, \code{OverallICdiff} is given instead, containing 
    the aggregated differences in IC values versus the reference hypothesis.}
  \item{\code{OverallGoricaWeights} (or \code{OverallGoricWeights}, \code{OverallGoriccWeights}, 
    \code{OverallGoricacWeights})}{a numeric matrix of dimension S x H (studies by 
    hypotheses) containing the aggregated IC weights when the corresponding study 
    is left out. The same row names as above.}
  \item{\code{OverallPrefHypo}}{a character matrix of dimension S x 1 giving the 
    name of the preferred hypothesis (i.e., the one with the highest aggregated IC 
    weight) for each leave-one-out set.}
  \item{\code{N_tot}}{a numeric matrix of dimension S x 1 with the combined sample size of the 
    remaining studies when the corresponding study is left out. Only available when the sample 
    sizes of the studies are stored in the \code{evSyn} object (i.e., when \code{study_sample_nobs} 
    is specified, or, for escalc-type data with \code{type = "goricac"}, taken from the data). 
    The aggregated IC values depend on it (see Details); the IC weights can be compared across 
    the rows.}
  \item{\code{type_ev}}{the evidence-synthesis approach used, inherited from the 
    input \code{evSyn} object.}
  \item{\code{type}}{the IC type used (\code{"goric"}, \code{"goricc"}, 
    \code{"gorica"}, or \code{"goricac"}), if available in the input object.}
}
}


\references{
  Kuiper, R. M., and Clapper, E.-B. (2025). Aggregating evidence for a central theory from 
  diverse studies using the generalized order-restricted information criterion. 
  \emph{Psychological Methods}. Advance online publication. \doi{10.1037/met0000755}

  Kuiper, R. M. (submitted). Two types of overall evidence for a central theory using an 
  AIC-type criterion.

  Klaassen, F., Zedelius, C. M., Veling, H., Aarts, H., and Hoijtink, H. (2018). 
  All for one or some for all? Evaluating informative hypotheses using multiple N = 1 studies. 
  \emph{Behavior Research Methods, 50}, 2276--2291. \doi{10.3758/s13428-017-0992-5}

  Hedges, L. V., Tipton, E., and Johnson, M. C. (2010). Robust variance estimation in meta-regression 
  with dependent effect size estimates. \emph{Research Synthesis Methods, 1}, 39--65.
}

\author{Leonard Vanbrabant and Rebecca M. Kuiper}

\examples{
## By following these examples, you can appropriately specify hypotheses based on 
## your research questions and analytical framework.

# The hypotheses (i.e., constraints) have to be in a list. It is recommended to name
# each hypothesis in the list. Otherwise, the hypotheses are named accordingly 'H1', 'H2', \ldots.

# Example using text-based syntax (the labels x1, x2, and x3 are the names of 
# coef(model) or names(vector))
H1 <- '(x1, x2, x3) > 0'
H2 <- '(x1, x3) > 0; x2 < 0'
H3 <- 'x1 > 0; x2 < 0; x3 = 0'
hypotheses = list(hypo1 = H1, hypo2 = H2, hypo3 = H3)
# Here, it is assumed that each study uses the same hypothesis specification

# Example using mixed syntax: 
H1 <- 'x1 > x2 > x3 > 0'
hypotheses = list(Ha = H1, Hb = 'x1 = x2 > x3')
# Here, it is assumed that each study uses the same hypothesis specification

# Example using a different set of hypotheses for each study: 
# Set for Study 1
H11 <- 'group1 = group2 > group3' 
H12 <- 'group2 > group1 > group3'   
# Set for Study 2
H21 <- 'gr1 = gr2 > gr3'
H22 <- 'gr2 > gr1 > gr3'
#
# correct
hypotheses = list(set1 = list(H11, H12), set2 = list(H21, H22))
# note that the list names set1 and set2 are redundant and can be left out. 
# It is crucial to ensure that the hypotheses across each set are ordered in a similar manner.
#
# NOT correct
#hypotheses = list(set1 = list(H12, H11), set2 = list(H21, H22))


## Example 1: based on one estimate and its variance
# 4 studies

# estimates (beta) (from the 4 primary studies)
est_1 <- c(beta1 = 0.09)
est_2 <- c(beta1 = 0.14)
est_3 <- c(beta1 = 1.09)
est_4 <- c(beta1 = 1.781)
Param_studies <- list(est_1, est_2, est_3, est_4)

# standard error of the beta's (from the 4 primary studies)
vcov_est_1 <- matrix(c(0.029^2), nrow = 1)
vcov_est_2 <- matrix(c(0.054^2), nrow = 1)
vcov_est_3 <- matrix(c(0.093^2), nrow = 1)
vcov_est_4 <- matrix(c(0.179^2), nrow = 1)
CovMx_studies <- list(vcov_est_1, vcov_est_2, vcov_est_3, vcov_est_4)

# Set of hypotheses for each study
# Note: in this case the same for each study
H0   <- "beta1 = 0"
Hpos <- "beta1 > 0"
Hneg <- "beta1 < 0"
hypotheses <- list(H0 = H0, Hpos = Hpos, Hneg = Hneg)
# Since this covers the whole space / covers all theories, we do not need a safeguard-hypothesis:
comparison <- "none"

# GORICA evidence synthesis (added-approach)
evS4_added <- evSyn(object = Param_studies, VCOV = CovMx_studies, 
                    hypotheses = hypotheses,
                    type_ev = "added", # default
                    comparison = "none")

# Output
# Final results:
evS4_added
# Study-specific, cumulative, and final results:
summary(evS4_added)
# evSyn plot:
# Note that this renders a ggplot which you can change accordingly, as done below.
if (requireNamespace("ggplot2", quietly = TRUE)) plot(evS4_added)


# GORICA evidence synthesis (equal-approach)
evS4_equal <- evSyn(object = Param_studies, VCOV = CovMx_studies, 
                    hypotheses = hypotheses,
                    type_ev = "equal", 
                    comparison = "none")
                    
# Output
# Final results:
evS4_equal
# Study-specific, cumulative, and final results:
summary(evS4_equal)
# evSyn plot:
if (requireNamespace("ggplot2", quietly = TRUE)) plot(evS4_equal)



## Example 2: based on (multiple) estimates and their covariance matrices
# 2 studies

# estimates and their covariance matrices (from the 2 primary studies)
est_1 <- c(1.88, 2.54, 0.02)
names(est_1) <- c("group1", "group2", "group3")
vcov_est_1 <- diag(c(0.2149074, 0.2149074, 0.1408014))

est_2 <- c(0.98, 0.02, 0.27)
names(est_2) <- c("gr1", "gr2", "gr3") 
vcov_est_2 <- diag(c(0.1382856, 0.1024337, 0.0987754))

# list of estimates 
object <- list(est_1, est_2)
# list of covariance matrices of the estimates
VCOV <- CovMx_studies <- list(vcov_est_1, vcov_est_2)

# Hypotheses (study-specific)
# names(est_1) # Specify restrictions using those names
H11 <- 'group1 = group2 > group3'
H12 <- 'group2 > group1 > group3'
# names(est_2) # Specify restrictions using those names
H21 <- 'gr1 = gr2 > gr3'
H22 <- 'gr2 > gr1 > gr3' 

# list of (competing) hypotheses
hypotheses <- list(H1 = list(H11, H12), H2 = list(H21, H22))

# GORICA vidence synthesis (added-evidence)
evS2_added <- evSyn(object, VCOV = VCOV, hypotheses = hypotheses,
                    type_ev = "added", # default
                    comparison = "unconstrained") # default (if multiple hypotheses)

# Output
# Final results:
evS2_added
# Study-specific, cumulative, and final results:
summary(evS2_added)
# evSyn plot:
if (requireNamespace("ggplot2", quietly = TRUE)) plot(evS2_added)



## Example 3: based on (multiple) estimates and their covariance matrices
# 3 studies

# generate data
ratio <- c(1,1.1,1.2)
n <- c(30, 50, 100)

# Generate data1
n1 <- n[1]
x11 <- rnorm(n1)
x12 <- rnorm(n1)
x13 <- rnorm(n1)
data <- cbind(x11, x12, x13)
# Standardize data - since parameters for continuous variables will be compared
data1 <- as.data.frame(scale(data))
y1 <- ratio[1]*data1$x11 + ratio[2]*data1$x12 + ratio[3]*data1$x13 + rnorm(n1)
# Note: since there is one outcome, the outcome does not need to be standardized.
fit.lm1 <- lm(y1 ~ 1 + x11 + x12 + x13, data = data1)

# Generate data2
n2 <- n[2]
x21 <- rnorm(n2)
x22 <- rnorm(n2)
x23 <- rnorm(n2)
data <- cbind(x21, x22, x23)
data2 <- as.data.frame(scale(data))
y2 <- ratio[1]*data2$x21 + ratio[2]*data2$x22 + ratio[3]*data2$x23 + rnorm(n2)
fit.lm2 <- lm(y2 ~ 1 + x21 + x22 + x23, data = data2)

# Generate data3
n3 <- n[3]
x31 <- rnorm(n3)
x32 <- rnorm(n3)
x33 <- rnorm(n3)
data <- cbind(x31, x32, x33)
data3 <- as.data.frame(scale(data))
y3 <- ratio[1]*data3$x31 + ratio[2]*data3$x32 + ratio[3]*data3$x33 + rnorm(n3)
fit.lm3 <- lm(y3 ~ 1 + x31 + x32 + x33, data = data3)

# Extract estimates and their covariance matrix (per study)
est_1 <- coef(fit.lm1)
est_2 <- coef(fit.lm2)
est_3 <- coef(fit.lm3)
vcov_est_1 <- vcov(fit.lm1)
vcov_est_2 <- vcov(fit.lm2)
vcov_est_3 <- vcov(fit.lm3)

names(est_1) <- names(est_2) <- names(est_3) <- c("intercept", "x1", "x2", "x3")
# (give the covariance matrices the same names; otherwise, a warning is given)
dimnames(vcov_est_1) <- dimnames(vcov_est_2) <- dimnames(vcov_est_3) <- 
  list(names(est_1), names(est_1))

# Parameter estimate values from the primary studies
Param_studies <- list(est_1, est_2, est_3)

# standard error of the beta's
CovMx_studies <- list(vcov_est_1, vcov_est_2, vcov_est_3)

# Set of hypotheses for each study. Note: in this case the same for each study
hypothesis <- 'x1 < x2 < x3'  

# In our theory, we compare estimates of continuous variables, so we standardized 
# the data beforehand to ensure comparability. In 'Param_studies' and 'CovMx_studies', 
# the intercept can be omitted without affecting the GORIC(A) weights, as there are 
# no restrictions on it. Since we have only one theory-based hypothesis, we will 
# utilize the more powerful complement of the hypothesis (Vanbrabant, Van Loey, Kuiper, 2019). 
# The complement represents the remaining 11 theories, while the unconstrained 
# scenario includes all 12 possible theories, including H1.

# Evidence synthesis (added-evidence)
evS3 <- evSyn(object = Param_studies, VCOV = CovMx_studies, 
              hypotheses = list(H1 = hypothesis),
              type_ev = "added", # default
              comparison = "complement") # default (if one hypothesis)

# Output
# Final results:
evS3
# Study-specific, cumulative, and final results:
summary(evS3)
# evSyn plot:
if (requireNamespace("ggplot2", quietly = TRUE)) plot(evS3)



## Example 4: based on loglikelihood values and penalty values

# Make LL and PT values a list
LL <- as.list(data.frame(t(myLLs)))
penalty.values <- as.list(data.frame(t(myPTs)))


# Evidence synthesis

# Added-evidence
evS_LL_added <- evSyn(object = LL, PT = penalty.values, 
                      hypo_names = colnames(myLLs),
                      type_ev = "added") # default
evS_LL_added
if (requireNamespace("ggplot2", quietly = TRUE)) plot(evS_LL_added)

# Equal-evidence
evS_LL_equal <- evSyn(object = LL, PT = penalty.values, 
                      hypo_names = colnames(myLLs),
                      type_ev = "equal")
evS_LL_equal
if (requireNamespace("ggplot2", quietly = TRUE)) plot(evS_LL_equal)



## Example 5: based on AIC, ORIC, GORIC(A) values

# Make GORIC values a list
goric.values <- as.list(data.frame(t(myGORICs)))

# Evidence synthesis (added-evidence)
evS_Gv <- evSyn(goric.values, 
                hypo_names = colnames(myGORICs))
evS_Gv
if (requireNamespace("ggplot2", quietly = TRUE)) plot(evS_Gv)


## Example 5b: based on goric objects (e.g., from goric() on fitted models)

# For example, per study a fitted lm object (here, simulated data of three 
# studies with three groups), evaluated with goric():
set.seed(123)
goric_list <- lapply(1:3, function(s) {
  d <- data.frame(g = gl(3, 30), 
                  y = rnorm(90, mean = rep(c(0, 0.3, 0.6), each = 30)))
  goric(lm(y ~ g - 1, data = d), 
        hypotheses = list(H1 = "g1 < g2 < g3", H2 = "g1 = g2 < g3"))
})
# Evidence synthesis (added-evidence)
evS_goric <- evSyn(goric_list)
evS_goric


## Example 6: based on an escalc object

## Example 6a: one outcome, default labeling
if (requireNamespace("metadat", quietly = TRUE)) {
  # access data within metafor
  data_a <- metadat::dat.berkey1998[metadat::dat.berkey1998$outcome == "PD", ][, c(1:4, 6:7)]

  # yi gives the estimates and vi their variances.
  # So, here:
  # cluster_col = "trial" using the first variable with a cluster variable 
  # name (year and author are other possibilities)
  # outcome_col = NULL # No 'outcome' variable, so 'theta' is used as labeling
  # yi_col = "yi"
  # vi_cols = "vi"

  # The hypothesis should thus now be based on the default labelling 'theta':
  H1 <- "abs(theta) > 0.5" 
  
  # Evidence synthesis (equal-evidence)
  evS_escalc_a <- evSyn(
    data_a, 
    hypotheses = list(H1 = H1), 
    type_ev = "equal",
    comparison = "complement" # default (if one hypothesis)
  )
  
  # Output
  evS_escalc_a
  if (requireNamespace("ggplot2", quietly = TRUE)) plot(evS_escalc_a)
  
  
  #Plot options
  #The evSyn plot is a ggplot and can be changed as such. 
  
  #As an example, one could change the x-axis colors based on the value(s) of
  #another variable (in a way, looking at subgroups).
  #Next, we set the colors based on two subgroups of studies, those published
  #before 1983 (dark-gray) and those published that year or later (black):
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    evSynplot <- plot(evS_escalc_a)
    cols_subgroup <- ifelse(data_a$year < 1983, "darkgray", "black")
    library(ggplot2)
    evSynplot_subgroup <- evSynplot + theme(axis.text.x = element_text(colour = cols_subgroup))
    evSynplot_subgroup
  
    # As another example, one can overwrite the subtitle:
    evSynplot_subgroup_subtitle <- evSynplot_subgroup +
      labs(subtitle = 'For studies published < and >= 1983')
    evSynplot_subgroup_subtitle
  }
  
}


## Example 6b: one outcome, default labeling coming from 'outcome' variable
if (requireNamespace("metadat", quietly = TRUE)) {
  data_b <- metadat::dat.berkey1998[metadat::dat.berkey1998$outcome == "PD", ][, c(1:7)]
  # yi gives the estimates and vi their variances.
  # So, here:
  # cluster_col = "trial" # using the first variable with a cluster variable 
  # name (year and author are other possibilities)
  # outcome_col = "outcome" # was NULL, but found 'outcome' variable, so use that 
  # labeling, that is, "PD"
  # yi_col = "yi"
  # vi_cols = "vi"
  
  # The hypothesis should thus now be based on the labeling based on the 'outcome' variable:
  H1 <- "abs(PD) > 0.5" 
  
  # Evidence synthesis (equal-evidence)
  evS_escalc_b <- evSyn(data_b, 
                        hypotheses = list(H1 = H1), 
                        type_ev = "equal",
                        comparison = "complement") # default (if one hypothesis)
  
  # Output
  evS_escalc_b
  if (requireNamespace("ggplot2", quietly = TRUE)) plot(evS_escalc_b)
}


## Example 6c: 2 outcomes, default labeling coming from 'outcome' variable
if (requireNamespace("metadat", quietly = TRUE)) {
  data_c <- metadat::dat.berkey1998
  # yi gives the estimates (for both outcomes), vi their variances,
  # and v1i & v2i combined their covariance matrices.
  # So, here:
  # cluster_col = "trial" # using the first variable with a cluster variable 
  # name (year and author are other possibilities)
  # outcome_col = "outcome" # was NULL, but found 'outcome' variable, so use 
  # that labeling, that is, "AL" and "PD"
  # yi_col = "yi"
  # vi_cols = c("v1i", "v2i")
   
  # The hypothesis should thus now be based on the labeling based on the 'outcome' variable:
  H1 <- "abs(AL) > 0.5, abs(PD) > 0.5" 
  
  # Evidence synthesis (equal-evidence)
  evS_escalc_c <- evSyn(data_c, 
                        hypotheses = list(H1 = H1), 
                        type_ev = "equal",
                        comparison = "complement") # default (if one hypothesis)
  
  # Output
  evS_escalc_c
  if (requireNamespace("ggplot2", quietly = TRUE)) plot(evS_escalc_c)
  
  
  #Plot options
  #The evSyn plot is a ggplot and can be changed as such. 
  
  #As an example, one could change the x-axis colors based on the value(s) of
  #another variable (in a way, looking at subgroups).
  #Next, we set the colors based on two subgroups of studies, those published
  #before 1983 (dark-gray) and those published that year or later (black):
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    evSynplot <- plot(evS_escalc_c)
    cols_subgroup <- ifelse(data_a$year < 1983, "darkgray", "black")
    library(ggplot2)
    evSynplot_subgroup <- evSynplot + theme(axis.text.x = element_text(colour = cols_subgroup))
    evSynplot_subgroup
  
    # As another example, one can overwrite the subtitle:
    evSynplot_subgroup_subtitle <- evSynplot_subgroup +
      labs(subtitle = 'For studies published < and >= 1983')
    evSynplot_subgroup_subtitle
  }

}


## Example 6d: 2 outcomes, assigning study weigths
if (requireNamespace("metadat", quietly = TRUE)) {
  data_c <- metadat::dat.berkey1998
  # yi gives the estimates (for both outcomes), vi their variances,
  # and v1i & v2i combined their covariance matrices.
  # So, here:
  # cluster_col = "trial" # using the first variable with a cluster variable 
  # name (year and author are other possibilities)
  # outcome_col = "outcome" # was NULL, but found 'outcome' variable, so use 
  # that labeling, that is, "PD"
  # yi_col = "yi"
  # vi_cols = c("v1i", "v2i")
   
  # The hypothesis should thus now be based on the labeling based on the 'outcome' variable:
  H1 <- "abs(AL) > 0.5, abs(PD) > 0.5" 
  
  # Study weights: one per study (trial), in the order in which the studies 
  # appear in the data; here (as an illustration), the sample sizes of the trials.
  study_weights <- data_c$ni[!duplicated(data_c$trial)]
  
  # Evidence synthesis (equal-evidence)
  evS_escalc_d <- evSyn(data_c, 
                        hypotheses = list(H1 = H1), 
                        type_ev = "equal",
                        comparison = "complement", # default (if one hypothesis)
                        study_weights = study_weights) 
  
  # Output
  evS_escalc_d
  summary(evS_escalc_d) # shows the study weights (rescaled to sum to 1)
  if (requireNamespace("ggplot2", quietly = TRUE)) plot(evS_escalc_d)
}
  

## Example 7: measures of variability and leave-one-study-out analysis
est_7 <- list(c(b1 = 0.32, b2 = 0.12, b3 = 0.01),
              c(b1 = 0.25, b2 = 0.18, b3 = 0.04),
              c(b1 = 0.38, b2 = 0.05, b3 = -0.02),
              c(b1 = 0.10, b2 = 0.18, b3 = 0.03))
vcov_7 <- rep(list(diag(c(0.010, 0.012, 0.011))), 4)
evS_7 <- evSyn(est_7, VCOV = vcov_7, 
               hypotheses = list(H1 = "b1 > b2 > b3", H2 = "b1 > b2 = b3"),
               study_names = c("A", "B", "C", "D"))

# Measures of variability over the studies (and the conclusion based on these);
# also shown by print() and summary() when using evSyn(..., variability = TRUE)
evSyn_variability(evS_7)

# Leave-one-study-out (sensitivity) analysis: the aggregated IC weights and the 
# preferred hypothesis when each of the studies is left out
leave1studyout(evS_7)


}


