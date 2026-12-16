# =============================================================================
# Tests: goric() input -- estimates and fitted objects, hypotheses (Heq, 'sd',
# reserved names, constraint matrices), prior weights, and the type
# =============================================================================

est_rf <- c(a = 1, b = 0.5, c = 0.1)
V_rf   <- diag(0.1, 3)
dimnames(V_rf) <- list(names(est_rf), names(est_rf))
H2_rf  <- list(H1 = "a > b > c", H2 = "a < b < c")


# --- A1: named priorICweights ---------------------------------------------------

test_that("A1: named priorICweights are linked by name, not by position", {
  g_name <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf, comparison = "none",
                  priorICweights = c(H2 = 0.9, H1 = 0.1))
  g_pos  <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf, comparison = "none",
                  priorICweights = c(0.1, 0.9))
  expect_equal(g_name$result$gorica.weights, g_pos$result$gorica.weights)
  expect_equal(unname(g_name$priorICweights), c(0.1, 0.9))
  # the failsafe can be called 'complement' or 'unconstrained'
  g_u <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf,
               priorICweights = c(unconstrained = 0.2, H2 = 0.5, H1 = 0.3))
  expect_equal(unname(g_u$priorICweights), c(0.3, 0.5, 0.2))
  # names that do not belong to the set
  expect_error(goric(est_rf, VCOV = V_rf, hypotheses = H2_rf, comparison = "none",
                     priorICweights = c(H2 = 0.9, Hx = 0.1)),
               "do not match the names")
})


# --- A4: prior weight of 0 ------------------------------------------------------

test_that("A4: a prior weight of 0 gives weight 0, not NaN", {
  g <- goric(c(x = 100), VCOV = matrix(1), hypotheses = list(H = "x > 0"),
             priorICweights = c(0, 1))
  expect_equal(g$result$gorica.weights, c(0, 1))
  expect_equal(ic_weights_log(c(2, 10002), c(0, 1)), c(0, 1))
  expect_equal(ic_weights_log(c(1, 1)), c(0.5, 0.5))
  # same as the direct computation when nothing is extreme
  IC <- c(10, 12, 15); pr <- c(.2, .3, .5)
  w <- pr * exp(-IC / 2); w <- w / sum(w)
  expect_equal(ic_weights_log(IC, pr), w)
})


# --- A6, C13, C14: Heq ----------------------------------------------------------

test_that("A6a: Heq = TRUE with a range restriction gives an error", {
  expect_error(goric(est_rf, VCOV = V_rf, hypotheses = list(H1 = "a > 0; a < 2"), Heq = TRUE),
               "restriktor ERROR.*range restriction")
})


test_that("A6b: Heq = TRUE is ignored for a hypothesis with only equalities", {
  expect_message(g <- goric(est_rf, VCOV = V_rf, hypotheses = list(H1 = "a = b"), Heq = TRUE),
                 "'Heq' argument is ignored")
  expect_false("Heq" %in% g$result$model)
  expect_false(g$Heq)
})


test_that("Heq = TRUE still gives Heq, the hypothesis, and its complement", {
  g <- goric(est_rf, VCOV = V_rf, hypotheses = list(H1 = "a > b > c"), Heq = TRUE)
  expect_equal(g$result$model, c("Heq", "H1", "complement"))
  # the same as specifying the equality version by hand
  g_eq <- goric(est_rf, VCOV = V_rf, hypotheses = list(Heq0 = "a = b = c"), comparison = "none")
  expect_equal(g$result$loglik[1], g_eq$result$loglik[1])
  expect_equal(g$result$penalty[1], g_eq$result$penalty[1])
})


test_that("C13: Heq = TRUE works for a hypothesis given as a constraint matrix", {
  h <- list(H1 = list(constraints = rbind(c(1, -1, 0), c(0, 1, -1)), rhs = c(0, 0), neq = 0))
  g_mat <- goric(est_rf, VCOV = V_rf, Heq = TRUE, hypotheses = h)
  g_txt <- goric(est_rf, VCOV = V_rf, Heq = TRUE, hypotheses = list(H1 = "a > b > c"))
  expect_equal(g_mat$result$model, c("Heq", "H1", "complement"))
  expect_equal(g_mat$result$gorica.weights, g_txt$result$gorica.weights, tolerance = 1e-6)
})


test_that("C14: an infeasible Heq gives a restriktor error", {
  expect_error(goric(est_rf, VCOV = V_rf, hypotheses = list(H1 = "a > 1; b > 2; a < b"), Heq = TRUE),
               "restriktor ERROR.*\\(Heq\\) cannot")
  expect_error(goric(est_rf, VCOV = V_rf, hypotheses = list(H1 = "a > 1; a < 0; b > c"), Heq = TRUE),
               "restriktor ERROR")
})


# --- A7, B3: reserved names -----------------------------------------------------

test_that("A7: reserved names cannot be used for the hypotheses", {
  for (nm in c("complement", "unconstrained", "Heq")) {
    h <- stats::setNames(list("a > b > c", "a < b < c"), c(nm, "H2"))
    expect_error(goric(est_rf, VCOV = V_rf, hypotheses = h), "reserved")
  }
  # with add_Hc, also the name of the added complement
  h <- list(H1 = "a > b > c", "Complement of H1" = "a > b", H3 = "a > b; b > c; a > c")
  expect_error(goric(est_rf, VCOV = V_rf, hypotheses = h, add_Hc = "H1"), "reserved")
})


test_that("B3: a hypothesis name that contains 'unconstrained' or 'Heq' is fine", {
  g <- goric(est_rf, VCOV = V_rf, comparison = "unconstrained",
             hypotheses = list(unconstrained1 = "a > b > c", H2 = "a < b < c"))
  expect_equal(g$result$model, c("unconstrained1", "H2", "unconstrained"))
  g2 <- goric(est_rf, VCOV = V_rf, hypotheses = list(Heq2 = "a > b > c"), Heq = TRUE)
  expect_equal(g2$result$model, c("Heq", "Heq2", "complement"))
})


test_that("B5: mlm versus complement gives one column per coefficient", {
  set.seed(1)
  d_mv <- data.frame(Group = factor(rep(c("Active", "No", "Passive"), c(6, 6, 5))))
  d_mv$Age  <- 30 + 2 * (d_mv$Group == "No") + rnorm(17, sd = 3)
  d_mv$Age2 <- d_mv$Age^2 / 30 + rnorm(17)
  fit_mv <- lm(cbind(Age, Age2) ~ Group, data = d_mv)
  g <- suppressMessages(goric(fit_mv, comparison = "complement",
    # (inequalities only: with an equality, the complement is the unconstrained hypothesis)
    hypotheses = list(H1 = "Age.GroupPassive > 0; Age.GroupPassive < Age.GroupNo")))
  expect_equal(ncol(g$ormle$b.restr), 6L)
  expect_false(anyNA(g$ormle$b.restr))
  expect_equal(rownames(g$ormle$b.restr), c("H1", "complement"))
})


# --- C8: type is not case sensitive --------------------------------------------

test_that("C8: type = 'GORICAC' is 'goricac'", {
  expect_equal(suppressMessages(check.type("GORICAC", "numeric")), "goricac")
  expect_equal(suppressMessages(check.type("Goricc", "numeric")), "goricac")
  g <- suppressMessages(goric(c(a = 1, b = 2), VCOV = diag(2) * .1, hypotheses = list(H1 = "a > b"),
                              type = "GORICAC", sample_nobs = 10, nr_nuis_param = 1))
  expect_equal(g$type, "goricac")
})


# --- C12: priorICweights as a matrix --------------------------------------------

test_that("C12: priorICweights as a matrix with one row or column", {
  w_vec <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf, comparison = "none",
                 priorICweights = c(.3, .7))$result$gorica.weights
  g_row <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf, comparison = "none",
                 priorICweights = matrix(c(.3, .7), nrow = 1))
  g_col <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf, comparison = "none",
                 priorICweights = matrix(c(.3, .7), ncol = 1))
  expect_equal(g_row$result$gorica.weights, w_vec)
  expect_equal(g_col$result$gorica.weights, w_vec)
  expect_null(dim(g_row$priorICweights))
  # names of the matrix are used
  g_nm <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf, comparison = "none",
                priorICweights = matrix(c(.7, .3), nrow = 1, dimnames = list(NULL, c("H2", "H1"))))
  expect_equal(g_nm$result$gorica.weights, w_vec)
  # a data frame with one row
  g_df <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf, comparison = "none",
                priorICweights = data.frame(H1 = .3, H2 = .7))
  expect_equal(g_df$result$gorica.weights, w_vec)
  # other matrices are refused
  expect_error(goric(est_rf, VCOV = V_rf, hypotheses = H2_rf, comparison = "none",
                     priorICweights = matrix(.25, 2, 2)), "restriktor ERROR.*2 x 2 matrix")
  expect_equal(priorICweights_as_vector(c(a = 1, b = 2)), c(a = 1, b = 2))
})


# --- 'sd' effect sizes together with defined parameters (:=) --------------------

test_that("'sd' can be combined with defined parameters and with group means", {
  fit <- lm(Anger ~ -1 + Group, data = AngerManagement)
  s <- sigma(fit)
  # a defined parameter (:=) counts as a parameter
  a <- suppressMessages(goric(fit, comparison = "none",
    hypotheses = list(H = "d := GroupBoth - GroupNo; d > 0.5*sd")))
  b <- suppressMessages(goric(fit, comparison = "none",
    hypotheses = list(H = "GroupBoth - GroupNo > 0.5*sd")))
  expect_equal(a$result$loglik, b$result$loglik)
  expect_equal(unname(a$rhs$H), 0.5 * s)
  # the group means that are added automatically (model with intercept and covariate)
  fit2 <- lm(Anger ~ Group + Age, data = AngerManagement)
  g <- suppressMessages(goric(fit2, comparison = "none",
    hypotheses = list(H = "mu_Both - mu_No > 0.5*sd")))
  expect_equal(unname(g$rhs$H), 0.5 * sigma(fit2))
  # a misuse of 'sd' still gives an error, also with a defined parameter
  expect_error(goric(fit, hypotheses = list(H = "sd > 2")), "does not contain any parameter")
  expect_error(goric(fit, hypotheses = list(H = "d := GroupBoth - GroupNo; d > sd*GroupPhysical")),
               "multiplies \\(or is divided by\\) a parameter")
})


# --- goric(): a matrix of estimates is turned into a named vector ----------------

test_that("goric() accepts a numeric matrix of estimates (names from its dimnames or VCOV)", {
  m <- matrix(c(.5, .3, .1, .2), 2, dimnames = list(c("a", "b"), c("c", "d")))
  fit <- NULL
  # no message on the names (only an error if an unknown name is used)
  expect_no_message(fit <- goric(m, VCOV = diag(4) * .01, hypotheses = list(H1 = "a.c > b.c")))
  expect_error(goric(m, VCOV = diag(4) * .01, hypotheses = list(H1 = "a > b")),
               "can be used are: a.c, b.c, a.d, b.d")
  ref <- goric(c(a.c = .5, b.c = .3, a.d = .1, b.d = .2), VCOV = diag(4) * .01,
               hypotheses = list(H1 = "a.c > b.c"))
  expect_equal(fit$result, ref$result)
  V <- diag(4) * .01; rownames(V) <- colnames(V) <- c("p1", "p2", "p3", "p4")
  fit2 <- suppressMessages(goric(m, VCOV = V, hypotheses = list(H1 = "p1 > p2")))
  expect_equal(fit2$result$loglik, ref$result$loglik)
  expect_error(suppressMessages(goric(matrix(c(.5, .3), 1), VCOV = diag(2) * .01,
                                      hypotheses = list(H1 = "a > b"))),
               "named vector")
})


test_that("goric(): complement with a selection of the parameters in the hypothesis", {
  est <- c(x1 = .5, x2 = .3, x3 = .1)
  V <- diag(3) * .01; V[1, 2] <- V[2, 1] <- .003
  fit_all <- goric(est, VCOV = V, hypotheses = list(H1 = "x1 > x2"))
  fit_sub <- goric(est[1:2], VCOV = V[1:2, 1:2], hypotheses = list(H1 = "x1 > x2"))
  expect_equal(fit_all$result$gorica.weights, fit_sub$result$gorica.weights)
})


# --- goric() for rlm objects --------------------------------------------------------

test_that("goric() works for an rlm object (method = 'MM')", {
  set.seed(2)
  d <- data.frame(y = rnorm(90, rep(c(0, .5, 1), each = 30)), g = gl(3, 30))
  m <- MASS::rlm(y ~ g - 1, data = d, method = "MM")
  fit <- goric(m, hypotheses = list(H1 = "g1 < g2 < g3"))
  expect_s3_class(fit, "con_goric")
  expect_equal(sum(fit$result$goric.weights), 1)
})


# --- 'sd' in the hypotheses (effect size, like Cohen's d) ---------------------------

test_that("'sd' in the hypotheses is replaced by the residual SD of the model", {
  set.seed(1)
  d <- data.frame(y = rnorm(90, rep(c(0, .3, .6), each = 30)), g = gl(3, 30))
  m <- lm(y ~ g - 1, data = d)
  s <- sigma(m)
  fit_sd  <- suppressMessages(goric(m, hypotheses = list(H1 = "g2 - g1 > 0.2*sd; g3 - g2 > 0.2*sd")))
  fit_num <- goric(m, hypotheses = list(H1 = paste0("g2 - g1 > ", 0.2 * s, "; g3 - g2 > ", 0.2 * s)))
  expect_equal(fit_sd$result, fit_num$result)
  expect_message(goric(m, hypotheses = list(H1 = "g2 - g1 > 0.2*sd")), "residual standard deviation")
  # stored hypotheses contain the value (such that, e.g., benchmark() can use them)
  expect_false(grepl("sd", fit_sd$hypotheses_usr$H1))
  # mlm: one per outcome
  mm <- lm(cbind(y1 = y, y2 = y + rnorm(90)) ~ g - 1, data = d)
  expect_s3_class(suppressMessages(goric(mm, hypotheses = list(H1 = "y1.g2 - y1.g1 > 0.5*sd.y1"))),
                  "con_goric")
  expect_error(suppressMessages(goric(mm, hypotheses = list(H1 = "y1.g2 - y1.g1 > 0.5*sd"))),
               "sd.y1")
  # estimates as input: not available
  expect_error(goric(c(a = 1, b = .5), VCOV = diag(2), hypotheses = list(H1 = "a - b > 0.2*sd")),
               "fitted model object")
  # glm (non-gaussian): not available
  dg <- data.frame(y = rbinom(90, 1, .5), g = gl(3, 30))
  mg <- glm(y ~ g - 1, family = binomial, data = dg)
  expect_error(suppressMessages(goric(mg, hypotheses = list(H1 = "g2 - g1 > 0.2*sd"))), "binomial")
})


# --- 'sd' must be used as an effect-size cut-off ------------------------------------

test_that("'sd' in the hypotheses: allowed and not allowed forms", {
  set.seed(1)
  d <- data.frame(y = rnorm(90, rep(c(0, .3, .6), each = 30)), g = gl(3, 30))
  m <- lm(y ~ g - 1, data = d)
  ok <- c("g1 > sd", "g2 - g1 > 0.2*sd + g1", "(g2 - g1)/sd > 0.2", "g2 - g1 > sd/2",
          "g1 < g2 < g3; g3 - g1 > 0.8*sd")
  for (h in ok) expect_s3_class(suppressMessages(goric(m, hypotheses = list(H1 = h))), "con_goric")
  expect_error(suppressMessages(goric(m, hypotheses = list(H1 = "sd > 2"))), "does not contain any parameter")
  for (h in c("g2 - g1 > sd*g3", "g2 > g1*sd", "sd*(g2 - g1) > 1", "(g2 - g1)*sd > 1", "g2 - g1 > sd/g3")) {
    expect_error(suppressMessages(goric(m, hypotheses = list(H1 = h))), "multiplies")
  }
  # '(g2 - g1)/sd > 0.2' is the same as 'g2 - g1 > 0.2*sd'
  f1 <- suppressMessages(goric(m, hypotheses = list(H1 = "(g2 - g1)/sd > 0.2")))
  f2 <- suppressMessages(goric(m, hypotheses = list(H1 = "g2 - g1 > 0.2*sd")))
  expect_equal(f1$result, f2$result)
})


# --- ':' in parameter names (interactions, multivariate lm) ---------------------

test_that("names with a ':' can be used as such; other ':' and unknown names give an error with a hint", {
  set.seed(1); n <- 100
  x1 <- rnorm(n); y1 <- .3 * x1 + rnorm(n); y2 <- .2 * x1 + rnorm(n)
  fit <- lm(cbind(y1, y2) ~ x1)
  g <- goric(fit, hypotheses = list(H1 = "y1.x1 > 0; y2.x1 > 0"))
  expect_length(g$run_messages, 0)
  # a name of the model with a ':' is replaced by its label
  g_colon <- goric(fit, hypotheses = list(H1 = "y1:x1 > 0; y2:x1 > 0"))
  expect_equal(g_colon$result, g$result)
  expect_equal(goric(fit, hypotheses = list(H1 = "y1:(Intercept) > 0"))$result,
               goric(fit, hypotheses = list(H1 = "y1..Intercept. > 0"))$result)
  # unknown name: error that lists the names and explains the ':'
  e <- tryCatch(goric(fit, hypotheses = list(H1 = "x1 > 0")), error = conditionMessage)
  expect_match(e, "unknown parameter names: x1", fixed = TRUE)
  expect_match(e, "y1..Intercept., y1.x1, y2..Intercept., y2.x1", fixed = TRUE)
  expect_match(e, "a ':' is replaced by a '.'", fixed = TRUE)
  # the unknown names are shown in the same way for each version of lavaan 
  # (recent versions put them between quotes, older versions do not)
  e2 <- tryCatch(goric(fit, hypotheses = list(H1 = "x1 > 0; zz > 0")), 
                 error = conditionMessage)
  expect_match(e2, "unknown parameter names: x1, zz.", fixed = TRUE)
  expect_false(grepl("names: [\"'`]", e2))
  # interaction in lm: 'x1:x2' restricts the interaction, not x1
  d <- data.frame(y = rnorm(n), x1, x2 = rnorm(n))
  fit_i <- lm(y ~ x1 * x2, data = d)
  expect_equal(goric(fit_i, hypotheses = list(H1 = "x1:x2 > 0"))$result,
               goric(fit_i, hypotheses = list(H1 = "x1.x2 > 0"))$result)
  b <- coef(restriktor(fit_i, constraints = "x1:x2 < -1"))
  expect_equal(unname(b["x1:x2"]), -1, tolerance = 1e-8)
  expect_equal(goric(fit_i, hypotheses = list(H1 = "d := x1:x2 - x1; d > 0"))$result,
               goric(fit_i, hypotheses = list(H1 = "x1.x2 - x1 > 0"))$result)
  # any other ':' (not in ':=') gives an error
  expect_error(goric(c(a = .3, b = .2, cc = .1), VCOV = diag(3) * .01,
                     hypotheses = list(H1 = "a > 1:3")),
               "contain a ':'")
  # ':=' is still fine
  g2 <- goric(c(a = .3, b = .2), VCOV = diag(2) * .01,
              hypotheses = list(H1 = "d := a - b; d > 0"))
  expect_s3_class(g2, "con_goric")
})
