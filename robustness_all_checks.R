# ==============================================================================
# ROBUSTNESS REPRODUCTION: ALL THREE CHECKS IN ONE SCRIPT
# Jaeger & Bosten (2026), "The relation between attributions of mental capacities
# and moral standing across six diverse cultures", Psychological Science 37(4).
# Psychological Science reproduction report.
#
# WHAT THIS SCRIPT DOES
#   Re-analyses the authors' main-text models (H1, H2a-c, H3a-c; pooled sample plus
#   Brazil, India, Italy, Nigeria, Philippines, Saudi Arabia = 7 samples x 7
#   hypotheses = 49 tests) under three alternative analytic choices:
#     Check 1  How the three mind dimensions are compared (the authors' z-test)
#     Check 2  Random slopes ("maximal" mixed models) instead of random intercepts only
#     Check 3  Leave-one-entity-out (does any single entity drive a result?)
#
# STATUS OF THE CHECKS
#   All three checks were conceived AFTER reading the replication package. None is
#   preregistered (the original study was not preregistered either). All checks that
#   were run are reported; none was dropped. The decision rules below were written
#   BEFORE the corresponding results were seen.
#
# HOW TO RUN
#   1. Put this file in the folder that contains "data clean.csv" (the authors'
#      cleaned data, 17,570 rows = 1,255 participants x 14 entities).
#   2. Set the working directory to that folder (setwd(...)).

#
# RUN TIME (our run, R 4.5.2, lme4 1.1.37, lmerTest 3.2.1, Apple silicon)
#   Check 1: a few minutes (pooled model is the slowest)
#   Check 2: about 5 minutes in total (pooled maximal three-dimension model ~3.5 min)
#            Fits are cached in results/check2_cache, so a re-run is instant.
#   Check 3: about 30 seconds in total (intercept-only models are fast)
#
#
# HOW TO READ THE "RESULTS" COMMENTS
#   Blocks marked "RESULTS (our run)" contain the numbers we obtained and our
#   interpretation. They are comments, not code: if you re-run the script and get
#   different numbers, the comments are out of date, not the code.
# ==============================================================================

library(lme4)
library(lmerTest)   # adds Satterthwaite degrees of freedom and p-values to lmer models
library(tidyverse)
library(rio)

# ---- Settings -----------------------------------------------------------------
data_file        <- "data clean.csv"
run_check1       <- TRUE
run_check2       <- TRUE
run_check3       <- TRUE
do_satterthwaite <- TRUE    # check 2: Satterthwaite p-values (FALSE = Wald z only, quicker)
maxfun           <- 2e5     # check 2: maximum optimizer evaluations (bobyqa)

dir.create("results", showWarnings = FALSE)
dir.create("results/check2_cache", recursive = TRUE, showWarnings = FALSE)
data <- import(data_file)
stopifnot(all(c("moral_rating", "id", "target", "country",
                "mind_total_cnt_z", "mind_sentience_cnt_z",
                "mind_agencypc_cnt_z", "mind_agencysm_cnt_z") %in% names(data)))
cat("Rows:", nrow(data), "| participants:", n_distinct(data$id),
    "| entities:", n_distinct(data$target), "| countries:", n_distinct(data$country), "\n")

# ==============================================================================
# SHARED DEFINITIONS (used by all checks)
# ==============================================================================
# Variables (all mind predictors are participant-centred and z-standardised by the
# authors, so a coefficient = change in the 1-7 moral-standing rating per 1 SD of
# perceived mind for a given participant):
#   mind_total_cnt_z      overall mental complexity            -> H1
#   mind_sentience_cnt_z  sentience                            -> H2a
#   mind_agencypc_cnt_z   perceptual-cognitive agency          -> H2b
#   mind_agencysm_cnt_z   sociomoral agency                    -> H2c
# H3a: sentience > perceptual-cognitive; H3b: sentience > sociomoral;
# H3c: sociomoral > perceptual-cognitive (comparisons of the H2 coefficients).
samples <- c("Pooled", "Brazil", "India", "Italy", "Nigeria", "Philippines", "Saudi Arabia")
xs <- list(overall = "mind_total_cnt_z",
           dims    = c("mind_sentience_cnt_z", "mind_agencypc_cnt_z", "mind_agencysm_cnt_z"))
tt   <- c(sentience = "mind_sentience_cnt_z", pc = "mind_agencypc_cnt_z", sm = "mind_agencysm_cnt_z")
defs <- list("H3a Sentience > Perceptual-cognitive"  = c("sentience", "pc"),
             "H3b Sentience > Sociomoral"            = c("sentience", "sm"),
             "H3c Sociomoral > Perceptual-cognitive" = c("sm", "pc"))
term_map <- tibble(term = c("mind_total_cnt_z", unname(tt)), hyp = c("H1", "H2a", "H2b", "H2c"))

# The article's Table 2 (p. 248): TRUE = hypothesis marked as supported.
# A hypothesis counts as supported when p < .05 in the predicted (positive) direction.
article_H12 <- tribble(~hyp, ~Pooled, ~Brazil, ~India, ~Italy, ~Nigeria, ~Philippines, ~`Saudi Arabia`,
                       "H1",  TRUE,  TRUE,  TRUE,  TRUE,  TRUE,  TRUE,  TRUE,
                       "H2a", TRUE,  TRUE,  TRUE,  TRUE,  TRUE,  TRUE,  TRUE,
                       "H2b", FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE,
                       "H2c", TRUE,  FALSE, FALSE, FALSE, FALSE, TRUE,  FALSE) %>%
  pivot_longer(-hyp, names_to = "sample", values_to = "supported_article")
article_H3 <- tribble(~hypothesis, ~Pooled, ~Brazil, ~India, ~Italy, ~Nigeria, ~Philippines, ~`Saudi Arabia`,
                      "H3a Sentience > Perceptual-cognitive",  TRUE,  TRUE,  TRUE,  TRUE,  TRUE,  TRUE,  TRUE,
                      "H3b Sentience > Sociomoral",            TRUE,  TRUE,  TRUE,  TRUE,  FALSE, FALSE, TRUE,
                      "H3c Sociomoral > Perceptual-cognitive", FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE) %>%
  pivot_longer(-hypothesis, names_to = "sample", values_to = "supported_article")

fmt_p <- function(p) ifelse(is.na(p), "NA", ifelse(p < .001, "<.001", sub("^0", "", sprintf("%.3f", p))))

# The authors' model (main text): cross-classified linear mixed model with RANDOM
# INTERCEPTS ONLY: participant (id), entity (target), and country in the pooled model.
authors_formula <- function(family, pooled) {
  re <- c("(1 | id)", "(1 | target)", if (pooled) "(1 | country)")
  as.formula(paste("moral_rating ~", paste(xs[[family]], collapse = " + "), "+", paste(re, collapse = " + ")))
}

# ==============================================================================
# CHECK 1 - HOW THE MIND DIMENSIONS ARE COMPARED (H3a-H3c)
# ==============================================================================
# QUESTION
#   Does the way the authors test H3 (differences between dimensions) matter?
#
# WHY
#   The authors compare two coefficients with  z = (|b1| - |b2|) / sqrt(se1^2 + se2^2).
#   This has two features that a statistician might question:
#   (a) It uses ABSOLUTE values. A negative coefficient (e.g. India, perceptual-
#       cognitive agency: b = -0.099) then counts as a "strong" association, although
#       the hypothesis concerns positive associations.
#   (b) It ignores the covariance between the two coefficients. Both are estimated
#       in the same model from correlated predictors (coefficient correlations in
#       the pooled model: about -0.49 sentience/perceptual-cognitive, -0.17
#       sentience/sociomoral, -0.45 perceptual-cognitive/sociomoral). The correct
#       variance of a difference is  V1 + V2 - 2*Cov(b1, b2). With NEGATIVE
#       covariance, ignoring it UNDERSTATES the standard error and inflates z.
#
# WHAT WE DO
#   Refit the authors' main-text three-dimension models from data clean.csv (pooled +
#   6 countries), confirm all 21 coefficients match the article, then compute each
#   contrast in four specifications:
#     A  authors' original:      |b1| - |b2|, SE without covariance
#     B  + covariance:           |b1| - |b2|, SE with covariance
#     C  signed, no covariance:   b1  -  b2,  SE without covariance
#     D  signed + covariance:     b1  -  b2,  SE from the full variance-covariance
#        matrix (also as a Satterthwaite t-test). D is our proposed "correct" test.
#   A must reproduce the article (pooled z = 11.28, 10.65, 1.61). The reported
#   comparison in the report is A (original) vs D (corrected).
#
# DECISION RULE (fixed beforehand): a conclusion changes if (p < .05 and estimate > 0)
#   differs from the mark in the article's Table 2.
if (run_check1) {
  cat("\n\n################ CHECK 1: contrasts between mind dimensions ################\n")
  f_dim <- moral_rating ~ mind_sentience_cnt_z + mind_agencypc_cnt_z + mind_agencysm_cnt_z
  c1_fit <- function(s) {
    if (s == "Pooled") lmer(update(f_dim, . ~ . + (1|id) + (1|target) + (1|country)), data = data)
    else               lmer(update(f_dim, . ~ . + (1|id) + (1|target)), data = filter(data, country == s))
  }
  fits <- setNames(lapply(samples, function(s) { cat("Fitting:", s, "\n"); c1_fit(s) }), samples)
  
  # --- 1a. Sanity check: do the refits reproduce the article's 21 coefficients? ---
  article_b <- tribble(
    ~sample,         ~term,                  ~b_article,
    "Pooled",        "mind_sentience_cnt_z",  0.403, "Pooled", "mind_agencypc_cnt_z",  0.012, "Pooled", "mind_agencysm_cnt_z",  0.063,
    "Brazil",        "mind_sentience_cnt_z",  0.576, "Brazil", "mind_agencypc_cnt_z",  0.039, "Brazil", "mind_agencysm_cnt_z",  0.072,
    "India",         "mind_sentience_cnt_z",  0.378, "India",  "mind_agencypc_cnt_z", -0.099, "India",  "mind_agencysm_cnt_z",  0.067,
    "Italy",         "mind_sentience_cnt_z",  0.508, "Italy",  "mind_agencypc_cnt_z",  0.074, "Italy",  "mind_agencysm_cnt_z",  0.000,
    "Nigeria",       "mind_sentience_cnt_z",  0.239, "Nigeria","mind_agencypc_cnt_z",  0.008, "Nigeria","mind_agencysm_cnt_z",  0.094,
    "Philippines",   "mind_sentience_cnt_z",  0.245, "Philippines","mind_agencypc_cnt_z", -0.018, "Philippines","mind_agencysm_cnt_z", 0.155,
    "Saudi Arabia",  "mind_sentience_cnt_z",  0.414, "Saudi Arabia","mind_agencypc_cnt_z", -0.001, "Saudi Arabia","mind_agencysm_cnt_z", 0.013)
  refit <- map_dfr(samples, function(s) {
    cf <- coef(summary(fits[[s]]))
    tibble(sample = s, term = rownames(cf), b = cf[, "Estimate"], se = cf[, "Std. Error"],
           t = cf[, "t value"], p = cf[, "Pr(>|t|)"])
  }) %>% filter(term %in% tt) %>%
    left_join(article_b, by = c("sample", "term")) %>%
    mutate(rounds_to_article = abs(round(b, 3) - b_article) < 1e-9)
  cat("\n=== Refit from data clean.csv vs. article coefficients ===\n")
  print(refit %>% mutate(across(c(b, se, t), ~ round(.x, 3)), p = signif(p, 3)), n = Inf)
  cat("Coefficients that round to the article's value:", sum(refit$rounds_to_article), "of", nrow(refit), "\n")
  write.csv(refit, "results/check1_refit_coefficients.csv", row.names = FALSE)
  
  # --- 1b. Contrasts in four specifications ---
  c1_contrasts <- function(m, s) {
    b <- fixef(m); V <- as.matrix(vcov(m))
    map_dfr(names(defs), function(h) {
      i <- tt[[defs[[h]][1]]]; j <- tt[[defs[[h]][2]]]
      si <- sign(b[[i]]); sj <- sign(b[[j]])
      var_nocov <- V[i, i] + V[j, j]
      var_abs   <- V[i, i] + V[j, j] - 2 * si * sj * V[i, j]
      var_sgn   <- V[i, i] + V[j, j] - 2 * V[i, j]
      tibble(sample = s, hypothesis = h,
             spec = c("A authors (abs, no cov)", "B abs + cov", "C signed, no cov", "D signed + cov"),
             estimate = c(abs(b[[i]]) - abs(b[[j]]), abs(b[[i]]) - abs(b[[j]]),
                          b[[i]] - b[[j]],           b[[i]] - b[[j]]),
             se = sqrt(c(var_nocov, var_abs, var_nocov, var_sgn)),
             cor_coef = V[i, j] / sqrt(V[i, i] * V[j, j]))
    })
  }
  res <- map2_dfr(fits, names(fits), c1_contrasts) %>%
    mutate(z = estimate / se, p = 2 * pnorm(-abs(z)), supported = p < .05 & z > 0)
  
  # Satterthwaite t-test for the signed contrast with covariance (specification D)
  sat <- map_dfr(samples, function(s) {
    m <- fits[[s]]; nm <- names(fixef(m))
    map_dfr(names(defs), function(h) {
      L <- setNames(numeric(length(nm)), nm)
      L[tt[[defs[[h]][1]]]] <- 1; L[tt[[defs[[h]][2]]]] <- -1
      r <- tryCatch(as.data.frame(contest1D(m, L, confint = TRUE)), error = function(e) NULL)
      if (is.null(r)) return(tibble(sample = s, hypothesis = h))
      tibble(sample = s, hypothesis = h, estimate = r$Estimate, se = r$`Std. Error`,
             df = r$df, t = r$`t value`, lower = r$lower, upper = r$upper, p_satt = r$`Pr(>|t|)`)
    })
  })
  
  res <- res %>% left_join(article_H3, by = c("hypothesis", "sample")) %>%
    mutate(differs_from_article = supported != supported_article)
  
  wide <- res %>%
    mutate(cell = sprintf("%.2f (%s) %s", z, fmt_p(p), ifelse(supported, "yes", "no"))) %>%
    select(hypothesis, sample, spec, cell) %>%
    pivot_wider(names_from = spec, values_from = cell) %>%
    mutate(sample = factor(sample, levels = samples)) %>% arrange(hypothesis, sample)
  
  cat("\n=== Contrasts: z (p) supported? by specification ===\n")
  print(wide, n = Inf, width = Inf)
  cat("\n=== Specification A reproduces the authors' z-tests? (pooled: 11.28, 10.65, 1.61) ===\n")
  print(res %>% filter(sample == "Pooled", startsWith(spec, "A")) %>% select(hypothesis, z, p), width = Inf)
  cat("\n=== Cells whose conclusion differs from the article ===\n")
  print(res %>% filter(differs_from_article) %>% select(sample, hypothesis, spec, z, p), n = Inf, width = Inf)
  cat("\nNumber of differing cells per specification (out of 21):\n")
  print(res %>% group_by(spec) %>% summarise(n_differ = sum(differs_from_article)))
  cat("\n=== Satterthwaite t-test for specification D ===\n")
  print(sat %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf, width = Inf)
  
  write.csv(res,  "results/check1_contrasts_long.csv", row.names = FALSE)
  write.csv(wide, "results/check1_contrasts_wide.csv", row.names = FALSE)
  write.csv(sat,  "results/check1_contrasts_satterthwaite.csv", row.names = FALSE)
}
# RESULTS (our run) - CHECK 1
#   * All 21 refitted coefficients equal the article's values at three decimals.
#     Specification A reproduces the authors' pooled z-tests (11.28, 10.65, 1.61).
#   * No conclusion changes in any of the 21 comparisons (0 of 21 differ from Table 2
#     under D; also none under B and C).
#   * The test statistics shrink, as expected from the negative covariance. Pooled:
#       H3a z 11.28 -> t 9.24;  H3b 10.65 -> 9.88;  H3c 1.61 -> 1.34.
#   * Two country comparisons end up just above .05: H3c India (t = 1.92, p = .055) and
#     H3c Philippines (t = 1.89, p = .058). These are cells the article marks as NOT
#     supported, so their conclusion is unchanged, but they are borderline.
#   * H3c India shows the absolute-value problem: the authors' version gives
#     z = -0.46 (because |-0.099| > |0.067|), the signed version gives a POSITIVE
#     difference (0.166).
#   INTERPRETATION: the authors' simplifications of the test are statistically
#   questionable but do not affect any conclusion in the article. Robust.

# ==============================================================================
# CHECK 2 - RANDOM SLOPES ("MAXIMAL" MIXED MODELS)
# ==============================================================================
# QUESTION
#   Do the conclusions hold when the models allow the effect of the mind predictors
#   to differ between participants, between entities (and between countries in the
#   pooled model), instead of assuming one common effect?
#
# WHY
#   The authors' models have random intercepts only: every participant and every
#   entity is allowed a different baseline moral standing, but the SLOPE (effect of
#   mind) is assumed identical for all. Mind scores vary mostly BETWEEN entities
#   (rock vs. adult human), so the effect is identified largely from 14 entities. With
#   random intercepts only, standard errors behave as if 17,570 ratings were
#   independent evidence about that effect. This is the well-documented
#   anti-conservative bias of omitted random slopes (Barr et al., 2013; Schielzeth &
#   Forstmeier, 2009; Judd, Westfall & Kenny, 2012). The authors say they tried
#   random slopes and the models did not converge; their own Bayesian check
#   (supplement, robustness check 3) does include random slopes by participant,
#   entity and country.
#
# WHAT WE DO - decision rule fixed BEFORE seeing results
#   For each sample (6 countries + pooled) and each model family (overall mind = H1;
#   three dimensions = H2/H3) fit, in this order, and RETAIN THE FIRST structure that
#   converges without warnings and is not singular (isSingular, tolerance 1e-4):
#     1 maximal        correlated slopes by id and entity (and country when pooled)
#     2 zerocorr       the same, slope correlations fixed at zero (||)
#     3 target_slopes  slopes by entity only; participant intercept only
#     4 id_slopes      slopes by participant only; entity intercept only
#   If none qualifies, the authors' model stands. The authors' intercept-only model is
#   always fitted as the reference. ("Singular" = a variance estimated at zero or a
#   correlation at +/-1: the model is more complex than the data can support.)
#   p-values: Satterthwaite (lmerTest) for coefficients. For H3 contrasts we report
#   A (authors' z-test, Wald p, as in Check 1) and D (signed contrast with covariance,
#   Satterthwaite). Wald z is anti-conservative when slopes vary over only 14 entities.
c2_ladder <- c("maximal", "zerocorr", "target_slopes", "id_slopes")

c2_formula <- function(family, structure, pooled) {
  x <- xs[[family]]; slopes <- paste(x, collapse = " + ")
  re <- switch(structure,
               maximal       = c(sprintf("(1 + %s | id)", slopes), sprintf("(1 + %s | target)", slopes),
                                 if (pooled) sprintf("(1 + %s | country)", slopes)),
               zerocorr      = c(sprintf("(1 + %s || id)", slopes), sprintf("(1 + %s || target)", slopes),
                                 if (pooled) sprintf("(1 + %s || country)", slopes)),
               target_slopes = c("(1 | id)", sprintf("(1 + %s || target)", slopes), if (pooled) "(1 | country)"),
               id_slopes     = c(sprintf("(1 + %s || id)", slopes), "(1 | target)", if (pooled) "(1 | country)"),
               intercepts    = c("(1 | id)", "(1 | target)", if (pooled) "(1 | country)"))
  as.formula(paste("moral_rating ~", paste(x, collapse = " + "), "+", paste(re, collapse = " + ")))
}

c2_contrasts <- function(b, V) {
  map_dfr(names(defs), function(h) {
    i <- tt[[defs[[h]][1]]]; j <- tt[[defs[[h]][2]]]
    tibble(hypothesis = h, spec = c("A authors (abs, no cov)", "D signed + cov"),
           estimate = c(abs(b[[i]]) - abs(b[[j]]), b[[i]] - b[[j]]),
           se = sqrt(c(V[i, i] + V[j, j], V[i, i] + V[j, j] - 2 * V[i, j])))
  }) %>% mutate(z = estimate / se, p_wald = 2 * pnorm(-abs(z)))
}

c2_sat_contrasts <- function(ml) {
  nm <- names(fixef(ml))
  map_dfr(names(defs), function(h) {
    L <- setNames(numeric(length(nm)), nm)
    L[tt[[defs[[h]][1]]]] <- 1; L[tt[[defs[[h]][2]]]] <- -1
    r <- tryCatch(as.data.frame(contest1D(ml, L)), error = function(e) NULL)
    if (is.null(r)) return(tibble(hypothesis = h, df = NA_real_, t_satt = NA_real_, p_satt = NA_real_))
    tibble(hypothesis = h, df = r$df, t_satt = r$`t value`, p_satt = r$`Pr(>|t|)`)
  })
}

# Fit one model (cached on disk), capturing every warning/message.
c2_fit <- function(family, structure, s, force_sat = FALSE) {
  key <- file.path("results/check2_cache", sprintf("%s__%s__%s.rds", family, gsub(" ", "_", s), structure))
  if (file.exists(key)) return(readRDS(key))
  pooled <- s == "Pooled"
  d <- if (pooled) data else filter(data, country == s)
  f <- c2_formula(family, structure, pooled)
  msgs <- character(0); t0 <- Sys.time()
  m <- withCallingHandlers(
    tryCatch(lme4::lmer(f, data = d, control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = maxfun))),
             error = function(e) { msgs <<- c(msgs, paste("ERROR:", conditionMessage(e))); NULL }),
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") },
    message = function(mm) { msgs <<- c(msgs, trimws(conditionMessage(mm))); invokeRestart("muffleMessage") })
  out <- list(family = family, structure = structure, sample = s, fitted = !is.null(m),
              formula = paste(deparse(f, width.cutoff = 500), collapse = " "),
              secs = as.numeric(difftime(Sys.time(), t0, units = "secs")),
              messages = paste(unique(msgs), collapse = " | "), ok = FALSE)
  if (!is.null(m)) {
    out$singular  <- isSingular(m, tol = 1e-4)
    out$converged <- !any(grepl("converge|unidentifiable|unable to evaluate|Hessian", msgs, ignore.case = TRUE))
    out$ok <- out$converged && !out$singular
    cf <- summary(m)$coefficients
    out$coefs  <- tibble(term = rownames(cf), b = cf[, 1], se = cf[, 2], z = cf[, 3], p_wald = 2 * pnorm(-abs(cf[, 3])))
    out$varcor <- as.data.frame(VarCorr(m))
    if (family == "dims" && (out$ok || force_sat)) out$contrasts <- c2_contrasts(fixef(m), as.matrix(vcov(m)))
    if (do_satterthwaite && (out$ok || force_sat)) {
      t1 <- Sys.time()
      ml <- tryCatch(lmerTest::as_lmerModLmerTest(m), error = function(e) NULL)
      if (!is.null(ml)) {
        cs <- coef(summary(ml))
        out$sat_coefs <- tibble(term = rownames(cs), df = cs[, "df"], t_satt = cs[, "t value"], p_satt = cs[, "Pr(>|t|)"])
        if (family == "dims") out$sat_contrasts <- c2_sat_contrasts(ml)
      }
      out$secs_sat <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
    }
  }
  saveRDS(out, key)
  out
}

# Walk down the ladder for one sample/family and keep the first acceptable structure.
c2_run <- function(family, s) {
  cat(sprintf("\n[%s] %s / %s\n", format(Sys.time(), "%H:%M:%S"), family, s))
  ref <- c2_fit(family, "intercepts", s, force_sat = TRUE)
  tried <- list(); retained <- NULL
  for (st in c2_ladder) {
    r <- c2_fit(family, st, s)
    cat(sprintf("   %-14s %s (%.0f s)\n", st,
                if (isTRUE(r$ok)) "RETAINED"
                else if (r$fitted) paste0("not retained:", if (isTRUE(r$singular)) " singular" else "",
                                          if (!isTRUE(r$converged)) " no convergence" else "")
                else "failed", r$secs))
    tried[[st]] <- r
    if (isTRUE(r$ok)) { retained <- r; break }
  }
  list(reference = ref, tried = tried, retained = retained)
}

if (run_check2) {
  cat("\n\n################ CHECK 2: random slopes ################\n")
  samples_c2 <- c("Brazil", "India", "Italy", "Nigeria", "Philippines", "Saudi Arabia", "Pooled")
  runs <- list()
  for (fam in c("overall", "dims")) for (s in samples_c2) runs[[paste(fam, s, sep = "|")]] <- c2_run(fam, s)
  
  # --- 2a. Diagnostics: every fit that was executed ---
  diag_tbl <- map_dfr(runs, function(x) map_dfr(c(list(reference = x$reference), x$tried), function(r)
    tibble(family = r$family, sample = r$sample, structure = r$structure, fitted = r$fitted,
           converged = r$converged %||% NA, singular = r$singular %||% NA,
           retained = isTRUE(r$ok) && r$structure != "intercepts",
           secs = round(r$secs), messages = r$messages)))
  cat("\n=== Diagnostics: all fits executed ===\n"); print(diag_tbl %>% select(-messages), n = Inf, width = Inf)
  
  # --- 2b. Coefficients H1, H2a-c: authors' model (reference) vs retained structure ---
  rows_coef <- function(r, role) {
    sc <- r$sat_coefs %||% tibble(term = character(), df = numeric(), t_satt = numeric(), p_satt = numeric())
    r$coefs %>% filter(term %in% term_map$term) %>% left_join(sc, by = "term") %>%
      mutate(family = r$family, sample = r$sample, structure = r$structure, role = role,
             hyp = term_map$hyp[match(term, term_map$term)])
  }
  coefs_all <- map_dfr(runs, function(x)
    bind_rows(rows_coef(x$reference, "reference"), rows_coef(x$retained %||% x$reference, "retained"))) %>%
    mutate(p_use = coalesce(p_satt, p_wald), supported = p_use < .05 & b > 0) %>%
    left_join(article_H12, by = c("hyp", "sample")) %>%
    mutate(differs_from_article = supported != supported_article)
  
  cat("\n=== H1-H2c: reference (intercepts) vs retained structure: b (p) ===\n")
  print(coefs_all %>% mutate(cell = sprintf("%.3f (%s)", b, fmt_p(p_use))) %>%
          select(family, sample, hyp, role, structure, cell) %>%
          pivot_wider(names_from = role, values_from = c(cell, structure)) %>%
          arrange(family, hyp, sample), n = Inf, width = Inf)
  cat("\n=== H1-H2c: retained-model conclusions that differ from the article ===\n")
  print(coefs_all %>% filter(role == "retained", differs_from_article) %>%
          select(family, sample, hyp, structure, b, p_use), n = Inf, width = Inf)
  
  # --- 2c. Contrasts H3a-c: reference vs retained ---
  rows_contr <- function(r, role) {
    if (is.null(r$contrasts)) return(NULL)
    sc <- r$sat_contrasts %||% tibble(hypothesis = character(), df = numeric(), t_satt = numeric(), p_satt = numeric())
    r$contrasts %>% left_join(mutate(sc, spec = "D signed + cov"), by = c("hypothesis", "spec")) %>%
      mutate(family = r$family, sample = r$sample, structure = r$structure, role = role)
  }
  contr_all <- map_dfr(runs, function(x) if (x$reference$family != "dims") NULL else
    bind_rows(rows_contr(x$reference, "reference"), rows_contr(x$retained %||% x$reference, "retained"))) %>%
    mutate(p_use = coalesce(p_satt, p_wald), supported = p_use < .05 & estimate > 0) %>%
    left_join(article_H3, by = c("hypothesis", "sample")) %>%
    mutate(differs_from_article = supported != supported_article)
  cat("\n=== H3a-H3c: z or t (p) by role and specification (A = Wald z, D = Satterthwaite t) ===\n")
  print(contr_all %>% mutate(cell = sprintf("%.2f (%s)", ifelse(is.na(t_satt), z, t_satt), fmt_p(p_use))) %>%
          select(hypothesis, sample, role, spec, structure, cell) %>%
          arrange(hypothesis, sample, role, spec), n = Inf, width = Inf)
  cat("\n=== H3: retained-model conclusions that differ from the article ===\n")
  print(contr_all %>% filter(role == "retained", differs_from_article) %>%
          select(sample, hypothesis, spec, structure, estimate, p_use), n = Inf, width = Inf)
  
  write.csv(diag_tbl,  "results/check2_diagnostics.csv",  row.names = FALSE)
  write.csv(coefs_all, "results/check2_coefficients.csv", row.names = FALSE)
  write.csv(contr_all, "results/check2_contrasts.csv",    row.names = FALSE)
  write.csv(map_dfr(runs, function(x) { r <- x$retained %||% x$reference
  if (is.null(r$varcor)) NULL else mutate(r$varcor, family = r$family, sample = r$sample, structure = r$structure) }),
  "results/check2_variance_components.csv", row.names = FALSE)
}
# RESULTS (our run) - CHECK 2
#   Which structure was retained
#     Overall mind (H1): maximal in 6 of 7 samples; zero-correlation slopes in the
#       Philippines (maximal was singular there).
#     Three dimensions (H2/H3): the maximal model was SINGULAR IN ALL 7 SAMPLES.
#       Retained: slopes by entity only (Brazil, India, Nigeria, Saudi Arabia, pooled);
#       zero-correlation slopes by participant and entity (Italy, Philippines).
#   What held (relative to Table 2)
#     * H1: positive and significant in all 7 samples (pooled 0.403 -> 0.448).
#     * H2a sentience: significant in all 7 samples (pooled 0.403 -> 0.361; weakest:
#       Philippines p = .021, Nigeria p = .020).
#     * H2b perceptual-cognitive: not significant anywhere (closest: Italy p = .064).
#     * H3b (sentience > sociomoral): all 7 conclusions unchanged; H3c: unchanged.
#     * Sentience keeps the largest point estimate in every sample.
#   What changed (6 of 49 conclusions)
#     * H2c sociomoral, pooled: b = 0.063 (p = .002) -> 0.017 (p = .858).
#     * H2c sociomoral, Philippines: 0.155 (p = .002) -> 0.178 (p = .060).
#     * H3a sentience > perceptual-cognitive, no longer significant in India, Italy,
#       Nigeria, Philippines (spec A p = .077, .144, .081, .136; spec D .110, .198, .126,
#       .198). Still significant pooled (p = .025 / .039), Brazil and Saudi Arabia.
#   WHY (our reasoning, not separately tested): with slopes by entity, the effect is
#   effectively estimated from 14 entities, which makes standard errors larger.
#   The three dimensions are also correlated across the 14 entities, so individual
#   dimension coefficients are unstable (pooled perceptual-cognitive 0.012 -> 0.126).
#   COMPARISON WITH THE AUTHORS' BAYESIAN CHECK (supplement Table S9; read from the
#   PDF, not re-run): their ordinal model with random slopes by participant, entity
#   and country also finds pooled sociomoral agency NOT supported (b = 0.084, 95% CrI
#   [-0.34, 0.48]) and sentience supported everywhere except Nigeria. Our check is
#   consistent with it. The main text says results were "generally similar".
#   Caveats: (i) retained structures differ between samples; (ii) with 14 entities,
#   non-significance is not evidence that dimensions have equal effects; (iii) the
#   14 entities are a chosen set, not a random sample, which the authors could argue
#   makes entity slopes less necessary (but they do include an entity random intercept).
#   INTERPRETATION: H1 and sentience (H2a) are robust; the pooled sociomoral
#   association (H2c) and the sentience > perceptual-cognitive difference in four
#   countries (H3a) are NOT robust to random slopes.

# ==============================================================================
# CHECK 3 - LEAVE-ONE-ENTITY-OUT
# ==============================================================================
# QUESTION
#   Does any single one of the 14 entities drive a result?
#
# WHY
#   Check 2 showed that the evidence rests on few entity-level differences. The
#   complementary question is which entities carry it. Some entities are special:
#   Siri has high agency but no sentience; a rock has neither; an adult human has both.
#
# WHAT WE DO - decision rule fixed BEFORE seeing results
#   For each entity, drop ALL its ratings and refit the authors' own model (random
#   intercepts only, so that this check isolates entity influence from Check 2).
#   Fit H1, H2a-c and the H3 contrasts in all 7 samples: 14 drops + 1 baseline per
#   model. The z-scored mind variables are NOT recomputed after dropping (we use the
#   authors' scores as they are). All 14 drops are reported; none is excluded.
#   A conclusion "flips" when (p < .05 and estimate > 0) differs from Table 2.
#   H1-H2: Satterthwaite p. H3: spec A (authors' z, Wald p) and spec D (signed +
#   covariance, Satterthwaite p). The baseline refit (nothing dropped) must show 0
#   differences from the article: this tests the pipeline.
c3_contrasts <- function(m) {
  b <- fixef(m); V <- as.matrix(vcov(m)); nm <- names(b)
  map_dfr(names(defs), function(h) {
    i <- tt[[defs[[h]][1]]]; j <- tt[[defs[[h]][2]]]
    estA <- abs(b[[i]]) - abs(b[[j]]); seA <- sqrt(V[i, i] + V[j, j])
    estD <- b[[i]] - b[[j]]
    L <- setNames(numeric(length(nm)), nm); L[i] <- 1; L[j] <- -1
    r <- tryCatch(as.data.frame(contest1D(m, L)), error = function(e) NULL)
    tibble(hypothesis = h, estA = estA, seA = seA, zA = estA / seA, pA = 2 * pnorm(-abs(estA / seA)),
           estD = estD,
           dfD = if (is.null(r)) NA_real_ else r$df,
           tD  = if (is.null(r)) NA_real_ else r$`t value`,
           pD  = if (is.null(r)) NA_real_ else r$`Pr(>|t|)`)
  })
}

c3_fit <- function(s, fam, drop) {
  d <- if (s == "Pooled") data else filter(data, country == s)
  if (drop != "none") d <- filter(d, as.character(target) != drop)
  msgs <- character(0)
  m <- withCallingHandlers(
    tryCatch(lmerTest::lmer(authors_formula(fam, s == "Pooled"), data = d),
             error = function(e) { msgs <<- c(msgs, paste("ERROR:", conditionMessage(e))); NULL }),
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") },
    message = function(mm) { msgs <<- c(msgs, trimws(conditionMessage(mm))); invokeRestart("muffleMessage") })
  note <- paste(unique(msgs), collapse = " | ")
  if (is.null(m)) return(list(coefs = NULL, contr = NULL, note = note, n = nrow(d)))
  cs <- coef(summary(m))
  coefs <- tibble(term = rownames(cs), b = cs[, "Estimate"], se = cs[, "Std. Error"],
                  df = cs[, "df"], t = cs[, "t value"], p = cs[, "Pr(>|t|)"]) %>%
    filter(term %in% term_map$term) %>% mutate(hyp = term_map$hyp[match(term, term_map$term)])
  list(coefs = coefs, contr = if (fam == "dims") c3_contrasts(m) else NULL, note = note, n = nrow(d))
}

if (run_check3) {
  cat("\n\n################ CHECK 3: leave-one-entity-out ################\n")
  entities <- sort(unique(as.character(data$target)))
  cat("Entities found (", length(entities), "):", paste(gsub("\n", " ", entities), collapse = "; "), "\n")
  stopifnot(length(entities) == 14)
  drops <- c("none", entities)
  coef_rows <- list(); contr_rows <- list(); fit_log <- list(); t0 <- Sys.time()
  for (s in samples) {
    cat(sprintf("\n[%s] %s\n", format(Sys.time(), "%H:%M:%S"), s))
    for (fam in names(xs)) for (dr in drops) {
      r <- c3_fit(s, fam, dr); key <- paste(s, fam, dr, sep = "|")
      fit_log[[key]] <- tibble(sample = s, family = fam, dropped = dr, n_ratings = r$n,
                               fitted = !is.null(r$coefs), note = r$note)
      if (!is.null(r$coefs)) coef_rows[[key]] <- mutate(r$coefs, sample = s, family = fam, dropped = dr)
      if (!is.null(r$contr)) contr_rows[[key]] <- mutate(r$contr, sample = s, dropped = dr)
    }
    cat(sprintf("   done (%.1f min elapsed)\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  fit_log3   <- bind_rows(fit_log)
  coefs3     <- bind_rows(coef_rows)
  contr3     <- bind_rows(contr_rows)
  cat("\n=== Fit log: fits with warnings/messages or failures ===\n")
  print(fit_log3 %>% filter(!fitted | note != "") %>% select(sample, family, dropped, fitted, note), n = Inf, width = Inf)
  cat("Total fits:", nrow(fit_log3), "| failed:", sum(!fit_log3$fitted), "| with messages:", sum(fit_log3$note != ""), "\n")
  
  # --- 3a. H1, H2a-c ---
  coefs3 <- coefs3 %>% left_join(article_H12, by = c("hyp", "sample")) %>%
    mutate(supported = p < .05 & b > 0, flip = supported != supported_article)
  summ_coef <- coefs3 %>% group_by(hyp, sample) %>%
    summarise(original = b[dropped == "none"], p_original = p[dropped == "none"],
              b_min = min(b[dropped != "none"]), b_max = max(b[dropped != "none"]),
              p_min = min(p[dropped != "none"]), p_max = max(p[dropped != "none"]),
              baseline_flip = flip[dropped == "none"], n_flip = sum(flip[dropped != "none"]),
              flipped_by = paste(gsub("\n", " ", dropped[dropped != "none" & flip]), collapse = ", "), .groups = "drop") %>%
    mutate(sample = factor(sample, levels = samples)) %>% arrange(hyp, sample)
  cat("\n=== H1-H2c: baseline refit vs article, range over the 14 drops, flips ===\n")
  print(summ_coef %>% mutate(original = sprintf("%.3f (%s)", original, fmt_p(p_original)),
                             b_range = sprintf("%.3f to %.3f", b_min, b_max),
                             p_range = sprintf("%s to %s", fmt_p(p_min), fmt_p(p_max))) %>%
          select(hyp, sample, original, b_range, p_range, baseline_flip, n_flip, flipped_by), n = Inf, width = Inf)
  
  # --- 3b. H3a-c in two specifications ---
  contr_long <- bind_rows(
    contr3 %>% transmute(sample, dropped, hypothesis, spec = "A authors (abs, no cov; Wald)", estimate = estA, p = pA),
    contr3 %>% transmute(sample, dropped, hypothesis, spec = "D signed + cov (Satterthwaite)", estimate = estD, p = pD)) %>%
    left_join(article_H3, by = c("hypothesis", "sample")) %>%
    mutate(supported = p < .05 & estimate > 0, flip = supported != supported_article)
  summ_contr <- contr_long %>% group_by(spec, hypothesis, sample) %>%
    summarise(original = estimate[dropped == "none"], p_original = p[dropped == "none"],
              p_min = min(p[dropped != "none"]), p_max = max(p[dropped != "none"]),
              baseline_flip = flip[dropped == "none"], n_flip = sum(flip[dropped != "none"]),
              flipped_by = paste(gsub("\n", " ", dropped[dropped != "none" & flip]), collapse = ", "), .groups = "drop") %>%
    mutate(sample = factor(sample, levels = samples)) %>% arrange(spec, hypothesis, sample)
  for (sp in unique(summ_contr$spec)) {
    cat("\n=== H3a-H3c, specification", sp, "===\n")
    print(summ_contr %>% filter(spec == sp) %>%
            mutate(original = sprintf("%.3f (%s)", original, fmt_p(p_original)),
                   p_range = sprintf("%s to %s", fmt_p(p_min), fmt_p(p_max))) %>%
            select(hypothesis, sample, original, p_range, baseline_flip, n_flip, flipped_by), n = Inf, width = Inf)
  }
  
  # --- 3c. Overview ---
  cat("\n=== Overview ===\n")
  cat("Baseline cells that differ from the article:", sum(summ_coef$baseline_flip), "of 28 (H1-H2c) and",
      sum(summ_contr$baseline_flip[startsWith(summ_contr$spec, "A")]), "of 21 (H3, spec A)\n")
  cat("Cells with at least one flip among the 14 drops: H1-H2c:", sum(summ_coef$n_flip > 0), "of 28;",
      "H3 spec A:", sum(summ_contr$n_flip[startsWith(summ_contr$spec, "A")] > 0), "of 21;",
      "H3 spec D:", sum(summ_contr$n_flip[startsWith(summ_contr$spec, "D")] > 0), "of 21\n")
  flips_by_entity <- bind_rows(
    coefs3 %>% filter(dropped != "none") %>% transmute(dropped, flip),
    contr_long %>% filter(dropped != "none", startsWith(spec, "A")) %>% transmute(dropped, flip)) %>%
    group_by(dropped) %>% summarise(n_flips = sum(flip), n_cells = n(), .groups = "drop") %>%
    mutate(dropped = gsub("\n", " ", dropped)) %>% arrange(desc(n_flips))
  cat("\nFlips per dropped entity (all cells; H1-H2c and H3 spec A):\n"); print(flips_by_entity, n = Inf)
  
  # --- 3d. Loose end: the one fit with a convergence warning (pooled, three dimensions,
  #         Siri dropped). Refit with a different optimizer and compare. ---
  cat("\n=== Re-check of the fit with a convergence warning (pooled dims, without Siri) ===\n")
  d_nosiri <- filter(data, as.character(target) != "Siri")
  m_chk <- lmerTest::lmer(authors_formula("dims", TRUE), data = d_nosiri,
                          control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
  print(summary(m_chk)$coefficients[, c("Estimate", "Pr(>|t|)")])
  print(coefs3 %>% filter(sample == "Pooled", family == "dims", dropped == "Siri") %>% select(term, b, p))
  
  write.csv(fit_log3,   "results/check3_fit_log.csv",              row.names = FALSE)
  write.csv(coefs3,     "results/check3_coefficients_long.csv",    row.names = FALSE)
  write.csv(contr_long, "results/check3_contrasts_long.csv",       row.names = FALSE)
  write.csv(summ_coef,  "results/check3_summary_coefficients.csv", row.names = FALSE)
  write.csv(summ_contr, "results/check3_summary_contrasts.csv",    row.names = FALSE)
  write.csv(flips_by_entity, "results/check3_flips_by_entity.csv", row.names = FALSE)
}
# RESULTS (our run) - CHECK 3
#   Pipeline check: the baseline refit shows 0 of 28 (H1-H2c) and 0 of 21 (H3) cells
#   differing from the article. 210 model fits; one convergence message (see 3d).
#   Of 686 conclusions (49 tests x 14 drops), 26 flipped (3.8%) in the primary view
#   (H1-H2c and H3 spec A): 7 losses of significance, 19 gains.
#   * H1 and H2a (sentience): NO flips anywhere. Weakest: Philippines H2a p up to .036.
#   * Entities without any influence: Human adult, Pig, Dog, Chimpanzee, Bird,
#     1-week-old baby. Flips per entity: Siri 8, Rock 4, 1-month-old embryo 3, Fly 3,
#     adult in coma 3, 1-year-old child 2, Tree 2, Fish 1.
#   * Losses (all in cells the article marks as supported): H2c pooled (Fly, Siri);
#     H3a India, Italy, Philippines (Siri); H3a Nigeria (Fly, Siri).
#   * Gains (article's null becomes significant): H2b pooled, Brazil, Italy (Siri);
#     H2c Brazil, India, Nigeria; H3b Nigeria; H3c pooled, Philippines. Most of these
#     cells had a baseline p just above .05 (e.g. H3c India .055, Philippines .058,
#     H2c Nigeria .071, H3b Nigeria .076), so crossing .05 in some of 14 variants is
#     expected. Not borderline: pooled H2b without Siri (b = 0.121, p < .001).
#   * Spec D adds flips in cells with baseline p ~ .055-.058 (H3c India 6 drops,
#     H3c Philippines 5) and H3a Nigeria (5), same pattern.
#   INTERPRETATION (ours, not tested): Siri is the one entity that separates agency
#   from sentience (high agency, low sentience). Without it the dimensions are more
#   collinear and the sentience > perceptual-cognitive difference is lost in the
#   same four countries as in Check 2. The sentience results (H1, H2a) are robust to
#   any single entity; the dimension-specific results are not.
#   3d: refitting pooled dims without Siri with bobyqa gave the same estimates as
#   the flagged fit (sentience 0.292; perceptual-cognitive 0.121, p = 1.7e-5;
#   sociomoral 0.026, p = .202), so the warning is harmless.

# ==============================================================================
# OVERALL SUMMARY ACROSS THE THREE CHECKS (our interpretation)
# ==============================================================================
#   Robust:      H1 (overall mind), H2a (sentience) in every sample; H3b and H3c
#                conclusions under Check 1 and 2; no single entity changes them.
#   Not robust:  the pooled sociomoral association (H2c; Check 2 and Check 3);
#                H3a (sentience > perceptual-cognitive) in India, Italy, Nigeria and
#                the Philippines (Check 2 and Check 3, driven by Siri).
#   Common thread: the evidence for sentience is strong and consistent; the evidence
#   that sentience beats the agency dimensions (and that sociomoral agency matters)
#   rests on very few entities and depends on treating ratings as independent
#   evidence about entity-level effects.

cat("\n\nAll requested checks finished. Output in results/\n")
print(sessionInfo())

