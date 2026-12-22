# ============================================================
# Escapee Assessment Tool — Onset Deviation Score Calculator
# Calculates how many SDs an individual's age at symptom
# onset (AAO) deviates from a genetic reference group, with
# a 95% CI, and classifies whether the individual meets the
# escapee threshold.
# Version: 1.0
# Reference: see PAPER_REF
# Date last edited: 2026-12-21
# ============================================================

library(shiny)

APP_VERSION <- "1.0"
APP_DATE    <- "2026-12-21"

# Reference to the accompanying paper. Update upon acceptance
PAPER_REF   <- "Smulders et al. (submitted)"

# Maximum plausible age for the onset deviation score calculation.
# Based on the oldest verified human lifespan (122 years), rounded
# up to the nearest ten.
MAX_AGE <- 130

# Below this reference sample size, a note is shown that the CI
# is wide and reflects this uncertainty.
SMALL_N <- 11

# ------------------------------------------------------------
# VALIDATED COMPUTATIONAL CORE
# Crawford & Garthwaite (2002) single-case CI via inversion
# of the noncentral t distribution. For extreme values where
# pt() loses precision, the normal approximation pnorm(t0 - d)
# is used as fallback.
# ------------------------------------------------------------
ci_score <- function(aao_ind, mean_ref, sd_ref, n, conf = 0.95) {
  z  <- (aao_ind - mean_ref) / sd_ref
  t0 <- sqrt(n) * z; df <- n - 1; a <- (1 - conf) / 2
  
  find_d <- function(target) {
    q  <- qnorm(target)                       # analytic approximation of root
    f  <- function(d) {
      p <- pt(t0, df, ncp = d)
      if (is.na(p)) p <- pnorm(t0 - d)        # fallback for extreme values
      p - target
    }
    # f is strictly decreasing in d. Bisection on a wide interval
    # around the approximation; cannot fail on bracket signs.
    lo <- t0 - q - 100; hi <- t0 - q + 100
    for (i in seq_len(100)) {
      mid <- (lo + hi) / 2
      if (f(mid) > 0) lo <- mid else hi <- mid
    }
    (lo + hi) / 2
  }
  
  lo <- find_d(1 - a)
  hi <- find_d(a)
  c(score = z, lower = lo / sqrt(n), upper = hi / sqrt(n))
}

ref_stats <- function(ages) c(mean = mean(ages), sd = sd(ages), n = length(ages))

# ------------------------------------------------------------
# Helpers
# ------------------------------------------------------------

# Parse a single number, accepting both "." and "," as decimal separator.
# Returns NA for empty input, NULL if not filled in yet.
parse_num <- function(x) {
  if (is.null(x)) return(NULL)
  x <- trimws(x)
  if (!nzchar(x)) return(NULL)          # field not filled in yet: stay silent
  suppressWarnings(as.numeric(gsub(",", ".", x)))
}

# Number of decimals used in the input string (for display purposes)
n_decimals <- function(x) {
  if (is.null(x)) return(2)
  x <- trimws(gsub(",", ".", x))
  if (!grepl("\\.", x)) return(0)
  nchar(sub(".*\\.", "", x))
}

# Parse a list of values, separated by comma, semicolon or whitespace.
parse_values <- function(x) {
  if (is.null(x) || !nzchar(trimws(x))) return(NULL)
  parts <- strsplit(gsub(";", ",", gsub("\\s", "", x)), ",")[[1]]
  suppressWarnings(as.numeric(parts))
}

# Reality check: warn about implausibly extreme scores (in either
# direction). 
extreme_score_warning <- function(score) {
  if (is.na(score)) return(NULL)
  if (abs(score) > 6) {
    direction <- if (score > 0) "high" else "low"
    sprintf("this score is extremely %s. Please verify the reference mean, SD
            and the individual's value.", direction)
  } else {
    NULL
  }
}

# Value at which the entire CI lies above the threshold.
# Approach: the lower CI bound equals the threshold when
#   pt(t0, df, ncp = threshold * sqrt(n)) = 1 - alpha,
# which is solved for t0 (pt is monotone and numerically stable
# in t0). The corresponding value is then mean + sd * t0 / sqrt(n).
value_ci_above <- function(mean_ref, sd_ref, n, threshold = 2, conf = 0.95) {
  mean_ref <- unname(mean_ref); sd_ref <- unname(sd_ref); n <- unname(n)
  if (is.na(mean_ref) || is.na(sd_ref) || is.na(n) || sd_ref <= 0 || n < 3) {
    return(NA_real_)
  }
  df <- n - 1
  a  <- (1 - conf) / 2
  ncp <- threshold * sqrt(n)
  f <- function(t0) pt(t0, df, ncp = ncp) - (1 - a)
  # pt is strictly increasing in t0, so a unique root always exists
  t0_star <- tryCatch(
    suppressWarnings(uniroot(f, c(-500, 500), tol = 1e-8)$root),
    error = function(e) NA_real_
  )
  if (is.na(t0_star)) return(NA_real_)
  mean_ref + sd_ref * t0_star / sqrt(n)
}

# Probability that the true onset deviation score exceeds the
# threshold, given the observed data (one-sided). This equals the
# CDF of the noncentral t distribution under H0: true score =
# threshold, evaluated at the observed t0. Computed as 1 minus the
# upper tail (lower.tail = FALSE) for numerical accuracy at
# extreme values. Consistency check: the entire CI lies above the
# threshold (YES) exactly when this probability is >= 97.5%.
prob_above_threshold <- function(aao_ind, mean_ref, sd_ref, n, threshold = 2) {
  z  <- (aao_ind - mean_ref) / sd_ref
  t0 <- sqrt(n) * z; df <- n - 1
  p_upper <- suppressWarnings(
    pt(t0, df, ncp = threshold * sqrt(n), lower.tail = FALSE)
  )
  if (is.na(p_upper)) p_upper <- pnorm(z - threshold, lower.tail = FALSE)
  1 - p_upper
}

# ------------------------------------------------------------
# UI
# ------------------------------------------------------------
ui <- fluidPage(
  titlePanel("Escapee Assessment Tool — Onset Deviation Score Calculator"),
  p(sprintf("This calculator, developed by %s, quantifies how much later an
    individual's age at symptom onset (AAO) is compared to a reference group of
    individuals with the same genetic variant. It computes the onset deviation
    score (the deviation in SDs), its 95%% confidence interval, and classifies
    whether the individual is an 'escapee': someone whose onset is at least the
    threshold number of SDs later than the reference mean, with the entire
    confidence interval above that threshold.", PAPER_REF)),
  tags$div(
    style = paste("margin-top: 15px; padding: 10px 15px;",
                  "border-left: 5px solid #546e7a;",
                  "background: #eceff1; color: #37474f;",
                  "font-size: 0.9em; line-height: 1.6;"),
    tags$b("Assumptions and recommendations"),
    htmlOutput("assumptions")
  ),
  hr(),
  sidebarLayout(
    sidebarPanel(
      h4("Reference sample"),
      helpText("Note: the individual being assessed should not be part of the
                reference sample."),
      radioButtons("ref_mode", "Input mode",
                   choices = c("Summary statistics (mean / SD / n)" = "summary",
                               "Raw values" = "raw"),
                   selected = "summary"),
      conditionalPanel(
        condition = "input.ref_mode == 'summary'",
        helpText("Enter the mean, SD and sample size of the reference group,
                  e.g. as reported in a publication on this variant."),
        tags$label("Reference mean AAO"),
        textInput("ref_mean", NULL, placeholder = "e.g. 50"),
        textInput("ref_sd",   "Reference SD", placeholder = "e.g. 1"),
        textInput("ref_n",    "Reference n", placeholder = "e.g. 50")
      ),
      conditionalPanel(
        condition = "input.ref_mode == 'raw'",
        helpText("Enter the individual values of the reference group (e.g. the
                  ages at symptom onset of all known carriers of the variant).
                  The mean, SD and n are computed automatically."),
        textAreaInput("ref_ages", "Reference values (comma-separated)",
                      placeholder = "e.g. 50, 51, 49, 52, 48, 50, 53, 47",
                      rows = 4)
      ),
      hr(),
      h4("Individual"),
      checkboxInput("censored", "Individual is asymptomatic"),
      conditionalPanel(
        condition = "input.censored == true",
        helpText("The score is a lower bound and increases by 1/SD per additional
                 symptom-free year.")
      ),
      # Label switches depending on the checkbox above
      uiOutput("aao_label"),
      textInput("aao", NULL, placeholder = "e.g. 50"),
      helpText("The individual's AAO should be compared to a reference mean
                based on a similar definition of onset (e.g., first symptoms
                or formal clinical diagnosis)."),
      hr(),
      numericInput("threshold", "Escapee threshold (SD)", value = 2, step = 0.1),
      helpText("We recommend a threshold of 2 SD. A higher threshold gives a more
                conservative escapee definition; a lower threshold is more
                sensitive but less specific.")
    ),
    mainPanel(
      h4("Results"),
      htmlOutput("result"),
      uiOutput("extremeWarning"),
      uiOutput("smallNWarning"),
      uiOutput("censoredNote"),
      plotOutput("distPlot", height = "350px"),
      htmlOutput("ageRanges"),
      hr(),
      h4("Conclusion"),
      htmlOutput("verdict")
    )
  ),
  hr(),
  em(paste0("For research use only. Classification depends on reference quality and onset definition. ",
            "Version ", APP_VERSION, " (last edited ", APP_DATE, "). ",
            "Accompanying paper: ", PAPER_REF, "."))
)

# ------------------------------------------------------------
# Server
# ------------------------------------------------------------
server <- function(input, output, session) {
  
  # Dynamic label for the age input field
  output$aao_label <- renderUI({
    if (isTRUE(input$censored)) {
      tags$label("Current age / age at last assessment (used as lower bound)")
    } else {
      tags$label("Age at symptom onset (AAO)")
    }
  })
  
  # stats() returns:
  #   NULL       - fields not filled in yet (stay silent)
  #   character  - validation error message(s)
  #   numeric    - valid c(mean, sd, n)
  stats <- reactive({
    if (input$ref_mode == "summary") {
      mean_ref <- parse_num(input$ref_mean)
      sd_ref   <- parse_num(input$ref_sd)
      n_ref    <- parse_num(input$ref_n)
      if (is.null(mean_ref) || is.null(sd_ref) || is.null(n_ref)) return(NULL)
      # Collect all validation errors at once
      errors <- character(0)
      if (is.na(mean_ref)) errors <- c(errors, "Reference mean: please enter a valid number.")
      if (is.na(sd_ref))   errors <- c(errors, "Reference SD: please enter a valid number.")
      if (is.na(n_ref))    errors <- c(errors, "Reference n: please enter a valid number.")
      if (!is.na(n_ref) && n_ref != round(n_ref)) {
        errors <- c(errors, "Reference n must be a whole number.")
      }
      if (!is.na(sd_ref) && sd_ref <= 0) {
        errors <- c(errors, "SD must be positive.")
      }
      if (!is.na(n_ref) && n_ref < 3) {
        errors <- c(errors, "n must be at least 3.")
      }
      if (length(errors) > 0) return(paste(errors, collapse = "\n"))
      c(mean = mean_ref, sd = sd_ref, n = n_ref)
    } else {
      vals <- parse_values(input$ref_ages)
      if (is.null(vals)) return(NULL)
      vals <- vals[!is.na(vals)]
      if (length(vals) < 3) return("Enter at least 3 valid reference values.")
      ref_stats(vals)
    }
  })
  
  # ci() returns NULL (silent), character (error message) or the
  # result of the validated core. unname() is essential: stats()
  # returns a named vector, and names would propagate into
  # the result of ci_score, breaking downstream access by name.
  ci <- reactive({
    s <- stats()
    if (is.null(s) || is.character(s)) return(s)
    aao <- parse_num(input$aao)
    if (is.null(aao)) return(NULL)
    if (is.na(aao)) return("Individual value: please enter a valid number.")
    err_msg <- NULL
    r <- tryCatch(
      suppressWarnings(ci_score(aao, unname(s["mean"]), unname(s["sd"]), unname(s["n"]))),
      error = function(e) { err_msg <<- conditionMessage(e); NULL }
    )
    if (!is.null(err_msg)) {
      return(paste("Calculation error:", err_msg))
    }
    if (is.null(r) || is.na(r["score"])) {
      return(sprintf(paste("The calculation returned no valid score.",
                           "Inputs used: value = %s, mean = %s, SD = %s, n = %s.",
                           "Please check these values."),
                     input$aao, input$ref_mean, input$ref_sd, input$ref_n))
    }
    r
  })
  
  # Placeholder message when fields are empty
  placeholder_msg <- tags$p(
    style = "color: #777;",
    "Please fill in all fields to see results."
  )
  
  # Results: the only output that shows validation messages
  output$result <- renderUI({
    s <- stats()
    if (is.null(s)) return(placeholder_msg)
    if (is.character(s)) {
      return(tags$div(style = "color: #b71c1c; white-space: pre-line;", s))
    }
    r <- ci()
    if (is.null(r)) return(placeholder_msg)
    if (is.character(r)) {
      return(tags$div(style = "color: #b71c1c; white-space: pre-line;", r))
    }
    
    d_mean <- n_decimals(input$ref_mean)
    d_sd   <- n_decimals(input$ref_sd)
    aao <- parse_num(input$aao)
    # Probability that the true score exceeds the threshold
    p_above <- prob_above_threshold(aao,
                                    unname(s["mean"]), unname(s["sd"]),
                                    unname(s["n"]), input$threshold)
    # Score line mentions the individual's entered value; phrasing
    # depends on whether the individual is asymptomatic (censored)
    if (input$censored) {
      score_line <- sprintf(
        "Onset deviation score for an asymptomatic individual with current
         age/age at last assessment %s: ",
        formatC(aao, format = "f", digits = n_decimals(input$aao)))
    } else {
      score_line <- sprintf(
        "Onset deviation score for an individual with AAO %s: ",
        formatC(aao, format = "f", digits = n_decimals(input$aao)))
    }
    tags$div(
      style = "font-size: 1.05em; line-height: 1.7;",
      tags$p(
        sprintf("Reference sample: n = %d, mean AAO = %s, SD = %s",
                s["n"],
                formatC(s["mean"], format = "f", digits = d_mean),
                formatC(s["sd"],   format = "f", digits = d_sd))
      ),
      tags$p(
        score_line,
        tags$b(sprintf("%+.2f", r["score"])),
        sprintf(" (95%% CI %.2f \u2013 %.2f)", r["lower"], r["upper"])
      ),
      tags$p(
        sprintf("Probability that the true onset deviation score exceeds the
                 threshold of %.1f SD: %.1f%%",
                input$threshold, 100 * p_above)
      )
    )
  })
  
  # Note for asymptomatic individuals: score is a lower bound.
  # Same styling as the small reference sample note.
  output$censoredNote <- renderUI({
    s <- stats(); r <- ci()
    req(!is.null(s), !is.character(s), !is.null(r), !is.character(r))
    req(isTRUE(input$censored))
    tags$div(
      style = paste("padding: 8px; margin-bottom: 10px;",
                    "border-left: 5px solid #ef6c00; background: #fff3e0;",
                    "color: #e65100;"),
      sprintf("Note: the individual is asymptomatic, so this score is a lower
               bound; it increases by %.2f per additional symptom-free year.",
              1 / s["sd"])
    )
  })
  
  # Reality check: shown below the results when the score is implausibly
  # extreme (in either direction)
  output$extremeWarning <- renderUI({
    r <- ci()
    req(!is.null(r), !is.character(r))
    warn <- extreme_score_warning(r["score"])
    if (is.null(warn)) return(NULL)
    tags$div(
      style = paste("padding: 8px; margin-bottom: 10px;",
                    "border-left: 5px solid #d84315; background: #fbe9e7;",
                    "color: #bf360c;"),
      tags$b("Warning: "), warn
    )
  })
  
  # Small reference sample warning (n < 11). Only shown once a valid
  # result exists (i.e. all fields are filled in correctly).
  output$smallNWarning <- renderUI({
    s <- stats(); r <- ci()
    req(!is.null(s), !is.character(s), !is.null(r), !is.character(r))
    if (s["n"] >= SMALL_N) return(NULL)
    tags$div(
      style = paste("padding: 8px; margin-bottom: 10px;",
                    "border-left: 5px solid #ef6c00; background: #fff3e0;",
                    "color: #e65100;"),
      sprintf("Note: small reference sample (n = %d); the confidence interval is
               wide and reflects this uncertainty.", s["n"])
    )
  })
  
  # Age ranges for the classification zones, shown below the plot
  output$ageRanges <- renderUI({
    s <- stats(); r <- ci()
    req(!is.null(s), !is.character(s), !is.null(r), !is.character(r))
    thr <- as.numeric(input$threshold)
    req(!is.na(thr))
    # Age at which the score meets the threshold (start of inconclusive zone)
    age_score_meets <- unname(s["mean"]) + thr * unname(s["sd"])
    # Age at which the entire CI lies above the threshold (start of escapee zone)
    age_ci_above <- value_ci_above(s["mean"], s["sd"], s["n"], thr)
    if (is.na(age_ci_above)) {
      txt <- sprintf(paste("For this reference distribution: the onset deviation
                           score meets the threshold of %.1f SD from age %.1f
                           onwards. The age from which the entire CI lies above
                           the threshold could not be computed."),
                     thr, age_score_meets)
    } else if (age_ci_above > MAX_AGE) {
      txt <- sprintf(paste("For this reference distribution: the onset deviation
                           score meets the threshold of %.1f SD from age %.1f
                           onwards; the entire CI lies above the threshold only
                           from age %.0f onwards, which exceeds a realistic
                           lifespan."),
                     thr, age_score_meets, age_ci_above)
    } else {
      txt <- sprintf(paste("For this reference distribution: the onset deviation
                           score meets the threshold of %.1f SD from age %.1f
                           onwards (inconclusive zone), and the entire CI lies
                           above the threshold from age %.1f onwards (escapee
                           zone)."),
                     thr, age_score_meets, age_ci_above)
    }
    tags$p(style = "color: #444; font-size: 0.95em;", txt)
  })
  
  # Final verdict: yes/no escapee, with certainty, and if applicable
  # the age at which the individual would become an escapee.
  # Note: for asymptomatic (censored) individuals the score is a lower
  # bound and can only increase, so a score below the threshold can
  # never be a definitive "NO" — it is inconclusive ("not yet").
  output$verdict <- renderUI({
    s <- stats(); r <- ci()
    req(!is.null(s), !is.character(s), !is.null(r), !is.character(r))
    thr <- as.numeric(input$threshold)
    req(!is.na(thr), !is.na(r["score"]), !is.na(r["lower"]))
    aao <- parse_num(input$aao)
    
    # Methods sentence summarizing the basis of the classification,
    # including the individual and their entered value
    if (input$censored) {
      ind_phrase <- sprintf(
        "for an asymptomatic individual with current age/age at last
         assessment %s, ",
        formatC(aao, format = "f", digits = n_decimals(input$aao)))
    } else {
      ind_phrase <- sprintf(
        "for an individual with AAO %s, ",
        formatC(aao, format = "f", digits = n_decimals(input$aao)))
    }
    methods_sentence <- sprintf(
      "Based on a reference sample of %d carriers with a mean AAO of %s and an
       SD of %s, %s",
      s["n"],
      formatC(s["mean"], format = "f", digits = n_decimals(input$ref_mean)),
      formatC(s["sd"],   format = "f", digits = n_decimals(input$ref_sd)),
      ind_phrase)
    
    # Phrasing for the z* sentence, with a plausibility check
    zstar_sentence <- function(a_star) {
      if (is.na(a_star)) {
        " However, the escapee age could not be computed for this reference
           sample."
      } else if (a_star > MAX_AGE) {
        sprintf(" However, the entire CI would only lie above the threshold
           from age %.0f onwards, which exceeds the maximum verified human
           lifespan. With this reference sample, the individual cannot
           realistically become an escapee.", a_star)
      } else {
        sprintf(" If symptoms have not developed by age %.1f, the entire CI
           would lie above the threshold and the individual would be
           classified as an escapee.", a_star)
      }
    }
    
    if (r["lower"] >= thr) {
      # Entire CI above threshold: escapee with at least 97.5% confidence
      tags$div(
        style = "font-size: 1.2em; padding: 10px; border-left: 5px solid #2e7d32; background: #e8f5e9;",
        tags$b("YES, this individual is an escapee."),
        tags$p(paste0(
          methods_sentence,
          sprintf("the entire 95%% CI (%.2f \u2013 %.2f) lies above the threshold
           of %.1f. This corresponds to at least 97.5%% confidence that the true
           onset deviation score exceeds the threshold.",
                  r["lower"], r["upper"], thr)))
      )
    } else if (r["score"] >= thr) {
      # Point estimate above threshold, but CI spans it
      a_star <- value_ci_above(s["mean"], s["sd"], s["n"], thr)
      msg <- paste0(
        methods_sentence,
        sprintf("the point estimate (%+.2f) meets the threshold of %.1f, but the
         95%% CI (%.2f \u2013 %.2f) spans it, so escapee status is not
         established.",
                r["score"], thr, r["lower"], r["upper"]))
      if (input$censored) {
        msg <- paste0(msg, " Since the individual is asymptomatic, the score is
           a lower bound.", zstar_sentence(a_star))
      }
      tags$div(
        style = "font-size: 1.2em; padding: 10px; border-left: 5px solid #f9a825; background: #fffde7;",
        tags$b("INCONCLUSIVE, meets threshold but CI spans it."),
        tags$p(msg)
      )
    } else if (input$censored) {
      # Score below threshold, but individual is asymptomatic:
      # the score is a lower bound and can only increase, so a
      # definitive "NO" is not possible.
      a_star <- value_ci_above(s["mean"], s["sd"], s["n"], thr)
      msg <- paste0(
        methods_sentence,
        sprintf("the onset deviation score (%+.2f) is currently below the
         threshold of %.1f, but the individual is asymptomatic, so this score
         is a lower bound that increases by %.2f per additional
         symptom-free year.",
                r["score"], thr, 1 / s["sd"]))
      msg <- paste0(msg, zstar_sentence(a_star))
      tags$div(
        style = "font-size: 1.2em; padding: 10px; border-left: 5px solid #f9a825; background: #fffde7;",
        tags$b("INCONCLUSIVE, not yet an escapee."),
        tags$p(msg)
      )
    } else {
      # Score below threshold and onset is known: definitive NO
      tags$div(
        style = "font-size: 1.2em; padding: 10px; border-left: 5px solid #c62828; background: #ffebee;",
        tags$b("NO, this individual is not an escapee."),
        tags$p(paste0(
          methods_sentence,
          sprintf("the onset deviation score (%+.2f) is below the threshold of
           %.1f.",
                  r["score"], thr)))
      )
    }
  })
  
  # Assumptions and recommendations section (static text, top of page)
  output$assumptions <- renderUI({
    tags$div(
      tags$p(
        "We recommend that the onset deviation score is always reported with its
         confidence interval rather than as a binary classification. The
         interval accounts for sampling uncertainty in the reference mean and
         SD (Crawford & Garthwaite, 2002), treating the individual's observed
         value as fixed: with small references it will be wide and may span the
         escapee threshold, whereas with large references it narrows and the
         classification becomes established. Larger reference samples are
         therefore preferable, and can be assembled by pooling kindreds
         carrying the same mutation across cohorts, or by grouping mutations
         with comparable biological effect or severity."
      ),
      tags$p(
        "The reference distribution is assumed to be approximately normal, as
         visualized in the plot. The onset deviation score itself is
         distribution-free, quantifying how far an individual's onset lies from
         the reference mean in units of the reference SD; normality is required
         only for interpreting mean + 2 SD as the 97.7th percentile and for the
         confidence interval, which assumes a normal reference distribution."
      ),
      tags$p(
        sprintf("The framework can also be applied with an individual-level
         reference point instead of a population-based reference mean, for
         example comparing co-twins in monozygotic twin pairs discordant for
         age at symptom onset.")
      )
    )
  })
  
  output$distPlot <- renderPlot({
    s <- stats(); r <- ci()
    req(!is.null(s), !is.character(s), !is.null(r), !is.character(r))
    aao <- parse_num(input$aao)
    x_lab <- "Age at symptom onset (AAO)"
    m_lab <- "Reference mean AAO"
    t_lab <- "Reference distribution of age at symptom onset"
    xmin <- s["mean"] - 4 * s["sd"]; xmax <- s["mean"] + 4 * s["sd"]
    if (aao > xmax) xmax <- aao + s["sd"]
    x_vals <- seq(xmin, xmax, length.out = 500)
    y_vals <- dnorm(x_vals, s["mean"], s["sd"])
    
    # Filled reference distribution
    plot(x_vals, y_vals, type = "n",
         xlab = x_lab, ylab = "", yaxt = "n", bty = "l",
         main = t_lab,
         xlim = c(xmin, xmax))
    polygon(c(x_vals, rev(x_vals)), c(y_vals, rep(0, length(y_vals))),
            col = adjustcolor("#4472c4", alpha.f = 0.25), border = NA)
    lines(x_vals, y_vals, col = "#4472c4", lwd = 2)
    
    # Mean of the reference sample
    abline(v = s["mean"], col = "grey40", lwd = 1)
    # Escapee threshold
    abline(v = s["mean"] + input$threshold * s["sd"], lty = 2, lwd = 2, col = "#333333")
    
    # Individual
    y_ind <- dnorm(aao, s["mean"], s["sd"])
    if (input$censored) {
      arrows(aao, y_ind, aao + s["sd"], y_ind,
             length = 0.12, col = "#c0392b", lwd = 2.5)
      points(aao, y_ind, col = "#c0392b", pch = 19, cex = 1.4)
    } else {
      abline(v = aao, col = "#c0392b", lwd = 2.5)
      points(aao, y_ind, col = "#c0392b", pch = 19, cex = 1.4)
    }
    
    # Legend text depends on censoring status; threshold shows the set value
    ind_label <- if (input$censored) "Individual (lower bound)" else "Individual"
    thr_label <- sprintf("Escapee threshold (\u2265 %.1f SD)", input$threshold)
    legend("topleft", inset = 0.02,
           c(ind_label, m_lab, thr_label),
           col = c("#c0392b", "grey40", "#333333"), lty = c(1, 1, 2),
           lwd = c(2.5, 1, 2), pch = c(19, NA, NA),
           bg = "white", box.col = "grey80", cex = 0.9)
  })
}

shinyApp(ui, server)