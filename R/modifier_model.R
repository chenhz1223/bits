# The second model: a linear mixed model in which the treatment effect follows a smooth curve of one modifier. It is
# used by refit_modifier() and discover_modifier(). The parts of the package that score interactions do not use it

# What a formula says about the study, or an error if the second model does not fit to it. `data` is needed for a `.`.
# Gives the names of the outcome and the predictors in the trees, the terms outside bart() as text, whether the formula
# has a term for patients with several visits, and whether the outcome is yes/no
study_design <- function(formula, data, treatment, group, patient = NULL) {
  if (!inherits(formula, "formula") || length(formula) != 3) {
    stop("`formula` must be a formula with an outcome, such as y ~ bart(treatment + age) + (1 + treatment | clinic).",
         call. = FALSE)
  }
  all_terms <- terms(formula, data = data)
  if (length(attr(all_terms, "offset")) > 0) stop("The formula cannot have an offset().", call. = FALSE)
  in_bart <- find_bart(formula[[3]])
  if (length(in_bart) != 1) stop("The formula needs one bart() term with the predictors.", call. = FALSE)

  labels <- attr(all_terms, "term.labels")
  parts <- lapply(labels, str2lang)
  is_group <- vapply(parts, function(part) is.call(part) && as.character(part[[1]])[1] %in% c("|", "||"), NA)
  is_bart <- vapply(parts, function(part) length(find_bart(part)) > 0, NA)
  wanted <- paste0("(1 + ", as_term(treatment), " | ", as_term(group), ")")
  bars <- parts[is_group]
  is_patient <- vapply(bars, function(bar) !is.null(patient) && identical(bar, call("|", 1, as.name(patient))), NA)
  visits <- any(is_patient)
  bars <- bars[!is_patient]
  fits <- length(bars) == 1 && identical(bars[[1]][[1]], as.name("|")) && identical(bars[[1]][[3]], as.name(group))
  if (fits) {
    slopes <- terms(as.formula(call("~", bars[[1]][[2]])))
    fits <- attr(slopes, "intercept") == 1 && identical(column_names(attr(slopes, "term.labels")), treatment)
  }
  if (!fits) {
    stop("The group term of the formula must be ", wanted, ", and the only one apart from (1 | patient) for several ",
         "visits, where `patient` names the column of the patients. Other study designs are not tested.", call. = FALSE)
  }

  inside <- formula
  inside[[3]] <- in_bart[[1]][[2]]
  predictors <- column_names(attr(terms(inside, data = data), "term.labels"))
  if (!is.null(patient) && patient %in% predictors) {
    stop("`", patient, "` identifies the patients, so it cannot be a predictor. Remove it from bart().", call. = FALSE)
  }
  outcome <- column_names(paste(deparse(formula[[2]], backtick = TRUE), collapse = " "))
  y <- data[[outcome]]
  list(outcome = outcome,
       predictors = predictors,
       outside = labels[!is_group & !is_bart], visits = visits,
       yes_no = (is.numeric(y) || is.logical(y)) && all(y %in% c(0, 1, NA)))
}

# a column name as it is written in a formula
as_term <- function(names) vapply(names, function(name) deparse(as.name(name), backtick = TRUE), "", USE.NAMES = FALSE)

# The predictors that are held constant, as a one-sided formula without the modifier. By default, these are all other
# predictors of the first model, each as a straight line or as categories
adjust_terms <- function(adjust, design, treatment, modifier, group) {
  if (is.null(adjust)) {
    labels <- unique(c(as_term(design$predictors), design$outside))
  } else {
    if (!inherits(adjust, "formula") || length(adjust) != 2) {
      stop("`adjust` must be a formula without an outcome, such as ~ age + sex.", call. = FALSE)
    }
    if ("." %in% all.vars(adjust)) stop("Name each predictor in `adjust` instead of using a dot.", call. = FALSE)
    adjust_all <- terms(adjust)
    if (attr(adjust_all, "intercept") == 0 || length(attr(adjust_all, "offset")) > 0) {
      stop("`adjust` cannot leave out the intercept or have an offset().", call. = FALSE)
    }
    labels <- attr(adjust_all, "term.labels")
  }
  labels <- setdiff(labels, c(as_term(modifier), if (is.null(adjust)) as_term(treatment)))
  uses <- function(name) labels[vapply(labels, function(label) name %in% all.vars(str2lang(label)), NA)]
  for (name in c(treatment, design$outcome, group)) {
    if (length(uses(name)) > 0) {
      stop("`adjust` cannot use `", name, "`: ", paste(uses(name), collapse = ", "), ".", call. = FALSE)
    }
  }
  if (length(uses(modifier)) > 0) {
    stop("The curve already describes the main effect of `", modifier, "`. Remove these terms from `adjust`: ",
         paste(uses(modifier), collapse = ", "), ".", call. = FALSE)
  }
  as.formula(paste("~", paste(c("1", labels), collapse = " + ")), env = baseenv())
}

# stop on data that the second model is not made for. `rows` says which rows, for the error messages
check_study <- function(data, design, treatment, modifiers, group, patient, rows = "the rows used") {
  outcome <- design$outcome
  arm <- data[[treatment]]
  if (!(is.numeric(arm) || is.logical(arm)) || !setequal(arm, c(0, 1))) {
    stop("`treatment` must be a 0/1 column with both arms in ", rows, ".", call. = FALSE)
  }
  if (!is.numeric(data[[outcome]]) && !design$yes_no) {
    stop("The second model needs a numeric outcome, or a yes/no outcome with the values 0 and 1.", call. = FALSE)
  }
  several <- !is.null(patient) && anyDuplicated(data[[patient]]) > 0
  if (design$yes_no && (design$visits || several)) {
    stop("Yes/no outcomes with several visits per patient are not tested.", call. = FALSE)
  }
  if (length(unique(data[[outcome]])) == 1) {
    stop("`", outcome, "` has only one value in ", rows, ".", call. = FALSE)
  }
  if (!design$yes_no && length(unique(data[[outcome]])) == 2) {
    stop("`", outcome, "` has only two values in ", rows, ". Code a yes/no outcome as 0 and 1.", call. = FALSE)
  }
  groups <- as.character(data[[group]])
  if (!any(tapply(arm, groups, function(x) length(unique(x)) == 2))) {
    stop("The treatment must vary within groups. Here, each value of `", group, "` has only one arm.", call. = FALSE)
  }
  if (several && !design$visits) {
    stop("Some patients have several rows. If these are visits, add (1 | ", as_term(patient), ") to the formula of ",
         "the first model. Without it, each visit counts as a different patient.", call. = FALSE)
  }
  if (design$visits) {
    if (!several) {
      if (rows != "the rows used") stop("No patient has several rows in ", rows, ".", call. = FALSE)
      stop("Each patient has one row. Remove (1 | ", as_term(patient), ") from the formula.", call. = FALSE)
    }
    for (name in c(group, treatment, modifiers)) {
      if (nrow(unique(data.frame(as.character(data[[patient]]), data[[name]]))) > length(unique(data[[patient]]))) {
        stop("`", name, "` changes between the rows of a patient. The group, the treatment and the modifier must stay ",
             "the same over all visits. If different patients share an identifier, give each their own.", call. = FALSE)
      }
    }
  }
  for (name in modifiers) {
    x <- data[[name]]
    if (!is.numeric(x) || inherits(x, c("Date", "POSIXt", "difftime"))) {
      stop("`", name, "` must be a number to be a modifier.", call. = FALSE)
    }
    if (all(tapply(x, groups, function(x) length(unique(x))) == 1)) {
      stop("`", name, "` has the same value for all patients of a group. The second model needs a characteristic of ",
           "the patients.", call. = FALSE)
    }
  }
}

check_infinite <- function(data) {
  infinite <- names(data)[vapply(data, function(x) is.numeric(x) && any(is.infinite(x)), NA)]
  if (length(infinite) > 0) stop("Infinite values in: ", paste(infinite, collapse = ", "), ".", call. = FALSE)
}

# Fits the second model to all rows of `data` and gives the parts of a `bits_modifier` that come from it.
# The effect of the treatment at the modifier z is b0 + B(z) g, with a natural spline B. The curve is this effect
# minus its average over the rows. So b0 cancels, and only the coefficients g of the products of treatment and spline
# are needed. With `intervals`, the regions get 95% intervals. Only discover_modifier() asks for them, after a split
# by group. For a yes/no outcome, the same model for 0 and 1 gives risk differences. A patient with several visits
# counts once in all averages and in the regions, but each visit is a row of the model
modifier_model <- function(data, design, treatment, modifier, group, patient, adjust, df, breaks, intervals = FALSE) {
  z <- as.numeric(data[[modifier]])
  arm <- as.numeric(data[[treatment]])
  basis <- modifier_basis(data, modifier, df)
  covariates <- adjust_matrix(data, adjust)
  constant <- attr(covariates, "constant")
  copies <- apply(covariates, 2, matches_outcome, y = data[[design$outcome]]) == "copy"
  if (any(copies)) {
    stop("`adjust` contains a copy of the outcome: ", paste(colnames(covariates)[copies], collapse = ", "), ".",
         call. = FALSE)
  }
  # simple names, whatever the columns of `data` are called
  columns <- function(x, start) {
    colnames(x) <- if (ncol(x) > 0) paste0(start, seq_len(ncol(x)))
    x
  }
  fixed <- cbind(arm = arm, columns(covariates, "a"), columns(unclass(basis)[, , drop = FALSE], "m"),
                 columns(unclass(basis)[, , drop = FALSE] * arm, "t"))
  in_curve <- grepl("^t", colnames(fixed))
  table <- data.frame(y = as.numeric(data[[design$outcome]]), fixed, group = as.factor(as.character(data[[group]])))
  formula <- paste("y ~", paste(colnames(fixed), collapse = " + "), "+ (1 + arm | group)")
  one_row <- rep(TRUE, nrow(data))
  weight <- rep(1, nrow(data))
  if (design$visits) {
    id <- as.character(data[[patient]])
    table$patient <- as.factor(id)
    formula <- paste(formula, "+ (1 | patient)")
    one_row <- !duplicated(id)
    weight <- 1 / stats::ave(rep(1, length(id)), id, FUN = sum)
  }
  formula <- as.formula(formula)
  average <- function(x, i) colSums(x[i, , drop = FALSE] * weight[i]) / sum(weight[i])

  notes <- if (length(constant) > 0) {
    paste0("not in the second model, because they have only one value in these rows: ",
           paste(constant, collapse = ", "))
  }
  keep <- function(w, restart) {
    notes <<- c(notes, trimws(conditionMessage(w)))
    invokeRestart(restart)
  }
  model <- withCallingHandlers(lme4::lmer(formula, table, REML = TRUE),
                               warning = function(w) keep(w, "muffleWarning"),
                               message = function(m) keep(m, "muffleMessage"))
  dropped <- names(attr(lme4::getME(model, "X"), "col.dropped"))
  convergence <- unlist(model@optinfo$conv$lme4$messages)
  converged <- model@optinfo$conv$opt == 0 &&
    !any(grepl("failed to converge|unable to evaluate|nearly unidentifiable", convergence))

  cuts <- if (is.null(breaks)) default_breaks(z[one_row]) else breaks
  support <- count_support(data, treatment, modifier, cuts, patient, group)
  region <- modifier_regions(data[[modifier]], cuts)
  center <- average(basis, seq_along(z))
  both <- c(max(min(z[arm == 0]), min(z[arm == 1])), min(max(z[arm == 0]), max(z[arm == 1])))
  support <- cbind(support, count_overlap(z[one_row], arm[one_row], region[one_row], both))
  grid <- seq(min(z), max(z), length.out = 101)
  result <- list(status = "ok", curve = NULL, regions = support, average_effect = NA_real_,
                 fit = list(converged = converged, singular = lme4::isSingular(model), dropped = length(dropped),
                            messages = unique(notes)),
                 basis = list(df = df, knots = as.numeric(attr(basis, "knots")),
                              boundary = as.numeric(attr(basis, "Boundary.knots")), center = as.numeric(center)),
                 # for the plot: the number of patients per arm, without the values of single patients
                 histogram = count_histogram(z[one_row], arm[one_row], range(z)))
  if (length(dropped) > 0 || !converged) {
    result$status <- if (length(dropped) > 0) "no curve: the predictors of the second model determine each other"
                     else "no curve: the second model did not converge"
    return(result)
  }
  coefficients <- lme4::fixef(model)
  g <- coefficients[colnames(fixed)[in_curve]]
  V <- as.matrix(stats::vcov(model))[names(g), names(g)]
  result$curve <- data.frame(value = grid, change = curve_contrast(stats::predict(basis, grid), center, g, V)$estimate,
                             supported = grid >= both[1] & grid <= both[2])
  rows <- split(seq_along(z), region)
  means <- t(vapply(rows, function(i) if (length(i) > 0) average(basis, i) else rep(NA_real_, df), numeric(df)))
  result$regions$mean_value <- vapply(rows, function(i) if (length(i) > 0) average(cbind(z), i) else NA_real_, 0)
  change <- curve_contrast(means, center, g, V)
  result$regions$change <- change$estimate
  if (intervals) {
    # none where the arms share no range, because the estimate then rests on the shape of the curve alone
    se <- ifelse(support$support %in% c("full", "partial"), change$se, NA)
    result$regions$lower <- change$estimate - 1.96 * se
    result$regions$upper <- change$estimate + 1.96 * se
  }
  result$average_effect <- unname(coefficients["arm"] + sum(center * g))
  result$basis$coefficients <- unname(g)
  result
}

# Whether the two arms can be compared in each region. `overlap_0` and `overlap_1` count the patients of each arm in the
# range that both arms have within the region. `both` is the range that they share in all data. `support` is
# "no patients", "one arm", "none" if the arms do not overlap in the region, "partial" if some of its patients lie
# outside `both`, and otherwise "full". `z`, `arm` and `region` have one value per patient
count_overlap <- function(z, arm, region, both) {
  one <- function(rows) {
    x <- split(z[rows], factor(arm[rows], 0:1))
    if (all(lengths(x) == 0)) return(data.frame(overlap_0 = 0L, overlap_1 = 0L, support = "no patients"))
    if (any(lengths(x) == 0)) return(data.frame(overlap_0 = 0L, overlap_1 = 0L, support = "one arm"))
    low <- max(min(x[[1]]), min(x[[2]]))
    high <- min(max(x[[1]]), max(x[[2]]))
    # the same value in both arms is enough, because many patients can share one, such as a score
    if (low > high) return(data.frame(overlap_0 = 0L, overlap_1 = 0L, support = "none"))
    data.frame(overlap_0 = sum(x[[1]] >= low & x[[1]] <= high), overlap_1 = sum(x[[2]] >= low & x[[2]] <= high),
               support = if (all(z[rows] >= both[1] & z[rows] <= both[2])) "full" else "partial")
  }
  do.call(rbind, lapply(split(seq_along(z), region), one))
}

# Lines about regions in which the arms cannot be compared. Results of older versions only know empty arms
support_lines <- function(x) {
  regions <- as.data.frame(unclass(x$regions), stringsAsFactors = FALSE)
  support <- if (is.null(regions$support)) ifelse(regions$rows_0 == 0 | regions$rows_1 == 0, "one arm", "full")
             else ifelse(regions$support == "no patients", "one arm", regions$support)
  listed <- function(kind) paste(regions$region[support == kind], collapse = "; ")
  about <- x$provenance
  # older versions gave intervals without a shared range, but marked every point of the curve
  if (is.null(regions$support) && !any(x$curve$supported)) support[support == "full"] <- "unknown"
  c(if (!any(support %in% c("full", "partial"))) {
      paste0("WARNING: the two arms of `", about$treatment, "` do not overlap in `", x$modifier, "` in any region. ",
             "All estimates rest only on the shape of the curve.")
    },
    if (any(support == "one arm")) {
      paste0("No patients in at least one arm: ", listed("one arm"), ". There, the estimate rests on other regions.")
    },
    if (any(support == "none")) {
      paste0("The two arms do not overlap: ", listed("none"),
             ". There, the estimate rests on the shape of the curve, and no interval is given.")
    },
    if (any(support == "partial")) {
      paste0("Some patients lie outside the range that both arms share: ", listed("partial"), ".")
    })
}

# The spline of the modifier, or an error if its values are not enough for one
modifier_basis <- function(data, modifier, df) {
  z <- as.numeric(data[[modifier]])
  basis <- if (length(unique(z)) >= df + 2) {
    tryCatch(suppressWarnings(splines::ns(z, df = df)), error = function(e) NULL)
  }
  # with many equal values, some quantiles are the same number, and then so are the knots
  knots <- c(attr(basis, "Boundary.knots"), attr(basis, "knots"))
  if (is.null(basis) || anyDuplicated(as.numeric(knots)) || !all(is.finite(basis))) {
    stop("`", modifier, "` has too few different values for a curve with df = ", df, ": ", length(unique(z)),
         " in ", length(z), " rows, and the most common one is in ", max(table(z)), " rows.", call. = FALSE)
  }
  basis
}

# The predictors that are held constant, as columns of numbers. A column with only one value says nothing about these
# rows, so it is left out. The attribute `constant` names these
adjust_matrix <- function(data, adjust) {
  used <- all.vars(adjust)
  single <- used[vapply(data[used], function(x) !is.numeric(x) && length(unique(x)) == 1, NA)]
  data[single] <- 1  # R cannot make columns for a category with one value. With 1, a product keeps its other part
  columns <- tryCatch(suppressWarnings(stats::model.matrix(adjust, data)), error = function(e) conditionMessage(e))
  if (is.character(columns)) stop("The terms of `adjust` cannot be computed: ", columns, call. = FALSE)
  if (nrow(columns) != nrow(data) || !all(is.finite(columns))) {
    stop("Some terms of `adjust` have no value in some rows, such as the logarithm of a negative number.",
         call. = FALSE)
  }
  columns <- columns[, -1, drop = FALSE]
  constant <- vapply(seq_len(ncol(columns)), function(k) all(columns[, k] == columns[1, k]), NA)
  # with `site` always 1, site:bmi is the same column as bmi
  repeated <- if (length(single) > 0) duplicated(columns, MARGIN = 2) else FALSE
  structure(columns[, !constant & !repeated, drop = FALSE], constant = colnames(columns)[constant])
}

# Estimates and standard errors of the curve at rows of the spline basis, or at averages of such rows. `center` is the
# average of the basis over all rows of the data. The average is taken before the standard error, so that the
# covariances count
curve_contrast <- function(basis, center, g, V) {
  a <- sweep(matrix(basis, ncol = length(g)), 2, center)
  data.frame(estimate = drop(a %*% g), se = sqrt(pmax(rowSums((a %*% V) * a), 0)))
}

# How many patients of each arm have a modifier value in each of 20 bins of equal width. `z` has one value per patient
count_histogram <- function(z, arm, limits) {
  edges <- seq(limits[1], limits[2], length.out = 21)
  bin <- findInterval(z, edges, rightmost.closed = TRUE)
  count <- function(rows) tabulate(bin[rows], 20)
  data.frame(from = edges[-21], to = edges[-1], rows_0 = count(arm == 0), rows_1 = count(arm == 1))
}

# How the candidates rank by their interaction score with the treatment. Only these pairs count. In a draw in
# which several candidates tie, each of them counts as first. So the shares of first places can add up to more than 1.
# `sole` is the share of draws in which a candidate ranks first alone
rank_candidates <- function(fit, treatment, candidates) {
  names <- names(fit$info$variables)
  pairs <- fit$info$pairs
  other <- ifelse(names[pairs$first] == treatment, pairs$second,
                  ifelse(names[pairs$second] == treatment, pairs$first, NA))
  column <- match(match(candidates, names), other)
  scores <- fit$scores[column]
  means <- unname(mean_scores(scores))
  chains <- fit_info(fit)$chains
  places <- count_places(scores, chains, 3)
  numbers <- if (is.na(chains)) NULL else {
    do.call(rbind, lapply(scores, function(x) chain_numbers(matrix(x, ncol = chains))[c("rhat", "ess_bulk")]))
  }
  ranking <- data.frame(modifier = candidates, mean = means, first = places$first, top3 = places$in_top,
                        sole = places$sole)
  if (!is.null(numbers)) ranking <- cbind(ranking, numbers)
  highest <- leaders(means)
  ranking <- ranking[order(-ranking$mean), ]
  rownames(ranking) <- NULL
  by_chain <- places$first_by_chain
  if (!is.null(by_chain)) colnames(by_chain) <- candidates
  structure(ranking, by_chain = by_chain, nominee = if (length(highest) == 1) candidates[highest],
            tied = if (length(highest) > 1) candidates[highest])
}

# A choice is clear if the chosen candidate ranks first in more than this share of the draws. The simulation for version
# 0.9 found this limit and tested it on other datasets
clear_limit <- 0.8

# "clear" or "unclear", or NULL if nothing was chosen or there was only one candidate
judge_choice <- function(ranking, modifier) {
  if (is.null(modifier) || nrow(ranking) < 2) return(NULL)
  if (ranking$first[match(modifier, ranking$modifier)] > clear_limit) "clear" else "unclear"
}

# The choice of a result for print() and plot(), or NULL. Results of versions before 0.9 have no `choice`, so it is
# worked out from the ranking. In results of refit_modifier(), which have no `split`, the user chose
choice_of <- function(x) {
  if (!is.null(x$choice)) return(x$choice)
  if (is.null(x$ranking) || is.null(x$provenance$split)) return(NULL)
  judge_choice(x$ranking, x$modifier)
}

# What the choice rests on: the settings and the sampler of the first model. `by_chain` is the share of first places of
# the modifier in each chain
describe_first_model <- function(fit, ranking, modifier) {
  info <- fit_info(fit)
  by_chain <- attr(ranking, "by_chain")
  list(settings = fit$settings[c("power", "base", "n_trees", "chains", "warmup", "draws", "k", "adapt_delta")],
       chains = info$chains, draws = info$draws, divergent = info$divergent,
       by_chain = if (!is.null(modifier) && !is.null(by_chain)) by_chain[, modifier], versions = info$versions)
}

# The settings of the first model in the simulation that tested the limit of a clear choice. `k` and
# `adapt_delta` were NULL, which means these values (`k` only for a numeric outcome)
tested_settings <- list(power = 2, base = 0.95, n_trees = 50, chains = 4, warmup = 1000, draws = 1000, k = 2,
                        adapt_delta = 0.8)

# In what way the first model differs from those of this simulation. Empty if in none
untested <- function(x) {
  settings <- Filter(Negate(is.null), x$diagnostics$first_model$settings)
  same <- vapply(names(settings), function(name) isTRUE(all.equal(settings[[name]], tested_settings[[name]])), NA)
  yes_no <- isTRUE(x$provenance$yes_no)
  if (yes_no) same[names(settings) == "k"] <- FALSE
  changed <- names(settings)[!same]
  smallest <- if (yes_no) 500 else 200
  n <- x$provenance$discovery
  patients <- if ("patients" %in% names(n)) n[["patients"]] else n[["rows"]]
  c(if (length(changed) > 0) paste0("`", changed, " = ", vapply(settings[changed], format, ""), "`"),
    if (patients < smallest) paste("fewer than", smallest, "patients who choose"),
    if (n[["groups"]] < 10) "fewer than 10 groups that choose",
    if (nrow(x$ranking) > 20) "more than 20 candidates")
}

# The lines of print() about what the choice rests on
evidence_lines <- function(x) {
  first <- x$diagnostics$first_model
  if (is.null(first)) {
    return("This result is from an older version, which did not keep the settings of the first model.")
  }
  number <- function(n) format(n, big.mark = ",", scientific = FALSE)
  plural <- function(n, one) paste(number(n), if (n == 1) one else paste0(one, "s"))
  rhat <- x$ranking$rhat[match(x$modifier, x$ranking$modifier)]
  several <- length(first$by_chain) > 1
  by_chain <- if (several) first$by_chain else 0
  by_chain <- unique(range(floor(100 * by_chain + 1e-9)))
  new <- untested(x)
  c(if (is.na(first$chains)) "The chains of the first model are not known."
    else paste0("It rests on ", plural(first$chains, "chain"), " with ", plural(first$draws, "draw"), " each",
                if (several) paste0(". By chain, `", x$modifier, "` ranks first in ",
                                    paste0(by_chain, "%", collapse = " to ")),
                "."),
    if (!several) "With one chain, nothing shows if the choice is stable."
    else if (is.null(rhat)) "R-hat is not available, because the package `posterior` is not installed."
    else if (is.na(rhat)) "R-hat could not be computed."
    else paste0("R-hat of its score: ", format(round(rhat, 2), nsmall = 2), "."),
    if (isTRUE(first$divergent > 0)) {
      paste0("Divergent transitions: ", number(first$divergent), " of ", number(first$chains * first$draws),
             " draws. They concern the terms outside bart().")
    },
    if (length(new) > 0) {
      paste0("NOT TESTED: we did not test the limit of ", 100 * clear_limit, "% with ", paste(new, collapse = ", "),
             ".")
    })
}

# A share of the draws as a count and as an exact percentage, so that 3,201 of 4,000 is not shown as 80%. Results of
# older versions do not know the number of draws
exact_share <- function(share, x) {
  first <- x$diagnostics$first_model
  draws <- first$chains * first$draws
  percent <- paste0(format(round(100 * share, 3), digits = 6), "%")
  if (length(draws) != 1 || is.na(draws)) return(paste(percent, "of the draws"))
  number <- function(n) format(round(n), big.mark = ",", scientific = FALSE)
  paste0(number(share * draws), " of ", number(draws), " draws (", percent, ")")
}

# What print() says about the choice
choice_line <- function(x) {
  if (is.null(x$modifier)) return("Some candidate ranks first even if nothing changes the effect.")
  if (nrow(x$ranking) < 2) return("With one candidate, there was no choice.")
  choice <- choice_of(x)
  if (is.null(choice)) choice <- judge_choice(x$ranking, x$modifier)
  place <- match(x$modifier, x$ranking$modifier)
  share <- exact_share(x$ranking$first[place], x)
  sole <- x$ranking$sole[place]  # NULL in results of older versions
  ties <- if (!is.null(sole) && x$ranking$first[place] > sole) {
    paste0("\nOther candidates tie with it in some of them. It ranks first alone in ", exact_share(sole, x), ".")
  }
  limit <- paste0(100 * clear_limit, "%")
  if (choice == "clear") {
    return(paste0("The choice is clear: `", x$modifier, "` ranks first in ", share, ", more than ", limit, ".", ties,
                  "\nThis holds only among these candidates. See ?discover_modifier."))
  }
  paste0("The choice is UNCLEAR: `", x$modifier, "` ranks first in ", share, ", not more than ", limit, ".", ties,
         "\nAnother candidate may change the effect, or none. See ?discover_modifier.")
}

# How often, in percent, a new seed changed the label (clear or unclear) in the repeat-fit study: 1,641 simulated
# datasets with a real modifier among the candidates, each fitted again with 5 other seeds. By the share of first places
# in the first fit. Each class includes its upper end
label_changes <- data.frame(above = c(0.5, 0.7, 0.75, 0.78, 0.8, 0.82, 0.85, 0.9, 0.95),
                            numeric = c(6.4, 21.6, 31.6, 50.3, 40.9, 40.8, 15.2, 4.8, 0.2),
                            visits = c(14.8, 31.2, 46.4, 43.6, 42.3, 46.7, 47.4, 28.8, 12.5),
                            yes_no = c(4.8, 24.0, 48.4, 50.9, 46.8, 39.6, 13.2, 4.8, 0.2))

# The lines of print() about another seed. Up to 50%, the label was steady in the study, so there are none. The rates
# hold only for the tested settings
seed_line <- function(x) {
  if (is.null(choice_of(x))) return(NULL)
  share <- x$ranking$first[match(x$modifier, x$ranking$modifier)]
  row <- findInterval(share, label_changes$above, left.open = TRUE)
  if (row == 0) return(NULL)
  if (is.null(x$diagnostics$first_model) || length(untested(x)) > 0) {
    return("Another seed can change this label. We did not test how often with data or settings like these.")
  }
  type <- if (isTRUE(x$provenance$yes_no)) "yes_no" else if (isTRUE(x$provenance$visits)) "visits" else "numeric"
  above <- 100 * label_changes$above[row]
  rate <- label_changes[[type]][row]
  paste0("Another seed can change this label. It did in ", if (rate < 1) "less than 1" else floor(rate + 0.5),
         "% of the new fits in our simulation\nwith a true modifier among the candidates, ",
         c(numeric = "a numeric outcome", visits = "several visits", yes_no = "a yes/no outcome")[[type]], ", and ",
         if (row == nrow(label_changes)) paste0("more than ", above, "%")
         else paste0(above, "% to ", 100 * label_changes$above[row + 1], "%"), " first places.")
}

# The versions of what the second model uses
second_model_versions <- function() {
  c(R = as.character(getRversion()),
    vapply(c("bits", "lme4", "stan4bart", "dbarts"), function(p) as.character(utils::packageVersion(p)), ""))
}

#' @export
print.bits_modifier <- function(x, digits = 3, ...) {
  about <- x$provenance
  cat(modifier_mode(x), "\n\n", sep = "")
  if (is.null(x$modifier)) {
    cat("No curve: ", sub("^no curve: ", "", x$status), ".\n", sep = "")
  } else {
    cat("How the effect of `", about$treatment, "` on `", about$outcome, "` changes with `", x$modifier, "`\n",
        sep = "")
  }
  cat(stage_lines(about), sep = "\n")
  if (!is.null(x$ranking)) {
    cat("\nInteraction score with `", about$treatment, "`, highest ", min(3, nrow(x$ranking)), " of ", nrow(x$ranking),
        if (nrow(x$ranking) == 1) " candidate" else " candidates", ":\n", sep = "")
    shown <- as.data.frame(utils::head(x$ranking, 3))
    print(shown[c("modifier", "mean", "first", "top3")], digits = digits, row.names = FALSE)
    cat(if (x$mode == "same" && is.null(x$provenance$split)) {
      # refit_modifier(): the user chose
      "Some candidate ranks first even if nothing changes the effect."
    } else {
      paste(c(choice_line(x), seed_line(x), if (!is.null(choice_of(x))) evidence_lines(x)), collapse = "\n")
    }, "\n", sep = "")
  }
  if (!is.null(x$modifier) && is.null(x$curve)) cat("\n", sub("^n", "N", x$status), ".\n", sep = "")
  if (!is.null(x$curve)) {
    effect <- if (isTRUE(about$yes_no)) "risk difference" else "effect"
    cat("\nChange of the ", effect, " in each region, compared with the average ", effect, " of ",
        format(x$average_effect, digits = digits), if (isTRUE(about$yes_no)) "\n(0.1 is 10 percentage points)", ":\n",
        sep = "")
    shown <- as.data.frame(unclass(x$regions), stringsAsFactors = FALSE)
    counts <- if (isTRUE(about$visits)) c("patients_0", "patients_1") else c("rows_0", "rows_1")
    # the share of patients in the range that both arms have in the region
    if (!is.null(shown$support)) {
      shown$overlap <- ifelse(shown[[counts[1]]] + shown[[counts[2]]] > 0,
                              (shown$overlap_0 + shown$overlap_1) / (shown[[counts[1]]] + shown[[counts[2]]]), NA)
      shown$overlap <- ifelse(is.na(shown$overlap), "-", paste0(round(100 * shown$overlap), "%"))
    }
    columns <- c("region", counts, "overlap", "change", "lower", "upper")
    print(shown[intersect(columns, names(shown))], digits = digits, row.names = FALSE)
    notes <- support_lines(x)
    if (length(notes) > 0) cat(notes, sep = "\n")
  }
  if (isTRUE(x$diagnostics$second_model$singular)) {
    cat("\nThe second model is singular: it sees no difference between groups in level or effect, or cannot separate ",
        "the two", if (isTRUE(about$visits)) ", or sees no difference between patients", ".\n", sep = "")
  }
  if (!is.null(x$curve)) {
    cat("\n", if (x$interval$type == "regional") {
      paste0("`lower` and `upper` are 95% confidence intervals, each for the average of one region and not for a ",
             "patient.\nThey assume that no other characteristic drives the change. See ?discover_modifier.")
    } else paste("No intervals:", x$interval$reason), "\n", sep = "")
  }
  invisible(x)
}

# the first line of the printed result and of the plot
modifier_mode <- function(x) {
  switch(x$mode,
         same = "Exploratory, same data: the curve is estimated from the data that chose the modifier",
         patient = "Exploratory, split by patient: other patients, but the same groups, chose the modifier",
         clinic = "Split by group: other groups chose the modifier")
}

stage_lines <- function(about) {
  size <- function(n) {
    # results of version 0.7.0 have no count of patients, because each had one row
    patients <- if ("patients" %in% names(n)) n[["patients"]] else n[["rows"]]
    paste0(patients, " patients", if (isTRUE(about$visits)) paste0(" with ", n[["rows"]], " rows"), " in ",
           n[["groups"]], " groups", if (isTRUE(about$yes_no)) paste0(", ", n[["events"]], " with the event"))
  }
  c(if (!is.null(about$discovery)) paste0("Chosen in ", size(about$discovery)),
    if (!is.null(about$estimation)) paste0("Estimated in ", size(about$estimation)))
}

#' @export
summary.bits_modifier <- function(object, ...) structure(object, class = c("summary.bits_modifier", class(object)))

#' @export
print.summary.bits_modifier <- function(x, digits = 3, ...) {
  print.bits_modifier(x, digits)
  about <- x$provenance
  if (!is.null(x$curve)) {
    cat("\nData per region:\n")
    counts <- as.data.frame(unclass(x$regions), stringsAsFactors = FALSE)
    print(counts[setdiff(names(counts), c("mean_value", "change", "lower", "upper"))], row.names = FALSE)
  }
  second <- x$diagnostics$second_model
  cat("\nFirst model: ", about$formula, "\n",
      if (!is.null(x$modifier)) paste0("Second model: ", about$second_model, "\n"),
      if (!is.null(second)) paste0("Second model converged: ", if (second$converged) "yes" else "no", ", singular: ",
                                   if (second$singular) "yes" else "no", "\n"),
      sep = "")
  notes <- c(x$diagnostics$screen_warnings, second$messages)
  if (length(notes) > 0) cat("Messages while fitting:\n", paste0("* ", notes, "\n"), sep = "")
  if (x$diagnostics$rows_left_out > 0) cat("Rows left out: ", x$diagnostics$rows_left_out, "\n", sep = "")
  invisible(x)
}

#' @export
plot.bits_modifier <- function(x, ...) {
  if (is.null(x$curve)) stop("There is no curve to plot. ", x$status, ".", call. = FALSE)
  about <- x$provenance
  panels <- c(if (isTRUE(about$yes_no)) "Change of the risk difference" else "Change of the effect", "Patients per arm")
  panel <- function(i) factor(panels[i], levels = panels)
  curve <- data.frame(x$curve, panel = panel(1))
  # the parts outside the range of both arms are dashed, and join the solid line
  inside <- which(curve$supported)
  parts <- if (length(inside) == 0) list(curve) else {
    list(curve[seq_len(nrow(curve)) <= min(inside), ], curve[seq_len(nrow(curve)) >= max(inside), ])
  }
  regions <- as.data.frame(unclass(x$regions))
  regions$panel <- panel(1)
  regions <- regions[!is.na(regions$change), ]
  bins <- x$histogram
  wide <- bins$to - bins$from
  bars <- data.frame(left = c(bins$from + 0.08 * wide, bins$from + 0.5 * wide),
                     right = c(bins$from + 0.5 * wide, bins$from + 0.92 * wide), rows = c(bins$rows_0, bins$rows_1),
                     arm = factor(rep(0:1, each = nrow(bins))), panel = panel(2))
  plot <- ggplot2::ggplot(curve, ggplot2::aes(x = .data$value, y = .data$change)) +
    ggplot2::geom_hline(data = data.frame(panel = panel(1)), ggplot2::aes(yintercept = 0), colour = "grey60",
                        linewidth = 0.4) +
    ggplot2::geom_line(data = curve[curve$supported, ], colour = "grey20", linewidth = 0.9)
  for (part in parts) if (nrow(part) > 1) {
    plot <- plot + ggplot2::geom_line(data = part, colour = "grey20", linewidth = 0.7, linetype = "dashed")
  }
  apart <- regions$rows_0 == 0 | regions$rows_1 == 0
  if (!is.null(regions$support)) apart <- !regions$support %in% c("full", "partial")
  with_intervals <- x$interval$type == "regional"
  if (with_intervals) {
    plot <- plot + ggplot2::geom_linerange(data = regions[!apart, ], colour = "grey20", linewidth = 0.7,
                                           ggplot2::aes(x = .data$mean_value, ymin = .data$lower, ymax = .data$upper),
                                           inherit.aes = FALSE)
  }
  plot +
    ggplot2::geom_point(data = regions, ggplot2::aes(x = .data$mean_value), shape = ifelse(apart, 21, 16),
                        colour = "grey20", fill = "white", size = 2.8) +
    ggplot2::geom_rect(data = bars, ggplot2::aes(xmin = .data$left, xmax = .data$right, ymin = 0, ymax = .data$rows,
                                                 fill = .data$arm), inherit.aes = FALSE) +
    ggplot2::facet_grid(rows = ggplot2::vars(.data$panel), scales = "free_y", switch = "y") +
    ggplot2::scale_fill_manual(values = category_colors[1:2], name = about$treatment) +
    ggplot2::labs(x = x$modifier, y = NULL,
                  title = paste0("Effect of `", about$treatment, "` on `", about$outcome, "`"),
                  subtitle = paste0(modifier_mode(x), ".",
                                    if (identical(choice_of(x), "unclear")) {
                                      paste0("\nUnclear choice: another characteristic than `", x$modifier,
                                             "` may change the effect, or none.")
                                    },
                                    "\n0 is the average effect. Points: average of a region.",
                                    if (any(apart)) " Hollow: the arms do not overlap there.",
                                    if (all(apart)) {
                                      "\nThe arms overlap in no region, so all estimates are extrapolated."
                                    },
                                    if (any(!curve$supported)) "\nDashed: outside the range that both arms share.",
                                    if (with_intervals) "\nVertical lines: 95% confidence intervals of these averages."
                                    else "\nNo intervals are shown.")) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), strip.placement = "outside",
                   plot.title = ggplot2::element_text(size = 12), plot.subtitle = ggplot2::element_text(size = 9),
                   panel.spacing.y = ggplot2::unit(14, "pt"))
}
