#' Parse the complete EIV formula specification
#'
#' Supply three latent formulas and two measurement formulas in any order.
#' List names are optional labels; formula contents determine each role.
#' The current backend requires one shared grouping column and these latent
#' relationships (the fixed intercept is implicit and may be written as 1):
#' * dprime(visibility) ~ 1 + (1 | group)
#' * dprime(task) ~ 1 + (1 | group)
#' * dprime(conditioning) ~ dprime(visibility) + (1 | group)
#'
#' Grouping declares one latent value per group. The visibility distribution
#' and its nonnegative support are specified in Stan, not by the formula parser.
#' This syntax does not add a second residual variance for each latent value.
#' Measurement formulas are validated by [parse_eiv_formula()]. Extra predictors,
#' random slopes, crossed/nested grouping and intercept removal are unsupported.
#'
#' @param formula A list of five two-sided formulas.
#' @return A parsed_eiv_model containing the canonical latent and measurement
#'   specifications, the grouping-column name, and the original formula list.
#' @template api-status
#' @export
parse_eiv_model <- function(formula) {
  if(!is.list(formula) || inherits(formula, "formula") || !length(formula)) {
    stop("'formula' must be a list containing three latent and two measurement formulas.", call. = FALSE)
  }
  roles <- c("visibility", "task", "conditioning")
  split_terms <- function(x) {
    x <- .eiv_unwrap(x)
    if(.eiv_is_call(x, "+") && length(x) == 3L) {
      return(c(split_terms(x[[2L]]), split_terms(x[[3L]])))
    }
    list(x)
  }
  is_one <- function(x) is.numeric(x) && length(x) == 1L && isTRUE(x == 1)
  parsed <- lapply(seq_along(formula), function(i) {
    f <- formula[[i]]
    fail <- function(message) {
      stop(sprintf("EIV formula[[%s]] `%s`: %s", i, .eiv_text(f), message), call. = FALSE)
    }
    if(!inherits(f, "formula") || length(f) != 3L) {
      fail("Supply a two-sided formula.")
    }
    lhs <- .eiv_unwrap(f[[2L]])
    if(.eiv_is_call(lhs, "Binomial")) {
      measurement <- parse_eiv_formula(f)
      return(list(type = "measurement", role = measurement$component, spec = measurement))
    }
    if(!.eiv_is_call(lhs, "dprime")) {
      fail("The left-hand side must be `dprime(latent)` or `Binomial(successes, trials)`.")
    }
    args <- .eiv_arguments(lhs, "latent", fail)
    if(!is.symbol(args$latent) || !as.character(args$latent) %in% roles) {
      fail("The latent outcome must be visibility, task or conditioning.")
    }
    role <- as.character(args$latent)
    terms <- split_terms(f[[3L]])
    parts <- lapply(terms, function(x) {
      if(is_one(x)) return(list(type = "intercept", value = TRUE))
      if(.eiv_is_call(x, "|")) {
        if(length(x) != 3L || !is_one(.eiv_unwrap(x[[2L]])) || !is.symbol(x[[3L]])) {
          fail("Use `(1 | group)` with a single grouping column. Random slopes and compound grouping expressions are unsupported.")
        }
        return(list(type = "group", value = as.character(x[[3L]])))
      }
      if(.eiv_is_call(x, "dprime")) {
        predictor <- .eiv_arguments(x, "latent", fail)$latent
        if(!is.symbol(predictor)) fail("A latent predictor must be written as `dprime(visibility)`.")
        return(list(type = "predictor", value = as.character(predictor)))
      }
      fail(sprintf(paste0("Unsupported latent term `%s`. Use an intercept, `(1 | group)`, "
        , "and, for conditioning only, `dprime(visibility)`. Additional predictors, "
        , "interactions and intercept removal are unsupported."), .eiv_text(x)))
    })
    types <- vapply(parts, `[[`, character(1L), "type")
    if(sum(types == "group") != 1L) {
      fail("Each latent formula requires exactly one `(1 | group)` term; multiple grouping terms are unsupported.")
    }
    predictors <- vapply(parts[types == "predictor"], `[[`, character(1L), "value")
    expected <- if(role == "conditioning") "visibility" else character()
    if(!identical(unname(predictors), expected)) {
      fail(if(role == "conditioning") {
        "Conditioning must have exactly one latent predictor: `dprime(visibility)`."
      } else {
        sprintf("The current backend supports only `dprime(%s) ~ 1 + (1 | group)`.", role)
      })
    }
    list(type = "latent", role = role, spec = list(
      role = role, group = parts[[which(types == "group")]]$value
      , predictor = predictors, intercept = TRUE, formula = f
    ))
  })
  keys <- vapply(parsed, function(x) paste(x$type, x$role, sep = ":"), character(1L))
  if(anyDuplicated(keys)) {
    stop(sprintf("Duplicate EIV formula for %s. Supply each latent and measurement model once."
      , keys[anyDuplicated(keys)]), call. = FALSE)
  }
  required <- c(paste0("latent:", roles), "measurement:visibility", "measurement:conditioning")
  missing <- setdiff(required, keys)
  if(length(missing)) {
    stop(sprintf("Missing EIV formula(s): %s. Supply all three latent models and both measurement models."
      , paste(missing, collapse = ", ")), call. = FALSE)
  }
  specs <- setNames(lapply(parsed, `[[`, "spec"), keys)
  latent <- setNames(specs[paste0("latent:", roles)], roles)
  groups <- vapply(latent, `[[`, character(1L), "group")
  if(length(unique(groups)) != 1L) {
    stop(sprintf("All latent formulas must use the same grouping column for the current backend; found %s."
      , paste(paste(names(groups), groups, sep = " = "), collapse = ", ")), call. = FALSE)
  }
  components <- c("visibility", "conditioning")
  structure(list(
    latent = latent
    , measurement = setNames(specs[paste0("measurement:", components)], components)
    , group = unname(groups[[1L]]), formula = formula
  ), class = "parsed_eiv_model")
}
