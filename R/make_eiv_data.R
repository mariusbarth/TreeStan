#' Prepare EIV counts from one data frame
#'
#' Both measurement formulas refer to the same data frame. A measurement is
#' absent on a row when all columns referenced by its response expressions are
#' NA. Partially missing response records are errors. Thus Binomial(k, k + e)
#' requires both k and e to be NA for an absent measurement; Binomial(k, 1)
#' only requires k to be NA. NaN and Inf are invalid counts, not missingness flags.
#' Contrast values may be NA only on rows where that measurement is absent.
#'
#' Current latent-design rows are unique values of the shared grouping column
#' declared in the latent formulas, in first-appearance order. Counts are summed
#' within group and measurement cell. Unobserved cells are omitted from the
#' Stan observation vectors rather than represented by zero trials. All groups
#' in data are retained. At least one complete response row for each measurement
#' is required overall.
#' Additional columns do not yet enter the model or aggregation design.
#'
#' @param formula Three latent and two measurement formulas; see [parse_eiv_model()].
#' @param data One data frame of trial-level, aggregated, or mixed-granularity counts.
#' @return A list with standata (`n_obs`, `n_subjs`, `subject`, `k`, `n`, `X`),
#'   model_frame (unique groups), frames (validated measurement rows), row_id
#'   (original row indices), and design_id (each original row's index in
#'   model_frame).
#' @template api-status
#' @export
make_eiv_data <- function(formula, data) {
  components <- c("visibility", "conditioning")
  specification <- parse_eiv_model(formula)
  if(!is.data.frame(data) || nrow(data) < 1L || anyNA(names(data)) ||
     any(!nzchar(names(data))) || anyDuplicated(names(data))) {
    stop("'data' must be one nonempty data frame with unique, nonempty column names.", call. = FALSE)
  }
  parsed <- specification$measurement
  formula <- lapply(parsed, `[[`, "formula")

  group <- specification$group
  if(!group %in% names(data)) {
    stop(sprintf("Grouping column '%s', declared in the latent formulas, is missing from 'data'.", group), call. = FALSE)
  }
  ids <- data[[group]]
  if(!is.atomic(ids) || !is.null(dim(ids)) || length(ids) != nrow(data) ||
     anyNA(ids) || any(!nzchar(as.character(ids)))) {
    stop(sprintf("Grouping column '%s' must contain one nonmissing, nonempty ID per row.", group), call. = FALSE)
  }
  model_frame <- data[!duplicated(ids), group, drop = FALSE]
  rownames(model_frame) <- NULL
  design_id <- match(ids, model_frame[[group]])
  n_subjs <- nrow(model_frame)

  row_id <- lapply(components, function(component) {
    response_columns <- unique(unlist(lapply(parsed[[component]]$response, all.vars)))
    missing_columns <- setdiff(response_columns, names(data))
    if(length(missing_columns)) {
      stop(sprintf("EIV %s data: response column(s) missing: %s."
        , component, paste(missing_columns, collapse = ", ")), call. = FALSE)
    }
    # Literal response expressions have no missing observations.
    if(!length(response_columns)) return(seq_len(nrow(data)))
    missing <- lapply(response_columns, function(name) {
      x <- data[[name]]
      if((!is.numeric(x) && !(is.logical(x) && all(is.na(x)))) ||
         !is.null(dim(x)) || length(x) != nrow(data)) {
        stop(sprintf("EIV %s data: response column '%s' must be numeric."
          , component, name), call. = FALSE)
      }
      is.na(x) & !is.nan(x)
    })
    absent <- Reduce(`&`, missing)
    partial <- Reduce(`|`, missing) & !absent
    if(any(partial)) {
      stop(sprintf(paste0("EIV %s data: partially missing response at original row(s) %s. "
        , "Supply all response counts or set all referenced response columns to NA.")
        , component, paste(head(which(partial), 6L), collapse = ", ")), call. = FALSE)
    }
    observed <- which(!absent)
    if(!length(observed)) {
      stop(sprintf("EIV %s data: no observed response rows were found.", component), call. = FALSE)
    }
    observed
  })
  names(row_id) <- components
  frames <- Map(function(f, rows) {
    eiv_formula_frame(f, data[rows, , drop = FALSE], row_id = rows)
  }, formula, row_id)

  # Each cell has its own SDT probability within a latent-design row.
  cell_id <- c(
    1L + as.integer(frames$visibility$by[, "visibility"] < 0)
    , 3L + 2L * as.integer(frames$conditioning$by[, "task"] < 0) +
      as.integer(frames$conditioning$by[, "conditioning"] < 0)
  )
  subject <- unlist(
    lapply(row_id, function(rows) design_id[rows])
    , use.names = FALSE
  )
  observation_id <- subject + as.double(n_subjs) * (cell_id - 1L)
  unique_observation <- !duplicated(observation_id)
  aggregate_id <- match(observation_id, observation_id[unique_observation])

  collect_counts <- function(field) {
    values <- unlist(lapply(frames, `[[`, field), use.names = FALSE)
    totals <- rowsum(
      matrix(as.double(values), ncol = 1L)
      , group = aggregate_id
      , reorder = FALSE
    )[, 1L]
    if(any(totals > .Machine$integer.max)) {
      stop(sprintf("Aggregated '%s' counts exceed Stan's integer range.", field), call. = FALSE)
    }
    as.integer(totals)
  }

  X <- rbind(
    cbind(
      criterion_visibility = -1
      , visibility = frames$visibility$by[, "visibility"]
      , criterion_conditioning = 0
      , task = 0
      , conditioning = 0
    )
    , cbind(
      criterion_visibility = 0
      , visibility = 0
      , criterion_conditioning = -1
      , task = frames$conditioning$by[, "task"]
      , conditioning = frames$conditioning$by[, "conditioning"]
    )
  )

  standata <- list(
    n_obs = sum(unique_observation)
    , n_subjs = n_subjs
    , subject = as.integer(subject[unique_observation])
    , k = collect_counts("k")
    , n = collect_counts("n")
    , X = unname(X[unique_observation, , drop = FALSE])
  )
  attr(model_frame, "measurement_frames") <- frames
  attr(model_frame, "measurement_rows") <- row_id
  attr(model_frame, "design_id") <- design_id
  attr(model_frame, "eiv_model") <- specification
  list(standata = standata, model_frame = model_frame, frames = frames
    , row_id = row_id, design_id = design_id, formula = specification)
}
