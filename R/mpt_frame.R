# ------------------------------------------------------------------------------
# Build model matrices from eqn file and data

mpt_frame <-function(
  eqn_file
  , restrictions = NULL
) {
  df <- read.table(file = eqn_file, skip = 1, stringsAsFactors = FALSE, row.names = NULL, header = FALSE)

  df <- lapply(df, FUN = as.character)
  df <- lapply(df, FUN = gsub, pattern = " ", replacement = "")

  terms <- strsplit(df$V3, split = "*", fixed = TRUE)

  n_cat <- length(unique(df$V2))
  n_branch <-length(df$V2)

  # pars <- list()
  #
  # for(i in seq_along(terms)) {
  #   # Is it an A or B term?
  #   pars[[i]] <- grepl(terms[[i]], pattern = "1-", fixed = TRUE)
  #   names(pars[[i]]) <-
  # }

  abstract_tree <- lapply(
    X = terms
    , FUN = function(x) {
      b <- grepl(x, pattern = "1-", fixed = TRUE)
      theta <- gsub(gsub(x, pattern = "(1-", replacement = "", fixed = TRUE), pattern =")", replacement ="")
      list(
        a = theta[!b]
        , b = theta[b]
      )
    }
  )

  # equality constraints
  if(!is.null(restrictions)) {
    for (i in seq_along(restrictions)) {
      abstract_tree <- lapply(
        X = abstract_tree
        , FUN = function(x) {
          lapply(
            X = x, FUN = function(x) {
              x[x %in% restrictions[[i]]] <- names(restrictions)[i]
              x
            }
          )
        }
      )
    }
  }
  # print(abstract_tree)


  #
  parameter_names <- unique(unlist(abstract_tree))
  n_theta <- length(parameter_names)

  a <- array(0, dim = c(n_branch, n_cat, n_theta))
  dimnames(a) <- list(branch = NULL, cat = unique(df$V2), theta = parameter_names)
  b <- a

  c <- array(0, dim = c(n_branch, n_cat))
  dimnames(c) <- list(branch = NULL, cat = unique(df$V2))
  # print(df)
  for (i in seq_len(n_branch)) {
    for (j in parameter_names) {
      a[i, df$V2[i], j] <- sum(abstract_tree[[i]]$a == j)
      b[i, df$V2[i], j] <- sum(abstract_tree[[i]]$b == j)
      # print(j)
    }
    c[i, df$V2[i]] <- 1
  }

  constants <- rep(NA_real_, length(parameter_names))
  names(constants) <- parameter_names

  # Check for numerical constants hidden in eqn file
  numerical_values <- suppressWarnings(as.numeric(parameter_names))
  for (i in seq_along(numerical_values)) {
    if(!is.na(numerical_values[i])) {
      constants[i] <- pmin(pmax(numerical_values[[i]], sqrt(.Machine$double.eps)), 1 - sqrt(.Machine$double.eps))
    }
  }



  list(a = a, b = b, c = c, constants = constants, trees = tapply(X = df$V2, list(df$V1), FUN = unique))
}


add_restrictions <- function(
    model_frame
    , restrictions = NULL
    , verbose = FALSE
) {
  if(is.null(restrictions)) return(model_frame)

  for (i in seq_along(restrictions)) {
    if(is.character(restrictions[[i]])) {       # equality constraints

      p_new <- names(restrictions[i])
      p_old <- trimws(unlist(strsplit(unname(restrictions[[i]]), split = "=", fixed = TRUE)))

      not_in_eqn <- setdiff(p_old, names(model_frame$constants))

      if(length(not_in_eqn) > 0L) {
        stop(
          "Parameter "
          , paste(encodeString(not_in_eqn, quote = "'"), collapse = ", ")
          , " (used in restrictions) not found in model equations (i.e., .eqn file)."
          , call. = FALSE
        )
      }

      if(length(p_new) < 1L) p_new <- p_old[[1L]] # default to first parameter's name if no new name is specified

      for (i in seq_len(nrow(model_frame$a))) {
        for (j in seq_len(ncol(model_frame$a))) {
          model_frame$a[i, j, p_old[[1]]] <- sum(model_frame$a[i, j, p_old])
          model_frame$b[i, j, p_old[[1]]] <- sum(model_frame$b[i, j, p_old])
        }
      }
      idx_p_old <- which(names(model_frame$constants) == p_old[[1]])
      names(model_frame$constants)[[idx_p_old]] <- p_new
      idx_p_old <- which(dimnames(model_frame$a)$theta == p_old[[1]])
      dimnames(model_frame$a)$theta[idx_p_old] <- p_new
      dimnames(model_frame$b)$theta[idx_p_old] <- p_new

      for (j in p_old[-1]) {
        idx_p_old <- which(names(model_frame$constants) == j)
        model_frame$constants <- model_frame$constants[-idx_p_old]
        idx_p_old <- which(dimnames(model_frame$a)$theta == j)
        model_frame$a <- model_frame$a[, , -idx_p_old, drop = FALSE]
        model_frame$b <- model_frame$b[, , -idx_p_old, drop = FALSE]
      }
    } else { # constant values
      p <- names(restrictions[i])
      if(verbose) message("Setting parameter ", encodeString(p, quote = "'"), " to a constant value of ", restrictions[[i]], ".")
      stopifnot(length(restrictions[[i]]) == 1L)
      model_frame$constants[p] <- restrictions[[i]] |> pmax(sqrt(.Machine$double.eps)) |> pmin(1 - sqrt(.Machine$double.eps))
      # model_frame$c <- model_frame$c *
      #   restrictions[[i]]^model_frame$a[, , p] *
      #   (1 - restrictions[[i]])^model_frame$b[, , p]
    }
  }
  model_frame
}
