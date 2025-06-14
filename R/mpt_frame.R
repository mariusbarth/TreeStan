# ------------------------------------------------------------------------------
# Build model matrices from eqn file and data

mpt_frame <-function(
  eqn_file
  , restrictions = NULL
) {
  df <- read.table(file = eqn_file, skip = 1, stringsAsFactors = FALSE)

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

  list(a = a, b = b, c = c, trees = tapply(X = df$V2, list(df$V1), FUN = unique))
}
