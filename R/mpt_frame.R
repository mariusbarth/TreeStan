# ------------------------------------------------------------------------------
# Build model matrices from eqn file and data

mpt_frame <-function(
  eqn_file
) {
  df <- read.table(file = eqn_file, skip = 1, stringsAsFactors = FALSE)

  df$V2 <- as.character(df$V2)
  df$V3 <-gsub(df$V3, pattern = " ", replacement = "")

  terms <- strsplit(df$V3, split = "*", fixed = TRUE)

  n_cat <- length(unique(df$V2))
  n_branch <-nrow(df)

  pars <- list()

  for(i in seq_along(terms)) {
    # Is it a A or B term?
    pars[[i]] <- grepl(terms[[i]], pattern = "1-", fixed = TRUE)
    names(pars[[i]]) <- gsub(gsub(terms[[i]], pattern = "(1-", replacement = "", fixed = TRUE), pattern =")", replacement ="")
  }
  parameter_names <- unique(names(unlist(pars)))
  n_theta <- length(parameter_names)

  a <- array(0, dim = c(n_branch, n_cat, n_theta))
  dimnames(a) <- list(branch = NULL, cat = unique(df$V2), theta = parameter_names)
  b <- a

  c <- array(0, dim = c(n_branch, n_cat))
  dimnames(c) <- list(branch = NULL, cat = unique(df$V2))
  # print(df)
  for (i in seq_len(n_branch)) {
    for (j in names(pars[[i]])) {
      a[i, df$V2[i], j] <- sum(pars[[i]][j]==FALSE)
      b[i, df$V2[i], j] <- sum(pars[[i]][j])
      # print(j)
    }
    c[i, df$V2[i]] <- 1
  }

  which_column <- function(x) {

  }
  colnames(a)

  list(a = a, b = b, c = c, trees = tapply(X = df$V2, list(df$V1), FUN = unique))
}
