#' @keywords internal

readEQN <- function(file, restrictions=NULL, paramOrder = FALSE, parse=FALSE){

  if(missing(restrictions)) restrictions <- NULL

  isPath <- !grepl("\n", x=file, ignore.case = TRUE)
  if (!isPath){
    model <- file
    file <- tempfile(pattern = "MPTmodel", tmpdir = tempdir(), fileext = ".eqn")
    cat(paste0(model,"\n"), file=file)
  }
  # read first line if it contains model equations
  nvars <- max(count.fields(file, sep = "", skip = 1))
  multiTreeDefinition <- read.csv(file, header = FALSE, comment.char = "#",
                                  blank.lines.skip = TRUE, sep= "", strip.white = TRUE,
                                  stringsAsFactors = FALSE, skip = 1,
                                  col.names = paste0("V",seq(nvars)))

  # number of branches implied by number of rows in model file:
  numberOfBranches <- nrow(multiTreeDefinition)
  cols <- ncol(multiTreeDefinition)
  Tree <- data.frame(Tree = paste0("T_",multiTreeDefinition$V1),
                     Category = multiTreeDefinition$V2,
                     Equation = NA_character_, stringsAsFactors = FALSE)
  Tree$Equation <- apply(multiTreeDefinition[,3:cols, drop=FALSE], 1, paste0, collapse="")

  TreeRestr <- thetaHandling(Tree, restrictions)

  allParameters <- getParameter(Tree)
  suppressWarnings(
    free <- !duplicated(TreeRestr$SubPar$theta) &
      is.na(as.numeric(TreeRestr$SubPar$Parameter))
  )
  freeParameters <- subset(TreeRestr$SubPar, free)$Parameter

  S <- length(freeParameters)
  numCat <- length(unique(Tree$Category))
  numTree <- length(unique(Tree$Tree))
  tt <- 1:S
  names(tt) <- freeParameters
  if(paramOrder){
    cat("Free parameters are used in the following order:\n")
    print(tt)
    cat("\n")

    if(!is.null(restrictions)){
      cat("Parameter constraints:\n")
      for(i in 1:length(TreeRestr$restrictions)){
        cat(TreeRestr$restrictions[[i]],"\n")
      }
      cat("\n")
    }

    if(S> numCat-numTree){
      cat("Note that the model is not identified and requires at least ",
          S-numCat+numTree ,"equality constraint(s).\n\n")
    }
  }

  # check MPT model
  par <- runif(length(allParameters))
  names(par) <- allParameters
  prob <- sapply(Tree$Equation, function(ff) eval(parse(text=ff), as.list(par)))
  sumPerTree <- as.vector(by(prob, Tree$Tree, sum))
  if(any(prob<0) | any(prob>1)){
    error <- paste0("Check .eqn-file. Model equations return values outside the iterval [0,1]:\n  ",
                    paste0("Line ", (1:length(prob))[prob<0 | prob>1],": ",
                           unique(Tree$Equation)[prob<0 | prob>1], collapse=", "))
    warning(error)
  }
  if(any(round(sumPerTree,8) != 1)){
    error <- paste0("Check .eqn-file. Probabilities do not sum up in trees:\n  ",
                    paste0(unique(Tree$Tree)[round(sumPerTree,8) != 1], collapse=", "),
                    "\n  (note that the first line of the .eqn-file ist ignored!)")
    warning(error)
  }

  if (parse){
    tmp <- Tree
    mpt <- parseEQN(Tree)
    Tree <- parseRestrictions(mpt, restrictions)
    Tree$Table <- tmp
  }

  return(Tree)
}

# identifiability check
isIdentifiable <- function(S, Tree){
  numCat <- length(unique(Tree$Category))
  numTree <- length(unique(Tree$Tree))

  if(S> numCat-numTree){
    error <- paste0("Note that the model is not identified and requires at least ",
                    S-numCat+numTree ,"equality constraints.")
    warning(error)
  }
}





#' Set constants, replace parameters for thetas
#'
#' @param mergedTree is the output of mergeBranches
#' @param restrictions Either the (full path to the) file that specifies which parameters should be constants and which should # be equal; or a list of parameter restrictions
#' @author Nina R. Arnold, Denis Arnold, Daniel Heck
#' @keywords internal

thetaHandling <-function(mergedTree, restrictions){

  mergedTree$Eqn <- mergedTree$Equation
  Parameter <- getParameter(mergedTree)

  SubPar <- data.frame(Parameter = Parameter,
                       theta = 1:length(Parameter),
                       sub="", stringsAsFactors=FALSE)

  ############ only if restrictions are included:
  if(!is.null(restrictions)){

    # restrictions given as a list
    if(is.list(restrictions)){
      restrVector <- as.vector(unlist(restrictions))

      # restrictions given as a model file
    }else{
      restrVector <- read.csv(restrictions, header=F,stringsAsFactors=F)$V1
      restrictions <- as.list(restrVector)
    }
    restrVector <- gsub(" ", "", restrVector, fixed = TRUE)

    for(k in 1:length(restrVector)){
      splitRestr <- strsplit(restrVector[k], "=")[[1]]
      selFE <- splitRestr %in% c("FE", "FIXED_EFFECT")
      if(length(splitRestr) == 1){
        warning("Restriction not well defined: Equality sign '=' missing in:\n  ",splitRestr)

      }else if(any(selFE)){
        # fixed effect: negative index
        index <- - match(splitRestr[!selFE], SubPar$Parameter)
        SubPar[ - index, "theta"]<- index[1] - 1L # substract one to make it different from equality constraints

      }else{
        index <- match(splitRestr, SubPar$Parameter)
        suppressWarnings(consts <- as.numeric(splitRestr))
        # consts <- consts[!is.na(consts)]

        if(sum(!is.na(consts)) == 0){
          # only parameters without constants
          if(any(is.na(index))){
            error <- paste0("Restriction contains parameters not contained in the model:\n  ",
                            paste(splitRestr, collapse="="))
            stop(error)
          }
          # replace index
          SubPar[index[2:length(index)], "theta"]<- index[1]

        }else if(sum(!is.na(consts)) == 1){
          # contrained to constant values
          CONST <- consts[!is.na(consts)]
          if(CONST <0 | CONST >1){
            error <- paste0("Check parameter restrictions. Constants are not in the interval [0,1]: ",
                            restrVector[k])
            warning(error)
          }
          SubPar[index[!is.na(index)], "theta"] <- - CONST
        }else{
          stop("Restrictions should not contain more than one constant!")
        }
      }
    }
  }

  isConstant <- SubPar$theta <= 0 & SubPar$theta >= -1
  isFE <-  SubPar$theta < -1

  ############## replaced constant parameter values:
  if(any(isConstant)){
    constants <- SubPar[isConstant,, drop=FALSE]
    SubPar <- SubPar[!isConstant,, drop=FALSE]
    SubPar$theta <- as.integer(SubPar$theta)
    constants$sub <- - constants$theta

    for(j in 1:nrow(constants)){
      mergedTree$Equation <- gsub(
        pattern = paste0("(^|\\*|\\(|\\)|\\-|\\+|\\+\\(|\\*\\(|\\-\\(|\\+\\)|\\*\\)|\\-\\))",
                         constants$Parameter[j],
                         "(\\*|\\(|\\)|\\-|\\+|\\+\\(|\\*\\(|\\-\\(|\\+\\)|\\*\\)|\\-\\)|$)"),
        replacement = paste0("\\1",constants$sub[j],"\\2"),
        mergedTree$Equation, perl=T)
    }
  }else{
    constants <- NULL
  }
  if(any(isFE)){
    fixedPar <- SubPar[isFE,, drop=FALSE]
    # fixedPar$theta <- - fixedPar$theta - 1
    SubPar <- SubPar[!isFE,, drop=FALSE]
    tmp <- unique(fixedPar$theta)
    for(tt in 1:length(tmp)){
      fixedPar$theta[fixedPar$theta == tmp[tt]] <- tt
    }
    fixedPar$sub <- paste0("thetaFE[", fixedPar$theta , "]")


    for(j in 1:nrow(fixedPar)){
      mergedTree$Equation <- gsub(
        pattern = paste0("(^|\\*|\\(|\\)|\\-|\\+|\\+\\(|\\*\\(|\\-\\(|\\+\\)|\\*\\)|\\-\\))",
                         fixedPar$Parameter[j],
                         "(\\*|\\(|\\)|\\-|\\+|\\+\\(|\\*\\(|\\-\\(|\\+\\)|\\*\\)|\\-\\)|$)"),
        replacement = paste0("\\1",fixedPar$sub[j],"\\2"),
        mergedTree$Equation, perl=T)
    }
  } else{
    fixedPar <- NULL
  }
  # use new, increasing indices 1....S for parameters:
  tmp <- unique(SubPar$theta)
  for(tt in 1:length(tmp)){
    SubPar$theta[SubPar$theta == tmp[tt]] <- tt
  }

  ############## replaced constant parameter values:
  SubPar$sub <- paste0("theta[", SubPar$theta, ",n]")
  for(j in 1:nrow(SubPar)){
    mergedTree$Equation <- gsub(
      pattern = paste0("(^|\\*|\\(|\\)|\\-|\\+|\\+\\(|\\*\\(|\\-\\(|\\+\\)|\\*\\)|\\-\\))",
                       SubPar$Parameter[j],
                       "(\\*|\\(|\\)|\\-|\\+|\\+\\(|\\*\\(|\\-\\(|\\+\\)|\\*\\)|\\-\\)|$)"),
      replacement = paste0("\\1",SubPar$sub[j],"\\2"),
      mergedTree$Equation, perl=T)

    # two times for special case that same parameter occurs twice directly after each other: u*u
    mergedTree$Equation <- gsub(
      pattern = paste0("(^|\\*|\\(|\\)|\\-|\\+|\\+\\(|\\*\\(|\\-\\(|\\+\\)|\\*\\)|\\-\\))",
                       SubPar$Parameter[j],
                       "(\\*|\\(|\\)|\\-|\\+|\\+\\(|\\*\\(|\\-\\(|\\+\\)|\\*\\)|\\-\\)|$)"),
      replacement = paste0("\\1",SubPar$sub[j],"\\2"),
      mergedTree$Equation, perl=T)
  }

  output=list(SubPar = SubPar, mergedTree = mergedTree,
              constants=constants, fixedPar=fixedPar,
              restrictions = restrictions)

  return(output)

}

#' Unique branches for each Tree with the same answer and sum the corresponing formulas
#'
#' @param Tree Data returned from readEQN()
#' @author Nina R. Arnold, Denis Arnold
#' @keywords internal
mergeBranches<-function(Tree){ # OLD ,DataNames){ # Unique branches for each Tree with one answer and sum the corresponing formulas

  treeNames <- sort(unique(Tree$Tree))
  catNames <- as.list(by(Tree$Category, Tree$Tree, function(xx) sort(unique(xx))))
  names(catNames) <- treeNames

  NewTree <- data.frame(Tree = rep(treeNames, sapply(catNames, length)),
                        Category = as.character(unlist(catNames)),
                        Equation = "...", stringsAsFactors = FALSE)
  for(tt in 1:length(treeNames)){
    for(cc in 1:length(catNames[[tt]])){
      selTree <- Tree$Tree == treeNames[tt] & Tree$Category == catNames[[tt]][cc]
      selNewTree <- NewTree$Tree == treeNames[tt] & NewTree$Category == catNames[[tt]][cc]
      NewTree$Equation[selNewTree] <- paste(Tree[selTree,]$Equation, collapse="+")
    }
  }

  return(NewTree)
}

#' Extract all parameter from the formulas of a given model
#'
#' @param TreeData Data returned from readEQN()
#' @author Nina R. Arnold, Denis Arnold
#' @keywords internal

getParameter<-function(TreeData){

  Parameter <- unique(unlist(strsplit(TreeData$Equation,
                                      split="\\*|\\(|\\)|\\-|\\+")))
  r <- c(which(nchar(Parameter) == 0),
         grep("^[0-9]+$|^[0-9]+\\.[0-9]+", Parameter))
  Parameter <- Parameter[-r]

  suppressWarnings(par.free <- is.na(as.numeric(Parameter)))
  Parameter <- Parameter[par.free]

  #   Parameter=c(sort(Parameter[grepl("[A-Z]",Parameter)]),
  #               sort(Parameter[!grepl("[A-Z]",Parameter)]))
  # returns errors if model does not contain uppercase parameters

  return(sort(Parameter))

}
