# Functions for model fitting

# Generate dataset for model fitting
subset_data <- function(data, nest) {
  list_var <- c(
    "Migration",
    "Egg",
    "Ground",
    "Cooperative",
    "Clutch",
    "pred",
    "PC1",
    "PC2"
  )
  if (nest == "enclosed") {
    rs <- data %>%
      mutate(Y = Enclosed > 0, N = Open > 0 & Enclosed == 0) %>%
      filter(Y + N > 0) %>%
      mutate_at(list_var, ~ (scale(.) %>% as.vector))
  } else if (nest == "dome") {
    rs <- data %>%
      mutate(Y = Dome > 0, N = Open > 0 & Enclosed == 0) %>%
      filter(Y + N > 0) %>%
      mutate_at(list_var, ~ (scale(.) %>% as.vector))
  } else if (nest == "cavity") {
    rs <- data %>%
      mutate(Y = Cavity > 0, N = Open > 0 & Enclosed == 0) %>%
      filter(Y + N > 0) %>%
      mutate_at(list_var, ~ (scale(.) %>% as.vector))
  }
  return(rs)
}

# Select initial beta values
find_best_ini_beta <- function(
  data,
  tree,
  n.random.beta,
  logfile
) {
  # Generate n sets of random initial beta values
  set.seed(123)
  if (model_version == "full") {
    beta <- matrix(runif(n.random.beta * 16, -.2, .2), ncol = 16) # 16 betas per set
  } else {
    beta <- matrix(runif(n.random.beta * 9, -.2, .2), ncol = 9)
  }

  # Build models using the initial beta values
  mlist <- list()
  for (i in 1:n.random.beta) {
    cat(
      Sys.time(),
      paste0("Fitting model ", i, "\n"),
      file = logfile,
      append = TRUE
    ) # print progress in log file
    tryCatch(
      {
        withCallingHandlers(
          {
            mlist[[i]] <- phyloglm(
              formula,
              data = data,
              phy = tree,
              method = "logistic_MPLE",
              full.matrix = T,
              btol = 50,
              boot = 0,
              start.beta = beta[i, ]
            )
          },
          warning = function(w) {
            msg <- paste(
              Sys.time(),
              "Warning in model",
              i,
              ":",
              conditionMessage(w),
              "\n"
            )
            cat(msg, file = logfile, append = TRUE)
            warnings <<- c(warnings, conditionMessage(w))
            invokeRestart("muffleWarning")
          }
        )
      },
      error = function(e) {
        msg <- paste(
          Sys.time(),
          "Error in model",
          i,
          ":",
          conditionMessage(e),
          "\n"
        )
        cat(msg, file = logfile, append = TRUE)
      }
    )
  }

  # Select the set of beta values with the lowest AIC
  aic <- NULL
  for (i in 1:length(mlist)) {
    if (is.null(mlist[[i]])) {
      aic <- c(aic, NA)
    } else {
      aic <- c(aic, mlist[[i]]$aic)
    }
  }
  idx.best <- which(aic == min(aic, na.rm = T))
  beta.best <- beta[idx.best, ]
  cat(
    Sys.time(),
    paste0("Best beta is set ", idx.best, "\n"),
    file = logfile,
    append = TRUE
  ) # print progress in log file
  return(list(beta.best, idx.best, aic, mlist))
}

# Fit model using given initial beta values
fit_model <- function(
  subset,
  nest,
  contree,
  n.random.beta,
  nboot,
  path_output,
  btol = 20
) {
  # print progres to log file
  dir.create(file.path(path_output), showWarnings = FALSE)
  logfile <- paste0(
    path_output,
    "log_",
    model_version,
    "_",
    sub("dt_", "", deparse(substitute(subset))),
    "_",
    nest,
    ".txt"
  )
  msg <- paste(Sys.time(), "Starting model.\n")
  cat(msg, file = logfile, append = TRUE)

  # get data subset
  data <- subset_data(subset, nest)
  tree <- contree %>% drop.tip(.$tip.label[!.$tip.label %in% rownames(data)])

  # find best fit initial beta values
  beta.ini <- find_best_ini_beta(
    data,
    tree,
    n.random.beta,
    logfile
  )
  saveRDS(
    beta.ini,
    paste0(
      path_output,
      "beta_model_",
      sub("dt_", "", deparse(substitute(subset))),
      "_",
      nest,
      ".rds"
    )
  ) # optional
  cat(
    Sys.time(),
    "Initial beta computed. Running final model.\n",
    file = logfile,
    append = TRUE
  ) # print progress in log file

  # fit model using the best initial betas and save results
  set.seed(123)
  m <- phyloglm(
    formula,
    data = data,
    phy = tree,
    method = "logistic_MPLE",
    start.beta = beta.ini[[1]],
    btol = btol,
    boot = nboot,
    full.matrix = T
  )
  saveRDS(
    m,
    paste0(
      path_output,
      "model_",
      sub("dt_", "", deparse(substitute(subset))),
      "_",
      nest,
      ".rds"
    )
  )

  cat(Sys.time(), "Finished and saved model.\n", file = logfile, append = TRUE) # print progress in log file
  return(m)
}

# Fit model using multiple phylogenetic tree (supplementary analysis) with given initial beta values
fit_model_multi_trees <- function(
  subset,
  path_output,
  nest,
  trees,
  beta.ini,
  cores = NULL
) {
  # print progres to log file
  dir.create(file.path(path_output), showWarnings = FALSE)
  logfile <- paste0(
    path_output,
    "log_multi_",
    model_version,
    "_",
    deparse(substitute(subset)),
    "_",
    nest,
    ".txt"
  )
  cat(Sys.time(), "Starting model.\n", file = logfile, append = TRUE)

  # btol value
  btol <- 20
  if (data_version == "" & model_version == "clim") {
    if (deparse(substitute(subset)) == "dt_all") {
      if (nest == "enclosed") {
        btol <- 80
      }
      if (nest == "dome") btol <- 70
    }
    if (deparse(substitute(subset)) == "dt_np") {
      if (nest == "enclosed") {
        btol <- 30
      }
      if (nest == "dome") {
        btol <- 50
      }
      if (nest == "cavity") btol <- 30
    }
  }
  if (data_version == "_north" & model_version == "clim") {
    if (deparse(substitute(subset)) == "dt_all") {
      btol <- 70
    }
  }

  phyloreg <- function(i) {
    warnings <- character()

    result <- tryCatch(
      {
        withCallingHandlers(
          {
            cat(
              Sys.time(),
              paste0("Fitting model using tree ", i, "\n"),
              file = logfile,
              append = TRUE
            ) # print progress in log file
            tree <- trees[[i]] %>%
              drop.tip(.$tip.label[!.$tip.label %in% rownames(data)])
            m <- phyloglm(
              formula,
              data = data,
              phy = tree,
              method = "logistic_MPLE",
              start.beta = beta.ini,
              btol = btol,
              boot = 0
            )
            m
          },
          warning = function(w) {
            msg <- paste(
              Sys.time(),
              "Warning in tree",
              i,
              ":",
              conditionMessage(w),
              "\n"
            )
            cat(msg, file = logfile, append = TRUE)
            warnings <<- c(warnings, conditionMessage(w))
            invokeRestart("muffleWarning")
          }
        )
      },
      error = function(e) {
        msg <- paste(
          Sys.time(),
          "Error in tree",
          i,
          ":",
          conditionMessage(e),
          "\n"
        )
        cat(msg, file = logfile, append = TRUE)
        return(NULL)
      }
    )
    return(list(i = i, model = result, warnings = warnings))
  }

  # get data subset
  data <- subset_data(subset, nest)

  # fit models
  if (is.null(cores)) {
    # no parallelization
    m <- lapply(1:length(trees), phyloreg)
  } else {
    m <- mclapply(1:length(trees), phyloreg, mc.cores = cores) # (parallelized, available on Unix OS)
  }
  saveRDS(
    m,
    paste0(
      path_output,
      "multitrees_model_",
      sub("dt_", "", deparse(substitute(subset))),
      "_",
      nest,
      ".rds"
    )
  ) # optional
  cat(Sys.time(), "Finished and saved models.\n", file = logfile, append = TRUE) # print progress in log file
}
