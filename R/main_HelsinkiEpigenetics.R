#################################### Paths ########################################################################


pfad_o <- "/home/joern/Aktuell/HelsinkiEpigeneticcs/"
pfad_u1 <- "09Originale/"
pfad_r <- "08AnalyseProgramme/R/"
pfad_py <- "08AnalyseProgramme/Python/"
pfad_data <- "09Originale/BrePainGen-metylaatio/BREPAINGEN_raw_avgbeta/"
pfad_o0 <- "/home/joern/Aktuell/ProjectionsBiomed/"

#################################### Libraries   ########################################################################

library(readxl)
library(readr)
library(parallel)
library(ABCstats)
library(nortest)
library(outliers)
library(ComplexHeatmap)
library(cowplot)
library(nVennR)
library(dplyr)
library(ggpubr)
library(ggthemes)
library(stringr)
library(rstatix)
library(parallel)
library(Hmisc)
library(caret)
library(ggplot2)
library(ggthemes)
library(hrbrthemes)
library(mixOmics)

library(matrixStats)
library(miceRanger)


nProc <- detectCores() - 1 # 20#



#################################### Parameters   ########################################################################

seed <- 42

#################################### Functions ########################################################################

## Function to find the Tukey transformation value for a given input
findTukeyTrans <- function(x) {
  # Define the Tukey's Ladder of Powers
  TukeysLOP <- c(-3, -2, -1, -0.5, 0, 0.5, 1, 2, 3)

  # Find the interval index for the input value
  interval_index <- findInterval(x, TukeysLOP)

  # Handle the case when x is less than the minimum value in TukeysLOP
  if (interval_index == 0) {
    interval_index <- 1
  }

  # Return the corresponding Tukey transformation value
  TukeyVal <- TukeysLOP[interval_index]
  return(TukeyVal)
}


## Function to perform Tukey transformation on a vector
doTukeyTrans <- function(x, lambda) {
  # Convert lambda to character for switch statement
  lambda <- as.character(lambda)

  # Perform Tukey transformation based on lambda value
  transformed_x <- switch(lambda,
    "-3" = 1 / (x^3),
    "-2" = 1 / (x^2),
    "-1" = 1 / x,
    "-0.5" = 1 / sqrt(x),
    "0" = log10(x),
    "0.5" = sqrt(x),
    "1" = x,
    "2" = x^2,
    "3" = x^3,
    x
  )

  return(transformed_x)
}


## Core function for Box Cox transformation
doBoxCoxTrans <- function(x, lambda) {
  # Check if x is a numeric vector
  if (!is.numeric(x)) {
    stop("Input 'x' must be a numeric vector.")
  }

  # Check if lambda is a numeric value
  if (!is.numeric(lambda)) {
    stop("Input 'lambda' must be a numeric value.")
  }

  # Perform Box-Cox transformation
  x_trans <- forecast::BoxCox(x, lambda)

  return(x_trans)
}

## Function to check best transformation and to perform it
BC_transform <- function(data, BoxCoxMethod = "BC", Cls) {
  if (missing(Cls)) Cls <- rep(1, nrow(data))
  switch(BoxCoxMethod,
    "Grouped" = {
      BClambdas <- apply(data, 2, function(x) forecast::BoxCox.lambda(x))
      BCs_groups <- unlist(lapply(BClambdas, function(x) findTukeyTrans(x)))
      data_transformed <-
        data.frame(sapply(seq_along(data), function(i) {
          doTukeyTrans(x = data[, i], lambda = BCs_groups[i])
        }))
    },
    "BC" = {
      BClambdas <- apply(data, 2, function(x) forecast::BoxCox.lambda(x))
      data_transformed <-
        data.frame(sapply(seq_along(data), function(i) {
          doBoxCoxTrans(x = data[, i], lambda = BClambdas[i])
        }))
    },
    "ABCtrans" = {
      # Alternative BoxCox transformation
      # https://pubs.acs.org/doi/full/10.1021/acs.analchem.2c00503
      # https://github.com/HuanLab/ABCstats
      TableForABC <- rbind.data.frame(
        c("Group", Cls),
        cbind.data.frame(Name = names(data), t(data))
      )
      TransformedTable <-
        ABCstats::ABCtransform(TableForABC)
      BClambdas <-
        as.numeric(TransformedTable$lambda[-1])
      data_transformed <- data.frame(t(TransformedTable))
      data_transformed <- data_transformed[, 2:ncol(data_transformed)]
      data_transformed <- data_transformed[2:(nrow(data_transformed) - 1), ]
    },
    "ABCtrans_grouped" = {
      TableForABC <- rbind.data.frame(
        c("Group", Cls),
        cbind.data.frame(Name = names(data), t(data))
      )
      TransformedTable <-
        ABCstats::ABCtransform(TableForABC)
      BClambdas <-
        as.numeric(TransformedTable$lambda[-1])
      BClambdas_1 <- apply(data, 2, function(x) forecast::BoxCox.lambda(x))
      BClambdas_isNa <- which(is.na(BClambdas))
      BClambdas[BClambdas_isNa] <- BClambdas_1[BClambdas_isNa]
      BCs_groups <- unlist(lapply(BClambdas, function(x) {
        findTukeyTrans(x)
      }))
      data_transformed <-
        data.frame(sapply(seq_along(data), function(i) {
          doTukeyTrans(x = data[, i], lambda = BCs_groups[i])
        }))
    },
    "ABCtrans_BC" = {
      TableForABC <- rbind.data.frame(
        c("Group", Cls),
        cbind.data.frame(Name = names(data), t(data))
      )
      TransformedTable <-
        ABCstats::ABCtransform(TableForABC)
      BClambdas <-
        as.numeric(TransformedTable$lambda[-1])
      BClambdas_1 <- apply(data, 2, function(x) forecast::BoxCox.lambda(x))
      BClambdas_isNa <- which(is.na(BClambdas))
      BClambdas[BClambdas_isNa] <- BClambdas_1[BClambdas_isNa]
      data_transformed <-
        data.frame(sapply(seq_along(data), function(i) {
          doBoxCoxTrans(x = data[, i], lambda = BClambdas[i])
        }))
    }
  )
  data_transformed <- data.frame(lapply(data_transformed, as.numeric))
  names(data_transformed) <- names(data)
  rownames(data_transformed) <- rownames(data)
  return(list(
    data_transformed = data_transformed,
    BClambdas = BClambdas
  ))
}

## Function to iteratively remove outliers based on Grubbs test
remove_outliers_Grubb <- function(data, Outlier_p_limit = 0.01) {
  DataForOutlierRemoval <- data

  na_count_before <-
    sum(sapply(DataForOutlierRemoval, function(x) {
      sum(length(which(is.na(x))))
    }))
  na_rate_before <- (na_count_before / prod(dim(DataForOutlierRemoval))) * 100

  ParametersWithOutliersHigh <- c("foo")
  ParametersWithOutliersLow <- c("foo")
  EliminationRound <- 1

  while (length(c(ParametersWithOutliersHigh, ParametersWithOutliersLow)) > 0) {
    print(paste0("Outlier elimination round No: ", EliminationRound))
    GrubbsP <-
      apply(DataForOutlierRemoval, 2, function(x) {
        outliers::grubbs.test(x, type = 10, opposite = FALSE, two.sided = FALSE)$p.value
      })
    Maxima <-
      apply(DataForOutlierRemoval, 2, function(x) {
        (grepl("highest", outliers::grubbs.test(x, type = 10, opposite = FALSE, two.sided = FALSE)$alternative))
      })
    Minima <-
      apply(DataForOutlierRemoval, 2, function(x) {
        (grepl("lowest", outliers::grubbs.test(x, type = 10, opposite = FALSE, two.sided = FALSE)$alternative))
      })
    ParametersWithOutliersHigh <-
      intersect(names(GrubbsP[GrubbsP < Outlier_p_limit]), names(Maxima[Maxima == T]))
    ParametersWithOutliersLow <-
      intersect(names(GrubbsP[GrubbsP < Outlier_p_limit]), names(Minima[Minima == T]))

    if (length(unique(ParametersWithOutliersHigh)) > 0) {
      DataForOutlierRemoval <-
        apply(DataForOutlierRemoval, 2, function(x) {
          replace(x, x == max(x, na.rm = T), NaN)
        })
    }
    if (length(unique(ParametersWithOutliersLow)) > 0) {
      DataForOutlierRemoval <-
        apply(DataForOutlierRemoval, 2, function(x) {
          replace(x, x == min(x, na.rm = T), NaN)
        })
    }

    EliminationRound <- EliminationRound + 1
  }

  na_count_after <-
    sum(sapply(DataForOutlierRemoval, function(x) {
      sum(length(which(is.na(x))))
    }))
  na_rate_after <- (na_count_after / prod(dim(DataForOutlierRemoval))) * 100

  print(paste0("Percent outliers: ", na_rate_after - na_rate_before))
  DataOutlierRemoved <- DataForOutlierRemoval

  return(DataOutlierRemoved)
}

## Function to iteratively remove outliers based on BoxPlot method

remove_outliers_Boxplot <- function(data, coef = 1.5) {
  DataForOutlierRemoval <- data

  na_count_before <-
    sum(is.na(DataForOutlierRemoval))
  na_rate_before <- (na_count_before / prod(dim(DataForOutlierRemoval))) * 100

  remove_outlier_box <- function(x, coef) {
    which_outlier <- which(rstatix::is_outlier(x = x, coef = coef))
    x_removed <- x
    x_removed[which_outlier] <- NA
    return(x_removed)
  }

  DataOutlierRemoved <- apply(DataForOutlierRemoval, 2, function(x) remove_outlier_box(x, coef = coef))

  na_count_after <-
    sum(is.na(DataOutlierRemoved))
  na_rate_after <- (na_count_after / prod(dim(DataOutlierRemoved))) * 100


  print(paste0("Percent outliers: ", na_rate_after - na_rate_before))

  return(DataOutlierRemoved)
}

# sLog
slogForward <- function(x, m = 10) {
  ms <- as.character(m)
  absX <- abs(x)
  s <- sign(x)
  switch(ms,
    "0" = {
      Val <- log1p(absX)
    },
    "2" = {
      Val <- log2(absX + 1)
    },
    "10" = {
      Val <- log10(absX + 1)
    },
    {
      Val <- log((absX + 1), base = m)
    }
  )
  return(Val * s)
}

slogInverse <- function(sLog, m = 10) {
  ms <- as.character(m)
  s <- sign(sLog)
  switch(ms,
    "0" = {
      Val <- exp(sLog / s) - 1
    },
    "2" = {
      Val <- 2^(sLog / s) - 1
    },
    "10" = {
      Val <- 10^(sLog / s) - 1
    },
    {
      Val <- m^(sLog / s) - 1
    }
  )
  return(Val * s)
}

slog2Forward <- function(x, m = 2) {
  ms <- as.character(m)
  absX <- abs(x)
  s <- sign(x)
  switch(ms,
    "0" = {
      Val <- log1p(absX)
    },
    "2" = {
      Val <- log2(absX + 1)
    },
    "10" = {
      Val <- log10(absX + 1)
    },
    {
      Val <- log((absX + 1), base = m)
    }
  )
  return(Val * s)
}

slog2Inverse <- function(sLog, m = 2) {
  ms <- as.character(m)
  s <- sign(sLog)
  switch(ms,
    "0" = {
      Val <- exp(sLog / s) - 1
    },
    "2" = {
      Val <- 2^(sLog / s) - 1
    },
    "10" = {
      Val <- 10^(sLog / s) - 1
    },
    {
      Val <- m^(sLog / s) - 1
    }
  )
  return(Val * s)
}

# integer0
is.integer0 <- function(x) {
  is.integer(x) && length(x) == 0L
}

# https://stackoverflow.com/questions/31968549/holm-sidak-adjustment-using-r
Sidak <- function(vecP)
                  #
                  # This function corrects a vector of probabilities for multiple testing
                  # using the Bonferroni (1935) and Sidak (1967) corrections.
                  #
                  # References: Bonferroni (1935), Sidak (1967), Wright (1992).
                  #
                  # Bonferroni, C. E. 1935. Il calcolo delle assicurazioni su gruppi di teste.
                  # Pp. 13-60 in: Studi in onore del Professore Salvatore Ortu Carboni. Roma.
                  #
                  # Sidak, Z. 1967. Rectangular confidence regions for the means of multivariate
                  # normal distributions. Journal of the American Statistical Association 62:626-633.
                  #
                  # Wright, S. P. 1992. Adjusted P-values for simultaneous inference.
                  # Biometrics 48: 1005-1013.
                  #
#                  Pierre Legendre, May 2007
{
  k <- length(vecP)

  vecPB <- 0
  vecPS <- 0

  for (i in 1:k) {
    bonf <- vecP[i] * k
    if (bonf > 1) bonf <- 1
    vecPB <- c(vecPB, bonf)
    vecPS <- c(vecPS, (1 - (1 - vecP[i])^k))
  }
  #
  return(list(OriginalP = vecP, BonfP = vecPB[-1], SidakP = vecPS[-1]))
}


# Function to investigate unequal distribution of the numerical vector submitted to cABC analysis

check_distribution_before_cABC <- function(x) {
  # Check if its unequal distributed and suitable for cABC anaylsis
  x <- x[is.finite(x)]

  if (!length(x) || sum(x) <= 0) {
    stop("Need at least one finite value and a positive total.")
  }

  n <- length(x)
  total <- sum(x)
  xs <- sort(x)  # ascending order for the Gini calculation

  # Moment-based skewness and excess kurtosis
  m2 <- mean((x - mean(x))^2)

  skewness <- if (m2 > 0) {
    mean((x - mean(x))^3) / m2^(3/2)
  } else NA_real_

  excess_kurtosis <- if (m2 > 0) {
    mean((x - mean(x))^4) / m2^2 - 3
  } else NA_real_

  # Gini coefficient: 0 indicates equal contributions; larger values indicate
  # greater concentration
  gini <- sum((2 * seq_len(n) - n - 1) * xs) / (n * total)

  # Fraction of total absolute effect contributed by the largest p fraction
  top_share <- function(p) {
    k <- ceiling(p * n)
    sum(sort(x, decreasing = TRUE)[seq_len(k)]) / total
  }

  report_stats <- data.frame(
    n_sites = n,
    total_absolute_effect = total,
    skewness = skewness,
    excess_kurtosis = excess_kurtosis,
    gini = gini,
    top_10_percent_share = top_share(0.10),
    top_20_percent_share = top_share(0.20)
  )

  print(report_stats, digits = 3)

}
