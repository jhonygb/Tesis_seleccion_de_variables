library(latentcor)
library(rvinecopulib)
library(VineCopula)
library(TSP)
library(parallel)
library(glmnet)
library(foreach)
library(knockoff)
library(doParallel)
#library(seqknockoff)
library(dplyr)
library(ncvreg)
library(leaps)

save_results <- function(results,
                         file = "results_all_methods.csv") {
  
  if (file.exists(file)) {
    old <- read.csv(file)
    results <- rbind(old, results)
  }
  
  write.csv(results, file, row.names = FALSE)
}

#### Simulations  #####

# Number of simulations
n_sim <- 100

# Vector with several ordinal proportion values
vec_prop_ord <- c(0.1, 0.2, 0.3, 0.4, 0.5)


# Number of covariables and sample size
p <- 100
n <- 300

# Correlation matrix
rho <- 0.8 # AR1 Correlation
corMat <- round(toeplitz(rho^(0:(p-1))), 10)

# Extracting the lower triangular part of the matrix that will be used in
# the gen_data() function from latencor package
lowerpart <- lower.tri(corMat)
rhos <- corMat[lowerpart] 

# Sparsity of the non-null variables (proportion of non-nulls)
sp <- 0.2 

# Amplitude and coefficients
amplitude <- 10
beta_factor <- amplitude / sqrt(n)

# X column names
X_column_names <- sapply(1:p, function(number) paste0("X", number))

# Beta column names
beta_column_names <- sapply(1:p, function(number) paste0("Beta", number))

# Column names for the simulated data
df_column_names <- c("Ordinals_Proportion", "Iteration", "y", X_column_names)
df_column_names_betas <- c("Ordinals_Proportion", "Iteration", beta_column_names)

# Creating empty lists to store the simulations
ls_simulations <- list()
ls_simulations_betas <- list()

# Setting a seed for reproducibility
set.seed(123)

create_sparse_coefficients <- function(p,
                                       sparsity = 0.5,
                                       coeff_size = 1,
                                       coeff_dist = NULL,
                                       sign_prob = 0.5,
                                       iid_signs = TRUE,
                                       corr_signals = FALSE) {
  
  
  # A certain percentage of coefficients are nonzero
  num_nonzero <- floor(sparsity * p)
  if (corr_signals) {
    nonnull_start <- sample(0:(p - num_nonzero), 1)
    beta <- rep(0, p)
    beta[nonnull_start:(nonnull_start + num_nonzero - 1)] <- coeff_size
  } 
  else {
    beta <- c(rep(coeff_size, num_nonzero), rep(0, p - num_nonzero))
    beta <- sample(beta)
  }
  
  beta_nonzeros <- beta != 0
  num_nonzero <- sum(beta_nonzeros)
  
  # Now draw random signs
  if (iid_signs) {
    signs <- 1 - 2 * rbinom(p, 1, sign_prob)
    beta <- beta * signs
  } else {
    num_pos <- floor(num_nonzero * sign_prob)
    signs <- c(rep(1, num_pos), rep(-1, num_nonzero - num_pos))
    signs <- sample(signs)
    beta[beta_nonzeros] <- beta[beta_nonzeros] * signs
  }
  
  # Possibly change the absolute values of beta
  if (!is.null(coeff_dist)) {
    if (tolower(coeff_dist) == "normal") {
      beta <- (sqrt(coeff_size) * rnorm(p)) * beta_nonzeros
    } else if (tolower(coeff_dist) == "uniform") {
      beta <- beta * runif(p) / 2 + beta / 2
    }  else if (tolower(coeff_dist) == "none") {
      # Do nothing
    } else {
      stop("coeff_dist (", coeff_dist, ") must be 'none', 'normal', or 'uniform'")
    }
  }
  
  return(beta)
}

for (prop_ord in vec_prop_ord) {
  for (i in 1:n_sim) {
    
    # Number of ordinal and continuous variables
    p_dis <- round(p * prop_ord)
    p_con <- p - p_dis
    
    # Variable types for simulations
    ord <- rep("bin", p_dis)
    con <- rep("con", p_con)
    types <- sample(c(ord, con))
    
    # Mixed data type simulation: gen_data() function from latencor package
    X_mixed <- gen_data(n = n, types = types, 
                        rhos = rhos, copulas = "no", 
                        XP = NULL, showplot = FALSE)$X
    colnames(X_mixed) <- X_column_names
    
    # Creating random sparse coefficients with uniform distribution Unif(coeff_size/2, coeff_size)
    beta <- create_sparse_coefficients(p = p, sparsity = sp, 
                                       sign_prob = 0.5, # probability of positive nonzero coefficient
                                       coeff_size = beta_factor, 
                                       coeff_dist = 'uniform')
    
    matrix_beta <- matrix(beta, nrow = 1, ncol = p)
    colnames(matrix_beta) <- beta_column_names
    
    # Response variable
    y <- X_mixed %*% beta + rnorm(n)
    
    # Data frame with the information of this iteration
    data <- data.frame(Ordinals_Proportion = rep(prop_ord, n), Iteration = rep(i, n), y = y, X_mixed)
    data_betas <- data.frame(Ordinals_Proportion = prop_ord, Iteration = i, matrix_beta)
    
    # Store each simulation as elements in the lists
    ls_simulations[[length(ls_simulations) + 1]] <- data
    ls_simulations_betas[[length(ls_simulations_betas) + 1]] <- data_betas
  }  
}


stable_lasso_glmnet <- function(X, y, lasso_family, M_lasso = 10, n_folds = 5, random_cv=TRUE){
  
  if (is.null(X)) {
    stop("Argument X is missing")  
  }
  if (is.null(y)) {
    stop("Argument y is missing")  
  }
  if (is.null( lasso_family )) {
    stop("Argument lasso_family is missing")  
  }
  
  y_vec <- as.vector(y)
  X_matrix <- as.matrix(X)
  
  #Stabilizing the lasso against CV (Roberts and Nowak, 2014)
  lambdas <- rep(0,M_lasso)
  
  #Random assignation of the folds in the Cross-validation
  if(random_cv==TRUE){
    time_cv <- system.time(  
      lambdas <- foreach(i = 1:M_lasso, .combine=c,.packages=c("glmnet")) %dopar% {
        set.seed(NULL)
        cvfit <- cv.glmnet(X_matrix, y_vec, alpha=1, family = lasso_family, nfolds = n_folds, standardize = TRUE)
        cvfit$lambda.min
      }
    )
  }
  #Non-random assignation of the folds in the Cross-validation
  else{
    time_cv <- system.time(  
      lambdas <- foreach(i = 1:M_lasso, .combine=c,.packages=c("glmnet")) %dopar% {
        set.seed(i)
        cvfit <- cv.glmnet(X_matrix, y_vec, alpha=1, family = lasso_family, nfolds = n_folds, standardize = TRUE)
        cvfit$lambda.min
      }
    )
  }
  
  #Selecting the median of the lambdas distribution
  lambda50 <- as.numeric(quantile(lambdas,probs=0.5))
  fit_coef <- coef(glmnet(X_matrix, y_vec, alpha = 1, lambda = lambda50, family = lasso_family, standardize = TRUE))
  
  fit_coef_vec <- as.vector(fit_coef)
  fit_coef_vec <- fit_coef_vec[-1] 
  
  return(fit_coef_vec)
}



#### Lasso  ####

n_cores <- detectCores() - 1 # Parallel computing
cl <- makeCluster(n_cores)
registerDoParallel(cl) # Registering a parallel backend for doParallel
lasso_family <- 'gaussian'
M_lasso <- 10
random_cv <- FALSE
n_folds <- 5 # Number of folds for Lasso CV

# Number of simulations to iterate through
n_simulations <- length(ls_simulations)

# Data frame to store the power and FDP of the procedure
df_results <- data.frame(matrix(ncol = 4, nrow = 0))
df_column_names_results <- c("Ordinals_Proportion", "Iteration", "Power", "FDP")
colnames(df_results) <- df_column_names_results

start_time <- Sys.time()

for (idx in 1:n_simulations) {
  
  # Extracting the data frame from the list
  df_sim <- ls_simulations[[idx]]
  df_beta_sim <- ls_simulations_betas[[idx]]
  
  # Ordinal proportion and iteration
  value <- unique(df_sim$Ordinals_Proportion)
  iteration <- unique(df_sim$Iteration)
  
  # Getting X, y, and beta for each simulation
  X <- as.matrix(df_sim[, 4:ncol(df_sim)])  # From column 4th to the final column
  y <- as.numeric(df_sim[, 3])              # Third column is y
  beta <- as.numeric(df_beta_sim[, 3:ncol(df_beta_sim)])  # From column 3rd to the final column for betas
  
  #Estimated lasso coefficients for X
  Z <- stable_lasso_glmnet(X=X, y=y, lasso_family=lasso_family,  
                           M_lasso=M_lasso, n_folds=n_folds, 
                           random_cv=random_cv)
  
  # Vector of integers that indicates the selected non-nulls position 
  just_rejections_lasso <- which(abs(Z)>0)
  just_rejections <- sort(just_rejections_lasso)
  print(paste0("The number of selected variables is: ", length(just_rejections)))
  
  # Vector that indicates the rejections considering all the variables (0 null, 1 non-null)
  rejections <- rep(0, ncol(X))
  rejections[just_rejections] <- 1
  
  # Power and FDP
  Power <- round(100 * sum(rejections * (beta != 0)) / sum(beta != 0), 2)
  FDP <- round(100 * sum(rejections * (beta == 0)) / max(1, sum(rejections)), 2)
  cat(sprintf("The procedure POWER is %.2f%% with an FDP of %.2f%%\n", Power, FDP))
  
  # Data frame with the information of this iteration
  data <- data.frame(Ordinals_Proportion = value, Iteration = iteration, Power = Power, FDP = FDP)
  
  # Merging the dataframes by stacking rows
  df_results <- rbind(df_results, data)
  
  cat(sprintf("The iteration is %d with proportion value of %.2f \n", iteration, value))
}


end_time <- Sys.time()

stopCluster(cl) # Stopping cluster

print("Time for running all the procedure for the simulations:")
lasso_time <- end_time - start_time
print(lasso_time)

df_lasso_results <- df_results


#Exporting the results to csv file
#write.csv(df_lasso_results, file = "df_lasso_results_Gaussian_X.csv", row.names = FALSE)

results_lasso <- df_lasso_results %>% group_by(Ordinals_Proportion) %>%
  summarise(meanPower = mean(Power),meanFDP = mean(FDP) )

# Metadatos
results_lasso$Method   <- "Lasso"
results_lasso$p        <- p     # 100
results_lasso$n        <- n     #300
results_lasso$rho      <- rho   # 0.8
results_lasso$sparsity <- sp    # 0.2

save_results(results_lasso)

View(results_lasso)

#### Forward selection - implementación y evaluación ####

# Función que realiza forward selection usando regsubsets y elige variables según AIC o BIC
forward_selection_isL <- function(X, y, criterion = c("AIC", "BIC")) {
  criterion <- match.arg(criterion)   # valida argumento
  
  # Convertir a data.frame (necesario para formulas y regsubsets)
  df <- data.frame(y = y, X)
  
  # Construir fórmula completa "y ~ X1 + X2 + ... + Xp"
  full_formula <- as.formula(paste0("y ~ ", paste(colnames(X), collapse = " + ")))
  p <- ncol(X)
  
  # Ajustar la secuencia de modelos por forward stepwise (regsubsets)
  regfit_fwd <- regsubsets(full_formula, data = df, method = "forward", nvmax = p)
  reg_summary <- summary(regfit_fwd)
  # reg_summary$which es una matriz booleana: filas = modelos de tamaño 1..p, 
  # columnas = "(Intercept)", "X1", "X2", ..., "Xp"
  
  # Para cada tamaño k (1..p) ajustamos un lm con las variables que regsubsets propone
  n <- nrow(df)
  AIC_values <- rep(NA, p)
  BIC_values <- rep(NA, p)
  
  for (k in 1:p) {
    # extraer nombres de variables incluidas en el modelo de tamaño k
    # reg_summary$which[k, ] es un vector lógico; quitamos "(Intercept)"
    vars_in_model <- colnames(reg_summary$which)[which(reg_summary$which[k, ])]
    vars_in_model <- setdiff(vars_in_model, "(Intercept)")
    
    if (length(vars_in_model) == 0) {
      # si no hay variables (caso raro en k=0), seguimos
      next
    }
    # construir fórmula para tamaño k
    form_k <- as.formula(paste0("y ~ ", paste(vars_in_model, collapse = " + ")))
    fit_k <- lm(form_k, data = df)
    
    # almacenar AIC y BIC
    AIC_values[k] <- AIC(fit_k)
    BIC_values[k] <- BIC(fit_k)
  }
  
  # elegir el mejor k según criterio
  if (criterion == "AIC") {
    best_k <- which.min(AIC_values)
  } else {
    best_k <- which.min(BIC_values)
  }
  
  # obtener nombres de variables seleccionadas para best_k
  selected_vars <- colnames(reg_summary$which)[which(reg_summary$which[best_k, ])]
  selected_vars <- setdiff(selected_vars, "(Intercept)")
  
  if (length(selected_vars) == 0) {
    return(integer(0))
  } else {
    return(match(selected_vars, colnames(X))) # devolver índices respecto a X
  }
}

# --- Evaluación sobre todas las simulaciones ---

df_results_forward_ISL_AIC <- data.frame(matrix(ncol = 4, nrow = 0))
df_results_forward_ISL_BIC <- data.frame(matrix(ncol = 4, nrow = 0))
colnames(df_results_forward_ISL_AIC) <- c("Ordinals_Proportion", "Iteration", "Power", "FDP")
colnames(df_results_forward_ISL_BIC) <- c("Ordinals_Proportion", "Iteration", "Power", "FDP")

start_time_forward_ISL <- Sys.time()

n_simulations <- length(ls_simulations)  # número de simulaciones ya creadas

for (idx in 1:n_simulations) {
  df_sim <- ls_simulations[[idx]]           # data.frame n x (3+p)
  df_beta_sim <- ls_simulations_betas[[idx]]# data.frame 1 x (2+p)
  
  value <- unique(df_sim$Ordinals_Proportion)
  iteration <- unique(df_sim$Iteration)
  
  X <- as.matrix(df_sim[, 4:ncol(df_sim)])          # n x p
  y <- as.numeric(df_sim[, 3])                      # n
  beta <- as.numeric(df_beta_sim[, 3:ncol(df_beta_sim)])  # p
  
  # Forward - AIC
  sel_AIC <- forward_selection_isL(X, y, criterion = "AIC")
  rejections_AIC <- rep(0, ncol(X))
  if (length(sel_AIC) > 0) rejections_AIC[sel_AIC] <- 1
  Power_AIC <- round(100 * sum(rejections_AIC * (beta != 0)) / sum(beta != 0), 2)
  FDP_AIC   <- round(100 * sum(rejections_AIC * (beta == 0)) / max(1, sum(rejections_AIC)), 2)
  df_results_forward_ISL_AIC <- rbind(df_results_forward_ISL_AIC,
                                      data.frame(Ordinals_Proportion = value,
                                                 Iteration = iteration,
                                                 Power = Power_AIC,
                                                 FDP = FDP_AIC))
  
  # Forward - BIC
  sel_BIC <- forward_selection_isL(X, y, criterion = "BIC")
  rejections_BIC <- rep(0, ncol(X))
  if (length(sel_BIC) > 0) rejections_BIC[sel_BIC] <- 1
  Power_BIC <- round(100 * sum(rejections_BIC * (beta != 0)) / sum(beta != 0), 2)
  FDP_BIC   <- round(100 * sum(rejections_BIC * (beta == 0)) / max(1, sum(rejections_BIC)), 2)
  df_results_forward_ISL_BIC <- rbind(df_results_forward_ISL_BIC,
                                      data.frame(Ordinals_Proportion = value,
                                                 Iteration = iteration,
                                                 Power = Power_BIC,
                                                 FDP = FDP_BIC))
  
  cat(sprintf("Forward ISL: iteration %d, proportion value %.2f\n", iteration, value))
}

end_time_forward_ISL <- Sys.time()
print(end_time_forward_ISL - start_time_forward_ISL)

# Resúmenes por proporción
results_forward_ISL_AIC <- df_results_forward_ISL_AIC %>%
  group_by(Ordinals_Proportion) %>%
  summarise(meanPower = mean(Power), meanFDP = mean(FDP))

results_forward_ISL_BIC <- df_results_forward_ISL_BIC %>%
  group_by(Ordinals_Proportion) %>%
  summarise(meanPower = mean(Power), meanFDP = mean(FDP))

# Metadatos
results_forward_ISL_AIC$Method   <- "forward_ISL_AIC"
results_forward_ISL_AIC$p        <- p      # 100
results_forward_ISL_AIC$n        <- n      # 300
results_forward_ISL_AIC$rho      <- rho    # 0.8
results_forward_ISL_AIC$sparsity <- sp     # 0.2

save_results(results_forward_ISL_AIC)

# Metadatos
results_forward_ISL_BIC$Method   <- "forward_ISL_BIC"
results_forward_ISL_BIC$p        <- p      # 100
results_forward_ISL_BIC$n        <- n      # 300
results_forward_ISL_BIC$rho      <- rho    # 0.8
results_forward_ISL_BIC$sparsity <- sp     # 0.2

save_results(results_forward_ISL_BIC)

View(results_forward_ISL_AIC)
View(results_forward_ISL_BIC)

#### Backward selection - implementación ####

# Función que realiza backward selection usando regsubsets y elige variables según AIC o BIC
backward_selection_isL <- function(X, y, criterion = c("AIC", "BIC")) {
  criterion <- match.arg(criterion)   # valida argumento
  
  # Convertir a data.frame
  df <- data.frame(y = y, X)
  
  # Construir fórmula completa "y ~ X1 + X2 + ... + Xp"
  full_formula <- as.formula(paste0("y ~ ", paste(colnames(X), collapse = " + ")))
  p <- ncol(X)
  
  # Ajustar la secuencia de modelos por backward stepwise (regsubsets)
  # Nota: backward asume que el "full model" tiene todas las variables; regsubsets construye
  # la secuencia de modelos removiendo variables paso a paso y nos entrega el mejor por tamaño.
  regfit_bwd <- regsubsets(full_formula, data = df, method = "backward", nvmax = p)
  reg_summary <- summary(regfit_bwd)
  # reg_summary$which es una matriz booleana: filas = modelos de tamaño 1..p, 
  # columnas = "(Intercept)", "X1", "X2", ..., "Xp"
  
  # Para cada tamaño k (1..p) ajustamos un lm con las variables que regsubsets propone
  AIC_values <- rep(NA, p)
  BIC_values <- rep(NA, p)
  
  for (k in 1:p) {
    # extraer nombres de variables incluidas en el modelo de tamaño k
    vars_in_model <- colnames(reg_summary$which)[which(reg_summary$which[k, ])]
    vars_in_model <- setdiff(vars_in_model, "(Intercept)")
    
    if (length(vars_in_model) == 0) {
      next
    }
    # construir fórmula para tamaño k
    form_k <- as.formula(paste0("y ~ ", paste(vars_in_model, collapse = " + ")))
    fit_k <- lm(form_k, data = df)
    
    # almacenar AIC y BIC
    AIC_values[k] <- AIC(fit_k)
    BIC_values[k] <- BIC(fit_k)
  }
  
  # elegir el mejor k según criterio
  if (criterion == "AIC") {
    best_k <- which.min(AIC_values)
  } else {
    best_k <- which.min(BIC_values)
  }
  
  # obtener nombres de variables seleccionadas para best_k
  selected_vars <- colnames(reg_summary$which)[which(reg_summary$which[best_k, ])]
  selected_vars <- setdiff(selected_vars, "(Intercept)")
  
  if (length(selected_vars) == 0) {
    return(integer(0))
  } else {
    return(match(selected_vars, colnames(X))) # devolver índices respecto a X
  }
}

# --- Evaluación sobre todas las simulaciones---

df_results_backward_ISL_AIC <- data.frame(matrix(ncol = 4, nrow = 0))
df_results_backward_ISL_BIC <- data.frame(matrix(ncol = 4, nrow = 0))
colnames(df_results_backward_ISL_AIC) <- c("Ordinals_Proportion", "Iteration", "Power", "FDP")
colnames(df_results_backward_ISL_BIC) <- c("Ordinals_Proportion", "Iteration", "Power", "FDP")

start_time_backward_ISL <- Sys.time()

n_simulations <- length(ls_simulations)  # número de simulaciones ya creadas

for (idx in 1:n_simulations) {
  df_sim <- ls_simulations[[idx]]           # data.frame n x (3+p)
  df_beta_sim <- ls_simulations_betas[[idx]]# data.frame 1 x (2+p)
  
  value <- unique(df_sim$Ordinals_Proportion)
  iteration <- unique(df_sim$Iteration)
  
  X <- as.matrix(df_sim[, 4:ncol(df_sim)])          # n x p
  y <- as.numeric(df_sim[, 3])                      # n
  beta <- as.numeric(df_beta_sim[, 3:ncol(df_beta_sim)])  # p
  
  # Backward - AIC
  sel_AIC_bwd <- backward_selection_isL(X, y, criterion = "AIC")
  rejections_AIC_bwd <- rep(0, ncol(X))
  if (length(sel_AIC_bwd) > 0) rejections_AIC_bwd[sel_AIC_bwd] <- 1
  Power_AIC_bwd <- round(100 * sum(rejections_AIC_bwd * (beta != 0)) / sum(beta != 0), 2)
  FDP_AIC_bwd   <- round(100 * sum(rejections_AIC_bwd * (beta == 0)) / max(1, sum(rejections_AIC_bwd)), 2)
  df_results_backward_ISL_AIC <- rbind(df_results_backward_ISL_AIC,
                                       data.frame(Ordinals_Proportion = value,
                                                  Iteration = iteration,
                                                  Power = Power_AIC_bwd,
                                                  FDP = FDP_AIC_bwd))
  
  # Backward - BIC
  sel_BIC_bwd <- backward_selection_isL(X, y, criterion = "BIC")
  rejections_BIC_bwd <- rep(0, ncol(X))
  if (length(sel_BIC_bwd) > 0) rejections_BIC_bwd[sel_BIC_bwd] <- 1
  Power_BIC_bwd <- round(100 * sum(rejections_BIC_bwd * (beta != 0)) / sum(beta != 0), 2)
  FDP_BIC_bwd   <- round(100 * sum(rejections_BIC_bwd * (beta == 0)) / max(1, sum(rejections_BIC_bwd)), 2)
  df_results_backward_ISL_BIC <- rbind(df_results_backward_ISL_BIC,
                                       data.frame(Ordinals_Proportion = value,
                                                  Iteration = iteration,
                                                  Power = Power_BIC_bwd,
                                                  FDP = FDP_BIC_bwd))
  
  cat(sprintf("Backward ISL: iteration %d, proportion value %.2f\n", iteration, value))
}

end_time_backward_ISL <- Sys.time()
print(end_time_backward_ISL - start_time_backward_ISL)

# Resúmenes por proporción de ordinales
results_backward_ISL_AIC <- df_results_backward_ISL_AIC %>%
  group_by(Ordinals_Proportion) %>%
  summarise(meanPower = mean(Power), meanFDP = mean(FDP))

results_backward_ISL_BIC <- df_results_backward_ISL_BIC %>%
  group_by(Ordinals_Proportion) %>%
  summarise(meanPower = mean(Power), meanFDP = mean(FDP))


# Metadatos
results_backward_ISL_AIC$Method   <- "backward_ISL_AIC"
results_backward_ISL_AIC$p        <- p      # 100
results_backward_ISL_AIC$n        <- n      # 300
results_backward_ISL_AIC$rho      <- rho    # 0.8
results_backward_ISL_AIC$sparsity <- sp     # 0.2

save_results(results_backward_ISL_AIC)

# Metadatos
results_backward_ISL_BIC$Method   <- "backward_ISL_BIC"
results_backward_ISL_BIC$p        <- p      # 100
results_backward_ISL_BIC$n        <- n      # 300
results_backward_ISL_BIC$rho      <- rho    # 0.8
results_backward_ISL_BIC$sparsity <- sp     # 0.2

save_results(results_backward_ISL_BIC)

View(results_backward_ISL_AIC)
View(results_backward_ISL_BIC)


####### Forward selection R2 AJUSTADO -implementación ######
forward_selection_R2 <- function(X, y) {
  
  # Convertir a data.frame
  df <- data.frame(y = y, X)
  
  # formula completa
  full_formula <- as.formula(
    paste0("y ~ ", paste(colnames(X), collapse = " + "))
  )
  
  p <- ncol(X)
  
  # Forward stepwise
  regfit_fwd <- regsubsets(full_formula, data = df,
                           method = "forward",
                           nvmax = p)
  
  reg_summary <- summary(regfit_fwd)
  
  # Extraer R2 ajustado
  adjr2_values <- reg_summary$adjr2
  
  # Mejor modelo
  best_k <- which.max(adjr2_values)
  
  # Variables seleccionadas
  selected_vars <- colnames(reg_summary$which)[which(reg_summary$which[best_k, ])]
  selected_vars <- setdiff(selected_vars, "(Intercept)")
  
  if (length(selected_vars) == 0) {
    return(integer(0))
  } else {
    return(match(selected_vars, colnames(X)))
  }
}

#### Forward selection evaluacion - Adjusted R2 ####

df_results_forward_ISL_R2 <- data.frame(matrix(ncol = 4, nrow = 0))
colnames(df_results_forward_ISL_R2) <- c("Ordinals_Proportion", "Iteration", "Power", "FDP")

start_time_forward_ISL_R2 <- Sys.time()

n_simulations <- length(ls_simulations)

for (idx in 1:n_simulations) {
  
  df_sim <- ls_simulations[[idx]]
  df_beta_sim <- ls_simulations_betas[[idx]]
  
  value <- unique(df_sim$Ordinals_Proportion)
  iteration <- unique(df_sim$Iteration)
  
  X <- as.matrix(df_sim[, 4:ncol(df_sim)])
  y <- as.numeric(df_sim[, 3])
  beta <- as.numeric(df_beta_sim[, 3:ncol(df_beta_sim)])
  
  # forward - R2 ajustado
  sel_R2 <- forward_selection_R2(X, y)
  
  rejections_R2 <- rep(0, ncol(X))
  if (length(sel_R2) > 0) rejections_R2[sel_R2] <- 1
  
  Power <- round(100 * sum(rejections_R2 * (beta != 0)) / sum(beta != 0), 2)
  FDP   <- round(100 * sum(rejections_R2 * (beta == 0)) / max(1, sum(rejections_R2)), 2)
  
  df_results_forward_ISL_R2 <- rbind(df_results_forward_ISL_R2,
                                     data.frame(Ordinals_Proportion = value,
                                                Iteration = iteration,
                                                Power = Power,
                                                FDP = FDP))
  
  cat(sprintf("Forward ISL R2: iteration %d, proportion %.2f\n", iteration, value))
}

end_time_forward_ISL_R2 <- Sys.time()
print(end_time_forward_ISL_R2 - start_time_forward_ISL_R2)

results_forward_ISL_R2 <- df_results_forward_ISL_R2 %>%
  group_by(Ordinals_Proportion) %>%
  summarise(meanPower = mean(Power),
            meanFDP   = mean(FDP))

# Metadatos
results_forward_ISL_R2$Method   <- "forward_ISL_R2"
results_forward_ISL_R2$p        <- p
results_forward_ISL_R2$n        <- n
results_forward_ISL_R2$rho      <- rho
results_forward_ISL_R2$sparsity <- sp

save_results(results_forward_ISL_R2)

View(results_forward_ISL_R2)

#####Backward con R2 AJUSTADO - IMPLEMENTACION#######

backward_selection_R2 <- function(X, y) {
  
  df <- data.frame(y = y, X)
  
  full_formula <- as.formula(
    paste0("y ~ ", paste(colnames(X), collapse = " + "))
  )
  
  p <- ncol(X)
  
  regfit_bwd <- regsubsets(full_formula, data = df,
                           method = "backward",
                           nvmax = p)
  
  reg_summary <- summary(regfit_bwd)
  
  adjr2_values <- reg_summary$adjr2
  
  best_k <- which.max(adjr2_values)
  
  selected_vars <- colnames(reg_summary$which)[which(reg_summary$which[best_k, ])]
  selected_vars <- setdiff(selected_vars, "(Intercept)")
  
  if (length(selected_vars) == 0) {
    return(integer(0))
  } else {
    return(match(selected_vars, colnames(X)))
  }
}

### backward con R2 AJUSTADO - EVALUACION####

df_results_backward_ISL_R2 <- data.frame(matrix(ncol = 4, nrow = 0))
colnames(df_results_backward_ISL_R2) <- c("Ordinals_Proportion", "Iteration", "Power", "FDP")

start_time_backward_ISL_R2 <- Sys.time()

n_simulations <- length(ls_simulations)

for (idx in 1:n_simulations) {
  
  df_sim <- ls_simulations[[idx]]
  df_beta_sim <- ls_simulations_betas[[idx]]
  
  value <- unique(df_sim$Ordinals_Proportion)
  iteration <- unique(df_sim$Iteration)
  
  X <- as.matrix(df_sim[, 4:ncol(df_sim)])
  y <- as.numeric(df_sim[, 3])
  beta <- as.numeric(df_beta_sim[, 3:ncol(df_beta_sim)])
  
  # backward - R2 ajustado
  sel_R2 <- backward_selection_R2(X, y)
  
  rejections_R2 <- rep(0, ncol(X))
  if (length(sel_R2) > 0) rejections_R2[sel_R2] <- 1
  
  Power <- round(100 * sum(rejections_R2 * (beta != 0)) / sum(beta != 0), 2)
  FDP   <- round(100 * sum(rejections_R2 * (beta == 0)) / max(1, sum(rejections_R2)), 2)
  
  df_results_backward_ISL_R2 <- rbind(df_results_backward_ISL_R2,
                                     data.frame(Ordinals_Proportion = value,
                                                Iteration = iteration,
                                                Power = Power,
                                                FDP = FDP))
  
  cat(sprintf("Backward ISL R2: iteration %d, proportion %.2f\n", iteration, value))
}

end_time_backward_ISL_R2 <- Sys.time()
print(end_time_backward_ISL_R2 - start_time_backward_ISL_R2)

results_backward_ISL_R2 <- df_results_backward_ISL_R2 %>%
  group_by(Ordinals_Proportion) %>%
  summarise(meanPower = mean(Power),
            meanFDP   = mean(FDP))

# Metadatos
results_backward_ISL_R2$Method   <- "backward_ISL_R2"
results_backward_ISL_R2$p        <- p
results_backward_ISL_R2$n        <- n
results_backward_ISL_R2$rho      <- rho
results_backward_ISL_R2$sparsity <- sp

save_results(results_backward_ISL_R2)

View(results_backward_ISL_R2)


#### P-values  ####


# Función que ajusta el modelo completo y selecciona variables según un umbral.
pvalue_selection <- function(X, y, alpha = 0.05) {
  
  # convertir a data.frame
  df <- data.frame(y = y, X)
  
  # fórmula completa
  full_formula <- as.formula(
    paste0("y ~ ", paste(colnames(X), collapse = " + "))
  )
  
  # ajustar modelo lineal
  fit <- lm(full_formula, data = df)
  summary_fit <- summary(fit)
  
  # Obtenemos p-values excluyendo al intercept
  pvals <- coef(summary_fit)[-1, 4]
  
  # posiciones seleccionadas según alfa
  selected <- which(pvals < alpha)
  
  return(selected)
}


#### Evaluación P-values ####

df_results_pvalues <- data.frame(matrix(ncol = 4, nrow = 0))
colnames(df_results_pvalues) <- c("Ordinals_Proportion", "Iteration", "Power", "FDP")

start_time_pvalues <- Sys.time()

alpha <- 0.05
n_simulations <- length(ls_simulations)

for (idx in 1:n_simulations) {
  
  # Obtener datos simulados
  df_sim <- ls_simulations[[idx]]
  df_beta_sim <- ls_simulations_betas[[idx]]
  
  value <- unique(df_sim$Ordinals_Proportion)
  iteration <- unique(df_sim$Iteration)
  
  X <- as.matrix(df_sim[, 4:ncol(df_sim)])
  y <- as.numeric(df_sim[, 3])
  beta <- as.numeric(df_beta_sim[, 3:ncol(df_beta_sim)])
  
  # selección via p-values
  sel_pvals <- pvalue_selection(X, y, alpha)
  
  # Vector de rejections
  rejections <- rep(0, ncol(X))
  if (length(sel_pvals) > 0) rejections[sel_pvals] <- 1
  
  # Power y FDP
  Power <- round(100 * sum(rejections * (beta != 0)) / sum(beta != 0), 2)
  FDP   <- round(100 * sum(rejections * (beta == 0)) / max(1, sum(rejections)), 2)
  
  df_results_pvalues <- rbind(
    df_results_pvalues,
    data.frame(Ordinals_Proportion = value,
               Iteration = iteration,
               Power = Power,
               FDP = FDP)
  )
  
  cat(sprintf("P-values: iteration %d, proportion value %.2f\n",
              iteration, value))
}

end_time_pvalues <- Sys.time()
print(end_time_pvalues - start_time_pvalues)

# Resumen por proporción ordinal
results_pvalues <- df_results_pvalues %>%
  group_by(Ordinals_Proportion) %>%
  summarise(meanPower = mean(Power),
            meanFDP   = mean(FDP))

# Metadatos
results_pvalues$Method   <- "pvalues"
results_pvalues$p        <- p
results_pvalues$n        <- n
results_pvalues$rho      <- rho
results_pvalues$sparsity <- sp

save_results(results_pvalues)


View(results_pvalues)


#### Bonferroni ####


bonferroni_selection <- function(X, y, alpha = 0.05) {
  
  # 1. Convertir X y y a un data frame
  df <- data.frame(y = y, X)
  
  # 2. Crear la fórmula: y ~ x1 + x2 + ... + xp
  full_formula <- as.formula(
    paste0("y ~ ", paste(colnames(X), collapse = " + "))
  )
  
  # 3. Ajustar el modelo lineal completo
  fit <- lm(full_formula, data = df)
  
  # 4. Guardar el resumen (coeficientes, errores, p-values)
  summary_fit <- summary(fit)
  
  # 5. Extraer los p-values EXCLUYENDO el intercepto
  pvals <- coef(summary_fit)[-1, 4]
  
  # 6. Número de hipótesis (número de variables)
  t <- length(pvals)
  
  # 7. Nivel Bonferroni:
  alpha_bonf <- alpha / t
  
  # 8. Variables seleccionadas: p_j < alpha/t
  selected <- which(pvals < alpha_bonf)
  
  return(selected)
}

### Evaluación Bonferroni ###

df_results_bonferroni <- data.frame(matrix(ncol = 4, nrow = 0))
colnames(df_results_bonferroni) <- c("Ordinals_Proportion", "Iteration", "Power", "FDP")

start_time_bonferroni <- Sys.time()

n_simulations <- length(ls_simulations)

for (idx in 1:n_simulations) {
  
  df_sim <- ls_simulations[[idx]]
  df_beta_sim <- ls_simulations_betas[[idx]]
  
  value <- unique(df_sim$Ordinals_Proportion)
  iteration <- unique(df_sim$Iteration)
  
  X <- as.matrix(df_sim[, 4:ncol(df_sim)])
  y <- as.numeric(df_sim[, 3])
  beta <- as.numeric(df_beta_sim[, 3:ncol(df_beta_sim)])
  
  # Seleccion Bonferroni
  sel_bonf <- bonferroni_selection(X, y, alpha = 0.05)
  
  rejections <- rep(0, ncol(X))
  if (length(sel_bonf) > 0) rejections[sel_bonf] <- 1
  
  Power <- round(100 * sum(rejections * (beta != 0)) / sum(beta != 0), 2)
  FDP   <- round(100 * sum(rejections * (beta == 0)) / max(1, sum(rejections)), 2)
  
  df_results_bonferroni <- rbind(
    df_results_bonferroni,
    data.frame(Ordinals_Proportion = value,
               Iteration = iteration,
               Power = Power,
               FDP = FDP)
  )
  
  cat(sprintf("Bonferroni: iteration %d, proportion value %.2f\n",
              iteration, value))
}

end_time_bonferroni <- Sys.time()
print(end_time_bonferroni - start_time_bonferroni)

# Resumen por proporción
results_bonferroni <- df_results_bonferroni %>%
  group_by(Ordinals_Proportion) %>%
  summarise(meanPower = mean(Power),
            meanFDP   = mean(FDP))

# Metadatos
results_bonferroni$Method   <- "Bonferroni"
results_bonferroni$p        <- p    # 100
results_bonferroni$n        <- n    # 300
results_bonferroni$rho      <- rho  # 0.8
results_bonferroni$sparsity <- sp   # 0.2

save_results(results_bonferroni)

View(results_bonferroni)

### Benjamini-Hochberg (BH) usando p.adjust ####


BH_selection_padjust <- function(X, y, alpha = 0.05) {
  
  # Construir data frame
  df <- data.frame(y = y, X)
  
  # Fórmula completa
  full_formula <- as.formula(
    paste0("y ~ ", paste(colnames(X), collapse = " + "))
  )
  
  # Ajustar modelo lineal
  fit <- lm(full_formula, data = df)
  summary_fit <- summary(fit)
  
  # Extraer p-values (sin intercept)
  pvals <- coef(summary_fit)[-1, 4]
  
  # Ajuste Benjamini-Hochberg
  pvals_adj <- p.adjust(pvals, method = "BH")
  
  # Selección
  selected <- which(pvals_adj <= alpha)
  
  return(selected)
}

### Evaluacion Benjamini-Hochberg (BH) con p.adjust ###


df_results_BH_padjust <- data.frame(matrix(ncol = 4, nrow = 0))
colnames(df_results_BH_padjust) <- c("Ordinals_Proportion", "Iteration", "Power", "FDP")

start_time_BH_padjust <- Sys.time()

alpha <- 0.05
n_simulations <- length(ls_simulations)

for (idx in 1:n_simulations) {
  
  df_sim <- ls_simulations[[idx]]
  df_beta_sim <- ls_simulations_betas[[idx]]
  
  value <- unique(df_sim$Ordinals_Proportion)
  iteration <- unique(df_sim$Iteration)
  
  X <- as.matrix(df_sim[, 4:ncol(df_sim)])
  y <- as.numeric(df_sim[, 3])
  beta <- as.numeric(df_beta_sim[, 3:ncol(df_beta_sim)])
  
  sel_BH <- BH_selection_padjust(X, y, alpha)
  
  rejections <- rep(0, ncol(X))
  if (length(sel_BH) > 0) rejections[sel_BH] <- 1
  
  Power <- round(100 * sum(rejections * (beta != 0)) / sum(beta != 0), 2)
  FDP   <- round(100 * sum(rejections * (beta == 0)) / max(1, sum(rejections)), 2)
  
  df_results_BH_padjust <- rbind(
    df_results_BH_padjust,
    data.frame(Ordinals_Proportion = value,
               Iteration = iteration,
               Power = Power,
               FDP = FDP)
  )
  
  cat(sprintf("BH: iteration %d, proportion %.2f\n", iteration, value))
}

end_time_BH_padjust <- Sys.time()
print(end_time_BH_padjust - start_time_BH_padjust)

# Resumen por proporción

results_BH_padjust <- df_results_BH_padjust %>%
  group_by(Ordinals_Proportion) %>%
  summarise(meanPower = mean(Power),
            meanFDP   = mean(FDP))

#agregamos metadatos
results_BH_padjust$Method   <- "BH_padjust"
results_BH_padjust$p        <- p        # 100
results_BH_padjust$n        <- n        # 300
results_BH_padjust$rho      <- rho      # 0.8
results_BH_padjust$sparsity <- sp       # 0.2

save_results(results_BH_padjust)

View(results_BH_padjust)

### Holm usando p.adjust ###

Holm_selection_padjust <- function(X, y, alpha = 0.05) {
  
  # Construir data frame
  df <- data.frame(y = y, X)
  
  # Fórmula completa
  full_formula <- as.formula(
    paste0("y ~ ", paste(colnames(X), collapse = " + "))
  )
  
  # Ajustar modelo lineal
  fit <- lm(full_formula, data = df)
  summary_fit <- summary(fit)
  
  # Extraer p-values (sin intercept)
  pvals <- coef(summary_fit)[-1, 4]
  
  # Ajuste Holm
  pvals_adj <- p.adjust(pvals, method = "holm")
  
  # Selección
  selected <- which(pvals_adj <= alpha)
  
  return(selected)
}

#### Evaluación: Holm con p.adjust ####


df_results_Holm_padjust <- data.frame(matrix(ncol = 4, nrow = 0))
colnames(df_results_Holm_padjust) <- c("Ordinals_Proportion", "Iteration", "Power", "FDP")

start_time_Holm_padjust <- Sys.time()

alpha <- 0.05
n_simulations <- length(ls_simulations)

for (idx in 1:n_simulations) {
  
  df_sim <- ls_simulations[[idx]]
  df_beta_sim <- ls_simulations_betas[[idx]]
  
  value <- unique(df_sim$Ordinals_Proportion)
  iteration <- unique(df_sim$Iteration)
  
  X <- as.matrix(df_sim[, 4:ncol(df_sim)])
  y <- as.numeric(df_sim[, 3])
  beta <- as.numeric(df_beta_sim[, 3:ncol(df_beta_sim)])
  
  sel_Holm <- Holm_selection_padjust(X, y, alpha)
  
  rejections <- rep(0, ncol(X))
  if (length(sel_Holm) > 0) rejections[sel_Holm] <- 1
  
  Power <- round(100 * sum(rejections * (beta != 0)) / sum(beta != 0), 2)
  FDP   <- round(100 * sum(rejections * (beta == 0)) / max(1, sum(rejections)), 2)
  
  df_results_Holm_padjust <- rbind(
    df_results_Holm_padjust,
    data.frame(Ordinals_Proportion = value,
               Iteration = iteration,
               Power = Power,
               FDP = FDP)
  )
  
  cat(sprintf("Holm: iteration %d, proportion %.2f\n", iteration, value))
}

end_time_Holm_padjust <- Sys.time()
print(end_time_Holm_padjust - start_time_Holm_padjust)

# Resumen por proporción

results_Holm_padjust <- df_results_Holm_padjust %>%
  group_by(Ordinals_Proportion) %>%
  summarise(meanPower = mean(Power),
            meanFDP   = mean(FDP))

# Metadatos
results_Holm_padjust$Method   <- "Holm_padjust"
results_Holm_padjust$p        <- p    # 100
results_Holm_padjust$n        <- n    # 300
results_Holm_padjust$rho      <- rho  # 0.8
results_Holm_padjust$sparsity <- sp   # 0.2

save_results(results_Holm_padjust)

View(results_Holm_padjust)


### Benjamini–Yekutieli usando p.adjust ###


BY_selection_padjust <- function(X, y, alpha = 0.05) {
  
  # Construir data frame
  df <- data.frame(y = y, X)
  
  # Fórmula completa
  full_formula <- as.formula(
    paste0("y ~ ", paste(colnames(X), collapse = " + "))
  )
  
  # Ajustar modelo lineal
  fit <- lm(full_formula, data = df)
  summary_fit <- summary(fit)
  
  # Extraer p-values (sin intercept)
  pvals <- coef(summary_fit)[-1, 4]
  
  # Ajuste Benjamini–Yekutieli
  pvals_adj <- p.adjust(pvals, method = "BY")
  
  # Selección
  selected <- which(pvals_adj <= alpha)
  
  return(selected)
}

#### Evaluacion: BY con p.adjust ####


df_results_BY_padjust <- data.frame(matrix(ncol = 4, nrow = 0))
colnames(df_results_BY_padjust) <- c("Ordinals_Proportion", "Iteration", "Power", "FDP")

start_time_BY_padjust <- Sys.time()

alpha <- 0.05
n_simulations <- length(ls_simulations)

for (idx in 1:n_simulations) {
  
  df_sim <- ls_simulations[[idx]]
  df_beta_sim <- ls_simulations_betas[[idx]]
  
  value <- unique(df_sim$Ordinals_Proportion)
  iteration <- unique(df_sim$Iteration)
  
  X <- as.matrix(df_sim[, 4:ncol(df_sim)])
  y <- as.numeric(df_sim[, 3])
  beta <- as.numeric(df_beta_sim[, 3:ncol(df_beta_sim)])
  
  sel_BY <- BY_selection_padjust(X, y, alpha)
  
  rejections <- rep(0, ncol(X))
  if (length(sel_BY) > 0) rejections[sel_BY] <- 1
  
  Power <- round(100 * sum(rejections * (beta != 0)) / sum(beta != 0), 2)
  FDP   <- round(100 * sum(rejections * (beta == 0)) / max(1, sum(rejections)), 2)
  
  df_results_BY_padjust <- rbind(
    df_results_BY_padjust,
    data.frame(Ordinals_Proportion = value,
               Iteration = iteration,
               Power = Power,
               FDP = FDP)
  )
  
  cat(sprintf("BY: iteration %d, proportion %.2f\n", iteration, value))
}

end_time_BY_padjust <- Sys.time()
print(end_time_BY_padjust - start_time_BY_padjust)

# Resumen por proporcion

results_BY_padjust <- df_results_BY_padjust %>%
  group_by(Ordinals_Proportion) %>%
  summarise(meanPower = mean(Power),
            meanFDP   = mean(FDP))

# Metadatos
results_BY_padjust$Method   <- "BY_padjust"
results_BY_padjust$p        <- p    # 100
results_BY_padjust$n        <- n    # 300
results_BY_padjust$rho      <- rho  # 0.8
results_BY_padjust$sparsity <- sp   # 0.2

save_results(results_BY_padjust)

View(results_BY_padjust)

#### SCAD ####

n_cores <- detectCores() - 1 # Parallel computing
cl <- makeCluster(n_cores)
registerDoParallel(cl) # Registering a parallel backend for doParallel
family_type <- 'gaussian'
penalty_type <- "SCAD"
n_folds <- 10 # Number of folds for CV

# Number of simulations to iterate through
n_simulations <- length(ls_simulations)

# Data frame to store the power and FDP of the procedure
df_results <- data.frame(matrix(ncol = 4, nrow = 0))
df_column_names_results <- c("Ordinals_Proportion", "Iteration", "Power", "FDP")
colnames(df_results) <- df_column_names_results

start_time <- Sys.time()

for (idx in 1:n_simulations) {
  
  # Extracting the data frame from the list
  df_sim <- ls_simulations[[idx]]
  df_beta_sim <- ls_simulations_betas[[idx]]
  
  # Ordinal proportion and iteration
  value <- unique(df_sim$Ordinals_Proportion)
  iteration <- unique(df_sim$Iteration)
  
  # Getting X, y, and beta for each simulation
  X <- as.matrix(df_sim[, 4:ncol(df_sim)])  # From column 4th to the final column
  y <- as.numeric(df_sim[, 3])              # Third column is y
  beta <- as.numeric(df_beta_sim[, 3:ncol(df_beta_sim)])  # From column 3rd to the final column for betas
  
  #Estimated coefficients for X
  cvfit <- cv.ncvreg(X=X, y=y,family=family_type, penalty = penalty_type, cluster=cl, nfolds=n_folds)
  fit <- ncvreg(X=X, y=y,family=family_type, penalty = penalty_type, cluster=cl, lambda=cvfit$lambda.min)
  Z <- coef(fit)[-1] #Not including the intercept
  
  # Vector of integers that indicates the selected non-nulls position 
  just_rejections_SCAD <- which(abs(Z)>0)
  just_rejections <- sort(just_rejections_SCAD)
  print(paste0("The number of selected variables is: ", length(just_rejections)))
  
  # Vector that indicates the rejections considering all the variables (0 null, 1 non-null)
  rejections <- rep(0, ncol(X))
  rejections[just_rejections] <- 1
  
  # Power and FDP
  Power <- round(100 * sum(rejections * (beta != 0)) / sum(beta != 0), 2)
  FDP <- round(100 * sum(rejections * (beta == 0)) / max(1, sum(rejections)), 2)
  cat(sprintf("The procedure POWER is %.2f%% with an FDP of %.2f%%\n", Power, FDP))
  
  # Data frame with the information of this iteration
  data <- data.frame(Ordinals_Proportion = value, Iteration = iteration, Power = Power, FDP = FDP)
  
  # Merging the dataframes by stacking rows
  df_results <- rbind(df_results, data)
  
  cat(sprintf("The iteration is %d with proportion value of %.2f \n", iteration, value))
}


end_time <- Sys.time()

stopCluster(cl) # Stopping cluster

print("Time for running all the procedure for the simulations:")
SCAD_time <- end_time - start_time
print(SCAD_time)

df_SCAD_results <- df_results


#Exporting the results to csv file
#write.csv(df_SCAD_results, file = "df_SCAD_results_Gaussian_X.csv", row.names = FALSE)

#results_SCAD <- df_SCAD_results %>% group_by(Ordinals_Proportion) %>%
#  summarise(meanPower = mean(Power),meanFDP = mean(FDP) )

#metadatos
results_SCAD$Method   <- "SCAD"
results_SCAD$p        <- p    # 100
results_SCAD$n        <- n    # 300
results_SCAD$rho      <- rho  # 0.8
results_SCAD$sparsity <- sp   # 0.2

save_results(results_SCAD)

View(results_SCAD)

####### R2 AJUSTADO########

adjustedR2_selection <- function(X, y) {
  
  # Convertimos a data.frame
  df <- data.frame(y = y, X)
  
  # formula completa
  full_formula <- as.formula(
    paste0("y ~ ", paste(colnames(X), collapse = " + "))
  )
  
  p <- ncol(X)
  
  # Usamos regsubsets (como en AIC/BIC)
  regfit <- regsubsets(full_formula, data = df, nvmax = p)
  reg_summary <- summary(regfit)
  
  # R2 ajustado para cada tamaño de modelo
  adjr2_values <- reg_summary$adjr2
  
  # Elegimos el modelo con mayor R2 ajustado
  best_k <- which.max(adjr2_values)
  
  # Variables seleccionadas
  selected_vars <- colnames(reg_summary$which)[which(reg_summary$which[best_k, ])]
  selected_vars <- setdiff(selected_vars, "(Intercept)")
  
  if (length(selected_vars) == 0) {
    return(integer(0))
  } else {
    return(match(selected_vars, colnames(X)))
  }
}

#####Evaluacion R2 Ajustado##################

# Number of simulations to iterate through
n_simulations <- length(ls_simulations)

df_results_adjR2 <- data.frame(matrix(ncol = 4, nrow = 0))
colnames(df_results_adjR2) <- c("Ordinals_Proportion", "Iteration", "Power", "FDP")

start_time_adjR2 <- Sys.time()

for (idx in 1:n_simulations) {
  
  df_sim <- ls_simulations[[idx]]
  df_beta_sim <- ls_simulations_betas[[idx]]
  
  value <- unique(df_sim$Ordinals_Proportion)
  iteration <- unique(df_sim$Iteration)
  
  X <- as.matrix(df_sim[, 4:ncol(df_sim)])
  y <- as.numeric(df_sim[, 3])
  beta <- as.numeric(df_beta_sim[, 3:ncol(df_beta_sim)])
  
  # selección
  sel_adjR2 <- adjustedR2_selection(X, y)
  
  rejections <- rep(0, ncol(X))
  if (length(sel_adjR2) > 0) rejections[sel_adjR2] <- 1
  
  # métricas
  Power <- round(100 * sum(rejections * (beta != 0)) / sum(beta != 0), 2)
  FDP   <- round(100 * sum(rejections * (beta == 0)) / max(1, sum(rejections)), 2)
  
  df_results_adjR2 <- rbind(
    df_results_adjR2,
    data.frame(Ordinals_Proportion = value,
               Iteration = iteration,
               Power = Power,
               FDP = FDP)
  )
}

end_time_adjR2 <- Sys.time()

print("Time for running Adjusted R2:")
adjR2_time <- end_time_adjR2 - start_time_adjR2
print(adjR2_time)

results_adjR2 <- df_results_adjR2 %>%group_by(Ordinals_Proportion) %>%
  summarise(meanPower = mean(Power),meanFDP   = mean(FDP))


results_adjR2$Method   <- "Adjusted_R2"
results_adjR2$p        <- p
results_adjR2$n        <- n
results_adjR2$rho      <- rho
results_adjR2$sparsity <- sp

save_results(results_adjR2)

View(results_adjR2)

##### Metodo Knockoffs######

alpha <- 0.2

# Number of simulations
n_simulations <- length(ls_simulations)

# Data frame para resultados
df_results <- data.frame(matrix(ncol = 4, nrow = 0))
colnames(df_results) <- c("Ordinals_Proportion", "Iteration", "Power", "FDP")

start_time <- Sys.time()

for (idx in 1:n_simulations) {
  
  # Extraer datos
  df_sim <- ls_simulations[[idx]]
  df_beta_sim <- ls_simulations_betas[[idx]]
  
  value <- unique(df_sim$Ordinals_Proportion)
  iteration <- unique(df_sim$Iteration)
  
  X <- as.matrix(df_sim[, 4:ncol(df_sim)])
  y <- as.numeric(df_sim[, 3])
  beta <- as.numeric(df_beta_sim[, 3:ncol(df_beta_sim)])
  
  #### KNOCKOFF Proceso ####
  
  ### Escalamos
  X_scaled <- scale(X)
  
  # Knockoffs de segundo orden
  gaussian_knockoffs <- function(X) {
    create.second_order(X, method = "sdp", shrink=T)
  }
  
  result <- knockoff.filter(X_scaled, y,knockoffs = gaussian_knockoffs,
    statistic = stat.glmnet_coefdiff,fdr = alpha)
  
  just_rejections <- sort(result$selected)
  
  print(paste0("The number of selected variables is: ", length(just_rejections)))
  
  #### Evaluacion Knockoffs ####
  
  rejections <- rep(0, ncol(X))
  rejections[just_rejections] <- 1
  
  Power <- round(100 * sum(rejections * (beta != 0)) / sum(beta != 0), 2)
  FDP <- round(100 * sum(rejections * (beta == 0)) / max(1, sum(rejections)), 2)
  
  cat(sprintf("Knockoff POWER %.2f%% with an FDP of %.2f%%\n", Power, FDP))
  
  # Guardar resultados por iteración
  data <- data.frame(Ordinals_Proportion = value,Iteration = iteration,
    Power = Power,FDP = FDP)
  
  df_results <- rbind(df_results, data)
  
  cat(sprintf("The iteration is %d with proportion value of %.2f \n", iteration, value))
}

end_time <- Sys.time()

print("Time for running Knockoff:")
print(end_time - start_time)

df_knock_results <- df_results


results_knock <- df_knock_results %>%group_by(Ordinals_Proportion) %>%
  summarise(meanPower = mean(Power),meanFDP = mean(FDP))

# Metadatos 
results_knock$Method   <- "Knockoff"
results_knock$p        <- p
results_knock$n        <- n
results_knock$rho      <- rho
results_knock$sparsity <- sp

save_results(results_knock)

View(results_knock)




