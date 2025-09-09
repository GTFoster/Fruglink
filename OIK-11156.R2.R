evaluate_svd_prediction <- function(n_frugivores = 60,
                                    n_plants = 50,
                                    latent_dim = 2, # dimensions to be used for modelling for simulating the data
                                    svd_dim = 2, # dimensions to be used for modelling
                                    strength = 1, # strength of species interactions (row/columns)
                                    test_prop = 0.2){
  # simulate interaction matrix  
  simulate_interaction_matrix <- function() {
    
    frug_latent <- matrix(rnorm(n_frugivores * latent_dim), nrow = n_frugivores)
    plant_latent <- matrix(rnorm(n_plants * latent_dim), nrow = n_plants)
    scores <- frug_latent %*% t(plant_latent)
    probs <- 1 / (1 + exp(-strength * scores))

    mat <- matrix(rbinom(n_frugivores * n_plants, 1, prob = as.vector(probs)),
                  nrow = n_frugivores, byrow = FALSE)
    rownames(mat) <- paste0("Frug", 1:n_frugivores)
    colnames(mat) <- paste0("Plant", 1:n_plants)
    return(mat)
  }
  
  interaction_mat <- simulate_interaction_matrix()
  df <- as.data.frame(as.table(interaction_mat))
  colnames(df) <- c("Frugivore", "Plant", "Interaction")
  
  # cross-validation 
  n_total <- nrow(df)
  test_indices <- sample(n_total, size = floor(test_prop * n_total))
  train_df <- df[-test_indices, ]
  test_df  <- df[test_indices, ]
  
  # train matrix from train_df  
  train_mat <- matrix(0,
                      nrow = nrow(interaction_mat),
                      ncol = ncol(interaction_mat),
                      dimnames = dimnames(interaction_mat))
  for (i in 1:nrow(train_df)) {
    train_mat[train_df$Frugivore[i], train_df$Plant[i]] <- train_df$Interaction[i]
  }
  
  # SVD on training matrix 
  svd_train <- svd(train_mat)
  U_k <- svd_train$u[, 1:svd_dim]
  S_k <- diag(svd_train$d[1:svd_dim])
  V_k <- svd_train$v[, 1:svd_dim]
  
  pred_train <- U_k %*% S_k %*% t(V_k)
  
  # predict test set  
  test_df$Predicted <- mapply(function(f, p) pred_train[f, p], test_df$Frugivore, test_df$Plant)
  
  # SVD on full matrix (non-CV) 
  svd_full <- svd(interaction_mat)
  U_full <- svd_full$u[, 1:svd_dim]
  S_full <- diag(svd_full$d[1:svd_dim])
  V_full <- svd_full$v[, 1:svd_dim]
  pred_full <- U_full %*% S_full %*% t(V_full)
  
  df$Predicted <- mapply(function(f, p) pred_full[f, p], df$Frugivore, df$Plant)
  
  # model fit via AUC
  auc_cv <- auc(suppressMessages(roc(response = test_df$Interaction,
                                     predictor = test_df$Predicted)))
  
  auc_nocv <- auc(suppressMessages(roc(response = df$Interaction,
                                       predictor = df$Predicted)))
  
  return(list(
    AUC_CV = auc_cv,
    AUC_NoCV = auc_nocv))
}

##### run scenarios 
library(pROC)

# scenario 1: random interaction structure
set.seed(24601) # used their seed for no reason
results <- evaluate_svd_prediction(n_frugivores = 60,
                                   n_plants = 50,
                                   latent_dim = 2, # for simulating the data
                                   svd_dim = 2, # the number of dimensions to be used for modelling
                                   strength = 0, # random interaction structure
                                   test_prop = 0.2)
cat("SVD Prediction Performance\n",
    "------------------------------\n",
    sprintf("AUC (with cross-validation)    : %.4f\n", results$AUC_CV),
    sprintf("AUC (without cross-validation) : %.4f\n", results$AUC_NoCV))

# scenario 2: weak interaction structure
set.seed(24601) # used their seed for no reason
results <- evaluate_svd_prediction(n_frugivores = 60,
                                   n_plants = 50,
                                   latent_dim = 2, # for simulating the data
                                   svd_dim = 2, # the number of dimensions to be used for modelling
                                   strength = 1, # random interaction structure
                                   test_prop = 0.2)
cat("SVD Prediction Performance\n",
    "------------------------------\n",
    sprintf("AUC (with cross-validation)    : %.4f\n", results$AUC_CV),
    sprintf("AUC (without cross-validation) : %.4f\n", results$AUC_NoCV),
    sprintf("AUC inflation (NoCV - CV)      : %.4f\n", results$AUC_Difference))

# scenario 3: intermediate interaction structure
set.seed(24601) # used their seed for no reason
results <- evaluate_svd_prediction(n_frugivores = 60,
                                   n_plants = 50,
                                   latent_dim = 2, # for simulating the data
                                   svd_dim = 2, # the number of dimensions to be used for modelling
                                   strength = 3, # random interaction structure
                                   test_prop = 0.2)

cat("SVD Prediction Performance\n",
    "------------------------------\n",
    sprintf("AUC (with cross-validation)    : %.4f\n", results$AUC_CV),
    sprintf("AUC (without cross-validation) : %.4f\n", results$AUC_NoCV),
    sprintf("AUC inflation (NoCV - CV)      : %.4f\n", results$AUC_Difference))

# scenario 4: strong interaction structure
set.seed(24601) # used their seed for no reason
results <- evaluate_svd_prediction(n_frugivores = 60,
                                   n_plants = 50,
                                   latent_dim = 2, # for simulating the data
                                   svd_dim = 2, # the number of dimensions to be used for modelling
                                   strength = 30, # random interaction structure
                                   test_prop = 0.2)

cat("SVD Prediction Performance\n",
    "------------------------------\n",
    sprintf("AUC (with cross-validation)    : %.4f\n", results$AUC_CV),
    sprintf("AUC (without cross-validation) : %.4f\n", results$AUC_NoCV),
    sprintf("AUC inflation (NoCV - CV)      : %.4f\n", results$AUC_Difference))


