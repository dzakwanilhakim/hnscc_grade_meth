library(preprocessCore)
library(caret)


pca_fit_transform <- function(M_train, M_valid,
                              center = TRUE,
                              scale. = TRUE) {
  
  pca <- prcomp(t(M_train), center = center, scale. = scale.)
  
  Mv <- scale(
    t(M_valid),
    center = if (center) pca$center else FALSE,
    scale  = if (scale.) pca$scale  else FALSE
  )
  
  scores_valid <- Mv %*% pca$rotation
  
  list(
    pca = pca,
    train_scores = pca$x,
    valid_scores = scores_valid
  )
}



#' Target Quantile Normalization Wrapper
#' @param data_matrix The matrix to be normalized (Features x Samples)
#' @param target_dist (Optional) A pre-calculated target distribution vector
#' @return A list containing the normalized matrix and the target distribution used
apply_tqn <- function(data_matrix, target_dist = NULL) {
  
  # Ensure data is a matrix
  data_matrix <- as.matrix(data_matrix)
  
  if (is.null(target_dist)) {
    # If no target is provided, we GENERATE one from this data (Reference mode)
    message("No target provided. Generating target distribution from input data...")
    target_dist <- normalize.quantiles.determine.target(data_matrix)
  }
  
  # Apply the target to the data
  # This forces every sample in data_matrix to match the target_dist
  normalized_data <- normalize.quantiles.use.target(data_matrix, target = target_dist)
  
  # Restore row and column names
  rownames(normalized_data) <- rownames(data_matrix)
  colnames(normalized_data) <- colnames(data_matrix)
  
  return(list(
    normalized = normalized_data,
    target = target_dist
  ))
}

stratified_split_caret <- function(pd,
                                   group_col = "Sample_Group",
                                   train_frac = 0.8,
                                   seed = 42) {
  
  stopifnot(group_col %in% colnames(pd))
  stopifnot(train_frac > 0 && train_frac < 1)
  
  set.seed(seed)
  
  train_idx <- createDataPartition(
    y = pd[[group_col]],
    p = train_frac,
    list = FALSE
  )
  
  pd$dataset <- "Valid"
  pd$dataset[train_idx] <- "Train"
  
  pd$dataset <- factor(pd$dataset, levels = c("Train", "Valid"))
  
  return(pd)
}
