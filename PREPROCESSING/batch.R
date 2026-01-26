library(plotly)

library(plotly)
library(ggplot2)


library(plotly)
library(ggplot2)

pca_vis <- function(pca_mat, pca_var, pd, output_dir = "./dir") {
  # Create output directory if it doesn't exist
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  var_explained <- (pca_var$sdev^2) / sum(pca_var$sdev^2) * 100
  pc1_pct <- round(var_explained[1], 2)
  pc2_pct <- round(var_explained[2], 2)
  
  # Extract PC1 and PC2 from PCA matrix
  pc_df <- data.frame(
    PC1 = pca_mat[, 1],
    PC2 = pca_mat[, 2]
  )
  
  # Combine with metadata
  plot_data <- cbind(pc_df, pd)
  
  # Identify categorical columns
  cat_cols <- names(pd)[sapply(pd, function(x) {
    is.factor(x) || is.character(x) || is.logical(x)
  })]
  
  # Handle Age column if it exists
  if ("Age" %in% names(pd)) {
    # Check if Age is numeric before binning
    if (is.numeric(pd$Age)) {
      # Bin Age into categories
      age_breaks <- c(-Inf, 18, 30, 45, 60, Inf)
      age_labels <- c("<18", "18-30", "31-45", "46-60", "60+")
      plot_data$Age_binned <- cut(pd$Age, 
                                  breaks = age_breaks, 
                                  labels = age_labels, 
                                  include.lowest = TRUE)
      
      # Add Age_binned to categorical columns if Age wasn't already categorical
      if (!("Age" %in% cat_cols)) {
        cat_cols <- c(cat_cols, "Age_binned")
      }
    } else {
      # If Age is already categorical, just use it as is
      message("Age column is not numeric. Using as categorical.")
    }
  }
  
  # If no categorical columns found, create a default grouping
  if (length(cat_cols) == 0) {
    plot_data$Group <- "All Samples"
    cat_cols <- "Group"
    message("No categorical columns found. Creating single group plot.")
  }
  
  # Generate a plot for each categorical column
  for (col in cat_cols) {
    # Skip if column has too many unique values (>20)
    if (length(unique(plot_data[[col]])) > 20) {
      message(paste("Skipping", col, "- too many categories (>20)"))
      next
    }
    
    # Create plotly scatter plot
    p <- plot_ly(
      data = plot_data,
      x = ~PC1,
      y = ~PC2,
      color = as.formula(paste0("~", col)),
      type = "scatter",
      mode = "markers",
      marker = list(size = 8, opacity = 0.7),
      text = as.formula(paste0("~", col)),
      hovertemplate = paste0(
        "<b>", col, ":</b> %{text}<br>",
        "<b>PC1:</b> %{x:.3f}<br>",
        "<b>PC2:</b> %{y:.3f}<br>",
        "<extra></extra>"
      )
    ) %>%
      layout(
        title = list(
          text = paste0("PCA Visualization - Colored by ", col),
          font = list(size = 16)
        ),
        xaxis = list(title = paste0("PC1 (", pc1_pct, "%)")),
        yaxis = list(title = paste0("PC2 (", pc2_pct, "%)")),
        hovermode = "closest",
        legend = list(title = list(text = col))
      )
    
    # Display the plot first
    print(p)
    
    # Save as PNG
    output_file <- file.path(output_dir, paste0(col, ".png"))
    
    # Use orca or kaleido to export (requires installation)
    tryCatch({
      save_image(p, output_file, width = 800, height = 600)
      message(paste("Saved:", output_file))
    }, error = function(e) {
      # Fallback: save as HTML if image export fails
      html_file <- file.path(output_dir, paste0(col, ".html"))
      htmlwidgets::saveWidget(p, html_file)
      message(paste("Image export failed. Saved HTML instead:", html_file))
      message("To export PNG, install orca or kaleido: install.packages('processx'); orca()")
    })
  }
  
  message(paste("PCA visualization complete.", length(cat_cols), "plots generated."))
}

# Example usage:
# pca_result <- prcomp(your_data, scale. = TRUE)
# pca_mat <- pca_result$x
# pca_vis(pca_mat, metadata_df, output_dir = "./pca_results")

pca_2d <- function(res.pca, pd, label = "Tumor.Grade", id = "Sample_Name", pc = c(1, 2), col = NULL) {
  # Extract PCA scores
  pca_scores <- as.data.frame(res.pca$x)
  
  # Take only the selected PCs
  pca_scores <- pca_scores[, paste0("PC", pc)]
  colnames(pca_scores) <- c("PCX", "PCY")
  
  # Combine with metadata
  pca_scores[[label]] <- pd[[label]]
  pca_scores[[id]] <- pd[[id]]
  
  # Get variance explained
  if (!is.null(res.pca$sdev)) {
    var_explained <- round(100 * (res.pca$sdev[pc]^2) / sum(res.pca$sdev^2), 1)
    xlab <- paste0("PC", pc[1], " (", var_explained[1], "%)")
    ylab <- paste0("PC", pc[2], " (", var_explained[2], "%)")
  } else {
    xlab <- paste0("PC", pc[1])
    ylab <- paste0("PC", pc[2])
  }
  
  # Ensure label is factor for color mapping
  pca_scores[[label]] <- factor(pca_scores[[label]])
  
  # Create plotly object with smaller dots and black outline
  fig <- plot_ly(
    data = pca_scores,
    x = ~PCX,
    y = ~PCY,
    type = "scatter",
    mode = "markers",
    color = ~get(label),
    colors = col,
    text = ~paste0(id, ": ", get(id), "<br>", label, ": ", get(label)),
    hoverinfo = "text",
    marker = list(
      size = 6,
      opacity = 0.8,
      line = list(color = "black", width = 1)
    )
  ) %>%
    layout(
      xaxis = list(title = xlab),
      yaxis = list(title = ylab),
      legend = list(title = list(text = label))
    )
  
  return(fig)
}


# MANUAL SVD
library(ggplot2)
library(pheatmap)
library(isva)  # for EstDimRMT

manual_svd_analysis <- function(beta, pd, max_components = 20, scree_top_n = 10) {
  # Step 1: Align samples
  common_samples <- intersect(colnames(beta), rownames(pd))
  if (length(common_samples) < 2) stop("Too few matching samples between beta and pd.")
  beta <- beta[, common_samples]
  pd <- pd[common_samples, , drop = FALSE]
  
  # Step 2: Run SVD
  message("Running SVD...")
  beta_scaled <- scale(t(beta), center = TRUE, scale = FALSE)
  svd_res <- svd(beta_scaled)
  
  # Step 3: Plot Scree (top N by variance)
  message("Plotting scree plot...")
  var_expl <- svd_res$d^2 / sum(svd_res$d^2)
  plot_scree(var_expl, scree_top_n)
  
  # Step 4: Estimate number of latent variables
  message("Estimating latent variable dimension...")
  est_dim <- EstDimRMT(beta_scaled)$dim
  num_components <- min(max_components, est_dim)
  message("Using ", num_components, " components")
  
  # Step 5: Correlate with phenotype
  u_mat <- svd_res$u[, 1:num_components]
  colnames(u_mat) <- paste0("PC", 1:num_components)
  pvals <- correlate_components_with_phenotypes(u_mat, pd)
  
  # Step 6: Plot heatmap of -log10(p-value)
  message("Plotting heatmap...")
  plot_correlation_heatmap(pvals)
  
  return(list(
    svd = svd_res,
    variance_explained = var_expl,
    est_dim = est_dim,
    pvals = pvals
  ))
}


plot_scree <- function(variance_explained, top_n = 10) {
  top_n <- min(length(variance_explained), top_n)
  scree_df <- data.frame(
    Component = paste0("Comp", seq_along(variance_explained))[1:top_n],
    VarianceExplained = variance_explained[1:top_n] * 100
  )
  scree_df <- scree_df[order(-scree_df$VarianceExplained), ]
  scree_df$Component <- factor(scree_df$Component, levels = scree_df$Component)
  
  ggplot(scree_df, aes(x = Component, y = VarianceExplained)) +
    geom_bar(stat = "identity", fill = "skyblue") +
    geom_line(group = 1) + geom_point() +
    theme_minimal() +
    labs(title = "Top Components by Variance Explained", y = "Variance Explained (%)") +
    ylim(0, 30)
}


correlate_components_with_phenotypes <- function(u_mat, pd) {
  exclude_vars <- c("Sample_Name", "Pool_ID", "File.Name", "Case.ID", "Sample.ID")
  valid_vars <- setdiff(colnames(pd), exclude_vars)
  used_vars <- c()
  pvals <- matrix(nrow = ncol(u_mat), ncol = 0)

  for (var in valid_vars) {
    if (length(unique(pd[[var]])) < 2) next
    try({
      p <- if (is.numeric(pd[[var]])) {
        sapply(1:ncol(u_mat), function(i) summary(lm(u_mat[, i] ~ pd[[var]]))$coefficients[2, 4])
      } else {
        sapply(1:ncol(u_mat), function(i) kruskal.test(u_mat[, i] ~ as.factor(pd[[var]]))$p.value)
      }
      pvals <- cbind(pvals, p)
      used_vars <- c(used_vars, var)
    }, silent = TRUE)
  }

  rownames(pvals) <- colnames(u_mat)
  colnames(pvals) <- used_vars
  return(-log10(pvals))  # Return already -log10(pval)
}

library(pheatmap)

plot_correlation_heatmap <- function(pvals) {
  # Replace NA with 1 (non-significant)
  pvals[is.na(pvals)] <- 1
  
  # Step 1: Assign discrete levels based on p-value thresholds
  level_matrix <- matrix(1, nrow = nrow(pvals), ncol = ncol(pvals),
                         dimnames = dimnames(pvals))  # preserve names
  level_matrix[pvals < 0.05]   <- 2
  level_matrix[pvals < 0.01]   <- 3
  level_matrix[pvals < 1e-5]   <- 4
  level_matrix[pvals < 1e-10]  <- 5
  
  # Step 2: Define custom colors
  custom_colors <- c(
    "white",      # 1: p >= 0.05
    "pink",       # 2: p < 0.05
    "deeppink",   # 3: p < 0.01
    "red",        # 4: p < 1e-5
    "darkred"     # 5: p < 1e-10
  )
  
  # Step 3: Define labels
  row_labels <- if (is.null(rownames(pvals))) paste0("PC", seq_len(nrow(pvals))) else rownames(pvals)
  col_labels <- if (is.null(colnames(pvals))) paste0("Attr", seq_len(ncol(pvals))) else colnames(pvals)
  rownames(level_matrix) <- row_labels
  colnames(level_matrix) <- col_labels
  
  # Step 4: Create color scale with legend breaks
  breaks <- c(0.5, 1.5, 2.5, 3.5, 4.5, 5.5)
  names(custom_colors) <- c("p ≥ 0.05", "<0.05", "<0.01", "<1e-5", "<1e-10")
  
  # Step 5: Plot heatmap
  pheatmap(
    mat = level_matrix,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    color = custom_colors,
    breaks = breaks,
    legend_breaks = 1:5,
    legend_labels = names(custom_colors),
    legend = TRUE,
    display_numbers = round(pvals, 3),
    number_color = "black",
    border_color = "grey90",
    main = "P-value Heatmap: SVD vs Phenotypes"
  )
}

run.SVD <- function(beta){
  message("Scaling")
  beta_scaled <- scale(t(beta), center = TRUE, scale = TRUE)
  
  message("SVD Analysis")
  svd_res <- svd(beta_scaled)
  
  message("RMT Analysis")
  max_components = 20
  est_dim <- EstDimRMT(beta_scaled)$dim
  num_components <- min(max_components, est_dim)
  message("Using ", num_components, " components")
  
  message("Correlate with phenotype")
  # Step 5: Correlate with phenotype
  u_mat <- svd_res$u[, 1:num_components]
  colnames(u_mat) <- paste0("PC", 1:num_components)
  pvals <- correlate_components_with_phenotypes(u_mat, pd_train_filter)
  
  # Step 6: Plot heatmap of -log10(p-value)
  message("Plotting heatmap...")
  plot_correlation_heatmap(pvals)
}

# SVA

library(sva)
library(limma)

run.SVA <- function(beta, pheno, ID = "Sample.ID", groupCol = "Tumor.Grade") {
  # Check that samples match
  if (!all(colnames(beta) == pheno[[ID]])) {
    stop("Column names of 'beta' must exactly match pheno$Sample.ID")
  }
  
  # Build the full and null models dynamically
  #   e.g. if groupCol = "Tumor.Grade", this creates: model.matrix(~ Tumor.Grade, pheno)
  fml       <- as.formula(paste0("~ ", groupCol))
  mod       <- model.matrix(fml, data = pheno)
  mod0      <- model.matrix(~ 1,     data = pheno)
  
  message("Estimating surrogate variables with sva()…")
  svobj     <- sva::sva(dat = beta, mod = mod, mod0 = mod0)
  
  message("Removing SVA effects from data…")
  cleaned_beta <- limma::removeBatchEffect(beta,
                                           covariates = svobj$sv,
                                           design     = mod)
  
  return(list(
    cleaned_beta = cleaned_beta,
    sva_object   = svobj
  ))
}


