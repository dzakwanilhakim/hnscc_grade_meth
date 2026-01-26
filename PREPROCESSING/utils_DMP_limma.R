library(limma)
library(dplyr)
library(ggplot2)
library(plotly)
library(htmlwidgets)
library(dplyr)

vp_plot <- function(res, 
                    logfc_threshold = 1, 
                    useadj = TRUE, 
                    trans_pval_threshold = 2, 
                    main_title = "Volcano Plot",
                    breaks = 5,
                    dir = "VP/") {
  
  # 1. Setup Directory
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  
  # 2. Data Preparation
  p_col <- if (useadj) "adj.P.Val" else "P.Value"
  
  plot_df <- as.data.frame(res) %>%
    mutate(
      gene = rownames(.),
      log10P = -log10(.[[p_col]]),
      Status = case_when(
        logFC >= logfc_threshold & log10P >= trans_pval_threshold ~ "Hyper",
        logFC <= -logfc_threshold & log10P >= trans_pval_threshold ~ "Hypo",
        TRUE ~ "Not Significant"
      )
    )
  
  # 3. Calculate counts
  n_hyper <- sum(plot_df$Status == "Hyper")
  n_hypo  <- sum(plot_df$Status == "Hypo")
  n_unsig <- sum(plot_df$Status == "Not Significant")
  
  # 4. Create legend labels with counts
  plot_df <- plot_df %>%
    mutate(
      Status_lab = factor(
        Status,
        levels = c("Hyper", "Hypo", "Not Significant"),
        labels = c(
          paste0("Hypermethylated (n = ", n_hyper, ")"),
          paste0("Hypomethylated (n = ", n_hypo, ")"),
          paste0("Not Significant (n = ", n_unsig, ")")
        )
      )
    )
  
  # 5. Create GGPlot
  p <- ggplot(plot_df, aes(x = logFC, y = log10P, fill = Status_lab, text = gene)) +
    geom_point(shape = 21, color = "black", stroke = 0.2, size = 2, alpha = 0.7) +
    scale_fill_manual(values = c("red", "blue", "grey")) +
    theme_minimal() +
    scale_x_continuous(breaks = scales::pretty_breaks(breaks)) +
    scale_y_continuous(breaks = scales::pretty_breaks(breaks)) +
    geom_vline(xintercept = c(-logfc_threshold, logfc_threshold),
               linetype = "dashed", size = 0.3) +
    geom_hline(yintercept = trans_pval_threshold,
               linetype = "dashed", size = 0.3) +
    labs(
      title = main_title,
      subtitle = paste0(
        "Thresholds: |logFC| > ", logfc_threshold,
        ", -log10P > ", trans_pval_threshold
      ),
      x = "Log2FC",
      y = paste("-log10", p_col),
      fill = paste0("")
    )
  
  
  # 6. Convert to Plotly
  interactive_p <- ggplotly(p, tooltip = "text") %>%
    layout(legend = list(orientation = "v", x = 1, y = 0.5))
  
  # 7. Export
  ggsave(file.path(dir, "volcano_plot.png"),
         plot = p, width = 8, height = 6, dpi = 300)
  
  saveWidget(interactive_p,
             file = file.path(getwd(), dir, "volcano_plot.html"),
             selfcontained = TRUE)
  
  return(interactive_p)
}


# Example Usage:
# vp_plot(res_normal, logfc_threshold = 1.5, adjorpval_treshold = 0.05)

DMP_binary <- function(m_mat, sample_info, class = "Tissue_type", basal = "Normal") {
  
  # ---- checks & alignment ----
  stopifnot(all(rownames(sample_info) %in% colnames(m_mat)))
  m_mat <- m_mat[, rownames(sample_info)]
  
  group <- factor(sample_info[[class]])
  stopifnot(basal %in% levels(group))
  
  other <- setdiff(levels(group), basal)
  if (length(other) != 1)
    stop("Binary DMP requires exactly 2 classes.")
  
  group <- relevel(group, ref = basal)
  
  # ---- design matrix ----
  design <- model.matrix(~ group)
  colnames(design) <- c("Intercept", paste0(other, "_vs_", basal))
  
  # ---- per-group stats ----
  get_stats <- function(label) {
    samples <- rownames(sample_info)[group == label]
    mat_sub <- m_mat[, samples, drop = FALSE]
    list(
      mean = rowMeans(mat_sub, na.rm = TRUE),
      sd   = apply(mat_sub, 1, sd, na.rm = TRUE)
    )
  }
  
  basal_stats <- get_stats(basal)
  other_stats <- get_stats(other)
  
  # ---- limma model ----
  fit <- limma::lmFit(m_mat, design)
  fit <- limma::eBayes(fit)
  
  # ---- result table ----
  res <- limma::topTable(
    fit,
    coef = 2,
    number = Inf,
    sort.by = "P"
  )
  
  # ---- annotate ----
  res[[paste0("mean_", basal)]] <- basal_stats$mean[rownames(res)]
  res[[paste0("sd_",   basal)]] <- basal_stats$sd[rownames(res)]
  res[[paste0("mean_", other)]] <- other_stats$mean[rownames(res)]
  res[[paste0("sd_",   other)]] <- other_stats$sd[rownames(res)]
  
  attr(res, "baseline") <- basal
  attr(res, "contrast") <- paste(other, "vs", basal)
  
  return(res)
}


dmp_analysis_mvalue_multiclass <- function(m_matrix, sample_info, group_column) {
  stopifnot(all(rownames(sample_info) %in% colnames(m_matrix)))
  m_matrix <- m_matrix[, rownames(sample_info)]
  
  group_factor <- factor(sample_info[[group_column]])
  design <- model.matrix(~ 0 + group_factor)
  colnames(design) <- levels(group_factor)
  
  # Calculate means and SDs
  get_stats <- function(mat, groups, label) {
    samples <- rownames(sample_info)[groups == label]
    mat_sub <- mat[, samples, drop = FALSE]
    avg <- rowMeans(mat_sub)
    std <- apply(mat_sub, 1, sd)
    return(list(mean = avg, sd = std))
  }
  
  G1_stats <- get_stats(m_matrix, group_factor, "G1")
  G2_stats <- get_stats(m_matrix, group_factor, "G2")
  G3_stats <- get_stats(m_matrix, group_factor, "G3")
  
  # Fit model
  fit <- limma::lmFit(m_matrix, design)
  contrast_matrix <- limma::makeContrasts(
    G2vsG1 = G2 - G1,
    G3vsG1 = G3 - G1,
    G3vsG2 = G3 - G2,
    levels = design
  )
  fit2 <- limma::contrasts.fit(fit, contrast_matrix)
  fit2 <- limma::eBayes(fit2)
  
  get_result <- function(coef_name, baseline) {
    res <- limma::topTable(fit2, coef = coef_name, number = Inf)
    res$mean_G1 <- G1_stats$mean[rownames(res)]
    res$sd_G1   <- G1_stats$sd[rownames(res)]
    res$mean_G2 <- G2_stats$mean[rownames(res)]
    res$sd_G2   <- G2_stats$sd[rownames(res)]
    res$mean_G3 <- G3_stats$mean[rownames(res)]
    res$sd_G3   <- G3_stats$sd[rownames(res)]
    attr(res, "baseline") <- baseline
    return(res)
  }
  
  return(list(
    G2vsG1 = get_result("G2vsG1", "G1"),
    G3vsG1 = get_result("G3vsG1", "G1"),
    G3vsG2 = get_result("G3vsG2", "G2")
  ))
}


dmp_analysis_betavalue_multiclass <- function(beta_matrix, sample_info, group_column) {
  stopifnot(all(rownames(sample_info) %in% colnames(beta_matrix)))
  beta_matrix <- beta_matrix[, rownames(sample_info)]
  
  group_factor <- factor(sample_info[[group_column]])
  design <- model.matrix(~ 0 + group_factor)
  colnames(design) <- levels(group_factor)
  
  # Calculate stats
  get_stats <- function(mat, groups, label) {
    samples <- rownames(sample_info)[groups == label]
    mat_sub <- mat[, samples, drop = FALSE]
    avg <- rowMeans(mat_sub)
    std <- apply(mat_sub, 1, sd)
    return(list(mean = avg, sd = std))
  }
  
  G1_stats <- get_stats(beta_matrix, group_factor, "G1")
  G2_stats <- get_stats(beta_matrix, group_factor, "G2")
  G3_stats <- get_stats(beta_matrix, group_factor, "G3")
  
  fit <- limma::lmFit(beta_matrix, design)
  contrast_matrix <- limma::makeContrasts(
    G2vsG1 = G2 - G1,
    G3vsG1 = G3 - G1,
    G3vsG2 = G3 - G2,
    levels = design
  )
  fit2 <- limma::contrasts.fit(fit, contrast_matrix)
  fit2 <- limma::eBayes(fit2, trend = TRUE)
  
  get_result <- function(coef_name, baseline) {
    res <- limma::topTable(fit2, coef = coef_name, number = Inf)
    res$mean_G1 <- G1_stats$mean[rownames(res)]
    res$sd_G1   <- G1_stats$sd[rownames(res)]
    res$mean_G2 <- G2_stats$mean[rownames(res)]
    res$sd_G2   <- G2_stats$sd[rownames(res)]
    res$mean_G3 <- G3_stats$mean[rownames(res)]
    res$sd_G3   <- G3_stats$sd[rownames(res)]
    attr(res, "baseline") <- baseline
    return(res)
  }
  
  return(list(
    G2vsG1 = get_result("G2vsG1", "G1"),
    G3vsG1 = get_result("G3vsG1", "G1"),
    G3vsG2 = get_result("G3vsG2", "G2")
  ))
}

DMP_filtering <- function(list_dmp, padj_cutoff = 0.01) {
  lapply(list_dmp, function(df) {
    df[df$adj.P.Val < padj_cutoff, , drop = FALSE]
  })
}

splitting <- function(mat, pd1, pd2) {
  matrix1 <- mat[, colnames(mat) %in% rownames(pd1), drop = FALSE]
  matrix2 <- mat[, colnames(mat) %in% rownames(pd2), drop = FALSE]
  return(list(matrix1 = matrix1, matrix2 = matrix2))
}


square <- function(DMP) {
  DMP$square <- abs(DMP$logFC) * (-log10(DMP$adj.P.Val))
  DMP <- DMP %>% dplyr::arrange(desc(square))
  return(DMP)
}

remove_after_semicolon_all_cols <- function(df) {
  df[] <- lapply(df, function(col) {
    if (is.character(col) || is.factor(col)) {
      col <- as.character(col)
      col <- sub(";.*", "", col)
    }
    return(col)
  })
  return(df)
}

replace_colnames_with_cpg <- function(M, manifest_top) {
  matched <- match(colnames(M), rownames(manifest_top))
  new_names <- manifest_top$new_CpG_ID[matched]
  # Keep original names if no match is found (optional)
  colnames(M)[!is.na(matched)] <- new_names[!is.na(matched)]
  return(M)
}

check_normality_ks <- function(df, alpha = 0.05) {
  # Keep only numeric columns
  df <- df[, sapply(df, is.numeric)]
  
  # Apply Kolmogorov-Smirnov test to each column
  result <- sapply(df, function(col) {
    col <- col[!is.na(col)]          # Remove NAs
    col_scaled <- scale(col)         # Standardize to mean=0, sd=1
    ks <- ks.test(col_scaled, "pnorm")
    if (ks$p.value > alpha) {
      return("normal")
    } else {
      return("not normal")
    }
  })
  
  return(result)
}

check_outliers_iqr <- function(df) {
  # Keep only numeric columns
  df <- df[, sapply(df, is.numeric)]
  
  # Check for outliers using the IQR method
  result <- sapply(df, function(col) {
    col <- col[!is.na(col)]
    Q1 <- quantile(col, 0.25)
    Q3 <- quantile(col, 0.75)
    IQR_val <- Q3 - Q1
    lower_bound <- Q1 - 1.5 * IQR_val
    upper_bound <- Q3 + 1.5 * IQR_val
    outlier_count <- sum(col < lower_bound | col > upper_bound)
    if (outlier_count > 0) {
      return("has outlier")
    } else {
      return("no outlier")
    }
  })
  
  return(result)
}

check_row_outliers_iqr <- function(df) {
  # Keep only numeric columns
  num_df <- df[, sapply(df, is.numeric)]
  
  # Compute IQR bounds for each column
  bounds <- lapply(num_df, function(col) {
    Q1 <- quantile(col, 0.25, na.rm = TRUE)
    Q3 <- quantile(col, 0.75, na.rm = TRUE)
    IQR_val <- Q3 - Q1
    list(lower = Q1 - 1.5 * IQR_val, upper = Q3 + 1.5 * IQR_val)
  })
  
  # Check if any value in a row is an outlier (outside the bounds for that column)
  result <- apply(num_df, 1, function(row) {
    any(sapply(1:length(row), function(i) {
      row[i] < bounds[[i]]$lower || row[i] > bounds[[i]]$upper
    }))
  })
  
  # Return result as "has outlier" or "no outlier"
  return(ifelse(result, "has outlier", "no outlier"))
}

count_outliers_with_filter <- function(df) {
  # Keep only numeric columns
  num_df <- df[, sapply(df, is.numeric)]
  
  # Count outliers per column
  outlier_info <- sapply(num_df, function(col) {
    col <- col[!is.na(col)]
    Q1 <- quantile(col, 0.25)
    Q3 <- quantile(col, 0.75)
    IQR_val <- Q3 - Q1
    lower_bound <- Q1 - 1.5 * IQR_val
    upper_bound <- Q3 + 1.5 * IQR_val
    sum(col < lower_bound | col > upper_bound)
  })
  
  # Convert to data frame
  result_df <- data.frame(
    column = names(outlier_info),
    outlier_count = outlier_info,
    row.names = NULL
  )
  
  # Filter only columns that have outliers
  result_df <- subset(result_df, outlier_count > 0)
  
  return(result_df)
}

library(ggplot2)
library(reshape2)

library(ggplot2)

plot_each_outlier_column <- function(df) {
  # Keep only numeric columns
  num_df <- df[, sapply(df, is.numeric)]
  
  # Identify columns with outliers
  outlier_cols <- names(Filter(function(col) {
    Q1 <- quantile(col, 0.25, na.rm = TRUE)
    Q3 <- quantile(col, 0.75, na.rm = TRUE)
    IQR_val <- Q3 - Q1
    lower <- Q1 - 1.5 * IQR_val
    upper <- Q3 + 1.5 * IQR_val
    any(col < lower | col > upper, na.rm = TRUE)
  }, num_df))
  
  # If no outlier columns found
  if (length(outlier_cols) == 0) {
    message("No columns with outliers found.")
    return(NULL)
  }
  
  # Plot each column separately
  for (col_name in outlier_cols) {
    p <- ggplot(data.frame(value = num_df[[col_name]]), aes(x = value)) +
      geom_histogram(aes(y = ..density..), bins = 30, fill = "skyblue", color = "black", alpha = 0.7) +
      geom_density(color = "red", size = 1) +
      theme_minimal() +
      labs(title = paste("Distribution with Outliers:", col_name),
           x = "Value", y = "Density")
    
    print(p)  # Display the plot
  }
}


concatenate_cpgID <- function(manifest, 
                              col_cpg = "cpg", 
                              col_gene = "UCSC_RefGene_Name",
                              col_group = "group",
                              col_DMR = "DMR",
                              col_reg = "Regulatory_Feature_Group", 
                              col_enh = "Enhancer", 
                              col_dhs = "DHS", 
                              col_corr = "corr_symbol") {
  
  # Replace NA with empty string for all used columns
  cols <- c(col_cpg, col_gene, col_group, col_DMR, col_reg, col_enh, col_dhs, col_corr)
  for (col in cols) {
    if (col %in% names(manifest)) {
      manifest[[col]][is.na(manifest[[col]])] <- ""
    }
  }
  
  # Extract each column after cleaning
  cpg   <- manifest[[col_cpg]]
  gene  <- manifest[[col_gene]]
  group <- manifest[[col_group]]
  DMR   <- manifest[[col_DMR]]
  reg   <- manifest[[col_reg]]
  enh   <- manifest[[col_enh]]
  dhs   <- manifest[[col_dhs]]
  corr  <- if (col_corr %in% names(manifest)) manifest[[col_corr]] else ""
  
  # Build CpG_ID string
  manifest$CpG_ID <- if (col_corr %in% names(manifest) && any(corr != "")) {
    paste0(cpg, "_", gene, "(", group, DMR, reg, enh, dhs, ")_", corr)
  } else {
    paste0(cpg, "_", gene, "(", group, DMR, reg, enh, dhs, ")")
  }
  
  # Clean up redundant underscores or parentheses
  manifest$CpG_ID <- manifest$CpG_ID |>
    gsub("_+$", "", x = _) |>     # remove trailing underscores
    gsub("\\(\\)", "", x = _) |>  # remove empty parentheses
    gsub("_\\)", ")", x = _) |>   # remove underscore before ')'
    gsub("\\(_", "(", x = _)      # remove underscore after '('
  
  manifest$CpG_ID <- gsub("_+$", "", manifest$CpG_ID)
  
  
  return(manifest)
}

rename_methylation_cols <- function(mat, manifest, old_id = "old_id", new_id = "new_id") {
  # Ensure both IDs exist in manifest
  if (!all(c(old_id, new_id) %in% names(manifest))) {
    stop("Error: Both 'old_id' and 'new_id' columns must exist in the manifest.")
  }
  
  # Create a lookup named vector
  id_map <- setNames(manifest[[new_id]], manifest[[old_id]])
  
  # Replace matching column names
  matched <- colnames(mat) %in% names(id_map)
  colnames(mat)[matched] <- id_map[colnames(mat)[matched]]
  
  return(mat)
}

