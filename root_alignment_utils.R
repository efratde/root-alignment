# Advanced alignment functions for root system analysis

# Extract root points from RSML data
extract_root_points <- function(rsml_data) {
  if (is.null(rsml_data) || !rsml_data$success) {
    return(data.frame(x = numeric(0), y = numeric(0)))
  }
  
  all_points <- list()
  point_idx <- 1
  
  tryCatch({
    for (plant in rsml_data$plants) {
      if (is.null(plant$roots)) next
      
      for (root in plant$roots) {
        if (is.null(root$points) || length(root$points) == 0) next
        
        for (point in root$points) {
          if (is.null(point) || length(point) != 2) next
          if (is.na(point[1]) || is.na(point[2])) next
          
          all_points[[point_idx]] <- point
          point_idx <- point_idx + 1
        }
      }
    }
    
    if (length(all_points) > 0) {
      # Convert to data frame with error handling
      points_list <- lapply(all_points, function(p) {
        tryCatch({
          data.frame(x = as.numeric(p[1]), y = as.numeric(p[2]))
        }, error = function(e) {
          data.frame(x = numeric(0), y = numeric(0))
        })
      })
      
      # Filter out empty data frames
      points_list <- points_list[sapply(points_list, nrow) > 0]
      
      if (length(points_list) > 0) {
        points_df <- do.call(rbind, points_list)
        # Remove any remaining NA values
        points_df <- points_df[complete.cases(points_df), ]
        return(points_df)
      }
    }
    
    return(data.frame(x = numeric(0), y = numeric(0)))
    
  }, error = function(e) {
    warning(paste("Error extracting root points:", as.character(e)))
    return(data.frame(x = numeric(0), y = numeric(0)))
  })
}

# Procrustes alignment for point sets
procrustes_align <- function(points1, points2, max_iter = 100) {
  if (nrow(points1) == 0 || nrow(points2) == 0) {
    return(list(
      translation = c(0, 0),
      rotation = 0,
      scale = 1,
      aligned_points = points2
    ))
  }
  
  # Find corresponding points using nearest neighbor
  n1 <- nrow(points1)
  n2 <- nrow(points2)
  
  # Sample points if too many
  max_points <- 500
  if (n1 > max_points) {
    idx1 <- sample(1:n1, max_points)
    points1 <- points1[idx1, ]
  }
  if (n2 > max_points) {
    idx2 <- sample(1:n2, max_points)
    points2 <- points2[idx2, ]
  }
  
  # Center points
  centroid1 <- colMeans(points1)
  centroid2 <- colMeans(points2)
  
  points1_centered <- sweep(points1, 2, centroid1)
  points2_centered <- sweep(points2, 2, centroid2)
  
  # Initial alignment using centroids
  translation <- centroid1 - centroid2
  
  # Estimate scale
  scale1 <- sqrt(sum(points1_centered^2))
  scale2 <- sqrt(sum(points2_centered^2))
  scale <- scale1 / scale2
  
  # Estimate rotation using SVD
  if (nrow(points1_centered) == nrow(points2_centered)) {
    H <- t(points1_centered) %*% points2_centered
    svd_result <- svd(H)
    R <- svd_result$v %*% t(svd_result$u)
    
    # Ensure proper rotation matrix
    if (det(R) < 0) {
      svd_result$v[, 2] <- -svd_result$v[, 2]
      R <- svd_result$v %*% t(svd_result$u)
    }
    
    # Extract rotation angle
    rotation <- atan2(R[2, 1], R[1, 1]) * 180 / pi
  } else {
    rotation <- 0
  }
  
  # Apply transformation
  theta <- rotation * pi / 180
  rotation_matrix <- matrix(c(cos(theta), -sin(theta), sin(theta), cos(theta)), 2, 2)
  
  aligned_points <- points2
  aligned_points <- sweep(aligned_points, 2, centroid2)
  aligned_points <- aligned_points %*% t(rotation_matrix)
  aligned_points <- aligned_points * scale
  aligned_points <- sweep(aligned_points, 2, -centroid1)
  
  return(list(
    translation = translation,
    rotation = rotation,
    scale = scale,
    aligned_points = aligned_points
  ))
}

# Hierarchical multi-stage optimization for temporal root growth data with advanced parameters
# Optimizes 10 parameters: translation_x, translation_y, rotation, scale, 
# stretch_x, stretch_y, keystone_h, keystone_v, shear_x, shear_y
feature_based_align <- function(rsml1_data, rsml2_data, verbose = TRUE, 
                               use_advanced_params = TRUE, convergence_threshold = 0.5,
                               quick_mode = FALSE) {
  
  # Extract points from both time steps
  points1 <- extract_root_points(rsml1_data)  # Earlier time point
  points2 <- extract_root_points(rsml2_data)  # Later time point
  
  if (nrow(points1) == 0 || nrow(points2) == 0) {
    warning("One or both datasets have no points. Cannot perform alignment.")
    return(list(
      translation = c(0, 0),
      rotation = 0,
      scale = 1,
      stretch_x = 1.0, stretch_y = 1.0,
      keystone_h = 0, keystone_v = 0,
      shear_x = 0, shear_y = 0,
      overlap_percentage = 0,
      optimization_steps = 0
    ))
  }
  
  if (verbose) {
    cat("Starting hierarchical multi-stage alignment optimization...\n")
    cat(sprintf("Time 1 points: %d, Time 2 points: %d\n", nrow(points1), nrow(points2)))
    if (use_advanced_params) {
      cat("Using advanced transformation parameters (10D optimization)\n")
    } else {
      cat("Using basic transformation parameters only (4D optimization)\n")
    }
  }
  
  # Initialize best parameters
  best_params <- list(
    translation_x = 0, translation_y = 0, rotation = 0, scale = 1,
    stretch_x = 1.0, stretch_y = 1.0, keystone_h = 0, keystone_v = 0,
    shear_x = 0, shear_y = 0, overlap = 0
  )
  
  total_steps <- 0
  stage_start_time <- Sys.time()
  
  # STAGE 1: Coarse search for basic parameters only
  if (verbose) cat("\n=== STAGE 1: Coarse Basic Parameter Search ===\n")
  
  # Use coarser grids in quick mode for faster performance
  if (quick_mode) {
    translation_step <- 50  # Coarser: 50 pixel steps
    rotation_step <- 10     # Coarser: 10 degree steps
    scale_step <- 0.2       # Coarser: 0.2 scale steps
  } else {
    translation_step <- 25  # Normal: 25 pixel steps
    rotation_step <- 5      # Normal: 5 degree steps
    scale_step <- 0.1       # Normal: 0.1 scale steps
  }
  
  coarse_result <- grid_search_basic_params(
    points1, points2, 
    translation_range = seq(-200, 200, by = translation_step),
    rotation_range = seq(-20, 20, by = rotation_step),
    scale_range = seq(0.8, 1.2, by = scale_step),
    verbose = verbose, convergence_threshold = convergence_threshold
  )
  
  best_params <- update_best_params(best_params, coarse_result)
  total_steps <- total_steps + coarse_result$steps
  
  if (verbose) {
    elapsed <- as.numeric(difftime(Sys.time(), stage_start_time, units = "secs"))
    cat(sprintf("Stage 1 complete: %.1f%% overlap in %.1f seconds\n", 
               coarse_result$overlap, elapsed))
  }
  
  # STAGE 2: Fine-tune basic parameters
  if (verbose) cat("\n=== STAGE 2: Fine-tune Basic Parameters ===\n")
  stage_start_time <- Sys.time()
  
  fine_result <- refine_basic_params(
    points1, points2, coarse_result,
    verbose = verbose, convergence_threshold = convergence_threshold
  )
  
  best_params <- update_best_params(best_params, fine_result)
  total_steps <- total_steps + fine_result$steps
  
  if (verbose) {
    elapsed <- as.numeric(difftime(Sys.time(), stage_start_time, units = "secs"))
    cat(sprintf("Stage 2 complete: %.1f%% overlap in %.1f seconds\n", 
               fine_result$overlap, elapsed))
  }
  
  # STAGE 3 & 4: Advanced parameter optimization (if enabled)
  if (use_advanced_params) {
    
    # STAGE 3: Individual advanced parameter optimization
    if (verbose) cat("\n=== STAGE 3: Individual Advanced Parameter Optimization ===\n")
    stage_start_time <- Sys.time()
    
    advanced_result <- optimize_advanced_params_individual(
      points1, points2, best_params,
      verbose = verbose, convergence_threshold = convergence_threshold
    )
    
    best_params <- update_best_params(best_params, advanced_result)
    total_steps <- total_steps + advanced_result$steps
    
    if (verbose) {
      elapsed <- as.numeric(difftime(Sys.time(), stage_start_time, units = "secs"))
      cat(sprintf("Stage 3 complete: %.1f%% overlap in %.1f seconds\n", 
                 advanced_result$overlap, elapsed))
    }
    
    # STAGE 4: Joint fine-tuning of all parameters
    if (verbose) cat("\n=== STAGE 4: Joint Fine-tuning ===\n")
    stage_start_time <- Sys.time()
    
    joint_result <- joint_parameter_refinement(
      points1, points2, best_params,
      verbose = verbose, convergence_threshold = convergence_threshold
    )
    
    best_params <- update_best_params(best_params, joint_result)
    total_steps <- total_steps + joint_result$steps
    
    if (verbose) {
      elapsed <- as.numeric(difftime(Sys.time(), stage_start_time, units = "secs"))
      cat(sprintf("Stage 4 complete: %.1f%% overlap in %.1f seconds\n", 
                 joint_result$overlap, elapsed))
    }
  }
  
  if (verbose) {
    cat(sprintf("\n=== HIERARCHICAL OPTIMIZATION COMPLETE ===\n"))
    cat(sprintf("Final overlap: %.2f%% (Total steps: %d)\n", best_params$overlap, total_steps))
    cat(sprintf("Basic params: tx=%.1f, ty=%.1f, rot=%.2f°, scale=%.3f\n",
               best_params$translation_x, best_params$translation_y, 
               best_params$rotation, best_params$scale))
    if (use_advanced_params) {
      cat(sprintf("Advanced params: stretch_x=%.3f, stretch_y=%.3f\n",
                 best_params$stretch_x, best_params$stretch_y))
      cat(sprintf("                 keystone_h=%.3f, keystone_v=%.3f\n",
                 best_params$keystone_h, best_params$keystone_v))
      cat(sprintf("                 shear_x=%.3f, shear_y=%.3f\n",
                 best_params$shear_x, best_params$shear_y))
    }
  }
  
  return(list(
    translation = c(best_params$translation_x, best_params$translation_y),
    rotation = best_params$rotation,
    scale = best_params$scale,
    stretch_x = best_params$stretch_x,
    stretch_y = best_params$stretch_y,
    keystone_h = best_params$keystone_h,
    keystone_v = best_params$keystone_v,
    shear_x = best_params$shear_x,
    shear_y = best_params$shear_y,
    overlap_percentage = best_params$overlap,
    optimization_steps = total_steps
  ))
}

# ===== HIERARCHICAL OPTIMIZATION HELPER FUNCTIONS =====

# Update best parameters with new result
update_best_params <- function(best_params, new_result) {
  if (new_result$overlap > best_params$overlap) {
    # Update only the parameters that were optimized
    for (param_name in names(new_result)) {
      if (param_name %in% names(best_params)) {
        best_params[[param_name]] <- new_result[[param_name]]
      }
    }
  }
  return(best_params)
}

# Stage 1: Coarse search for basic parameters only
grid_search_basic_params <- function(points1, points2, translation_range, rotation_range, 
                                    scale_range, verbose = FALSE, convergence_threshold = 0.5) {
  
  best_overlap <- 0
  best_params <- list(translation_x = 0, translation_y = 0, rotation = 0, scale = 1)
  
  total_combinations <- length(translation_range)^2 * length(rotation_range) * length(scale_range)
  
  if (verbose) {
    cat(sprintf("  Testing %d basic parameter combinations...\n", total_combinations))
  }
  
  step_count <- 0
  progress_interval <- max(1, floor(total_combinations / 20))  # Update every 5%
  last_improvement_step <- 0
  
  # Grid search over basic parameter space
  for (tx in translation_range) {
    for (ty in translation_range) {
      for (rotation in rotation_range) {
        for (scale in scale_range) {
          
          step_count <- step_count + 1
          
          # Transform points with basic parameters only
          points2_transformed <- transform_points_basic(points2, tx, ty, rotation, scale)
          
          # Calculate overlap percentage
          overlap_pct <- calculate_temporal_overlap(points1, points2_transformed)
          
          # Update best parameters if this is better
          if (overlap_pct > best_overlap) {
            improvement <- overlap_pct - best_overlap
            best_overlap <- overlap_pct
            best_params <- list(
              translation_x = tx, translation_y = ty,
              rotation = rotation, scale = scale
            )
            last_improvement_step <- step_count
            
            if (verbose && improvement > convergence_threshold) {
              cat(sprintf("  New best: %.2f%% (+%.2f) at tx=%g, ty=%g, rot=%.1f, scale=%.2f\n",
                         overlap_pct, improvement, tx, ty, rotation, scale))
            }
          }
          
          # Show progress
          if (verbose && (step_count %% progress_interval == 0)) {
            progress <- round(100 * step_count / total_combinations)
            cat(sprintf("  Progress: %d%% (best: %.2f%%)\n", progress, best_overlap))
          }
          
          # Early termination if no improvement for a while
          if (step_count - last_improvement_step > total_combinations * 0.3) {
            if (verbose) cat("  Early termination - no significant improvement\n")
            break
          }
        }
        if (step_count - last_improvement_step > total_combinations * 0.3) break
      }
      if (step_count - last_improvement_step > total_combinations * 0.3) break
    }
    if (step_count - last_improvement_step > total_combinations * 0.3) break
  }
  
  result <- best_params
  result$overlap <- best_overlap
  result$steps <- step_count
  return(result)
}

# Stage 2: Fine-tune basic parameters
refine_basic_params <- function(points1, points2, coarse_result, verbose = FALSE, 
                              convergence_threshold = 0.1) {
  
  # Define fine search ranges around best coarse result
  fine_tx_range <- seq(coarse_result$translation_x - 25, coarse_result$translation_x + 25, by = 5)
  fine_ty_range <- seq(coarse_result$translation_y - 25, coarse_result$translation_y + 25, by = 5)
  fine_rot_range <- seq(coarse_result$rotation - 5, coarse_result$rotation + 5, by = 1)
  fine_scale_range <- seq(coarse_result$scale - 0.1, coarse_result$scale + 0.1, by = 0.02)
  
  # Clamp ranges to reasonable bounds
  fine_tx_range <- fine_tx_range[fine_tx_range >= -300 & fine_tx_range <= 300]
  fine_ty_range <- fine_ty_range[fine_ty_range >= -300 & fine_ty_range <= 300]
  fine_rot_range <- fine_rot_range[fine_rot_range >= -30 & fine_rot_range <= 30]
  fine_scale_range <- fine_scale_range[fine_scale_range >= 0.5 & fine_scale_range <= 2.0]
  
  return(grid_search_basic_params(points1, points2, fine_tx_range, fine_rot_range, 
                                 fine_scale_range, verbose, convergence_threshold))
}

# Stage 3: Individual advanced parameter optimization
optimize_advanced_params_individual <- function(points1, points2, base_params, 
                                               verbose = FALSE, convergence_threshold = 0.1) {
  
  best_params <- base_params
  total_steps <- 0
  
  # Define smart parameter ranges for advanced parameters (small corrections)
  advanced_param_ranges <- list(
    stretch_x = seq(0.95, 1.05, by = 0.01),
    stretch_y = seq(0.95, 1.05, by = 0.01),
    keystone_h = seq(-0.1, 0.1, by = 0.02),
    keystone_v = seq(-0.1, 0.1, by = 0.02),
    shear_x = seq(-0.1, 0.1, by = 0.02),
    shear_y = seq(-0.1, 0.1, by = 0.02)
  )
  
  # Optimize each advanced parameter individually
  for (param_name in names(advanced_param_ranges)) {
    if (verbose) cat(sprintf("  Optimizing %s...\n", param_name))
    
    param_range <- advanced_param_ranges[[param_name]]
    best_value <- best_params[[param_name]]
    best_overlap_for_param <- best_params$overlap
    
    for (value in param_range) {
      total_steps <- total_steps + 1
      
      # Create test parameters
      test_params <- best_params
      test_params[[param_name]] <- value
      
      # Transform points with all current parameters
      points2_transformed <- transform_points_advanced(
        points2, test_params$translation_x, test_params$translation_y,
        test_params$rotation, test_params$scale, test_params$stretch_x,
        test_params$stretch_y, test_params$keystone_h, test_params$keystone_v,
        test_params$shear_x, test_params$shear_y
      )
      
      overlap_pct <- calculate_temporal_overlap(points1, points2_transformed)
      
      if (overlap_pct > best_overlap_for_param) {
        improvement <- overlap_pct - best_overlap_for_param
        best_overlap_for_param <- overlap_pct
        best_value <- value
        if (verbose && improvement > convergence_threshold) {
          cat(sprintf("    %s: %.3f -> %.2f%% overlap (+%.2f)\n", 
                     param_name, value, overlap_pct, overlap_pct - best_params$overlap))
        }
      }
    }
    
    # Update best parameters
    best_params[[param_name]] <- best_value
    best_params$overlap <- best_overlap_for_param
  }
  
  best_params$steps <- total_steps
  return(best_params)
}

# Stage 4: Joint fine-tuning of all parameters
joint_parameter_refinement <- function(points1, points2, base_params, verbose = FALSE, 
                                     convergence_threshold = 0.05) {
  
  best_params <- base_params
  total_steps <- 0
  max_iterations <- 100  # Limit iterations for joint optimization
  
  if (verbose) cat("  Joint fine-tuning of all parameters...\n")
  
  # Define small refinement ranges around current best values
  refinement_ranges <- list(
    translation_x = seq(-10, 10, by = 2),
    translation_y = seq(-10, 10, by = 2),
    rotation = seq(-2, 2, by = 0.5),
    scale = seq(-0.05, 0.05, by = 0.01),
    stretch_x = seq(-0.02, 0.02, by = 0.005),
    stretch_y = seq(-0.02, 0.02, by = 0.005),
    keystone_h = seq(-0.02, 0.02, by = 0.01),
    keystone_v = seq(-0.02, 0.02, by = 0.01),
    shear_x = seq(-0.02, 0.02, by = 0.01),
    shear_y = seq(-0.02, 0.02, by = 0.01)
  )
  
  # Iterative refinement: adjust one parameter at a time
  improved <- TRUE
  iteration <- 0
  
  while (improved && iteration < max_iterations) {
    improved <- FALSE
    iteration <- iteration + 1
    
    for (param_name in names(refinement_ranges)) {
      current_value <- best_params[[param_name]]
      
      for (delta in refinement_ranges[[param_name]]) {
        total_steps <- total_steps + 1
        
        # Create test parameters
        test_params <- best_params
        test_params[[param_name]] <- current_value + delta
        
        # Apply reasonable bounds
        test_params <- clamp_parameters(test_params)
        
        # Transform points
        points2_transformed <- transform_points_advanced(
          points2, test_params$translation_x, test_params$translation_y,
          test_params$rotation, test_params$scale, test_params$stretch_x,
          test_params$stretch_y, test_params$keystone_h, test_params$keystone_v,
          test_params$shear_x, test_params$shear_y
        )
        
        overlap_pct <- calculate_temporal_overlap(points1, points2_transformed)
        
        if (overlap_pct > best_params$overlap) {
          improvement <- overlap_pct - best_params$overlap
          best_params <- test_params
          best_params$overlap <- overlap_pct
          improved <- TRUE
          
          if (verbose && (iteration <= 5 || improvement > convergence_threshold)) {  # Only show first few iterations or big improvements
            cat(sprintf("    Iter %d: %s %.3f -> %.2f%% overlap (+%.3f)\n", 
                       iteration, param_name, test_params[[param_name]], overlap_pct, improvement))
          }
        }
      }
    }
    
    if (verbose && iteration %% 10 == 0) {
      cat(sprintf("    Joint refinement iteration %d, best: %.2f%%\n", iteration, best_params$overlap))
    }
  }
  
  if (verbose) {
    cat(sprintf("  Joint refinement complete after %d iterations\n", iteration))
  }
  
  best_params$steps <- total_steps
  return(best_params)
}

# Basic transformation function (4 parameters only)
transform_points_basic <- function(points, translation_x, translation_y, rotation, scale) {
  if (nrow(points) == 0) return(points)
  
  theta <- rotation * pi / 180
  center_x <- mean(points$x)
  center_y <- mean(points$y)
  
  # Center, rotate, scale, translate
  points_centered <- points
  points_centered$x <- points$x - center_x
  points_centered$y <- points$y - center_y
  
  # Rotation
  cos_theta <- cos(theta)
  sin_theta <- sin(theta)
  x_rot <- points_centered$x * cos_theta - points_centered$y * sin_theta
  y_rot <- points_centered$x * sin_theta + points_centered$y * cos_theta
  
  # Scale and translate
  points$x <- x_rot * scale + center_x + translation_x
  points$y <- y_rot * scale + center_y + translation_y
  
  return(points)
}

# Advanced transformation function (all 10 parameters)
transform_points_advanced <- function(points, translation_x, translation_y, rotation, scale,
                                    stretch_x, stretch_y, keystone_h, keystone_v, shear_x, shear_y) {
  if (nrow(points) == 0) return(points)
  
  theta <- rotation * pi / 180
  center_x <- mean(points$x)
  center_y <- mean(points$y)
  
  # Apply transformations in order: centering -> stretching -> shear -> keystone -> rotation -> scale -> translation
  points_centered <- points
  points_centered$x <- points$x - center_x
  points_centered$y <- points$y - center_y
  
  # 1. Stretching
  x_stretch <- points_centered$x * stretch_x
  y_stretch <- points_centered$y * stretch_y
  
  # 2. Shear
  x_shear <- x_stretch + shear_x * y_stretch
  y_shear <- shear_y * x_stretch + y_stretch
  
  # 3. Keystone (normalized)
  x_norm <- x_shear / (abs(max(abs(x_shear), na.rm = TRUE)) + 1e-6)
  y_norm <- y_shear / (abs(max(abs(y_shear), na.rm = TRUE)) + 1e-6)
  x_keystone <- x_shear * (1 + keystone_h * y_norm)
  y_keystone <- y_shear * (1 + keystone_v * x_norm)
  
  # 4. Rotation
  cos_theta <- cos(theta)
  sin_theta <- sin(theta)
  x_rot <- x_keystone * cos_theta - y_keystone * sin_theta
  y_rot <- x_keystone * sin_theta + y_keystone * cos_theta
  
  # 5. Scale and translate
  points$x <- x_rot * scale + center_x + translation_x
  points$y <- y_rot * scale + center_y + translation_y
  
  return(points)
}

# Clamp parameters to reasonable bounds
clamp_parameters <- function(params) {
  params$translation_x <- pmax(-500, pmin(500, params$translation_x))
  params$translation_y <- pmax(-500, pmin(500, params$translation_y))
  params$rotation <- pmax(-180, pmin(180, params$rotation))
  params$scale <- pmax(0.3, pmin(3.0, params$scale))
  params$stretch_x <- pmax(0.5, pmin(2.0, params$stretch_x))
  params$stretch_y <- pmax(0.5, pmin(2.0, params$stretch_y))
  params$keystone_h <- pmax(-0.5, pmin(0.5, params$keystone_h))
  params$keystone_v <- pmax(-0.5, pmin(0.5, params$keystone_v))
  params$shear_x <- pmax(-0.5, pmin(0.5, params$shear_x))
  params$shear_y <- pmax(-0.5, pmin(0.5, params$shear_y))
  return(params)
}

# Legacy function for backward compatibility
grid_search_alignment <- function(points1, points2, 
                                 translation_range = NULL, 
                                 translation_range_x = NULL, 
                                 translation_range_y = NULL,
                                 rotation_range, scale_range, verbose = FALSE) {
  
  # Handle translation ranges (allow separate x,y ranges for fine search)
  if (is.null(translation_range_x)) translation_range_x <- translation_range
  if (is.null(translation_range_y)) translation_range_y <- translation_range
  
  return(grid_search_basic_params(points1, points2, translation_range_x, 
                                 rotation_range, scale_range, verbose))
}

# Extract key features from root system
extract_root_features <- function(rsml_data) {
  features <- list()
  feature_idx <- 1
  
  for (plant in rsml_data$plants) {
    for (root in plant$roots) {
      if (length(root$points) > 0) {
        # Root tip
        features[[feature_idx]] <- list(
          type = "tip",
          point = root$points[[length(root$points)]],
          root_id = root$id
        )
        feature_idx <- feature_idx + 1
        
        # Root base
        features[[feature_idx]] <- list(
          type = "base",
          point = root$points[[1]],
          root_id = root$id
        )
        feature_idx <- feature_idx + 1
        
        # Branch points (simplified - where child roots connect)
        if (!is.na(root$parent)) {
          features[[feature_idx]] <- list(
            type = "branch",
            point = root$points[[1]],
            root_id = root$id,
            parent_id = root$parent
          )
          feature_idx <- feature_idx + 1
        }
      }
    }
  }
  
  return(features)
}

# Match features between two root systems
match_root_features <- function(features1, features2) {
  matches <- list()
  match_idx <- 1
  
  # Simple nearest neighbor matching by feature type
  for (f1 in features1) {
    best_match <- NULL
    min_dist <- Inf
    
    for (f2 in features2) {
      if (f1$type == f2$type) {
        dist <- sqrt((f1$point[1] - f2$point[1])^2 + (f1$point[2] - f2$point[2])^2)
        if (dist < min_dist) {
          min_dist <- dist
          best_match <- f2
        }
      }
    }
    
    if (!is.null(best_match) && min_dist < 100) {  # Distance threshold
      matches[[match_idx]] <- list(
        point1 = f1$point,
        point2 = best_match$point,
        type = f1$type,
        distance = min_dist
      )
      match_idx <- match_idx + 1
    }
  }
  
  return(matches)
}

# Calculate temporal overlap for root growth data
# Time 1 points should be a subset of Time 2 points (since plant grew)
calculate_temporal_overlap <- function(points1, points2_transformed, threshold = 12) {
  if (nrow(points1) == 0 || nrow(points2_transformed) == 0) {
    return(0)
  }
  
  # For each Time 1 point, find the closest Time 2 point
  overlapping_count <- 0
  
  for (i in 1:nrow(points1)) {
    # Calculate distances to all Time 2 points
    distances <- sqrt((points1$x[i] - points2_transformed$x)^2 + 
                     (points1$y[i] - points2_transformed$y)^2)
    
    # Check if any Time 2 point is within threshold
    if (min(distances) <= threshold) {
      overlapping_count <- overlapping_count + 1
    }
  }
  
  # Return percentage of Time 1 points that have matches in Time 2
  overlap_percentage <- (overlapping_count / nrow(points1)) * 100
  return(overlap_percentage)
}

# Calculate overlay statistics (updated to use temporal overlap)
calculate_overlay_stats <- function(rsml1_data, rsml2_data, transform_params, threshold = 12) {
  points1 <- extract_root_points(rsml1_data)
  points2 <- extract_root_points(rsml2_data)
  
  # Transform points2
  points2_transformed <- transform_points(
    points2,
    transform_params$translation_x,
    transform_params$translation_y,
    transform_params$rotation,
    transform_params$scale
  )
  
  # Calculate temporal overlap (Time 1 should be subset of Time 2) with specified threshold
  overlap_percentage <- calculate_temporal_overlap(points1, points2_transformed, threshold = threshold)
  
  return(list(
    overlap_percentage = overlap_percentage,
    points1_count = nrow(points1),
    points2_count = nrow(points2),
    transform_params = transform_params
  ))
}

# Create root structure visualization plot
create_root_structure_plot <- function(rsml1_data, rsml2_data, transform_params = NULL, show_aligned = TRUE) {
  # Extract points
  points1 <- extract_root_points(rsml1_data)
  points2 <- extract_root_points(rsml2_data)
  
  # Apply transformation if provided
  if (!is.null(transform_params) && show_aligned) {
    points2 <- transform_points(
      points2,
      transform_params$translation_x,
      transform_params$translation_y,
      transform_params$rotation,
      transform_params$scale
    )
  }
  
  # Combine data
  points1$timepoint <- "Time 1"
  points2$timepoint <- ifelse(show_aligned && !is.null(transform_params), "Time 2 (Aligned)", "Time 2")
  combined_points <- rbind(points1, points2)
  
  # Create plot
  p <- ggplot(combined_points, aes(x = x, y = -y, color = timepoint)) +
    geom_point(alpha = 0.6, size = 1.2) +
    scale_color_manual(values = c("Time 1" = "red", "Time 2" = "blue", "Time 2 (Aligned)" = "darkblue")) +
    labs(title = "Root System Structure",
         x = "X Position (pixels)",
         y = "Y Position (pixels)",
         color = "Dataset") +
    theme_minimal() +
    theme(aspect.ratio = 1)
  
  return(p)
}

# Generate analysis report data
generate_report_data <- function(rsml1_data, rsml2_data, transform_params, threshold = 12) {
  # Calculate metrics
  length1 <- calculate_root_length(rsml1_data)
  length2 <- calculate_root_length(rsml2_data)
  
  # Count roots
  root_count1 <- sum(sapply(rsml1_data$plants, function(p) length(p$roots)))
  root_count2 <- sum(sapply(rsml2_data$plants, function(p) length(p$roots)))
  
  # Calculate overlay stats with specified threshold
  overlay_stats <- calculate_overlay_stats(rsml1_data, rsml2_data, transform_params, threshold = threshold)
  
  report_data <- list(
    date = Sys.Date(),
    time_step1 = list(
      total_length = length1,
      root_count = root_count1,
      metadata = rsml1_data$metadata
    ),
    time_step2 = list(
      total_length = length2,
      root_count = root_count2,
      metadata = rsml2_data$metadata
    ),
    growth = list(
      length_change = length2 - length1,
      growth_rate = ((length2 - length1) / length1) * 100,
      root_count_change = root_count2 - root_count1
    ),
    alignment = list(
      translation_x = transform_params$translation_x,
      translation_y = transform_params$translation_y,
      rotation = transform_params$rotation,
      scale = transform_params$scale,
      overlap_percentage = overlay_stats$overlap_percentage
    )
  )
  
  return(report_data)
}

# Calculate spatial distribution
calculate_spatial_distribution <- function(rsml_data) {
  points <- extract_root_points(rsml_data)
  
  if (nrow(points) == 0) {
    return(list(
      centroid = c(0, 0),
      spread_x = 0,
      spread_y = 0,
      convex_hull_area = 0
    ))
  }
  
  centroid <- colMeans(points)
  spread_x <- sd(points$x)
  spread_y <- sd(points$y)
  
  # Calculate convex hull area (simplified)
  hull_area <- 0
  if (nrow(points) >= 3) {
    # Use chull for convex hull
    hull_indices <- chull(points)
    hull_points <- points[hull_indices, ]
    
    # Calculate area using shoelace formula
    n <- nrow(hull_points)
    area <- 0
    for (i in 1:n) {
      j <- ifelse(i == n, 1, i + 1)
      area <- area + hull_points[i, 1] * hull_points[j, 2]
      area <- area - hull_points[j, 1] * hull_points[i, 2]
    }
    hull_area <- abs(area) / 2
  }
  
  return(list(
    centroid = centroid,
    spread_x = spread_x,
    spread_y = spread_y,
    convex_hull_area = hull_area
  ))
}

# ===== PROGRESSIVE ROW-BY-ROW ALIGNMENT FUNCTIONS =====

# Split root points into horizontal rows (Y-coordinate bands)
# Now uses much finer rows (20-30 pixels) to capture camera angle distortions
split_points_into_rows <- function(points, row_height = 25) {
  if (nrow(points) == 0) {
    return(list())
  }
  
  # Find Y coordinate range
  y_min <- min(points$y)
  y_max <- max(points$y)
  
  # Create row boundaries
  row_boundaries <- seq(y_min, y_max + row_height, by = row_height)
  
  rows <- list()
  for (i in 1:(length(row_boundaries) - 1)) {
    row_start <- row_boundaries[i]
    row_end <- row_boundaries[i + 1]
    
    # Extract points in this row
    row_points <- points[points$y >= row_start & points$y < row_end, ]
    
    if (nrow(row_points) > 0) {
      rows[[i]] <- list(
        row_index = i,
        y_range = c(row_start, row_end),
        points = row_points,
        point_count = nrow(row_points)
      )
    }
  }
  
  # Remove empty rows
  rows <- rows[!sapply(rows, is.null)]
  
  return(rows)
}

# Progressive row-by-row alignment for temporal root growth data
# Implements biologically-informed alignment: s1 (smaller) should be contained within s4 (larger with growth)
# ENHANCED: Now uses fine-grained rows (20-30 pixels) to better capture camera angle distortions
# that cause misalignment in the middle sections of root systems
progressive_row_alignment <- function(rsml1_data, rsml2_data, row_height = NULL, verbose = TRUE) {
  
  # Extract points from both time steps
  points1 <- extract_root_points(rsml1_data)  # Earlier time point (s1)
  points2 <- extract_root_points(rsml2_data)  # Later time point (s4)
  
  if (nrow(points1) == 0 || nrow(points2) == 0) {
    warning("One or both datasets have no points. Cannot perform progressive alignment.")
    return(list(
      translation = c(0, 0),
      rotation = 0,
      scale = 1,
      stretch_x = 1.0, stretch_y = 1.0,
      keystone_h = 0, keystone_v = 0,
      shear_x = 0, shear_y = 0,
      overlap_percentage = 0,
      optimization_steps = 0,
      row_results = list(),
      method = "progressive_row_alignment"
    ))
  }
  
  # Adaptive row height calculation if not specified
  if (is.null(row_height)) {
    y_range1 <- max(points1$y) - min(points1$y)
    y_range2 <- max(points2$y) - min(points2$y)
    max_y_range <- max(y_range1, y_range2)
    
    # Target much finer rows (30-60) to capture gradual camera angle changes
    # This helps with distortions caused by camera perspective differences between timepoints
    # Using finer rows (20-30 pixels) better captures mid-range distortions that coarser rows miss
    target_rows <- min(60, max(30, nrow(points1) / 3))  # At least 3 points per row on average
    row_height <- max(20, min(30, ceiling(max_y_range / target_rows)))  # 20-30 pixel rows for fine-grained alignment
    
    if (verbose) {
      cat("Adaptive row height calculation:\n")
      cat(sprintf("  Y range: %.0f pixels, Target rows: %.0f, Calculated height: %d\n", 
                 max_y_range, target_rows, row_height))
    }
  }
  
  if (verbose) {
    cat("Starting progressive row-by-row alignment...\n")
    cat(sprintf("Time 1 points: %d, Time 2 points: %d\n", nrow(points1), nrow(points2)))
    cat(sprintf("Using row height: %d pixels\n", row_height))
  }
  
  # Split both point sets into rows
  rows1 <- split_points_into_rows(points1, row_height)
  rows2 <- split_points_into_rows(points2, row_height)
  
  if (verbose) {
    cat(sprintf("Time 1 rows: %d, Time 2 rows: %d\n", length(rows1), length(rows2)))
  }
  
  # Store results for each row
  row_results <- list()
  param_history <- list()
  total_steps <- 0
  
  # Initialize best global parameters
  best_global_params <- list(
    translation_x = 0, translation_y = 0, rotation = 0, scale = 1,
    stretch_x = 1.0, stretch_y = 1.0, keystone_h = 0, keystone_v = 0,
    shear_x = 0, shear_y = 0, overlap = 0
  )
  
  # Determine alignment range: focus on rows where both time points have data
  # Start from top (roots begin) and work downward
  min_row <- min(c(sapply(rows1, function(r) r$row_index), sapply(rows2, function(r) r$row_index)))
  max_row1 <- max(sapply(rows1, function(r) r$row_index))
  max_row2 <- max(sapply(rows2, function(r) r$row_index))
  
  # Process rows progressively from top to bottom
  for (row_idx in min_row:max_row1) {
    
    # Find corresponding rows in both datasets
    row1 <- NULL
    row2 <- NULL
    
    for (r in rows1) {
      if (r$row_index == row_idx) {
        row1 <- r
        break
      }
    }
    
    for (r in rows2) {
      if (r$row_index == row_idx) {
        row2 <- r
        break
      }
    }
    
    # Skip if either row is missing or has insufficient points
    min_points_threshold <- max(3, floor(nrow(points1) / length(rows1) * 0.5))  # Adaptive threshold
    if (is.null(row1) || is.null(row2) || 
        nrow(row1$points) < min_points_threshold || nrow(row2$points) < min_points_threshold) {
      
      if (verbose) {
        cat(sprintf("Skipping row %d: insufficient points (t1=%d, t2=%d, min=%d)\n", 
                   row_idx, 
                   ifelse(is.null(row1), 0, nrow(row1$points)),
                   ifelse(is.null(row2), 0, nrow(row2$points)),
                   min_points_threshold))
      }
      next
    }
    
    if (verbose) {
      cat(sprintf("\nProcessing row %d: Y[%.1f-%.1f], points t1=%d, t2=%d\n", 
                 row_idx, row1$y_range[1], row1$y_range[2], 
                 nrow(row1$points), nrow(row2$points)))
    }
    
    # Perform alignment optimization for this specific row
    row_alignment <- optimize_row_alignment(
      row1$points, row2$points, 
      previous_params = if(length(param_history) > 0) param_history[[length(param_history)]] else NULL,
      verbose = FALSE
    )
    
    total_steps <- total_steps + row_alignment$steps
    
    # Store row result
    row_results[[length(row_results) + 1]] <- list(
      row_index = row_idx,
      y_range = row1$y_range,
      points1_count = nrow(row1$points),
      points2_count = nrow(row2$points),
      overlap = row_alignment$overlap,
      params = row_alignment
    )
    
    # Update parameter history
    param_history[[length(param_history) + 1]] <- row_alignment
    
    if (verbose) {
      cat(sprintf("  Row %d alignment: %.1f%% overlap, tx=%.1f, ty=%.1f, rot=%.2f°, scale=%.3f\n",
                 row_idx, row_alignment$overlap, row_alignment$translation_x, 
                 row_alignment$translation_y, row_alignment$rotation, row_alignment$scale))
    }
  }
  
  # Aggregate results to find best overall parameters
  if (length(param_history) > 0) {
    best_global_params <- aggregate_row_parameters(param_history, verbose = verbose)
  } else {
    # Fallback: No rows could be processed, use standard alignment on full dataset
    if (verbose) {
      cat("No rows could be processed individually. Falling back to standard alignment on full dataset.\n")
    }
    
    fallback_result <- grid_search_basic_params(
      points1, points2, 
      translation_range = seq(-200, 200, by = 50),
      rotation_range = seq(-15, 15, by = 5),
      scale_range = seq(0.7, 1.3, by = 0.1),
      verbose = verbose, 
      convergence_threshold = 0.5
    )
    
    best_global_params$translation_x <- fallback_result$translation_x
    best_global_params$translation_y <- fallback_result$translation_y
    best_global_params$rotation <- fallback_result$rotation
    best_global_params$scale <- fallback_result$scale
    best_global_params$overlap <- fallback_result$overlap
    total_steps <- fallback_result$steps
  }
  
  # Calculate final overlap with aggregated parameters
  points2_transformed <- transform_points_advanced(
    points2, best_global_params$translation_x, best_global_params$translation_y,
    best_global_params$rotation, best_global_params$scale, best_global_params$stretch_x,
    best_global_params$stretch_y, best_global_params$keystone_h, best_global_params$keystone_v,
    best_global_params$shear_x, best_global_params$shear_y
  )
  
  final_overlap <- calculate_temporal_overlap(points1, points2_transformed)
  
  # Post-process: Try fine-tuning the aggregated parameters on the full dataset
  if (length(param_history) > 0 && final_overlap < max(sapply(param_history, function(p) p$overlap))) {
    if (verbose) {
      cat("Fine-tuning aggregated parameters on full dataset...\n")
    }
    
    # Fine-tune around the aggregated parameters
    refined_result <- grid_search_basic_params(
      points1, points2, 
      translation_range = seq(best_global_params$translation_x - 25, best_global_params$translation_x + 25, by = 5),
      rotation_range = seq(best_global_params$rotation - 3, best_global_params$rotation + 3, by = 1),
      scale_range = seq(max(0.5, best_global_params$scale - 0.1), min(2.0, best_global_params$scale + 0.1), by = 0.02),
      verbose = FALSE, 
      convergence_threshold = 0.1
    )
    
    if (refined_result$overlap > final_overlap) {
      best_global_params$translation_x <- refined_result$translation_x
      best_global_params$translation_y <- refined_result$translation_y
      best_global_params$rotation <- refined_result$rotation
      best_global_params$scale <- refined_result$scale
      
      # Recalculate final overlap
      points2_transformed <- transform_points_basic(
        points2, refined_result$translation_x, refined_result$translation_y,
        refined_result$rotation, refined_result$scale
      )
      final_overlap <- calculate_temporal_overlap(points1, points2_transformed)
      total_steps <- total_steps + refined_result$steps
      
      if (verbose) {
        cat(sprintf("Refined parameters improved overlap to %.2f%%\n", final_overlap))
      }
    }
  }
  
  if (verbose) {
    cat(sprintf("\n=== PROGRESSIVE ROW ALIGNMENT COMPLETE ===\n"))
    cat(sprintf("Processed %d rows, Final overlap: %.2f%% (Total steps: %d)\n", 
               length(row_results), final_overlap, total_steps))
    cat(sprintf("Aggregated params: tx=%.1f, ty=%.1f, rot=%.2f°, scale=%.3f\n",
               best_global_params$translation_x, best_global_params$translation_y, 
               best_global_params$rotation, best_global_params$scale))
  }
  
  return(list(
    translation = c(best_global_params$translation_x, best_global_params$translation_y),
    rotation = best_global_params$rotation,
    scale = best_global_params$scale,
    stretch_x = best_global_params$stretch_x,
    stretch_y = best_global_params$stretch_y,
    keystone_h = best_global_params$keystone_h,
    keystone_v = best_global_params$keystone_v,
    shear_x = best_global_params$shear_x,
    shear_y = best_global_params$shear_y,
    overlap_percentage = final_overlap,
    optimization_steps = total_steps,
    row_results = row_results,
    param_history = param_history,
    method = "progressive_row_alignment"
  ))
}

# Optimize alignment for a single row of points
optimize_row_alignment <- function(row_points1, row_points2, previous_params = NULL, verbose = FALSE) {
  
  # Initialize search ranges based on previous parameters or defaults
  if (!is.null(previous_params)) {
    # Use previous row's parameters as starting point with smaller search range
    tx_range <- seq(previous_params$translation_x - 25, previous_params$translation_x + 25, by = 15)
    ty_range <- seq(previous_params$translation_y - 25, previous_params$translation_y + 25, by = 15)
    rot_range <- seq(previous_params$rotation - 4, previous_params$rotation + 4, by = 2)
    scale_range <- seq(max(0.5, previous_params$scale - 0.1), min(2.0, previous_params$scale + 0.1), by = 0.05)
  } else {
    # First row: broader but more focused search
    tx_range <- seq(-150, 150, by = 30)
    ty_range <- seq(-150, 150, by = 30)  
    rot_range <- seq(-12, 12, by = 6)
    scale_range <- seq(0.7, 1.3, by = 0.15)
  }
  
  # Clamp ranges to reasonable bounds
  tx_range <- tx_range[tx_range >= -300 & tx_range <= 300]
  ty_range <- ty_range[ty_range >= -300 & ty_range <= 300]
  rot_range <- rot_range[rot_range >= -30 & rot_range <= 30]
  scale_range <- scale_range[scale_range >= 0.5 & scale_range <= 2.0]
  
  best_overlap <- 0
  best_params <- list(translation_x = 0, translation_y = 0, rotation = 0, scale = 1,
                     stretch_x = 1.0, stretch_y = 1.0, keystone_h = 0, keystone_v = 0,
                     shear_x = 0, shear_y = 0)
  
  step_count <- 0
  
  # Grid search for this row
  for (tx in tx_range) {
    for (ty in ty_range) {
      for (rotation in rot_range) {
        for (scale in scale_range) {
          
          step_count <- step_count + 1
          
          # Transform row points
          row2_transformed <- transform_points_basic(row_points2, tx, ty, rotation, scale)
          
          # Calculate overlap for this row only
          overlap_pct <- calculate_temporal_overlap(row_points1, row2_transformed, threshold = 6)
          
          # Update best parameters if this is better
          if (overlap_pct > best_overlap) {
            best_overlap <- overlap_pct
            best_params$translation_x <- tx
            best_params$translation_y <- ty
            best_params$rotation <- rotation
            best_params$scale <- scale
          }
        }
      }
    }
  }
  
  result <- best_params
  result$overlap <- best_overlap
  result$steps <- step_count
  return(result)
}

# Aggregate parameters across rows to find best overall transformation
aggregate_row_parameters <- function(param_history, verbose = FALSE) {
  
  if (length(param_history) == 0) {
    return(list(
      translation_x = 0, translation_y = 0, rotation = 0, scale = 1,
      stretch_x = 1.0, stretch_y = 1.0, keystone_h = 0, keystone_v = 0,
      shear_x = 0, shear_y = 0
    ))
  }
  
  # Weight parameters by their overlap performance
  weights <- sapply(param_history, function(p) p$overlap)
  weights <- weights / sum(weights)  # Normalize weights
  
  if (verbose) {
    cat(sprintf("Aggregating parameters from %d rows with weights based on overlap performance\n", 
               length(param_history)))
  }
  
  # Calculate weighted averages
  translation_x <- sum(weights * sapply(param_history, function(p) p$translation_x))
  translation_y <- sum(weights * sapply(param_history, function(p) p$translation_y))
  rotation <- sum(weights * sapply(param_history, function(p) p$rotation))
  scale <- sum(weights * sapply(param_history, function(p) p$scale))
  
  # For advanced parameters, use simple averages (they should be small corrections)
  stretch_x <- mean(sapply(param_history, function(p) ifelse(is.null(p$stretch_x), 1.0, p$stretch_x)))
  stretch_y <- mean(sapply(param_history, function(p) ifelse(is.null(p$stretch_y), 1.0, p$stretch_y)))
  keystone_h <- mean(sapply(param_history, function(p) ifelse(is.null(p$keystone_h), 0, p$keystone_h)))
  keystone_v <- mean(sapply(param_history, function(p) ifelse(is.null(p$keystone_v), 0, p$keystone_v)))
  shear_x <- mean(sapply(param_history, function(p) ifelse(is.null(p$shear_x), 0, p$shear_x)))
  shear_y <- mean(sapply(param_history, function(p) ifelse(is.null(p$shear_y), 0, p$shear_y)))
  
  return(list(
    translation_x = translation_x,
    translation_y = translation_y,
    rotation = rotation,
    scale = scale,
    stretch_x = stretch_x,
    stretch_y = stretch_y,
    keystone_h = keystone_h,
    keystone_v = keystone_v,
    shear_x = shear_x,
    shear_y = shear_y
  ))
}

# ===== VISUALIZATION FUNCTIONS FOR PROGRESSIVE ALIGNMENT =====

# Create row-by-row alignment visualization plot
create_progressive_alignment_plot <- function(rsml1_data, rsml2_data, alignment_result, show_rows = TRUE) {
  
  # Extract points
  points1 <- extract_root_points(rsml1_data)
  points2 <- extract_root_points(rsml2_data)
  
  if (nrow(points1) == 0 || nrow(points2) == 0) {
    return(ggplot() + 
           labs(title = "No data available for visualization") + 
           theme_minimal())
  }
  
  # Apply final transformation to points2
  if (!is.null(alignment_result) && alignment_result$method == "progressive_row_alignment") {
    points2_aligned <- transform_points_advanced(
      points2, alignment_result$translation[1], alignment_result$translation[2],
      alignment_result$rotation, alignment_result$scale, alignment_result$stretch_x,
      alignment_result$stretch_y, alignment_result$keystone_h, alignment_result$keystone_v,
      alignment_result$shear_x, alignment_result$shear_y
    )
  } else {
    points2_aligned <- points2
  }
  
  # Prepare data for plotting
  points1$timepoint <- "Time 1 (s1)"
  points1$method <- "Original"
  points2$timepoint <- "Time 2 (s4) - Original"
  points2$method <- "Original"
  points2_aligned$timepoint <- "Time 2 (s4) - Aligned"
  points2_aligned$method <- "Progressive Aligned"
  
  # Combine data
  plot_data <- rbind(
    points1[, c("x", "y", "timepoint", "method")],
    points2[, c("x", "y", "timepoint", "method")],
    points2_aligned[, c("x", "y", "timepoint", "method")]
  )
  
  # Create base plot
  p <- ggplot(plot_data, aes(x = x, y = -y, color = timepoint)) +
    geom_point(alpha = 0.6, size = 1.2) +
    scale_color_manual(values = c(
      "Time 1 (s1)" = "red", 
      "Time 2 (s4) - Original" = "lightblue", 
      "Time 2 (s4) - Aligned" = "darkblue"
    )) +
    labs(title = "Progressive Row-by-Row Alignment Results",
         subtitle = paste("Final Overlap:", sprintf("%.1f%%", alignment_result$overlap_percentage)),
         x = "X Position (pixels)",
         y = "Y Position (pixels)",
         color = "Dataset") +
    theme_minimal() +
    theme(aspect.ratio = 1)
  
  # Add row boundaries if requested and alignment_result contains row information
  if (show_rows && !is.null(alignment_result$row_results) && length(alignment_result$row_results) > 0) {
    
    # Extract Y boundaries from row results
    y_boundaries <- unique(unlist(lapply(alignment_result$row_results, function(r) r$y_range)))
    y_boundaries <- sort(y_boundaries)
    
    # Add horizontal lines for row boundaries
    for (y_bound in y_boundaries) {
      p <- p + geom_hline(yintercept = -y_bound, linetype = "dashed", alpha = 0.3, color = "gray50")
    }
    
    # Add row annotation
    p <- p + 
      labs(subtitle = paste("Final Overlap:", sprintf("%.1f%% ", alignment_result$overlap_percentage),
                           "| Rows processed:", length(alignment_result$row_results)))
  }
  
  return(p)
}

# Create row performance summary plot
create_row_performance_plot <- function(alignment_result) {
  
  if (is.null(alignment_result$row_results) || length(alignment_result$row_results) == 0) {
    return(ggplot() + 
           labs(title = "No row data available") + 
           theme_minimal())
  }
  
  # Extract row performance data
  row_data <- data.frame(
    row_index = sapply(alignment_result$row_results, function(r) r$row_index),
    y_center = sapply(alignment_result$row_results, function(r) mean(r$y_range)),
    overlap = sapply(alignment_result$row_results, function(r) r$overlap),
    points1_count = sapply(alignment_result$row_results, function(r) r$points1_count),
    points2_count = sapply(alignment_result$row_results, function(r) r$points2_count),
    translation_x = sapply(alignment_result$row_results, function(r) r$params$translation_x),
    translation_y = sapply(alignment_result$row_results, function(r) r$params$translation_y),
    rotation = sapply(alignment_result$row_results, function(r) r$params$rotation),
    scale = sapply(alignment_result$row_results, function(r) r$params$scale)
  )
  
  # Create overlap performance plot
  p1 <- ggplot(row_data, aes(x = row_index, y = overlap)) +
    geom_line(color = "blue", size = 1) +
    geom_point(aes(size = points1_count), color = "darkblue", alpha = 0.7) +
    labs(title = "Row-by-Row Alignment Performance",
         x = "Row Index (Top to Bottom)",
         y = "Overlap Percentage (%)",
         size = "Points (s1)") +
    theme_minimal() +
    scale_size_continuous(range = c(2, 6))
  
  # Create parameter evolution plot
  param_data_long <- tidyr::gather(row_data, parameter, value, 
                                  translation_x, translation_y, rotation, scale)
  
  p2 <- ggplot(param_data_long, aes(x = row_index, y = value, color = parameter)) +
    geom_line(size = 1) +
    geom_point(size = 2, alpha = 0.7) +
    facet_wrap(~parameter, scales = "free_y", nrow = 2) +
    labs(title = "Parameter Evolution Across Rows",
         x = "Row Index (Top to Bottom)",
         y = "Parameter Value",
         color = "Parameter") +
    theme_minimal() +
    theme(legend.position = "none")
  
  # Combine plots
  combined_plot <- gridExtra::grid.arrange(p1, p2, nrow = 2, heights = c(1, 1.2))
  
  return(combined_plot)
}

# Summary statistics for progressive alignment
summarize_progressive_alignment <- function(alignment_result) {
  
  if (is.null(alignment_result$row_results) || length(alignment_result$row_results) == 0) {
    return(list(
      total_rows = 0,
      avg_overlap = 0,
      best_row_overlap = 0,
      worst_row_overlap = 0,
      parameter_stability = list()
    ))
  }
  
  # Extract performance metrics
  row_overlaps <- sapply(alignment_result$row_results, function(r) r$overlap)
  row_translations_x <- sapply(alignment_result$row_results, function(r) r$params$translation_x)
  row_translations_y <- sapply(alignment_result$row_results, function(r) r$params$translation_y)
  row_rotations <- sapply(alignment_result$row_results, function(r) r$params$rotation)
  row_scales <- sapply(alignment_result$row_results, function(r) r$params$scale)
  
  return(list(
    total_rows = length(alignment_result$row_results),
    avg_overlap = mean(row_overlaps),
    best_row_overlap = max(row_overlaps),
    worst_row_overlap = min(row_overlaps),
    parameter_stability = list(
      translation_x_sd = sd(row_translations_x),
      translation_y_sd = sd(row_translations_y),
      rotation_sd = sd(row_rotations),
      scale_sd = sd(row_scales)
    ),
    final_overlap = alignment_result$overlap_percentage,
    optimization_steps = alignment_result$optimization_steps
  ))
}

# ===== DIRECT ROOT-TO-ROOT MAPPING ALIGNMENT =====

# Direct root-to-root mapping alignment - maps each Time 2 root to its corresponding Time 1 root
direct_root_mapping <- function(rsml1_data, rsml2_data, verbose = TRUE) {
  
  if (verbose) cat("Starting direct root-to-root mapping alignment...\n")
  
  # Extract root systems with individual root identification
  roots1 <- extract_individual_roots(rsml1_data)  # Time 1 roots
  roots2 <- extract_individual_roots(rsml2_data)  # Time 2 roots
  
  if (length(roots1) == 0 || length(roots2) == 0) {
    warning("One or both datasets have no identifiable roots. Cannot perform direct mapping.")
    return(list(
      translation_x = 0, translation_y = 0, rotation = 0, scale = 1,
      stretch_x = 1.0, stretch_y = 1.0, keystone_h = 0, keystone_v = 0,
      shear_x = 0, shear_y = 0,
      overlap_percentage = 0,
      root_correspondences = list(),
      method = "direct_root_mapping"
    ))
  }
  
  if (verbose) {
    cat(sprintf("Time 1 roots: %d, Time 2 roots: %d\n", length(roots1), length(roots2)))
  }
  
  # Find root correspondences based on proximity and characteristics
  correspondences <- find_root_correspondences(roots1, roots2, verbose = verbose)
  
  if (length(correspondences) == 0) {
    warning("No root correspondences found. Cannot perform direct mapping.")
    return(list(
      translation_x = 0, translation_y = 0, rotation = 0, scale = 1,
      stretch_x = 1.0, stretch_y = 1.0, keystone_h = 0, keystone_v = 0,
      shear_x = 0, shear_y = 0,
      overlap_percentage = 0,
      root_correspondences = list(),
      method = "direct_root_mapping"
    ))
  }
  
  # Calculate direct mapping transformations
  mapping_result <- calculate_direct_mapping(correspondences, verbose = verbose)
  
  if (verbose) {
    cat(sprintf("Successfully mapped %d root pairs\n", length(correspondences)))
    cat(sprintf("Average translation: (%.1f, %.1f) pixels\n", 
               mapping_result$translation_x, mapping_result$translation_y))
    cat(sprintf("Final overlap: %.1f%%\n", mapping_result$overlap_percentage))
  }
  
  # Return transformation parameters
  return(list(
    translation_x = mapping_result$translation_x,
    translation_y = mapping_result$translation_y,
    rotation = mapping_result$rotation,
    scale = mapping_result$scale,
    stretch_x = 1.0, stretch_y = 1.0,
    keystone_h = 0, keystone_v = 0,
    shear_x = 0, shear_y = 0,
    overlap_percentage = mapping_result$overlap_percentage,
    root_correspondences = correspondences,
    method = "direct_root_mapping"
  ))
}

# Extract individual roots with their starting points and characteristics
extract_individual_roots <- function(rsml_data) {
  if (is.null(rsml_data) || !rsml_data$success) {
    return(list())
  }
  
  individual_roots <- list()
  root_id <- 1
  
  tryCatch({
    for (plant in rsml_data$plants) {
      if (is.null(plant$roots)) next
      
      for (root in plant$roots) {
        if (is.null(root$points) || length(root$points) == 0) next
        
        # Extract root points
        root_points <- list()
        for (point in root$points) {
          if (!is.null(point) && length(point) == 2 && !is.na(point[1]) && !is.na(point[2])) {
            root_points[[length(root_points) + 1]] <- c(as.numeric(point[1]), as.numeric(point[2]))
          }
        }
        
        if (length(root_points) > 0) {
          # Convert to data frame
          points_df <- data.frame(
            x = sapply(root_points, function(p) p[1]),
            y = sapply(root_points, function(p) p[2])
          )
          
          # Calculate root characteristics
          start_point <- points_df[1, ]  # First point (root origin)
          end_point <- points_df[nrow(points_df), ]  # Last point (root tip)
          total_length <- sum(sqrt(diff(points_df$x)^2 + diff(points_df$y)^2))
          
          individual_roots[[root_id]] <- list(
            id = root_id,
            points = points_df,
            start_point = start_point,
            end_point = end_point,
            length = total_length,
            point_count = nrow(points_df)
          )
          
          root_id <- root_id + 1
        }
      }
    }
  }, error = function(e) {
    warning(paste("Error extracting individual roots:", as.character(e)))
  })
  
  return(individual_roots)
}

# Find correspondences between Time 1 and Time 2 roots
find_root_correspondences <- function(roots1, roots2, max_distance = 100, verbose = TRUE) {
  
  correspondences <- list()
  used_roots2 <- c()  # Track which Time 2 roots have been matched
  
  if (verbose) cat("Finding root correspondences...\n")
  
  # For each Time 1 root, find the closest unmatched Time 2 root
  for (i in seq_along(roots1)) {
    root1 <- roots1[[i]]
    best_match <- NULL
    best_distance <- Inf
    best_j <- NULL
    
    # Check all unmatched Time 2 roots
    for (j in seq_along(roots2)) {
      if (j %in% used_roots2) next  # Skip already matched roots
      
      root2 <- roots2[[j]]
      
      # Calculate distance between root starting points
      distance <- sqrt((root1$start_point$x - root2$start_point$x)^2 + 
                      (root1$start_point$y - root2$start_point$y)^2)
      
      # Also consider similarity in length and direction
      length_ratio <- min(root1$length, root2$length) / max(root1$length, root2$length)
      
      # Combined score (lower is better)
      score <- distance * (2 - length_ratio)  # Penalize length differences
      
      if (score < best_distance && distance < max_distance) {
        best_distance <- score
        best_match <- root2
        best_j <- j
      }
    }
    
    # If we found a good match, add it to correspondences
    if (!is.null(best_match)) {
      correspondences[[length(correspondences) + 1]] <- list(
        root1 = root1,
        root2 = best_match,
        distance = sqrt((root1$start_point$x - best_match$start_point$x)^2 + 
                       (root1$start_point$y - best_match$start_point$y)^2)
      )
      used_roots2 <- c(used_roots2, best_j)
      
      if (verbose) {
        cat(sprintf("  Matched Root %d -> Root %d (distance: %.1f)\n", 
                   root1$id, best_match$id, 
                   sqrt((root1$start_point$x - best_match$start_point$x)^2 + 
                       (root1$start_point$y - best_match$start_point$y)^2)))
      }
    }
  }
  
  return(correspondences)
}

# Calculate the direct mapping transformation from correspondences
calculate_direct_mapping <- function(correspondences, verbose = TRUE) {
  
  if (length(correspondences) == 0) {
    return(list(translation_x = 0, translation_y = 0, rotation = 0, scale = 1, overlap_percentage = 0))
  }
  
  # Calculate average translation needed to align root starting points
  translations_x <- c()
  translations_y <- c()
  
  for (corr in correspondences) {
    # Translation needed to move Time 2 root start to Time 1 root start
    tx <- corr$root1$start_point$x - corr$root2$start_point$x
    ty <- corr$root1$start_point$y - corr$root2$start_point$y
    
    translations_x <- c(translations_x, tx)
    translations_y <- c(translations_y, ty)
  }
  
  # Use median to be robust to outliers
  final_tx <- median(translations_x)
  final_ty <- median(translations_y)
  
  # Calculate scale based on root length ratios
  scale_ratios <- c()
  for (corr in correspondences) {
    if (corr$root2$length > 0) {
      scale_ratios <- c(scale_ratios, corr$root1$length / corr$root2$length)
    }
  }
  
  final_scale <- if (length(scale_ratios) > 0) median(scale_ratios) else 1.0
  # Constrain scale to reasonable range
  final_scale <- max(0.5, min(2.0, final_scale))
  
  # For now, keep rotation at 0 (could be enhanced later)
  final_rotation <- 0
  
  # Calculate overlap after transformation
  all_points1 <- do.call(rbind, lapply(correspondences, function(c) c$root1$points))
  all_points2 <- do.call(rbind, lapply(correspondences, function(c) c$root2$points))
  
  # Apply transformation to Time 2 points
  points2_transformed <- transform_points_basic(all_points2, final_tx, final_ty, final_rotation, final_scale)
  
  # Calculate final overlap
  overlap_pct <- calculate_temporal_overlap(all_points1, points2_transformed, threshold = 12)
  
  if (verbose) {
    cat(sprintf("Direct mapping transformation: tx=%.1f, ty=%.1f, scale=%.2f\n", 
               final_tx, final_ty, final_scale))
  }
  
  return(list(
    translation_x = final_tx,
    translation_y = final_ty,
    rotation = final_rotation,
    scale = final_scale,
    overlap_percentage = overlap_pct
  ))
}

# ===== ANCHOR POINT AND MANUAL EDITING FUNCTIONS =====

# Detect root origin points (starting points of root systems)
detect_root_origins <- function(rsml_data, tolerance = 10) {
  if (is.null(rsml_data) || length(rsml_data$roots) == 0) {
    return(NULL)
  }
  
  origins <- list()
  
  for (i in seq_along(rsml_data$roots)) {
    root <- rsml_data$roots[[i]]
    if (!is.null(root$geometry) && length(root$geometry) > 0) {
      # Get the first point of the root polyline (origin)
      first_point <- root$geometry[[1]]
      if (length(first_point) >= 2) {
        origins[[length(origins) + 1]] <- list(
          x = first_point[1],
          y = first_point[2],
          root_id = i
        )
      }
    }
  }
  
  # Group nearby origins (within tolerance) to find main origin points
  if (length(origins) == 0) return(NULL)
  
  # Convert to data frame for easier processing
  origins_df <- data.frame(
    x = sapply(origins, function(o) o$x),
    y = sapply(origins, function(o) o$y),
    root_id = sapply(origins, function(o) o$root_id)
  )
  
  # Find the topmost points as primary origins (roots typically start from top)
  min_y <- min(origins_df$y)
  top_origins <- origins_df[origins_df$y <= (min_y + tolerance), ]
  
  # Return the centroid of top origins as the main root origin
  if (nrow(top_origins) > 0) {
    return(list(
      x = mean(top_origins$x),
      y = mean(top_origins$y),
      count = nrow(top_origins)
    ))
  }
  
  return(NULL)
}

# Apply anchor constraints to transformation parameters
apply_anchor_constraints <- function(params, anchor_points_t1, anchor_points_t2, 
                                   use_root_anchor = TRUE, use_corner_anchors = FALSE) {
  
  if (!use_root_anchor && !use_corner_anchors) {
    return(params)  # No constraints to apply
  }
  
  constrained_params <- params
  
  # Root origin anchor constraint
  if (use_root_anchor && !is.null(anchor_points_t1) && !is.null(anchor_points_t2)) {
    # Calculate the required translation to align root origins
    origin_offset_x <- anchor_points_t1$x - anchor_points_t2$x
    origin_offset_y <- anchor_points_t1$y - anchor_points_t2$y
    
    # Adjust translation parameters to maintain root origin alignment
    constrained_params$translation_x <- constrained_params$translation_x + origin_offset_x
    constrained_params$translation_y <- constrained_params$translation_y + origin_offset_y
  }
  
  # Corner anchor constraints (more complex - would require solving system of equations)
  if (use_corner_anchors && !is.null(anchor_points_t1$corners) && !is.null(anchor_points_t2$corners)) {
    # This would require a more sophisticated constraint solver
    # For now, we'll implement a simplified version that adjusts basic parameters
    
    # Calculate average offset from corner anchor points
    if (length(anchor_points_t1$corners) == 4 && length(anchor_points_t2$corners) == 4) {
      avg_offset_x <- mean(sapply(1:4, function(i) {
        anchor_points_t1$corners[[i]]$x - anchor_points_t2$corners[[i]]$x
      }))
      avg_offset_y <- mean(sapply(1:4, function(i) {
        anchor_points_t1$corners[[i]]$y - anchor_points_t2$corners[[i]]$y
      }))
      
      # Apply average offset as additional translation constraint
      constrained_params$translation_x <- constrained_params$translation_x + avg_offset_x * 0.5
      constrained_params$translation_y <- constrained_params$translation_y + avg_offset_y * 0.5
    }
  }
  
  return(constrained_params)
}

# Transform points with anchor constraints and manual edits
transform_points_with_anchors <- function(points, params, anchor_t1 = NULL, anchor_t2 = NULL,
                                        use_root_anchor = TRUE, manual_edits = list()) {
  
  # Apply manual edits first if any
  if (length(manual_edits) > 0) {
    for (edit in manual_edits) {
      if (edit$type == "point" && edit$point_index <= nrow(points)) {
        points$x[edit$point_index] <- points$x[edit$point_index] + edit$dx
        points$y[edit$point_index] <- points$y[edit$point_index] + edit$dy
      }
    }
  }
  
  # Apply anchor-constrained transformation
  constrained_params <- apply_anchor_constraints(params, anchor_t1, anchor_t2, 
                                               use_root_anchor = use_root_anchor)
  
  # Use existing transform function with constrained parameters
  return(transform_points_advanced(
    points, constrained_params$translation_x, constrained_params$translation_y,
    constrained_params$rotation, constrained_params$scale, constrained_params$stretch_x,
    constrained_params$stretch_y, constrained_params$keystone_h, constrained_params$keystone_v,
    constrained_params$shear_x, constrained_params$shear_y
  ))
}

# Transform segments with anchor constraints and manual edits
transform_segments_with_anchors <- function(segments, params, anchor_t1 = NULL, anchor_t2 = NULL,
                                          use_root_anchor = TRUE, manual_edits = list()) {
  
  # Apply anchor-constrained transformation
  constrained_params <- apply_anchor_constraints(params, anchor_t1, anchor_t2, 
                                               use_root_anchor = use_root_anchor)
  
  # Use existing transform function with constrained parameters  
  # Note: This assumes transform_segments function exists in the app file
  # We'll need to call it through the available scope or define it here
  if (nrow(segments) == 0) return(segments)
  
  # Apply the transformation to both start and end points of segments
  start_points <- data.frame(x = segments$x, y = segments$y)
  end_points <- data.frame(x = segments$xend, y = segments$yend)
  
  start_transformed <- transform_points_advanced(
    start_points, constrained_params$translation_x, constrained_params$translation_y,
    constrained_params$rotation, constrained_params$scale, constrained_params$stretch_x,
    constrained_params$stretch_y, constrained_params$keystone_h, constrained_params$keystone_v,
    constrained_params$shear_x, constrained_params$shear_y
  )
  
  end_transformed <- transform_points_advanced(
    end_points, constrained_params$translation_x, constrained_params$translation_y,
    constrained_params$rotation, constrained_params$scale, constrained_params$stretch_x,
    constrained_params$stretch_y, constrained_params$keystone_h, constrained_params$keystone_v,
    constrained_params$shear_x, constrained_params$shear_y
  )
  
  # Reconstruct segments with transformed coordinates
  transformed_segments <- segments
  transformed_segments$x <- start_transformed$x
  transformed_segments$y <- start_transformed$y
  transformed_segments$xend <- end_transformed$x
  transformed_segments$yend <- end_transformed$y
  
  return(transformed_segments)
}