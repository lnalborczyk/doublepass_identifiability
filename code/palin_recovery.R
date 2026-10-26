########################################################
# Assessing estimation error in double-pass SDT models #
# ---------------------------------------------------- #
# Written by Ladislas Nalborczyk                       #
# E-mail: ladislas.nalborczyk@cnrs.fr                  #
# Last updated on October 22, 2026                     #
########################################################

# install/load packages
# install.packages(c("tidyverse", "future", "future.apply", "DEoptim", "mvtnorm", "palin", "ggh4x") )
library(future.apply)
library(tidyverse)
library(future)
library(palin)

# default ggplot2 theme
theme_set(
    theme_bw(base_size = 14, base_family = "Open Sans") +
        theme(
            panel.grid.minor = element_blank(),
            panel.grid.major.x = element_blank(),
            panel.grid.major.y = element_blank()
            )
    )

##########################################
# User settings
##########################################

nsims <- 1000L
ntrials <- c(100L, 200L, 500L)
true_bias <- seq(from = -2, to = 2, by = 0.5)
true_internal_noise <- seq(from = 0, to = 5, by = 0.5)
internal_noise_upper_bound <- c(5, 10)
bias_bounds <- c(-5, 5)
grid_res <- 0.1
maxit <- 200L
n_workers <- max(1L, min(4L, parallel::detectCores(logical = FALSE) - 1L) )
batch_size <- 100L
out_dir <- "simulation_results"
fig_dir <- "figures"
seed_base <- 100000L
# run_tag <- "analytical_four_estimators"
# run_tag <- "analytical_four_estimators_multistart"
# run_tag <- "analytical_four_estimators_multistart_100sims"
run_tag <- "analytical_four_estimators_multistart_1000sims"

# Restrict BLAS thread oversubscription BEFORE starting R, e.g.:
# OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 Rscript palin_recovery_parallel.R

estimator_grid <- tibble::tribble(
    ~loss_function, ~fit_method,
    "mse",           "grid",
    "mse",           "DEoptim",
    "multinomial",   "nlminb",
    "multinomial",   "DEoptim"
    ) |>
    mutate(estimator = paste(loss_function, fit_method, sep = "_") )

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

################################################################################
# Analytical probability precomputation (once per upper bound)
# pmvnorm probabilities in the SAME ordering used for multinomial counts below.
################################################################################

cell_names <- c("stim1_stim1", "stim1_stim2", "stim2_stim1", "stim2_stim2")

analytical_probs <- function (b, sigma) {
    
    p <- palin::sdt_multinom_probs(
        pars = c(b, sigma),
        method = "expectation",
        eps = 0
        )
    
    if (!all(cell_names %in% names(p) ) ) {
        
        stop (
            "Unexpected cell names from palin::sdt_multinom_probs: ",
            paste(names(p), collapse = "", "")
            )
        
    }
    
    return (unname(p[cell_names]) )
    
}

message ("Precomputing analytical MSE grids once...")

grid_predictions <- lapply(internal_noise_upper_bound, function (upper) {
    g <- tidyr::crossing(
        response_bias = seq(bias_bounds[1], bias_bounds[2], by = grid_res),
        internal_noise = seq(0, upper, by = grid_res)
        )
    probs <- t(vapply(seq_len(nrow(g)), function (i) {
        analytical_probs(g$response_bias[i], g$internal_noise[i])
        }, numeric(4) ) )
    g$prop_first <- rowSums(probs[, 1:2, drop = FALSE])
    g$prop_agree <- probs[, 1] + probs[, 4]
    return (g)
    })

names(grid_predictions) <- as.character(internal_noise_upper_bound)

# Simulate one dataset once and fit all 4 x 2 variants
# All estimators see exactly the same observed data for a given data_id.
run_dataset <- function (row) {
    
    set.seed(row$data_seed)
    
    d <- palin::sdt_data(
        pars = c(row$true_bias, row$true_internal_noise),
        method = "simulation",
        ntrials = row$ntrials,
        return_summary = FALSE
        )
    
    r1 <- as.character(d$block1)
    r2 <- as.character(d$block2)
    
    if (length(r1) != row$ntrials || length(r2) != row$ntrials) {
        
        stop ("Incorrect number of simulated double-pass pairs")
        
    }
    
    if (!all(c(r1, r2) %in% c("stim1", "stim2") ) ) {
    stop ("Unexpected response levels in simulated data")
        
    }
    
    n11 <- sum(r1 == "stim1" & r2 == "stim1")
    n12 <- sum(r1 == "stim1" & r2 == "stim2")
    n21 <- sum(r1 == "stim2" & r2 == "stim1")
    n22 <- sum(r1 == "stim2" & r2 == "stim2")
    counts <- c(n11, n12, n21, n22)
    observed_first <- (2 * n11 + n12 + n21) / (2 * row$ntrials)
    observed_agree <- (n11 + n22) / row$ntrials

    # Direct deterministic objectives, avoiding repeated trial-level parsing.
    # This is the same multinomial negative log likelihood, up to constants.
    # Very small probability floor prevents log(0) in numerical optimization.
    multinom_nll <- function (par) {
        
        p <- analytical_probs(par[1], par[2])
        p <- pmax(p, 1e-12)
        
        return (-sum(counts * log(p) ) )
        
    }
    
    mse_obj <- function (par) {
        
        p <- analytical_probs(par[1], par[2])
        return (((p[1]+p[2]) - observed_first)^2 + ((p[1]+p[4]) - observed_agree)^2)
        
    }
  
    fit_multinom_nlminb <- function (upper) {
    
        # Several starts, including near zero noise
        starts <- list(
            c(0, 0.01),
            c(0, 0.5),
            c(0, 2)
            )
    
        fits <- lapply(starts, function (start) {
            tryCatch (
                stats::nlminb(
                    start = start,
                    objective = multinom_nll,
                    lower = c(bias_bounds[1], 0),
                    upper = c(bias_bounds[2], upper),
                    control = list(
                        iter.max = maxit,
                        eval.max = maxit * 5L
                        )
                    ),
                error = function (e) NULL
                )
            })
        
        # Keep finite solutions, including nonconverged fits
        fits <- Filter(
            function (f) {
                !is.null(f) &&
                    length(f$par) == 2L &&
                    all(is.finite(f$par)) &&
                    is.finite(f$objective)
            },
            fits
        )
    
        # Explicitly evaluate the sigma = 0 boundary.
        # There, response disagreements have zero probability.
        # With disagreements in the data, the boundary is
        # generally not a viable maximum-likelihood solution.
        boundary <- stats::optimize(
            f = function (b) multinom_nll(c(b, 0) ),
            interval = bias_bounds
            )
    
        if (!length(fits) ) {
            return (
                list(
                    par = c(boundary$minimum, 0),
                    objective = boundary$objective,
                    convergence = 1L,
                    boundary_solution = TRUE
                    )
                )
        }
    
        # Prefer converged solutions when available
        converged_fits <- Filter(
            function (f) f$convergence == 0L,
            fits
            )
    
        candidates <- if (length(converged_fits) ) {
            
            converged_fits
            
        } else {
            
            fits
            
        }
    
        best <- candidates[[which.min(vapply(
            candidates,
            function (f) f$objective,
            numeric(1)
            ) )]]
    
        # Compare the boundary with the best interior solution
        if (is.finite(boundary$objective) &&
            boundary$objective <= best$objective + 1e-8) {
    
            return (
                list(
                    par = c(boundary$minimum, 0),
                    objective = boundary$objective,
                    convergence = 0L,
                    boundary_solution = TRUE
                    )
                )
        }
    
        list(
            par = unname(best$par),
            objective = best$objective,
            convergence = best$convergence,
            boundary_solution = FALSE
            )
        
    }
    
    fit_one <- function (loss, optimizer, upper) {
      
        start <- proc.time()[["elapsed"]]
        
        fit <- tryCatch ({
            if (optimizer == "grid") {
                grid <- grid_predictions[[as.character(upper)]]
                z <- (grid$prop_first - observed_first)^2 + (grid$prop_agree - observed_agree)^2
                i <- which.min(z)
                list(
                    par = c(grid$response_bias[i], grid$internal_noise[i]),
                    objective = z[i], convergence = 0L
                    )
            
            } else if (optimizer == "nlminb") {
                
                fit_multinom_nlminb(upper = upper)
                
            } else if (optimizer == "DEoptim") {
                
                obj <- if (loss == "mse") mse_obj else multinom_nll

                ans <- DEoptim::DEoptim(
                    fn = obj,
                    lower = c(bias_bounds[1], 0),
                    upper = c(bias_bounds[2], upper),
                    control = DEoptim::DEoptim.control(
                        itermax = maxit,
                        trace = FALSE,
                        parallelType = "none"
                        )
                    )
                
                list(
                    par = unname(ans$optim$bestmem),
                    objective = ans$optim$bestval,
                    convergence = if (is.finite(ans$optim$bestval) ) 0L else 1L
                    )
                
            } else stop ("Unknown optimizer")
            
            }, error = function (e) e)
        
        secs <- proc.time()[["elapsed"]] - start
        failed <- inherits(fit, "error")
        pars <- if (!failed && length(fit$par) == 2L) unname(fit$par) else c(NA_real_, NA_real_)
        objective <- if (!failed && length(fit$objective) == 1L) fit$objective else NA_real_
        converged <- !failed && is.finite(objective) && all(is.finite(pars)) && isTRUE(fit$convergence == 0)
        
        tibble(
            simulation_id = row$simulation_id, data_id = row$data_id,
            data_seed = row$data_seed, ntrials = row$ntrials,
            true_bias = row$true_bias, true_internal_noise = row$true_internal_noise,
            loss_function = loss, fit_method = optimizer,
            estimator = paste(loss, optimizer, sep = '_'),
            internal_noise_upper_bound = upper,
            failed = failed,
            error_message = if (failed) conditionMessage(fit) else NA_character_,
            converged = converged,
            elapsed_sec = secs,
            objective_value = objective,
            boundary_solution = if (!failed && !is.null(fit$boundary_solution) ) {
                
                fit$boundary_solution
                
            } else {
                
                FALSE
                
            },
            estimated_bias = pars[1], estimated_internal_noise = pars[2],
            bias_error = pars[1] - row$true_bias,
            internal_noise_error = pars[2] - row$true_internal_noise,
            at_noise_lower_bound = if (is.finite(pars[2]) ) pars[2] <= 1e-6 else NA,
            at_noise_upper_bound = if (is.finite(pars[2]) ) pars[2] >= 0.99 * upper else NA
            )
        
    }
    
    purrr::pmap_dfr(
        tidyr::crossing(estimator_grid, upper = internal_noise_upper_bound),
        function (loss_function, fit_method, estimator, upper) {
            
            fit_one(loss_function, fit_method, upper)
            
            }
        )
    
    }

# Unique data grid: seed is invariant to optimiser/upper bound
data_grid <- tidyr::crossing(
    simulation_id = seq_len(nsims), ntrials = ntrials,
    true_bias = true_bias, true_internal_noise = true_internal_noise
    ) |>
    arrange(simulation_id, ntrials, true_bias, true_internal_noise) |>
    mutate(data_id = row_number(), data_seed = seed_base + data_id)

message (
    "Datasets: ", nrow(data_grid), "; fits: ",
    nrow(data_grid) * nrow(estimator_grid) * length(internal_noise_upper_bound)
    )

# Only run parallelism at outer dataset level
future::plan(future::multisession, workers = n_workers)

batch_ids <- split(
    seq_len(nrow(data_grid) ),
    ceiling(seq_len(nrow(data_grid) ) / batch_size)
    )

batch_files <- file.path(
    out_dir, sprintf('%s_batch_%05d.rds', run_tag, seq_along(batch_ids) )
    )

for (batch in seq_along(batch_ids) ) {
    
    fname <- batch_files[batch]
    
    if (file.exists(fname) ) {
        
        message ("Skipping existing batch ", batch, "/", length(batch_ids) )
        next
        
    }
    
    indices <- batch_ids[[batch]]
    
    ans <- future.apply::future_lapply(indices, function (i) {
        run_dataset(as.list(data_grid[i, ]) )
        }, future.seed = TRUE, future.packages = c('palin', 'DEoptim', 'tibble', 'dplyr', 'purrr', 'tidyr') )
    
    saveRDS(dplyr::bind_rows(ans), fname)
    
    message ("Saved batch ", batch, "/", length(batch_ids), " (", length(indices), " datasets)")
    
}

future::plan(future::sequential)
results <- purrr::map_dfr(batch_files, readRDS)
stopifnot(nrow(results) == nrow(data_grid) * nrow(estimator_grid) * length(internal_noise_upper_bound) )

saveRDS(results, file.path(out_dir, "double_pass_estimator_comparison_full.rds") )
readr::write_csv(results, file.path(out_dir, "double_pass_estimator_comparison_full.csv") )

# Recovery summary, excluding failed/nonconverged fits
mean_safe <- function (x) if (any(is.finite(x) ) ) mean(x[is.finite(x)]) else NA_real_
rmse_safe <- function (x) if (any(is.finite(x) ) ) sqrt(mean(x[is.finite(x)]^2)) else NA_real_
median_safe <- function (x) if (any(is.finite(x) ) ) median(x[is.finite(x)]) else NA_real_

results <- results |>
    mutate(valid = converged & is.finite(estimated_bias) & is.finite(estimated_internal_noise) ) |>
    mutate(noise_at_zero = is.finite(estimated_internal_noise) & estimated_internal_noise <= 1e-5)

recovery_summary <- results |>
    mutate(
        bias_error_valid = if_else(valid, bias_error, NA_real_),
        noise_error_valid = if_else(valid, internal_noise_error, NA_real_),
        upper_valid = if_else(valid, as.numeric(at_noise_upper_bound), NA_real_),
        lower_valid = if_else(valid, as.numeric(at_noise_lower_bound), NA_real_)
        ) |>
    summarise(
        n = n(), n_success = sum(valid), fail_rate = mean(failed),
        convergence_rate = mean(valid),
        median_elapsed_sec = median_safe(elapsed_sec),
        bias_estimation_bias = mean_safe(bias_error_valid),
        bias_mae = mean_safe(abs(bias_error_valid)),
        bias_rmse = rmse_safe(bias_error_valid),
        noise_estimation_bias = mean_safe(noise_error_valid),
        noise_mae = mean_safe(abs(noise_error_valid)),
        noise_rmse = rmse_safe(noise_error_valid),
        prop_noise_at_lower = mean_safe(lower_valid),
        prop_noise_at_upper = mean_safe(upper_valid),
        .by = c(ntrials, true_bias, true_internal_noise, internal_noise_upper_bound, estimator, fit_method, loss_function)
        )

saveRDS(recovery_summary, file.path(out_dir, "double_pass_estimator_comparison_recovery_summary.rds") )
readr::write_csv(recovery_summary, file.path(out_dir, "double_pass_estimator_comparison_recovery_summary.csv") )

# Plots: four estimators, no forward-method facets
plot_data <- recovery_summary |>
    mutate(
        loss_function = factor(
            loss_function,
            levels = c("mse", "multinomial"),
            labels = c("MSE", "Multinomial")
            ),
        fit_method = factor(fit_method, levels = c("grid", "nlminb", "DEoptim") )
        )

plot_recovery_metric <- function (data, metric, title, y_label, reference_line = NULL, percentage = FALSE) {
    
    max_bias <- max(abs(data$true_bias), na.rm = TRUE)
    
    p <- data |> 
        ggplot(
            aes(
                x = true_internal_noise,
                y = {{ metric }},
                colour = true_bias,
                group = true_bias
                )
            ) +
        geom_line(linewidth = 0.8) + geom_point(size = 1.) +
        ggh4x::facet_nested(
            rows = vars(ntrials, internal_noise_upper_bound),
            cols = vars(loss_function, fit_method), drop = TRUE,
            labeller = label_both
            ) +
        scale_colour_gradient2(
            low = "#2166AC",
            mid = "#F7F7F7",
            high = "#B2182B",
            midpoint = 0,
            limits = c(-max_bias, max_bias),
            name = "True response bias"
            ) +
        theme(legend.position = "bottom") +
        labs(title = title, x = "True internal noise", y = y_label)
    
    if (!is.null(reference_line) )
        
        p <- p + geom_hline(yintercept = reference_line, linetype = 2, colour = "grey50")
    
    if (percentage)
        
        p <- p + scale_y_continuous(labels = scales::label_percent(), limits = c(0, 1) )
    
    p
    
}

figures <- list(
    noise_rmse = plot_recovery_metric(plot_data, noise_rmse, "Internal-noise RMSE", "RMSE"),
    bias_rmse = plot_recovery_metric(plot_data, bias_rmse, "Response-bias RMSE", "RMSE"),
    noise_mae = plot_recovery_metric(plot_data, noise_mae, "Internal-noise MAE", "MAE"),
    bias_mae = plot_recovery_metric(plot_data, bias_mae, "Response-bias MAE", "MAE"),
    noise_bias = plot_recovery_metric(plot_data, noise_estimation_bias, "Internal-noise estimation bias", "Mean error", 0),
    bias_bias = plot_recovery_metric(plot_data, bias_estimation_bias, "Response-bias estimation bias", "Mean error", 0),
    noise_lower_bound = plot_recovery_metric(plot_data, prop_noise_at_lower, "Noise at lower bound", "Proportion", percentage = TRUE),
    noise_upper_bound = plot_recovery_metric(plot_data, prop_noise_at_upper, "Noise at upper bound", "Proportion", percentage = TRUE),
    convergence = plot_recovery_metric(plot_data, convergence_rate, "Successful fit rate", "Proportion", percentage = TRUE),
    failure = plot_recovery_metric(plot_data, fail_rate, "R error rate","Proportion", percentage = TRUE),
    runtime = plot_recovery_metric(plot_data, median_elapsed_sec, "Median fitting time", "Seconds")
    )

for (nm in names(figures) ) {
    
  ggplot2::ggsave(
      file.path(fig_dir, paste0(nm, ".png") ),
      plot = figures[[nm]], width = 15, height = 10, dpi = 300
      )
    
}

print(recovery_summary, n = 10)
message ("Done. All recovery output saved in ", out_dir)
