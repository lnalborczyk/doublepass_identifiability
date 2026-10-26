########################################################
# Profile-likelihood CI coverage for double-pass SDT   #
# ---------------------------------------------------- #
# Written by Ladislas Nalborczyk                       #
# E-mail: ladislas.nalborczyk@cnrs.fr                  #
# Last updated on October 24, 2026                     #
########################################################

library(future.apply)
library(tidyverse)
library(future)
library(palin)

##########################################
# Configuration
##########################################

cfg <- list(
    nsims = 1000L,
    ntrials = c(100L, 200L, 500L),
    true_bias = seq(from = -2, to = 2, by = 1),
    true_noise = seq(from = 0.5, to = 4, by = 0.5),
    upper_bounds = c(5, 10),
    conf_level = 0.95,
    profile_grid_length = 201L,
    maxit = 200L,
    seed_base = 900000L,
    batch_size = 100L,
    workers = 10L,
    out_dir = "simulation_results_ci"
    )

dir.create(cfg$out_dir, recursive = TRUE, showWarnings = FALSE)
cfg_path <- file.path(cfg$out_dir, "configuration.rds")

if (file.exists(cfg_path) ) {
    
  if (!identical(readRDS(cfg_path), cfg) ) {
      
    stop (
        "Output directory contains batches from different settings. ",
        "Choose a new cfg$out_dir for this run."
        )
      
  }
    
    } else {
        
        if (length(list.files(cfg$out_dir, pattern = "^ci_batch_.*\\.rds$") ) ) {
            
            stop (
                "Existing batches without a configuration record. ",
                "Use a fresh cfg$out_dir to prevent mixing runs."
                )
            
        }
        
        saveRDS(cfg, cfg_path)
        
}

##########################################
# Simulated datasets and fitting grid
##########################################

data_grid <- crossing(
    simulation_id = seq_len(cfg$nsims),
    ntrials = cfg$ntrials,
    true_bias = cfg$true_bias,
    true_internal_noise = cfg$true_noise
    ) |>
    mutate(
        data_id = row_number(),
        data_seed = cfg$seed_base + data_id
        )

ci_grid <- crossing(
    data_grid,
    internal_noise_upper_bound = cfg$upper_bounds
    ) |>
  arrange(data_id, internal_noise_upper_bound)

###################
# Helpers
###################

ci_value <- function (ci, parameter, column) {
    
    if (is.null(ci) || !all(c("parameter", column) %in% names(ci) ) ) {
        
        return (NA_real_)
        
    }
    
    val <- ci[[column]][as.character(ci$parameter) == parameter]
    
    if (length(val) != 1L) return (NA_real_)
    
    return (as.numeric(val) )
    
    }

# Wilson score interval, descriptive Monte Carlo uncertainty.
wilson_ci <- function (successes, trials, level = 0.95) {
    
    if (is.na(trials) || trials < 1L) return (c(lower = NA_real_, upper = NA_real_) )
    
    z <- qnorm(1 - (1 - level) / 2)
    p <- successes / trials
    den <- 1 + z^2 / trials
    ctr <- (p + z^2 / (2 * trials) ) / den
    half <- z / den * sqrt(p * (1 - p) / trials + z^2 / (4 * trials^2) )
    
    return (c(lower = max(0, ctr - half), upper = min(1, ctr + half) ) )
    
    }

# Fit one dataset under one fitting bound
run_ci <- function (row, cfg) {
    
    set.seed(row$data_seed)
    
    dat <- palin::sdt_data(
        pars = c(row$true_bias, row$true_internal_noise),
        method = "simulation",
        ntrials = row$ntrials,
        return_summary = FALSE
        )

    elapsed <- system.time({
        fit <- tryCatch (
            palin::sdt_fitting(
                data = dat,
                method = "expectation",
                fit_method = "nlminb",
                loss = "multinomial",
                response_levels = c("stim1", "stim2"),
                internal_noise_upper_bound = row$internal_noise_upper_bound,
                maxit = cfg$maxit,
                verbose = FALSE,
                confint = TRUE,
                conf_level = cfg$conf_level,
                confint_grid_length = cfg$profile_grid_length,
                return_profiles = FALSE,
                plot_surface = FALSE,
                smooth_grid = FALSE
                ),
            error = function (e) e
            )
        })[["elapsed"]]

    failed <- inherits(fit, "error")
    pars <- if (!failed && length(fit$par) == 2L) {
        unname(fit$par)
        } else c(NA_real_, NA_real_)
    
    converged <- !failed && isTRUE(fit$convergence == 0L) && all(is.finite(pars) )
    ci <- if (!failed && !is.null(fit$confint) ) {
        as.data.frame(fit$confint)
        } else NULL
    
    bl <- ci_value(ci, "bias", "lower")
    bu <- ci_value(ci, "bias", "upper")
    sl <- ci_value(ci, "internal_noise", "lower")
    su <- ci_value(ci, "internal_noise", "upper")
    bias_available <- converged && all(is.finite(c(bl, bu))) && bl <= bu
    noise_available <- converged && all(is.finite(c(sl, su))) && sl <= su

    return (
        tibble(
            simulation_id = row$simulation_id,
            data_id = row$data_id,
            ntrials = row$ntrials,
            true_bias = row$true_bias,
            true_internal_noise = row$true_internal_noise,
            internal_noise_upper_bound = row$internal_noise_upper_bound,
            failed = failed,
            error_message = if (failed) conditionMessage(fit) else NA_character_,
            converged = converged,
            bias_ci_available = bias_available,
            noise_ci_available = noise_available,
            elapsed_sec = elapsed,
            bias_hat = pars[1], noise_hat = pars[2],
            bias_ci_lower = bl, bias_ci_upper = bu,
            noise_ci_lower = sl, noise_ci_upper = su,
            bias_covered = if (bias_available) bl <= row$true_bias && row$true_bias <= bu else NA,
            noise_covered = if (noise_available) sl <= row$true_internal_noise && row$true_internal_noise <= su else NA,
            bias_ci_width = if (bias_available) bu - bl else NA_real_,
            noise_ci_width = if (noise_available) su - sl else NA_real_,
            noise_ci_at_upper = if (noise_available) {
              su >= 0.99 * row$internal_noise_upper_bound
            } else NA,
            noise_estimate_at_upper = if (converged) {
              pars[2] >= 0.99 * row$internal_noise_upper_bound
            } else NA
            )
        )
    
}

# Parallel, resumable batches
n_workers <- max(1L, min(cfg$workers, max(1L, parallel::detectCores(logical = FALSE) - 1L) ) )
old_plan <- future::plan()
future::plan(future::multisession, workers = n_workers)
batches <- split(seq_len(nrow(ci_grid) ), ceiling(seq_len(nrow(ci_grid)) / cfg$batch_size) )
batch_files <- file.path(cfg$out_dir, sprintf("ci_batch_%05d.rds", seq_along(batches) ) )

for (i in seq_along(batches) ) {
    
    if (file.exists(batch_files[i]) ) {
        
        message ("Using existing batch ", i, "/", length(batches) )
        next
        
    }
    
    ans <- future.apply::future_lapply(
        batches[[i]],
        function (j) run_ci(as.list(ci_grid[j, ]), cfg),
        future.seed = TRUE,
        future.packages = c("palin", "tibble")
        )
    
    saveRDS(dplyr::bind_rows(ans), batch_files[i])
    
    message ("Completed batch ", i, "/", length(batches) )
    
}

future::plan(old_plan)
ci_results <- purrr::map_dfr(batch_files, readRDS)
stopifnot(nrow(ci_results) == nrow(ci_grid) )
stopifnot(!anyDuplicated(ci_results[c("data_id", "internal_noise_upper_bound")]) )
saveRDS(ci_results, file.path(cfg$out_dir, "ci_results_full.rds") )
readr::write_csv(ci_results, file.path(cfg$out_dir, "ci_results_full.csv") )

# Summaries
ci_summary <- ci_results |>
    summarise(
        n_attempted = n(),
        n_converged = sum(converged),
        n_noise_ci = sum(noise_ci_available),
        n_bias_ci = sum(bias_ci_available),
        failure_rate = mean(failed),
        convergence_rate = mean(converged),
        noise_ci_availability = mean(noise_ci_available),
        bias_ci_availability = mean(bias_ci_available),
        noise_coverage = if (any(noise_ci_available) ) {
            mean(noise_covered[noise_ci_available])
            } else NA_real_,
        bias_coverage = if (any(bias_ci_available) ) {
            mean(bias_covered[bias_ci_available])
            } else NA_real_,
        n_noise_covered = sum(noise_covered, na.rm = TRUE),
        mean_noise_ci_width = if (any(noise_ci_available) ) {
            mean(noise_ci_width[noise_ci_available])
            } else NA_real_,
        noise_ci_upper_hit_rate = if (any(noise_ci_available) ) {
            mean(noise_ci_at_upper[noise_ci_available])
            } else NA_real_,
        noise_estimate_upper_hit_rate = if (any(converged) ) {
            mean(noise_estimate_at_upper[converged])
            } else NA_real_,
        .by = c(ntrials, true_bias, true_internal_noise, internal_noise_upper_bound)
        )

saveRDS(ci_summary, file.path(cfg$out_dir, "ci_coverage_summary.rds") )
readr::write_csv(ci_summary, file.path(cfg$out_dir, "ci_coverage_summary.csv") )

# Pool across generating bias values for a less noisy main diagnostic
ci_plot_summary <- ci_results |>
    summarise(
        n_attempted = n(),
        n_ci = sum(noise_ci_available),
        n_covered = sum(noise_covered, na.rm = TRUE),
        availability = mean(noise_ci_available),
        upper_hit_rate = if (any(noise_ci_available) ) {
            mean(noise_ci_at_upper[noise_ci_available])
            } else NA_real_,
        coverage = if (any(noise_ci_available) ) {
            mean(noise_covered[noise_ci_available])
            } else NA_real_,
        .by = c(ntrials, true_internal_noise, internal_noise_upper_bound)
        ) |>
        rowwise() |>
        mutate(
            ci_low = wilson_ci(n_covered, n_ci)[["lower"]],
            ci_high = wilson_ci(n_covered, n_ci)[["upper"]]
            ) |>
        ungroup() |>
        mutate(
            trials = factor(
                x = ntrials,
                levels = cfg$ntrials,
                labels = paste0("N = ", cfg$ntrials)
                ),
            bound = factor(
                x = internal_noise_upper_bound,
                levels = cfg$upper_bounds,
                labels = paste0("U = ", cfg$upper_bounds)
                )
            )

p_coverage <- ci_plot_summary |>
    ggplot(aes(x = true_internal_noise, y = coverage) ) +
    geom_hline(yintercept = cfg$conf_level, linetype = "dashed") +
    geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0, colour = "#276C77", alpha = 0.8) +
    geom_line(colour = "#276C77", linewidth = 0.8) +
    geom_point(colour = "#276C77", size = 1.5) +
    facet_grid(rows = vars(trials), cols = vars(bound) ) +
    scale_x_continuous(breaks = cfg$true_noise) +
    scale_y_continuous(labels = scales::label_percent(), limits = c(0, 1) ) +
    labs(
        x = "True internal-noise SD",
        y = "Conditional CI coverage",
        title = "Profile-likelihood interval coverage",
        subtitle = "95% Wilson intervals quantify Monte Carlo uncertainty"
        )

p_diagnostics <- ci_plot_summary |>
    select(trials, bound, true_internal_noise, availability, upper_hit_rate) |>
    pivot_longer(c(availability, upper_hit_rate), names_to = "metric", values_to = "rate") |>
    mutate(
        metric = recode(
            metric,
            availability = "CI available / attempted",
            upper_hit_rate = "CI reaches upper bound / available"
            )
        ) |>
    ggplot(aes(true_internal_noise, rate, colour = metric) ) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.5) +
    facet_grid(rows = vars(trials), cols = vars(bound) ) +
    scale_colour_manual(values = c("#276C77", "#B9574F") ) +
    scale_y_continuous(labels = scales::label_percent(), limits = c(0, 1) ) +
    scale_x_continuous(breaks = cfg$true_noise) +
    labs(
        x = "True internal-noise SD",
        y = "Proportion",
        colour = NULL,
        title = "Interval availability and boundary limitations"
        )

saveRDS(ci_plot_summary, file.path(cfg$out_dir, "ci_plot_summary.rds") )
ggsave(file.path(cfg$out_dir, "noise_ci_coverage.png"), p_coverage, width = 10, height = 7, dpi = 300)
ggsave(file.path(cfg$out_dir, "noise_ci_diagnostics.png"), p_diagnostics, width = 10, height = 7, dpi = 300)

message ("Saved CI coverage results to: ", cfg$out_dir)
