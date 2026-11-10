library(tidyverse)

# Expected agreement at zero response criterion
p_agree <- function (sigma) {
    
    0.5 + asin(1 / (1 + sigma^2) ) / pi
    
}

# Compute exact finite-sample mean estimation error
exact_noise_bias <- function (true_sigma, upper_bound, N = 200L) {
    
    k <- 0:N

    # Sampling probabilities of all possible agreement counts
    weights <- dbinom(
        x = k,
        size = N,
        prob = p_agree(true_sigma)
        )

    # Restrict empirical agreement to the range allowed by U
    p_hat <- pmax(
        k / N,
        p_agree(upper_bound)
        )

    # Invert the theoretical agreement function
    sigma_hat <- sqrt(
        pmax(
            0,
            1 / sin(pi * (p_hat - 0.5) ) - 1
            )
        )

    return (
        tibble(
            true_sigma = true_sigma,
            upper_bound = upper_bound,
            N = N,
            mean_error = sum(weights * sigma_hat) - true_sigma,
            upper_hit = sum(weights[k / N <= p_agree(upper_bound)])
            )
        )
    
}

# Compare bounds and sample sizes
analytical_results <- crossing(
    true_sigma = seq(0, 5, by = 0.5),
    upper_bound = c(5, 10),
    N = c(100L, 200L, 500L, 1000L, 5000L, 10000L)
    ) |>
    pmap_dfr(function(true_sigma, upper_bound, N) {
        exact_noise_bias(true_sigma, upper_bound, N)
    })

# Plot the exact finite-sample bias
analytical_results |>
    ggplot(
        aes(
            x = true_sigma,
            y = mean_error,
            colour = N,
            group = N
            )
        ) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2) +
    facet_wrap(
        vars(upper_bound),
        labeller = label_both
        ) +
    labs(
        x = "True internal noise",
        y = "Exact mean signed estimation error",
        colour = "Double-pass pairs"
        )

# The non-monotonic pattern of mean internal-noise estimation error can be
# understood as the combined consequence of nonlinear estimation and parameter
# bounds. At moderate noise levels, increasingly weak response agreement
# produces right-skewed sampling distributions, with some estimates approaching
# the imposed upper bound and inflating mean estimation error. At higher noise
# levels, however, the expected estimate increasingly saturates, while
# the generating parameter continues to increase, causing mean signed error
# to decline. Importantly, this turning point depends on sample size and
# fitting bounds rather than representing a particular threshold of
# internal-noise magnitude. Indeed, an analytical calculation based on the
# exact binomial distribution of agreement under zero response bias reproduces
# the same qualitative pattern without numerical optimisation.
