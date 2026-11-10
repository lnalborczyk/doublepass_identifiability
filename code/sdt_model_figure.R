########################################################
# Illustrating the SDT model                           #
# ---------------------------------------------------- #
# Written by Ladislas Nalborczyk                       #
# E-mail: ladislas.nalborczyk@cnrs.fr                  #
# Last updated on November 10, 2026                    #
########################################################

library(tidyverse)
library(patchwork)

set.seed(666)

# ------------------------------------------------------------
# Parameters
# ------------------------------------------------------------

n_trials <- 1000
sigma <- 0.8
bias <- 0.4

# ------------------------------------------------------------
# Generate a double-pass SDT dataset
# ------------------------------------------------------------

dat <- tibble(
    trial = seq_len(n_trials),
    stimulus_evidence = rnorm(n_trials),
    noise_pass1 = rnorm(n_trials, 0, sigma),
    noise_pass2 = rnorm(n_trials, 0, sigma)
    ) |>
    mutate(
        decision_pass1 = stimulus_evidence + noise_pass1,
        decision_pass2 = stimulus_evidence + noise_pass2,
        response_pass1 = as.integer(decision_pass1 > bias),
        response_pass2 = as.integer(decision_pass2 > bias),
        agreement = response_pass1 == response_pass2
        )

# ------------------------------------------------------------
# A. Stimulus evidence is normally distributed
# ------------------------------------------------------------

p1 <- dat |> 
    ggplot(aes(stimulus_evidence) ) +
    geom_histogram(
        aes(y = after_stat(density) ),
        bins = 35,
        fill = "grey70",
        colour = "white"
        ) +
    stat_function(
        fun = dnorm,
        linewidth = 1
        ) +
    labs(
        title = "A. Variable stimulus evidence",
        subtitle = expression(s[i] %~% N(0, 1) ),
        x = "Stimulus evidence",
        y = "Density"
        )

# ------------------------------------------------------------
# B. Internal noise is independent across passes
# ------------------------------------------------------------

p2 <- dat |>
    ggplot(aes(noise_pass1, noise_pass2) ) +
    geom_hline(yintercept = 0, linewidth = 0.5, linetype = 2) +
    geom_vline(xintercept = 0, linewidth = 0.5, linetype = 2) +
    geom_point(alpha = 0.2, size = 1) +
    coord_equal() +
    labs(
        title = "B. Independent internal noise",
        subtitle = expression(epsilon[i1] * " independent of " * epsilon[i2]),
        x = "Internal noise - pass 1",
        y = "Internal noise - pass 2"
        )

# ------------------------------------------------------------
# C. Internal noise is Gaussian and additive
# ------------------------------------------------------------

selected_trial <- which.min(abs(dat$stimulus_evidence - 0.5) )
s_example <- dat$stimulus_evidence[selected_trial]

density_df <- tibble(x = seq(-3, 3, length.out = 500)) |>
    mutate(density = dnorm(x, mean = s_example, sd = sigma))

p3 <- density_df |>
    ggplot(aes(x, density) ) +
    geom_line(linewidth = 1) +
    geom_vline(
        xintercept = s_example,
        linewidth = 0.5,
        linetype = 2) +
    geom_vline(
        xintercept = bias,
        linewidth = 0.5, 
        linetype = 3
        ) +
    labs(
        title = "C. Noisy internal representation",
        subtitle = expression(x[ir] * "|" * s[i] %~% N(s[i], sigma^2) ),
        x = "Internal decision variable",
        y = "Conditional density") +
    coord_cartesian(ylim = c(0, max(density_df$density) * 1.2) )

# ------------------------------------------------------------
# D. Decisions depend on a fixed criterion
# ------------------------------------------------------------

choice_df <- tibble(evidence = seq(-3, 3, length.out = 500) ) |>
    mutate(p_choose_stim2 = pnorm((evidence - bias) / sigma) )

p4 <- choice_df |>
    ggplot(aes(evidence, p_choose_stim2) ) +
    geom_vline(xintercept = bias, linewidth = 0.5, linetype = 2) +
    geom_hline(yintercept = 0.5, linewidth = 0.5, linetype = 3) +
    geom_line(linewidth = 1) +
    coord_cartesian(ylim = c(0, 1) ) +
    labs(
        title = "D. Fixed decision criterion",
        subtitle = expression(
            P(R == 2 * "|" * s) ==
                Phi((s - b) / sigma)
            ),
        x = "Stimulus evidence",
        y = "P(choose stimulus 2)"
        )

# ------------------------------------------------------------
# E. Shared stimulus creates marginal dependence
# ------------------------------------------------------------

rho_theoretical <- 1 / (1 + sigma^2)

p5 <- dat |>
    ggplot(aes(x = decision_pass1, y = decision_pass2) ) +
    geom_vline(xintercept = bias, linewidth = 0.5, linetype = 2) +
    geom_hline(yintercept = bias, linewidth = 0.5, linetype = 2) +
    geom_point(alpha = 0.2, size = 1) +
    coord_equal() +
    labs(
        title = "E. Correlated decision variables",
        subtitle = sprintf(
            "Theoretical correlation = %.2f",
            rho_theoretical
            ),
        x = "Decision variable - pass 1",
        y = "Decision variable - pass 2"
        )

# ------------------------------------------------------------
# F. Agreement follows from the response probabilities
# ------------------------------------------------------------

agreement_df <- tibble(evidence = seq(-3, 3, length.out = 500) ) |>
    mutate(
        p = pnorm((evidence - bias) / sigma),
        p_agree = p^2 + (1 - p)^2
        )

observed_agreement <- mean(dat$agreement)

p6 <- agreement_df |>
    ggplot(aes(x = evidence, y = p_agree) ) +
    geom_line(linewidth = 1) +
    geom_hline(yintercept = 0.5, linewidth = 0.5, linetype = 3) +
    geom_hline(
        yintercept = observed_agreement,
        linewidth = 0.5,
        linetype = 2
        ) +
    coord_cartesian(ylim = c(0.45, 1.02) ) +
    labs(
        title = "F. Expected double-pass agreement",
        subtitle = sprintf(
            "Observed agreement across trials = %.3f",
            observed_agreement
            ),
        x = "Stimulus evidence",
        y = "P(agreement | stimulus)"
        )

# ------------------------------------------------------------
# Combine six panels using patchwork
# ------------------------------------------------------------

base_theme <- theme(
    plot.title = element_blank(),
    plot.subtitle = element_blank(),
    plot.tag = element_text(face = "bold", size = 14)
    )

p_assumptions <- (
    (p1 | p2 | p3) /
    (p4 | p5 | p6)
    ) +
    patchwork::plot_annotation(tag_levels = "A") &
    base_theme
