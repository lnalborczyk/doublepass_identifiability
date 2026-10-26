# When is internal noise identifiable? Reliability limits of double-pass measurements

Code, simulations, and figures accompanying the manuscript *When is internal noise identifiable? Reliability limits of double-pass measurements* by **Ladislas Nalborczyk** and **Jean-Julien Aucouturier**.

Double-pass experiments estimate internal noise by measuring how consistently an observer responds when the same stimuli are presented twice. But how precisely can internal noise be recovered, especially when repeated responses approach chance-level agreement?

This project addresses that question using analytical results from Gaussian signal detection theory (SDT) and simulations comparing mean-squared-error (MSE) estimation with multinomial maximum likelihood (ML).

## Key findings

- **High internal noise is difficult to identify precisely.** At zero response criterion, Fisher information about the noise standard deviation decreases asymptotically as $\sigma^{-6}$, implying rapidly increasing sample-size requirements at high noise levels.
- **The fitting objective is not the principal limitation.** MSE and multinomial ML generally achieve similar point-estimation accuracy; noise magnitude, sample size, and fitting bounds matter much more.
- **Numerical convergence is not statistical precision.** Estimates can be sensitive to the imposed upper bound even when optimisation succeeds. Profile-likelihood confidence intervals help reveal this uncertainty.

## The double-pass SDT model

Each stimulus has latent evidence $s_i \sim \mathcal{N}(0,1)$. Its two presentations share that evidence but have independent internal noise:

$$
x_{ir}=s_i+\epsilon_{ir}, \qquad
\epsilon_{ir}\overset{\mathrm{iid}}{\sim}\mathcal{N}(0,\sigma^2),
\qquad r\in\{1,2\}.
$$

The observer chooses response 1 when $x_{ir}\leq b$ and response 2 otherwise. The two fitted parameters are the **response criterion** $b$ (which governs response bias) and **internal-noise standard deviation** $\sigma$.

Because both passes share stimulus evidence, the decision variables have correlation

$$
\rho=\frac{1}{1+\sigma^2}.
$$

![Illustration of the Gaussian double-pass SDT model](manuscript_files/figure-pdf/fig-sdt-assumptions-1.png)

*Figure 1. Stimulus variability, independent pass-specific noise, noisy decision variables, response selection, and repeated-response agreement.*

## Why estimation becomes difficult

For a zero response criterion ($b=0$), expected double-pass agreement is

$$
p_{\mathrm{agree}}(0,\sigma)
=\frac12+\frac{1}{\pi}\arcsin\!\left(\frac{1}{1+\sigma^2}\right).
$$

As $\sigma\to\infty$, agreement approaches $0.5$. Distinct high-noise values therefore imply increasingly similar observable responses. The information about $\sigma$ available from agreement at $b=0$ scales asymptotically as $\sigma^{-6}$; this is a **high-noise approximation**, not a universal sample-size formula for arbitrary response criteria.

![Agreement predictions and statistical resolution constraints](manuscript_files/figure-pdf/fig-agreement-identification-1.png)

*Figure 2. (A) Expected double-pass agreement across noise and criterion values. (B) Changes in agreement compared with binomial sampling variability at different trial counts.*

**Experimental-design implication:** Required sample size depends on the noise range and the degree of precision needed. Increasing the number of repeated stimulus pairs helps, but cannot make high-noise estimates precise without sufficient information in the observations.

## Comparing estimation procedures

We jointly estimate $b$ and $\sigma$ using two fitting objectives:

1. **MSE:** minimize squared discrepancies between observed and model-predicted agreement and marginal response proportions.
2. **Multinomial ML:** maximize the probability of the four double-pass response patterns $(1,1)$, $(1,2)$, $(2,1)$, and $(2,2)$.

Under the symmetric Gaussian SDT model, agreement and marginal response proportion are sufficient statistics for the two parameters. **ML does not recover additional parameter-relevant information** from the raw response-pattern counts; its principal benefit is explicitly modeling their sampling distribution and supporting likelihood-based intervals.

| Objective | Optimization method |
|---|---|
| MSE | Grid search |
| MSE | Differential evolution (`DEoptim`) |
| Multinomial ML | `nlminb` |
| Multinomial ML | Differential evolution (`DEoptim`) |

### Simulation design and results

The main parameter-recovery study varies the number of double-pass stimulus pairs (**100, 200, 500**), generating criterion (**−2 to 2**, steps of 0.5), generating noise SD (**0 to 5**, steps of 0.5), and upper fitting bound (**5 or 10**). Each generating condition is replicated **1,000 times**, and estimators are compared on matched simulated datasets.

Across these conditions, the main patterns are:

- Point-estimation accuracy is broadly similar across fitting objectives and optimisers.
- Estimation errors increase with internal noise and depend substantially on the upper fitting bound.
- Small *overall* criterion bias can conceal criterion-dependent errors of opposite signs.
- Increasing the number of repeated stimulus pairs improves recovery but does not eliminate weak identification at high noise levels.

![Parameter-recovery results for noise and response criterion](manuscript_files/figure-pdf/fig-simulation-results-1.png)

*Figure 3. Conditional mean signed estimation errors for internal noise and response criterion across fitting configurations.*

### Uncertainty and parameter bounds

The multinomial model permits **profile-likelihood confidence intervals** for both parameters. Interval coverage and interval *informativeness* are distinct: an interval may contain the generating value yet remain so wide that it reaches the upper fitting bound.

## Practical recommendations

When reporting internal-noise estimates from double-pass data, include:

- Estimated $\sigma$ **and** response criterion $b$.
- Confidence intervals or another explicit uncertainty measure.
- Number of **stimulus pairs** (not merely the number of individual presentations).
- Parameter bounds, including whether estimates or interval endpoints reach a bound.
- Sensitivity to plausible alternative upper fitting bounds.

When different high-noise values are nearly observationally indistinguishable, interpret the estimate as **high but imprecisely determined**, rather than emphasising a single point estimate.

## Reproducibility

### Software

Analyses were developed in **R 4.5.2** and use the [`palin` R package](https://github.com/neuro-team-femto/palin), along with other R packages used by the simulations and figures. Rendering the manuscript requires [Quarto](https://quarto.org/).

### Repository contents

| Path | Purpose |
|---|---|
| `manuscript.qmd` | Quarto manuscript source, including analyses and figures |
| `simulation_results/` | Estimator-comparison outputs expected by the manuscript |
| `simulation_results_ci/` | Profile-likelihood coverage outputs expected by the manuscript |
| `manuscript_files/` | Rendered figure assets referenced in this README |

### Render the manuscript

From the repository root, after installing the R dependencies and making the required simulation-result files available:

```bash
quarto render manuscript.qmd
```

**Important:** The full Monte Carlo outputs can be large and are not necessarily included in Git. In particular, large raw result files may exceed GitHub's 100 MB per-file limit. A fresh clone may therefore **not** render the manuscript without first generating or obtaining the required results. Consult the simulation scripts in the repository for their configuration and output paths; no single verified end-to-end simulation command is specified here.

## Software and citation

Parameter estimation is implemented using [`palin`](https://github.com/neuro-team-femto/palin). This repository contains the analyses supporting the associated methodological manuscript.

If you use these analyses, please cite:

> Nalborczyk, L., & Aucouturier, J.-J. (2026). *When is internal noise identifiable? Reliability limits of double-pass measurements.* Manuscript.

Publication details and a DOI will be added if a preprint or published version becomes available.

**Repository:** https://github.com/lnalborczyk/doublepass_identifiability
