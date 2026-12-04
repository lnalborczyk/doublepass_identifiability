# How reliably can internal noise be estimated? Fundamental limits of the double-pass method

Code, analyses, simulations, and figures accompanying the manuscript **"How reliably can internal noise be estimated? Fundamental limits of the double-pass method"**.

The double-pass method estimates an observer's internal noise from the consistency of responses to repeated presentations of identical stimuli. We investigate a central limitation of this approach: **how reliably can internal noise be estimated when repeated-response agreement becomes insensitive to changes in noise magnitude?** We combine analytical results from Gaussian signal detection theory (SDT), a simulation study of conventional estimation procedures, and a multinomial-likelihood formulation developed to quantify uncertainty in individual estimates.

## Main findings

- **High noise is weakly identified in realistic samples.** At zero response criterion, Fisher information about the internal-noise standard deviation decreases asymptotically as $\sigma^{-6}$. Recovering comparable precision therefore requires increasingly many double-pass pairs as noise increases.
- **Sampling and parameter bounds matter more than the fitting algorithm.** Mean-squared-error (MSE) and multinomial maximum-likelihood (ML) procedures yield broadly similar point-estimation accuracy. At high noise, estimates can be strongly affected by the upper fitting bound even when numerical optimisation converges.
- **Point estimates alone can be misleading.** The sampling distribution of estimated noise can be highly asymmetric, and signed criterion errors can cancel when aggregated across positive and negative generating criteria.
- **Likelihood-based intervals quantify, rather than eliminate, weak identification.** We develop a multinomial-likelihood formulation to construct profile-likelihood confidence intervals. Their aggregated empirical coverage is approximately nominal, but many intervals extend to the imposed upper fitting bound.

## Studies at a glance

| Study | Question | Approach |
|---|---|---|
| **Study 1 — Analytical reliability limits** | How sensitive is double-pass agreement to internal noise? | Exact Gaussian SDT agreement function, local sensitivity, and approximate sample-size calculations at zero criterion |
| **Study 2 — MSE estimation** | How do generating parameters, sample size, fitting bounds, and optimisation affect parameter recovery? | Simulations using grid search and differential evolution (`DEoptim`) to minimise MSE |
| **Study 3 — Multinomial likelihood** | Can uncertainty in individual estimates be quantified explicitly? | Multinomial ML fitting (`DEoptim`, `nlminb`), matched MSE comparisons, and profile-likelihood confidence-interval coverage simulations |

## Gaussian double-pass SDT model

Each stimulus has latent evidence $s_i\sim\mathcal{N}(0,1)$. Two presentations of the same stimulus share that evidence but receive independent internal-noise samples:

$$
x_{ir}=s_i+\epsilon_{ir},\qquad
\epsilon_{ir}\overset{\mathrm{iid}}{\sim}\mathcal{N}(0,\sigma^2),
\qquad r\in\{1,2\}.
$$

The observer chooses response 1 when $x_{ir}\le b$ and response 2 otherwise. The fitted parameters are the **response criterion** $b$ and **internal-noise standard deviation** $\sigma$. Shared evidence induces correlation between the decision variables on the two passes:

$$
\rho=\frac{1}{1+\sigma^2},\qquad
a=\frac{b}{\sqrt{1+\sigma^2}},
$$

where $a$ is the standardised response criterion.

![Illustration of the Gaussian double-pass SDT model](manuscript_files/figure-pdf/fig-sdt-assumptions-1.png)

*Figure 1. Stimulus variability, independent pass-specific noise, noisy decision variables, response selection, and double-pass agreement.*

### Why high noise is hard to estimate

When $b=0$, the exact expected agreement is

$$
p_{\mathrm{agree}}(0,\sigma)
=\frac12+\frac{1}{\pi}\arcsin\!\left(\frac{1}{1+\sigma^2}\right).
$$

As $\sigma\to\infty$, expected agreement approaches $0.5$: different high-noise values imply increasingly similar observable response distributions. Smaller datasets make those distributions harder to distinguish because of greater sampling variability. This is a problem of **practical identification**, not structural non-identifiability of finite parameters under the assumed model.

![Agreement predictions and statistical resolution constraints](manuscript_files/figure-pdf/fig-agreement-identification-1.png)

*Figure 2. (A) Expected agreement for different absolute response criteria. (B) Agreement changes for a 0.5-unit increase in noise, compared with binomial sampling variability.*

For illustration, under **zero response criterion**, approximately **397 double-pass stimulus pairs** are required to distinguish $\sigma=1$ from $\sigma=1.5$ with 80% power at a two-sided 5% level using the manuscript's agreement-based normal approximation. Distinguishing $\sigma=2$ from $\sigma=2.5$ requires approximately **4,815 pairs**. These are approximate calculations for prespecified agreement probabilities, **not** power guarantees for jointly estimating $b$ and $\sigma$.

## Parameter estimation and simulations

Two objectives are compared:

1. **MSE (Study 2):** minimise equally weighted squared discrepancies between empirical and model-predicted agreement and marginal choice proportions.
2. **Multinomial ML (Study 3):** maximise the likelihood of the four response patterns $(1,1)$, $(1,2)$, $(2,1)$, and $(2,2)$.

Under the assumed symmetric double-pass model, the agreement rate, marginal response proportion, and sample size contain the parameter-relevant information in the response-pattern counts. ML therefore does **not** introduce new information about $b$ or $\sigma$; its main advantage is a principled sampling model that supports likelihood-based uncertainty quantification.

| Study | Fitting objective | Optimisation algorithm | Label in Table 2 |
|---|---|---|---|
| 2 | MSE | Grid search | `Grid` |
| 2 | MSE | Differential evolution | `DE-MSE` |
| 3 | Multinomial ML | Differential evolution | `DE-ML` |
| 3 | Multinomial ML | Box-constrained optimisation | `nlminb` |

### Main parameter-recovery design

The factorial simulation varies:

- Double-pass stimulus pairs: **$N=100,200,500$**.
- Generating response criterion: **$b=-2$ to $2$**, in steps of 0.5.
- Generating noise standard deviation: **$\sigma=0$ to $5$**, in steps of 0.5.
- Upper noise-fitting bounds: **$U=5$ or $10$** (with response criterion fitted over $[-5,5]$).
- **1,000 replicates per generating condition**, with matched simulated datasets across fitting methods and bounds.

![Parameter-recovery results for noise and response criterion](manuscript_files/figure-pdf/fig-simulation-results-1.png)

*Figure 3. Mean signed estimation errors. Panels **A** (noise) and **B** (criterion) show MSE results from **Study 2**; panels **C** (noise) and **D** (criterion) show multinomial ML results from **Study 3**. Within each panel, the two fitting bounds and optimisation algorithms are compared. The figure shows $N=500$ and successful fits.*

The principal patterns are similar across algorithms: estimation accuracy deteriorates as noise becomes less informative; the upper fitting bound has a substantial effect on error distributions; and criterion errors are partly coupled to noise errors through the standardised criterion $a=b/\sqrt{1+\sigma^2}$. Mean criterion errors can cancel across opposite generating criteria, even when recovery for an individual condition is poor.

### Uncertainty quantification in Study 3

The multinomial-likelihood approach provides **profile-likelihood confidence intervals** for $b$ and $\sigma$ by fixing one parameter while re-optimising the other. For a nominal 95% interval, candidate values are retained when the increase in profiled negative log-likelihood is no greater than $\chi^2_{1,0.95}/2\approx1.92$.

A separate coverage simulation uses $N\in\{100,200,500\}$, five generating criterion values ($-2,-1,0,1,2$), eight positive noise values ($0.5$ to $4$ in steps of $0.5$), 1,000 replicates per condition, upper bounds $U\in\{5,10\}$, and `nlminb` fitting with 201-point likelihood profiles. The $\sigma=0$ boundary is excluded from this coverage assessment.

Across aggregated conditions, interval availability is approximately **99.9–100%**, empirical coverage of the nominal 95% **noise intervals is approximately 95.6–96.6%**, and **33.3–67.8%** of available intervals reach the upper fitting bound, depending on sample size and bound. Coverage is assessed conditional on interval availability, which is also reported separately. Thus, good coverage does not necessarily imply a narrow or informative interval.

## Reporting recommendations

For double-pass estimates, report the fitted internal-noise standard deviation **and** response criterion, their uncertainty (preferably interval endpoints and widths), the number of **double-pass pairs** rather than just individual presentations, the fitting parameter bounds, and sensitivity to plausible alternative bounds. Flag point estimates or confidence intervals that reach fitting boundaries. A high-noise estimate with a broad or boundary-limited interval should be described as **high but imprecisely estimated**, rather than as a precisely determined magnitude.

## Reproducibility

### Software and manuscript

The analyses were developed in **R 4.5.2** with the [`palin` R package](https://github.com/neuro-team-femto/palin) and additional dependencies listed in the manuscript. The manuscript uses [Quarto](https://quarto.org/), the `apaquarto-pdf` extension, and a XeLaTeX-capable TeX installation.

The Quarto source currently reads several **precomputed CSV files**. The full Monte Carlo simulation outputs need not be loaded at each render; they can be processed locally into the summaries used by the manuscript.

| File or directory | Role |
|---|---|
| `manuscript.qmd` | Main Quarto manuscript, analyses, figures, and appendices |
| `code/sdt_model_figure.R` | Code sourced to generate the SDT illustration (Figure 1) |
| `simulation_results/paired_summary.csv` | Paired MSE-versus-ML RMSE comparison (Figure 4) |
| `simulation_results/figure_data.csv` | Mean signed estimation errors (Figure 3) |
| `simulation_results/table_summary.csv` | Main recovery comparison (Table 2) |
| `simulation_results/error_data.csv` | Error distributions in Appendix B |
| `simulation_results_ci/ci_results_full.csv` | Profile-likelihood coverage analyses (Appendix C) |
| `references.bib`, `grateful-refs.bib` | Manuscript and software bibliographies |
| `_extensions/` | Quarto extension resources, including `apaquarto` |
| `manuscript_files/figure-pdf/` | Figure assets linked in this README, when included in the repository |

The main Monte Carlo results (for example `double_pass_estimator_comparison_full.csv` or `.rds`) can be **much larger** than the derived figure/table summaries. Some detailed coverage outputs may also be large. These files may be deliberately kept outside Git or stored in a separate research-data archive. A fresh clone cannot be assumed to reproduce the complete PDF until all required data files and extensions are available.

### Render locally

From the repository root, with R dependencies, Quarto, the `apaquarto` extension, and the required files available:

```bash
quarto render manuscript.qmd --to apaquarto-pdf
```

The current Quarto YAML also contains an **absolute macOS font path** (`mainfontoptions`) configured for the original author's TeX installation. Other users may need to adjust or remove that path before rendering on their computers. Similarly, the automatic package-citation step uses `grateful` and may need an intact local R package environment.

For collaboration, the `.qmd` source and compact CSV summaries can be shared independently of large simulation outputs. Rendering from locally available data does **not** by itself synchronize the resulting PDF to other collaborators; the compiled `manuscript.pdf` should be shared or published separately when an up-to-date reading copy is needed.

The repository contains manuscript analyses, but **no single verified end-to-end command for regenerating all simulation datasets is documented here**. To reproduce the simulations, consult the relevant scripts and their configuration/output paths; do not assume the CSV summaries are independently sufficient to regenerate the original Monte Carlo replicates.

## Citation

If you use this work, please cite the accompanying manuscript:

> Nalborczyk, L., & Aucouturier, J.-J. (2026). *How reliably can internal noise be estimated? Fundamental limits of the double-pass method.* Manuscript.

The estimation software is available in [`palin`](https://github.com/neuro-team-femto/palin). Publication metadata and a DOI can be added when a preprint or published version is available.
