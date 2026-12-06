# Stochastic Boolean Network Model of HIV-1 Latency

Markov-chain analysis of noise-driven latency reversal in a reduced 7-node
gene regulatory network of HIV-1.

**📄 Full report:** [angelazuluaga010-bit.github.io/HIV1-stochastic-boolean-network](https://angelazuluaga010-bit.github.io/HIV1-stochastic-boolean-network/)

---

## Question

Why is stable reactivation of the latent HIV-1 provirus so hard to achieve,
even under immune stimulation or latency-reversing agents? The latent reservoir
in resting CD4⁺ T cells is the main barrier to a cure, and its entry and exit
are governed by a small feedback circuit around the 5' LTR promoter, the viral
transactivator Tat and viral non-coding RNA (vncRNA).

## Model

A 7-node reduction of the 20-node network of
[Bensussen et al. (2018)](https://doi.org/10.3389/fphys.2018.01364):

| Node     | Update rule           |
|----------|-----------------------|
| `TNFa`   | `TNFa`                |
| `NFkB`   | `TNFa OR Tat`         |
| `HMTs`   | `vncRNA`              |
| `LTR5`   | `NFkB AND NOT HMTs`   |
| `vncRNA` | `LTR5 AND NOT Tat`    |
| `Tat`    | `LTR5 AND NOT vncRNA` |
| `p24Gag` | `Tat AND NOT vncRNA`  |

**Stochastic scheme:** synchronous deterministic update followed by an
independent bit flip of each node with probability *p* (the noise level).

Because the state space has only 2⁷ = 128 states, the dynamics are solved
**exactly** as a discrete-time Markov chain,

$$P_{x \to x'} = p^{\,d_H(F(x),x')}\,(1-p)^{\,n-d_H(F(x),x')},$$

and the stationary distribution is checked against Monte Carlo simulation
(300 replicates × 150 steps per noise level).

## Key results

| Noise *p* | Mean fraction of time in latency |
|-----------|----------------------------------|
| 0.00      | 1.000                            |
| 0.01      | 0.971                            |
| 0.05      | 0.881                            |
| 0.10      | 0.803                            |
| 0.20      | 0.686                            |

- **Latency is robust to low noise** but erodes steadily as *p* grows.
- Exact Markov probabilities agree with Monte Carlo estimates.
- Under a heuristic link to within-host spread,
  R<sub>eff</sub>(*p*) = R₀ · P(Activation | *p*) with R₀ = 8
  (Ribeiro et al., 2010), the median R<sub>eff</sub> is 0.24 at *p* = 0.01 and
  first crosses the critical threshold of 1 at *p* = 0.10 (R<sub>eff</sub> = 1.62).
  This mapping is a simplifying assumption of this project, not a result of
  the reference paper.

<p align="center">
  <img src="results/figures/fig3_markov_vs_montecarlo.png" width="48%">
  <img src="results/figures/fig6_effective_reproduction_number.png" width="48%">
</p>

## Repository structure

```
.
├── data/hiv1_boolean_rules.txt        # BoolNet rule file (7 nodes)
├── scripts/hiv1_markov_analysis.Rmd   # full analysis (literate R Markdown)
├── results/figures/                   # figures 1–6 (PNG, 300 dpi)
├── index.html                         # rendered report (GitHub Pages)
└── environment.yml                    # conda environment
```

## Reproduce

```bash
conda env create -f environment.yml
conda activate hiv1-sbn
Rscript -e 'rmarkdown::render("scripts/hiv1_markov_analysis.Rmd",
                              output_file = "index.html",
                              output_dir  = normalizePath("."))'
```

The random seed is fixed (`set.seed(2026)`), so figures and numbers are
reproducible.

## References

- Bensussen, A., Torres-Sosa, C., Gonzalez, R. A., & Díaz, J. (2018). Dynamics
  of the gene regulatory network of HIV-1 and the role of viral non-coding RNAs
  on latency reversion. *Frontiers in Physiology*, 9, 1364.
  https://doi.org/10.3389/fphys.2018.01364
- Ribeiro, R. M. et al. (2010). Estimation of the initial viral growth rate and
  basic reproductive number during acute HIV-1 infection. *Journal of
  Virology*, 84(12), 6096–6102. https://doi.org/10.1128/JVI.00127-10
- Müssel, C., Hopfensitz, M., & Kestler, H. A. (2010). BoolNet — an R package
  for generation, reconstruction and analysis of Boolean networks.
  *Bioinformatics*, 26(10), 1378–1380. https://doi.org/10.1093/bioinformatics/btq124

## Author

Angela Patricia Echavarría Zuluaga
