# Zig-Zag bridge sampler paper experiments

The five examples use the settings and outputs of the November 19
`main-19` and `supplement-2` drafts, the November 25 bivariate
Gaussian-mixture forecast subsection, and the November 29 Cox scaling
appendices. Each example has an R driver, its numerical sampler in C++
via Rcpp, and the reference files used to check the paper results.

| Example | Main outputs | Sampling code |
| --- | --- | --- |
| Univariate Cox | Gaussian and Cauchy posterior intensities, parameter summaries, and fixed-parameter comparison | [cox/run.R](cox/run.R), [cox/src/zigzag.cpp](cox/src/zigzag.cpp), [cox/src/diffusion_mh.cpp](cox/src/diffusion_mh.cpp) |
| Bivariate mixture | Zig-Zag and GP parameter table, forecast RMSE, and saddle contours | [mixture/run.R](mixture/run.R), [mixture/bridge.cpp](mixture/bridge.cpp), [mixture/gp.R](mixture/gp.R) |
| Survival | Stanford heart-transplant hazard, survival and parameter table | [survival/run.R](survival/run.R), [survival/src/survival.cpp](survival/src/survival.cpp) |
| Stochastic volatility | Four-stock annualised volatilities, parameter table and held-out covariance scores | [volatility/run.R](volatility/run.R), [volatility/src/stocks.cpp](volatility/src/stocks.cpp), [volatility/holdout](volatility/holdout/) |
| Scaling | Horizon and dimension figures, timing tables and integrated-rate work counts | [scaling/run.R](scaling/run.R), [scaling/cox-kernel.cpp](scaling/cox-kernel.cpp) |

## Run the examples

Use R 4.5.2 for the recorded environment. Replay needs `survival`,
`ggplot2`, and either Poppler's `pdftoppm` or the `ragg` R package.
Fresh inference also needs a C++ compiler and these R packages.

```r
install.packages(c("Rcpp", "jsonlite", "coda", "posterior", "survival", "ggplot2", "ragg"))
```

Run these commands from the repository root.

```sh
Rscript run.R replay all
Rscript verify.R
Rscript run.R smoke all
Rscript run.R fit survival
```

- `replay` redraws the manuscript figures and rebuilds tables from the
  archived results. It works offline.
- `smoke` compiles the samplers and checks short runs. It regenerates both
  published Cox records, checks the first 20 bivariate sweeps against the
  archived chain, checks survival risk-set integrals, exercises stock
  checkpoint continuation, and compares scaling work counts.
- `fit` generates new draws at the paper's run lengths. Select any example
  in the table or `all`. The optional final argument sets the output
  directory. The default is `results/<mode>/`.
- Set `ZIGZAG_WORKERS` to change the default of four R workers. The scaling
  benchmark measures one process. Independent chains use explicit seeds.

The complete Cauchy diffusion fit ran for 2,185,000 sweeps per chain and
used about 10.7 aggregate CPU hours in the original run. Cox and stock
production use the published sweep counts. New runs record their own
diagnostics and CPU times. Different platforms can produce different
Monte Carlo draws or timings.

## Experiment details

### Cox processes

The fixed inputs have 561 Gaussian-generated and 187 Cauchy-generated
events on `[0, 400]`. The Zig-Zag kernel uses the grouped-Poisson bridge
count sampler. The diffusion comparator uses Brownian layers and Poisson
augmentation. The supplementary fixed-parameter runs share the same
native kernels. Run them and the longer OU sensitivity check with the
commands below. The first argument is the number of workers.

```sh
Rscript cox/pilot/run.R 4 results/cox-pilot
Rscript cox/pilot/summarise.R results/cox-pilot
Rscript cox/pilot/sensitivity.R 4 results/cox-pilot 14
```

### Bivariate Gaussian mixture

The generator uses an Euler–Maruyama step of 0.005 and keeps the noisy
integer-time observations through time 1,000. The Zig-Zag fit uses
coordinatewise bridge updates with both switching rates scored in each
affected block, a joint Metropolis move for the ordered mixture
parameters, and a Gamma update for refreshment using switch labels.
The supplied implementation uses the archived acceptance bounds with
adaptive quadrature for unresolved comparisons. It retains 8,000
sweeps per chain after 1,200 warmup sweeps. The GP uses a Kalman filter
for two independent bivariate OU components. Forecasts use the same
40 starting positions and the archived diffusion reference at
horizons 1, 3 and 5.

### Stanford survival

The 103 records come from `survival::jasa`, with 75 deaths and 28
right-censored observations. Model time is measured in 100-day units.
The likelihood uses the exact risk-set-weighted exponential integral.
The PDF includes the Kaplan–Meier curve and number at risk. The later
two-panel layout is also generated from the same curves.

### Stochastic volatility

The full-sample fit uses 448 five-day return vectors for BAC, JPM, AXP and
GE, with generalised-Gaussian shape 1.5, speed 10 and refreshment 25. The
stock runner downloads the source data when available. To run offline,
set `ZIGZAG_STOCK_CSV` to the downloaded `10_dim_daily_return.csv`. The
reader checks the archived checksum and uses the paper's percentage
log-return convention. The smoke run uses synthetic returns when the
CSV is omitted. [Source data and documentation](https://journaldata.zbw.eu/dataset/multivariate-highfrequencybased-volatility-heavy-models)

```sh
ZIGZAG_STOCK_CSV=/path/to/10_dim_daily_return.csv Rscript run.R fit volatility
```

The separate [held-out comparison](volatility/holdout/README.md) fits the
Zig-Zag and Gaussian AR(1) factor models to 358 intervals and scores the
next 90 intervals.

### Time and dimension scaling

The horizon benchmark uses dimension fixed at 16 and reports 30 timed
sweeps per method and horizon, allocated as 8, 8, 7 and 7 across four
independent replicates. The dimension benchmarks hold the horizon at
64. The three-way experiment includes the dense coordinatewise scheme
through dimension 256, with the joint schemes measured through 512.
Fresh runs use the archived seeds and sweep counts. The measured unit
is a complete checkerboard sweep, including the end blocks. Reported
CPU times exclude simulation, setup and warmup.

## Verification

On R 4.5.2 the fresh Stanford survival fit reproduced the archived
parameter and curve summaries. All four Gaussian Zig-Zag Cox chains
reproduced their archived retained parameter draws. The bivariate
forecast rerun from the archived parameters reproduced the GP fit,
per-start forecast scores, RMSE and saddle endpoints. The fresh
scaling runs reproduced the work counts and simulated event and switch
counts across all 228 timing replicates. The stock kernel and both
forecast engines passed with synthetic returns.
