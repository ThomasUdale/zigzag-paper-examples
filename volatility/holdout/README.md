# Held-out factor stochastic volatility

The first 358 five-day return vectors determine stock selection and the
training fits. The same four stocks are scored over the next 90
intervals. Each particle forecast is recorded before the observed
return updates its state. The Gaussian comparator uses elliptical slice
updates for Gaussian AR(1) log-variances.

Use an absolute path to the cited `10_dim_daily_return.csv`. These
commands reproduce the main comparison and the diagnostics used in the
supplement. Fit and score outputs go to `volatility/holdout/results/`.
The default worker count is four.

```sh
csv=/path/to/10_dim_daily_return.csv
code=volatility/holdout/code

Rscript "$code/fit_zz.R" "$csv"
Rscript "$code/fit_zz.R" "$csv" 4 20000 4000 c10_g50 _extended
Rscript "$code/fit_sv_ess.R" "$csv" 24000 3000 _extended

Rscript "$code/score.R" "$csv" c05_g25 c10_g25 c20_g25
ZZ_PRED_FIT_TAG=_extended ZZ_PRED_SCORE_TAG=_extended \
  Rscript "$code/score.R" "$csv" c10_g50 factor_sv
Rscript "$code/summarise.R" "$csv"
```

The main scores average three runs with 96 equally weighted training
posterior draws and 128 particles per draw. The summary includes the
Dawid–Sebastiani score, mixture log predictive density, training
diagnostics and a paired block-bootstrap comparison.

For the return-transformation check, apply `log1p` to each fractional
daily return before aggregating the five-day groups.

```sh
ZZ_RETURN_ENCODING=simple Rscript "$code/fit_zz.R" "$csv" 4 10000 4000 c10_g25 _simple
ZZ_RETURN_ENCODING=simple ZZ_PRED_FIT_TAG=_simple ZZ_PRED_SCORE_TAG=_simple \
  Rscript "$code/score.R" "$csv" c10_g25
Rscript "$code/encoding-moments.R"
```

For the particle-count sensitivity at refreshment rate 25, run the
three Zig-Zag fits through the larger forecast.

```sh
ZZ_PRED_N_DRAWS=288 ZZ_PRED_N_PARTICLES=256 ZZ_PRED_REPS=1 ZZ_PRED_SCORE_TAG=_particles \
  Rscript "$code/score.R" "$csv" c05_g25 c10_g25 c20_g25
```
