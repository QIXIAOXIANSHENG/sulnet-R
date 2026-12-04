# Scaled fallback against the formal run

CV minimum, paired replicates. L / W / H: designs where the first fit is lower / within / higher than the second by one paired SE; GM: geometric mean over designs of the ratio of mean errors. Study 3 'formal designs' are m1 at SNR 1, m6, Boston and CPS; 'new designs' are m1 at SNR 51 and m6 at SNR 10, fitted only in the scaled run (no panel baselines there).

## S1. Paired comparisons

| Comparison | Study 1 (17) | Study 2 Gaussian (51) | Study 2 binary (15) | Study 3 formal designs (4) | Study 3 new designs (2) | Study 4 (22) |
|---|---|---|---|---|---|---|
| lasso scaled vs lasso | 0 / 2 / 15 (1.043) | 8 / 28 / 15 (1.008) | 3 / 9 / 3 (0.999) | 1 / 2 / 1 (0.982) | 2 / 0 / 0 (0.681) | 2 / 13 / 7 (1.001) |
| relaxed scaled vs relaxed | 0 / 2 / 15 (1.035) | 8 / 26 / 17 (1.008) | 4 / 9 / 2 (0.999) | 0 / 0 / 4 (1.047) | 2 / 0 / 0 (0.790) | 1 / 14 / 7 (1.001) |
| lasso scaled vs uni | 7 / 5 / 5 (0.976) | 13 / 16 / 22 (1.017) | 1 / 8 / 6 (1.040) | 1 / 0 / 3 (1.083) | 2 / 0 / 0 (0.495) | 5 / 7 / 10 (1.002) |
| relaxed scaled vs uni | 8 / 5 / 4 (0.966) | 15 / 12 / 24 (1.013) | 1 / 8 / 6 (1.042) | 1 / 0 / 3 (1.095) | 2 / 0 / 0 (0.546) | 6 / 6 / 10 (1.002) |
| lasso vs uni | 9 / 5 / 3 (0.936) | 14 / 17 / 20 (1.009) | 1 / 7 / 7 (1.040) | 0 / 1 / 3 (1.103) | 1 / 0 / 1 (0.728) | 8 / 4 / 10 (1.002) |
| relaxed vs uni | 10 / 6 / 1 (0.933) | 17 / 14 / 20 (1.005) | 1 / 8 / 6 (1.042) | 2 / 0 / 2 (1.045) | 1 / 0 / 1 (0.691) | 7 / 6 / 9 (1.001) |
| lasso scaled vs lasso min | 10 / 1 / 6 (0.920) | 5 / 9 / 37 (1.054) | 1 / 1 / 13 (1.114) | 1 / 0 / 3 (0.996) |  | 4 / 3 / 15 (1.007) |
| relaxed scaled vs lasso min | 10 / 0 / 7 (0.910) | 4 / 10 / 37 (1.050) | 0 / 2 / 13 (1.116) | 1 / 0 / 3 (1.007) |  | 4 / 4 / 14 (1.007) |
| lasso vs lasso min | 11 / 0 / 6 (0.882) | 3 / 14 / 34 (1.045) | 1 / 1 / 13 (1.115) | 1 / 0 / 3 (1.014) |  | 3 / 5 / 14 (1.007) |
| relaxed vs lasso min | 11 / 0 / 6 (0.879) | 3 / 14 / 34 (1.042) | 1 / 1 / 13 (1.116) | 1 / 0 / 3 (0.962) |  | 3 / 8 / 11 (1.006) |

## S2. Study 3 mean RPE

| Design | no prior | lasso | lasso scaled | relaxed | relaxed scaled | lasso CV min |
|---|---|---|---|---|---|---|
| m1_snr1 | 0.3050 | 0.4027 | 0.4087 | 0.4074 | 0.4356 | 0.3419 |
| m1 | 0.5635 | 0.7353 | 0.4279 | 0.6783 | 0.4673 |  |
| m6 | 0.4655 | 0.4669 | 0.4216 | 0.4024 | 0.4289 | 0.6409 |
| m6_snr10 | 0.4474 | 0.1815 | 0.1446 | 0.1774 | 0.1605 |  |
| boston | 0.0558 | 0.0575 | 0.0586 | 0.0546 | 0.0573 | 0.0536 |
| cps | 0.0573 | 0.0620 | 0.0618 | 0.0605 | 0.0608 | 0.0539 |

Class and ratio of mean RPE:

| Design | lasso scaled vs lasso | relaxed scaled vs relaxed | lasso scaled vs no prior | relaxed scaled vs no prior | lasso vs no prior | relaxed vs no prior |
|---|---|---|---|---|---|---|
| m1_snr1 | W 1.015 | H 1.069 | H 1.340 | H 1.428 | H 1.320 | H 1.336 |
| m1 | L 0.582 | L 0.689 | L 0.759 | L 0.829 | H 1.305 | H 1.204 |
| m6 | L 0.903 | H 1.066 | L 0.906 | L 0.921 | W 1.003 | L 0.864 |
| m6_snr10 | L 0.797 | L 0.905 | L 0.323 | L 0.359 | L 0.406 | L 0.397 |
| boston | H 1.019 | H 1.049 | H 1.050 | H 1.028 | H 1.031 | L 0.980 |
| cps | W 0.997 | H 1.006 | H 1.080 | H 1.062 | H 1.083 | H 1.056 |

## S3. Study 1 per setting, scaled vs unscaled

| Setting | lasso scaled / lasso | relaxed scaled / relaxed |
|---|---|---|
| mixD_E98_snr5 | W 0.998 | W 1.003 |
| mixD_snr10 | H 1.003 | H 1.002 |
| mixD_snr2 | H 1.012 | H 1.009 |
| mixD_snr20 | H 1.003 | H 1.002 |
| mixD_snr5 | W 0.999 | W 1.001 |
| mixD_snr5_n200 | H 1.011 | H 1.009 |
| mixN_snr10 | H 1.045 | H 1.037 |
| mixN_snr2 | H 1.033 | H 1.020 |
| mixN_snr5 | H 1.046 | H 1.030 |
| mixS_snr1 | H 1.032 | H 1.038 |
| mixS_snr10 | H 1.079 | H 1.070 |
| mixS_snr2 | H 1.046 | H 1.032 |
| mixS_snr20 | H 1.036 | H 1.043 |
| mixS_snr5 | H 1.099 | H 1.080 |
| mixS_snr5_n100 | H 1.058 | H 1.045 |
| mixS_snr5_p100 | H 1.133 | H 1.084 |
| mixS_snr5_p200 | H 1.107 | H 1.104 |

## S4. Dropped predictors above the kept median, unscaled -> scaled

Mean per replicate over the lasso prior's full-data first stage (prior_scale_check.R). Right-sign / wrong-sign: dropped signals whose marginal sign is the true / the wrong one. The kept coefficients are identical in the two runs in every replicate.

| Prior | Design | Dropped right-sign signals | Right-sign above | Wrong-sign above | Nulls above |
|---|---|---|---|---|---|
| lasso | mixS | 6.06 | 6.05 -> 5.82 | 0.08 -> 0.03 | 19.92 -> 4.96 |
| lasso | mixN | 3.35 | 3.32 -> 3.10 | 0.01 -> 0.00 | 8.54 -> 4.80 |
| lasso | mixD | 4.00 | 3.69 -> 3.53 | 0.18 -> 0.04 | 2.54 -> 0.44 |
| lasso | m1_snr1 | 5.96 | 5.28 -> 1.77 | 0.31 -> 0.00 | 104.64 -> 5.33 |
| lasso | m1 | 0.23 | 0.20 -> 0.10 | 0.02 -> 0.00 | 134.94 -> 55.41 |
| lasso | m6 | 0.02 | 0.02 -> 0.02 | 0.96 -> 0.64 | 314.50 -> 53.19 |
| lasso | m6_snr10 | 0.00 | 0.00 -> 0.00 | 0.00 -> 0.00 | 356.74 -> 119.53 |
| lasso | boston | 1.24 | 1.14 -> 0.65 | 0.00 -> 0.00 | 0.17 -> 0.12 |
| lasso | cps | 0.61 | 0.32 -> 0.14 | 0.00 -> 0.00 | 0.41 -> 0.04 |
| relaxed | mixS | 6.06 | 6.02 -> 5.91 | 0.07 -> 0.04 | 11.85 -> 4.05 |
| relaxed | mixN | 3.35 | 3.29 -> 3.15 | 0.00 -> 0.00 | 7.14 -> 4.86 |
| relaxed | mixD | 4.00 | 3.63 -> 3.53 | 0.11 -> 0.04 | 1.82 -> 0.46 |
| relaxed | m1_snr1 | 5.96 | 3.83 -> 1.62 | 0.05 -> 0.00 | 33.01 -> 3.44 |
| relaxed | m1 | 0.23 | 0.18 -> 0.10 | 0.02 -> 0.00 | 118.53 -> 47.72 |
| relaxed | m6 | 0.02 | 0.02 -> 0.02 | 0.90 -> 0.56 | 149.90 -> 34.98 |
| relaxed | m6_snr10 | 0.00 | 0.00 -> 0.00 | 0.00 -> 0.00 | 268.40 -> 115.08 |
| relaxed | boston | 1.24 | 1.10 -> 0.72 | 0.00 -> 0.00 | 0.17 -> 0.12 |
| relaxed | cps | 0.61 | 0.22 -> 0.14 | 0.00 -> 0.00 | 0.19 -> 0.05 |

## S5. kappa and run time

kappa is undefined when the first stage keeps no predictor or drops none; the scaled fit then equals the unscaled one. Seconds are not comparable across the two runs in Study 3, whose scaled run adds the designs m1 and m6_snr10.

| Study | Prior | kappa 10% | kappa median | kappa 90% | Fits changed (kappa defined) | median seconds |
|---|---|---|---|---|---|---|
| designed | lasso scaled | 0.284 | 0.440 | 0.576 | 100% | 36.7 |
| designed | relaxed scaled | 0.454 | 0.599 | 0.746 | 100% | 35.8 |
| semisynth | lasso scaled | 0.272 | 0.606 | 1.680 | 60% | 5.7 |
| semisynth | relaxed scaled | 0.313 | 0.700 | 2.019 | 60% | 5.5 |
| robust | lasso scaled | 0.141 | 0.212 | 0.545 | 99% | 18.2 |
| robust | relaxed scaled | 0.254 | 0.449 | 0.714 | 99% | 18.6 |
| observed | lasso scaled | 0.302 | 0.623 | 1.638 | 61% | 5.8 |
| observed | relaxed scaled | 0.343 | 0.745 | 1.955 | 61% | 5.5 |

Median seconds per fit in the formal run, for reference:

| Study | no prior | lasso | relaxed |
|---|---|---|---|
| designed | 11.3 | 37.1 | 36.8 |
| semisynth | 2.7 | 4.9 | 4.9 |
| robust | 9.2 | 17.0 | 15.5 |
| observed | 3.7 | 5.1 | 5.1 |

