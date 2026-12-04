# Pilot tables

16 designs, 20 replicates each (replicates the screen did not use).

## A. Baselines and the 1-SE set (means over replicates)

| design | adalasso_uni RPE | uniLasso RPE | reversed | bad twists | good twists | adalasso_uni is the better baseline | 1-SE set: share of models with 0 bad twists | ... with fewer bad twists, no lost good twist, no new wrong sign |
|---|---|---|---|---|---|---|---|---|
| main: mixD_snr5 | 0.134 | 0.573 | 1.74 | 5.13 | - | - | - | - |
| main: mixS_snr5 | 0.163 | 0.574 | 0.66 | 1.92 | - | - | - | - |
| mushroom, dense_norm2, n 425, SNR 5 | 0.244 | 0.418 | 15.20 | 9.65 | 12.75 | 100% | 2% | 6% |
| Singh2002, ridge1, n 120, SNR 20 | 1.026 | 1.549 | 8.30 | 5.25 | 12.45 | 90% | 7% | 4% |
| Golub1999, ridge1, n 300, SNR 5 | 0.198 | 0.254 | 6.90 | 4.60 | 7.45 | 80% | 15% | 2% |
| Koussounadis2014, dense_norm2, n 120, SNR 20 | 1.067 | 2.115 | 9.05 | 5.80 | 12.85 | 100% | 0% | 8% |
| superconductor, dense_norm2, n 385, SNR 20 | 0.213 | 1.990 | 10.25 | 4.95 | 19.25 | 100% | 1% | 2% |
| GrowthData, dense_norm1, n 255, SNR 20 | 0.230 | 1.949 | 9.85 | 5.95 | 12.50 | 100% | 2% | 11% |
| whoari, ridge1, n 330, SNR 5 | 0.250 | 0.331 | 9.15 | 4.80 | 15.60 | 90% | 20% | 3% |
| arcene, ridge1, n 300, SNR 5 | 0.259 | 0.669 | 7.35 | 4.60 | 12.40 | 100% | 11% | 7% |
| sonar, ridge1, n 120, SNR 20 | 0.760 | 1.247 | 4.60 | 3.45 | 8.10 | 95% | 24% | 4% |
| Scheetz2006, ridge1, n 120, SNR 20 | 0.734 | 1.156 | 6.05 | 4.30 | 8.10 | 85% | 8% | 3% |
| equity_premium_macro_tech, prior_unif2, n 100, SNR 20 | 0.401 | 0.775 | 2.30 | 2.65 | 3.00 | 95% | 28% | 20% |
| equity_premium_macro, prior_unif1, n 100, SNR 5 | 0.132 | 0.166 | 0.65 | 0.85 | 0.30 | 40% | 56% | 28% |
| spectf_heart, sparse_unif1, n 250, SNR 20 | 0.175 | 2.787 | 0.00 | 12.60 | 1.70 | 100% | 1% | 24% |
| brca1, sparse_unif1, n 300, SNR 20 | 0.158 | 0.263 | 0.00 | 12.30 | 0.30 | 55% | 3% | 28% |
| BostonHousing2, dense_norm1, n 100, SNR 5 | 0.120 | 0.236 | 1.35 | 1.35 | 1.00 | 95% | 38% | 30% |
| Computers, dense_norm1, n 250, SNR 1 | 0.046 | 0.062 | 1.05 | 0.95 | 0.95 | 60% | 44% | 11% |

## B. Selected models (means over replicates)

| design | model | RPE | reversed | bad twists | good twists | signals at 0 | false positives |
|---|---|---|---|---|---|---|---|
| main: mixD_snr5 | adalasso_uni (CV min) | 0.134 | 1.74 | 5.13 | - | 2.94 | 12.05 |
| main: mixD_snr5 | adalasso_uni path, 1-SE | 0.196 | 0.12 | 0.27 | - | 10.74 | 2.10 |
| main: mixD_snr5 | suni2D, anchored 1-SE | 0.199 | 0.07 | 0.09 | - | 6.73 | 8.03 |
| main: mixD_snr5 | suni2D, CV min | 0.134 | 1.47 | 3.79 | - | 3.41 | 11.38 |
| main: mixD_snr5 | suni2D + true-sign prior, anchored 1-SE | 0.123 | 0.00 | 0.00 | - | 4.96 | 8.58 |
| main: mixD_snr5 | suni2D, best-signs member of the 1-SE set | 0.134 | 0.05 | 0.07 | - | 5.50 | 8.66 |
| main: mixS_snr5 | adalasso_uni (CV min) | 0.163 | 0.66 | 1.92 | - | 4.74 | 6.75 |
| main: mixS_snr5 | adalasso_uni path, 1-SE | 0.265 | 0.04 | 0.08 | - | 6.22 | 1.71 |
| main: mixS_snr5 | suni2D, anchored 1-SE | 0.274 | 0.06 | 0.12 | - | 5.84 | 5.21 |
| main: mixS_snr5 | suni2D, CV min | 0.163 | 0.56 | 1.66 | - | 4.86 | 6.78 |
| main: mixS_snr5 | suni2D + true-sign prior, anchored 1-SE | 0.151 | 0.00 | 0.00 | - | 5.58 | 5.48 |
| main: mixS_snr5 | suni2D, best-signs member of the 1-SE set | 0.158 | 0.02 | 0.06 | - | 5.55 | 4.80 |
| mushroom, dense_norm2, n 425, SNR 5 | adalasso_uni (CV min) | 0.244 | 15.20 | 9.65 | 12.75 | 4.65 | 0.00 |
| mushroom, dense_norm2, n 425, SNR 5 | adalasso_uni path, 1-SE | 0.319 | 8.85 | 4.85 | 8.65 | 20.15 | 0.00 |
| mushroom, dense_norm2, n 425, SNR 5 | suni2D, anchored 1-SE | 0.315 | 7.65 | 2.80 | 5.15 | 21.50 | 0.00 |
| mushroom, dense_norm2, n 425, SNR 5 | suni2D, package cv.1se | 0.311 | 7.80 | 2.95 | 5.35 | 20.65 | 0.00 |
| mushroom, dense_norm2, n 425, SNR 5 | suni2D, CV min | 0.245 | 13.15 | 7.90 | 11.05 | 8.20 | 0.00 |
| mushroom, dense_norm2, n 425, SNR 5 | suni2D + true-sign prior, anchored 1-SE | 0.200 | 0.00 | 0.00 | 13.75 | 16.70 | 0.00 |
| mushroom, dense_norm2, n 425, SNR 5 | suni2D, best-signs member of the 1-SE set | 0.295 | 6.90 | 2.35 | 6.85 | 20.55 | 0.00 |
| Singh2002, ridge1, n 120, SNR 20 | adalasso_uni (CV min) | 1.026 | 8.30 | 5.25 | 12.45 | 7.85 | 0.00 |
| Singh2002, ridge1, n 120, SNR 20 | adalasso_uni path, 1-SE | 1.161 | 6.25 | 3.70 | 9.55 | 15.95 | 0.00 |
| Singh2002, ridge1, n 120, SNR 20 | suni2D, anchored 1-SE | 1.217 | 4.05 | 1.70 | 5.25 | 21.05 | 0.00 |
| Singh2002, ridge1, n 120, SNR 20 | suni2D, package cv.1se | 1.166 | 4.40 | 1.80 | 5.85 | 19.40 | 0.00 |
| Singh2002, ridge1, n 120, SNR 20 | suni2D, CV min | 1.013 | 6.60 | 3.85 | 10.00 | 11.90 | 0.00 |
| Singh2002, ridge1, n 120, SNR 20 | suni2D + true-sign prior, anchored 1-SE | 0.800 | 0.00 | 0.00 | 12.95 | 15.00 | 0.00 |
| Singh2002, ridge1, n 120, SNR 20 | suni2D, best-signs member of the 1-SE set | 1.142 | 3.95 | 1.20 | 7.20 | 18.10 | 0.00 |
| Golub1999, ridge1, n 300, SNR 5 | adalasso_uni (CV min) | 0.198 | 6.90 | 4.60 | 7.45 | 17.50 | 0.00 |
| Golub1999, ridge1, n 300, SNR 5 | adalasso_uni path, 1-SE | 0.272 | 2.80 | 1.85 | 3.70 | 29.30 | 0.00 |
| Golub1999, ridge1, n 300, SNR 5 | suni2D, anchored 1-SE | 0.255 | 3.75 | 0.45 | 1.05 | 27.75 | 0.00 |
| Golub1999, ridge1, n 300, SNR 5 | suni2D, package cv.1se | 0.256 | 3.75 | 0.45 | 0.95 | 27.75 | 0.00 |
| Golub1999, ridge1, n 300, SNR 5 | suni2D, CV min | 0.211 | 6.40 | 3.70 | 5.85 | 19.40 | 0.00 |
| Golub1999, ridge1, n 300, SNR 5 | suni2D + true-sign prior, anchored 1-SE | 0.185 | 0.00 | 0.00 | 8.20 | 22.80 | 0.00 |
| Golub1999, ridge1, n 300, SNR 5 | suni2D, best-signs member of the 1-SE set | 0.230 | 3.00 | 0.10 | 2.95 | 25.90 | 0.00 |
| Koussounadis2014, dense_norm2, n 120, SNR 20 | adalasso_uni (CV min) | 1.067 | 9.05 | 5.80 | 12.85 | 7.45 | 0.00 |
| Koussounadis2014, dense_norm2, n 120, SNR 20 | adalasso_uni path, 1-SE | 1.198 | 6.15 | 3.75 | 10.15 | 16.40 | 0.00 |
| Koussounadis2014, dense_norm2, n 120, SNR 20 | suni2D, anchored 1-SE | 1.243 | 6.15 | 3.05 | 8.10 | 16.25 | 0.00 |
| Koussounadis2014, dense_norm2, n 120, SNR 20 | suni2D, package cv.1se | 1.264 | 6.65 | 3.10 | 8.25 | 15.60 | 0.00 |
| Koussounadis2014, dense_norm2, n 120, SNR 20 | suni2D, CV min | 1.101 | 9.20 | 5.75 | 12.25 | 7.45 | 0.00 |
| Koussounadis2014, dense_norm2, n 120, SNR 20 | suni2D + true-sign prior, anchored 1-SE | 0.874 | 0.00 | 0.00 | 14.35 | 13.95 | 0.00 |
| Koussounadis2014, dense_norm2, n 120, SNR 20 | suni2D, best-signs member of the 1-SE set | 1.136 | 5.25 | 2.20 | 9.70 | 15.25 | 0.00 |
| superconductor, dense_norm2, n 385, SNR 20 | adalasso_uni (CV min) | 0.213 | 10.25 | 4.95 | 19.25 | 18.45 | 0.00 |
| superconductor, dense_norm2, n 385, SNR 20 | adalasso_uni path, 1-SE | 0.314 | 6.15 | 3.10 | 13.50 | 34.55 | 0.00 |
| superconductor, dense_norm2, n 385, SNR 20 | suni2D, anchored 1-SE | 0.319 | 5.90 | 2.70 | 9.95 | 37.00 | 0.00 |
| superconductor, dense_norm2, n 385, SNR 20 | suni2D, package cv.1se | 0.308 | 5.65 | 2.40 | 9.60 | 36.90 | 0.00 |
| superconductor, dense_norm2, n 385, SNR 20 | suni2D, CV min | 0.215 | 9.00 | 4.30 | 17.40 | 22.65 | 0.00 |
| superconductor, dense_norm2, n 385, SNR 20 | suni2D + true-sign prior, anchored 1-SE | 0.199 | 0.00 | 0.00 | 19.80 | 28.15 | 0.00 |
| superconductor, dense_norm2, n 385, SNR 20 | suni2D, best-signs member of the 1-SE set | 0.269 | 5.05 | 1.85 | 14.25 | 31.70 | 0.00 |
| GrowthData, dense_norm1, n 255, SNR 20 | adalasso_uni (CV min) | 0.230 | 9.85 | 5.95 | 12.50 | 4.15 | 0.00 |
| GrowthData, dense_norm1, n 255, SNR 20 | adalasso_uni path, 1-SE | 0.304 | 5.40 | 2.30 | 9.40 | 13.15 | 0.00 |
| GrowthData, dense_norm1, n 255, SNR 20 | suni2D, anchored 1-SE | 0.363 | 5.45 | 2.00 | 8.45 | 14.90 | 0.00 |
| GrowthData, dense_norm1, n 255, SNR 20 | suni2D, package cv.1se | 0.361 | 5.60 | 2.15 | 8.65 | 14.50 | 0.00 |
| GrowthData, dense_norm1, n 255, SNR 20 | suni2D, CV min | 0.251 | 8.35 | 4.50 | 11.60 | 7.15 | 0.00 |
| GrowthData, dense_norm1, n 255, SNR 20 | suni2D + true-sign prior, anchored 1-SE | 0.223 | 0.00 | 0.00 | 13.25 | 12.40 | 0.00 |
| GrowthData, dense_norm1, n 255, SNR 20 | suni2D, best-signs member of the 1-SE set | 0.291 | 4.75 | 1.50 | 10.35 | 12.80 | 0.00 |
| whoari, ridge1, n 330, SNR 5 | adalasso_uni (CV min) | 0.250 | 9.15 | 4.80 | 15.60 | 9.85 | 0.00 |
| whoari, ridge1, n 330, SNR 5 | adalasso_uni path, 1-SE | 0.357 | 3.60 | 1.90 | 8.15 | 31.10 | 0.00 |
| whoari, ridge1, n 330, SNR 5 | suni2D, anchored 1-SE | 0.329 | 3.90 | 0.75 | 2.45 | 31.55 | 0.00 |
| whoari, ridge1, n 330, SNR 5 | suni2D, package cv.1se | 0.322 | 4.00 | 0.80 | 2.45 | 30.85 | 0.00 |
| whoari, ridge1, n 330, SNR 5 | suni2D, CV min | 0.260 | 8.20 | 3.80 | 13.35 | 12.40 | 0.00 |
| whoari, ridge1, n 330, SNR 5 | suni2D + true-sign prior, anchored 1-SE | 0.209 | 0.00 | 0.00 | 15.70 | 18.50 | 0.00 |
| whoari, ridge1, n 330, SNR 5 | suni2D, best-signs member of the 1-SE set | 0.282 | 3.95 | 0.55 | 7.30 | 24.60 | 0.00 |
| arcene, ridge1, n 300, SNR 5 | adalasso_uni (CV min) | 0.259 | 7.35 | 4.60 | 12.40 | 5.60 | 0.00 |
| arcene, ridge1, n 300, SNR 5 | adalasso_uni path, 1-SE | 0.349 | 3.00 | 1.90 | 8.85 | 17.65 | 0.00 |
| arcene, ridge1, n 300, SNR 5 | suni2D, anchored 1-SE | 0.371 | 2.10 | 0.65 | 6.00 | 19.45 | 0.00 |
| arcene, ridge1, n 300, SNR 5 | suni2D, package cv.1se | 0.365 | 2.25 | 0.65 | 6.10 | 19.15 | 0.00 |
| arcene, ridge1, n 300, SNR 5 | suni2D, CV min | 0.263 | 6.15 | 3.50 | 11.20 | 7.70 | 0.00 |
| arcene, ridge1, n 300, SNR 5 | suni2D + true-sign prior, anchored 1-SE | 0.219 | 0.00 | 0.00 | 13.00 | 12.55 | 0.00 |
| arcene, ridge1, n 300, SNR 5 | suni2D, best-signs member of the 1-SE set | 0.301 | 2.00 | 0.50 | 8.35 | 16.40 | 0.00 |
| sonar, ridge1, n 120, SNR 20 | adalasso_uni (CV min) | 0.760 | 4.60 | 3.45 | 8.10 | 18.00 | 0.00 |
| sonar, ridge1, n 120, SNR 20 | adalasso_uni path, 1-SE | 1.007 | 2.05 | 1.55 | 5.55 | 27.90 | 0.00 |
| sonar, ridge1, n 120, SNR 20 | suni2D, anchored 1-SE | 1.059 | 1.10 | 0.15 | 2.50 | 29.35 | 0.00 |
| sonar, ridge1, n 120, SNR 20 | suni2D, package cv.1se | 0.971 | 1.45 | 0.20 | 2.85 | 27.80 | 0.00 |
| sonar, ridge1, n 120, SNR 20 | suni2D, CV min | 0.760 | 3.85 | 2.40 | 6.55 | 19.80 | 0.00 |
| sonar, ridge1, n 120, SNR 20 | suni2D + true-sign prior, anchored 1-SE | 0.683 | 0.00 | 0.00 | 8.85 | 21.20 | 0.00 |
| sonar, ridge1, n 120, SNR 20 | suni2D, best-signs member of the 1-SE set | 0.856 | 1.05 | 0.05 | 5.85 | 24.60 | 0.00 |
| Scheetz2006, ridge1, n 120, SNR 20 | adalasso_uni (CV min) | 0.734 | 6.05 | 4.30 | 8.10 | 18.45 | 0.00 |
| Scheetz2006, ridge1, n 120, SNR 20 | adalasso_uni path, 1-SE | 0.891 | 4.20 | 3.15 | 5.70 | 26.80 | 0.00 |
| Scheetz2006, ridge1, n 120, SNR 20 | suni2D, anchored 1-SE | 0.900 | 3.75 | 1.85 | 3.45 | 27.25 | 0.00 |
| Scheetz2006, ridge1, n 120, SNR 20 | suni2D, package cv.1se | 0.885 | 3.95 | 1.60 | 3.20 | 26.60 | 0.00 |
| Scheetz2006, ridge1, n 120, SNR 20 | suni2D, CV min | 0.796 | 5.95 | 3.55 | 6.40 | 19.30 | 0.00 |
| Scheetz2006, ridge1, n 120, SNR 20 | suni2D + true-sign prior, anchored 1-SE | 0.648 | 0.00 | 0.00 | 9.10 | 22.30 | 0.00 |
| Scheetz2006, ridge1, n 120, SNR 20 | suni2D, best-signs member of the 1-SE set | 0.767 | 3.25 | 1.05 | 4.80 | 25.40 | 0.00 |
| equity_premium_macro_tech, prior_unif2, n 100, SNR 20 | adalasso_uni (CV min) | 0.401 | 2.30 | 2.65 | 3.00 | 1.85 | 0.70 |
| equity_premium_macro_tech, prior_unif2, n 100, SNR 20 | adalasso_uni path, 1-SE | 0.615 | 0.75 | 0.90 | 1.55 | 6.60 | 0.35 |
| equity_premium_macro_tech, prior_unif2, n 100, SNR 20 | suni2D, anchored 1-SE | 0.576 | 0.45 | 0.50 | 1.25 | 6.00 | 0.20 |
| equity_premium_macro_tech, prior_unif2, n 100, SNR 20 | suni2D, package cv.1se | 0.575 | 0.45 | 0.50 | 1.25 | 6.00 | 0.20 |
| equity_premium_macro_tech, prior_unif2, n 100, SNR 20 | suni2D, CV min | 0.419 | 1.75 | 2.00 | 2.65 | 2.75 | 0.60 |
| equity_premium_macro_tech, prior_unif2, n 100, SNR 20 | suni2D + true-sign prior, anchored 1-SE | 0.351 | 0.00 | 0.00 | 2.90 | 4.30 | 0.30 |
| equity_premium_macro_tech, prior_unif2, n 100, SNR 20 | suni2D, best-signs member of the 1-SE set | 0.430 | 0.35 | 0.35 | 2.00 | 4.50 | 0.15 |
| equity_premium_macro, prior_unif1, n 100, SNR 5 | adalasso_uni (CV min) | 0.132 | 0.65 | 0.85 | 0.30 | 0.35 | 0.85 |
| equity_premium_macro, prior_unif1, n 100, SNR 5 | adalasso_uni path, 1-SE | 0.252 | 0.00 | 0.05 | 0.20 | 1.40 | 0.35 |
| equity_premium_macro, prior_unif1, n 100, SNR 5 | suni2D, anchored 1-SE | 0.154 | 0.00 | 0.00 | 0.10 | 1.15 | 0.50 |
| equity_premium_macro, prior_unif1, n 100, SNR 5 | suni2D, package cv.1se | 0.154 | 0.00 | 0.00 | 0.10 | 1.15 | 0.50 |
| equity_premium_macro, prior_unif1, n 100, SNR 5 | suni2D, CV min | 0.122 | 0.35 | 0.40 | 0.30 | 0.60 | 0.65 |
| equity_premium_macro, prior_unif1, n 100, SNR 5 | suni2D + true-sign prior, anchored 1-SE | 0.117 | 0.00 | 0.00 | 0.30 | 1.00 | 0.65 |
| equity_premium_macro, prior_unif1, n 100, SNR 5 | suni2D, best-signs member of the 1-SE set | 0.107 | 0.00 | 0.00 | 0.30 | 0.90 | 0.60 |
| spectf_heart, sparse_unif1, n 250, SNR 20 | adalasso_uni (CV min) | 0.175 | 0.00 | 12.60 | 1.70 | 0.00 | 26.35 |
| spectf_heart, sparse_unif1, n 250, SNR 20 | adalasso_uni path, 1-SE | 0.192 | 0.00 | 9.20 | 1.70 | 0.00 | 19.75 |
| spectf_heart, sparse_unif1, n 250, SNR 20 | suni2D, anchored 1-SE | 0.270 | 0.00 | 6.75 | 1.70 | 0.00 | 18.50 |
| spectf_heart, sparse_unif1, n 250, SNR 20 | suni2D, package cv.1se | 0.265 | 0.00 | 7.05 | 1.70 | 0.00 | 19.00 |
| spectf_heart, sparse_unif1, n 250, SNR 20 | suni2D, CV min | 0.158 | 0.00 | 10.70 | 1.70 | 0.00 | 23.75 |
| spectf_heart, sparse_unif1, n 250, SNR 20 | suni2D + true-sign prior, anchored 1-SE | 0.097 | 0.00 | 0.00 | 1.70 | 0.00 | 10.95 |
| spectf_heart, sparse_unif1, n 250, SNR 20 | suni2D, best-signs member of the 1-SE set | 0.206 | 0.00 | 6.05 | 1.70 | 0.00 | 17.65 |
| brca1, sparse_unif1, n 300, SNR 20 | adalasso_uni (CV min) | 0.158 | 0.00 | 12.30 | 0.30 | 0.00 | 27.95 |
| brca1, sparse_unif1, n 300, SNR 20 | adalasso_uni path, 1-SE | 0.261 | 0.00 | 5.85 | 0.25 | 0.05 | 15.60 |
| brca1, sparse_unif1, n 300, SNR 20 | suni2D, anchored 1-SE | 0.209 | 0.00 | 1.20 | 0.10 | 0.20 | 16.30 |
| brca1, sparse_unif1, n 300, SNR 20 | suni2D, package cv.1se | 0.211 | 0.00 | 1.30 | 0.10 | 0.20 | 16.50 |
| brca1, sparse_unif1, n 300, SNR 20 | suni2D, CV min | 0.161 | 0.00 | 7.10 | 0.25 | 0.05 | 23.60 |
| brca1, sparse_unif1, n 300, SNR 20 | suni2D + true-sign prior, anchored 1-SE | 0.111 | 0.00 | 0.00 | 0.30 | 0.00 | 14.10 |
| brca1, sparse_unif1, n 300, SNR 20 | suni2D, best-signs member of the 1-SE set | 0.188 | 0.00 | 1.15 | 0.20 | 0.10 | 15.75 |
| BostonHousing2, dense_norm1, n 100, SNR 5 | adalasso_uni (CV min) | 0.120 | 1.35 | 1.35 | 1.00 | 1.65 | 0.00 |
| BostonHousing2, dense_norm1, n 100, SNR 5 | adalasso_uni path, 1-SE | 0.243 | 0.20 | 0.20 | 0.75 | 5.00 | 0.00 |
| BostonHousing2, dense_norm1, n 100, SNR 5 | suni2D, anchored 1-SE | 0.216 | 0.00 | 0.00 | 0.25 | 5.60 | 0.00 |
| BostonHousing2, dense_norm1, n 100, SNR 5 | suni2D, package cv.1se | 0.216 | 0.00 | 0.00 | 0.25 | 5.50 | 0.00 |
| BostonHousing2, dense_norm1, n 100, SNR 5 | suni2D, CV min | 0.119 | 1.15 | 1.15 | 0.95 | 2.15 | 0.00 |
| BostonHousing2, dense_norm1, n 100, SNR 5 | suni2D + true-sign prior, anchored 1-SE | 0.096 | 0.00 | 0.00 | 1.00 | 3.20 | 0.00 |
| BostonHousing2, dense_norm1, n 100, SNR 5 | suni2D, best-signs member of the 1-SE set | 0.123 | 0.00 | 0.00 | 0.90 | 3.65 | 0.00 |
| Computers, dense_norm1, n 250, SNR 1 | adalasso_uni (CV min) | 0.046 | 1.05 | 0.95 | 0.95 | 0.35 | 0.00 |
| Computers, dense_norm1, n 250, SNR 1 | adalasso_uni path, 1-SE | 0.120 | 0.05 | 0.05 | 0.05 | 3.85 | 0.00 |
| Computers, dense_norm1, n 250, SNR 1 | suni2D, anchored 1-SE | 0.063 | 0.10 | 0.00 | 0.00 | 2.45 | 0.00 |
| Computers, dense_norm1, n 250, SNR 1 | suni2D, package cv.1se | 0.063 | 0.10 | 0.00 | 0.00 | 2.45 | 0.00 |
| Computers, dense_norm1, n 250, SNR 1 | suni2D, CV min | 0.049 | 0.80 | 0.70 | 0.70 | 1.00 | 0.00 |
| Computers, dense_norm1, n 250, SNR 1 | suni2D + true-sign prior, anchored 1-SE | 0.042 | 0.00 | 0.00 | 0.95 | 1.40 | 0.00 |
| Computers, dense_norm1, n 250, SNR 1 | suni2D, best-signs member of the 1-SE set | 0.056 | 0.05 | 0.00 | 0.60 | 1.80 | 0.00 |

## C. Paired differences, mean (SE)

| design | RPE: suni2D 1-SE minus adalasso_uni | bad twists: suni2D 1-SE minus adalasso_uni | RPE: suni2D 1-SE minus adalasso_uni 1-SE | bad twists: suni2D 1-SE minus adalasso_uni 1-SE | signals at 0: suni2D 1-SE minus adalasso_uni 1-SE | RPE: prior 1-SE minus adalasso_uni |
|---|---|---|---|---|---|---|
| mushroom, dense_norm2, n 425, SNR 5 | 0.071 (0.013) | -6.850 (0.809) | -0.003 (0.013) | -2.050 (0.573) | 1.350 (1.155) | -0.045 (0.006) |
| Singh2002, ridge1, n 120, SNR 20 | 0.191 (0.072) | -3.550 (0.564) | 0.056 (0.071) | -2.000 (0.543) | 5.100 (1.704) | -0.226 (0.032) |
| Golub1999, ridge1, n 300, SNR 5 | 0.057 (0.007) | -4.150 (0.582) | -0.018 (0.010) | -1.400 (0.320) | -1.550 (1.153) | -0.013 (0.003) |
| Koussounadis2014, dense_norm2, n 120, SNR 20 | 0.176 (0.068) | -2.750 (0.307) | 0.045 (0.049) | -0.700 (0.325) | -0.150 (1.009) | -0.192 (0.038) |
| superconductor, dense_norm2, n 385, SNR 20 | 0.106 (0.016) | -2.250 (0.660) | 0.005 (0.017) | -0.400 (0.373) | 2.450 (1.032) | -0.015 (0.006) |
| GrowthData, dense_norm1, n 255, SNR 20 | 0.133 (0.024) | -3.950 (0.521) | 0.059 (0.024) | -0.300 (0.300) | 1.750 (0.879) | -0.007 (0.013) |
| whoari, ridge1, n 330, SNR 5 | 0.080 (0.013) | -4.050 (0.495) | -0.028 (0.017) | -1.150 (0.244) | 0.450 (1.718) | -0.040 (0.006) |
| arcene, ridge1, n 300, SNR 5 | 0.112 (0.016) | -3.950 (0.540) | 0.021 (0.017) | -1.250 (0.228) | 1.800 (0.766) | -0.040 (0.006) |
| sonar, ridge1, n 120, SNR 20 | 0.299 (0.047) | -3.300 (0.291) | 0.052 (0.037) | -1.400 (0.303) | 1.450 (0.958) | -0.077 (0.018) |
| Scheetz2006, ridge1, n 120, SNR 20 | 0.166 (0.058) | -2.450 (0.634) | 0.009 (0.052) | -1.300 (0.581) | 0.450 (1.255) | -0.087 (0.023) |
| equity_premium_macro_tech, prior_unif2, n 100, SNR 20 | 0.175 (0.032) | -2.150 (0.399) | -0.039 (0.031) | -0.400 (0.234) | -0.600 (0.483) | -0.050 (0.012) |
| equity_premium_macro, prior_unif1, n 100, SNR 5 | 0.022 (0.018) | -0.850 (0.196) | -0.097 (0.023) | -0.050 (0.050) | -0.250 (0.176) | -0.015 (0.006) |
| spectf_heart, sparse_unif1, n 250, SNR 20 | 0.095 (0.067) | -5.850 (0.898) | 0.079 (0.060) | -2.450 (0.742) | 0.000 (0.000) | -0.078 (0.012) |
| brca1, sparse_unif1, n 300, SNR 20 | 0.051 (0.039) | -11.100 (1.263) | -0.052 (0.039) | -4.650 (0.862) | 0.150 (0.082) | -0.048 (0.008) |
| BostonHousing2, dense_norm1, n 100, SNR 5 | 0.095 (0.009) | -1.350 (0.196) | -0.027 (0.023) | -0.200 (0.092) | 0.600 (0.419) | -0.025 (0.006) |
| Computers, dense_norm1, n 250, SNR 1 | 0.017 (0.004) | -0.950 (0.135) | -0.057 (0.008) | -0.050 (0.050) | -1.400 (0.197) | -0.004 (0.001) |

## D. Endpoint checks and run time

| design | replicates | tau = 0 row minus adalasso_uni, RPE: mean (max abs) | tau = 0 row CV min at the last zeta | tau = Inf row minus uniLasso, RPE (mean) | seconds per replicate |
|---|---|---|---|---|---|
| mushroom, dense_norm2, n 425, SNR 5 | 20 | -0.002 (0.048) | 10% | -0.005 | 97 |
| Singh2002, ridge1, n 120, SNR 20 | 20 | -0.013 (0.27) | 10% | 0.033 | 24 |
| Golub1999, ridge1, n 300, SNR 5 | 20 | -0.000 (0.0038) | 0% | 0.008 | 28 |
| Koussounadis2014, dense_norm2, n 120, SNR 20 | 20 | 0.007 (0.1) | 0% | 0.006 | 35 |
| superconductor, dense_norm2, n 385, SNR 20 | 20 | 0.004 (0.022) | 15% | 0.002 | 119 |
| GrowthData, dense_norm1, n 255, SNR 20 | 20 | 0.023 (0.3) | 30% | -0.001 | 78 |
| whoari, ridge1, n 330, SNR 5 | 20 | -0.002 (0.013) | 20% | 0.004 | 29 |
| arcene, ridge1, n 300, SNR 5 | 20 | -0.003 (0.049) | 15% | 0.014 | 53 |
| sonar, ridge1, n 120, SNR 20 | 20 | 0.002 (0.062) | 0% | -0.010 | 26 |
| Scheetz2006, ridge1, n 120, SNR 20 | 20 | 0.014 (0.33) | 0% | -0.000 | 24 |
| equity_premium_macro_tech, prior_unif2, n 100, SNR 20 | 20 | -0.001 (0.12) | 25% | 0.017 | 14 |
| equity_premium_macro, prior_unif1, n 100, SNR 5 | 20 | -0.000 (0.0034) | 45% | -0.002 | 10 |
| spectf_heart, sparse_unif1, n 250, SNR 20 | 20 | -0.004 (0.027) | 35% | -0.012 | 20 |
| brca1, sparse_unif1, n 300, SNR 20 | 20 | -0.004 (0.033) | 20% | 0.002 | 16 |
| BostonHousing2, dense_norm1, n 100, SNR 5 | 20 | -0.001 (0.015) | 10% | 0.000 | 8 |
| Computers, dense_norm1, n 250, SNR 1 | 20 | -0.000 (0.0015) | 45% | 0.005 | 10 |
