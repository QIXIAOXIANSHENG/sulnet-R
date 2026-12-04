# Semi-synthetic simulation on the sign-prior datasets

132 designs (22 datasets x 3 truths x 2 signal levels), 100 replicates each.

## gaussian, theory truth (17 datasets)

Error: geometric mean over datasets of the model's mean test error divided by the lasso's
(RPE).
Wrong signs: mean number of true signals estimated with the opposite sign, averaged over datasets;
weighted: the share of total |beta_j| sd(x_j) carried by those signals. "Best error": number of
datasets on which the model has the lowest mean test error.

| model | real: error / lasso | real: wrong signs / weighted | real: signals at 0 | real: best error | strong: error / lasso | strong: wrong signs / weighted | strong: signals at 0 | strong: best error |
|---|---|---|---|---|---|---|---|---|
| lasso | 1.000 | 0.51 / 1.2% | 5.73 | 0 | 1.000 | 0.39 / 0.6% | 4.63 | 2 |
| lasso 1-SE | 3.081 | 0.06 / 0.1% | 8.92 | 0 | 3.281 | 0.10 / 0.1% | 6.63 | 0 |
| adalasso_uni | 1.022 | 0.50 / 1.3% | 6.08 | 0 | 1.032 | 0.38 / 0.7% | 4.97 | 1 |
| adalasso_uni 1-SE | 3.029 | 0.10 / 0.1% | 9.29 | 0 | 3.295 | 0.13 / 0.1% | 7.07 | 0 |
| adalasso_lasso | 1.088 | 0.25 / 0.6% | 7.02 | 2 | 1.046 | 0.18 / 0.3% | 5.83 | 2 |
| uniLasso | 1.483 | 0.20 / 0.4% | 7.15 | 0 | 2.302 | 0.15 / 0.2% | 6.22 | 0 |
| suni2D | 1.048 | 0.46 / 1.0% | 6.04 | 0 | 1.101 | 0.34 / 0.6% | 5.02 | 0 |
| suni2D 1-SE | 1.449 | 0.30 / 0.6% | 6.74 | 1 | 1.751 | 0.24 / 0.3% | 5.58 | 0 |
| suni2D std | 1.003 | 0.48 / 1.0% | 5.78 | 0 | 1.003 | 0.37 / 0.6% | 4.72 | 0 |
| suni2D + theory signs | 1.026 | 0.39 / 0.9% | 6.09 | 0 | 1.091 | 0.28 / 0.5% | 5.01 | 0 |
| suni2D + theory signs, 1-SE | 1.125 | 0.22 / 0.4% | 6.51 | 2 | 1.289 | 0.18 / 0.3% | 5.45 | 0 |
| suni2D + theory signs (max) | 0.995 | 0.33 / 0.8% | 6.02 | 1 | 1.019 | 0.28 / 0.5% | 4.88 | 0 |
| suni2D + theory signs (max), 1-SE | 1.090 | 0.17 / 0.3% | 6.40 | 2 | 1.191 | 0.15 / 0.2% | 5.31 | 2 |
| suni2D + true signs | 1.007 | 0.14 / 0.4% | 6.19 | 0 | 1.098 | 0.08 / 0.2% | 5.04 | 1 |
| suni2D + true signs, 1-SE | 0.969 | 0.00 / 0.0% | 6.31 | 1 | 1.078 | 0.00 / 0.0% | 5.11 | 1 |
| suni2D + true signs (max) | 0.963 | 0.15 / 0.4% | 5.80 | 1 | 0.981 | 0.11 / 0.2% | 4.72 | 0 |
| suni2D + true signs (max), 1-SE | 0.921 | 0.00 / 0.0% | 5.94 | 10 | 0.955 | 0.01 / 0.0% | 4.81 | 9 |
| suni2D + theory signs (max, tau on signed only) | 0.995 | 0.33 / 0.7% | 5.97 | 2 | 1.014 | 0.23 / 0.3% | 4.85 | 0 |
| suni2D + theory signs (max, tau on signed only), 1-SE | 0.964 | 0.22 / 0.4% | 6.07 | 4 | 1.002 | 0.17 / 0.2% | 4.90 | 1 |

## gaussian, fit truth (17 datasets)

Error: geometric mean over datasets of the model's mean test error divided by the lasso's
(RPE).
Wrong signs: mean number of true signals estimated with the opposite sign, averaged over datasets;
weighted: the share of total |beta_j| sd(x_j) carried by those signals. "Best error": number of
datasets on which the model has the lowest mean test error.

| model | real: error / lasso | real: wrong signs / weighted | real: signals at 0 | real: best error | strong: error / lasso | strong: wrong signs / weighted | strong: signals at 0 | strong: best error |
|---|---|---|---|---|---|---|---|---|
| lasso | 1.000 | 0.63 / 1.5% | 5.36 | 0 | 1.000 | 0.46 / 0.7% | 3.38 | 0 |
| lasso 1-SE | 2.703 | 0.08 / 0.3% | 9.06 | 1 | 3.113 | 0.15 / 0.4% | 6.18 | 0 |
| adalasso_uni | 1.054 | 0.62 / 1.8% | 5.64 | 0 | 1.019 | 0.50 / 0.9% | 3.48 | 0 |
| adalasso_uni 1-SE | 2.709 | 0.11 / 0.3% | 9.45 | 0 | 3.148 | 0.20 / 0.6% | 6.44 | 0 |
| adalasso_lasso | 1.088 | 0.30 / 0.7% | 6.93 | 1 | 1.062 | 0.25 / 0.3% | 4.51 | 3 |
| uniLasso | 1.549 | 0.33 / 0.9% | 7.00 | 0 | 2.651 | 0.18 / 0.4% | 5.94 | 1 |
| suni2D | 1.063 | 0.59 / 1.6% | 5.65 | 0 | 1.083 | 0.45 / 0.7% | 3.59 | 0 |
| suni2D 1-SE | 1.484 | 0.41 / 1.0% | 6.73 | 1 | 1.972 | 0.26 / 0.4% | 5.08 | 0 |
| suni2D std | 0.998 | 0.60 / 1.5% | 5.43 | 1 | 1.010 | 0.45 / 0.6% | 3.48 | 0 |
| suni2D + theory signs | 1.053 | 0.56 / 1.5% | 5.67 | 0 | 1.086 | 0.44 / 0.7% | 3.68 | 0 |
| suni2D + theory signs, 1-SE | 1.186 | 0.40 / 1.0% | 6.53 | 1 | 1.454 | 0.26 / 0.5% | 5.14 | 0 |
| suni2D + theory signs (max) | 1.009 | 0.50 / 1.4% | 5.64 | 0 | 1.029 | 0.41 / 0.6% | 3.68 | 0 |
| suni2D + theory signs (max), 1-SE | 1.138 | 0.37 / 1.1% | 6.43 | 2 | 1.395 | 0.26 / 0.5% | 5.12 | 0 |
| suni2D + true signs | 1.009 | 0.14 / 0.4% | 5.65 | 0 | 1.037 | 0.07 / 0.1% | 3.66 | 0 |
| suni2D + true signs, 1-SE | 0.976 | 0.00 / 0.0% | 5.75 | 1 | 1.022 | 0.01 / 0.0% | 3.72 | 4 |
| suni2D + true signs (max) | 0.945 | 0.14 / 0.3% | 5.38 | 0 | 0.969 | 0.08 / 0.1% | 3.50 | 1 |
| suni2D + true signs (max), 1-SE | 0.915 | 0.00 / 0.0% | 5.47 | 11 | 0.951 | 0.00 / 0.0% | 3.57 | 9 |
| suni2D + theory signs (max, tau on signed only) | 1.011 | 0.50 / 1.3% | 5.66 | 0 | 1.026 | 0.39 / 0.6% | 3.65 | 0 |
| suni2D + theory signs (max, tau on signed only), 1-SE | 1.009 | 0.40 / 1.2% | 6.15 | 2 | 1.209 | 0.28 / 0.6% | 4.70 | 0 |

## gaussian, sparse truth (17 datasets)

Error: geometric mean over datasets of the model's mean test error divided by the lasso's
(RPE).
Wrong signs: mean number of true signals estimated with the opposite sign, averaged over datasets;
weighted: the share of total |beta_j| sd(x_j) carried by those signals. "Best error": number of
datasets on which the model has the lowest mean test error.

| model | real: error / lasso | real: wrong signs / weighted | real: signals at 0 | real: best error | strong: error / lasso | strong: wrong signs / weighted | strong: signals at 0 | strong: best error |
|---|---|---|---|---|---|---|---|---|
| lasso | 1.000 | 0.26 / 0.4% | 2.59 | 0 | 1.000 | 0.32 / 0.4% | 2.03 | 0 |
| lasso 1-SE | 2.836 | 0.07 / 0.1% | 4.02 | 3 | 3.161 | 0.12 / 0.1% | 2.87 | 0 |
| adalasso_uni | 0.995 | 0.24 / 0.5% | 2.69 | 0 | 0.952 | 0.24 / 0.3% | 2.22 | 1 |
| adalasso_uni 1-SE | 2.792 | 0.03 / 0.0% | 4.40 | 2 | 3.095 | 0.10 / 0.1% | 3.09 | 0 |
| adalasso_lasso | 1.013 | 0.08 / 0.2% | 3.32 | 1 | 0.951 | 0.10 / 0.1% | 2.79 | 2 |
| uniLasso | 1.226 | 0.20 / 0.3% | 3.04 | 0 | 1.488 | 0.25 / 0.3% | 2.51 | 3 |
| suni2D | 0.999 | 0.26 / 0.4% | 2.62 | 0 | 1.006 | 0.28 / 0.4% | 2.10 | 0 |
| suni2D 1-SE | 1.188 | 0.20 / 0.3% | 2.95 | 0 | 1.301 | 0.24 / 0.3% | 2.33 | 0 |
| suni2D std | 0.991 | 0.26 / 0.4% | 2.57 | 1 | 0.983 | 0.34 / 0.4% | 1.98 | 1 |
| suni2D + theory signs | 0.993 | 0.27 / 0.5% | 2.56 | 0 | 1.000 | 0.32 / 0.6% | 2.01 | 0 |
| suni2D + theory signs, 1-SE | 0.957 | 0.23 / 0.4% | 2.69 | 0 | 0.995 | 0.29 / 0.5% | 2.21 | 0 |
| suni2D + theory signs (max) | 0.974 | 0.26 / 0.4% | 2.57 | 1 | 0.959 | 0.35 / 0.5% | 1.96 | 0 |
| suni2D + theory signs (max), 1-SE | 0.935 | 0.23 / 0.4% | 2.66 | 2 | 0.942 | 0.31 / 0.5% | 2.17 | 2 |
| suni2D + true signs | 0.986 | 0.07 / 0.1% | 2.39 | 0 | 0.987 | 0.10 / 0.1% | 1.66 | 0 |
| suni2D + true signs, 1-SE | 0.952 | 0.01 / 0.0% | 2.47 | 0 | 0.943 | 0.02 / 0.0% | 1.73 | 0 |
| suni2D + true signs (max) | 0.922 | 0.09 / 0.1% | 2.19 | 2 | 0.900 | 0.09 / 0.1% | 1.13 | 1 |
| suni2D + true signs (max), 1-SE | 0.891 | 0.02 / 0.0% | 2.25 | 9 | 0.861 | 0.03 / 0.0% | 1.17 | 8 |
| suni2D + theory signs (max, tau on signed only) | 0.986 | 0.26 / 0.4% | 2.54 | 1 | 0.970 | 0.35 / 0.4% | 1.92 | 0 |
| suni2D + theory signs (max, tau on signed only), 1-SE | 0.949 | 0.24 / 0.4% | 2.59 | 1 | 0.962 | 0.32 / 0.4% | 2.03 | 0 |
| suni2D + true signs (max, tau on signed only) | 0.903 | 0.12 / 0.1% | 2.80 | 0 | 0.865 | 0.14 / 0.1% | 1.57 | 0 |
| suni2D + true signs (max, tau on signed only), 1-SE | 0.898 | 0.03 / 0.0% | 2.90 | 2 | 0.858 | 0.04 / 0.0% | 1.65 | 0 |

## gaussian: coefficients whose theory sign is wrong (fit and sparse truths)

Per dataset, summed over the fit and sparse truths and both signal levels: mean number of such
coefficients estimated with the prior's (wrong) sign and with the true sign.

| model | estimate has the (wrong) prior sign | estimate has the true sign |
|---|---|---|
| lasso | 0.37 | 1.60 |
| adalasso_uni | 0.35 | 1.68 |
| uniLasso | 0.29 | 0.49 |
| suni2D | 0.36 | 1.58 |
| suni2D 1-SE | 0.27 | 0.67 |
| suni2D + theory signs | 0.45 | 1.43 |
| suni2D + theory signs, 1-SE | 0.39 | 0.31 |
| suni2D + theory signs (max) | 0.54 | 1.47 |
| suni2D + theory signs (max), 1-SE | 0.49 | 0.33 |
| suni2D + theory signs (max, tau on signed only) | 0.52 | 1.40 |
| suni2D + theory signs (max, tau on signed only), 1-SE | 0.48 | 0.23 |

## binomial, theory truth (5 datasets)

Error: geometric mean over datasets of the model's mean test error divided by the lasso's
(excess deviance over the true model).
Wrong signs: mean number of true signals estimated with the opposite sign, averaged over datasets;
weighted: the share of total |beta_j| sd(x_j) carried by those signals. "Best error": number of
datasets on which the model has the lowest mean test error.

| model | real: error / lasso | real: wrong signs / weighted | real: signals at 0 | real: best error | strong: error / lasso | strong: wrong signs / weighted | strong: signals at 0 | strong: best error |
|---|---|---|---|---|---|---|---|---|
| lasso | 1.000 | 0.51 / 0.8% | 1.17 | 0 | 1.000 | 0.48 / 0.5% | 0.58 | 0 |
| lasso 1-SE | 2.730 | 0.09 / 0.1% | 4.22 | 0 | 2.926 | 0.11 / 0.1% | 2.31 | 0 |
| adalasso_uni | 1.105 | 0.48 / 0.9% | 1.55 | 0 | 1.024 | 0.38 / 0.4% | 1.01 | 0 |
| adalasso_lasso | 1.134 | 0.19 / 0.3% | 2.74 | 0 | 1.075 | 0.19 / 0.1% | 1.73 | 0 |
| uniLasso | 1.329 | 0.22 / 0.4% | 3.06 | 0 | 1.536 | 0.18 / 0.2% | 2.42 | 0 |
| suni2D | 1.087 | 0.35 / 0.5% | 1.83 | 0 | 1.065 | 0.32 / 0.3% | 1.23 | 0 |
| suni2D 1-SE | 1.323 | 0.31 / 0.5% | 2.63 | 0 | 1.496 | 0.25 / 0.2% | 1.90 | 0 |
| suni2D std | 1.010 | 0.47 / 0.7% | 1.33 | 0 | 0.999 | 0.46 / 0.4% | 0.75 | 0 |
| suni2D + theory signs | 1.039 | 0.35 / 0.5% | 1.54 | 0 | 1.020 | 0.30 / 0.2% | 1.17 | 0 |
| suni2D + theory signs, 1-SE | 1.079 | 0.24 / 0.2% | 1.85 | 0 | 1.205 | 0.23 / 0.1% | 1.51 | 0 |
| suni2D + theory signs (max) | 0.980 | 0.17 / 0.2% | 2.06 | 1 | 0.990 | 0.21 / 0.2% | 1.51 | 1 |
| suni2D + theory signs (max), 1-SE | 0.968 | 0.13 / 0.1% | 2.17 | 1 | 0.994 | 0.16 / 0.1% | 1.70 | 1 |
| suni2D + true signs | 1.011 | 0.08 / 0.1% | 1.69 | 0 | 0.992 | 0.07 / 0.1% | 1.22 | 0 |
| suni2D + true signs, 1-SE | 0.988 | 0.00 / 0.0% | 1.77 | 0 | 0.972 | 0.00 / 0.0% | 1.29 | 1 |
| suni2D + true signs (max) | 0.952 | 0.07 / 0.1% | 1.46 | 1 | 0.950 | 0.08 / 0.1% | 0.92 | 1 |
| suni2D + true signs (max), 1-SE | 0.931 | 0.00 / 0.0% | 1.52 | 3 | 0.931 | 0.00 / 0.0% | 1.00 | 3 |
| suni2D + theory signs (max, tau on signed only) | 0.971 | 0.18 / 0.2% | 2.04 | 1 | 0.983 | 0.22 / 0.2% | 1.44 | 1 |
| suni2D + theory signs (max, tau on signed only), 1-SE | 0.957 | 0.15 / 0.2% | 2.07 | 2 | 0.979 | 0.21 / 0.2% | 1.45 | 1 |

## binomial, fit truth (5 datasets)

Error: geometric mean over datasets of the model's mean test error divided by the lasso's
(excess deviance over the true model).
Wrong signs: mean number of true signals estimated with the opposite sign, averaged over datasets;
weighted: the share of total |beta_j| sd(x_j) carried by those signals. "Best error": number of
datasets on which the model has the lowest mean test error.

| model | real: error / lasso | real: wrong signs / weighted | real: signals at 0 | real: best error | strong: error / lasso | strong: wrong signs / weighted | strong: signals at 0 | strong: best error |
|---|---|---|---|---|---|---|---|---|
| lasso | 1.000 | 0.56 / 0.9% | 1.34 | 0 | 1.000 | 0.53 / 0.6% | 0.59 | 0 |
| lasso 1-SE | 2.687 | 0.10 / 0.2% | 4.32 | 0 | 2.930 | 0.13 / 0.1% | 2.46 | 0 |
| adalasso_uni | 1.095 | 0.54 / 1.0% | 1.64 | 0 | 1.006 | 0.43 / 0.5% | 0.87 | 0 |
| adalasso_lasso | 1.155 | 0.21 / 0.3% | 2.93 | 0 | 1.100 | 0.18 / 0.2% | 1.83 | 0 |
| uniLasso | 1.324 | 0.32 / 0.6% | 3.18 | 0 | 1.599 | 0.28 / 0.4% | 2.52 | 0 |
| suni2D | 1.079 | 0.46 / 0.8% | 1.93 | 0 | 1.032 | 0.40 / 0.5% | 1.12 | 0 |
| suni2D 1-SE | 1.314 | 0.44 / 0.7% | 2.74 | 0 | 1.516 | 0.34 / 0.5% | 1.96 | 0 |
| suni2D std | 0.996 | 0.55 / 0.8% | 1.49 | 0 | 0.998 | 0.53 / 0.6% | 0.83 | 0 |
| suni2D + theory signs | 1.042 | 0.43 / 0.6% | 1.74 | 0 | 1.000 | 0.39 / 0.4% | 1.11 | 0 |
| suni2D + theory signs, 1-SE | 1.102 | 0.34 / 0.4% | 2.08 | 0 | 1.187 | 0.31 / 0.3% | 1.60 | 0 |
| suni2D + theory signs (max) | 0.987 | 0.29 / 0.5% | 2.19 | 0 | 0.987 | 0.31 / 0.4% | 1.49 | 1 |
| suni2D + theory signs (max), 1-SE | 0.972 | 0.23 / 0.3% | 2.34 | 2 | 0.994 | 0.26 / 0.3% | 1.79 | 0 |
| suni2D + true signs | 1.006 | 0.06 / 0.1% | 1.88 | 0 | 0.965 | 0.05 / 0.0% | 1.15 | 0 |
| suni2D + true signs, 1-SE | 0.988 | 0.00 / 0.0% | 1.94 | 1 | 0.950 | 0.00 / 0.0% | 1.20 | 1 |
| suni2D + true signs (max) | 0.948 | 0.07 / 0.1% | 1.70 | 0 | 0.943 | 0.06 / 0.0% | 0.99 | 1 |
| suni2D + true signs (max), 1-SE | 0.931 | 0.00 / 0.0% | 1.76 | 3 | 0.927 | 0.00 / 0.0% | 1.05 | 3 |
| suni2D + theory signs (max, tau on signed only) | 0.979 | 0.27 / 0.4% | 2.20 | 0 | 0.981 | 0.32 / 0.4% | 1.46 | 1 |
| suni2D + theory signs (max, tau on signed only), 1-SE | 0.964 | 0.25 / 0.4% | 2.27 | 2 | 0.977 | 0.31 / 0.4% | 1.55 | 0 |

## binomial, sparse truth (5 datasets)

Error: geometric mean over datasets of the model's mean test error divided by the lasso's
(excess deviance over the true model).
Wrong signs: mean number of true signals estimated with the opposite sign, averaged over datasets;
weighted: the share of total |beta_j| sd(x_j) carried by those signals. "Best error": number of
datasets on which the model has the lowest mean test error.

| model | real: error / lasso | real: wrong signs / weighted | real: signals at 0 | real: best error | strong: error / lasso | strong: wrong signs / weighted | strong: signals at 0 | strong: best error |
|---|---|---|---|---|---|---|---|---|
| lasso | 1.000 | 0.02 / 0.2% | 0.14 | 0 | 1.000 | 0.00 / 0.1% | 0.03 | 0 |
| lasso 1-SE | 2.852 | 0.00 / 0.0% | 0.71 | 0 | 3.182 | 0.00 / 0.0% | 0.07 | 0 |
| adalasso_uni | 1.051 | 0.02 / 0.2% | 0.19 | 0 | 1.018 | 0.01 / 0.1% | 0.05 | 0 |
| adalasso_lasso | 1.065 | 0.01 / 0.2% | 0.53 | 0 | 0.963 | 0.00 / 0.1% | 0.16 | 0 |
| uniLasso | 1.014 | 0.00 / 0.0% | 0.33 | 0 | 0.942 | 0.00 / 0.0% | 0.07 | 0 |
| suni2D | 1.048 | 0.02 / 0.3% | 0.25 | 0 | 0.962 | 0.00 / 0.0% | 0.06 | 0 |
| suni2D 1-SE | 1.035 | 0.00 / 0.0% | 0.28 | 0 | 0.945 | 0.00 / 0.0% | 0.07 | 0 |
| suni2D std | 0.974 | 0.01 / 0.2% | 0.16 | 0 | 0.963 | 0.00 / 0.0% | 0.04 | 0 |
| suni2D + theory signs | 1.016 | 0.02 / 0.2% | 0.14 | 0 | 0.972 | 0.00 / 0.1% | 0.04 | 0 |
| suni2D + theory signs, 1-SE | 1.127 | 0.00 / 0.0% | 0.21 | 1 | 1.105 | 0.00 / 0.0% | 0.06 | 1 |
| suni2D + theory signs (max) | 0.914 | 0.01 / 0.2% | 0.10 | 0 | 0.880 | 0.00 / 0.1% | 0.02 | 0 |
| suni2D + theory signs (max), 1-SE | 0.880 | 0.00 / 0.0% | 0.08 | 0 | 0.816 | 0.00 / 0.0% | 0.01 | 2 |
| suni2D + true signs | 1.006 | 0.01 / 0.2% | 0.20 | 0 | 0.975 | 0.00 / 0.0% | 0.06 | 0 |
| suni2D + true signs, 1-SE | 0.966 | 0.00 / 0.0% | 0.20 | 0 | 0.927 | 0.00 / 0.0% | 0.06 | 0 |
| suni2D + true signs (max) | 0.879 | 0.01 / 0.2% | 0.13 | 0 | 0.847 | 0.00 / 0.0% | 0.03 | 0 |
| suni2D + true signs (max), 1-SE | 0.851 | 0.00 / 0.0% | 0.13 | 2 | 0.821 | 0.00 / 0.0% | 0.03 | 1 |
| suni2D + theory signs (max, tau on signed only) | 0.902 | 0.01 / 0.2% | 0.10 | 0 | 0.869 | 0.00 / 0.1% | 0.02 | 0 |
| suni2D + theory signs (max, tau on signed only), 1-SE | 0.861 | 0.00 / 0.0% | 0.08 | 1 | 0.821 | 0.00 / 0.0% | 0.01 | 1 |
| suni2D + true signs (max, tau on signed only) | 0.871 | 0.01 / 0.2% | 0.12 | 1 | 0.846 | 0.00 / 0.1% | 0.03 | 1 |
| suni2D + true signs (max, tau on signed only), 1-SE | 0.866 | 0.00 / 0.0% | 0.12 | 1 | 0.843 | 0.00 / 0.0% | 0.03 | 1 |

## binomial: coefficients whose theory sign is wrong (fit and sparse truths)

Per dataset, summed over the fit and sparse truths and both signal levels: mean number of such
coefficients estimated with the prior's (wrong) sign and with the true sign.

| model | estimate has the (wrong) prior sign | estimate has the true sign |
|---|---|---|
| lasso | 0.20 | 0.26 |
| adalasso_uni | 0.22 | 0.25 |
| uniLasso | 0.20 | 0.00 |
| suni2D | 0.21 | 0.14 |
| suni2D 1-SE | 0.21 | 0.00 |
| suni2D + theory signs | 0.21 | 0.13 |
| suni2D + theory signs, 1-SE | 0.21 | 0.00 |
| suni2D + theory signs (max) | 0.23 | 0.13 |
| suni2D + theory signs (max), 1-SE | 0.23 | 0.00 |
| suni2D + theory signs (max, tau on signed only) | 0.23 | 0.12 |
| suni2D + theory signs (max, tau on signed only), 1-SE | 0.23 | 0.00 |

## Theory truth: wrong signs on the predictors that have a theory prior

Mean number per replicate, averaged over datasets (the prior is right here by construction;
the rest of the wrong signs in the tables above are on predictors without a prior).

| model | gaussian real | gaussian strong | binomial real | binomial strong |
|---|---|---|---|---|
| lasso | 0.21 | 0.17 | 0.13 | 0.07 |
| lasso 1-SE | 0.01 | 0.02 | 0.04 | 0.02 |
| adalasso_uni | 0.22 | 0.18 | 0.18 | 0.10 |
| adalasso_uni 1-SE | 0.01 | 0.02 | - | - |
| adalasso_lasso | 0.09 | 0.07 | 0.05 | 0.02 |
| uniLasso | 0.07 | 0.06 | 0.07 | 0.03 |
| suni2D | 0.19 | 0.15 | 0.10 | 0.05 |
| suni2D 1-SE | 0.10 | 0.07 | 0.09 | 0.03 |
| suni2D std | 0.20 | 0.16 | 0.11 | 0.05 |
| suni2D + theory signs | 0.12 | 0.08 | 0.05 | 0.02 |
| suni2D + theory signs, 1-SE | 0.00 | 0.01 | 0.00 | 0.00 |
| suni2D + theory signs (max) | 0.13 | 0.11 | 0.04 | 0.02 |
| suni2D + theory signs (max), 1-SE | 0.01 | 0.01 | 0.00 | 0.00 |
| suni2D + true signs | 0.08 | 0.04 | 0.03 | 0.01 |
| suni2D + true signs, 1-SE | 0.00 | 0.00 | 0.00 | 0.00 |
| suni2D + true signs (max) | 0.09 | 0.06 | 0.02 | 0.01 |
| suni2D + true signs (max), 1-SE | 0.00 | 0.00 | 0.00 | 0.00 |
| suni2D + theory signs (max, tau on signed only) | 0.10 | 0.06 | 0.03 | 0.01 |
| suni2D + theory signs (max, tau on signed only), 1-SE | 0.00 | 0.00 | 0.00 | 0.00 |

## Paired comparisons (A versus B on the same simulated data)

Designs (dataset x signal level) where A's mean test error / number of wrong signs is
lower than B's by more than 2 paired standard errors, within 2 SE, or higher.

| A | B | family | truth | designs | error lower / same / higher | wrong signs fewer / same / more |
|---|---|---|---|---|---|---|
| suni2D + true signs (max), 1-SE | lasso | gaussian | theory | 34 | 24 / 10 / 0 | 28 / 6 / 0 |
| suni2D + true signs (max), 1-SE | lasso | gaussian | fit | 34 | 25 / 9 / 0 | 28 / 6 / 0 |
| suni2D + true signs (max), 1-SE | lasso | gaussian | sparse | 34 | 24 / 9 / 1 | 10 / 24 / 0 |
| suni2D + true signs (max), 1-SE | lasso | binomial | theory | 10 | 10 / 0 / 0 | 10 / 0 / 0 |
| suni2D + true signs (max), 1-SE | lasso | binomial | fit | 10 | 9 / 1 / 0 | 10 / 0 / 0 |
| suni2D + true signs (max), 1-SE | lasso | binomial | sparse | 10 | 10 / 0 / 0 | 1 / 9 / 0 |
| suni2D + true signs (max), 1-SE | adalasso_uni | gaussian | theory | 34 | 25 / 8 / 1 | 29 / 5 / 0 |
| suni2D + true signs (max), 1-SE | adalasso_uni | gaussian | fit | 34 | 24 / 10 / 0 | 29 / 5 / 0 |
| suni2D + true signs (max), 1-SE | adalasso_uni | gaussian | sparse | 34 | 22 / 12 / 0 | 13 / 21 / 0 |
| suni2D + true signs (max), 1-SE | adalasso_uni | binomial | theory | 10 | 10 / 0 / 0 | 10 / 0 / 0 |
| suni2D + true signs (max), 1-SE | adalasso_uni | binomial | fit | 10 | 8 / 2 / 0 | 10 / 0 / 0 |
| suni2D + true signs (max), 1-SE | adalasso_uni | binomial | sparse | 10 | 8 / 2 / 0 | 1 / 9 / 0 |
| suni2D + true signs (max), 1-SE | suni2D + true signs (max) | gaussian | theory | 34 | 18 / 16 / 0 | 21 / 13 / 0 |
| suni2D + true signs (max), 1-SE | suni2D + true signs (max) | gaussian | fit | 34 | 18 / 16 / 0 | 22 / 12 / 0 |
| suni2D + true signs (max), 1-SE | suni2D + true signs (max) | gaussian | sparse | 34 | 21 / 13 / 0 | 8 / 26 / 0 |
| suni2D + true signs (max), 1-SE | suni2D + true signs (max) | binomial | theory | 10 | 7 / 3 / 0 | 7 / 3 / 0 |
| suni2D + true signs (max), 1-SE | suni2D + true signs (max) | binomial | fit | 10 | 5 / 5 / 0 | 7 / 3 / 0 |
| suni2D + true signs (max), 1-SE | suni2D + true signs (max) | binomial | sparse | 10 | 6 / 4 / 0 | 1 / 9 / 0 |
| suni2D + true signs, 1-SE | suni2D 1-SE | gaussian | theory | 34 | 21 / 13 / 0 | 23 / 11 / 0 |
| suni2D + true signs, 1-SE | suni2D 1-SE | gaussian | fit | 34 | 25 / 9 / 0 | 25 / 9 / 0 |
| suni2D + true signs, 1-SE | suni2D 1-SE | gaussian | sparse | 34 | 10 / 23 / 1 | 8 / 26 / 0 |
| suni2D + true signs, 1-SE | suni2D 1-SE | binomial | theory | 10 | 8 / 2 / 0 | 8 / 2 / 0 |
| suni2D + true signs, 1-SE | suni2D 1-SE | binomial | fit | 10 | 8 / 2 / 0 | 10 / 0 / 0 |
| suni2D + true signs, 1-SE | suni2D 1-SE | binomial | sparse | 10 | 3 / 7 / 0 | 0 / 10 / 0 |
| suni2D + true signs | suni2D | gaussian | theory | 34 | 15 / 19 / 0 | 24 / 10 / 0 |
| suni2D + true signs | suni2D | gaussian | fit | 34 | 22 / 11 / 1 | 28 / 6 / 0 |
| suni2D + true signs | suni2D | gaussian | sparse | 34 | 6 / 27 / 1 | 10 / 24 / 0 |
| suni2D + true signs | suni2D | binomial | theory | 10 | 6 / 4 / 0 | 8 / 2 / 0 |
| suni2D + true signs | suni2D | binomial | fit | 10 | 7 / 3 / 0 | 10 / 0 / 0 |
| suni2D + true signs | suni2D | binomial | sparse | 10 | 2 / 8 / 0 | 1 / 9 / 0 |
| suni2D + theory signs (max) | lasso | gaussian | theory | 34 | 9 / 17 / 8 | 18 / 13 / 3 |
| suni2D + theory signs (max) | lasso | gaussian | fit | 34 | 5 / 20 / 9 | 17 / 15 / 2 |
| suni2D + theory signs (max) | lasso | gaussian | sparse | 34 | 15 / 14 / 5 | 7 / 25 / 2 |
| suni2D + theory signs (max) | lasso | binomial | theory | 10 | 5 / 4 / 1 | 10 / 0 / 0 |
| suni2D + theory signs (max) | lasso | binomial | fit | 10 | 4 / 5 / 1 | 7 / 3 / 0 |
| suni2D + theory signs (max) | lasso | binomial | sparse | 10 | 8 / 2 / 0 | 0 / 10 / 0 |
| suni2D + theory signs (max), 1-SE | lasso | gaussian | theory | 34 | 11 / 13 / 10 | 25 / 8 / 1 |
| suni2D + theory signs (max), 1-SE | lasso | gaussian | fit | 34 | 9 / 8 / 17 | 25 / 8 / 1 |
| suni2D + theory signs (max), 1-SE | lasso | gaussian | sparse | 34 | 21 / 9 / 4 | 7 / 27 / 0 |
| suni2D + theory signs (max), 1-SE | lasso | binomial | theory | 10 | 5 / 4 / 1 | 10 / 0 / 0 |
| suni2D + theory signs (max), 1-SE | lasso | binomial | fit | 10 | 3 / 6 / 1 | 9 / 1 / 0 |
| suni2D + theory signs (max), 1-SE | lasso | binomial | sparse | 10 | 9 / 1 / 0 | 1 / 9 / 0 |
| suni2D + theory signs (max), 1-SE | suni2D + theory signs (max) | gaussian | theory | 34 | 14 / 13 / 7 | 18 / 15 / 1 |
| suni2D + theory signs (max), 1-SE | suni2D + theory signs (max) | gaussian | fit | 34 | 9 / 12 / 13 | 20 / 13 / 1 |
| suni2D + theory signs (max), 1-SE | suni2D + theory signs (max) | gaussian | sparse | 34 | 25 / 7 / 2 | 5 / 29 / 0 |
| suni2D + theory signs (max), 1-SE | suni2D + theory signs (max) | binomial | theory | 10 | 1 / 8 / 1 | 5 / 5 / 0 |
| suni2D + theory signs (max), 1-SE | suni2D + theory signs (max) | binomial | fit | 10 | 2 / 7 / 1 | 4 / 6 / 0 |
| suni2D + theory signs (max), 1-SE | suni2D + theory signs (max) | binomial | sparse | 10 | 7 / 3 / 0 | 0 / 10 / 0 |
| suni2D + theory signs, 1-SE | suni2D 1-SE | gaussian | theory | 34 | 11 / 22 / 1 | 7 / 26 / 1 |
| suni2D + theory signs, 1-SE | suni2D 1-SE | gaussian | fit | 34 | 10 / 23 / 1 | 5 / 26 / 3 |
| suni2D + theory signs, 1-SE | suni2D 1-SE | gaussian | sparse | 34 | 11 / 21 / 2 | 2 / 30 / 2 |
| suni2D + theory signs, 1-SE | suni2D 1-SE | binomial | theory | 10 | 6 / 2 / 2 | 2 / 8 / 0 |
| suni2D + theory signs, 1-SE | suni2D 1-SE | binomial | fit | 10 | 6 / 2 / 2 | 2 / 8 / 0 |
| suni2D + theory signs, 1-SE | suni2D 1-SE | binomial | sparse | 10 | 3 / 5 / 2 | 0 / 10 / 0 |
| suni2D + theory signs | suni2D | gaussian | theory | 34 | 6 / 27 / 1 | 5 / 29 / 0 |
| suni2D + theory signs | suni2D | gaussian | fit | 34 | 5 / 27 / 2 | 3 / 31 / 0 |
| suni2D + theory signs | suni2D | gaussian | sparse | 34 | 6 / 27 / 1 | 4 / 28 / 2 |
| suni2D + theory signs | suni2D | binomial | theory | 10 | 5 / 5 / 0 | 2 / 7 / 1 |
| suni2D + theory signs | suni2D | binomial | fit | 10 | 3 / 7 / 0 | 2 / 7 / 1 |
| suni2D + theory signs | suni2D | binomial | sparse | 10 | 2 / 8 / 0 | 0 / 10 / 0 |
| suni2D + true signs (max), 1-SE | suni2D + theory signs (max), 1-SE | gaussian | theory | 34 | 18 / 15 / 1 | 21 / 13 / 0 |
| suni2D + true signs (max), 1-SE | suni2D + theory signs (max), 1-SE | gaussian | fit | 34 | 23 / 11 / 0 | 25 / 9 / 0 |
| suni2D + true signs (max), 1-SE | suni2D + theory signs (max), 1-SE | gaussian | sparse | 34 | 15 / 18 / 1 | 8 / 26 / 0 |
| suni2D + true signs (max), 1-SE | suni2D + theory signs (max), 1-SE | binomial | theory | 10 | 5 / 5 / 0 | 6 / 4 / 0 |
| suni2D + true signs (max), 1-SE | suni2D + theory signs (max), 1-SE | binomial | fit | 10 | 4 / 6 / 0 | 8 / 2 / 0 |
| suni2D + true signs (max), 1-SE | suni2D + theory signs (max), 1-SE | binomial | sparse | 10 | 3 / 6 / 1 | 0 / 10 / 0 |
| suni2D + theory signs (max, tau on signed only) | suni2D + theory signs (max) | gaussian | theory | 34 | 8 / 22 / 4 | 7 / 24 / 3 |
| suni2D + theory signs (max, tau on signed only) | suni2D + theory signs (max) | gaussian | fit | 34 | 2 / 28 / 4 | 3 / 29 / 2 |
| suni2D + theory signs (max, tau on signed only) | suni2D + theory signs (max) | gaussian | sparse | 34 | 1 / 27 / 6 | 0 / 34 / 0 |
| suni2D + theory signs (max, tau on signed only) | suni2D + theory signs (max) | binomial | theory | 10 | 2 / 8 / 0 | 0 / 9 / 1 |
| suni2D + theory signs (max, tau on signed only) | suni2D + theory signs (max) | binomial | fit | 10 | 2 / 8 / 0 | 0 / 10 / 0 |
| suni2D + theory signs (max, tau on signed only) | suni2D + theory signs (max) | binomial | sparse | 10 | 1 / 9 / 0 | 0 / 10 / 0 |
| suni2D + theory signs (max, tau on signed only), 1-SE | suni2D + theory signs (max), 1-SE | gaussian | theory | 34 | 9 / 18 / 7 | 2 / 26 / 6 |
| suni2D + theory signs (max, tau on signed only), 1-SE | suni2D + theory signs (max), 1-SE | gaussian | fit | 34 | 9 / 17 / 8 | 2 / 25 / 7 |
| suni2D + theory signs (max, tau on signed only), 1-SE | suni2D + theory signs (max), 1-SE | gaussian | sparse | 34 | 1 / 24 / 9 | 0 / 32 / 2 |
| suni2D + theory signs (max, tau on signed only), 1-SE | suni2D + theory signs (max), 1-SE | binomial | theory | 10 | 2 / 8 / 0 | 0 / 8 / 2 |
| suni2D + theory signs (max, tau on signed only), 1-SE | suni2D + theory signs (max), 1-SE | binomial | fit | 10 | 2 / 8 / 0 | 0 / 9 / 1 |
| suni2D + theory signs (max, tau on signed only), 1-SE | suni2D + theory signs (max), 1-SE | binomial | sparse | 10 | 0 / 10 / 0 | 0 / 10 / 0 |
| suni2D + theory signs (max, tau on signed only), 1-SE | lasso | gaussian | theory | 34 | 8 / 23 / 3 | 19 / 15 / 0 |
| suni2D + theory signs (max, tau on signed only), 1-SE | lasso | gaussian | fit | 34 | 6 / 15 / 13 | 20 / 13 / 1 |
| suni2D + theory signs (max, tau on signed only), 1-SE | lasso | gaussian | sparse | 34 | 20 / 9 / 5 | 6 / 28 / 0 |
| suni2D + theory signs (max, tau on signed only), 1-SE | lasso | binomial | theory | 10 | 6 / 4 / 0 | 10 / 0 / 0 |
| suni2D + theory signs (max, tau on signed only), 1-SE | lasso | binomial | fit | 10 | 4 / 5 / 1 | 9 / 1 / 0 |
| suni2D + theory signs (max, tau on signed only), 1-SE | lasso | binomial | sparse | 10 | 10 / 0 / 0 | 1 / 9 / 0 |
| suni2D + theory signs (max, tau on signed only) | lasso | gaussian | theory | 34 | 7 / 21 / 6 | 19 / 15 / 0 |
| suni2D + theory signs (max, tau on signed only) | lasso | gaussian | fit | 34 | 4 / 20 / 10 | 16 / 18 / 0 |
| suni2D + theory signs (max, tau on signed only) | lasso | gaussian | sparse | 34 | 16 / 12 / 6 | 5 / 28 / 1 |
| suni2D + theory signs (max, tau on signed only) | lasso | binomial | theory | 10 | 6 / 4 / 0 | 10 / 0 / 0 |
| suni2D + theory signs (max, tau on signed only) | lasso | binomial | fit | 10 | 4 / 5 / 1 | 7 / 3 / 0 |
| suni2D + theory signs (max, tau on signed only) | lasso | binomial | sparse | 10 | 10 / 0 / 0 | 1 / 9 / 0 |
| suni2D + true signs (max, tau on signed only), 1-SE | suni2D + true signs (max), 1-SE | gaussian | sparse | 24 | 0 / 15 / 9 | 0 / 24 / 0 |
| suni2D + true signs (max, tau on signed only), 1-SE | suni2D + true signs (max), 1-SE | binomial | sparse | 10 | 0 / 5 / 5 | 0 / 10 / 0 |
| suni2D + true signs (max, tau on signed only), 1-SE | lasso | gaussian | sparse | 24 | 20 / 3 / 1 | 6 / 18 / 0 |
| suni2D + true signs (max, tau on signed only), 1-SE | lasso | binomial | sparse | 10 | 10 / 0 / 0 | 1 / 9 / 0 |
