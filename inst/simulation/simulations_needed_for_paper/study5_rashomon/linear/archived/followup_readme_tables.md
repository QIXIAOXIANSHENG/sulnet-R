
### Q1. Main grid (1e-4) -> extended grid (1e-6), plain suni2D

| setting | tau = 0 row CV min at the main grid's end | ... in the added part | 2-D CV min in the added part | 1-SE set reaches the added part | adalasso_uni (tau = 0 row) RPE | 1-SE rule RPE | 1-SE rule bad twists | best-signs member RPE | best RPE anywhere on the grid |
|---|---|---|---|---|---|---|---|---|---|
| mixS SNR 1 | 0% | 0% | 0% | 45% | 0.157 | 0.199 | 0.00 | 0.141 | 0.136 |
| mixS SNR 2 | 0% | 0% | 0% | 48% | 0.160 | 0.259 | 0.01 | 0.149 | 0.140 |
| mixS SNR 5 | 0% | 0% | 0% | 53% | 0.162 -> 0.163 | 0.274 | 0.12 | 0.158 | 0.141 |
| mixS SNR 10 | 1% | 0% | 2% | 64% | 0.170 | 0.267 | 0.24 | 0.175 | 0.147 |
| mixS SNR 20 | 2% | 2% | 4% | 75% | 0.189 -> 0.188 | 0.288 -> 0.287 | 0.55 -> 0.56 | 0.202 -> 0.200 | 0.164 -> 0.157 |
| mixS SNR 5, p = 100 | 0% | 0% | 0% | 0% | 0.224 | 0.347 | 0.08 | 0.221 | 0.201 |
| mixS SNR 5, p = 200 | 0% | 0% | 0% | 0% | 0.306 | 0.438 | 0.06 | 0.297 | 0.279 |
| mixS SNR 5, n = 100 | 0% | 0% | 1% | 29% | 0.418 | 0.597 | 0.13 | 0.399 -> 0.401 | 0.355 |
| mixS SNR 5, rect. grid | 0% | 0% | 0% | 52% | 0.162 -> 0.163 | 0.272 | 0.10 | 0.157 -> 0.156 | 0.141 |
| mixN SNR 2 | 0% | 0% | 1% | 52% | 0.152 | 0.263 | 0.05 | 0.139 | 0.132 |
| mixN SNR 5 | 0% | 0% | 2% | 56% | 0.148 | 0.255 | 0.14 | 0.148 | 0.132 |
| mixN SNR 10 | 0% | 0% | 2% | 60% | 0.156 | 0.249 | 0.32 | 0.154 | 0.137 |
| mixD SNR 2 | 1% | 2% | 4% | 97% | 0.109 | 0.176 | 0.07 -> 0.08 | 0.103 | 0.099 |
| mixD SNR 5 | 8% | 10% | 17% | 100% | 0.134 | 0.199 | 0.09 -> 0.10 | 0.134 | 0.118 |
| mixD SNR 10 | 22% | 31% | 41% | 100% | 0.136 | 0.202 -> 0.201 | 0.24 -> 0.28 | 0.156 -> 0.155 | 0.123 -> 0.120 |
| mixD SNR 20 | 37% | 43% | 55% | 100% | 0.144 -> 0.137 | 0.213 -> 0.206 | 0.80 -> 0.90 | 0.175 -> 0.168 | 0.131 -> 0.120 |
| mixD SNR 5, n = 200 | 1% | 1% | 2% | 76% | 0.308 | 0.428 | 0.22 | 0.304 | 0.275 |
| mixD E98 | 2% | 4% | 10% | 100% | 0.119 | 0.187 | 0.08 -> 0.09 | 0.121 | 0.106 |

### Q1. The same for the true-sign prior fit

| setting | prior 1-SE rule RPE | prior best-signs member RPE |
|---|---|---|
| mixS SNR 1 | 0.153 | 0.138 |
| mixS SNR 2 | 0.152 | 0.134 |
| mixS SNR 5 | 0.151 | 0.134 |
| mixS SNR 10 | 0.158 | 0.142 |
| mixS SNR 20 | 0.174 -> 0.173 | 0.158 -> 0.151 |
| mixS SNR 5, p = 100 | 0.219 | 0.198 -> 0.199 |
| mixS SNR 5, p = 200 | 0.305 | 0.283 |
| mixS SNR 5, n = 100 | 0.387 | 0.325 |
| mixS SNR 5, rect. grid | 0.152 | 0.134 |
| mixN SNR 2 | 0.146 | 0.128 |
| mixN SNR 5 | 0.140 | 0.128 |
| mixN SNR 10 | 0.144 | 0.132 |
| mixD SNR 2 | 0.104 | 0.099 |
| mixD SNR 5 | 0.123 | 0.107 |
| mixD SNR 10 | 0.122 -> 0.121 | 0.111 -> 0.108 |
| mixD SNR 20 | 0.129 -> 0.121 | 0.120 -> 0.109 |
| mixD SNR 5, n = 200 | 0.288 | 0.269 |
| mixD E98 | 0.112 | 0.100 |

### Q2. Fate of each signal adalasso_uni reverses (main grid / extended grid)

| setting | reversed signals | true sign inside the 1-SE set | true sign anywhere on the grid | ... on the tau = Inf row | along tau at adalasso_uni's zeta: true / zero / still reversed |
|---|---|---|---|---|---|
| mixS SNR 1 | 105 | 4% / 4% | 5% / 5% | 4% | 0% / 100% / 0% |
| mixS SNR 2 | 140 | 1% / 1% | 2% / 2% | 2% | 0% / 100% / 0% |
| mixS SNR 5 | 122 | 1% / 1% | 9% / 10% | 8% | 4% / 96% / 0% |
| mixS SNR 10 | 107 | 11% / 12% | 25% / 26% | 23% | 14% / 86% / 0% |
| mixS SNR 20 |  62 | 10% / 16% | 26% / 29% | 21% | 15% / 85% / 0% |
| mixS SNR 5, p = 100 |  44 | 0% / 0% | 7% / 9% | 5% | 0% / 100% / 0% |
| mixS SNR 5, p = 200 |  14 | 0% / 0% | 7% / 57% | 0% | 0% / 100% / 0% |
| mixS SNR 5, n = 100 | 123 | 4% / 5% | 10% / 11% | 6% | 0% / 100% / 0% |
| mixS SNR 5, rect. grid | 122 | 1% / 1% | 9% / 10% | 8% | 4% / 96% / 0% |
| mixN SNR 2 |  49 | 2% / 4% | 10% / 10% | 8% | 0% / 100% / 0% |
| mixN SNR 5 |  37 | 5% / 8% | 19% / 22% | 16% | 5% / 95% / 0% |
| mixN SNR 10 |  31 | 10% / 13% | 39% / 42% | 35% | 16% / 84% / 0% |
| mixD SNR 2 | 232 | 3% / 4% | 8% / 9% | 7% | 2% / 98% / 0% |
| mixD SNR 5 | 338 | 8% / 9% | 28% / 29% | 27% | 14% / 86% / 0% |
| mixD SNR 10 | 264 | 14% / 17% | 46% / 48% | 40% | 31% / 69% / 0% |
| mixD SNR 20 | 128 | 18% / 22% | 57% / 59% | 53% | 43% / 57% / 0% |
| mixD SNR 5, n = 200 | 236 | 3% / 3% | 14% / 14% | 13% | 3% / 97% / 0% |
| mixD E98 | 258 | 4% / 5% | 21% / 22% | 21% | 7% / 93% / 0% |

### Q2. Reversed signals that do take the true sign somewhere (extended grid; medians)

| setting | signals with a true-signed cell | lowest-CV such cell: CV excess (SE) | ... RPE minus adalasso_uni's | ... size gamma/beta | largest true-signed size anywhere | largest inside the 1-SE set | size > 0.25 of truth inside the 1-SE set |
|---|---|---|---|---|---|---|---|
| mixS SNR 1 |   5 | 0.39 | -0.023 | 0.004 | 0.49 | 0.28 | 3% |
| mixS SNR 2 |   3 | 1.28 | -0.021 | 0.016 | 2.11 | 1.52 | 1% |
| mixS SNR 5 |  12 | 1.65 | 0.005 | 0.006 | 1.22 | 0.57 | 1% |
| mixS SNR 10 |  28 | 1.23 | 0.107 | 0.011 | 0.81 | 0.31 | 7% |
| mixS SNR 20 |  18 | 0.71 | -0.022 | 0.007 | 0.52 | 0.26 | 8% |
| mixS SNR 5, p = 100 |   4 | 4.55 | 0.442 | 0.009 | 0.49 | - | 0% |
| mixS SNR 5, p = 200 |   8 | 59.80 | 11.199 | 0.062 | 1.32 | - | 0% |
| mixS SNR 5, n = 100 |  14 | 1.57 | 0.356 | 0.013 | 0.72 | 0.76 | 4% |
| mixS SNR 5, rect. grid |  12 | 1.74 | 0.064 | 0.056 | 1.22 | 0.57 | 1% |
| mixN SNR 2 |   5 | 3.26 | 0.317 | 0.044 | 0.63 | 1.22 | 2% |
| mixN SNR 5 |   8 | 1.41 | 0.236 | 0.007 | 1.10 | 0.17 | 3% |
| mixN SNR 10 |  13 | 2.21 | 0.104 | 0.005 | 0.48 | 0.17 | 3% |
| mixD SNR 2 |  20 | 1.09 | 0.078 | 0.006 | 0.23 | 0.09 | 0% |
| mixD SNR 5 |  97 | 2.19 | 0.138 | 0.005 | 0.42 | 0.18 | 3% |
| mixD SNR 10 | 128 | 2.55 | 0.160 | 0.004 | 0.48 | 0.12 | 4% |
| mixD SNR 20 |  76 | 1.94 | 0.124 | 0.003 | 0.65 | 0.08 | 1% |
| mixD SNR 5, n = 200 |  33 | 2.09 | 0.168 | 0.019 | 0.66 | 0.46 | 2% |
| mixD E98 |  57 | 3.21 | 0.215 | 0.004 | 0.37 | 0.12 | 0% |

### Q3a. Main-study prior (s_j |cor_j| on every predictor): anchor "max" vs "median"

| setting | zeta scale factor (full data) | CV error difference, mean (max) | same cell chosen | 1-SE rule RPE, max minus median | false positives, max minus median |
|---|---|---|---|---|---|
| mixS SNR 1 | 3.48 | 2% (8%) | 49% | 0.000 (0.001) | 0.10 |
| mixS SNR 2 | 3.78 | 4% (15%) | 51% | -0.001 (0.000) | 0.04 |
| mixS SNR 5 | 4.05 | 6% (25%) | 53% | -0.002 (0.001) | 0.17 |
| mixS SNR 10 | 4.16 | 7% (28%) | 51% | 0.000 (0.001) | 0.20 |
| mixS SNR 20 | 4.21 | 7% (30%) | 53% | -0.000 (0.000) | 0.07 |
| mixS SNR 5, p = 100 | 6.95 | 5% (21%) | 51% | -0.001 (0.001) | 0.46 |
| mixS SNR 5, p = 200 | 8.19 | 5% (19%) | 52% | -0.001 (0.001) | 0.98 |
| mixS SNR 5, n = 100 | 3.26 | 6% (26%) | 50% | -0.001 (0.001) | 0.04 |
| mixS SNR 5, rect. grid | 4.05 | 6% (25%) | 52% | -0.002 (0.001) | 0.17 |
| mixN SNR 2 | 4.07 | 3% (13%) | 52% | -0.001 (0.001) | 0.10 |
| mixN SNR 5 | 4.28 | 4% (13%) | 54% | -0.000 (0.000) | 0.03 |
| mixN SNR 10 | 4.38 | 6% (30%) | 55% | -0.000 (0.000) | 0.08 |
| mixD SNR 2 | 5.70 | 4% (12%) | 56% | -0.000 (0.000) | 0.01 |
| mixD SNR 5 | 5.99 | 5% (21%) | 62% | -0.000 (0.000) | 0.01 |
| mixD SNR 10 | 6.08 | 5% (24%) | 65% | 0.000 (0.000) | 0.00 |
| mixD SNR 20 | 6.11 | 6% (22%) | 70% | -0.000 (0.000) | 0.07 |
| mixD SNR 5, n = 200 | 4.67 | 5% (15%) | 55% | -0.002 (0.002) | 0.06 |
| mixD E98 | 7.58 | 5% (18%) | 58% | -0.000 (0.000) | 0.13 |

### Q3b. RPE of the 1-SE rule (anchored at each fit's tau = 0 row) by prior form and anchor

| setting | adalasso_uni | plain suni2D 1-SE | true-sign prior, median (main study) 1-SE | beta = true signs, max: tau = 0 row | ... 1-SE | beta = true signs, median: 1-SE | beta = sample signs on the signals, max: 1-SE |
|---|---|---|---|---|---|---|---|
| mixS SNR 1 | 0.157 | 0.199 | 0.153 | 0.109 | 0.106 | 0.151 | 0.168 |
| mixS SNR 2 | 0.161 | 0.259 | 0.152 | 0.109 | 0.106 | 0.150 | 0.236 |
| mixS SNR 5 | 0.163 | 0.274 | 0.151 | 0.114 | 0.113 | 0.155 | 0.271 |
| mixS SNR 10 | 0.170 | 0.267 | 0.158 | 0.125 | 0.122 | 0.163 | 0.285 |
| mixS SNR 20 | 0.189 | 0.288 | 0.174 | 0.136 | 0.133 | 0.173 | 0.295 |
| mixS SNR 5, p = 100 | 0.223 | 0.347 | 0.219 | 0.129 | 0.128 | 0.309 | 0.337 |
| mixS SNR 5, p = 200 | 0.305 | 0.438 | 0.305 | 0.159 | 0.159 | 0.648 | 0.425 |
| mixS SNR 5, n = 100 | 0.417 | 0.597 | 0.387 | 0.267 | 0.259 | 0.360 | 0.544 |
| mixS SNR 5, rect. grid | 0.163 | 0.272 | 0.152 | 0.114 | 0.112 | 0.155 | 0.266 |
| mixN SNR 2 | 0.152 | 0.263 | 0.146 | 0.105 | 0.103 | 0.159 | 0.246 |
| mixN SNR 5 | 0.149 | 0.255 | 0.140 | 0.108 | 0.107 | 0.168 | 0.256 |
| mixN SNR 10 | 0.156 | 0.249 | 0.144 | 0.113 | 0.111 | 0.177 | 0.265 |
| mixD SNR 2 | 0.109 | 0.176 | 0.104 | 0.076 | 0.073 | 0.093 | 0.170 |
| mixD SNR 5 | 0.134 | 0.199 | 0.123 | 0.083 | 0.082 | 0.100 | 0.194 |
| mixD SNR 10 | 0.137 | 0.202 | 0.122 | 0.086 | 0.086 | 0.103 | 0.201 |
| mixD SNR 20 | 0.137 | 0.213 | 0.129 | 0.089 | 0.089 | 0.105 | 0.200 |
| mixD SNR 5, n = 200 | 0.308 | 0.428 | 0.288 | 0.209 | 0.202 | 0.251 | 0.408 |
| mixD E98 | 0.119 | 0.187 | 0.112 | 0.075 | 0.074 | 0.093 | 0.183 |

### Q3b. Signs and support (selected settings)

| setting | fit | model | RPE | reversed | bad twists | conflict signs (of 2) | signals at 0 | false positives |
|---|---|---|---|---|---|---|---|---|
| mixS SNR 5 | plain suni2D | tau = 0 row (CV min) | 0.162 | 0.61 | 1.80 | 1.98 | 4.83 | 6.61 |
| mixS SNR 5 | plain suni2D | 1-SE rule | 0.274 | 0.06 | 0.12 | 1.85 | 5.84 | 5.21 |
| mixS SNR 5 | true-sign prior, median | tau = 0 row (CV min) | 0.161 | 0.60 | 1.79 | 1.98 | 4.82 | 6.60 |
| mixS SNR 5 | true-sign prior, median | 1-SE rule | 0.151 | 0.00 | 0.00 | 1.98 | 5.58 | 5.48 |
| mixS SNR 5 | beta = true signs, max | tau = 0 row (CV min) | 0.114 | 0.12 | 0.26 | 2.00 | 5.27 | 2.17 |
| mixS SNR 5 | beta = true signs, max | 1-SE rule | 0.113 | 0.00 | 0.00 | 2.00 | 5.41 | 2.02 |
| mixS SNR 5 | beta = true signs, median | tau = 0 row (CV min) | 0.160 | 0.08 | 1.50 | 2.00 | 5.45 | 8.44 |
| mixS SNR 5 | beta = true signs, median | 1-SE rule | 0.155 | 0.00 | 0.00 | 2.00 | 5.50 | 7.08 |
| mixS SNR 5 | beta = sample signs on signals, max | tau = 0 row (CV min) | 0.114 | 0.12 | 0.26 | 2.00 | 5.27 | 2.17 |
| mixS SNR 5 | beta = sample signs on signals, max | 1-SE rule | 0.271 | 0.00 | 0.00 | 1.93 | 5.75 | 1.75 |
| mixN SNR 5 | plain suni2D | tau = 0 row (CV min) | 0.148 | 0.18 | 1.75 | 2.00 | 2.94 | 9.39 |
| mixN SNR 5 | plain suni2D | 1-SE rule | 0.255 | 0.03 | 0.14 | 1.92 | 3.39 | 7.80 |
| mixN SNR 5 | true-sign prior, median | tau = 0 row (CV min) | 0.148 | 0.18 | 1.75 | 2.00 | 2.94 | 9.38 |
| mixN SNR 5 | true-sign prior, median | 1-SE rule | 0.140 | 0.00 | 0.00 | 2.00 | 3.21 | 7.86 |
| mixN SNR 5 | beta = true signs, max | tau = 0 row (CV min) | 0.108 | 0.10 | 0.38 | 2.00 | 2.35 | 3.12 |
| mixN SNR 5 | beta = true signs, max | 1-SE rule | 0.107 | 0.00 | 0.00 | 2.00 | 2.45 | 2.84 |
| mixN SNR 5 | beta = true signs, median | tau = 0 row (CV min) | 0.173 | 0.04 | 1.87 | 2.00 | 4.65 | 13.20 |
| mixN SNR 5 | beta = true signs, median | 1-SE rule | 0.168 | 0.00 | 0.00 | 2.00 | 4.70 | 11.32 |
| mixN SNR 5 | beta = sample signs on signals, max | tau = 0 row (CV min) | 0.108 | 0.10 | 0.38 | 2.00 | 2.33 | 3.12 |
| mixN SNR 5 | beta = sample signs on signals, max | 1-SE rule | 0.256 | 0.00 | 0.00 | 1.98 | 2.62 | 2.50 |
| mixD SNR 5 | plain suni2D | tau = 0 row (CV min) | 0.134 | 1.70 | 4.96 | 2.00 | 3.08 | 11.80 |
| mixD SNR 5 | plain suni2D | 1-SE rule | 0.199 | 0.07 | 0.09 | 1.99 | 6.73 | 8.03 |
| mixD SNR 5 | true-sign prior, median | tau = 0 row (CV min) | 0.134 | 1.71 | 4.96 | 2.00 | 3.10 | 11.78 |
| mixD SNR 5 | true-sign prior, median | 1-SE rule | 0.123 | 0.00 | 0.00 | 2.00 | 4.96 | 8.58 |
| mixD SNR 5 | beta = true signs, max | tau = 0 row (CV min) | 0.083 | 0.17 | 0.39 | 2.00 | 3.10 | 2.15 |
| mixD SNR 5 | beta = true signs, max | 1-SE rule | 0.082 | 0.00 | 0.00 | 2.00 | 3.29 | 1.91 |
| mixD SNR 5 | beta = true signs, median | tau = 0 row (CV min) | 0.103 | 0.04 | 1.90 | 2.00 | 3.42 | 8.91 |
| mixD SNR 5 | beta = true signs, median | 1-SE rule | 0.100 | 0.00 | 0.00 | 2.00 | 3.48 | 7.02 |
| mixD SNR 5 | beta = sample signs on signals, max | tau = 0 row (CV min) | 0.083 | 0.17 | 0.39 | 2.00 | 3.09 | 2.15 |
| mixD SNR 5 | beta = sample signs on signals, max | 1-SE rule | 0.194 | 0.02 | 0.00 | 2.00 | 5.34 | 1.61 |
| mixD SNR 10 | plain suni2D | tau = 0 row (CV min) | 0.136 | 1.32 | 6.86 | 2.00 | 0.70 | 15.61 |
| mixD SNR 10 | plain suni2D | 1-SE rule | 0.202 | 0.10 | 0.24 | 2.00 | 3.89 | 9.65 |
| mixD SNR 10 | true-sign prior, median | tau = 0 row (CV min) | 0.136 | 1.31 | 6.89 | 2.00 | 0.70 | 15.65 |
| mixD SNR 10 | true-sign prior, median | 1-SE rule | 0.122 | 0.00 | 0.00 | 2.00 | 2.08 | 10.12 |
| mixD SNR 10 | beta = true signs, max | tau = 0 row (CV min) | 0.086 | 0.04 | 0.43 | 2.00 | 1.66 | 2.18 |
| mixD SNR 10 | beta = true signs, max | 1-SE rule | 0.086 | 0.00 | 0.00 | 2.00 | 1.73 | 1.78 |
| mixD SNR 10 | beta = true signs, median | tau = 0 row (CV min) | 0.106 | 0.01 | 2.50 | 2.00 | 1.74 | 9.12 |
| mixD SNR 10 | beta = true signs, median | 1-SE rule | 0.103 | 0.00 | 0.00 | 2.00 | 1.75 | 6.64 |
| mixD SNR 10 | beta = sample signs on signals, max | tau = 0 row (CV min) | 0.086 | 0.04 | 0.43 | 2.00 | 1.66 | 2.18 |
| mixD SNR 10 | beta = sample signs on signals, max | 1-SE rule | 0.201 | 0.00 | 0.00 | 2.00 | 2.92 | 1.48 |
