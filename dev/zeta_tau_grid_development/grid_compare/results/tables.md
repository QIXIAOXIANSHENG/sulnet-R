## conflict_p1000 (n = 300, p = 1000, s = 100, SNR = 10,000; 30 reps)

Ideal (dense full-data grid) RPE 15.7 (3.4); oracle tau = 0 row 16.8 (3.4); oracle tau = inf row 78 (4.1). Ideal tau: zero 3%, interior 97%, strict 0%. CV baseline is tau = 0 in 97% of reps (mean RPE: tau = 0 row 19, tau = inf row 82.5). Median seconds per rep 7.78e+03.

Closeness to the ideal penalties (CV-selected model):

| grid | CV RPE | CV RPE / ideal | within 5% of ideal | grid-oracle RPE / ideal | CV minus tau=0 row | CV minus tau=inf row | CV minus rectangular | sel. interior | abs(k - k*) | abs(s - s*) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| rectangular (21 tau) | 18.4 | 1.18 | 20% | 1.008 | -0.607 (0.18) | -64.1 (3) | - | 93% | 8.3 | 0.2 |
| fraction of tau_sat (21) | 18.6 | 1.2 | 17% | 1.006 | -0.417 (0.16) | -63.9 (3) | 0.19 (0.11) | 97% | 8.1 | 0.202 |
| neg. threshold, M = 20 (21), per-fold | 18.6 | 1.19 | 23% | 1.004 | -0.49 (0.27) | -64 (3) | 0.117 (0.18) | 90% | 9.3 | 0.205 |
| neg. threshold, M = 20 (21), full-data pairs | 18.5 | 1.18 | 17% | 1.004 | -0.587 (0.16) | -64.1 (3) | 0.0204 (0.08) | 87% | 8.17 | 0.206 |
| neg. threshold, M = 6 (7), per-fold | 18.8 | 1.17 | 30% | 0.9952 | -0.235 (0.47) | -63.7 (3) | 0.372 (0.38) | 90% | 7.7 | 0.195 |

Models within 1 SE of the better baseline's CV error (full-data fits):

| grid | points | share of grid | zeta rows | interior points | (k, s) cells | s-tenths per grid row | sign patterns | max sign changes | mean sign changes | variables ever changed | max negative coefs | conflict coef negative | s range | worst RPE / ideal |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| rectangular (21 tau) | 448 | 21% | 32.4 | 420 | 191 | 5.23 | 420 | 129 | 75.5 | 257 | 43.2 | 100% | 0-0.69 | 1.91 |
| fraction of tau_sat (21) | 450 | 40% | 32.4 | 423 | 192 | 5.29 | 420 | 129 | 75.5 | 258 | 43.2 | 100% | 0-0.69 | 1.91 |
| neg. threshold, M = 20 (21), per-fold | 450 | 21% | 32.6 | 423 | 231 | 5.62 | 446 | 143 | 89.7 | 274 | 43.1 | 100% | 0-0.77 | 2.6 |
| neg. threshold, M = 20 (21), full-data pairs | 385 | 18% | 32.5 | 358 | 199 | 5.62 | 383 | 131 | 83.2 | 260 | 43.1 | 100% | 0-0.69 | 1.98 |
| neg. threshold, M = 6 (7), per-fold | 139 | 20% | 32.2 | 115 | 139 | 4.08 | 138 | 140 | 88.9 | 264 | 43.3 | 100% | 0-0.72 | 2.41 |
| tau = 0 and tau = inf rows only | 27 | 14% | 25 | 0 | 27 | 1.51 | 26.4 | 90 | 49.2 | 151 | 42.3 | 100% | 0-0.1 | 1.75 |

## conflict_p300 (n = 300, p = 300, s = 100, SNR = 10,000; 40 reps)

Ideal (dense full-data grid) RPE 1.36 (0.041); oracle tau = 0 row 1.45 (0.044); oracle tau = inf row 23.4 (0.37). Ideal tau: zero 5%, interior 95%, strict 0%. CV baseline is tau = 0 in 100% of reps (mean RPE: tau = 0 row 1.48, tau = inf row 23.8). Median seconds per rep 2.95e+03.

Closeness to the ideal penalties (CV-selected model):

| grid | CV RPE | CV RPE / ideal | within 5% of ideal | grid-oracle RPE / ideal | CV minus tau=0 row | CV minus tau=inf row | CV minus rectangular | sel. interior | abs(k - k*) | abs(s - s*) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| rectangular (21 tau) | 1.43 | 1.05 | 68% | 1.002 | -0.0474 (0.014) | -22.4 (0.35) | - | 100% | 9.62 | 0.176 |
| fraction of tau_sat (21) | 1.43 | 1.05 | 62% | 1.003 | -0.0446 (0.014) | -22.4 (0.35) | 0.00278 (0.0027) | 100% | 10.1 | 0.185 |
| neg. threshold, M = 20 (21), per-fold | 1.43 | 1.05 | 62% | 1.001 | -0.0493 (0.013) | -22.4 (0.35) | -0.00191 (0.0044) | 98% | 11.2 | 0.197 |
| neg. threshold, M = 20 (21), full-data pairs | 1.43 | 1.05 | 57% | 1.001 | -0.044 (0.013) | -22.4 (0.35) | 0.00334 (0.0045) | 98% | 10.8 | 0.195 |
| neg. threshold, M = 6 (7), per-fold | 1.44 | 1.05 | 62% | 1.005 | -0.0414 (0.014) | -22.4 (0.35) | 0.00594 (0.0051) | 100% | 10.7 | 0.191 |

Models within 1 SE of the better baseline's CV error (full-data fits):

| grid | points | share of grid | zeta rows | interior points | (k, s) cells | s-tenths per grid row | sign patterns | max sign changes | mean sign changes | variables ever changed | max negative coefs | conflict coef negative | s range | worst RPE / ideal |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| rectangular (21 tau) | 271 | 13% | 37.2 | 260 | 124 | 5.93 | 161 | 42.3 | 19.3 | 74.6 | 33.5 | 100% | 0-0.68 | 1.32 |
| fraction of tau_sat (21) | 272 | 21% | 37.1 | 262 | 124 | 5.97 | 159 | 42.2 | 19.3 | 74.4 | 33.5 | 100% | 0-0.68 | 1.32 |
| neg. threshold, M = 20 (21), per-fold | 235 | 11% | 37.2 | 224 | 133 | 6.26 | 166 | 41 | 20.5 | 74 | 32.5 | 100% | 0-0.69 | 1.34 |
| neg. threshold, M = 20 (21), full-data pairs | 226 | 11% | 37.2 | 215 | 129 | 6.26 | 163 | 42.5 | 20.5 | 74.5 | 33.3 | 100% | 0-0.68 | 1.32 |
| neg. threshold, M = 6 (7), per-fold | 74.8 | 11% | 36.9 | 64.3 | 74.8 | 4.5 | 65.3 | 39.9 | 20.4 | 71.6 | 31.5 | 100% | 0-0.66 | 1.33 |
| tau = 0 and tau = inf rows only | 10.6 | 5% | 10.6 | 0 | 10.6 | 1.58 | 10.6 | 34.7 | 15.6 | 53.9 | 30.2 | 100% | 0-0 | 1.26 |

## conflict_p300_snr1e5 (n = 300, p = 300, s = 100, SNR = 1e+05; 40 reps)

Ideal (dense full-data grid) RPE 1.29 (0.037); oracle tau = 0 row 1.41 (0.049); oracle tau = inf row 217 (3.1). Ideal tau: zero 5%, interior 95%, strict 0%. CV baseline is tau = 0 in 100% of reps (mean RPE: tau = 0 row 1.43, tau = inf row 219). Median seconds per rep 2.3e+03.

Closeness to the ideal penalties (CV-selected model):

| grid | CV RPE | CV RPE / ideal | within 5% of ideal | grid-oracle RPE / ideal | CV minus tau=0 row | CV minus tau=inf row | CV minus rectangular | sel. interior | abs(k - k*) | abs(s - s*) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| rectangular (21 tau) | 1.37 | 1.06 | 50% | 0.9993 | -0.0681 (0.017) | -217 (3.2) | - | 98% | 7.7 | 0.126 |
| fraction of tau_sat (21) | 1.37 | 1.06 | 55% | 0.9995 | -0.0692 (0.018) | -217 (3.2) | -0.00113 (0.0052) | 100% | 7.97 | 0.126 |
| neg. threshold, M = 20 (21), per-fold | 1.37 | 1.06 | 48% | 0.9957 | -0.0668 (0.021) | -217 (3.2) | 0.00124 (0.0081) | 98% | 6.3 | 0.104 |
| neg. threshold, M = 20 (21), full-data pairs | 1.36 | 1.05 | 52% | 0.9957 | -0.0771 (0.019) | -217 (3.2) | -0.00906 (0.0063) | 100% | 6.85 | 0.113 |
| neg. threshold, M = 6 (7), per-fold | 1.37 | 1.06 | 50% | 1.007 | -0.0688 (0.018) | -217 (3.2) | -0.000743 (0.0069) | 95% | 6.38 | 0.119 |

Models within 1 SE of the better baseline's CV error (full-data fits):

| grid | points | share of grid | zeta rows | interior points | (k, s) cells | s-tenths per grid row | sign patterns | max sign changes | mean sign changes | variables ever changed | max negative coefs | conflict coef negative | s range | worst RPE / ideal |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| rectangular (21 tau) | 186 | 9% | 27.1 | 176 | 80.9 | 5.91 | 139 | 44.4 | 19.2 | 73.4 | 34 | 100% | 0-0.52 | 1.37 |
| fraction of tau_sat (21) | 187 | 15% | 27.2 | 177 | 81 | 5.95 | 139 | 44.2 | 19.2 | 73 | 33.8 | 100% | 0-0.52 | 1.37 |
| neg. threshold, M = 20 (21), per-fold | 147 | 7% | 27.2 | 137 | 82.8 | 6.24 | 125 | 43.4 | 20 | 73.2 | 33 | 100% | 0-0.53 | 1.39 |
| neg. threshold, M = 20 (21), full-data pairs | 142 | 7% | 27.3 | 132 | 80.3 | 6.24 | 122 | 44.3 | 20.1 | 73.8 | 33.9 | 100% | 0-0.52 | 1.37 |
| neg. threshold, M = 6 (7), per-fold | 46.9 | 7% | 26.8 | 37.3 | 46.9 | 4.49 | 44.1 | 41.2 | 19.8 | 69.9 | 31.2 | 100% | 0-0.5 | 1.37 |
| tau = 0 and tau = inf rows only | 9.9 | 5% | 9.9 | 0 | 9.9 | 1.58 | 9.88 | 35.5 | 15.9 | 51.9 | 29.8 | 100% | 0-0 | 1.29 |

## control_snr10 (n = 300, p = 300, s = 100, SNR = 10; 40 reps)

Ideal (dense full-data grid) RPE 0.359 (0.0059); oracle tau = 0 row 0.368 (0.0059); oracle tau = inf row 0.36 (0.0059). Ideal tau: zero 8%, interior 40%, strict 52%. CV baseline is tau = 0 in 20% of reps (mean RPE: tau = 0 row 0.376, tau = inf row 0.372). Median seconds per rep 3.41e+03.

Closeness to the ideal penalties (CV-selected model):

| grid | CV RPE | CV RPE / ideal | within 5% of ideal | grid-oracle RPE / ideal | CV minus tau=0 row | CV minus tau=inf row | CV minus rectangular | sel. interior | abs(k - k*) | abs(s - s*) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| rectangular (21 tau) | 0.377 | 1.05 | 70% | 1 | 0.000949 (0.0028) | 0.00484 (0.0025) | - | 20% | 14.8 | 0.274 |
| fraction of tau_sat (21) | 0.378 | 1.05 | 62% | 1 | 0.00201 (0.0029) | 0.0059 (0.0024) | 0.00106 (0.00048) | 55% | 17.9 | 0.299 |
| neg. threshold, M = 20 (21), per-fold | 0.379 | 1.05 | 65% | 1 | 0.00268 (0.0031) | 0.00657 (0.0025) | 0.00173 (0.0012) | 35% | 18.4 | 0.257 |
| neg. threshold, M = 20 (21), full-data pairs | 0.378 | 1.05 | 68% | 1 | 0.00192 (0.0031) | 0.00582 (0.0025) | 0.000974 (0.00044) | 18% | 17.6 | 0.269 |
| neg. threshold, M = 6 (7), per-fold | 0.377 | 1.05 | 68% | 1 | 0.00161 (0.003) | 0.00551 (0.0024) | 0.000663 (0.0011) | 28% | 17.6 | 0.245 |

Models within 1 SE of the better baseline's CV error (full-data fits):

| grid | points | share of grid | zeta rows | interior points | (k, s) cells | s-tenths per grid row | sign patterns | max sign changes | mean sign changes | variables ever changed | max negative coefs | conflict coef negative | s range | worst RPE / ideal |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| rectangular (21 tau) | 583 | 28% | 57.4 | 252 | 185 | 4.6 | 144 | 44.1 | 18.5 | 73.7 | 22.8 | 55% | 0-1 | 1.36 |
| fraction of tau_sat (21) | 343 | 33% | 57.4 | 299 | 198 | 4.69 | 129 | 43.9 | 18.6 | 73.2 | 22.6 | 55% | 0-1 | 1.35 |
| neg. threshold, M = 20 (21), per-fold | 725 | 35% | 57.4 | 436 | 251 | 5.17 | 218 | 45.1 | 18.2 | 75.3 | 23.5 | 55% | 0-1 | 1.36 |
| neg. threshold, M = 20 (21), full-data pairs | 717 | 34% | 57.4 | 428 | 246 | 5.17 | 213 | 44.3 | 18 | 74 | 22.8 | 55% | 0-1 | 1.36 |
| neg. threshold, M = 6 (7), per-fold | 245 | 35% | 57.4 | 111 | 179 | 3.78 | 107 | 44.3 | 17.6 | 73.9 | 23.1 | 55% | 0-1 | 1.36 |
| tau = 0 and tau = inf rows only | 78.6 | 39% | 57.4 | 0 | 67.5 | 1.46 | 34.5 | 39.7 | 13.6 | 65.5 | 20.3 | 55% | 0-1 | 1.32 |

