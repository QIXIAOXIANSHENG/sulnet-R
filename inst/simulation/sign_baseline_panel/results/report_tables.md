# Study 1: designed sign conflicts

Replicates per design: 200-200

**Table 1.1. Population RPE at SNR 5, mean (MCSE) over 200 replicates**

| Fit | mixS | mixN | mixD |
|---|---:|---:|---:|
| Lasso, CV min | 0.189 (0.003) | 0.187 (0.005) | 0.114 (0.002) |
| Lasso, 1-SE | 0.285 (0.006) | 0.274 (0.007) | 0.176 (0.003) |
| adalasso_uni, CV min | 0.163 (0.005) | 0.149 (0.005) | 0.134 (0.002) |
| adalasso_uni, 1-SE | 0.263 (0.006) | 0.237 (0.007) | 0.194 (0.003) |
| adalasso_lasso, CV min | 0.166 (0.004) | 0.147 (0.004) | 0.127 (0.002) |
| adalasso_lasso, 1-SE | 0.245 (0.005) | 0.219 (0.006) | 0.191 (0.003) |
| uniLasso, CV min | 0.574 (0.006) | 0.721 (0.007) | 0.573 (0.003) |
| uniLasso, 1-SE | 0.691 (0.009) | 0.833 (0.010) | 0.640 (0.004) |
| suni2D, no prior, CV min | 0.163 (0.005) | 0.150 (0.005) | 0.134 (0.002) |
| suni2D, no prior, 1-SE | 0.274 (0.006) | 0.256 (0.008) | 0.197 (0.003) |
| suni2D, true signs, CV min | 0.155 (0.004) | 0.147 (0.004) | 0.118 (0.002) |
| suni2D, true signs, 1-SE | 0.150 (0.004) | 0.144 (0.004) | 0.116 (0.002) |

**Table 1.2. Coefficient SSE at SNR 5, mean (MCSE)**

| Fit | mixS | mixN | mixD |
|---|---:|---:|---:|
| Lasso, CV min | 0.151 (0.003) | 0.131 (0.003) | 0.086 (0.002) |
| Lasso, 1-SE | 0.181 (0.004) | 0.159 (0.004) | 0.103 (0.002) |
| adalasso_uni, CV min | 0.171 (0.005) | 0.138 (0.004) | 0.111 (0.003) |
| adalasso_uni, 1-SE | 0.198 (0.004) | 0.164 (0.004) | 0.108 (0.002) |
| adalasso_lasso, CV min | 0.238 (0.005) | 0.179 (0.004) | 0.113 (0.002) |
| adalasso_lasso, 1-SE | 0.304 (0.005) | 0.195 (0.004) | 0.199 (0.004) |
| uniLasso, CV min | 0.320 (0.004) | 0.358 (0.004) | 0.266 (0.002) |
| uniLasso, 1-SE | 0.343 (0.004) | 0.369 (0.004) | 0.286 (0.002) |
| suni2D, no prior, CV min | 0.168 (0.005) | 0.138 (0.004) | 0.109 (0.003) |
| suni2D, no prior, 1-SE | 0.199 (0.004) | 0.172 (0.004) | 0.115 (0.002) |
| suni2D, true signs, CV min | 0.155 (0.004) | 0.127 (0.003) | 0.089 (0.002) |
| suni2D, true signs, 1-SE | 0.144 (0.003) | 0.121 (0.003) | 0.085 (0.002) |

**Table 1.3. Signal fates at SNR 5: correct / omitted / reversed (signals), and false positives (nulls)**

| Fit | mixS (23 signals) | mixS FP (of 27) | mixN (17 signals) | mixN FP (of 33) | mixD (38 signals) | mixD FP (of 22) |
|---|---:|---:|---:|---:|---:|---:|
| Lasso, CV min | 17.31 / 5.69 / 0.00 | 13.66 | 13.73 / 3.25 / 0.01 | 16.43 | 34.47 / 3.51 / 0.02 | 14.90 |
| Lasso, 1-SE | 16.96 / 6.04 / 0.00 | 5.32 | 13.47 / 3.53 / 0.00 | 7.76 | 32.70 / 5.30 / 0.00 | 5.35 |
| adalasso_uni, CV min | 17.60 / 4.74 / 0.66 | 6.75 | 13.91 / 2.90 / 0.19 | 9.46 | 33.31 / 2.94 / 1.74 | 12.05 |
| adalasso_uni, 1-SE | 16.82 / 6.14 / 0.04 | 1.76 | 13.34 / 3.65 / 0.01 | 4.19 | 27.27 / 10.62 / 0.12 | 2.18 |
| adalasso_lasso, CV min | 13.84 / 9.15 / 0.00 | 3.63 | 11.54 / 5.46 / 0.00 | 3.56 | 31.57 / 6.40 / 0.04 | 9.13 |
| adalasso_lasso, 1-SE | 12.16 / 10.84 / 0.00 | 0.32 | 10.83 / 6.17 / 0.00 | 0.88 | 23.95 / 14.04 / 0.00 | 1.27 |
| uniLasso, CV min | 14.80 / 8.20 / 0.00 | 3.77 | 11.16 / 5.83 / 0.00 | 6.20 | 28.23 / 9.74 / 0.03 | 7.78 |
| uniLasso, 1-SE | 13.56 / 9.44 / 0.00 | 0.40 | 10.28 / 6.72 / 0.00 | 2.37 | 21.05 / 16.95 / 0.00 | 0.88 |
| suni2D, no prior, CV min | 17.58 / 4.86 / 0.56 | 6.78 | 13.89 / 2.94 / 0.17 | 9.45 | 33.12 / 3.41 / 1.47 | 11.38 |
| suni2D, no prior, 1-SE | 17.11 / 5.83 / 0.06 | 5.45 | 13.60 / 3.38 / 0.03 | 8.01 | 31.35 / 6.58 / 0.07 | 8.49 |
| suni2D, true signs, CV min | 17.54 / 5.22 / 0.23 | 7.17 | 13.83 / 3.12 / 0.04 | 9.26 | 34.02 / 3.84 / 0.14 | 11.04 |
| suni2D, true signs, 1-SE | 17.50 / 5.50 / 0.00 | 6.85 | 13.82 / 3.17 / 0.00 | 8.76 | 34.01 / 3.99 / 0.00 | 10.87 |

**Negative conflict effects kept with the correct sign (of 2), SNR 5**

| Fit | mixS | mixN | mixD |
|---|---:|---:|---:|
| Lasso, CV min | 2.00 | 2.00 | 2.00 |
| Lasso, 1-SE | 2.00 | 2.00 | 2.00 |
| adalasso_uni, CV min | 1.98 | 2.00 | 2.00 |
| adalasso_uni, 1-SE | 1.84 | 1.94 | 2.00 |
| adalasso_lasso, CV min | 2.00 | 2.00 | 2.00 |
| adalasso_lasso, 1-SE | 2.00 | 2.00 | 2.00 |
| uniLasso, CV min | 0.07 | 0.08 | 0.01 |
| uniLasso, 1-SE | 0.06 | 0.08 | 0.01 |
| suni2D, no prior, CV min | 1.98 | 2.00 | 2.00 |
| suni2D, no prior, 1-SE | 1.86 | 1.93 | 1.99 |
| suni2D, true signs, CV min | 2.00 | 2.00 | 2.00 |
| suni2D, true signs, 1-SE | 2.00 | 2.00 | 2.00 |

**Best-band membership (of 200), SNR 5**

| Fit | mixS | mixN | mixD |
|---|---:|---:|---:|
| Lasso, CV min | 175 | 156 | 200 |
| Lasso, 1-SE | 18 | 15 | 164 |
| adalasso_uni, CV min | 186 | 187 | 200 |
| adalasso_uni, 1-SE | 119 | 98 | 44 |
| adalasso_lasso, CV min | 197 | 197 | 200 |
| adalasso_lasso, 1-SE | 98 | 133 | 60 |
| uniLasso, CV min | 0 | 1 | 0 |
| uniLasso, 1-SE | 0 | 1 | 0 |
| suni2D, no prior, CV min | 186 | 188 | 200 |
| suni2D, no prior, 1-SE | 62 | 54 | 49 |
| suni2D, true signs, CV min | 195 | 194 | 200 |
| suni2D, true signs, 1-SE | 195 | 194 | 200 |

**Table 1.4. True-sign suni2D against each baseline over the 17 designs: lower / within / higher (RPE; SSE)**

| Candidate | Reference | RPE L / W / H | RPE L / W / H at 2 SE | RPE ratio, GM | SSE L / W / H |
|---|---:|---:|---:|---:|---:|
| suni2D, true signs, 1-SE | Lasso, CV min | 12 / 2 / 3 | 11 / 3 / 3 | 0.87 | 11 / 6 / 0 |
| suni2D, true signs, 1-SE | adalasso_uni, CV min | 14 / 2 / 1 | 13 / 4 / 0 | 0.94 | 17 / 0 / 0 |
| suni2D, true signs, 1-SE | adalasso_lasso, CV min | 13 / 2 / 2 | 12 / 3 / 2 | 0.94 | 17 / 0 / 0 |
| suni2D, true signs, 1-SE | uniLasso, CV min | 17 / 0 / 0 | 17 / 0 / 0 | 0.25 | 17 / 0 / 0 |
| suni2D, true signs, 1-SE | Lasso, 1-SE | 17 / 0 / 0 | 17 / 0 / 0 | 0.59 | 17 / 0 / 0 |
| suni2D, true signs, 1-SE | adalasso_uni, 1-SE | 17 / 0 / 0 | 17 / 0 / 0 | 0.63 | 17 / 0 / 0 |
| suni2D, true signs, 1-SE | adalasso_lasso, 1-SE | 17 / 0 / 0 | 17 / 0 / 0 | 0.65 | 17 / 0 / 0 |
| suni2D, true signs, 1-SE | uniLasso, 1-SE | 17 / 0 / 0 | 17 / 0 / 0 | 0.22 | 17 / 0 / 0 |
| suni2D, true signs, CV min | Lasso, CV min | 11 / 3 / 3 | 11 / 3 / 3 | 0.89 | 6 / 3 / 8 |
| suni2D, true signs, CV min | adalasso_uni, CV min | 12 / 3 / 2 | 12 / 5 / 0 | 0.96 | 17 / 0 / 0 |
| suni2D, true signs, CV min | adalasso_lasso, CV min | 12 / 2 / 3 | 12 / 3 / 2 | 0.95 | 17 / 0 / 0 |
| suni2D, true signs, CV min | uniLasso, CV min | 17 / 0 / 0 | 17 / 0 / 0 | 0.26 | 17 / 0 / 0 |
| suni2D, true signs, CV min | Lasso, 1-SE | 17 / 0 / 0 | 17 / 0 / 0 | 0.60 | 16 / 1 / 0 |
| suni2D, true signs, CV min | adalasso_uni, 1-SE | 17 / 0 / 0 | 17 / 0 / 0 | 0.64 | 17 / 0 / 0 |
| suni2D, true signs, CV min | adalasso_lasso, 1-SE | 17 / 0 / 0 | 17 / 0 / 0 | 0.66 | 17 / 0 / 0 |
| suni2D, true signs, CV min | uniLasso, 1-SE | 17 / 0 / 0 | 17 / 0 / 0 | 0.22 | 17 / 0 / 0 |

True-sign suni2D at 1-SE over the 17 designs: 0 reversed true signals in 3400 replicate fits.

**Table A1. Every designed setting: true-sign suni2D at 1-SE against the best baseline at its CV minimum**

| Design | n, p, SNR | Best baseline (CV min) | Its RPE | suni2D RPE | Difference (MCSE) | SSE ratio | Reversed: suni2D / baseline | False pos.: suni2D / baseline | In best band |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| mixS_snr1 | 200, 50, 1 | adalasso_uni | 0.157 | 0.157 | +0.0003 (0.0018) W | 0.84 | 0.00 / 0.51 | 7.0 / 5.9 | 199 |
| mixS_snr2 | 200, 50, 2 | adalasso_uni | 0.161 | 0.152 | -0.0083 (0.0019) L | 0.79 | 0.00 / 0.71 | 7.5 / 6.7 | 196 |
| mixS_snr5 | 200, 50, 5 | adalasso_uni | 0.163 | 0.150 | -0.0123 (0.0028) L | 0.84 | 0.00 / 0.66 | 6.8 / 6.8 | 195 |
| mixS_snr10 | 200, 50, 10 | adalasso_uni | 0.170 | 0.158 | -0.0114 (0.0031) L | 0.90 | 0.00 / 0.51 | 6.6 / 7.2 | 195 |
| mixS_snr20 | 200, 50, 20 | adalasso_uni | 0.189 | 0.173 | -0.0157 (0.0047) L | 0.92 | 0.00 / 0.32 | 6.3 / 7.7 | 197 |
| mixS_snr5_n100 | 100, 50, 5 | adalasso_uni | 0.417 | 0.385 | -0.0323 (0.0064) L | 0.80 | 0.00 / 0.62 | 8.2 / 7.6 | 188 |
| mixS_snr5_p100 | 200, 100, 5 | adalasso_lasso | 0.193 | 0.222 | +0.0282 (0.0082) H | 0.62 | 0.00 / 0.00 | 12.9 / 4.3 | 162 |
| mixS_snr5_p200 | 200, 200, 5 | adalasso_lasso | 0.263 | 0.309 | +0.0460 (0.0098) H | 0.64 | 0.00 / 0.00 | 18.3 / 5.5 | 139 |
| mixN_snr2 | 200, 50, 2 | adalasso_lasso | 0.147 | 0.149 | +0.0024 (0.0031) W | 0.78 | 0.00 / 0.01 | 9.6 / 5.0 | 195 |
| mixN_snr5 | 200, 50, 5 | adalasso_lasso | 0.147 | 0.144 | -0.0031 (0.0029) L | 0.67 | 0.00 / 0.00 | 8.8 / 3.6 | 194 |
| mixN_snr10 | 200, 50, 10 | adalasso_uni | 0.156 | 0.148 | -0.0082 (0.0022) L | 0.88 | 0.00 / 0.15 | 8.6 / 9.7 | 189 |
| mixD_snr2 | 500, 60, 2 | Lasso | 0.102 | 0.105 | +0.0030 (0.0009) H | 1.00 | 0.00 / 0.28 | 7.6 / 13.2 | 200 |
| mixD_snr5 | 500, 60, 5 | Lasso | 0.114 | 0.116 | +0.0023 (0.0010) H | 0.99 | 0.00 / 0.02 | 10.9 / 14.9 | 200 |
| mixD_snr10 | 500, 60, 10 | Lasso | 0.119 | 0.118 | -0.0016 (0.0011) L | 0.98 | 0.00 / 0.00 | 11.2 / 15.3 | 200 |
| mixD_snr20 | 500, 60, 20 | Lasso | 0.123 | 0.125 | +0.0020 (0.0047) W | 0.99 | 0.00 / 0.00 | 10.9 / 15.4 | 200 |
| mixD_snr5_n200 | 200, 60, 5 | Lasso | 0.287 | 0.287 | -0.0009 (0.0029) W | 1.00 | 0.00 / 0.35 | 8.7 / 12.9 | 198 |
| mixD_E98_snr5 | 500, 60, 5 | Lasso | 0.106 | 0.109 | +0.0026 (0.0011) H | 1.00 | 0.00 / 0.10 | 9.5 / 14.1 | 200 |

**Table A2. Mean RPE of every fit in all 20 designed settings (17 designs + 3 grid variants)**

| Design | Lasso, CV min | Lasso, 1-SE | adalasso_uni, CV min | adalasso_uni, 1-SE | adalasso_lasso, CV min | adalasso_lasso, 1-SE | uniLasso, CV min | uniLasso, 1-SE | suni2D, no prior, CV min | suni2D, no prior, 1-SE | suni2D, true signs, CV min | suni2D, true signs, 1-SE |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| mixS_snr1 | 0.168 | 0.266 | 0.157 | 0.249 | 0.182 | 0.278 | 0.199 | 0.276 | 0.161 | 0.200 | 0.160 | 0.157 |
| mixS_snr2 | 0.177 | 0.281 | 0.161 | 0.261 | 0.169 | 0.261 | 0.292 | 0.381 | 0.161 | 0.260 | 0.156 | 0.152 |
| mixS_snr5 | 0.189 | 0.285 | 0.163 | 0.263 | 0.166 | 0.245 | 0.574 | 0.691 | 0.163 | 0.274 | 0.155 | 0.150 |
| mixS_snr10 | 0.204 | 0.300 | 0.170 | 0.261 | 0.188 | 0.270 | 1.045 | 1.200 | 0.170 | 0.268 | 0.162 | 0.158 |
| mixS_snr20 | 0.219 | 0.314 | 0.189 | 0.269 | 0.211 | 0.301 | 2.003 | 2.237 | 0.194 | 0.289 | 0.177 | 0.173 |
| mixS_snr5_n100 | 0.461 | 0.623 | 0.417 | 0.585 | 0.430 | 0.586 | 0.752 | 0.903 | 0.424 | 0.597 | 0.396 | 0.385 |
| mixS_snr5_p100 | 0.287 | 0.390 | 0.223 | 0.334 | 0.193 | 0.284 | 0.610 | 0.697 | 0.223 | 0.347 | 0.224 | 0.222 |
| mixS_snr5_p200 | 0.409 | 0.525 | 0.305 | 0.420 | 0.263 | 0.359 | 0.688 | 0.715 | 0.307 | 0.439 | 0.310 | 0.309 |
| mixN_snr2 | 0.174 | 0.265 | 0.152 | 0.245 | 0.147 | 0.228 | 0.350 | 0.428 | 0.156 | 0.264 | 0.152 | 0.149 |
| mixN_snr5 | 0.187 | 0.274 | 0.149 | 0.237 | 0.147 | 0.219 | 0.721 | 0.833 | 0.150 | 0.256 | 0.147 | 0.144 |
| mixN_snr10 | 0.198 | 0.286 | 0.156 | 0.242 | 0.163 | 0.233 | 1.338 | 1.502 | 0.157 | 0.250 | 0.152 | 0.148 |
| mixD_snr2 | 0.102 | 0.164 | 0.109 | 0.166 | 0.116 | 0.169 | 0.270 | 0.317 | 0.111 | 0.177 | 0.106 | 0.105 |
| mixD_snr5 | 0.114 | 0.176 | 0.134 | 0.194 | 0.127 | 0.191 | 0.573 | 0.640 | 0.134 | 0.197 | 0.118 | 0.116 |
| mixD_snr10 | 0.119 | 0.180 | 0.137 | 0.202 | 0.126 | 0.184 | 1.059 | 1.157 | 0.137 | 0.201 | 0.120 | 0.118 |
| mixD_snr20 | 0.123 | 0.184 | 0.137 | 0.204 | 0.125 | 0.179 | 2.023 | 2.178 | 0.144 | 0.212 | 0.127 | 0.125 |
| mixD_snr5_n200 | 0.287 | 0.384 | 0.308 | 0.403 | 0.324 | 0.398 | 0.725 | 0.807 | 0.314 | 0.430 | 0.290 | 0.287 |
| mixD_E98_snr5 | 0.106 | 0.171 | 0.119 | 0.181 | 0.123 | 0.179 | 0.353 | 0.411 | 0.120 | 0.187 | 0.110 | 0.109 |
| mixS_snr5_rect | 0.189 | 0.285 | 0.163 | 0.263 | 0.166 | 0.245 | 0.574 | 0.691 | 0.163 | 0.270 | 0.155 | 0.150 |
| mixD_snr10_lf6 | 0.119 | 0.180 | 0.137 | 0.202 | 0.126 | 0.184 | 1.059 | 1.157 | 0.137 | 0.200 | 0.118 | 0.116 |
| mixD_snr20_lf6 | 0.123 | 0.184 | 0.137 | 0.204 | 0.125 | 0.179 | 2.023 | 2.178 | 0.139 | 0.204 | 0.119 | 0.117 |

Grid variants: mixS_snr5_rect uses the rectangular tau grid; mixD_snr10_lf6 and mixD_snr20_lf6 extend the zeta grid to 1e-6. Baseline fits are identical to the parent design.

CV SE check (suni2D per-observation SE at the tau = 0 endpoint / adalasso_uni fold-level SE, same replicate): 3971 replicates, median ratio 1.026, quartiles 0.888-1.225; design medians 0.997-1.073

**Table A3. Correlation-matrix pilot designs (20 replicates each): mean RPE**

| Design | Lasso, CV min | Lasso, 1-SE | adalasso_uni, CV min | adalasso_uni, 1-SE | adalasso_lasso, CV min | adalasso_lasso, 1-SE | uniLasso, CV min | uniLasso, 1-SE | suni2D, no prior, CV min | suni2D, no prior, 1-SE | suni2D, true signs, CV min | suni2D, true signs, 1-SE |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| p01_mushroom_dense_norm2_n425_snr5 | 0.208 | 0.265 | 0.244 | 0.307 | 0.226 | 0.274 | 0.418 | 0.508 | 0.245 | 0.311 | 0.200 | 0.199 |
| p02_Singh2002_ridge1_n120_snr20 | 0.784 | 0.917 | 1.026 | 1.167 | 0.896 | 1.057 | 1.549 | 1.898 | 1.013 | 1.166 | 0.761 | 0.737 |
| p03_Golub1999_ridge1_n300_snr5 | 0.162 | 0.244 | 0.198 | 0.285 | 0.193 | 0.274 | 0.254 | 0.332 | 0.211 | 0.256 | 0.175 | 0.174 |
| p04_Koussounadis2014_dense_norm2_n120_snr20 | 0.787 | 0.969 | 1.067 | 1.184 | 0.924 | 1.107 | 2.115 | 2.603 | 1.101 | 1.264 | 0.800 | 0.773 |
| p05_superconductor_dense_norm2_n385_snr20 | 0.190 | 0.286 | 0.213 | 0.313 | 0.211 | 0.296 | 1.990 | 2.234 | 0.215 | 0.308 | 0.193 | 0.193 |
| p06_GrowthData_dense_norm1_n255_snr20 | 0.193 | 0.264 | 0.230 | 0.295 | 0.217 | 0.290 | 1.949 | 2.200 | 0.251 | 0.361 | 0.219 | 0.220 |
| p07_whoari_ridge1_n330_snr5 | 0.192 | 0.287 | 0.250 | 0.359 | 0.236 | 0.325 | 0.331 | 0.436 | 0.260 | 0.322 | 0.202 | 0.199 |
| p08_arcene_ridge1_n300_snr5 | 0.221 | 0.290 | 0.259 | 0.329 | 0.244 | 0.325 | 0.669 | 0.773 | 0.263 | 0.365 | 0.223 | 0.216 |
| p09_sonar_ridge1_n120_snr20 | 0.637 | 0.793 | 0.760 | 1.004 | 0.758 | 0.980 | 1.247 | 1.566 | 0.760 | 0.971 | 0.652 | 0.641 |
| p10_Scheetz2006_ridge1_n120_snr20 | 0.569 | 0.657 | 0.734 | 0.905 | 0.724 | 0.831 | 1.156 | 1.365 | 0.796 | 0.885 | 0.633 | 0.632 |
| p11_equity_premium_macro_tech_prior_unif2_n100_snr20 | 0.297 | 0.468 | 0.401 | 0.589 | 0.316 | 0.492 | 0.775 | 1.124 | 0.419 | 0.575 | 0.312 | 0.303 |
| p12_equity_premium_macro_prior_unif1_n100_snr5 | 0.118 | 0.268 | 0.132 | 0.255 | 0.116 | 0.231 | 0.166 | 0.362 | 0.122 | 0.154 | 0.115 | 0.111 |
| p13_spectf_heart_sparse_unif1_n250_snr20 | 0.125 | 0.195 | 0.175 | 0.179 | 0.053 | 0.132 | 2.787 | 3.127 | 0.158 | 0.265 | 0.107 | 0.100 |
| p14_brca1_sparse_unif1_n300_snr20 | 0.126 | 0.211 | 0.158 | 0.241 | 0.056 | 0.120 | 0.263 | 0.362 | 0.161 | 0.211 | 0.115 | 0.112 |
| p15_BostonHousing2_dense_norm1_n100_snr5 | 0.115 | 0.260 | 0.120 | 0.244 | 0.129 | 0.280 | 0.236 | 0.381 | 0.119 | 0.216 | 0.098 | 0.096 |
| p16_Computers_dense_norm1_n250_snr1 | 0.045 | 0.125 | 0.046 | 0.122 | 0.046 | 0.126 | 0.062 | 0.137 | 0.049 | 0.063 | 0.043 | 0.042 |

# Study 2: actual predictor rows of 22 datasets

Failed baseline fits (replicates excluded from the pairs that involve them):

| Design and method | Replicates |
|---|---:|
| HMDA_fit_real adalasso_lasso | 2 |
| HMDA_fit_real adalasso_uni | 58 |
| HMDA_fit_strong adalasso_uni | 16 |
| HMDA_sparse_real adalasso_uni | 58 |
| HMDA_sparse_strong adalasso_uni | 4 |
| HMDA_theory_real adalasso_uni | 48 |
| HMDA_theory_strong adalasso_uni | 8 |

**Table 2.1. Realistic noise: theory signs with max weights against each baseline** (designs lower / within / higher; GM error ratio in brackets)

| Outcome | Reference | CV min vs CV min | 1-SE vs 1-SE | suni2D 1-SE vs baseline CV min | Same at 2 SE |
|---|---:|---:|---:|---:|---:|
| Gaussian (51 designs) | Lasso | 24 / 10 / 17 (0.99) | 46 / 0 / 5 (0.37) | 30 / 6 / 15 (1.05) | 23 / 18 / 10 |
| Gaussian (51 designs) | adalasso_uni | 33 / 9 / 9 (0.97) | 47 / 0 / 4 (0.37) | 36 / 5 / 10 (1.03) | 28 / 19 / 4 |
| Gaussian (51 designs) | adalasso_lasso | 36 / 5 / 10 (0.93) | 46 / 0 / 5 (0.37) | 34 / 6 / 11 (0.99) | 30 / 16 / 5 |
| Gaussian (51 designs) | uniLasso | 31 / 13 / 7 (0.70) | 46 / 1 / 4 (0.33) | 40 / 8 / 3 (0.74) | 29 / 20 / 2 |
| Gaussian (51 designs) | best baseline per design | 14 / 12 / 25 (1.03) |  | 24 / 8 / 19 (1.09) | 15 / 23 / 13 |
| Binary (15 designs) | Lasso | 11 / 2 / 2 (0.96) | 15 / 0 / 0 (0.34) | 10 / 3 / 2 (0.94) | 10 / 4 / 1 |
| Binary (15 designs) | adalasso_uni | 14 / 1 / 0 (0.89) | 15 / 0 / 0 (0.33) | 15 / 0 / 0 (0.87) | 12 / 3 / 0 |
| Binary (15 designs) | adalasso_lasso | 15 / 0 / 0 (0.86) | 15 / 0 / 0 (0.33) | 15 / 0 / 0 (0.84) | 15 / 0 / 0 |
| Binary (15 designs) | uniLasso | 13 / 1 / 1 (0.79) | 15 / 0 / 0 (0.31) | 14 / 1 / 0 (0.77) | 13 / 2 / 0 |
| Binary (15 designs) | best baseline per design | 9 / 3 / 3 (0.98) |  | 9 / 4 / 2 (0.96) | 8 / 6 / 1 |

**Table 2.2. Realistic noise: every suni2D variant against lasso and the best baseline**

| Outcome | Fit | CV min vs lasso CV min | 1-SE vs lasso 1-SE | 1-SE vs lasso CV min | 1-SE vs best baseline CV min |
|---|---:|---:|---:|---:|---:|
| Gaussian | suni2D, no prior | 8 / 13 / 30 (1.04) | 43 / 3 / 5 (0.48) | 13 / 8 / 30 (1.37) | 5 / 12 / 34 (1.42) |
| Gaussian | suni2D, theory signs, marginal weights | 13 / 12 / 26 (1.02) | 46 / 1 / 4 (0.38) | 23 / 6 / 22 (1.08) | 15 / 12 / 24 (1.13) |
| Gaussian | suni2D, theory signs, max weights | 24 / 10 / 17 (0.99) | 46 / 0 / 5 (0.37) | 30 / 6 / 15 (1.05) | 24 / 8 / 19 (1.09) |
| Gaussian | suni2D, theory signs, max weights, tau on signed only | 23 / 10 / 18 (1.00) | 47 / 0 / 4 (0.34) | 27 / 9 / 15 (0.97) | 18 / 13 / 20 (1.01) |
| Gaussian | suni2D, true signs, marginal weights (oracle) | 19 / 13 / 19 (1.00) | 46 / 1 / 4 (0.34) | 25 / 15 / 11 (0.97) | 17 / 17 / 17 (1.00) |
| Gaussian | suni2D, true signs, max weights (oracle) | 40 / 6 / 5 (0.94) | 46 / 1 / 4 (0.32) | 42 / 6 / 3 (0.91) | 35 / 10 / 6 (0.94) |
| Binary | suni2D, no prior | 1 / 2 / 12 (1.07) | 15 / 0 / 0 (0.44) | 1 / 4 / 10 (1.22) | 1 / 3 / 11 (1.24) |
| Binary | suni2D, theory signs, marginal weights | 3 / 4 / 8 (1.03) | 15 / 0 / 0 (0.40) | 5 / 5 / 5 (1.10) | 2 / 7 / 6 (1.12) |
| Binary | suni2D, theory signs, max weights | 11 / 2 / 2 (0.96) | 15 / 0 / 0 (0.34) | 10 / 3 / 2 (0.94) | 9 / 4 / 2 (0.96) |
| Binary | suni2D, theory signs, max weights, tau on signed only | 11 / 3 / 1 (0.95) | 15 / 0 / 0 (0.34) | 11 / 3 / 1 (0.93) | 10 / 4 / 1 (0.95) |
| Binary | suni2D, true signs, marginal weights (oracle) | 4 / 5 / 6 (1.01) | 15 / 0 / 0 (0.36) | 5 / 6 / 4 (0.98) | 4 / 6 / 5 (1.00) |
| Binary | suni2D, true signs, max weights (oracle) | 15 / 0 / 0 (0.93) | 15 / 0 / 0 (0.33) | 15 / 0 / 0 (0.90) | 15 / 0 / 0 (0.92) |

Lowest mean error among practical fits, gaussian real noise (51 designs): a baseline 16, suni2D with theory signs 34, suni2D without a prior 1; by fit: adalasso_lasso 1se 2, adalasso_lasso min 4, lasso 1se 1, lasso min 8, suni2D_sign 1se 8, suni2D_sign_max 1se 19, suni2D_sign_max min 1, suni2D_sign_sp 1se 6, suni2D_zeta_tau min 1, uniLasso 1se 1

Lowest mean error among practical fits, binomial real noise (15 designs): a baseline 3, suni2D with theory signs 12; by fit: lasso min 3, suni2D_sign 1se 1, suni2D_sign_max 1se 5, suni2D_sign_max min 1, suni2D_sign_sp 1se 5

**Table 2.1 (appendix). Strong noise: theory signs with max weights against each baseline** (designs lower / within / higher; GM error ratio in brackets)

| Outcome | Reference | CV min vs CV min | 1-SE vs 1-SE | suni2D 1-SE vs baseline CV min | Same at 2 SE |
|---|---:|---:|---:|---:|---:|
| Gaussian (51 designs) | Lasso | 20 / 8 / 23 (1.00) | 49 / 0 / 2 (0.36) | 20 / 6 / 25 (1.16) | 18 / 12 / 21 |
| Gaussian (51 designs) | adalasso_uni | 19 / 11 / 21 (1.00) | 49 / 0 / 2 (0.37) | 18 / 9 / 24 (1.16) | 16 / 17 / 18 |
| Gaussian (51 designs) | adalasso_lasso | 24 / 13 / 14 (0.98) | 49 / 0 / 2 (0.37) | 19 / 7 / 25 (1.14) | 15 / 17 / 19 |
| Gaussian (51 designs) | uniLasso | 34 / 4 / 13 (0.48) | 48 / 1 / 2 (0.25) | 34 / 10 / 7 (0.56) | 28 / 18 / 5 |
| Gaussian (51 designs) | best baseline per design | 6 / 10 / 35 (1.05) |  | 10 / 8 / 33 (1.22) | 6 / 18 / 27 |
| Binary (15 designs) | Lasso | 11 / 2 / 2 (0.95) | 15 / 0 / 0 (0.31) | 12 / 1 / 2 (0.93) | 7 / 7 / 1 |
| Binary (15 designs) | adalasso_uni | 12 / 1 / 2 (0.93) | 15 / 0 / 0 (0.30) | 11 / 2 / 2 (0.91) | 9 / 5 / 1 |
| Binary (15 designs) | adalasso_lasso | 13 / 1 / 1 (0.91) | 15 / 0 / 0 (0.31) | 12 / 3 / 0 (0.89) | 12 / 3 / 0 |
| Binary (15 designs) | uniLasso | 12 / 2 / 1 (0.72) | 15 / 0 / 0 (0.26) | 14 / 1 / 0 (0.70) | 14 / 1 / 0 |
| Binary (15 designs) | best baseline per design | 7 / 4 / 4 (0.99) |  | 9 / 2 / 4 (0.97) | 7 / 6 / 2 |

**Table 2.2 (appendix). Strong noise: every suni2D variant against lasso and the best baseline**

| Outcome | Fit | CV min vs lasso CV min | 1-SE vs lasso 1-SE | 1-SE vs lasso CV min | 1-SE vs best baseline CV min |
|---|---:|---:|---:|---:|---:|
| Gaussian | suni2D, no prior | 15 / 8 / 28 (1.06) | 40 / 3 / 8 (0.52) | 13 / 3 / 35 (1.65) | 4 / 9 / 38 (1.74) |
| Gaussian | suni2D, theory signs, marginal weights | 15 / 12 / 24 (1.06) | 48 / 1 / 2 (0.39) | 15 / 8 / 28 (1.23) | 5 / 14 / 32 (1.30) |
| Gaussian | suni2D, theory signs, max weights | 20 / 8 / 23 (1.00) | 49 / 0 / 2 (0.36) | 20 / 6 / 25 (1.16) | 10 / 8 / 33 (1.22) |
| Gaussian | suni2D, theory signs, max weights, tau on signed only | 18 / 13 / 20 (1.00) | 48 / 1 / 2 (0.33) | 21 / 8 / 22 (1.05) | 9 / 8 / 34 (1.11) |
| Gaussian | suni2D, true signs, marginal weights (oracle) | 28 / 13 / 10 (1.04) | 48 / 3 / 0 (0.32) | 32 / 9 / 10 (1.01) | 19 / 16 / 16 (1.07) |
| Gaussian | suni2D, true signs, max weights (oracle) | 38 / 8 / 5 (0.95) | 50 / 1 / 0 (0.29) | 39 / 11 / 1 (0.92) | 30 / 13 / 8 (0.97) |
| Binary | suni2D, no prior | 3 / 7 / 5 (1.02) | 13 / 1 / 1 (0.43) | 3 / 3 / 9 (1.29) | 2 / 3 / 10 (1.35) |
| Binary | suni2D, theory signs, marginal weights | 7 / 3 / 5 (1.00) | 14 / 1 / 0 (0.39) | 7 / 4 / 4 (1.16) | 7 / 2 / 6 (1.21) |
| Binary | suni2D, theory signs, max weights | 11 / 2 / 2 (0.95) | 15 / 0 / 0 (0.31) | 12 / 1 / 2 (0.93) | 9 / 2 / 4 (0.97) |
| Binary | suni2D, theory signs, max weights, tau on signed only | 11 / 2 / 2 (0.94) | 15 / 0 / 0 (0.31) | 12 / 1 / 2 (0.92) | 9 / 3 / 3 (0.96) |
| Binary | suni2D, true signs, marginal weights (oracle) | 6 / 5 / 4 (0.98) | 15 / 0 / 0 (0.32) | 7 / 8 / 0 (0.95) | 7 / 7 / 1 (0.99) |
| Binary | suni2D, true signs, max weights (oracle) | 15 / 0 / 0 (0.91) | 15 / 0 / 0 (0.30) | 15 / 0 / 0 (0.89) | 14 / 0 / 1 (0.93) |

Lowest mean error among practical fits, gaussian strong noise (51 designs): a baseline 31, suni2D with theory signs 17, suni2D without a prior 3; by fit: adalasso_lasso 1se 1, adalasso_lasso min 7, adalasso_uni min 7, lasso min 12, suni2D_sign 1se 1, suni2D_sign min 1, suni2D_sign_max 1se 10, suni2D_sign_sp 1se 4, suni2D_sign_sp min 1, suni2D_zeta_tau 1se 2, suni2D_zeta_tau min 1, uniLasso min 4

Lowest mean error among practical fits, binomial strong noise (15 designs): a baseline 3, suni2D with theory signs 12; by fit: adalasso_uni min 1, lasso min 2, suni2D_sign 1se 1, suni2D_sign_max 1se 8, suni2D_sign_max min 2, suni2D_sign_sp min 1

**Best-band membership (share of replicates), by outcome and noise level**

| Fit | Gaussian, realistic | Binary, realistic | Gaussian, strong | Binary, strong |
|---|---:|---:|---:|---:|
| Lasso, 1-SE | 0.822 | 0.776 | 0.788 | 0.741 |
| Lasso, CV min | 0.999 | 1.000 | 0.998 | 1.000 |
| adalasso_uni, 1-SE | 0.789 | 0.440 | 0.773 | 0.530 |
| adalasso_uni, CV min | 0.997 | 0.998 | 0.995 | 0.999 |
| adalasso_lasso, 1-SE | 0.759 | 0.406 | 0.775 | 0.434 |
| adalasso_lasso, CV min | 0.991 | 1.000 | 0.982 | 1.000 |
| uniLasso, 1-SE | 0.706 | 0.643 | 0.530 | 0.575 |
| uniLasso, CV min | 0.925 | 0.961 | 0.735 | 0.877 |
| suni2D, no prior, 1-SE | 0.942 | 0.959 | 0.845 | 0.899 |
| suni2D, no prior, CV min | 0.998 | 0.999 | 0.997 | 0.998 |
| suni2D, theory signs, marginal weights, 1-SE | 0.982 | 0.979 | 0.951 | 0.934 |
| suni2D, theory signs, marginal weights, CV min | 0.998 | 1.000 | 0.998 | 1.000 |
| suni2D, theory signs, max weights, 1-SE | 0.980 | 0.999 | 0.949 | 1.000 |
| suni2D, theory signs, max weights, CV min | 0.999 | 1.000 | 0.998 | 1.000 |
| suni2D, theory signs, max weights, tau on signed only, 1-SE | 0.996 | 1.000 | 0.974 | 1.000 |
| suni2D, theory signs, max weights, tau on signed only, CV min | 0.999 | 1.000 | 0.998 | 1.000 |
| suni2D, true signs, marginal weights (oracle), 1-SE | 0.996 | 1.000 | 0.995 | 1.000 |
| suni2D, true signs, marginal weights (oracle), CV min | 0.998 | 1.000 | 0.997 | 1.000 |
| suni2D, true signs, max weights (oracle), 1-SE | 0.996 | 1.000 | 0.998 | 1.000 |
| suni2D, true signs, max weights (oracle), CV min | 0.999 | 1.000 | 1.000 | 1.000 |

**Table 2.3. Examples**

**BostonHousing2_sparse_real** (100 replicates)

| Fit | Error | Std. SSE | Correct / omitted / reversed | False pos. | Prior violations | In best band |
|---|---:|---:|---:|---:|---:|---:|
| Lasso, CV min | 0.0553 (0.0026) | 0.155 (0.012) | 7.43 / 0.47 / 0.10 | 2.48 | 0.95 | 100 |
| Lasso, 1-SE | 0.1404 (0.0062) | 0.384 (0.014) | 6.64 / 1.36 / 0.00 | 0.60 | 0.46 | 69 |
| adalasso_uni, CV min | 0.0597 (0.0030) | 0.167 (0.013) | 7.33 / 0.53 / 0.14 | 2.66 | 0.99 | 100 |
| adalasso_uni, 1-SE | 0.1459 (0.0065) | 0.404 (0.015) | 6.11 / 1.89 / 0.00 | 0.51 | 0.34 | 38 |
| adalasso_lasso, CV min | 0.0591 (0.0032) | 0.159 (0.014) | 7.13 / 0.80 / 0.07 | 1.55 | 0.59 | 100 |
| adalasso_lasso, 1-SE | 0.1385 (0.0074) | 0.343 (0.020) | 5.96 / 2.04 / 0.00 | 0.17 | 0.07 | 76 |
| uniLasso, CV min | 0.1341 (0.0025) | 0.448 (0.008) | 6.04 / 1.96 / 0.00 | 0.57 | 0.48 | 50 |
| uniLasso, 1-SE | 0.2229 (0.0061) | 0.567 (0.007) | 4.78 / 3.22 / 0.00 | 0.18 | 0.17 | 3 |
| suni2D, no prior, CV min | 0.0583 (0.0029) | 0.162 (0.013) | 7.35 / 0.53 / 0.12 | 2.52 | 0.94 | 100 |
| suni2D, no prior, 1-SE | 0.1201 (0.0030) | 0.396 (0.012) | 6.52 / 1.48 / 0.00 | 0.66 | 0.48 | 59 |
| suni2D, theory signs, marginal weights, CV min | 0.0542 (0.0029) | 0.143 (0.012) | 7.50 / 0.46 / 0.04 | 1.67 | 0.19 | 100 |
| suni2D, theory signs, marginal weights, 1-SE | 0.0502 (0.0027) | 0.118 (0.009) | 7.54 / 0.46 / 0.00 | 1.30 | 0.00 | 100 |
| suni2D, theory signs, max weights, CV min | 0.0501 (0.0024) | 0.131 (0.011) | 7.59 / 0.38 / 0.03 | 1.39 | 0.24 | 100 |
| suni2D, theory signs, max weights, 1-SE | 0.0468 (0.0023) | 0.109 (0.008) | 7.67 / 0.33 / 0.00 | 1.06 | 0.00 | 100 |

**CPS1985_sparse_real** (100 replicates)

| Fit | Error | Std. SSE | Correct / omitted / reversed | False pos. | Prior violations | In best band |
|---|---:|---:|---:|---:|---:|---:|
| Lasso, CV min | 0.0527 (0.0024) | 0.060 (0.003) | 8.72 / 0.26 / 0.02 | 3.56 | 0.52 | 100 |
| Lasso, 1-SE | 0.1306 (0.0050) | 0.116 (0.004) | 7.65 / 1.35 / 0.00 | 0.48 | 0.01 | 70 |
| adalasso_uni, CV min | 0.0534 (0.0027) | 0.061 (0.003) | 8.69 / 0.27 / 0.04 | 2.62 | 0.30 | 100 |
| adalasso_uni, 1-SE | 0.1266 (0.0053) | 0.121 (0.005) | 7.05 / 1.95 / 0.00 | 0.30 | 0.01 | 64 |
| adalasso_lasso, CV min | 0.0597 (0.0026) | 0.073 (0.004) | 8.07 / 0.92 / 0.01 | 2.21 | 0.28 | 100 |
| adalasso_lasso, 1-SE | 0.1315 (0.0053) | 0.130 (0.004) | 5.70 / 3.30 / 0.00 | 0.16 | 0.01 | 44 |
| uniLasso, CV min | 0.0536 (0.0027) | 0.058 (0.003) | 8.67 / 0.33 / 0.00 | 1.91 | 0.14 | 100 |
| uniLasso, 1-SE | 0.1369 (0.0052) | 0.130 (0.005) | 6.97 / 2.03 / 0.00 | 0.20 | 0.01 | 96 |
| suni2D, no prior, CV min | 0.0538 (0.0027) | 0.061 (0.003) | 8.69 / 0.28 / 0.03 | 2.64 | 0.25 | 100 |
| suni2D, no prior, 1-SE | 0.0544 (0.0029) | 0.061 (0.003) | 8.66 / 0.34 / 0.00 | 2.45 | 0.17 | 100 |
| suni2D, theory signs, marginal weights, CV min | 0.0530 (0.0027) | 0.061 (0.003) | 8.72 / 0.28 / 0.00 | 2.61 | 0.09 | 100 |
| suni2D, theory signs, marginal weights, 1-SE | 0.0524 (0.0027) | 0.060 (0.003) | 8.72 / 0.28 / 0.00 | 2.45 | 0.00 | 100 |
| suni2D, theory signs, max weights, CV min | 0.0502 (0.0024) | 0.056 (0.003) | 8.69 / 0.31 / 0.00 | 2.06 | 0.15 | 100 |
| suni2D, theory signs, max weights, 1-SE | 0.0495 (0.0024) | 0.055 (0.003) | 8.69 / 0.31 / 0.00 | 1.90 | 0.00 | 100 |

**Auto_fit_real** (100 replicates)

| Fit | Error | Std. SSE | Correct / omitted / reversed | False pos. | Prior violations | In best band |
|---|---:|---:|---:|---:|---:|---:|
| Lasso, CV min | 0.0540 (0.0025) | 0.467 (0.036) | 6.54 / 1.18 / 0.28 | 0.00 | 0.77 | 100 |
| Lasso, 1-SE | 0.1542 (0.0071) | 1.031 (0.027) | 4.28 / 3.60 / 0.12 | 0.00 | 0.01 | 82 |
| adalasso_uni, CV min | 0.0556 (0.0029) | 0.437 (0.036) | 6.63 / 1.07 / 0.30 | 0.00 | 0.82 | 100 |
| adalasso_uni, 1-SE | 0.1588 (0.0073) | 1.056 (0.034) | 3.64 / 4.20 / 0.16 | 0.00 | 0.03 | 64 |
| adalasso_lasso, CV min | 0.0643 (0.0033) | 0.568 (0.037) | 5.48 / 2.38 / 0.14 | 0.00 | 0.60 | 100 |
| adalasso_lasso, 1-SE | 0.1569 (0.0071) | 0.946 (0.012) | 2.44 / 5.56 / 0.00 | 0.00 | 0.04 | 59 |
| uniLasso, CV min | 0.0668 (0.0025) | 0.839 (0.011) | 5.16 / 2.83 / 0.01 | 0.00 | 0.00 | 100 |
| uniLasso, 1-SE | 0.1771 (0.0072) | 1.087 (0.032) | 3.40 / 4.45 / 0.15 | 0.00 | 0.00 | 33 |
| suni2D, no prior, CV min | 0.0539 (0.0026) | 0.479 (0.035) | 6.43 / 1.40 / 0.17 | 0.00 | 0.71 | 100 |
| suni2D, no prior, 1-SE | 0.0648 (0.0023) | 0.834 (0.011) | 5.28 / 2.71 / 0.01 | 0.00 | 0.00 | 100 |
| suni2D, theory signs, marginal weights, CV min | 0.0539 (0.0026) | 0.479 (0.035) | 6.43 / 1.40 / 0.17 | 0.00 | 0.71 | 100 |
| suni2D, theory signs, marginal weights, 1-SE | 0.0648 (0.0023) | 0.834 (0.011) | 5.28 / 2.71 / 0.01 | 0.00 | 0.00 | 100 |
| suni2D, theory signs, max weights, CV min | 0.0550 (0.0027) | 0.488 (0.036) | 6.39 / 1.43 / 0.18 | 0.00 | 0.72 | 100 |
| suni2D, theory signs, max weights, 1-SE | 0.0656 (0.0023) | 0.836 (0.011) | 5.24 / 2.75 / 0.01 | 0.00 | 0.00 | 100 |

**pension401k_fit_real** (100 replicates)

| Fit | Error | Std. SSE | Correct / omitted / reversed | False pos. | Prior violations | In best band |
|---|---:|---:|---:|---:|---:|---:|
| Lasso, CV min | 0.0024 (0.0001) | 0.003 (0.000) | 9.20 / 1.12 / 0.68 | 0.00 | 1.04 | 100 |
| Lasso, 1-SE | 0.0201 (0.0006) | 0.027 (0.001) | 4.36 / 6.64 / 0.00 | 0.00 | 0.00 | 89 |
| adalasso_uni, CV min | 0.0025 (0.0001) | 0.003 (0.000) | 8.91 / 1.17 / 0.92 | 0.00 | 1.23 | 100 |
| adalasso_uni, 1-SE | 0.0224 (0.0006) | 0.038 (0.001) | 4.74 / 5.44 / 0.82 | 0.00 | 0.32 | 85 |
| adalasso_lasso, CV min | 0.0026 (0.0001) | 0.003 (0.000) | 8.07 / 2.55 / 0.38 | 0.00 | 0.83 | 100 |
| adalasso_lasso, 1-SE | 0.0201 (0.0006) | 0.023 (0.001) | 3.97 / 7.03 / 0.00 | 0.00 | 0.00 | 92 |
| uniLasso, CV min | 0.0235 (0.0002) | 0.039 (0.000) | 5.40 / 5.48 / 0.12 | 0.00 | 0.00 | 40 |
| uniLasso, 1-SE | 0.0421 (0.0007) | 0.054 (0.001) | 2.93 / 8.07 / 0.00 | 0.00 | 0.00 | 0 |
| suni2D, no prior, CV min | 0.0025 (0.0001) | 0.003 (0.000) | 8.96 / 1.18 / 0.86 | 0.00 | 1.23 | 100 |
| suni2D, no prior, 1-SE | 0.0205 (0.0005) | 0.036 (0.001) | 6.19 / 4.06 / 0.75 | 0.00 | 0.45 | 61 |
| suni2D, theory signs, marginal weights, CV min | 0.0025 (0.0001) | 0.003 (0.000) | 8.96 / 1.18 / 0.86 | 0.00 | 1.23 | 100 |
| suni2D, theory signs, marginal weights, 1-SE | 0.0205 (0.0005) | 0.036 (0.001) | 6.19 / 4.06 / 0.75 | 0.00 | 0.45 | 61 |
| suni2D, theory signs, max weights, CV min | 0.0025 (0.0001) | 0.003 (0.000) | 9.03 / 1.09 / 0.88 | 0.00 | 1.25 | 100 |
| suni2D, theory signs, max weights, 1-SE | 0.0216 (0.0003) | 0.038 (0.001) | 6.12 / 4.07 / 0.81 | 0.00 | 0.67 | 53 |

**Table 2.4. Signals whose recorded direction is wrong under the fitted truth (realistic noise)**: mean counts per replicate, true sign / omitted / follows the wrong prior

| Dataset | Mislabeled signals | Lasso, CV min | Lasso, 1-SE | Theory max, CV min | Theory max, 1-SE | Error ratio, theory max 1-SE / lasso CV min | Error ratio, theory max CV min / lasso CV min | Mean error, lasso CV min / theory max 1-SE | Total test MSE, theory max 1-SE vs lasso CV min |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| HMDA | 1 | 0.14 / 0.56 / 0.30 | 0.00 / 0.95 / 0.05 | 0.06 / 0.57 / 0.37 | 0.00 / 0.63 / 0.37 | 0.98 | 1.00 | 0.0122 / 0.0120 |  |
| Pima | 1 | 0.30 / 0.47 / 0.23 | 0.02 / 0.94 / 0.04 | 0.15 / 0.62 / 0.23 | 0.00 / 0.77 / 0.23 | 0.92 | 0.97 | 0.0320 / 0.0294 |  |
| Auto | 1 | 0.67 / 0.32 / 0.01 | 0.01 / 0.87 / 0.12 | 0.63 / 0.36 / 0.01 | 0.00 / 0.99 / 0.01 | 1.22 | 1.02 | 0.0540 / 0.0656 | +1.11% |
| GrowthData | 7 | 0.47 / 6.36 / 0.17 | 0.10 / 6.86 / 0.04 | 0.52 / 6.11 / 0.37 | 0.04 / 6.64 / 0.32 | 1.14 | 1.29 | 0.4070 / 0.4660 | +4.19% |
| equity_premium_macro | 3 | 1.01 / 1.76 / 0.23 | 0.00 / 3.00 / 0.00 | 0.71 / 2.07 / 0.22 | 0.00 / 2.88 / 0.12 | 0.91 | 0.97 | 0.0279 / 0.0254 | -0.24% |
| equity_premium_macro_tech | 12 | 3.23 / 7.38 / 1.39 | 0.15 / 11.76 / 0.09 | 2.30 / 8.26 / 1.44 | 0.00 / 10.53 / 1.47 | 1.03 | 0.99 | 0.0691 / 0.0712 | +0.19% |
| pension401k | 1 | 0.90 / 0.09 / 0.01 | 0.00 / 1.00 / 0.00 | 0.98 / 0.00 / 0.02 | 0.49 / 0.47 / 0.04 | 8.98 | 1.03 | 0.0024 / 0.0216 | +1.92% |
| prostate | 2 | 0.64 / 1.11 / 0.25 | 0.05 / 1.79 / 0.16 | 0.53 / 1.20 / 0.27 | 0.01 / 1.70 / 0.29 | 0.87 | 0.97 | 0.2180 / 0.1893 | -2.36% |
| winequality_red | 1 | 0.45 / 0.42 / 0.13 | 0.01 / 0.98 / 0.01 | 0.43 / 0.33 / 0.24 | 0.00 / 0.79 / 0.21 | 1.13 | 1.10 | 0.0157 / 0.0177 | +0.20% |

Summed over the 9 datasets (29 mislabeled signals), true sign / omitted / follows the wrong prior per replicate: lasso CV min 7.81 / 18.47 / 2.72; lasso 1-SE 0.34 / 28.15 / 0.51; theory max CV min 6.31 / 19.52 / 3.17; theory max 1-SE 0.54 / 25.40 / 3.06

**Table 2.5. Signal fates and coefficient error, realistic noise**: per-replicate means averaged over designs; standardized SSE as the geometric mean over designs of its ratio to lasso CV min

| Outcome | Fit | Correct | Omitted | Reversed | False pos. | Prior violations | Std. SSE / lasso CV min (GM) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Gaussian (51 designs, 11.47 signals on average) | Lasso, CV min | 6.45 | 4.56 | 0.47 | 0.45 | 0.408 | 1.00 |
| Gaussian (51 designs, 11.47 signals on average) | Lasso, 1-SE | 4.07 | 7.33 | 0.07 | 0.06 | 0.028 | 2.38 |
| Gaussian (51 designs, 11.47 signals on average) | adalasso_uni, CV min | 6.21 | 4.80 | 0.46 | 0.34 | 0.422 | 1.04 |
| Gaussian (51 designs, 11.47 signals on average) | adalasso_uni, 1-SE | 3.68 | 7.71 | 0.08 | 0.05 | 0.028 | 2.47 |
| Gaussian (51 designs, 11.47 signals on average) | adalasso_lasso, CV min | 5.51 | 5.76 | 0.21 | 0.19 | 0.196 | 1.08 |
| Gaussian (51 designs, 11.47 signals on average) | adalasso_lasso, 1-SE | 3.33 | 8.12 | 0.01 | 0.01 | 0.008 | 2.45 |
| Gaussian (51 designs, 11.47 signals on average) | uniLasso, CV min | 5.50 | 5.73 | 0.24 | 0.25 | 0.165 | 1.56 |
| Gaussian (51 designs, 11.47 signals on average) | uniLasso, 1-SE | 3.38 | 8.04 | 0.05 | 0.04 | 0.017 | 2.76 |
| Gaussian (51 designs, 11.47 signals on average) | suni2D, no prior, CV min | 6.26 | 4.77 | 0.44 | 0.32 | 0.372 | 1.04 |
| Gaussian (51 designs, 11.47 signals on average) | suni2D, no prior, 1-SE | 5.70 | 5.47 | 0.30 | 0.24 | 0.169 | 1.49 |
| Gaussian (51 designs, 11.47 signals on average) | suni2D, theory signs, marginal weights, CV min | 6.29 | 4.77 | 0.41 | 0.31 | 0.269 | 1.04 |
| Gaussian (51 designs, 11.47 signals on average) | suni2D, theory signs, marginal weights, 1-SE | 5.95 | 5.24 | 0.28 | 0.26 | 0.013 | 1.06 |
| Gaussian (51 designs, 11.47 signals on average) | suni2D, theory signs, max weights, CV min | 6.36 | 4.74 | 0.37 | 0.36 | 0.292 | 1.01 |
| Gaussian (51 designs, 11.47 signals on average) | suni2D, theory signs, max weights, 1-SE | 6.05 | 5.16 | 0.26 | 0.29 | 0.023 | 1.03 |
| Binary (15 designs, 8.33 signals on average) | Lasso, CV min | 7.09 | 0.88 | 0.36 | 0.76 | 0.305 | 1.00 |
| Binary (15 designs, 8.33 signals on average) | Lasso, 1-SE | 5.19 | 3.08 | 0.06 | 0.17 | 0.086 | 2.77 |
| Binary (15 designs, 8.33 signals on average) | adalasso_uni, CV min | 6.86 | 1.13 | 0.35 | 0.67 | 0.302 | 1.15 |
| Binary (15 designs, 8.33 signals on average) | adalasso_uni, 1-SE | 4.38 | 3.90 | 0.05 | 0.16 | 0.087 | 2.64 |
| Binary (15 designs, 8.33 signals on average) | adalasso_lasso, CV min | 6.13 | 2.07 | 0.14 | 0.34 | 0.149 | 1.20 |
| Binary (15 designs, 8.33 signals on average) | adalasso_lasso, 1-SE | 3.85 | 4.48 | 0.00 | 0.05 | 0.033 | 2.53 |
| Binary (15 designs, 8.33 signals on average) | uniLasso, CV min | 5.96 | 2.19 | 0.18 | 0.42 | 0.171 | 1.45 |
| Binary (15 designs, 8.33 signals on average) | uniLasso, 1-SE | 4.17 | 4.15 | 0.02 | 0.11 | 0.067 | 2.79 |
| Binary (15 designs, 8.33 signals on average) | suni2D, no prior, CV min | 6.72 | 1.34 | 0.28 | 0.58 | 0.244 | 1.15 |
| Binary (15 designs, 8.33 signals on average) | suni2D, no prior, 1-SE | 6.20 | 1.88 | 0.25 | 0.49 | 0.206 | 1.51 |
| Binary (15 designs, 8.33 signals on average) | suni2D, theory signs, marginal weights, CV min | 6.92 | 1.14 | 0.27 | 0.53 | 0.107 | 1.06 |
| Binary (15 designs, 8.33 signals on average) | suni2D, theory signs, marginal weights, 1-SE | 6.76 | 1.38 | 0.19 | 0.42 | 0.000 | 1.08 |
| Binary (15 designs, 8.33 signals on average) | suni2D, theory signs, max weights, CV min | 6.73 | 1.45 | 0.16 | 0.40 | 0.101 | 0.99 |
| Binary (15 designs, 8.33 signals on average) | suni2D, theory signs, max weights, 1-SE | 6.68 | 1.53 | 0.12 | 0.33 | 0.000 | 0.91 |

Theory max 1-SE, gaussian realistic noise: replicates with any prior violation 71 of 5100 (mean 0.0233 per replicate)

Theory max 1-SE, binomial realistic noise: replicates with any prior violation 0 of 1500 (mean 0.0000 per replicate)

# Study 3: wrong signs

**m6** (200 replicates, 12 signals; best band from adalasso_lasso 70, adalasso_uni 125, lasso 5)

| Fit | RPE, CV min | RPE, 1-SE | SSE, CV min / 1-SE | 1-SE: correct / omitted / reversed | 1-SE false pos. | In best band, CV min / 1-SE |
|---|---:|---:|---:|---:|---:|---:|
| Lasso | 0.641 (0.011) | 0.766 (0.012) | 4.08 / 5.16 | 9.79 / 2.21 / 0.00 | 12.69 | 49 / 5 |
| adalasso_uni | 0.466 (0.011) | 0.607 (0.013) | 3.03 / 4.36 | 10.02 / 1.99 / 0.00 | 5.84 | 166 / 128 |
| adalasso_lasso | 0.475 (0.015) | 0.622 (0.016) | 3.21 / 4.51 | 9.31 / 2.68 / 0.00 | 1.32 | 131 / 74 |
| uniLasso | 0.907 (0.022) | 0.714 (0.008) | 5.81 / 5.13 | 8.88 / 3.12 / 0.00 | 9.51 | 151 / 99 |
| suni2D, no prior | 0.465 (0.011) | 0.599 (0.011) | 3.03 / 4.21 | 10.09 / 1.91 / 0.00 | 16.68 | 166 / 85 |
| Marginal weights: all signal signs correct | 0.466 (0.011) | 0.467 (0.011) | 3.03 / 3.03 | 11.29 / 0.71 / 0.00 | 24.80 | 166 / 165 |
| Marginal weights: 25% of signal signs flipped | 0.466 (0.011) | 0.620 (0.014) | 3.04 / 4.26 | 10.16 / 1.83 / 0.00 | 17.61 | 166 / 76 |
| Marginal weights: 50% flipped | 0.465 (0.011) | 0.619 (0.014) | 3.03 / 4.27 | 10.23 / 1.77 / 0.00 | 16.40 | 166 / 70 |
| Marginal weights: all flipped | 0.465 (0.011) | 0.620 (0.014) | 3.03 / 4.28 | 10.24 / 1.75 / 0.00 | 15.45 | 166 / 74 |
| Max weights: all signal signs correct | 0.179 (0.006) | 0.179 (0.006) | 1.06 / 1.06 | 12.00 / 0.00 / 0.00 | 9.66 | 200 / 200 |
| Max weights: 25% flipped | 0.179 (0.006) | 0.281 (0.007) | 1.06 / 1.85 | 11.90 / 0.10 / 0.00 | 7.92 | 200 / 200 |
| Max weights: 50% flipped | 0.179 (0.006) | 0.279 (0.007) | 1.06 / 1.82 | 11.91 / 0.09 / 0.00 | 8.25 | 200 / 200 |
| Max weights: all flipped | 0.179 (0.006) | 0.276 (0.007) | 1.06 / 1.79 | 11.95 / 0.05 / 0.00 | 8.38 | 200 / 200 |
| Max weights: random signs on nulls only | 0.900 (0.013) | 0.876 (0.011) | 6.01 / 5.91 | 8.68 / 3.32 / 0.00 | 31.71 | 4 / 2 |
| Marginal weights: half the signals signed, correct | 0.465 (0.011) | 0.558 (0.011) | 3.03 / 3.81 | 10.55 / 1.45 / 0.00 | 20.57 | 166 / 107 |
| Marginal weights: mixed errors | 0.466 (0.011) | 0.616 (0.013) | 3.03 / 4.29 | 9.99 / 2.00 / 0.00 | 16.52 | 166 / 77 |
| Max weights: correct signals + random null signs | 0.511 (0.011) | 0.491 (0.010) | 3.11 / 3.00 | 11.65 / 0.35 / 0.00 | 47.47 | 151 / 141 |
| Marginal weights: random signs on nulls only | 0.474 (0.012) | 0.579 (0.009) | 3.09 / 4.12 | 9.98 / 2.02 / 0.00 | 13.79 | 170 / 99 |
| Marginal weights: correct signals + random null signs | 0.364 (0.010) | 0.348 (0.009) | 2.25 / 2.17 | 11.69 / 0.32 / 0.00 | 22.62 | 189 / 186 |

**boston** (200 replicates, 8 signals; best band from adalasso_lasso 81, adalasso_uni 28, lasso 91)

| Fit | RPE, CV min | RPE, 1-SE | SSE, CV min / 1-SE | 1-SE: correct / omitted / reversed | 1-SE false pos. | In best band, CV min / 1-SE |
|---|---:|---:|---:|---:|---:|---:|
| Lasso | 0.054 (0.002) | 0.133 (0.004) | 0.06 / 0.41 | 6.76 / 1.24 / 0.00 | 0.55 | 200 / 166 |
| adalasso_uni | 0.057 (0.002) | 0.138 (0.004) | 0.07 / 0.44 | 6.25 / 1.75 / 0.00 | 0.55 | 200 / 98 |
| adalasso_lasso | 0.054 (0.002) | 0.125 (0.004) | 0.05 / 0.31 | 6.21 / 1.78 / 0.00 | 0.15 | 200 / 129 |
| uniLasso | 0.131 (0.002) | 0.215 (0.005) | 0.42 / 0.56 | 4.78 / 3.23 / 0.00 | 0.27 | 116 / 1 |
| suni2D, no prior | 0.056 (0.002) | 0.119 (0.002) | 0.07 / 0.37 | 6.60 / 1.40 / 0.00 | 0.61 | 200 / 135 |
| Marginal weights: all signal signs correct | 0.050 (0.002) | 0.047 (0.002) | 0.06 / 0.06 | 7.41 / 0.59 / 0.00 | 1.68 | 200 / 200 |
| Marginal weights: 25% of signal signs flipped | 0.057 (0.002) | 0.128 (0.004) | 0.07 / 0.27 | 6.56 / 1.40 / 0.04 | 1.83 | 200 / 112 |
| Marginal weights: 50% flipped | 0.058 (0.002) | 0.142 (0.005) | 0.07 / 0.36 | 6.24 / 1.72 / 0.05 | 1.83 | 200 / 81 |
| Marginal weights: all flipped | 0.058 (0.002) | 0.143 (0.005) | 0.07 / 0.47 | 5.72 / 2.16 / 0.12 | 1.97 | 200 / 72 |
| Max weights: all signal signs correct | 0.048 (0.002) | 0.045 (0.002) | 0.06 / 0.06 | 7.51 / 0.48 / 0.00 | 1.20 | 200 / 200 |
| Max weights: 25% flipped | 0.051 (0.002) | 0.125 (0.004) | 0.07 / 0.25 | 6.81 / 1.16 / 0.03 | 1.42 | 200 / 129 |
| Max weights: 50% flipped | 0.051 (0.002) | 0.132 (0.004) | 0.07 / 0.32 | 6.83 / 1.14 / 0.02 | 1.53 | 200 / 103 |
| Max weights: all flipped | 0.051 (0.002) | 0.135 (0.005) | 0.07 / 0.45 | 6.27 / 1.70 / 0.04 | 1.89 | 200 / 102 |
| Max weights: random signs on nulls only | 0.061 (0.002) | 0.115 (0.002) | 0.06 / 0.22 | 6.70 / 1.30 / 0.00 | 1.97 | 200 / 148 |
| Marginal weights: half the signals signed, correct | 0.053 (0.002) | 0.084 (0.003) | 0.06 / 0.23 | 6.97 / 1.02 / 0.00 | 1.08 | 200 / 165 |
| Marginal weights: mixed errors | 0.058 (0.002) | 0.123 (0.003) | 0.06 / 0.22 | 6.69 / 1.28 / 0.02 | 1.63 | 200 / 133 |
| Max weights: correct signals + random null signs | 0.050 (0.002) | 0.047 (0.002) | 0.05 / 0.05 | 7.58 / 0.41 / 0.00 | 1.46 | 200 / 200 |
| Marginal weights: random signs on nulls only | 0.058 (0.002) | 0.114 (0.002) | 0.07 / 0.24 | 6.76 / 1.24 / 0.00 | 1.68 | 200 / 152 |
| Marginal weights: correct signals + random null signs | 0.052 (0.002) | 0.049 (0.002) | 0.06 / 0.06 | 7.52 / 0.48 / 0.00 | 1.59 | 200 / 200 |

**cps** (200 replicates, 9 signals; best band from adalasso_lasso 55, adalasso_uni 73, lasso 72)

| Fit | RPE, CV min | RPE, 1-SE | SSE, CV min / 1-SE | 1-SE: correct / omitted / reversed | 1-SE false pos. | In best band, CV min / 1-SE |
|---|---:|---:|---:|---:|---:|---:|
| Lasso | 0.054 (0.001) | 0.134 (0.004) | 0.08 / 0.09 | 7.51 / 1.49 / 0.00 | 0.50 | 200 / 165 |
| adalasso_uni | 0.057 (0.002) | 0.138 (0.004) | 0.08 / 0.09 | 6.73 / 2.27 / 0.00 | 0.24 | 200 / 126 |
| adalasso_lasso | 0.062 (0.002) | 0.134 (0.004) | 0.10 / 0.12 | 5.68 / 3.32 / 0.00 | 0.16 | 200 / 102 |
| uniLasso | 0.055 (0.002) | 0.145 (0.004) | 0.07 / 0.09 | 6.65 / 2.35 / 0.00 | 0.19 | 200 / 190 |
| suni2D, no prior | 0.057 (0.002) | 0.056 (0.002) | 0.08 / 0.08 | 8.62 / 0.38 / 0.00 | 2.32 | 200 / 200 |
| Marginal weights: all signal signs correct | 0.057 (0.002) | 0.056 (0.002) | 0.08 / 0.08 | 8.64 / 0.36 / 0.00 | 2.36 | 200 / 200 |
| Marginal weights: 25% of signal signs flipped | 0.059 (0.002) | 0.110 (0.003) | 0.09 / 0.13 | 7.06 / 1.92 / 0.01 | 2.34 | 200 / 147 |
| Marginal weights: 50% flipped | 0.059 (0.002) | 0.133 (0.003) | 0.09 / 0.15 | 6.38 / 2.60 / 0.01 | 2.29 | 200 / 103 |
| Marginal weights: all flipped | 0.058 (0.002) | 0.145 (0.004) | 0.08 / 0.14 | 6.62 / 2.38 / 0.00 | 2.33 | 200 / 87 |
| Max weights: all signal signs correct | 0.047 (0.002) | 0.046 (0.002) | 0.06 / 0.06 | 8.75 / 0.25 / 0.00 | 0.94 | 200 / 200 |
| Max weights: 25% flipped | 0.049 (0.002) | 0.100 (0.003) | 0.06 / 0.11 | 7.21 / 1.77 / 0.01 | 1.01 | 200 / 173 |
| Max weights: 50% flipped | 0.048 (0.002) | 0.124 (0.003) | 0.06 / 0.13 | 6.82 / 2.17 / 0.01 | 1.00 | 200 / 145 |
| Max weights: all flipped | 0.047 (0.002) | 0.131 (0.003) | 0.06 / 0.12 | 7.53 / 1.45 / 0.02 | 1.25 | 200 / 131 |
| Max weights: random signs on nulls only | 0.055 (0.002) | 0.052 (0.002) | 0.09 / 0.07 | 8.71 / 0.28 / 0.01 | 3.14 | 200 / 200 |
| Marginal weights: half the signals signed, correct | 0.057 (0.002) | 0.056 (0.002) | 0.08 / 0.08 | 8.63 / 0.36 / 0.00 | 2.37 | 200 / 200 |
| Marginal weights: mixed errors | 0.058 (0.002) | 0.106 (0.003) | 0.08 / 0.12 | 7.10 / 1.90 / 0.00 | 1.74 | 200 / 146 |
| Max weights: correct signals + random null signs | 0.050 (0.001) | 0.047 (0.001) | 0.07 / 0.06 | 8.72 / 0.28 / 0.00 | 2.15 | 200 / 200 |
| Marginal weights: random signs on nulls only | 0.054 (0.002) | 0.051 (0.002) | 0.07 / 0.06 | 8.68 / 0.32 / 0.00 | 1.78 | 200 / 200 |
| Marginal weights: correct signals + random null signs | 0.052 (0.002) | 0.049 (0.002) | 0.07 / 0.06 | 8.71 / 0.29 / 0.00 | 1.92 | 200 / 200 |

**m1_snr1** (200 replicates, 15 signals; best band from adalasso_lasso 15, adalasso_uni 151, lasso 34)

| Fit | RPE, CV min | RPE, 1-SE | SSE, CV min / 1-SE | 1-SE: correct / omitted / reversed | 1-SE false pos. | In best band, CV min / 1-SE |
|---|---:|---:|---:|---:|---:|---:|
| Lasso | 0.342 (0.011) | 0.455 (0.012) | 31.51 / 26.83 | 6.04 / 8.96 / 0.00 | 2.68 | 196 / 65 |
| adalasso_uni | 0.294 (0.009) | 0.412 (0.012) | 30.83 / 28.34 | 5.24 / 9.76 / 0.00 | 0.99 | 196 / 166 |
| adalasso_lasso | 0.392 (0.012) | 0.518 (0.014) | 45.68 / 38.02 | 3.19 / 11.81 / 0.00 | 0.60 | 145 / 23 |
| uniLasso | 0.447 (0.020) | 0.338 (0.013) | 49.77 / 31.57 | 7.20 / 7.79 / 0.01 | 6.79 | 200 / 200 |
| suni2D, no prior | 0.305 (0.012) | 0.304 (0.012) | 32.34 / 32.09 | 7.88 / 7.12 / 0.00 | 8.20 | 198 / 197 |
| Marginal weights: all signal signs correct | 0.305 (0.012) | 0.304 (0.012) | 32.35 / 32.10 | 7.88 / 7.12 / 0.00 | 8.21 | 198 / 197 |
| Marginal weights: 25% of signal signs flipped | 0.305 (0.010) | 0.356 (0.009) | 32.51 / 36.51 | 6.42 / 8.56 / 0.01 | 7.72 | 196 / 168 |
| Marginal weights: 50% flipped | 0.309 (0.010) | 0.403 (0.010) | 32.62 / 37.07 | 5.44 / 9.56 / 0.00 | 6.05 | 196 / 127 |
| Marginal weights: all flipped | 0.295 (0.009) | 0.456 (0.014) | 30.96 / 33.99 | 5.54 / 9.46 / 0.00 | 5.75 | 196 / 91 |
| Max weights: all signal signs correct | 0.225 (0.012) | 0.223 (0.011) | 25.67 / 25.36 | 10.12 / 4.88 / 0.00 | 5.32 | 199 / 199 |
| Max weights: 25% flipped | 0.230 (0.011) | 0.274 (0.008) | 26.38 / 30.68 | 8.15 / 6.81 / 0.04 | 4.41 | 198 / 192 |
| Max weights: 50% flipped | 0.218 (0.007) | 0.320 (0.008) | 24.83 / 32.04 | 6.99 / 7.96 / 0.05 | 3.37 | 198 / 179 |
| Max weights: all flipped | 0.210 (0.008) | 0.358 (0.012) | 23.63 / 26.25 | 7.50 / 7.46 / 0.04 | 3.50 | 198 / 174 |
| Max weights: random signs on nulls only | 0.461 (0.014) | 0.426 (0.011) | 42.47 / 38.70 | 6.04 / 8.96 / 0.00 | 14.55 | 144 / 118 |
| Marginal weights: half the signals signed, correct | 0.305 (0.012) | 0.304 (0.012) | 32.35 / 32.10 | 7.88 / 7.12 / 0.00 | 8.21 | 198 / 197 |
| Marginal weights: mixed errors | 0.314 (0.013) | 0.339 (0.012) | 33.75 / 35.79 | 6.69 / 8.30 / 0.00 | 7.15 | 198 / 173 |
| Max weights: correct signals + random null signs | 0.339 (0.015) | 0.303 (0.012) | 34.75 / 31.02 | 8.99 / 6.01 / 0.00 | 13.41 | 199 / 186 |
| Marginal weights: random signs on nulls only | 0.276 (0.009) | 0.259 (0.008) | 30.43 / 28.92 | 8.30 / 6.69 / 0.00 | 5.48 | 197 / 192 |
| Marginal weights: correct signals + random null signs | 0.276 (0.009) | 0.259 (0.008) | 30.50 / 28.99 | 8.31 / 6.69 / 0.00 | 5.56 | 197 / 192 |

**Table 3.4. The deliberately mislabeled signals: correct sign / omitted / follows the wrong prior (mean counts per replicate)**

| Design | Prior | Mislabeled | CV min | 1-SE |
|---|---:|---:|---:|---:|
| m6 | Marginal weights: 25% of signal signs flipped | 3 | 2.83 / 0.17 / 0.00 | 2.09 / 0.91 / 0.00 |
| m6 | Max weights: 25% flipped | 3 | 3.00 / 0.00 / 0.00 | 2.91 / 0.09 / 0.00 |
| m6 | Marginal weights: 50% flipped | 6 | 5.68 / 0.32 / 0.00 | 4.93 / 1.07 / 0.00 |
| m6 | Max weights: 50% flipped | 6 | 6.00 / 0.00 / 0.00 | 5.92 / 0.08 / 0.00 |
| m6 | Marginal weights: all flipped | 12 | 11.29 / 0.71 / 0.00 | 10.24 / 1.76 / 0.00 |
| m6 | Max weights: all flipped | 12 | 12.00 / 0.00 / 0.00 | 11.95 / 0.05 / 0.00 |
| boston | Marginal weights: 25% of signal signs flipped | 2 | 1.71 / 0.25 / 0.04 | 0.94 / 1.02 / 0.04 |
| boston | Max weights: 25% flipped | 2 | 1.78 / 0.18 / 0.04 | 1.08 / 0.89 / 0.03 |
| boston | Marginal weights: 50% flipped | 4 | 3.65 / 0.26 / 0.09 | 2.54 / 1.41 / 0.05 |
| boston | Max weights: 50% flipped | 4 | 3.69 / 0.26 / 0.05 | 2.98 / 1.00 / 0.02 |
| boston | Marginal weights: all flipped | 8 | 7.42 / 0.43 / 0.15 | 5.72 / 2.16 / 0.12 |
| boston | Max weights: all flipped | 8 | 7.48 / 0.44 / 0.08 | 6.27 / 1.70 / 0.04 |
| cps | Marginal weights: 25% of signal signs flipped | 2 | 1.66 / 0.32 / 0.01 | 0.39 / 1.59 / 0.01 |
| cps | Max weights: 25% flipped | 2 | 1.75 / 0.23 / 0.02 | 0.41 / 1.58 / 0.01 |
| cps | Marginal weights: 50% flipped | 4 | 3.66 / 0.33 / 0.00 | 1.61 / 2.37 / 0.01 |
| cps | Max weights: 50% flipped | 4 | 3.79 / 0.20 / 0.01 | 1.94 / 2.06 / 0.01 |
| cps | Marginal weights: all flipped | 9 | 8.56 / 0.39 / 0.05 | 6.62 / 2.38 / 0.00 |
| cps | Max weights: all flipped | 9 | 8.74 / 0.19 / 0.07 | 7.53 / 1.45 / 0.02 |

**Paired RPE differences, wrong-prior fits against references (mean, paired MCSE)**

| Design | flip25 marginal CV min - none CV min | flip50 marginal CV min - none CV min | flipall marginal CV min - none CV min | flip25 marginal 1-SE - lasso 1-SE | flip25 marginal 1-SE - adalasso_uni 1-SE | flipall marginal 1-SE - lasso 1-SE | random null signs marginal CV min - none CV min | random null signs marginal 1-SE - none 1-SE |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| m6 | +0.0008 (0.0012) W | -0.00002 (0.00001) L | -0.0002 (0.0001) L | -0.1464 (0.0135) L | +0.0126 (0.0077) H | -0.1463 (0.0131) L | +0.0087 (0.0028) H | -0.0209 (0.0054) L |
| boston | +0.0017 (0.0010) H | +0.0022 (0.0007) H | +0.0020 (0.0005) H | -0.0045 (0.0042) L | -0.0101 (0.0044) L | +0.0106 (0.0026) H | +0.0025 (0.0006) H | -0.0043 (0.0012) L |
| cps | +0.0022 (0.0005) H | +0.0022 (0.0006) H | +0.0009 (0.0004) H | -0.0248 (0.0041) L | -0.0280 (0.0041) L | +0.0108 (0.0030) H | -0.0033 (0.0007) L | -0.0059 (0.0009) L |
| m1_snr1 | +0.0005 (0.0070) W | +0.0039 (0.0075) W | -0.0100 (0.0067) L | -0.0992 (0.0116) L | -0.0566 (0.0116) L | +0.0007 (0.0101) W | -0.0291 (0.0085) L | -0.0452 (0.0089) L |

# Study 4: observed outcomes

**Table 4.1. All 22 datasets, 100 splits each**

| Fit | Datasets with no violation on any split | Violations per split | Signed predictors kept | Error / lasso CV min, Gaussian (GM) | Error / lasso CV min, binary (GM) | vs lasso CV min: L / W / H |
|---|---:|---:|---:|---:|---:|---:|
| Lasso, CV min | 5 | 0.285 | 81% | 1.000 | 1.000 |  |
| Lasso, 1-SE | 19 | 0.013 | 50% | 1.068 | 1.034 | 3 / 0 / 19 |
| adalasso_uni, CV min | 3 | 0.339 | 80% | 1.004 | 1.000 | 5 / 6 / 11 |
| adalasso_uni, 1-SE | 19 | 0.015 | 46% | 1.067 | 1.039 | 3 / 0 / 19 |
| adalasso_lasso, CV min | 6 | 0.131 | 71% | 1.003 | 0.997 | 6 / 4 / 12 |
| adalasso_lasso, 1-SE | 20 | 0.004 | 40% | 1.069 | 1.040 | 3 / 0 / 19 |
| uniLasso, CV min | 16 | 0.106 | 68% | 1.017 | 1.003 | 4 / 4 / 14 |
| uniLasso, 1-SE | 20 | 0.016 | 42% | 1.086 | 1.053 | 3 / 0 / 19 |
| suni2D, no prior, CV min | 6 | 0.269 | 79% | 1.007 | 0.997 | 4 / 8 / 10 |
| suni2D, no prior, 1-SE | 14 | 0.102 | 70% | 1.014 | 1.001 | 6 / 4 / 12 |
| suni2D, theory signs, marginal weights, CV min | 7 | 0.195 | 80% | 1.006 | 0.996 | 9 / 5 / 8 |
| suni2D, theory signs, marginal weights, 1-SE | 21 | 0.007 | 76% | 1.003 | 0.997 | 10 / 4 / 8 |
| suni2D, theory signs, max weights, CV min | 8 | 0.225 | 82% | 1.003 | 0.992 | 11 / 6 / 5 |
| suni2D, theory signs, max weights, 1-SE | 21 | 0.004 | 79% | 0.998 | 0.991 | 14 / 5 / 3 |

**Table 4.2. Like-for-like held-out comparisons (datasets lower / within / higher by one paired SE across splits)**

| Rule | Reference | theory, max weights | theory, marginal weights | no prior |
|---|---:|---:|---:|---:|
| CV min | Lasso | 11 / 6 / 5 | 9 / 5 / 8 | 4 / 8 / 10 |
| CV min | adalasso_uni | 18 / 2 / 2 | 13 / 4 / 5 | 9 / 6 / 7 |
| CV min | adalasso_lasso | 14 / 3 / 5 | 11 / 4 / 7 | 11 / 4 / 7 |
| CV min | uniLasso | 14 / 5 / 3 | 10 / 5 / 7 | 9 / 6 / 7 |
| 1-SE | Lasso | 19 / 0 / 3 | 19 / 0 / 3 | 19 / 0 / 3 |
| 1-SE | adalasso_uni | 19 / 0 / 3 | 19 / 0 / 3 | 19 / 0 / 3 |
| 1-SE | adalasso_lasso | 19 / 0 / 3 | 19 / 0 / 3 | 19 / 0 / 3 |
| 1-SE | uniLasso | 19 / 0 / 3 | 19 / 0 / 3 | 19 / 0 / 3 |

**suni2D 1-SE against each baseline at its CV minimum**

| Reference | theory, max weights, 1-SE | theory, max weights, 1-SE, at 2 SE | theory, marginal weights, 1-SE | no prior, 1-SE |
|---|---:|---:|---:|---:|
| Lasso, CV min | 14 / 5 / 3 | 12 / 8 / 2 | 10 / 4 / 8 | 6 / 4 / 12 |
| adalasso_uni, CV min | 19 / 1 / 2 | 13 / 7 / 2 | 14 / 2 / 6 | 10 / 4 / 8 |
| adalasso_lasso, CV min | 16 / 2 / 4 | 12 / 7 / 3 | 11 / 4 / 7 | 10 / 2 / 10 |
| uniLasso, CV min | 18 / 2 / 2 | 17 / 4 / 1 | 11 / 5 / 6 | 10 / 9 / 3 |

Datasets where theory max 1-SE is higher than lasso CV min: Computers, pension401k, winequality_red

**Table 4.3. Theory signs with max weights at 1-SE against lasso at its CV minimum, per dataset**: mean held-out error difference as a percentage of lasso's error (paired SE over splits); for binary outcomes also the test deviance difference

| Dataset | Error | Splits | Error difference, % of lasso (paired SE) | Deviance difference, % of lasso (paired SE) |
|---|---:|---:|---:|---:|
| prostate | MSE | 100 | -1.682% (0.755%) L |  |
| ceosal2 | MSE | 100 | -1.320% (0.496%) L |  |
| Journals | MSE | 100 | -1.027% (0.184%) L |  |
| BostonHousing2 | MSE | 100 | -0.749% (0.164%) L |  |
| Auto | MSE | 100 | -0.565% (0.279%) L |  |
| equity_premium_macro | MSE | 100 | -0.270% (0.274%) W |  |
| CASchools | MSE | 100 | -0.246% (0.157%) L |  |
| bwght | MSE | 100 | -0.203% (0.045%) L |  |
| smoke | MSE | 100 | -0.162% (0.035%) L |  |
| CPS1985 | MSE | 100 | -0.074% (0.132%) W |  |
| HousePrices | MSE | 100 | -0.029% (0.028%) L |  |
| Cigar | MSE | 100 | -0.000% (0.003%) W |  |
| Computers | MSE | 100 | +0.002% (0.001%) H |  |
| winequality_red | MSE | 100 | +0.137% (0.065%) H |  |
| equity_premium_macro_tech | MSE | 100 | +0.193% (0.208%) W |  |
| GrowthData | MSE | 100 | +1.518% (2.617%) W |  |
| pension401k | MSE | 100 | +1.977% (0.059%) H |  |
| mroz | misclassification | 100 | -2.272% (0.343%) L | -1.085% (0.106%) L |
| CreditCard | misclassification | 100 | -0.747% (0.242%) L | -0.093% (0.085%) L |
| Pima | misclassification | 100 | -0.701% (0.293%) L | -0.427% (0.096%) L |
| HMDA | misclassification | 100 | -0.622% (0.193%) L | +0.171% (0.100%) H |
| SwissLabor | misclassification | 100 | -0.233% (0.076%) L | -0.099% (0.038%) L |

**Mean violations per split at 1-SE, datasets with any violation**

| id | adalasso_lasso 1se | adalasso_uni 1se | lasso 1se | suni2D_sign 1se | suni2D_sign_max 1se | suni2D_zeta_tau 1se | uniLasso 1se |
|---|---:|---:|---:|---:|---:|---:|---:|
| CPS1985 | 0 | 0 | 0 | 0 | 0 | 0.01 | 0 |
| equity_premium_macro | 0 | 0 | 0 | 0 | 0 | 0.31 | 0 |
| equity_premium_macro_tech | 0 | 0 | 0 | 0 | 0 | 0.7 | 0 |
| GrowthData | 0.02 | 0.19 | 0.16 | 0.16 | 0.09 | 0.59 | 0.33 |
| HMDA | 0 | 0 | 0 | 0 | 0 | 0.01 | 0 |
| prostate | 0.07 | 0.07 | 0.04 | 0 | 0 | 0.04 | 0 |
| smoke | 0 | 0 | 0 | 0 | 0 | 0.32 | 0 |
| SwissLabor | 0 | 0.08 | 0.08 | 0 | 0 | 0.26 | 0.03 |

**Table 4.4. Cigar: neighboring-state price (prior +) over 100 splits**

| Fit | Held-out MSE | Neighboring price + / 0 / - | Signed predictors kept (of 3) | Violations |
|---|---:|---:|---:|---:|
| Lasso, CV min | 0.02697 | 100 / 0 / 0 | 3.00 | 0.00 |
| Lasso, 1-SE | 0.02897 | 52 / 48 / 0 | 2.52 | 0.00 |
| adalasso_uni, CV min | 0.02697 | 100 / 0 / 0 | 3.00 | 0.00 |
| adalasso_uni, 1-SE | 0.02867 | 100 / 0 / 0 | 3.00 | 0.00 |
| adalasso_lasso, CV min | 0.02697 | 100 / 0 / 0 | 3.00 | 0.00 |
| adalasso_lasso, 1-SE | 0.02890 | 71 / 29 / 0 | 2.71 | 0.00 |
| uniLasso, CV min | 0.02796 | 0 / 100 / 0 | 2.00 | 0.00 |
| uniLasso, 1-SE | 0.03018 | 0 / 100 / 0 | 2.00 | 0.00 |
| suni2D, no prior, CV min | 0.02697 | 100 / 0 / 0 | 3.00 | 0.00 |
| suni2D, no prior, 1-SE | 0.02796 | 0 / 100 / 0 | 2.00 | 0.00 |
| suni2D, theory signs, marginal weights, CV min | 0.02697 | 100 / 0 / 0 | 3.00 | 0.00 |
| suni2D, theory signs, marginal weights, 1-SE | 0.02697 | 100 / 0 / 0 | 3.00 | 0.00 |
| suni2D, theory signs, max weights, CV min | 0.02697 | 100 / 0 / 0 | 3.00 | 0.00 |
| suni2D, theory signs, max weights, 1-SE | 0.02697 | 100 / 0 / 0 | 3.00 | 0.00 |

Cigar held-out MSE, paired over the 100 splits (% of the reference): theory max 1-SE vs lasso CV min -0.000% (0.003%) W; vs lasso 1-SE -6.906% (0.439%) L. Against theory max 1-SE: uniLasso CV min +3.682% (0.133%) H, uniLasso 1-SE +11.895% (0.462%) H, suni2D no prior 1-SE +3.680% (0.133%) H

# Data-derived priors

Package defaults: lasso, relaxed-lasso and elastic-net priors with prior.anchor = "none"; ridge prior with a standardized first stage and prior.anchor = "max". The first stage is tuned by CV on the replicate's folds and refitted in every training fold.

## Study 1: designed sign conflicts (17 settings, 200 replicates each)

**Table D1. Study 1: each data prior against reference fits** (settings lower / within / higher by one paired SE; GM ratio of mean RPE in brackets)

| Fit | vs suni2D no prior, same rule | vs lasso CV min | same, at 2 SE | vs adalasso_uni CV min | vs adalasso_lasso CV min | vs best baseline CV min (post hoc) | vs true signs 1-SE (oracle) |
|---|---:|---:|---:|---:|---:|---:|---:|
| suni2D, lasso prior, CV min | 9 / 5 / 3 (0.936) | 11 / 0 / 6 (0.882) | 10 / 1 / 6 | 9 / 4 / 4 (0.949) | 16 / 1 / 0 (0.944) | 7 / 4 / 6 (1.006) | 4 / 2 / 11 (1.009) |
| suni2D, lasso prior, 1-SE | 17 / 0 / 0 (0.616) | 11 / 0 / 6 (0.882) | 10 / 1 / 6 | 9 / 4 / 4 (0.949) | 17 / 0 / 0 (0.944) | 7 / 4 / 6 (1.006) | 4 / 2 / 11 (1.009) |
| suni2D, relaxed-lasso prior, CV min | 10 / 6 / 1 (0.933) | 11 / 0 / 6 (0.879) | 10 / 1 / 6 | 10 / 3 / 4 (0.946) | 14 / 1 / 2 (0.941) | 7 / 2 / 8 (1.003) | 4 / 4 / 9 (1.006) |
| suni2D, relaxed-lasso prior, 1-SE | 17 / 0 / 0 (0.615) | 11 / 0 / 6 (0.880) | 10 / 1 / 6 | 10 / 4 / 3 (0.947) | 14 / 3 / 0 (0.942) | 7 / 2 / 8 (1.004) | 4 / 3 / 10 (1.007) |
| suni2D, elastic-net prior, CV min | 9 / 6 / 2 (0.941) | 11 / 0 / 6 (0.887) | 11 / 0 / 6 | 8 / 5 / 4 (0.954) | 17 / 0 / 0 (0.949) | 6 / 5 / 6 (1.011) | 5 / 0 / 12 (1.015) |
| suni2D, elastic-net prior, 1-SE | 17 / 0 / 0 (0.620) | 11 / 0 / 6 (0.887) | 11 / 0 / 6 | 8 / 6 / 3 (0.954) | 17 / 0 / 0 (0.949) | 6 / 5 / 6 (1.011) | 5 / 1 / 11 (1.014) |
| suni2D, ridge prior, CV min | 9 / 5 / 3 (0.989) | 11 / 0 / 6 (0.932) | 10 / 1 / 6 | 6 / 8 / 3 (1.003) | 14 / 0 / 3 (0.997) | 2 / 5 / 10 (1.063) | 1 / 3 / 13 (1.066) |
| suni2D, ridge prior, 1-SE | 17 / 0 / 0 (0.652) | 11 / 0 / 6 (0.932) | 10 / 1 / 6 | 6 / 8 / 3 (1.003) | 14 / 0 / 3 (0.998) | 2 / 5 / 10 (1.063) | 1 / 3 / 13 (1.067) |

**Table D1u. Same, replicates 131-300 only** (replicates 101-130 were used to choose the defaults)

| Fit | vs suni2D no prior, same rule | vs lasso CV min | same, at 2 SE | vs adalasso_uni CV min | vs adalasso_lasso CV min | vs best baseline CV min (post hoc) | vs true signs 1-SE (oracle) |
|---|---:|---:|---:|---:|---:|---:|---:|
| suni2D, lasso prior, CV min | 9 / 5 / 3 (0.936) | 11 / 0 / 6 (0.883) | 10 / 2 / 5 | 9 / 4 / 4 (0.949) | 16 / 1 / 0 (0.943) | 7 / 4 / 6 (1.006) | 4 / 3 / 10 (1.009) |
| suni2D, lasso prior, 1-SE | 17 / 0 / 0 (0.616) | 11 / 0 / 6 (0.882) | 10 / 1 / 6 | 9 / 5 / 3 (0.949) | 17 / 0 / 0 (0.943) | 7 / 4 / 6 (1.006) | 4 / 3 / 10 (1.009) |
| suni2D, relaxed-lasso prior, CV min | 9 / 6 / 2 (0.932) | 11 / 0 / 6 (0.880) | 10 / 1 / 6 | 9 / 5 / 3 (0.946) | 14 / 1 / 2 (0.940) | 6 / 3 / 8 (1.003) | 4 / 3 / 10 (1.006) |
| suni2D, relaxed-lasso prior, 1-SE | 17 / 0 / 0 (0.615) | 10 / 1 / 6 (0.881) | 10 / 1 / 6 | 9 / 5 / 3 (0.947) | 14 / 3 / 0 (0.942) | 6 / 3 / 8 (1.004) | 4 / 3 / 10 (1.007) |
| suni2D, elastic-net prior, CV min | 9 / 6 / 2 (0.940) | 11 / 0 / 6 (0.887) | 11 / 0 / 6 | 9 / 4 / 4 (0.954) | 17 / 0 / 0 (0.948) | 7 / 4 / 6 (1.011) | 5 / 1 / 11 (1.014) |
| suni2D, elastic-net prior, 1-SE | 17 / 0 / 0 (0.619) | 11 / 0 / 6 (0.886) | 11 / 0 / 6 | 9 / 6 / 2 (0.953) | 17 / 0 / 0 (0.948) | 7 / 4 / 6 (1.010) | 5 / 1 / 11 (1.014) |
| suni2D, ridge prior, CV min | 8 / 6 / 3 (0.988) | 11 / 0 / 6 (0.932) | 10 / 1 / 6 | 7 / 6 / 4 (1.002) | 14 / 1 / 2 (0.996) | 2 / 6 / 9 (1.062) | 1 / 3 / 13 (1.065) |
| suni2D, ridge prior, 1-SE | 17 / 0 / 0 (0.651) | 11 / 0 / 6 (0.932) | 10 / 1 / 6 | 7 / 6 / 4 (1.003) | 14 / 1 / 2 (0.996) | 2 / 6 / 9 (1.062) | 1 / 3 / 13 (1.066) |

**Table D2. Study 1: RPE, coefficient error and signal fates** (per-replicate means averaged over the 17 settings, 27.2 signals on average; SSE comparison as in Table D1)

| Fit | RPE | SSE vs lasso CV min | Correct / omitted / reversed | False pos. | Conflict effects correct (of 2) | In best band |
|---|---:|---:|---:|---:|---:|---:|
| Lasso, CV min | 0.207 |  | 22.15 / 5.03 / 0.05 | 16.47 | 1.96 | 84.3% |
| adalasso_uni, CV min | 0.187 | 1 / 1 / 15 (1.131) | 21.62 / 4.91 / 0.70 | 10.02 | 1.93 | 92.7% |
| adalasso_lasso, CV min | 0.188 | 0 / 0 / 17 (1.451) | 18.65 / 8.56 / 0.02 | 5.29 | 1.93 | 96.9% |
| suni2D, no prior, CV min | 0.190 | 1 / 1 / 15 (1.127) | 21.58 / 5.02 / 0.63 | 9.87 | 1.93 | 92.9% |
| suni2D, no prior, 1-SE | 0.285 | 0 / 0 / 17 (1.288) | 20.56 / 6.59 / 0.08 | 7.51 | 1.65 | 35.4% |
| suni2D, true signs, 1-SE | 0.177 | 11 / 6 / 0 (0.961) | 21.89 / 5.34 / 0.00 | 9.37 | 1.95 | 95.5% |
| suni2D, lasso prior, CV min | 0.177 | 1 / 0 / 16 (1.282) | 20.13 / 6.99 / 0.12 | 6.40 | 1.95 | 98.7% |
| suni2D, lasso prior, 1-SE | 0.177 | 1 / 0 / 16 (1.253) | 20.07 / 7.14 / 0.02 | 6.13 | 1.93 | 97.7% |
| suni2D, relaxed-lasso prior, CV min | 0.175 | 1 / 0 / 16 (1.293) | 20.03 / 7.13 / 0.07 | 6.11 | 1.97 | 98.5% |
| suni2D, relaxed-lasso prior, 1-SE | 0.176 | 1 / 0 / 16 (1.278) | 20.00 / 7.21 / 0.02 | 5.98 | 1.95 | 97.7% |
| suni2D, elastic-net prior, CV min | 0.178 | 0 / 1 / 16 (1.297) | 19.91 / 7.21 / 0.11 | 6.42 | 1.95 | 98.8% |
| suni2D, elastic-net prior, 1-SE | 0.178 | 0 / 0 / 17 (1.268) | 19.86 / 7.35 / 0.02 | 6.15 | 1.93 | 97.9% |
| suni2D, ridge prior, CV min | 0.191 | 0 / 0 / 17 (1.290) | 19.68 / 7.51 / 0.04 | 7.09 | 1.93 | 93.8% |
| suni2D, ridge prior, 1-SE | 0.191 | 0 / 0 / 17 (1.291) | 19.68 / 7.52 / 0.04 | 7.09 | 1.93 | 93.8% |

**Table D2a. Study 1, every setting: mean RPE at the CV minimum** (class of the lasso prior against lasso CV min and against suni2D without a prior, by one paired SE)

| Setting | Lasso, CV min | adalasso_uni, CV min | adalasso_lasso, CV min | suni2D, no prior, CV min | suni2D, true signs, 1-SE | suni2D, lasso prior, CV min | suni2D, relaxed-lasso prior, CV min | suni2D, elastic-net prior, CV min | suni2D, ridge prior, CV min | Lasso prior vs lasso CV min | Lasso prior vs no prior |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| mixS_snr1 | 0.168 | 0.157 | 0.182 | 0.161 | 0.157 | 0.175 | 0.165 | 0.175 | 0.176 | H | H |
| mixS_snr2 | 0.177 | 0.161 | 0.169 | 0.161 | 0.152 | 0.158 | 0.155 | 0.158 | 0.163 | L | W |
| mixS_snr5 | 0.189 | 0.163 | 0.166 | 0.163 | 0.150 | 0.149 | 0.151 | 0.154 | 0.161 | L | L |
| mixS_snr10 | 0.204 | 0.170 | 0.188 | 0.170 | 0.158 | 0.169 | 0.174 | 0.170 | 0.177 | L | W |
| mixS_snr20 | 0.219 | 0.189 | 0.211 | 0.194 | 0.173 | 0.198 | 0.205 | 0.198 | 0.197 | L | W |
| mixS_snr5_n100 | 0.461 | 0.417 | 0.430 | 0.424 | 0.385 | 0.402 | 0.386 | 0.407 | 0.420 | L | L |
| mixS_snr5_p100 | 0.287 | 0.223 | 0.193 | 0.223 | 0.222 | 0.164 | 0.168 | 0.168 | 0.213 | L | L |
| mixS_snr5_p200 | 0.409 | 0.305 | 0.263 | 0.307 | 0.309 | 0.230 | 0.218 | 0.235 | 0.398 | L | L |
| mixN_snr2 | 0.174 | 0.152 | 0.147 | 0.156 | 0.149 | 0.141 | 0.141 | 0.142 | 0.149 | L | L |
| mixN_snr5 | 0.187 | 0.149 | 0.147 | 0.150 | 0.144 | 0.139 | 0.141 | 0.141 | 0.146 | L | L |
| mixN_snr10 | 0.198 | 0.156 | 0.163 | 0.157 | 0.148 | 0.154 | 0.155 | 0.155 | 0.159 | L | W |
| mixD_snr2 | 0.102 | 0.109 | 0.116 | 0.111 | 0.105 | 0.115 | 0.112 | 0.115 | 0.110 | H | H |
| mixD_snr5 | 0.114 | 0.134 | 0.127 | 0.134 | 0.116 | 0.127 | 0.128 | 0.126 | 0.123 | H | L |
| mixD_snr10 | 0.119 | 0.137 | 0.126 | 0.137 | 0.118 | 0.125 | 0.127 | 0.124 | 0.122 | H | L |
| mixD_snr20 | 0.123 | 0.137 | 0.125 | 0.144 | 0.125 | 0.123 | 0.126 | 0.120 | 0.121 | L | L |
| mixD_snr5_n200 | 0.287 | 0.308 | 0.324 | 0.314 | 0.287 | 0.317 | 0.311 | 0.317 | 0.303 | H | W |
| mixD_E98_snr5 | 0.106 | 0.119 | 0.123 | 0.120 | 0.109 | 0.122 | 0.120 | 0.120 | 0.115 | H | H |

**Table D3. Study 1: signs of the full-data first-stage coefficients** (per replicate, averaged over settings). A zero first-stage coefficient falls back to the univariate slope, whose sign is wrong for a conflict effect.

| First stage | Signals: right / zero / wrong sign | Conflict effects (of 2): right / zero / wrong | Nulls with a nonzero coefficient |
|---|---:|---:|---:|
| lasso prior | 22.11 / 5.07 / 0.05 | 1.96 / 0.04 / 0.00 | 16.55 |
| relaxed-lasso prior | 21.75 / 5.07 / 0.41 | 1.96 / 0.04 / 0.00 | 16.55 |
| elastic-net prior | 23.02 / 4.16 / 0.06 | 1.96 / 0.04 / 0.00 | 17.42 |
| ridge prior | 26.43 / 0.00 / 0.81 | 1.99 / 0.00 / 0.01 | 38.06 |

## Study 2: actual predictor rows, realistic noise (100 replicates per design)

**Table D4. Study 2, realistic noise: each data prior against reference fits** (designs lower / within / higher; GM error ratio)

| Outcome | Fit | vs suni2D no prior, same rule | vs lasso CV min | same, at 2 SE | vs best baseline CV min (post hoc) | vs theory signs, max weights, 1-SE |
|---|---:|---:|---:|---:|---:|---:|
| Gaussian (51 designs) | suni2D, lasso prior, CV min | 14 / 17 / 20 (1.009) | 3 / 14 / 34 (1.045) | 1 / 21 / 29 | 0 / 8 / 43 (1.087) | 10 / 6 / 35 (0.995) |
| Gaussian (51 designs) | suni2D, lasso prior, 1-SE | 23 / 7 / 21 (0.755) | 5 / 13 / 33 (1.032) | 2 / 23 / 26 | 0 / 9 / 42 (1.072) | 10 / 7 / 34 (0.982) |
| Gaussian (51 designs) | suni2D, relaxed-lasso prior, CV min | 17 / 14 / 20 (1.005) | 3 / 14 / 34 (1.042) | 1 / 21 / 29 | 1 / 5 / 45 (1.082) | 10 / 5 / 36 (0.991) |
| Gaussian (51 designs) | suni2D, relaxed-lasso prior, 1-SE | 23 / 9 / 19 (0.752) | 6 / 15 / 30 (1.028) | 1 / 23 / 27 | 1 / 9 / 41 (1.069) | 11 / 6 / 34 (0.979) |
| Gaussian (51 designs) | suni2D, elastic-net prior, CV min | 13 / 15 / 23 (1.011) | 4 / 9 / 38 (1.048) | 1 / 21 / 29 | 0 / 6 / 45 (1.089) | 9 / 7 / 35 (0.998) |
| Gaussian (51 designs) | suni2D, elastic-net prior, 1-SE | 23 / 7 / 21 (0.757) | 5 / 11 / 35 (1.035) | 4 / 18 / 29 | 0 / 7 / 44 (1.076) | 11 / 6 / 34 (0.985) |
| Gaussian (51 designs) | suni2D, ridge prior, CV min | 14 / 14 / 23 (1.007) | 5 / 7 / 39 (1.044) | 4 / 16 / 31 | 2 / 3 / 46 (1.085) | 12 / 3 / 36 (0.994) |
| Gaussian (51 designs) | suni2D, ridge prior, 1-SE | 21 / 5 / 25 (0.764) | 4 / 7 / 40 (1.045) | 3 / 19 / 29 | 1 / 3 / 47 (1.086) | 12 / 3 / 36 (0.994) |
| Gaussian (51 designs) | suni2D, theory signs with lasso magnitudes, CV min | 21 / 10 / 20 (0.991) | 8 / 12 / 31 (1.028) | 4 / 22 / 25 | 3 / 7 / 41 (1.068) | 10 / 7 / 34 (0.978) |
| Gaussian (51 designs) | suni2D, theory signs with lasso magnitudes, 1-SE | 24 / 14 / 13 (0.732) | 14 / 11 / 26 (1.001) | 11 / 23 / 17 | 8 / 11 / 32 (1.040) | 12 / 12 / 27 (0.953) |
| Binary (15 designs) | suni2D, lasso prior, CV min | 1 / 7 / 7 (1.040) | 1 / 1 / 13 (1.115) | 1 / 2 / 12 | 0 / 1 / 14 (1.137) | 0 / 0 / 15 (1.187) |
| Binary (15 designs) | suni2D, lasso prior, 1-SE | 5 / 5 / 5 (0.915) | 1 / 1 / 13 (1.113) | 1 / 1 / 13 | 0 / 1 / 14 (1.136) | 0 / 0 / 15 (1.186) |
| Binary (15 designs) | suni2D, relaxed-lasso prior, CV min | 1 / 8 / 6 (1.042) | 1 / 1 / 13 (1.116) | 0 / 4 / 11 | 0 / 1 / 14 (1.139) | 0 / 0 / 15 (1.189) |
| Binary (15 designs) | suni2D, relaxed-lasso prior, 1-SE | 6 / 4 / 5 (0.916) | 1 / 1 / 13 (1.115) | 0 / 3 / 12 | 0 / 1 / 14 (1.137) | 0 / 0 / 15 (1.187) |
| Binary (15 designs) | suni2D, elastic-net prior, CV min | 2 / 6 / 7 (1.051) | 1 / 1 / 13 (1.126) | 1 / 3 / 11 | 0 / 1 / 14 (1.149) | 0 / 0 / 15 (1.200) |
| Binary (15 designs) | suni2D, elastic-net prior, 1-SE | 5 / 5 / 5 (0.925) | 1 / 1 / 13 (1.126) | 1 / 3 / 11 | 0 / 1 / 14 (1.148) | 0 / 0 / 15 (1.199) |
| Binary (15 designs) | suni2D, ridge prior, CV min | 1 / 8 / 6 (1.032) | 0 / 2 / 13 (1.106) | 0 / 6 / 9 | 0 / 1 / 14 (1.128) | 0 / 0 / 15 (1.178) |
| Binary (15 designs) | suni2D, ridge prior, 1-SE | 6 / 5 / 4 (0.909) | 0 / 1 / 14 (1.106) | 0 / 6 / 9 | 0 / 1 / 14 (1.128) | 0 / 0 / 15 (1.178) |
| Binary (15 designs) | suni2D, theory signs with lasso magnitudes, CV min | 4 / 7 / 4 (1.006) | 2 / 3 / 10 (1.078) | 1 / 4 / 10 | 0 / 3 / 12 (1.100) | 0 / 0 / 15 (1.148) |
| Binary (15 designs) | suni2D, theory signs with lasso magnitudes, 1-SE | 6 / 6 / 3 (0.863) | 2 / 5 / 8 (1.050) | 2 / 7 / 6 | 0 / 6 / 9 (1.071) | 0 / 0 / 15 (1.118) |

**Table D4u. Same, replicates 31-100 only** (replicates 1-30 of the realistic designs were used to choose the defaults)

| Outcome | Fit | vs suni2D no prior, same rule | vs lasso CV min | same, at 2 SE | vs best baseline CV min (post hoc) | vs theory signs, max weights, 1-SE |
|---|---:|---:|---:|---:|---:|---:|
| Gaussian (51 designs) | suni2D, lasso prior, CV min | 12 / 20 / 19 (1.007) | 3 / 16 / 32 (1.043) | 1 / 24 / 26 | 0 / 9 / 42 (1.087) | 9 / 5 / 37 (0.999) |
| Gaussian (51 designs) | suni2D, lasso prior, 1-SE | 23 / 10 / 18 (0.753) | 5 / 17 / 29 (1.028) | 1 / 28 / 22 | 0 / 13 / 38 (1.071) | 10 / 7 / 34 (0.984) |
| Gaussian (51 designs) | suni2D, relaxed-lasso prior, CV min | 11 / 22 / 18 (1.004) | 4 / 14 / 33 (1.040) | 1 / 25 / 25 | 1 / 6 / 44 (1.084) | 10 / 3 / 38 (0.995) |
| Gaussian (51 designs) | suni2D, relaxed-lasso prior, 1-SE | 21 / 12 / 18 (0.751) | 6 / 17 / 28 (1.025) | 1 / 27 / 23 | 1 / 13 / 37 (1.068) | 10 / 8 / 33 (0.981) |
| Gaussian (51 designs) | suni2D, elastic-net prior, CV min | 12 / 18 / 21 (1.008) | 5 / 12 / 34 (1.045) | 1 / 24 / 26 | 0 / 7 / 44 (1.088) | 10 / 5 / 36 (1.000) |
| Gaussian (51 designs) | suni2D, elastic-net prior, 1-SE | 23 / 10 / 18 (0.755) | 6 / 14 / 31 (1.030) | 2 / 25 / 24 | 0 / 12 / 39 (1.073) | 10 / 8 / 33 (0.986) |
| Gaussian (51 designs) | suni2D, ridge prior, CV min | 12 / 20 / 19 (1.004) | 4 / 11 / 36 (1.040) | 4 / 20 / 27 | 1 / 4 / 46 (1.084) | 11 / 3 / 37 (0.996) |
| Gaussian (51 designs) | suni2D, ridge prior, 1-SE | 21 / 8 / 22 (0.763) | 3 / 12 / 36 (1.041) | 3 / 22 / 26 | 0 / 5 / 46 (1.084) | 11 / 3 / 37 (0.996) |
| Gaussian (51 designs) | suni2D, theory signs with lasso magnitudes, CV min | 19 / 16 / 16 (0.988) | 9 / 14 / 28 (1.023) | 3 / 25 / 23 | 3 / 9 / 39 (1.066) | 9 / 8 / 34 (0.979) |
| Gaussian (51 designs) | suni2D, theory signs with lasso magnitudes, 1-SE | 25 / 11 / 15 (0.730) | 14 / 14 / 23 (0.996) | 7 / 30 / 14 | 7 / 14 / 30 (1.037) | 12 / 12 / 27 (0.953) |
| Binary (15 designs) | suni2D, lasso prior, CV min | 2 / 7 / 6 (1.037) | 0 / 3 / 12 (1.116) | 0 / 3 / 12 | 0 / 2 / 13 (1.140) | 0 / 0 / 15 (1.187) |
| Binary (15 designs) | suni2D, lasso prior, 1-SE | 6 / 4 / 5 (0.908) | 0 / 2 / 13 (1.116) | 0 / 4 / 11 | 0 / 1 / 14 (1.140) | 0 / 0 / 15 (1.187) |
| Binary (15 designs) | suni2D, relaxed-lasso prior, CV min | 2 / 7 / 6 (1.041) | 0 / 2 / 13 (1.120) | 0 / 5 / 10 | 0 / 2 / 13 (1.144) | 0 / 0 / 15 (1.191) |
| Binary (15 designs) | suni2D, relaxed-lasso prior, 1-SE | 6 / 4 / 5 (0.910) | 0 / 1 / 14 (1.119) | 0 / 5 / 10 | 0 / 1 / 14 (1.142) | 0 / 0 / 15 (1.190) |
| Binary (15 designs) | suni2D, elastic-net prior, CV min | 3 / 5 / 7 (1.049) | 1 / 2 / 12 (1.129) | 0 / 4 / 11 | 0 / 1 / 14 (1.152) | 0 / 0 / 15 (1.200) |
| Binary (15 designs) | suni2D, elastic-net prior, 1-SE | 5 / 6 / 4 (0.918) | 1 / 2 / 12 (1.128) | 0 / 4 / 11 | 0 / 1 / 14 (1.152) | 0 / 0 / 15 (1.199) |
| Binary (15 designs) | suni2D, ridge prior, CV min | 1 / 8 / 6 (1.031) | 0 / 0 / 15 (1.110) | 0 / 5 / 10 | 0 / 1 / 14 (1.133) | 0 / 0 / 15 (1.180) |
| Binary (15 designs) | suni2D, ridge prior, 1-SE | 6 / 5 / 4 (0.903) | 0 / 0 / 15 (1.110) | 0 / 5 / 10 | 0 / 1 / 14 (1.133) | 0 / 0 / 15 (1.180) |
| Binary (15 designs) | suni2D, theory signs with lasso magnitudes, CV min | 5 / 5 / 5 (1.006) | 1 / 3 / 11 (1.082) | 0 / 6 / 9 | 0 / 2 / 13 (1.105) | 0 / 0 / 15 (1.151) |
| Binary (15 designs) | suni2D, theory signs with lasso magnitudes, 1-SE | 8 / 4 / 3 (0.856) | 1 / 7 / 7 (1.052) | 1 / 8 / 6 | 0 / 7 / 8 (1.074) | 0 / 2 / 13 (1.119) |

**Table D5. Study 2, realistic noise: signal fates and coefficient error** (per-replicate means averaged over designs; std. SSE as the GM over designs of its ratio to lasso CV min)

| Outcome | Fit | Correct | Omitted | Reversed | False pos. | Theory-sign violations | Std. SSE / lasso CV min (GM) | In best band |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Gaussian (51 designs) | Lasso, CV min | 6.45 | 4.56 | 0.47 | 0.45 | 0.408 | 1.00 | 99.9% |
| Gaussian (51 designs) | adalasso_lasso, CV min | 5.51 | 5.76 | 0.21 | 0.19 | 0.196 | 1.08 | 99.1% |
| Gaussian (51 designs) | suni2D, no prior, CV min | 6.26 | 4.77 | 0.44 | 0.32 | 0.372 | 1.04 | 99.8% |
| Gaussian (51 designs) | suni2D, no prior, 1-SE | 5.70 | 5.47 | 0.30 | 0.24 | 0.169 | 1.49 | 94.2% |
| Gaussian (51 designs) | suni2D, theory signs, max weights, CV min | 6.36 | 4.74 | 0.37 | 0.36 | 0.292 | 1.01 | 99.9% |
| Gaussian (51 designs) | suni2D, theory signs, max weights, 1-SE | 6.05 | 5.16 | 0.26 | 0.29 | 0.023 | 1.03 | 98.0% |
| Gaussian (51 designs) | suni2D, lasso prior, CV min | 6.10 | 4.99 | 0.39 | 0.34 | 0.369 | 1.08 | 99.8% |
| Gaussian (51 designs) | suni2D, lasso prior, 1-SE | 6.01 | 5.13 | 0.33 | 0.30 | 0.301 | 1.05 | 99.5% |
| Gaussian (51 designs) | suni2D, relaxed-lasso prior, CV min | 6.09 | 4.99 | 0.39 | 0.33 | 0.370 | 1.08 | 99.8% |
| Gaussian (51 designs) | suni2D, relaxed-lasso prior, 1-SE | 6.01 | 5.13 | 0.33 | 0.30 | 0.307 | 1.05 | 99.5% |
| Gaussian (51 designs) | suni2D, elastic-net prior, CV min | 6.11 | 4.97 | 0.39 | 0.35 | 0.364 | 1.09 | 99.8% |
| Gaussian (51 designs) | suni2D, elastic-net prior, 1-SE | 6.01 | 5.14 | 0.32 | 0.31 | 0.282 | 1.05 | 99.5% |
| Gaussian (51 designs) | suni2D, ridge prior, CV min | 5.99 | 5.15 | 0.32 | 0.27 | 0.318 | 1.07 | 99.7% |
| Gaussian (51 designs) | suni2D, ridge prior, 1-SE | 5.98 | 5.18 | 0.31 | 0.26 | 0.308 | 1.06 | 99.7% |
| Gaussian (51 designs) | suni2D, theory signs with lasso magnitudes, CV min | 6.16 | 4.96 | 0.35 | 0.34 | 0.204 | 1.05 | 99.9% |
| Gaussian (51 designs) | suni2D, theory signs with lasso magnitudes, 1-SE | 5.99 | 5.22 | 0.26 | 0.29 | 0.003 | 0.98 | 99.5% |
| Binary (15 designs) | Lasso, CV min | 7.09 | 0.88 | 0.36 | 0.76 | 0.305 | 1.00 | 100.0% |
| Binary (15 designs) | adalasso_lasso, CV min | 6.13 | 2.07 | 0.14 | 0.34 | 0.149 | 1.20 | 100.0% |
| Binary (15 designs) | suni2D, no prior, CV min | 6.72 | 1.34 | 0.28 | 0.58 | 0.244 | 1.15 | 99.9% |
| Binary (15 designs) | suni2D, no prior, 1-SE | 6.20 | 1.88 | 0.25 | 0.49 | 0.206 | 1.51 | 95.9% |
| Binary (15 designs) | suni2D, theory signs, max weights, CV min | 6.73 | 1.45 | 0.16 | 0.40 | 0.101 | 0.99 | 100.0% |
| Binary (15 designs) | suni2D, theory signs, max weights, 1-SE | 6.68 | 1.53 | 0.12 | 0.33 | 0.000 | 0.91 | 99.9% |
| Binary (15 designs) | suni2D, lasso prior, CV min | 6.47 | 1.62 | 0.24 | 0.46 | 0.225 | 1.18 | 100.0% |
| Binary (15 designs) | suni2D, lasso prior, 1-SE | 6.46 | 1.64 | 0.23 | 0.45 | 0.205 | 1.18 | 100.0% |
| Binary (15 designs) | suni2D, relaxed-lasso prior, CV min | 6.45 | 1.65 | 0.24 | 0.44 | 0.224 | 1.20 | 100.0% |
| Binary (15 designs) | suni2D, relaxed-lasso prior, 1-SE | 6.44 | 1.67 | 0.23 | 0.44 | 0.204 | 1.19 | 100.0% |
| Binary (15 designs) | suni2D, elastic-net prior, CV min | 6.49 | 1.60 | 0.24 | 0.48 | 0.257 | 1.18 | 100.0% |
| Binary (15 designs) | suni2D, elastic-net prior, 1-SE | 6.48 | 1.61 | 0.24 | 0.47 | 0.238 | 1.18 | 100.0% |
| Binary (15 designs) | suni2D, ridge prior, CV min | 6.39 | 1.74 | 0.21 | 0.44 | 0.216 | 1.17 | 100.0% |
| Binary (15 designs) | suni2D, ridge prior, 1-SE | 6.39 | 1.74 | 0.20 | 0.44 | 0.215 | 1.17 | 99.9% |
| Binary (15 designs) | suni2D, theory signs with lasso magnitudes, CV min | 6.51 | 1.64 | 0.19 | 0.40 | 0.077 | 1.13 | 100.0% |
| Binary (15 designs) | suni2D, theory signs with lasso magnitudes, 1-SE | 6.50 | 1.66 | 0.17 | 0.36 | 0.000 | 1.03 | 99.9% |

Lowest mean error among all practical fits (baselines, suni2D without a prior, with theory signs, with data priors), gaussian real noise (51 designs): a baseline 16, suni2D with theory signs 34, suni2D without a prior 1; by fit: adalasso_lasso 1se 2, adalasso_lasso min 4, lasso 1se 1, lasso min 8, suni2D_sign 1se 4, suni2D_sign_max 1se 18, suni2D_sign_max min 1, suni2D_sign_sp 1se 6, suni2D_theory_lasso 1se 5, suni2D_zeta_tau min 1, uniLasso 1se 1

Lowest mean error among all practical fits (baselines, suni2D without a prior, with theory signs, with data priors), binomial real noise (15 designs): a baseline 3, suni2D with theory signs 12; by fit: lasso min 3, suni2D_sign 1se 1, suni2D_sign_max 1se 5, suni2D_sign_max min 1, suni2D_sign_sp 1se 5

## Study 2: actual predictor rows, strong noise (100 replicates per design)

**Table D4s. Study 2, strong noise: each data prior against reference fits** (designs lower / within / higher; GM error ratio)

| Outcome | Fit | vs suni2D no prior, same rule | vs lasso CV min | same, at 2 SE | vs best baseline CV min (post hoc) | vs theory signs, max weights, 1-SE |
|---|---:|---:|---:|---:|---:|---:|
| Gaussian (51 designs) | suni2D, lasso prior, CV min | 14 / 18 / 19 (0.969) | 7 / 16 / 28 (1.030) | 6 / 24 / 21 | 0 / 7 / 44 (1.083) | 18 / 11 / 22 (0.887) |
| Gaussian (51 designs) | suni2D, lasso prior, 1-SE | 31 / 6 / 14 (0.625) | 8 / 15 / 28 (1.031) | 6 / 27 / 18 | 0 / 6 / 45 (1.084) | 20 / 9 / 22 (0.888) |
| Gaussian (51 designs) | suni2D, relaxed-lasso prior, CV min | 13 / 18 / 20 (0.960) | 7 / 16 / 28 (1.020) | 5 / 31 / 15 | 0 / 9 / 42 (1.073) | 22 / 9 / 20 (0.878) |
| Gaussian (51 designs) | suni2D, relaxed-lasso prior, 1-SE | 31 / 4 / 16 (0.619) | 8 / 16 / 27 (1.022) | 5 / 31 / 15 | 0 / 8 / 43 (1.075) | 19 / 10 / 22 (0.880) |
| Gaussian (51 designs) | suni2D, elastic-net prior, CV min | 13 / 18 / 20 (0.985) | 8 / 11 / 32 (1.046) | 6 / 22 / 23 | 0 / 6 / 45 (1.101) | 18 / 10 / 23 (0.901) |
| Gaussian (51 designs) | suni2D, elastic-net prior, 1-SE | 32 / 5 / 14 (0.635) | 8 / 11 / 32 (1.047) | 7 / 23 / 21 | 0 / 6 / 45 (1.102) | 20 / 9 / 22 (0.902) |
| Gaussian (51 designs) | suni2D, ridge prior, CV min | 13 / 16 / 22 (0.958) | 7 / 11 / 33 (1.018) | 4 / 24 / 23 | 0 / 1 / 50 (1.071) | 20 / 9 / 22 (0.877) |
| Gaussian (51 designs) | suni2D, ridge prior, 1-SE | 30 / 4 / 17 (0.617) | 7 / 11 / 33 (1.018) | 4 / 24 / 23 | 0 / 1 / 50 (1.071) | 20 / 9 / 22 (0.877) |
| Gaussian (51 designs) | suni2D, theory signs with lasso magnitudes, CV min | 11 / 22 / 18 (0.966) | 7 / 19 / 25 (1.027) | 5 / 30 / 16 | 0 / 6 / 45 (1.080) | 18 / 10 / 23 (0.884) |
| Gaussian (51 designs) | suni2D, theory signs with lasso magnitudes, 1-SE | 28 / 8 / 15 (0.650) | 10 / 17 / 24 (1.073) | 7 / 26 / 18 | 1 / 7 / 43 (1.128) | 16 / 12 / 23 (0.924) |
| Binary (15 designs) | suni2D, lasso prior, CV min | 3 / 3 / 9 (1.031) | 1 / 4 / 10 (1.050) | 1 / 4 / 10 | 0 / 0 / 15 (1.096) | 0 / 3 / 12 (1.128) |
| Binary (15 designs) | suni2D, lasso prior, 1-SE | 7 / 3 / 5 (0.814) | 1 / 4 / 10 (1.050) | 1 / 4 / 10 | 0 / 0 / 15 (1.096) | 0 / 3 / 12 (1.128) |
| Binary (15 designs) | suni2D, relaxed-lasso prior, CV min | 3 / 5 / 7 (1.026) | 2 / 3 / 10 (1.045) | 1 / 4 / 10 | 0 / 0 / 15 (1.090) | 0 / 3 / 12 (1.122) |
| Binary (15 designs) | suni2D, relaxed-lasso prior, 1-SE | 7 / 3 / 5 (0.810) | 2 / 3 / 10 (1.045) | 1 / 4 / 10 | 0 / 0 / 15 (1.090) | 0 / 3 / 12 (1.122) |
| Binary (15 designs) | suni2D, elastic-net prior, CV min | 3 / 5 / 7 (1.049) | 1 / 4 / 10 (1.069) | 1 / 4 / 10 | 0 / 0 / 15 (1.116) | 0 / 3 / 12 (1.149) |
| Binary (15 designs) | suni2D, elastic-net prior, 1-SE | 7 / 3 / 5 (0.829) | 2 / 3 / 10 (1.068) | 1 / 4 / 10 | 0 / 0 / 15 (1.115) | 0 / 3 / 12 (1.148) |
| Binary (15 designs) | suni2D, ridge prior, CV min | 3 / 3 / 9 (1.016) | 2 / 2 / 11 (1.035) | 2 / 3 / 10 | 1 / 0 / 14 (1.080) | 0 / 4 / 11 (1.112) |
| Binary (15 designs) | suni2D, ridge prior, 1-SE | 8 / 3 / 4 (0.803) | 2 / 2 / 11 (1.035) | 2 / 3 / 10 | 1 / 0 / 14 (1.080) | 0 / 4 / 11 (1.112) |
| Binary (15 designs) | suni2D, theory signs with lasso magnitudes, CV min | 5 / 3 / 7 (1.007) | 3 / 2 / 10 (1.026) | 2 / 6 / 7 | 0 / 2 / 13 (1.070) | 0 / 4 / 11 (1.102) |
| Binary (15 designs) | suni2D, theory signs with lasso magnitudes, 1-SE | 9 / 3 / 3 (0.778) | 3 / 3 / 9 (1.003) | 3 / 6 / 6 | 1 / 2 / 12 (1.047) | 0 / 5 / 10 (1.077) |

**Table D5s. Study 2, strong noise: signal fates and coefficient error** (per-replicate means averaged over designs; std. SSE as the GM over designs of its ratio to lasso CV min)

| Outcome | Fit | Correct | Omitted | Reversed | False pos. | Theory-sign violations | Std. SSE / lasso CV min (GM) | In best band |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Gaussian (51 designs) | Lasso, CV min | 7.74 | 3.35 | 0.39 | 0.52 | 0.605 | 1.00 | 99.8% |
| Gaussian (51 designs) | adalasso_lasso, CV min | 6.92 | 4.38 | 0.17 | 0.18 | 0.396 | 1.05 | 98.2% |
| Gaussian (51 designs) | suni2D, no prior, CV min | 7.55 | 3.57 | 0.35 | 0.36 | 0.561 | 1.09 | 99.7% |
| Gaussian (51 designs) | suni2D, no prior, 1-SE | 6.89 | 4.33 | 0.25 | 0.26 | 0.257 | 2.03 | 84.5% |
| Gaussian (51 designs) | suni2D, theory signs, max weights, CV min | 7.62 | 3.51 | 0.35 | 0.43 | 0.543 | 1.05 | 99.8% |
| Gaussian (51 designs) | suni2D, theory signs, max weights, 1-SE | 7.03 | 4.20 | 0.24 | 0.33 | 0.125 | 1.22 | 94.9% |
| Gaussian (51 designs) | suni2D, lasso prior, CV min | 7.36 | 3.81 | 0.30 | 0.37 | 0.538 | 1.08 | 99.7% |
| Gaussian (51 designs) | suni2D, lasso prior, 1-SE | 7.24 | 3.99 | 0.25 | 0.32 | 0.467 | 1.05 | 99.2% |
| Gaussian (51 designs) | suni2D, relaxed-lasso prior, CV min | 7.37 | 3.81 | 0.30 | 0.36 | 0.539 | 1.07 | 99.8% |
| Gaussian (51 designs) | suni2D, relaxed-lasso prior, 1-SE | 7.24 | 3.99 | 0.25 | 0.32 | 0.472 | 1.05 | 99.3% |
| Gaussian (51 designs) | suni2D, elastic-net prior, CV min | 7.39 | 3.76 | 0.32 | 0.39 | 0.552 | 1.09 | 99.5% |
| Gaussian (51 designs) | suni2D, elastic-net prior, 1-SE | 7.22 | 3.99 | 0.26 | 0.34 | 0.443 | 1.07 | 98.6% |
| Gaussian (51 designs) | suni2D, ridge prior, CV min | 7.32 | 3.89 | 0.26 | 0.28 | 0.498 | 1.05 | 99.5% |
| Gaussian (51 designs) | suni2D, ridge prior, 1-SE | 7.32 | 3.90 | 0.25 | 0.28 | 0.493 | 1.04 | 99.4% |
| Gaussian (51 designs) | suni2D, theory signs with lasso magnitudes, CV min | 7.41 | 3.77 | 0.29 | 0.38 | 0.418 | 1.08 | 99.9% |
| Gaussian (51 designs) | suni2D, theory signs with lasso magnitudes, 1-SE | 7.02 | 4.24 | 0.21 | 0.30 | 0.077 | 1.12 | 97.2% |
| Binary (15 designs) | Lasso, CV min | 7.60 | 0.40 | 0.34 | 0.87 | 0.311 | 1.00 | 100.0% |
| Binary (15 designs) | adalasso_lasso, CV min | 6.97 | 1.24 | 0.12 | 0.26 | 0.126 | 1.03 | 100.0% |
| Binary (15 designs) | suni2D, no prior, CV min | 7.29 | 0.80 | 0.24 | 0.50 | 0.211 | 1.06 | 99.8% |
| Binary (15 designs) | suni2D, no prior, 1-SE | 6.83 | 1.31 | 0.19 | 0.42 | 0.155 | 1.77 | 89.9% |
| Binary (15 designs) | suni2D, theory signs, max weights, CV min | 7.15 | 1.01 | 0.17 | 0.38 | 0.111 | 0.93 | 100.0% |
| Binary (15 designs) | suni2D, theory signs, max weights, 1-SE | 7.02 | 1.17 | 0.14 | 0.30 | 0.000 | 0.84 | 100.0% |
| Binary (15 designs) | suni2D, lasso prior, CV min | 7.12 | 1.03 | 0.18 | 0.32 | 0.173 | 1.10 | 100.0% |
| Binary (15 designs) | suni2D, lasso prior, 1-SE | 7.11 | 1.05 | 0.18 | 0.32 | 0.157 | 1.10 | 100.0% |
| Binary (15 designs) | suni2D, relaxed-lasso prior, CV min | 7.11 | 1.04 | 0.18 | 0.31 | 0.165 | 1.08 | 100.0% |
| Binary (15 designs) | suni2D, relaxed-lasso prior, 1-SE | 7.10 | 1.05 | 0.18 | 0.31 | 0.152 | 1.08 | 100.0% |
| Binary (15 designs) | suni2D, elastic-net prior, CV min | 7.21 | 0.91 | 0.21 | 0.39 | 0.227 | 1.12 | 100.0% |
| Binary (15 designs) | suni2D, elastic-net prior, 1-SE | 7.20 | 0.94 | 0.20 | 0.38 | 0.205 | 1.10 | 100.0% |
| Binary (15 designs) | suni2D, ridge prior, CV min | 7.12 | 1.04 | 0.17 | 0.33 | 0.163 | 1.04 | 100.0% |
| Binary (15 designs) | suni2D, ridge prior, 1-SE | 7.12 | 1.05 | 0.17 | 0.33 | 0.162 | 1.04 | 100.0% |
| Binary (15 designs) | suni2D, theory signs with lasso magnitudes, CV min | 7.12 | 1.05 | 0.17 | 0.28 | 0.073 | 1.04 | 100.0% |
| Binary (15 designs) | suni2D, theory signs with lasso magnitudes, 1-SE | 7.09 | 1.08 | 0.16 | 0.24 | 0.000 | 0.94 | 100.0% |

Lowest mean error among all practical fits (baselines, suni2D without a prior, with theory signs, with data priors), gaussian strong noise (51 designs): a baseline 28, suni2D with a data prior 2, suni2D with theory signs 18, suni2D without a prior 3; by fit: adalasso_lasso 1se 1, adalasso_lasso min 7, adalasso_uni min 6, lasso min 10, suni2D_enet 1se 1, suni2D_lasso min 1, suni2D_sign 1se 1, suni2D_sign min 1, suni2D_sign_max 1se 10, suni2D_sign_sp 1se 4, suni2D_sign_sp min 1, suni2D_theory_lasso 1se 1, suni2D_zeta_tau 1se 2, suni2D_zeta_tau min 1, uniLasso min 4

Lowest mean error among all practical fits (baselines, suni2D without a prior, with theory signs, with data priors), binomial strong noise (15 designs): a baseline 3, suni2D with theory signs 12; by fit: adalasso_uni min 1, lasso min 2, suni2D_sign 1se 1, suni2D_sign_max 1se 7, suni2D_sign_max min 2, suni2D_sign_sp min 1, suni2D_theory_lasso 1se 1

Mislabeled signals of the fitted truth (29, realistic noise), true sign / omitted / follows the wrong prior per replicate: theory signs with lasso magnitudes CV min 4.81 / 21.70 / 2.49, 1-SE 0.03 / 26.64 / 2.33; lasso prior CV min 7.56 / 19.11 / 2.33, 1-SE 6.82 / 20.02 / 2.16; theory max weights 1-SE 0.54 / 25.40 / 3.06

## Study 3 designs (no user-supplied signs)

**Table D6. Study 3 designs: RPE at the CV minimum / at the 1-SE choice, and false positives at the CV minimum** (means over 200 replicates)

| Fit | m6 | boston | cps | m1_snr1 |
|---|---:|---:|---:|---:|
| Lasso | 0.641 / 0.766; 51.9 | 0.054 / 0.133; 2.6 | 0.054 / 0.134; 3.3 | 0.342 / 0.455; 15.5 |
| adalasso_uni | 0.466 / 0.607; 24.8 | 0.057 / 0.138; 2.8 | 0.057 / 0.138; 2.7 | 0.294 / 0.412; 7.4 |
| adalasso_lasso | 0.475 / 0.622; 8.6 | 0.054 / 0.125; 1.7 | 0.062 / 0.134; 2.1 | 0.392 / 0.518; 3.8 |
| uniLasso | 0.907 / 0.714; 40.7 | 0.131 / 0.215; 0.6 | 0.055 / 0.145; 1.7 | 0.447 / 0.338; 20.9 |
| suni2D, no prior | 0.465 / 0.599; 24.8 | 0.056 / 0.119; 2.6 | 0.057 / 0.056; 2.6 | 0.305 / 0.304; 8.3 |
| suni2D, lasso prior | 0.467 / 0.537; 32.4 | 0.058 / 0.057; 1.9 | 0.062 / 0.062; 2.8 | 0.403 / 0.402; 11.1 |
| suni2D, relaxed-lasso prior | 0.402 / 0.461; 25.0 | 0.055 / 0.055; 1.9 | 0.060 / 0.060; 2.7 | 0.407 / 0.407; 9.3 |
| suni2D, elastic-net prior | 0.478 / 0.544; 32.9 | 0.064 / 0.063; 2.4 | 0.062 / 0.062; 2.7 | 0.407 / 0.404; 11.3 |
| suni2D, ridge prior | 0.673 / 0.678; 10.9 | 0.055 / 0.055; 1.7 | 0.059 / 0.059; 2.2 | 0.330 / 0.330; 8.4 |
| suni2D, max weights, all signal signs correct (oracle) | 0.179 / 0.179; 9.7 | 0.048 / 0.045; 1.4 | 0.047 / 0.046; 1.0 | 0.225 / 0.223; 5.3 |

**Table D7. Study 3 designs: paired RPE differences of the data priors** (mean, paired MCSE, class)

| Fit | Comparison | m6 | boston | cps | m1_snr1 |
|---|---:|---:|---:|---:|---:|
| lasso prior | CV min - suni2D no prior, CV min | +0.0014 (0.0148) W | +0.0017 (0.0011) H | +0.0048 (0.0014) H | +0.0977 (0.0098) H |
| lasso prior | CV min - adalasso_lasso, CV min | -0.0079 (0.0116) W | +0.0031 (0.0011) H | +0.0004 (0.0009) W | +0.0103 (0.0127) W |
| lasso prior | CV min - lasso, CV min | -0.1740 (0.0121) L | +0.0039 (0.0010) H | +0.0081 (0.0010) H | +0.0608 (0.0114) H |
| lasso prior | 1-SE - suni2D no prior, 1-SE | -0.0629 (0.0147) L | -0.0613 (0.0022) L | +0.0052 (0.0014) H | +0.0976 (0.0097) H |
| relaxed-lasso prior | CV min - suni2D no prior, CV min | -0.0631 (0.0127) L | -0.0011 (0.0010) L | +0.0032 (0.0013) H | +0.1024 (0.0084) H |
| relaxed-lasso prior | CV min - adalasso_lasso, CV min | -0.0724 (0.0100) L | +0.0002 (0.0009) W | -0.0011 (0.0009) L | +0.0151 (0.0121) H |
| relaxed-lasso prior | CV min - lasso, CV min | -0.2385 (0.0091) L | +0.0010 (0.0008) H | +0.0065 (0.0009) H | +0.0655 (0.0103) H |
| relaxed-lasso prior | 1-SE - suni2D no prior, 1-SE | -0.1385 (0.0139) L | -0.0642 (0.0021) L | +0.0037 (0.0013) H | +0.1030 (0.0083) H |
| elastic-net prior | CV min - suni2D no prior, CV min | +0.0124 (0.0151) W | +0.0078 (0.0012) H | +0.0045 (0.0014) H | +0.1018 (0.0094) H |
| elastic-net prior | CV min - adalasso_lasso, CV min | +0.0031 (0.0121) W | +0.0091 (0.0012) H | +0.0002 (0.0009) W | +0.0145 (0.0119) H |
| elastic-net prior | CV min - lasso, CV min | -0.1630 (0.0124) L | +0.0100 (0.0011) H | +0.0078 (0.0010) H | +0.0650 (0.0107) H |
| elastic-net prior | 1-SE - suni2D no prior, 1-SE | -0.0553 (0.0146) L | -0.0554 (0.0023) L | +0.0050 (0.0014) H | +0.1003 (0.0091) H |
| ridge prior | CV min - suni2D no prior, CV min | +0.2074 (0.0106) H | -0.0009 (0.0007) L | +0.0014 (0.0012) H | +0.0246 (0.0075) H |
| ridge prior | CV min - adalasso_lasso, CV min | +0.1981 (0.0135) H | +0.0005 (0.0007) W | -0.0029 (0.0008) L | -0.0627 (0.0106) L |
| ridge prior | CV min - lasso, CV min | +0.0320 (0.0096) H | +0.0013 (0.0007) H | +0.0047 (0.0007) H | -0.0122 (0.0062) L |
| ridge prior | 1-SE - suni2D no prior, 1-SE | +0.0783 (0.0102) H | -0.0638 (0.0021) L | +0.0022 (0.0012) H | +0.0257 (0.0074) H |

**Table D7a. Weights under prior.anchor = "none": Study 1 families and Study 3 designs** (full-data first stage of every replicate). Selected: weight |b_j| sd(x_j) / sd(y). Dropped: the univariate fallback, weight |cor(x_j, y)| with the sign of cor(x_j, y); a larger weight means a smaller penalty. "Above the median": dropped predictors whose weight exceeds the median weight of the selected ones (share: mean over replicates). Correct-sign / wrong-sign: signals whose marginal sign is / is not the true sign. Per-replicate means unless stated. From `data_prior_weights/prior_scale_check.R`.

| Study | Design | First stage | p, signals | Selected (signals among them) | Median weight, selected | Median weight, dropped | Dropped signals, correct / wrong sign | Above the median, share | Above the median: correct-sign signals / wrong-sign signals / nulls |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Study 1 | mixS | lasso prior | 50-200, 23 | 35.1 (16.9) | 0.049 | 0.061 | 6.06 / 0.08 | 61% | 6.05 / 0.08 / 19.9 |
| Study 1 | mixS | relaxed-lasso prior | 50-200, 23 | 35.1 (16.9) | 0.067 | 0.061 | 6.06 / 0.08 | 49% | 6.02 / 0.07 / 11.8 |
| Study 1 | mixS | elastic-net prior | 50-200, 23 | 36.9 (17.8) | 0.047 | 0.058 | 5.14 / 0.08 | 61% | 5.13 / 0.08 / 19.8 |
| Study 1 | mixN | lasso prior | 50, 17 | 30.0 (13.6) | 0.048 | 0.074 | 3.35 / 0.01 | 62% | 3.32 / 0.01 / 8.5 |
| Study 1 | mixN | relaxed-lasso prior | 50, 17 | 30.0 (13.6) | 0.064 | 0.074 | 3.35 / 0.01 | 55% | 3.29 / 0.00 / 7.1 |
| Study 1 | mixN | elastic-net prior | 50, 17 | 31.5 (14.1) | 0.045 | 0.071 | 2.87 / 0.01 | 63% | 2.85 / 0.01 / 8.2 |
| Study 1 | mixD | lasso prior | 60, 38 | 47.8 (33.5) | 0.042 | 0.044 | 4.00 / 0.51 | 53% | 3.69 / 0.18 / 2.5 |
| Study 1 | mixD | relaxed-lasso prior | 60, 38 | 47.8 (33.5) | 0.049 | 0.044 | 4.00 / 0.51 | 46% | 3.63 / 0.11 / 1.8 |
| Study 1 | mixD | elastic-net prior | 60, 38 | 49.8 (34.6) | 0.042 | 0.040 | 2.91 / 0.48 | 49% | 2.62 / 0.18 / 2.2 |
| Study 3 | m6 | lasso prior | 500, 12 | 62.5 (11.0) | 0.020 | 0.044 | 0.02 / 1.00 | 72% | 0.02 / 0.96 / 314.5 |
| Study 3 | m6 | relaxed-lasso prior | 500, 12 | 62.5 (11.0) | 0.055 | 0.044 | 0.02 / 1.00 | 35% | 0.02 / 0.90 / 149.9 |
| Study 3 | m6 | elastic-net prior | 500, 12 | 62.9 (11.0) | 0.020 | 0.043 | 0.01 / 1.00 | 73% | 0.01 / 0.96 / 316.1 |
| Study 3 | boston | lasso prior | 12, 8 | 10.6 (6.8) | 0.106 | 0.499 | 1.24 / 0.00 | 95% | 1.14 / 0.00 / 0.2 |
| Study 3 | boston | relaxed-lasso prior | 12, 8 | 10.6 (6.8) | 0.117 | 0.499 | 1.24 / 0.00 | 94% | 1.10 / 0.00 / 0.2 |
| Study 3 | boston | elastic-net prior | 12, 8 | 10.8 (6.9) | 0.082 | 0.507 | 1.10 / 0.00 | 97% | 1.04 / 0.00 / 0.1 |
| Study 3 | cps | lasso prior | 15, 9 | 10.8 (8.4) | 0.106 | 0.049 | 0.61 / 0.00 | 17% | 0.32 / 0.00 / 0.4 |
| Study 3 | cps | relaxed-lasso prior | 15, 9 | 10.8 (8.4) | 0.132 | 0.049 | 0.61 / 0.00 | 10% | 0.22 / 0.00 / 0.2 |
| Study 3 | cps | elastic-net prior | 15, 9 | 11.0 (8.4) | 0.104 | 0.047 | 0.59 / 0.00 | 16% | 0.30 / 0.00 / 0.4 |
| Study 3 | m1_snr1 | lasso prior | 200, 15 | 24.0 (8.4) | 0.044 | 0.064 | 5.96 / 0.68 | 63% | 5.28 / 0.31 / 104.6 |
| Study 3 | m1_snr1 | relaxed-lasso prior | 200, 15 | 24.0 (8.4) | 0.120 | 0.064 | 5.96 / 0.68 | 22% | 3.83 / 0.05 / 33.0 |
| Study 3 | m1_snr1 | elastic-net prior | 200, 15 | 25.3 (8.5) | 0.044 | 0.064 | 5.86 / 0.67 | 63% | 5.13 / 0.30 / 104.8 |

## Study 4: observed outcomes (22 datasets, 100 splits each)

**Table D8. Study 4: the data priors on observed outcomes** (Gaussian: test MSE; binary: misclassification; comparisons in datasets lower / within / higher by one paired SE across splits)

| Fit | Datasets with no violation on any split | Violations per split | Signed predictors kept | Error / lasso CV min, Gaussian (GM) | Error / lasso CV min, binary (GM) | vs lasso CV min | vs suni2D no prior, same rule | vs theory max weights 1-SE |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Lasso, CV min | 5 | 0.285 | 81% | 1.000 | 1.000 |  |  |  |
| suni2D, no prior, CV min | 6 | 0.269 | 79% | 1.007 | 0.997 | 4 / 8 / 10 |  |  |
| suni2D, no prior, 1-SE | 14 | 0.102 | 70% | 1.014 | 1.001 | 6 / 4 / 12 |  |  |
| suni2D, theory signs, max weights, 1-SE | 21 | 0.004 | 79% | 0.998 | 0.991 | 14 / 5 / 3 |  |  |
| suni2D, lasso prior, CV min | 5 | 0.283 | 77% | 1.009 | 1.000 | 3 / 5 / 14 | 8 / 4 / 10 | 2 / 4 / 16 |
| suni2D, lasso prior, 1-SE | 7 | 0.235 | 76% | 1.006 | 1.000 | 5 / 4 / 13 | 9 / 6 / 7 | 2 / 4 / 16 |
| suni2D, relaxed-lasso prior, CV min | 5 | 0.275 | 76% | 1.008 | 0.999 | 3 / 8 / 11 | 7 / 6 / 9 | 3 / 2 / 17 |
| suni2D, relaxed-lasso prior, 1-SE | 7 | 0.230 | 76% | 1.006 | 0.999 | 5 / 7 / 10 | 9 / 5 / 8 | 3 / 2 / 17 |
| suni2D, elastic-net prior, CV min | 4 | 0.279 | 77% | 1.009 | 1.002 | 3 / 4 / 15 | 7 / 3 / 12 | 1 / 4 / 17 |
| suni2D, elastic-net prior, 1-SE | 6 | 0.223 | 76% | 1.006 | 1.002 | 4 / 4 / 14 | 10 / 3 / 9 | 1 / 5 / 16 |
| suni2D, ridge prior, CV min | 5 | 0.230 | 75% | 1.007 | 0.998 | 2 / 6 / 14 | 6 / 5 / 11 | 2 / 2 / 18 |
| suni2D, ridge prior, 1-SE | 5 | 0.224 | 75% | 1.007 | 0.998 | 2 / 5 / 15 | 8 / 3 / 11 | 2 / 2 / 18 |
| suni2D, theory signs with lasso magnitudes, CV min | 7 | 0.140 | 76% | 1.007 | 0.999 | 4 / 5 / 13 | 8 / 6 / 8 | 2 / 4 / 16 |
| suni2D, theory signs with lasso magnitudes, 1-SE | 21 | 0.008 | 74% | 1.003 | 0.997 | 8 / 4 / 10 | 11 / 7 / 4 | 4 / 5 / 13 |

**Table D8u. Same comparisons, splits 31-100 only** (splits 1-30 were used to choose the defaults)

| Fit | vs lasso CV min | vs suni2D no prior, same rule | vs theory max weights 1-SE |
|---|---:|---:|---:|
| suni2D, no prior, CV min | 7 / 5 / 10 (1.005) |  |  |
| suni2D, no prior, 1-SE | 8 / 3 / 11 (1.011) |  |  |
| suni2D, theory signs, max weights, 1-SE | 14 / 3 / 5 (0.997) |  |  |
| suni2D, lasso prior, CV min | 5 / 4 / 13 (1.007) | 6 / 7 / 9 (1.002) | 1 / 5 / 16 (1.010) |
| suni2D, lasso prior, 1-SE | 5 / 6 / 11 (1.005) | 8 / 7 / 7 (0.994) | 1 / 5 / 16 (1.008) |
| suni2D, relaxed-lasso prior, CV min | 4 / 6 / 12 (1.007) | 7 / 6 / 9 (1.001) | 1 / 4 / 17 (1.009) |
| suni2D, relaxed-lasso prior, 1-SE | 4 / 8 / 10 (1.005) | 9 / 5 / 8 (0.994) | 2 / 4 / 16 (1.008) |
| suni2D, elastic-net prior, CV min | 4 / 5 / 13 (1.007) | 6 / 6 / 10 (1.002) | 1 / 4 / 17 (1.010) |
| suni2D, elastic-net prior, 1-SE | 4 / 6 / 12 (1.006) | 8 / 6 / 8 (0.995) | 1 / 4 / 17 (1.008) |
| suni2D, ridge prior, CV min | 2 / 7 / 13 (1.005) | 6 / 4 / 12 (1.000) | 1 / 4 / 17 (1.008) |
| suni2D, ridge prior, 1-SE | 2 / 6 / 14 (1.004) | 9 / 3 / 10 (0.993) | 1 / 4 / 17 (1.007) |
| suni2D, theory signs with lasso magnitudes, CV min | 4 / 8 / 10 (1.005) | 6 / 10 / 6 (1.000) | 1 / 5 / 16 (1.008) |
| suni2D, theory signs with lasso magnitudes, 1-SE | 7 / 9 / 6 (1.002) | 9 / 9 / 4 (0.990) | 4 / 4 / 14 (1.004) |

## Across studies

**Table D0a. Each data prior against suni2D without a prior at the same rule** (designs, settings or datasets lower / within / higher by one paired SE; GM error ratio). Study 2 at realistic noise.

| Fit | Study 1 (17 settings) | Study 2, Gaussian (51) | Study 2, binary (15) | Study 3 (4 designs) | Study 4 (22 datasets) |
|---|---:|---:|---:|---:|---:|
| suni2D, lasso prior, CV min | 9 / 5 / 3 (0.936) | 14 / 17 / 20 (1.009) | 1 / 7 / 7 (1.040) | 0 / 1 / 3 (1.103) | 8 / 4 / 10 (1.002) |
| suni2D, lasso prior, 1-SE | 17 / 0 / 0 (0.616) | 23 / 7 / 21 (0.755) | 5 / 5 / 5 (0.915) | 2 / 0 / 2 (0.889) | 9 / 6 / 7 (0.994) |
| suni2D, relaxed-lasso prior, CV min | 10 / 6 / 1 (0.933) | 17 / 14 / 20 (1.005) | 1 / 8 / 6 (1.042) | 2 / 0 / 2 (1.045) | 7 / 6 / 9 (1.001) |
| suni2D, relaxed-lasso prior, 1-SE | 17 / 0 / 0 (0.615) | 23 / 9 / 19 (0.752) | 6 / 4 / 5 (0.916) | 2 / 0 / 2 (0.843) | 9 / 5 / 8 (0.993) |
| suni2D, elastic-net prior, CV min | 9 / 6 / 2 (0.941) | 13 / 15 / 23 (1.011) | 2 / 6 / 7 (1.051) | 0 / 1 / 3 (1.139) | 7 / 3 / 12 (1.002) |
| suni2D, elastic-net prior, 1-SE | 17 / 0 / 0 (0.620) | 23 / 7 / 21 (0.757) | 5 / 5 / 5 (0.925) | 2 / 0 / 2 (0.915) | 10 / 3 / 9 (0.994) |
| suni2D, ridge prior, CV min | 9 / 5 / 3 (0.989) | 14 / 14 / 23 (1.007) | 1 / 8 / 6 (1.032) | 1 / 0 / 3 (1.121) | 6 / 5 / 11 (1.000) |
| suni2D, ridge prior, 1-SE | 17 / 0 / 0 (0.652) | 21 / 5 / 25 (0.764) | 6 / 5 / 4 (0.909) | 1 / 0 / 3 (0.876) | 8 / 3 / 11 (0.994) |
| suni2D, theory signs with lasso magnitudes, CV min |  | 21 / 10 / 20 (0.991) | 4 / 7 / 4 (1.006) |  | 8 / 6 / 8 (1.000) |
| suni2D, theory signs with lasso magnitudes, 1-SE |  | 24 / 14 / 13 (0.732) | 6 / 6 / 3 (0.863) |  | 11 / 7 / 4 (0.991) |

**Table D0b. Each data prior against the lasso's CV minimum**

| Fit | Study 1 (17 settings) | Study 2, Gaussian (51) | Study 2, binary (15) | Study 3 (4 designs) | Study 4 (22 datasets) |
|---|---:|---:|---:|---:|---:|
| suni2D, lasso prior, CV min | 11 / 0 / 6 (0.882) | 3 / 14 / 34 (1.045) | 1 / 1 / 13 (1.115) | 1 / 0 / 3 (1.014) | 3 / 5 / 14 (1.007) |
| suni2D, lasso prior, 1-SE | 11 / 0 / 6 (0.882) | 5 / 13 / 33 (1.032) | 1 / 1 / 13 (1.113) | 1 / 0 / 3 (1.048) | 5 / 4 / 13 (1.005) |
| suni2D, relaxed-lasso prior, CV min | 11 / 0 / 6 (0.879) | 3 / 14 / 34 (1.042) | 1 / 1 / 13 (1.116) | 1 / 0 / 3 (0.962) | 3 / 8 / 11 (1.006) |
| suni2D, relaxed-lasso prior, 1-SE | 11 / 0 / 6 (0.880) | 6 / 15 / 30 (1.028) | 1 / 1 / 13 (1.115) | 1 / 0 / 3 (0.993) | 5 / 7 / 10 (1.004) |
| suni2D, elastic-net prior, CV min | 11 / 0 / 6 (0.887) | 4 / 9 / 38 (1.048) | 1 / 1 / 13 (1.126) | 1 / 0 / 3 (1.048) | 3 / 4 / 15 (1.007) |
| suni2D, elastic-net prior, 1-SE | 11 / 0 / 6 (0.887) | 5 / 11 / 35 (1.035) | 1 / 1 / 13 (1.126) | 1 / 0 / 3 (1.079) | 4 / 4 / 14 (1.005) |
| suni2D, ridge prior, CV min | 11 / 0 / 6 (0.932) | 5 / 7 / 39 (1.044) | 0 / 2 / 13 (1.106) | 1 / 0 / 3 (1.031) | 2 / 6 / 14 (1.005) |
| suni2D, ridge prior, 1-SE | 11 / 0 / 6 (0.932) | 4 / 7 / 40 (1.045) | 0 / 1 / 14 (1.106) | 1 / 0 / 3 (1.033) | 2 / 5 / 15 (1.005) |
| suni2D, theory signs with lasso magnitudes, CV min |  | 8 / 12 / 31 (1.028) | 2 / 3 / 10 (1.078) |  | 4 / 5 / 13 (1.005) |
| suni2D, theory signs with lasso magnitudes, 1-SE |  | 14 / 11 / 26 (1.001) | 2 / 5 / 8 (1.050) |  | 8 / 4 / 10 (1.002) |

**Table D0c. Each data prior against the sign-prior fit of each study at its 1-SE choice** (Study 1: true signs; Studies 2 and 4: theory signs, max weights; Study 3: max weights, all signal signs correct)

| Fit | Study 1 (17 settings) | Study 2, Gaussian (51) | Study 2, binary (15) | Study 3 (4 designs) | Study 4 (22 datasets) |
|---|---:|---:|---:|---:|---:|
| suni2D, lasso prior, CV min | 4 / 2 / 11 (1.009) | 10 / 6 / 35 (0.995) | 0 / 0 / 15 (1.187) | 0 / 0 / 4 (1.692) | 2 / 4 / 16 (1.010) |
| suni2D, lasso prior, 1-SE | 4 / 2 / 11 (1.009) | 10 / 7 / 34 (0.982) | 0 / 0 / 15 (1.186) | 0 / 0 / 4 (1.747) | 2 / 4 / 16 (1.008) |
| suni2D, relaxed-lasso prior, CV min | 4 / 4 / 9 (1.006) | 10 / 5 / 36 (0.991) | 0 / 0 / 15 (1.189) | 0 / 0 / 4 (1.604) | 3 / 2 / 17 (1.010) |
| suni2D, relaxed-lasso prior, 1-SE | 4 / 3 / 10 (1.007) | 11 / 6 / 34 (0.979) | 0 / 0 / 15 (1.187) | 0 / 0 / 4 (1.656) | 3 / 2 / 17 (1.008) |
| suni2D, elastic-net prior, CV min | 5 / 0 / 12 (1.015) | 9 / 7 / 35 (0.998) | 0 / 0 / 15 (1.200) | 0 / 0 / 4 (1.747) | 1 / 4 / 17 (1.010) |
| suni2D, elastic-net prior, 1-SE | 5 / 1 / 11 (1.014) | 11 / 6 / 34 (0.985) | 0 / 0 / 15 (1.199) | 0 / 0 / 4 (1.799) | 1 / 5 / 16 (1.008) |
| suni2D, ridge prior, CV min | 1 / 3 / 13 (1.066) | 12 / 3 / 36 (0.994) | 0 / 0 / 15 (1.178) | 0 / 0 / 4 (1.719) | 2 / 2 / 18 (1.009) |
| suni2D, ridge prior, 1-SE | 1 / 3 / 13 (1.067) | 12 / 3 / 36 (0.994) | 0 / 0 / 15 (1.178) | 0 / 0 / 4 (1.722) | 2 / 2 / 18 (1.008) |
| suni2D, theory signs with lasso magnitudes, CV min |  | 10 / 7 / 34 (0.978) | 0 / 0 / 15 (1.148) |  | 2 / 4 / 16 (1.008) |
| suni2D, theory signs with lasso magnitudes, 1-SE |  | 12 / 12 / 27 (0.953) | 0 / 0 / 15 (1.118) |  | 4 / 5 / 13 (1.005) |

**Reproduction: suni2D without a prior, rerun with the data priors, against the archived fit**

| Study | Compared | Largest absolute difference |
|---|---:|---:|
| 1 | RPE, 6800 selections | 0 |
| 2 | test errors, 26400 selections | 2e-14 |
| 3 | RPE, 1600 selections | 0 |
| 4 | test losses, 4400 selections | 1e-14 (relative) |

**Fits that stopped with an error**

None.

**Warnings** (fits with at least one warning of each type, from the full-data fit or any fold refit)

| study | method | type | fits |
|---|---:|---:|---:|
| designed | suni2D_enet | weight floor | 156 |
| designed | suni2D_lasso | weight floor | 170 |
| designed | suni2D_relaxed | weight floor | 8 |
| designed | suni2D_ridge | weight floor | 107 |
| observed | suni2D_enet | first stage found no signal | 239 |
| observed | suni2D_enet | univariate logistic fit did not converge | 38 |
| observed | suni2D_enet | weight floor | 8 |
| observed | suni2D_lasso | first stage found no signal | 240 |
| observed | suni2D_lasso | univariate logistic fit did not converge | 38 |
| observed | suni2D_lasso | weight floor | 3 |
| observed | suni2D_relaxed | first stage found no signal | 240 |
| observed | suni2D_relaxed | univariate logistic fit did not converge | 38 |
| observed | suni2D_relaxed | weight floor | 1 |
| observed | suni2D_ridge | first stage found no signal | 155 |
| observed | suni2D_ridge | univariate logistic fit did not converge | 38 |
| observed | suni2D_ridge | weight floor | 10 |
| observed | suni2D_theory_lasso | first stage found no signal | 240 |
| observed | suni2D_theory_lasso | second stage: pass limit reached, later grid cells dropped | 4 |
| observed | suni2D_theory_lasso | univariate logistic fit did not converge | 38 |
| observed | suni2D_theory_lasso | weight floor | 3 |
| observed | uni | univariate logistic fit did not converge | 38 |
| robust | suni2D_enet | first stage found no signal | 1 |
| robust | suni2D_enet | weight floor | 25 |
| robust | suni2D_lasso | first stage found no signal | 1 |
| robust | suni2D_lasso | weight floor | 23 |
| robust | suni2D_relaxed | first stage found no signal | 1 |
| robust | suni2D_relaxed | weight floor | 6 |
| robust | suni2D_ridge | weight floor | 60 |
| semisynth | suni2D_enet | first stage found no signal | 854 |
| semisynth | suni2D_enet | second stage: pass limit reached, later grid cells dropped | 1 |
| semisynth | suni2D_enet | univariate logistic fit did not converge | 433 |
| semisynth | suni2D_enet | weight floor | 46 |
| semisynth | suni2D_lasso | first stage found no signal | 849 |
| semisynth | suni2D_lasso | second stage: pass limit reached, later grid cells dropped | 1 |
| semisynth | suni2D_lasso | univariate logistic fit did not converge | 433 |
| semisynth | suni2D_lasso | weight floor | 40 |
| semisynth | suni2D_relaxed | first stage found no signal | 849 |
| semisynth | suni2D_relaxed | second stage: pass limit reached, later grid cells dropped | 1 |
| semisynth | suni2D_relaxed | univariate logistic fit did not converge | 433 |
| semisynth | suni2D_relaxed | weight floor | 12 |
| semisynth | suni2D_ridge | first stage found no signal | 382 |
| semisynth | suni2D_ridge | second stage: pass limit reached, later grid cells dropped | 1 |
| semisynth | suni2D_ridge | univariate logistic fit did not converge | 433 |
| semisynth | suni2D_ridge | weight floor | 43 |
| semisynth | suni2D_theory_lasso | first stage found no signal | 849 |
| semisynth | suni2D_theory_lasso | second stage: pass limit reached, later grid cells dropped | 47 |
| semisynth | suni2D_theory_lasso | univariate logistic fit did not converge | 433 |
| semisynth | suni2D_theory_lasso | weight floor | 56 |
| semisynth | uni | second stage: pass limit reached, later grid cells dropped | 1 |
| semisynth | uni | univariate logistic fit did not converge | 433 |

**Full-data lasso-type first stages that kept no predictor** (every predictor then keeps its univariate slope)

| Study | Fit | Fits with no predictor | By dataset |
|---|---:|---:|---:|
| Study 1 | elastic-net prior | 0 of 3400 |  |
| Study 2 | elastic-net prior | 514 of 13200 | GrowthData 338, equity_premium_macro_tech 122, equity_premium_macro 52, smoke 2 |
| Study 3 | elastic-net prior | 0 of 800 |  |
| Study 4 | elastic-net prior | 164 of 2200 | GrowthData 79, equity_premium_macro 61, equity_premium_macro_tech 24 |
| Study 1 | lasso prior | 0 of 3400 |  |
| Study 2 | lasso prior | 507 of 13200 | GrowthData 338, equity_premium_macro_tech 115, equity_premium_macro 52, smoke 2 |
| Study 3 | lasso prior | 0 of 800 |  |
| Study 4 | lasso prior | 159 of 2200 | GrowthData 79, equity_premium_macro 61, equity_premium_macro_tech 19 |
| Study 1 | relaxed-lasso prior | 0 of 3400 |  |
| Study 2 | relaxed-lasso prior | 507 of 13200 | GrowthData 338, equity_premium_macro_tech 115, equity_premium_macro 52, smoke 2 |
| Study 3 | relaxed-lasso prior | 0 of 800 |  |
| Study 4 | relaxed-lasso prior | 159 of 2200 | GrowthData 79, equity_premium_macro 61, equity_premium_macro_tech 19 |

**Median seconds per cv.suni2D fit** (first-stage CV and its refits in the folds included; shared nodes, so rough)

| method | Study 1 | Study 2 | Study 3 | Study 4 |
|---|---:|---:|---:|---:|
| uni | 11.3 | 2.7 | 9.2 | 3.7 |
| suni2D_lasso | 37.1 | 4.9 | 17.0 | 5.1 |
| suni2D_relaxed | 36.8 | 4.9 | 15.5 | 5.1 |
| suni2D_enet | 30.2 | 4.3 | 15.4 | 4.8 |
| suni2D_ridge | 6.1 | 1.0 | 4.4 | 1.6 |
| suni2D_theory_lasso |  | 5.1 |  | 5.7 |

**Share of replicates where the 1-SE choice moves zeta (or the tau column) away from the CV minimum**

| Study | method | zeta | tau |
|---|---:|---:|---:|
| Study 1 | uni | 0.729 | 0.992 |
| Study 1 | suni2D_lasso | 0.001 | 0.373 |
| Study 1 | suni2D_relaxed | 0.001 | 0.407 |
| Study 1 | suni2D_enet | 0.002 | 0.375 |
| Study 1 | suni2D_ridge | 0.000 | 0.721 |
| Study 3 | uni | 0.266 | 0.709 |
| Study 3 | suni2D_lasso | 0.079 | 0.573 |
| Study 3 | suni2D_relaxed | 0.059 | 0.561 |
| Study 3 | suni2D_enet | 0.087 | 0.579 |
| Study 3 | suni2D_ridge | 0.001 | 0.526 |

