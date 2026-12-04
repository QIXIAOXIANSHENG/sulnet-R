**mixS_snr5** (n = 200, p = 50, SNR 5, 23 signals):

| mixS_snr5 | RPE | paired RPE difference | reversed | bad twists | conflict signs (of 2) | signals at 0 | false pos. |
|---|---:|---:|---:|---:|---:|---:|---:|
| adalasso_uni (CV min) | 0.163 (0.005) | 0.001 (0.001) | 0.66 | 1.92 | 1.98 | 4.74 | 6.75 |
| uniLasso (CV min) | 0.574 (0.006) | 0.413 (0.007) | 0.00 | 0.00 | 0.07 | 8.20 | 3.77 |
| adalasso_uni path, 1/2-SE rule | 0.211 (0.006) | 0.049 (0.004) | 0.10 | 0.26 | 1.90 | 5.83 | 2.64 |
| adalasso_uni path, 1-SE rule | 0.265 (0.006) | 0.104 (0.005) | 0.04 | 0.08 | 1.84 | 6.22 | 1.71 |
| **suni2D, 1/2-SE rule** | 0.216 (0.006) | 0.054 (0.003) | 0.16 | 0.32 | 1.93 | 5.53 | 5.34 |
| **suni2D, 1-SE rule** | 0.274 (0.006) | 0.112 (0.005) | 0.06 | 0.12 | 1.85 | 5.84 | 5.21 |
| best signs in 1-SE set, tau = 0 only | 0.161 (0.005) | -0.000 (0.003) | 0.04 | 0.08 | 1.96 | 5.54 | 4.21 |
| best signs in 1-SE set, suni2D grid | 0.158 (0.005) | -0.004 (0.003) | 0.02 | 0.06 | 1.96 | 5.55 | 4.80 |
| suni2D + true-sign prior, 1-SE rule | 0.151 (0.004) | -0.010 (0.002) | 0.00 | 0.00 | 1.98 | 5.58 | 5.48 |

**mixN_snr5** (n = 200, p = 50, SNR 5, 17 signals):

| mixN_snr5 | RPE | paired RPE difference | reversed | bad twists | conflict signs (of 2) | signals at 0 | false pos. |
|---|---:|---:|---:|---:|---:|---:|---:|
| adalasso_uni (CV min) | 0.149 (0.005) | 0.000 (0.000) | 0.19 | 1.78 | 2.00 | 2.90 | 9.46 |
| uniLasso (CV min) | 0.721 (0.007) | 0.573 (0.008) | 0.00 | 0.00 | 0.08 | 5.83 | 6.20 |
| adalasso_uni path, 1/2-SE rule | 0.193 (0.006) | 0.044 (0.004) | 0.04 | 0.33 | 1.97 | 3.44 | 5.11 |
| adalasso_uni path, 1-SE rule | 0.242 (0.007) | 0.093 (0.005) | 0.00 | 0.09 | 1.92 | 3.72 | 3.96 |
| **suni2D, 1/2-SE rule** | 0.202 (0.007) | 0.054 (0.004) | 0.07 | 0.36 | 1.97 | 3.21 | 7.83 |
| **suni2D, 1-SE rule** | 0.255 (0.008) | 0.107 (0.005) | 0.03 | 0.14 | 1.92 | 3.39 | 7.80 |
| best signs in 1-SE set, tau = 0 only | 0.151 (0.006) | 0.003 (0.003) | 0.00 | 0.09 | 1.98 | 3.25 | 6.66 |
| best signs in 1-SE set, suni2D grid | 0.148 (0.006) | 0.000 (0.004) | 0.00 | 0.06 | 1.98 | 3.25 | 7.25 |
| suni2D + true-sign prior, 1-SE rule | 0.140 (0.004) | -0.008 (0.001) | 0.00 | 0.00 | 2.00 | 3.21 | 7.86 |

**mixD_snr5** (n = 500, p = 60, SNR 5, 38 signals):

| mixD_snr5 | RPE | paired RPE difference | reversed | bad twists | conflict signs (of 2) | signals at 0 | false pos. |
|---|---:|---:|---:|---:|---:|---:|---:|
| adalasso_uni (CV min) | 0.134 (0.002) | -0.000 (0.000) | 1.74 | 5.13 | 2.00 | 2.94 | 12.05 |
| uniLasso (CV min) | 0.573 (0.003) | 0.439 (0.003) | 0.03 | 0.00 | 0.01 | 9.74 | 7.78 |
| adalasso_uni path, 1/2-SE rule | 0.163 (0.003) | 0.029 (0.002) | 0.40 | 0.96 | 2.00 | 8.16 | 4.07 |
| adalasso_uni path, 1-SE rule | 0.196 (0.003) | 0.062 (0.003) | 0.12 | 0.27 | 2.00 | 10.74 | 2.10 |
| **suni2D, 1/2-SE rule** | 0.167 (0.002) | 0.033 (0.002) | 0.20 | 0.32 | 2.00 | 6.43 | 8.21 |
| **suni2D, 1-SE rule** | 0.199 (0.003) | 0.065 (0.002) | 0.07 | 0.09 | 1.99 | 6.73 | 8.03 |
| best signs in 1-SE set, tau = 0 only | 0.155 (0.002) | 0.021 (0.002) | 0.12 | 0.27 | 2.00 | 7.82 | 4.07 |
| best signs in 1-SE set, suni2D grid | 0.134 (0.002) | -0.000 (0.002) | 0.05 | 0.07 | 2.00 | 5.50 | 8.66 |
| suni2D + true-sign prior, 1-SE rule | 0.123 (0.002) | -0.011 (0.001) | 0.00 | 0.00 | 2.00 | 4.96 | 8.58 |

**mixD_snr10** (n = 500, p = 60, SNR 10, 38 signals):

| mixD_snr10 | RPE | paired RPE difference | reversed | bad twists | conflict signs (of 2) | signals at 0 | false pos. |
|---|---:|---:|---:|---:|---:|---:|---:|
| adalasso_uni (CV min) | 0.137 (0.002) | 0.001 (0.000) | 1.37 | 7.31 | 2.00 | 0.59 | 16.39 |
| uniLasso (CV min) | 1.059 (0.005) | 0.922 (0.005) | 0.01 | 0.00 | 0.01 | 7.78 | 8.53 |
| adalasso_uni path, 1/2-SE rule | 0.171 (0.003) | 0.035 (0.002) | 0.56 | 2.34 | 2.00 | 3.08 | 7.08 |
| adalasso_uni path, 1-SE rule | 0.204 (0.003) | 0.068 (0.003) | 0.24 | 1.08 | 2.00 | 4.61 | 4.46 |
| **suni2D, 1/2-SE rule** | 0.169 (0.003) | 0.033 (0.002) | 0.36 | 0.95 | 2.00 | 3.00 | 10.28 |
| **suni2D, 1-SE rule** | 0.202 (0.004) | 0.065 (0.003) | 0.10 | 0.24 | 2.00 | 3.89 | 9.65 |
| best signs in 1-SE set, tau = 0 only | 0.181 (0.003) | 0.044 (0.003) | 0.24 | 1.08 | 2.00 | 3.79 | 5.54 |
| best signs in 1-SE set, suni2D grid | 0.156 (0.004) | 0.020 (0.003) | 0.07 | 0.20 | 2.00 | 3.06 | 9.40 |
| suni2D + true-sign prior, 1-SE rule | 0.122 (0.002) | -0.015 (0.001) | 0.00 | 0.00 | 2.00 | 2.08 | 10.12 |

**mixD_E98_snr5** (n = 500, p = 60, SNR 5, 38 signals):

| mixD_E98_snr5 | RPE | paired RPE difference | reversed | bad twists | conflict signs (of 2) | signals at 0 | false pos. |
|---|---:|---:|---:|---:|---:|---:|---:|
| adalasso_uni (CV min) | 0.119 (0.002) | -0.000 (0.000) | 1.34 | 3.54 | 2.00 | 6.70 | 9.49 |
| uniLasso (CV min) | 0.353 (0.002) | 0.234 (0.003) | 0.06 | 0.00 | 0.04 | 12.57 | 6.87 |
| adalasso_uni path, 1/2-SE rule | 0.148 (0.002) | 0.030 (0.002) | 0.18 | 0.49 | 1.99 | 12.75 | 2.85 |
| adalasso_uni path, 1-SE rule | 0.181 (0.003) | 0.062 (0.003) | 0.07 | 0.17 | 1.96 | 14.87 | 1.48 |
| **suni2D, 1/2-SE rule** | 0.152 (0.002) | 0.033 (0.002) | 0.20 | 0.28 | 1.98 | 9.89 | 6.93 |
| **suni2D, 1-SE rule** | 0.187 (0.003) | 0.068 (0.002) | 0.10 | 0.08 | 1.94 | 10.34 | 6.69 |
| best signs in 1-SE set, tau = 0 only | 0.128 (0.002) | 0.010 (0.002) | 0.07 | 0.17 | 1.99 | 10.88 | 4.03 |
| best signs in 1-SE set, suni2D grid | 0.121 (0.002) | 0.002 (0.002) | 0.09 | 0.06 | 1.98 | 8.79 | 6.95 |
| suni2D + true-sign prior, 1-SE rule | 0.112 (0.002) | -0.007 (0.001) | 0.00 | 0.00 | 2.00 | 8.27 | 7.12 |

**mixD_snr5_n200** (n = 200, p = 60, SNR 5, 38 signals):

| mixD_snr5_n200 | RPE | paired RPE difference | reversed | bad twists | conflict signs (of 2) | signals at 0 | false pos. |
|---|---:|---:|---:|---:|---:|---:|---:|
| adalasso_uni (CV min) | 0.308 (0.006) | -0.000 (0.000) | 1.33 | 2.90 | 1.98 | 10.26 | 7.88 |
| uniLasso (CV min) | 0.725 (0.006) | 0.417 (0.007) | 0.15 | 0.00 | 0.06 | 16.20 | 5.47 |
| adalasso_uni path, 1/2-SE rule | 0.352 (0.007) | 0.044 (0.005) | 0.34 | 0.60 | 1.92 | 14.93 | 3.35 |
| adalasso_uni path, 1-SE rule | 0.404 (0.007) | 0.096 (0.007) | 0.14 | 0.22 | 1.88 | 16.68 | 2.14 |
| **suni2D, 1/2-SE rule** | 0.365 (0.007) | 0.057 (0.004) | 0.52 | 0.52 | 1.93 | 12.58 | 6.13 |
| **suni2D, 1-SE rule** | 0.428 (0.008) | 0.119 (0.006) | 0.33 | 0.22 | 1.85 | 13.23 | 6.07 |
| best signs in 1-SE set, tau = 0 only | 0.312 (0.006) | 0.004 (0.004) | 0.19 | 0.22 | 1.92 | 13.50 | 4.30 |
| best signs in 1-SE set, suni2D grid | 0.304 (0.006) | -0.004 (0.004) | 0.18 | 0.09 | 1.94 | 12.29 | 5.82 |
| suni2D + true-sign prior, 1-SE rule | 0.288 (0.005) | -0.020 (0.002) | 0.00 | 0.00 | 1.98 | 11.67 | 6.20 |

**mixS_snr2** (n = 200, p = 50, SNR 2, 23 signals):

| mixS_snr2 | RPE | paired RPE difference | reversed | bad twists | conflict signs (of 2) | signals at 0 | false pos. |
|---|---:|---:|---:|---:|---:|---:|---:|
| adalasso_uni (CV min) | 0.161 (0.005) | 0.000 (0.000) | 0.71 | 1.28 | 1.85 | 6.62 | 6.67 |
| uniLasso (CV min) | 0.292 (0.004) | 0.132 (0.004) | 0.00 | 0.00 | 0.12 | 9.67 | 4.66 |
| adalasso_uni path, 1/2-SE rule | 0.209 (0.005) | 0.048 (0.004) | 0.09 | 0.13 | 1.47 | 8.24 | 2.45 |
| adalasso_uni path, 1-SE rule | 0.264 (0.006) | 0.104 (0.006) | 0.01 | 0.02 | 0.98 | 9.30 | 1.33 |
| **suni2D, 1/2-SE rule** | 0.215 (0.005) | 0.055 (0.003) | 0.12 | 0.18 | 1.43 | 7.95 | 5.38 |
| **suni2D, 1-SE rule** | 0.259 (0.005) | 0.099 (0.003) | 0.01 | 0.01 | 0.84 | 8.80 | 5.23 |
| best signs in 1-SE set, tau = 0 only | 0.150 (0.004) | -0.011 (0.002) | 0.01 | 0.02 | 1.82 | 7.55 | 5.09 |
| best signs in 1-SE set, suni2D grid | 0.149 (0.004) | -0.012 (0.002) | 0.01 | 0.01 | 1.85 | 7.49 | 5.58 |
| suni2D + true-sign prior, 1-SE rule | 0.152 (0.004) | -0.008 (0.001) | 0.00 | 0.00 | 1.86 | 7.54 | 6.12 |

**mixS_snr20** (n = 200, p = 50, SNR 20, 23 signals):

| mixS_snr20 | RPE | paired RPE difference | reversed | bad twists | conflict signs (of 2) | signals at 0 | false pos. |
|---|---:|---:|---:|---:|---:|---:|---:|
| adalasso_uni (CV min) | 0.189 (0.010) | -0.000 (0.001) | 0.32 | 2.77 | 1.99 | 2.08 | 7.67 |
| uniLasso (CV min) | 2.003 (0.016) | 1.814 (0.019) | 0.00 | 0.00 | 0.06 | 6.34 | 3.37 |
| adalasso_uni path, 1/2-SE rule | 0.226 (0.011) | 0.037 (0.006) | 0.14 | 0.94 | 1.98 | 2.40 | 3.35 |
| adalasso_uni path, 1-SE rule | 0.270 (0.012) | 0.081 (0.008) | 0.10 | 0.62 | 1.98 | 2.59 | 2.42 |
| **suni2D, 1/2-SE rule** | 0.238 (0.012) | 0.049 (0.007) | 0.14 | 0.86 | 1.98 | 2.35 | 5.80 |
| **suni2D, 1-SE rule** | 0.288 (0.014) | 0.099 (0.010) | 0.10 | 0.55 | 1.97 | 2.46 | 5.66 |
| best signs in 1-SE set, tau = 0 only | 0.198 (0.011) | 0.009 (0.006) | 0.10 | 0.62 | 1.99 | 2.35 | 4.00 |
| best signs in 1-SE set, suni2D grid | 0.202 (0.013) | 0.013 (0.008) | 0.06 | 0.41 | 1.98 | 2.37 | 4.62 |
| suni2D + true-sign prior, 1-SE rule | 0.174 (0.009) | -0.015 (0.002) | 0.00 | 0.00 | 1.99 | 2.40 | 5.24 |

