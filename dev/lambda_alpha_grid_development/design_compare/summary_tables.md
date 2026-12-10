# Summary tables

180 replicates read from results.

## Time

Medians over replicates, in seconds, of one cv.suni2D call (full-data fit
plus 10 fold fits). calib_s is the sign-constrained calibration fit that
both new designs need. ratio = la_rect / la_ratio CV time per replicate;
pass_ratio = the same for the full-data coordinate-descent passes.

| model | n | calib_s | la_rect_s | la_ratio_s | ratio_median | ratio_IQR | rect_slower | pass_ratio | zt_rect_s | la_old_s |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| lin1 | 30 | 0.07 | 7.53 | 4.17 | 1.78 | 1.70-1.96 | 30/30 | 2.50 | 5.59 | 7.03 |
| lin4 | 30 | 0.47 | 49.37 | 16.31 | 2.99 | 2.89-3.15 | 30/30 | 7.90 | 46.24 | 46.22 |
| lin6 | 30 | 0.26 | 32.76 | 22.08 | 1.46 | 1.38-1.54 | 30/30 | 1.47 | 37.14 | 31.66 |
| lin8 | 30 | 0.89 | 229.07 | 118.73 | 1.94 | 1.87-2.03 | 30/30 | 1.82 | 176.89 | 179.01 |
| bin1 | 30 | 0.08 | 8.06 | 3.47 | 2.32 | 2.18-2.45 | 30/30 | 7.84 | 0.60 | 8.57 |
| bin8 | 30 | 0.56 | 92.28 | 51.14 | 1.77 | 1.73-1.84 | 30/30 | 2.33 | 81.87 | 96.22 |

## cv.min test error

Mean (standard error) over replicates of the test error at the CV minimum:
rpe (Gaussian, relative prediction error) or rpe_kl (binomial, KL
divergence relative to the entropy). rect_minus_ratio is the paired
difference la_rect - la_ratio; rect_better counts replicates where la_rect
is lower / tied / higher.

| model | criterion | la_rect | la_ratio | zt_rect | la_old | rect_minus_ratio | rect_better | ratio_minus_zt |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| lin1 | rpe | 0.6373 (0.0433) | 0.6369 (0.0430) | 0.6365 (0.0431) | 0.6367 (0.0432) | 0.0004 (0.0008) | 18/0/12 | 0.0004 (0.0007) |
| lin4 | rpe | 0.6763 (0.0319) | 0.6905 (0.0314) | 0.6953 (0.0315) | 0.6855 (0.0323) | -0.0142 (0.0028) | 26/0/4 | -0.0048 (0.0046) |
| lin6 | rpe | 0.5197 (0.0357) | 0.5197 (0.0357) | 0.5198 (0.0356) | 0.5197 (0.0357) | 0.0000 (0.0000) | 12/0/18 | -0.0001 (0.0000) |
| lin8 | rpe | 0.1335 (0.0073) | 0.1335 (0.0073) | 0.1336 (0.0073) | 0.1335 (0.0073) | -0.0000 (0.0000) | 13/2/15 | -0.0001 (0.0000) |
| bin1 | rpe_kl | 2.7028 (0.3354) | 2.6347 (0.3088) | 2.6341 (0.3087) | 2.8195 (0.3693) | 0.0681 (0.0328) | 11/0/19 | 0.0005 (0.0004) |
| bin8 | rpe_kl | 0.2476 (0.0111) | 0.2476 (0.0111) | 0.2475 (0.0111) | 0.2476 (0.0111) | -0.0000 (0.0000) | 13/1/16 | 0.0001 (0.0000) |

## CV loss at the minimum

Paired differences of the minimum mean CV loss (same folds).

| model | rect_minus_ratio | ratio_minus_zt | rect_lower |
| --- | --- | --- | --- |
| lin1 | 0.0003 (0.0004) | -0.0001 (0.0002) | 12/30 |
| lin4 | -0.0001 (0.0000) | 0.0000 (0.0000) | 30/30 |
| lin6 | 0.0000 (0.0000) | -0.0000 (0.0000) | 14/30 |
| lin8 | 0.0000 (0.0000) | -0.0000 (0.0000) | 14/30 |
| bin1 | -0.0029 (0.0013) | -0.0001 (0.0001) | 26/30 |
| bin8 | -0.0000 (0.0000) | 0.0000 (0.0000) | 18/30 |

## Selected cells

Share of replicates whose cv.min cell has a positive penalty below the
zeta path (below_zpath; la_old uses the same zeta_min) or lies in the
largest-ratio column (at_rmax); mean support; mean number of uncomputed
cells; replicates with warnings.

| model | rect_below_zpath | old_below_zpath | rect_at_rmax | ratio_at_rmax | support_rect | support_ratio | support_zt | na_cells_rect | na_cells_ratio | warn_rect | warn_ratio |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| lin1 | 0.00 | 0.00 | 0.00 | 0.20 | 24.7 | 24.8 | 24.8 | 0.0 | 0.0 | 0 | 0 |
| lin4 | 0.07 | 0.20 | 0.23 | 0.77 | 127.2 | 127.2 | 129.2 | 0.0 | 0.0 | 0 | 0 |
| lin6 | 0.00 | 0.00 | 0.00 | 0.00 | 34.5 | 34.5 | 34.5 | 0.0 | 0.0 | 0 | 0 |
| lin8 | 0.00 | 0.00 | 0.00 | 0.00 | 37.1 | 37.1 | 37.1 | 0.0 | 0.0 | 0 | 0 |
| bin1 | 0.23 | 0.23 | 0.23 | 0.47 | 16.6 | 16.6 | 16.7 | 0.0 | 0.0 | 0 | 0 |
| bin8 | 0.00 | 0.00 | 0.00 | 0.00 | 42.0 | 42.0 | 41.9 | 0.0 | 0.0 | 0 | 0 |

## Calibration

r_max = 1 + max_k tau.sat_k / zeta_k; fallback = replicates with every
tau.sat 0 (r_max set to 2); rows_ok = zeta rows with a known tau.sat;
lmax_over_2zmax = la_rect's top lambda over 2 zeta_max; zeta_at_corner =
positive penalty of la_rect's lowest-lambda, largest-alpha cell over
zeta_min (median).

| model | rmax_median | rmax_range | fallback | rows_ok | lmax_over_2zmax | zeta_at_corner |
| --- | --- | --- | --- | --- | --- | --- |
| lin1 | 40.72 | 15.59-87.69 |  0 | 100-100 | 1.000 | 0.0479 |
| lin4 | 15.55 | 9.44-17.88 |  0 | 100-100 | 1.000 | 0.1209 |
| lin6 | 19.99 | 13.61-45.48 |  0 | 100-100 | 1.000 | 0.0953 |
| lin8 | 232.19 | 123.54-437.25 |  0 | 100-100 | 1.000 | 0.0086 |
| bin1 | 2.00 | 1.02-2.00 | 26 | 100-100 | 1.000 | 0.6667 |
| bin8 | 7.89 | 5.74-10.82 |  0 | 100-100 | 1.000 | 0.2250 |

