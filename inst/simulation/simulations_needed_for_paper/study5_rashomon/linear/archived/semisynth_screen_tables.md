# Screen tables

74 correlation matrices, 562 coefficient vectors, 3372 designs, 20 replicates each.

## By coefficient family

| group | designs | ada better than uniLasso | reversed signals | ... that are bad twists | ... with z >= 1 | null bad twists | designs with >= 0.5 reversed bad twists | ... and ada better | sign conflicts (population) |
|---|---|---|---|---|---|---|---|---|---|
| dense_norm | 888 | 81% | 2.24 | 1.09 | 0.32 | 0.00 | 53% | 43% | 6.97 |
| prior_unif | 264 | 47% | 0.18 | 0.14 | 0.04 | 0.59 | 7% | 3% | 0.61 |
| ridge | 444 | 68% | 1.90 | 1.04 | 0.23 | 0.00 | 51% | 34% | 6.19 |
| sparse_norm | 888 | 49% | 0.08 | 0.03 | 0.01 | 2.48 | 1% | 1% | 0.85 |
| sparse_unif | 888 | 45% | 0.02 | 0.01 | 0.01 | 2.80 | 0% | 0% | 0.53 |

## By SNR

| group | designs | ada better than uniLasso | reversed signals | ... that are bad twists | ... with z >= 1 | null bad twists | designs with >= 0.5 reversed bad twists | ... and ada better | sign conflicts (population) |
|---|---|---|---|---|---|---|---|---|---|
| SNR 1 | 1124 | 41% | 0.79 | 0.34 | 0.07 | 0.73 | 21% | 10% | 3.06 |
| SNR 5 | 1124 | 63% | 0.97 | 0.51 | 0.13 | 1.49 | 22% | 18% | 3.06 |
| SNR 20 | 1124 | 73% | 0.88 | 0.49 | 0.17 | 2.09 | 21% | 20% | 3.06 |

## By n

| group | designs | ada better than uniLasso | reversed signals | ... that are bad twists | ... with z >= 1 | null bad twists | designs with >= 0.5 reversed bad twists | ... and ada better | sign conflicts (population) |
|---|---|---|---|---|---|---|---|---|---|
| n = 2p (at least 100) | 1686 | 56% | 0.90 | 0.44 | 0.13 | 1.29 | 21% | 15% | 3.06 |
| n = 5p (at least 250) | 1686 | 62% | 0.87 | 0.46 | 0.11 | 1.58 | 21% | 18% | 3.06 |

## By the largest VIF of the correlation matrix

| group | designs | ada better than uniLasso | reversed signals | ... that are bad twists | ... with z >= 1 | null bad twists | designs with >= 0.5 reversed bad twists | ... and ada better | sign conflicts (population) |
|---|---|---|---|---|---|---|---|---|---|
| max VIF < 5 | 984 | 55% | 0.35 | 0.15 | 0.08 | 0.65 | 8% | 7% | 1.23 |
| 5-20 | 972 | 59% | 0.79 | 0.38 | 0.14 | 1.56 | 22% | 17% | 3.02 |
| 20-100 | 678 | 58% | 1.26 | 0.67 | 0.16 | 1.83 | 27% | 20% | 3.97 |
| >= 100 | 738 | 64% | 1.36 | 0.72 | 0.12 | 1.97 | 34% | 25% | 4.72 |

## By data origin

| group | designs | ada better than uniLasso | reversed signals | ... that are bad twists | ... with z >= 1 | null bad twists | designs with >= 0.5 reversed bad twists | ... and ada better | sign conflicts (population) |
|---|---|---|---|---|---|---|---|---|---|
| real binomial | 1218 | 62% | 1.38 | 0.71 | 0.18 | 2.12 | 33% | 23% | 4.32 |
| real gaussian |  966 | 62% | 0.97 | 0.47 | 0.14 | 1.52 | 23% | 19% | 3.69 |
| sign binomial |  270 | 51% | 0.16 | 0.06 | 0.02 | 0.46 | 2% | 2% | 0.82 |
| sign gaussian |  918 | 53% | 0.34 | 0.20 | 0.04 | 0.74 | 10% | 8% | 1.39 |

## Best design of each correlation matrix (adalasso_uni better baseline when possible)

| source | p | max VIF | coefficients | n | SNR | sign conflicts | ada RPE | uniLasso RPE | reversed | reversed bad twists | ... z >= 1 | null bad twists |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| real:binomial:mushroom | 85 | 926.59 | dense_norm2 | 425 |  5 | 18 | 0.23 | 0.43 | 13.35 | 9.00 | 0.25 | 0.00 |
| real:binomial:Singh2002 | 60 | 12.70 | ridge1 | 120 | 20 | 18 | 0.98 | 1.50 | 9.75 | 5.65 | 2.50 | 0.00 |
| real:binomial:Golub1999 | 60 | 23.23 | ridge1 | 300 |  5 | 17 | 0.22 | 0.27 | 8.20 | 5.60 | 0.55 | 0.00 |
| real:gaussian:Koussounadis2014 | 60 | 81.17 | dense_norm2 | 120 | 20 | 19 | 1.02 | 2.54 | 8.90 | 5.40 | 1.55 | 0.00 |
| real:gaussian:superconductor | 77 | 4274.19 | dense_norm2 | 385 | 20 | 32 | 0.21 | 2.18 | 10.60 | 5.35 | 0.85 | 0.00 |
| sign:gaussian:GrowthData | 51 | 3629.45 | dense_norm1 | 255 | 20 | 18 | 0.21 | 1.85 | 8.55 | 5.25 | 0.25 | 0.00 |
| real:gaussian:whoari | 66 | 19.59 | ridge1 | 330 |  5 | 22 | 0.26 | 0.32 | 9.85 | 5.20 | 1.55 | 0.00 |
| real:binomial:arcene | 60 | 78.35 | ridge1 | 300 |  5 | 16 | 0.26 | 0.71 | 7.25 | 4.95 | 0.90 | 0.00 |
| real:binomial:drug_induced_autoimmunity | 57 | 2279.87 | dense_norm2 | 285 |  5 | 15 | 0.22 | 0.31 | 7.60 | 4.85 | 0.70 | 0.00 |
| real:gaussian:Scheetz2006 | 60 | 25.40 | dense_norm1 | 120 |  5 | 19 | 0.77 | 1.03 | 7.10 | 4.75 | 1.10 | 0.00 |
| real:binomial:sonar | 60 | 39.33 | ridge1 | 120 | 20 | 18 | 0.68 | 1.19 | 6.85 | 4.70 | 1.15 | 0.00 |
| real:binomial:lsvt_voice_rehabilitation | 43 | 3059.77 | dense_norm1 | 250 | 20 | 11 | 0.17 | 0.28 | 6.30 | 4.35 | 0.25 | 0.00 |
| real:gaussian:brca1 | 60 | 4.32 | dense_norm1 | 120 |  5 | 13 | 1.04 | 1.12 | 7.95 | 4.25 | 1.45 | 0.00 |
| real:binomial:spectf_heart | 44 | 13.06 | dense_norm2 | 100 | 20 | 17 | 0.79 | 3.27 | 6.20 | 3.75 | 2.35 | 0.00 |
| real:binomial:glcamd | 60 | 31.59 | ridge1 | 120 | 20 |  4 | 1.06 | 1.39 | 5.20 | 3.70 | 1.15 | 0.00 |
| real:gaussian:Rhee2006 | 60 | 2.54 | ridge1 | 120 | 20 | 14 | 1.06 | 1.37 | 6.40 | 3.45 | 2.15 | 0.00 |
| real:binomial:spambase | 57 | 132.76 | dense_norm2 | 114 |  5 |  4 | 0.93 | 0.94 | 5.75 | 3.40 | 0.90 | 0.00 |
| real:binomial:qsar_biodegradation | 41 | 180.26 | ridge1 | 100 | 20 | 10 | 0.69 | 0.77 | 5.60 | 3.30 | 0.85 | 0.00 |
| real:binomial:Scherzer2007 | 60 | 8.35 | ridge1 | 120 | 20 | 12 | 0.98 | 1.21 | 4.60 | 2.95 | 2.25 | 0.00 |
| real:binomial:german_credit | 48 | 14.90 | dense_norm1 | 100 |  5 |  3 | 0.95 | 0.97 | 4.45 | 2.95 | 1.65 | 0.00 |
| real:gaussian:qsar_tid11_top500 | 60 | 2.03 | dense_norm1 | 120 | 20 | 11 | 1.04 | 2.51 | 5.50 | 2.95 | 1.90 | 0.00 |
| real:binomial:bone_marrow_transplant | 39 | 32.78 | dense_norm2 | 100 |  5 |  6 | 0.62 | 0.80 | 4.45 | 2.80 | 0.60 | 0.00 |
| real:binomial:breast_cancer_wisconsin_diagnostic | 30 | 3806.12 | dense_norm1 | 100 | 20 |  8 | 0.40 | 0.71 | 4.10 | 2.70 | 0.35 | 0.00 |
| real:binomial:ionosphere | 33 | 7.11 | dense_norm1 | 100 |  5 | 11 | 0.57 | 0.93 | 3.15 | 2.40 | 0.75 | 0.00 |
| real:binomial:credit_approval | 35 | 15.48 | ridge1 | 100 | 20 |  7 | 0.49 | 0.52 | 3.85 | 2.30 | 0.85 | 0.00 |
| sign:gaussian:equity_premium_macro_tech | 26 | 188.01 | prior_unif2 | 100 | 20 |  3 | 0.44 | 0.75 | 2.50 | 2.30 | 1.20 | 0.40 |
| real:gaussian:diamond | 23 | 57.52 | ridge1 | 100 | 20 | 13 | 0.32 | 0.92 | 3.95 | 2.20 | 0.80 | 0.00 |
| real:binomial:breast_cancer | 31 | 68.02 | dense_norm1 | 100 |  5 |  2 | 0.46 | 0.62 | 3.15 | 2.15 | 0.50 | 0.00 |
| real:binomial:congressional_voting | 32 | 5.96 | dense_norm2 | 100 |  5 |  6 | 0.46 | 0.68 | 3.00 | 2.05 | 0.35 | 0.00 |
| real:binomial:chronic_kidney_disease | 24 | 8.06 | dense_norm2 | 250 |  1 |  8 | 0.13 | 0.30 | 3.05 | 2.00 | 0.95 | 0.00 |
| real:gaussian:miami | 28 | 48.71 | dense_norm1 | 100 |  5 |  9 | 0.36 | 0.47 | 4.10 | 1.90 | 0.10 | 0.00 |
| real:binomial:image_segmentation_brickface | 14 | 2635.28 | ridge1 | 100 |  5 |  3 | 0.19 | 0.48 | 2.50 | 1.80 | 0.30 | 0.00 |
| real:gaussian:elevator | 16 | 485.63 | ridge1 | 250 |  1 |  7 | 0.08 | 0.28 | 3.60 | 1.70 | 0.00 | 0.00 |
| real:binomial:heart_disease_cleveland | 18 | 5.91 | dense_norm1 | 250 |  1 |  3 | 0.09 | 0.11 | 1.65 | 1.40 | 0.35 | 0.00 |
| real:gaussian:computer | 21 | 18.89 | ridge1 | 100 | 20 |  6 | 0.23 | 0.39 | 2.90 | 1.40 | 0.35 | 0.00 |
| sign:gaussian:BostonHousing2 | 12 | 9.00 | dense_norm1 | 100 |  5 |  1 | 0.14 | 0.26 | 1.40 | 1.40 | 0.15 | 0.00 |
| real:binomial:parkinsons | 20 | 740.99 | dense_norm2 | 250 | 20 |  5 | 0.09 | 0.34 | 1.55 | 1.30 | 0.05 | 0.00 |
| real:gaussian:naval | 13 | 944.56 | ridge1 | 250 | 20 |  3 | 0.07 | 0.08 | 1.55 | 1.25 | 0.20 | 0.00 |
| real:binomial:support | 25 | 16.21 | dense_norm2 | 100 |  5 |  1 | 0.38 | 0.41 | 1.85 | 1.20 | 0.45 | 0.00 |
| sign:gaussian:Computers |  9 | 4.84 | dense_norm1 | 250 |  1 |  1 | 0.06 | 0.07 | 1.25 | 1.15 | 0.15 | 0.00 |
| real:gaussian:pakinson | 16 | 174.69 | dense_norm2 | 250 |  5 |  7 | 0.06 | 0.46 | 1.60 | 1.10 | 0.15 | 0.00 |
| real:gaussian:pollution | 15 | 104.98 | ridge1 | 250 |  5 |  5 | 0.08 | 0.13 | 1.95 | 1.10 | 0.05 | 0.00 |
| sign:gaussian:equity_premium_macro | 12 | 82.55 | ridge1 | 100 |  5 |  0 | 0.19 | 0.28 | 1.00 | 1.00 | 0.15 | 0.00 |
| real:gaussian:protein |  9 | 424.85 | dense_norm1 | 250 |  1 |  4 | 0.05 | 0.30 | 1.70 | 0.90 | 0.05 | 0.00 |
| sign:gaussian:pension401k | 11 | 2.52 | ridge1 | 250 |  1 |  3 | 0.05 | 0.08 | 1.60 | 0.85 | 0.10 | 0.00 |
| real:binomial:climate_model_crashes | 18 | 1.00 | dense_norm1 | 100 | 20 |  1 | 0.26 | 0.31 | 1.25 | 0.75 | 0.05 | 0.00 |
| sign:binomial:mroz | 13 | 8.91 | ridge1 | 100 |  1 |  4 | 0.14 | 0.17 | 1.70 | 0.75 | 0.05 | 0.00 |
| real:gaussian:Concrete_Data |  8 | 7.49 | dense_norm1 | 100 |  5 |  1 | 0.10 | 0.13 | 0.75 | 0.70 | 0.20 | 0.00 |
| sign:gaussian:CASchools |  9 | 5.85 | dense_norm1 | 250 |  1 |  1 | 0.04 | 0.09 | 0.60 | 0.60 | 0.00 | 0.00 |
| sign:gaussian:ceosal2 |  8 | 3.62 | dense_norm1 | 250 |  1 |  3 | 0.04 | 0.07 | 0.70 | 0.60 | 0.15 | 0.00 |
| real:binomial:ilpd | 10 | 10.28 | dense_norm1 | 250 |  5 |  2 | 0.06 | 0.07 | 0.75 | 0.55 | 0.05 | 0.00 |
| real:binomial:wine_class2 | 13 | 7.03 | dense_norm1 | 100 |  1 |  3 | 0.19 | 0.19 | 0.90 | 0.50 | 0.15 | 0.00 |
| real:gaussian:debutanizer |  7 | 61.19 | ridge1 | 250 |  1 |  1 | 0.04 | 0.06 | 0.65 | 0.50 | 0.00 | 0.00 |
| real:gaussian:energy_efficiency |  7 | 201.53 | dense_norm2 | 250 |  5 |  0 | 0.03 | 0.03 | 0.50 | 0.50 | 0.10 | 0.00 |
| sign:gaussian:Auto |  8 | 22.94 | dense_norm2 | 100 |  5 |  2 | 0.10 | 0.14 | 0.95 | 0.50 | 0.05 | 0.00 |
| sign:gaussian:CPS1985 | 15 | 2.47 | dense_norm1 | 100 |  5 |  1 | 0.20 | 0.24 | 0.95 | 0.45 | 0.00 | 0.00 |
| sign:gaussian:prostate |  8 | 3.10 | dense_norm2 | 250 |  1 |  2 | 0.03 | 0.05 | 0.85 | 0.45 | 0.00 | 0.00 |
| sign:binomial:CreditCard |  9 | 1.45 | ridge1 | 100 |  5 |  1 | 0.12 | 0.20 | 0.75 | 0.40 | 0.10 | 0.00 |
| sign:binomial:HMDA | 13 | 2.66 | dense_norm2 | 100 |  1 |  2 | 0.17 | 0.17 | 1.15 | 0.35 | 0.05 | 0.00 |
| sign:gaussian:Cigar |  6 | 3.72 | dense_norm2 | 100 |  5 |  2 | 0.10 | 0.11 | 0.45 | 0.35 | 0.00 | 0.00 |
| real:binomial:breast_cancer_wisconsin_original |  9 | 7.19 | dense_norm1 | 250 |  1 |  2 | 0.05 | 0.39 | 0.30 | 0.30 | 0.30 | 0.00 |
| real:gaussian:airfoil_self_noise |  5 | 3.44 | sparse_norm1 | 100 |  5 |  0 | 0.08 | 0.08 | 0.35 | 0.30 | 0.00 | 0.60 |
| sign:gaussian:HousePrices | 11 | 1.48 | dense_norm2 | 100 |  1 |  1 | 0.16 | 0.17 | 0.75 | 0.30 | 0.05 | 0.00 |
| sign:gaussian:smoke |  7 | 34.06 | dense_norm2 | 100 |  5 |  0 | 0.08 | 0.09 | 0.30 | 0.30 | 0.00 | 0.00 |
| sign:gaussian:winequality_red | 11 | 7.77 | dense_norm1 | 100 |  5 |  1 | 0.15 | 0.16 | 0.65 | 0.30 | 0.05 | 0.00 |
| real:binomial:heart_failure | 11 | 1.34 | dense_norm2 | 100 |  1 |  1 | 0.14 | 0.17 | 0.70 | 0.25 | 0.05 | 0.00 |
| real:gaussian:insurance |  8 | 1.65 | ridge1 | 100 | 20 |  2 | 0.10 | 0.11 | 0.85 | 0.20 | 0.15 | 0.00 |
| sign:binomial:SwissLabor |  7 | 80.81 | dense_norm1 | 100 | 20 |  0 | 0.07 | 0.11 | 0.20 | 0.20 | 0.00 | 0.00 |
| real:gaussian:cahousing |  8 | 9.30 | dense_norm2 | 100 |  5 |  2 | 0.10 | 0.12 | 0.30 | 0.15 | 0.00 | 0.00 |
| real:gaussian:kin8nm |  8 | 1.00 | dense_norm1 | 250 |  1 |  0 | 0.04 | 0.04 | 0.30 | 0.10 | 0.30 | 0.00 |
| real:gaussian:power_plant |  4 | 5.98 | dense_norm1 | 100 |  1 |  0 | 0.06 | 0.24 | 0.10 | 0.10 | 0.10 | 0.00 |
| sign:binomial:Pima |  7 | 1.97 | ridge1 | 100 |  1 |  1 | 0.10 | 0.10 | 0.40 | 0.10 | 0.05 | 0.00 |
| sign:gaussian:bwght |  8 | 1.82 | dense_norm1 | 100 |  1 |  1 | 0.10 | 0.17 | 0.50 | 0.10 | 0.05 | 0.00 |
| sign:gaussian:Journals |  5 | 2.28 | dense_norm2 | 100 |  1 |  2 | 0.07 | 0.10 | 0.25 | 0.05 | 0.00 | 0.00 |

## Pilot designs

| source | p | max VIF | coefficients | n | SNR | sign conflicts | ada RPE | uniLasso RPE | reversed | reversed bad twists | ... z >= 1 | null bad twists |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| real:binomial:mushroom | 85 | 926.59 | dense_norm2 | 425 |  5 | 18 | 0.23 | 0.43 | 13.35 | 9.00 | 0.25 | 0.00 |
| real:binomial:Singh2002 | 60 | 12.70 | ridge1 | 120 | 20 | 18 | 0.98 | 1.50 | 9.75 | 5.65 | 2.50 | 0.00 |
| real:binomial:Golub1999 | 60 | 23.23 | ridge1 | 300 |  5 | 17 | 0.22 | 0.27 | 8.20 | 5.60 | 0.55 | 0.00 |
| real:gaussian:Koussounadis2014 | 60 | 81.17 | dense_norm2 | 120 | 20 | 19 | 1.02 | 2.54 | 8.90 | 5.40 | 1.55 | 0.00 |
| real:gaussian:superconductor | 77 | 4274.19 | dense_norm2 | 385 | 20 | 32 | 0.21 | 2.18 | 10.60 | 5.35 | 0.85 | 0.00 |
| sign:gaussian:GrowthData | 51 | 3629.45 | dense_norm1 | 255 | 20 | 18 | 0.21 | 1.85 | 8.55 | 5.25 | 0.25 | 0.00 |
| real:gaussian:whoari | 66 | 19.59 | ridge1 | 330 |  5 | 22 | 0.26 | 0.32 | 9.85 | 5.20 | 1.55 | 0.00 |
| real:binomial:arcene | 60 | 78.35 | ridge1 | 300 |  5 | 16 | 0.26 | 0.71 | 7.25 | 4.95 | 0.90 | 0.00 |
| real:binomial:sonar | 60 | 39.33 | ridge1 | 120 | 20 | 18 | 0.68 | 1.19 | 6.85 | 4.70 | 1.15 | 0.00 |
| real:gaussian:Scheetz2006 | 60 | 25.40 | ridge1 | 120 | 20 | 18 | 0.66 | 0.97 | 6.35 | 4.35 | 0.35 | 0.00 |
| sign:gaussian:equity_premium_macro_tech | 26 | 188.01 | prior_unif2 | 100 | 20 |  3 | 0.44 | 0.75 | 2.50 | 2.30 | 1.20 | 0.40 |
| sign:gaussian:equity_premium_macro | 12 | 82.55 | prior_unif1 | 100 |  5 |  0 | 0.14 | 0.19 | 0.65 | 0.65 | 0.05 | 0.25 |
| real:binomial:spectf_heart | 44 | 13.06 | sparse_unif1 | 250 | 20 |  1 | 0.18 | 2.87 | 0.00 | 0.00 | 0.00 | 12.85 |
| real:gaussian:brca1 | 60 | 4.32 | sparse_unif1 | 300 | 20 |  0 | 0.14 | 0.17 | 0.00 | 0.00 | 0.00 | 11.85 |
| sign:gaussian:BostonHousing2 | 12 | 9.00 | dense_norm1 | 100 |  5 |  1 | 0.14 | 0.26 | 1.40 | 1.40 | 0.15 | 0.00 |
| sign:gaussian:Computers |  9 | 4.84 | dense_norm1 | 250 |  1 |  1 | 0.06 | 0.07 | 1.25 | 1.15 | 0.15 | 0.00 |
