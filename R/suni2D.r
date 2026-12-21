#' Fit a two-dimensional univariate-guided regression grid
#'
#' Build univariate transformed predictors, solve the selected penalty grid, and
#'   reconstruct coefficients on the original predictor scale.
#'
#' @details Consider a linear regression problem \eqn{y = X\gamma + \epsilon},
#' where \eqn{X} is of dimension \eqn{n\times p}, \eqn{y} is a length-n vector,
#' and \eqn{\epsilon} is a length-n random noise with zero mean.
#'   The aim is that the sign of the coefficients \eqn{\gamma_j} to have higher
#'   chance of conforming the underlying truth while maintaining high
#'   prediction accuracy. As the underlying truth might not be available or the
#'   variable itself does not carry sign-specific information, the univariate
#'   slope can act as a good prior for the sign. Users are allowed to input
#'   their own prior for certain variables that may carry sign-specific
#'   meanings. In the code, the sign priors are denoted as \code{beta}.
#'
#'   For nonconstant predictors without priors, beta is the univariate
#'   slope: correlation of \eqn{X_j} and \eqn{y} times \eqn{sd(y)/sd(x)}.
#'   Supplied priors \eqn{p_s} are read as standardized coefficients (see
#'   \code{prior.scale}) and become
#'   \eqn{\beta_s = \frac{\kappa}{\operatorname{med}_k|p_k|}\, p_s\,
#'   \frac{\operatorname{sd}(y)}{\operatorname{sd}(X_s)}}, with the median of
#'   priors over the nonzero supplied priors (an NA prior median is replaced
#'   by 1). The anchor \eqn{\kappa} is the largest absolute correlation
#'   \eqn{\max_j|\operatorname{Cor}(X_j,y)|} over nonconstant predictors
#'   (\code{prior.anchor = "max"}, default) or their median (\code{"median"}).
#'   On the standardized scale a prior of median size thus gets the weight of
#'   the strongest marginal predictor: with \code{standardize = FALSE} its
#'   L1 weight \eqn{1/\kappa} is the smallest any predictor gets, so a sign
#'   prior never makes a predictor harder to select than its own univariate
#'   slope would. Only the relative sizes of the priors matter: a single
#'   prior, or priors of equal size, carry sign information only, and a prior
#'   much smaller than the others marks a coefficient expected to be near
#'   zero, which is heavily penalized, not a weak belief in its sign. With
#'   \code{standardize = TRUE} the magnitudes of all \eqn{\beta_j} cancel and
#'   only their signs are used. With \code{prior.anchor = "none"} the priors
#'   are not rescaled: \eqn{\beta_s = p_s\operatorname{sd}(y)/
#'   \operatorname{sd}(X_s)}, the supplied standardized coefficient taken
#'   at face value (\eqn{\beta_s = p_s} for \code{prior.scale = "raw"}).
#'
#'   \code{beta = "lasso"} or \code{"ridge"} derives the priors from the
#'   data: they are the coefficients, on the original scale, of a lasso or a
#'   ridge regression of y on X (logistic for \code{family = "binomial"}),
#'   each tuned by K-fold cross-validation (see \code{prior.control}). The
#'   lasso is fitted by \code{\link{cv.sulnet}} with penalty factors
#'   \code{pf1}; the ridge, with penalty \eqn{(\lambda/2)\sum_j
#'   \operatorname{pf2}_j b_j^2}, in closed form (Gaussian) or by Newton's
#'   method (binomial) over a path of at least 100 \eqn{\lambda} values.
#'   \code{"enet"} adds the fixed quadratic penalty
#'   \eqn{(\lambda_2/2)\sum_j b_j^2} to the lasso (\code{prior.control$lambda2}),
#'   and \code{"relaxed"} refits the lasso's support without penalty (least
#'   squares or logistic regression). All use \code{intercept}; the ridge
#'   standardizes the predictors and the others follow \code{standardize},
#'   unless \code{prior.control$standardize} is set. Excluded predictors get
#'   no prior. A warning says when the first-stage cross-validation found no
#'   signal: the ridge chose the largest \eqn{\lambda} of its path (its
#'   coefficients are then close to \eqn{X'y}, the univariate direction), or
#'   the lasso kept no predictor. With \code{prior.control$sign} the priors keep their
#'   data-derived sizes and take the supplied signs. The coefficients are then treated as raw priors
#'   (\code{prior.scale} is ignored). A predictor the lasso sets to zero
#'   falls back to its univariate slope, so \code{prior.anchor} sets how
#'   much more weight a lasso-selected predictor gets. By default
#'   (\code{"max"}) the lasso-selected predictors take precedence: the
#'   median of their standardized coefficients gets the largest univariate
#'   correlation. With \code{"none"} the lasso's standardized coefficients
#'   and the univariate standardized slopes are used side by side at their
#'   own sizes. The lasso's coefficients are partial and shrunken, so they
#'   are often smaller than the marginal slopes, and the predictors the
#'   lasso sets to zero can then be cheaper to select than those it keeps.
#'   The ridge gives every
#'   predictor a prior, so the anchors multiply all
#'   \eqn{\beta_j} by the same factor, which the automatic grids absorb: they
#'   give the same full-data fits and differ only through the factor of
#'   each training fold in \code{\link{cv.suni2D}}.
#'   It then constructs \eqn{F_{ij} = X_{ij}\beta_j +
#'   \beta_{0j}}, where \eqn{\beta_{0j} = \operatorname{mean}(y - X_j\beta_j)}.
#'
#'   The standardized weights \eqn{w_j = \beta_j\operatorname{sd}(X_j)/
#'   \operatorname{sd}(y)} (the rescaled priors and the univariate
#'   correlations; binomial: \eqn{\beta_j\operatorname{sd}(X_j)}) span at
#'   most five orders of magnitude: a nonzero \eqn{w_j} smaller than
#'   \eqn{10^{-5}\max_k|w_k|} is raised to that size with its sign kept, and
#'   a warning counts the raised priors. Otherwise \eqn{F_j} would be the
#'   constant \eqn{\bar y} plus a variation of relative size \eqn{|w_j|},
#'   partly lost to rounding. With the default \code{lambda.factor} such a
#'   predictor practically cannot enter the fit either way, so the floor
#'   leaves ordinary fits unchanged. (The binomial maximum skips univariate
#'   fits that did not converge.)
#'
#'   For \code{family = "binomial"}, \eqn{\beta_j} and \eqn{\beta_{0j}} are the
#'   slope and intercept of the univariate logistic regression of y on
#'   \eqn{X_j}. If that fit does not converge (typically under separation) its
#'   last iterate is used and a warning names the predictor. Supplied priors
#'   \eqn{p_s} become \eqn{p_s \kappa / (\operatorname{med}_k|p_k|\,
#'   \operatorname{sd}(X_s))}, where \eqn{\kappa} is the largest (or, with
#'   \code{prior.anchor = "median"}, the median) absolute standardized
#'   univariate logistic slope \eqn{|\beta_j \operatorname{sd}(X_j)|} over
#'   nonconstant predictors, and their \eqn{\beta_{0s}} is the logistic
#'   intercept fitted with that slope held fixed. The largest slope skips the
#'   fits that did not converge, whose slopes are inflated, unless none
#'   converged.
#'   The native solver optionally centers/scales F and returns theta on its
#'   input scale. Reconstruction uses \eqn{\gamma_j = \beta_j\theta_j} and
#'   \eqn{\gamma_0 = \theta_0 + \sum_j \beta_{0j}\theta_j}; disabling the
#'   penalized intercept does not remove the first-stage offsets.
#'
#' The general loss function is \eqn{\frac{1}{2n}\lVert y-F\theta\rVert_2^2
#' +\zeta\sum_{j=1}^p \operatorname{pf1}_j\|\theta_j\|
#' +\tau\sum_{j=1}^p \operatorname{pf3}_j(\theta_j)_-
#' +\frac{\lambda_2}{2}\sum_{j=1}^p \operatorname{pf2}_j\theta_j^2,}
#' where \eqn{(t)_-=\max(-t,0)} is the negative part and the intercept is left
#' out of the notation. For \code{family = "binomial"} the first term is the
#' mean logistic loss \eqn{\frac{1}{n}\sum_i \log(1 + e^{-y_i(\theta_0 +
#' F_i\theta)})} with \eqn{y_i \in \{-1, 1\}}. Two penalty parameterizations
#' are provided: zeta-tau and lambda-alpha.
#'
#' In zeta-tau coordinates, the positive threshold is zeta * pf1 and the negative
#'   threshold is zeta * pf1 + tau * pf3. In lambda-alpha coordinates they are
#'   lambda * (1 - alpha) * pf1 and lambda * alpha * pf3. The quadratic
#'   coordinate denominator adds lambda2 * pf2. These descriptions follow the
#'   native updates without imposing a loss-normalization convention. With
#'   \code{standardize = TRUE} the penalties act on the standardized columns of
#'   F, so on the scale of F they are effectively multiplied by the column
#'   scale: pf1 and pf3 by \eqn{\operatorname{sd}(F_j)} and pf2 by
#'   \eqn{\operatorname{sd}(F_j)^2}. The reported zeta-tau coordinates of a
#'   lambda-alpha path (\code{penalty.path}) assume equal side factors: the
#'   extra negative penalty is lambda * (2 * alpha - 1). They are not a
#'   general conversion for unequal pf1 and pf3. In particular alpha = 0.5
#'   gives symmetric thresholds with equal side factors, and alpha = 1 gives a
#'   zero positive-side threshold. \code{alpha = 1} is not recommended in high
#'   dimension cases.
#'
#' For \code{method = "lambda_alpha"} the default grid is a ratio grid: cell
#'   \eqn{(k, m)} has \eqn{\lambda_{km} = \zeta_k(1 + r_m)} and
#'   \eqn{\alpha_m = r_m/(1 + r_m)}, so every row k has the positive
#'   multiplier \eqn{\zeta_k} and the alphas set the threshold ratio
#'   \eqn{r = \alpha/(1 - \alpha)} of the negative to the positive multiplier
#'   (pf3 to pf1 aside). \code{lambda} is then an \code{nlambda} by
#'   \code{nalpha} matrix, one lambda path per alpha. The zeta grid is that of
#'   \code{"zeta_tau"}. The solver first fits the sign-constrained limit
#'   \eqn{\alpha \to 1} (no predictor with a positive pf3 takes the penalized
#'   sign) down the zeta grid; its KKT conditions give for every row the
#'   saturation ratio \eqn{T_k/\zeta_k}, where \eqn{T_k} is the smallest
#'   negative multiplier at which that fit is the solution, so every larger
#'   alpha in the row gives the same fit. With \eqn{r_{max} = 1 +
#'   \max_k T_k/\zeta_k} (2 if that maximum is 0), the \code{nalpha} ratios
#'   run geometrically from \eqn{r_1 = 1} (\eqn{\alpha_1 = 1/2}, the
#'   symmetric lasso) to \eqn{r_{max}}. The largest alpha is the
#'   sign-constrained fit, labelled with \eqn{r_{max}}: on the full data it
#'   is the lambda-alpha fit at that alpha. Rows whose sign-constrained fit
#'   was not computed (\code{pmax}, the pass limit, or a binomial path that
#'   stopped) are dropped. Every row's saturation alpha
#'   \eqn{\max\{1/2, T_k/(\zeta_k + T_k)\}} is returned as \code{alpha.sat}.
#'   A supplied \code{alpha} with \code{lambda = NULL} gives the ratio grid
#'   of those alphas on the automatic zeta grid; a supplied lambda matrix
#'   with its alphas (such as \code{fit$lambda} and \code{fit$alpha}, which
#'   \code{\link{cv.suni2D}} refits in every fold) is refitted as given, the
#'   largest alpha as that alpha. A supplied lambda vector with \code{alpha}
#'   gives the rectangle of every lambda at every alpha.
#'
#' Rectangular lambda-alpha grids are traversed level by level: every alpha
#'   within each decreasing lambda. Warm starts copy a previously computed
#'   model with componentwise stronger side penalties when available. A ratio
#'   grid is traversed by columns: the column of the largest alpha down the
#'   zeta grid, then the columns from the next largest alpha to the smallest.
#'   Each cell starts from the nearer of its neighbour with the next larger
#'   alpha in the same row and the previous row of the same alpha, measured
#'   by the larger log ratio of the positive and the negative multipliers
#'   (each negative multiplier capped at its row's saturation value). The
#'   returned coefficient lists use grid order (one element per alpha);
#'   penalty.path records the actual traversal of the computed cells. Positive
#'   native error codes stop; negative codes warn and return partial output. A
#'   cell whose active set would exceed \code{pmax} is skipped and the
#'   traversal continues; cells that would warm-start from it start from zero
#'   (binomial fits first try the previous first-coordinate value of the same
#'   second-coordinate value). When the pass limit is reached the traversal
#'   stops (binomial fits stop only the second-coordinate value concerned; see
#'   \code{maxit}). Uncomputed grid cells have missing intercepts, zero sparse
#'   slope placeholders and df 0.
#'
#' For \code{family = "binomial"} each cell is solved by iteratively
#'   reweighted least squares, as in glmnet: the logistic loss is replaced by
#'   its quadratic approximation at the current fit, with weights
#'   \eqn{p_i(1 - p_i)/n}, and coordinate descent solves the penalized
#'   weighted least-squares problem. Fitted probabilities within
#'   \eqn{10^{-9}} of 0 or 1 are set to 0 or 1 and get zero weight. Along the
#'   first coordinate, each second-coordinate value stops early once its fit
#'   saturates, as glmnet stops its lambda path: after a cell whose total
#'   weight is numerically zero, or, from its fifth computed cell on, after a
#'   cell whose deviance ratio \eqn{1 - D/D_0} exceeds 0.999. Its remaining
#'   cells are uncomputed. glmnet's rule of stopping once the deviance ratio
#'   stops growing is not used, because with a nearly unpenalized side
#'   (\code{alpha} near 1) the deviance can stay flat over
#'   several cells and then rise again. Unlike glmnet, the rules also apply to
#'   a supplied grid, so the training-fold fits of \code{cv.suni2D}, which
#'   reuse the full-data grid, stop as well.
#'
#'   The first value of an automatically generated zeta grid (also the
#'   positive multiplier of the first row of the lambda-alpha ratio grid) is
#'   the smallest value with all coefficients zero at symmetric thresholds,
#'   raised by a relative \eqn{10^{-9}} so that rounding cannot leave a tiny
#'   nonzero coefficient. Excluded predictors do not affect the automatic
#'   grids.
#'
#'   For \code{method = "zeta_tau"} the automatic tau grid comes from the
#'   sign-constrained fits (tau = Inf: \eqn{\theta_j \ge 0} for every
#'   predictor with a positive \code{pf3}), which the solver fits first, along
#'   the zeta grid. At each zeta the KKT conditions give the saturation value
#'   \eqn{\tau_{sat}(\zeta)}, the smallest tau at which the sign-constrained
#'   fit is the solution; larger tau values give that same fit. The
#'   saturation values are returned as \code{tau.sat}, and \code{tau.grid}
#'   turns them into tau values:
#'   \describe{
#'     \item{\code{"rectangular"}}{(default) One tau sequence for every zeta:
#'       tau = Inf (the sign-constrained fit), then \code{ntau} - 2 values
#'       falling geometrically from one step below \eqn{\tau_{max} = (1 +
#'       10^{-6})\max_\zeta \tau_{sat}(\zeta)} to \code{lambda.factor} times
#'       \eqn{\tau_{max}}, then 0. If \eqn{\tau_{max} = 0}, tau has no effect
#'       and the grid is the single value 0.}
#'     \item{\code{"negative_threshold"}}{Tau values that depend on zeta.
#'       Every zeta row has \code{ntau} positions \eqn{m = M, \ldots, 0},
#'       \eqn{M} = \code{ntau} - 1: tau = Inf at \eqn{m = M}, 0 at \eqn{m = 0},
#'       and in between \eqn{\tau_m = (\zeta/\kappa)\{(1 +
#'       \kappa\tau_{sat}(\zeta)/\zeta)^{m/M} - 1\}}, so that the negative
#'       threshold \eqn{\zeta + \kappa\tau} runs geometrically from
#'       \eqn{\zeta} to \eqn{\zeta + \kappa\tau_{sat}(\zeta)}. \eqn{\kappa} is
#'       the median of \code{pf3}/\code{pf1} over the predictors with both
#'       positive (1 for unit factors). \code{tau} is then a zeta by position
#'       matrix, which every training fold of \code{\link{cv.suni2D}} refits
#'       as it is.}
#'   }
#'   In simulations the two grids chose equally good penalties. The
#'   negative-threshold grid places every point where the fits differ, at a
#'   somewhat larger cost per tau value; the rectangular grid repeats the
#'   sign-constrained fit at every tau above
#'   \eqn{\tau_{sat}(\zeta)}. A supplied \code{tau} vector is used for every
#'   zeta, as given; a supplied matrix gives every zeta its own row. Every
#'   zeta-tau fit, supplied grids included, returns \code{tau.sat} from the
#'   fits of its first tau column; when that column is a finite \eqn{\tau_1}
#'   it is at most \eqn{\tau_1}, since no larger tau was fitted.
#'
#' @param x Predictor matrix with observations in rows and predictors in
#'   columns; coerced to a dense matrix by the fitting function.
#' @param y Response with one observation per row of \code{x}. For
#'   \code{family = "binomial"}, any two-class vector (numeric, logical,
#'   character, or factor) without missing values; it is converted to a factor
#'   and the first level is coded -1 and the second +1.
#' @param beta Optional prior weights: a two-element list of predictor indices
#'   (or column names of \code{x}) and numeric values, or a length-p numeric
#'   vector. List indices must be whole numbers in 1, ..., p; out-of-range,
#'   fractional, unknown or duplicate entries are errors. Zero or NA priors
#'   fall back to data-derived slopes. See \code{prior.scale} for their units
#'   and Details for how they are rescaled. Alternatively \code{"lasso"},
#'   \code{"enet"}, \code{"relaxed"} or \code{"ridge"}: priors from a
#'   cross-validated first-stage fit (see Details and \code{prior.control}).
#' @param prior.control List of settings for a character \code{beta}:
#'   \code{nfolds} (default 10), the number of folds of the
#'   cross-validation that tunes the first-stage fit; \code{foldid}, fold
#'   labels for it (one per observation; otherwise folds are drawn at
#'   random, which uses the random number generator); \code{s},
#'   \code{"lambda.min"} (default) or \code{"lambda.1se"};
#'   \code{standardize}, whether the first stage standardizes the
#'   predictors (default \code{NULL}: \code{TRUE} for \code{"ridge"}, as
#'   \code{standardize} for the others);
#'   \code{lambda2} (default 0.01), the fixed quadratic penalty of
#'   \code{"enet"} relative to the median variance of the predictors on the
#'   solver's scale (a quarter of it for \code{"binomial"}); \code{sign}, an
#'   optional length-p vector of signs (e.g. from theory; 0 or NA for none)
#'   that replace the signs of the first-stage coefficients, a signed
#'   predictor with a zero coefficient taking the magnitude of its
#'   univariate slope; and \code{zero}, \code{"univariate"} (default: a
#'   predictor with a zero first-stage coefficient falls back to its
#'   univariate slope) or \code{"exclude"} (it is excluded from the fit).
#'   \code{\link{cv.suni2D}} sets \code{foldid} to its own folds, restricted
#'   to the training observations in each fold.
#' @param prior.scale Units of the nonzero priors in \code{beta}.
#'   \code{"standardized"} (default) reads them as standardized coefficients,
#'   on the scale of \eqn{\beta_j\operatorname{sd}(X_j)/\operatorname{sd}(y)}
#'   (\eqn{\beta_j\operatorname{sd}(X_j)} for \code{family = "binomial"}),
#'   like correlations. \code{"raw"} reads them as coefficients on the
#'   original scale of the predictors and response, such as the coefficients
#'   of a source study. They are multiplied by
#'   \eqn{\operatorname{sd}(X_j)/\operatorname{sd}(y)}
#'   (\eqn{\operatorname{sd}(X_j)} for \code{"binomial"}) of the data at hand
#'   before the rescaling in Details, so their relative sizes on the original
#'   scale are kept. Raw priors on constant predictors are dropped. With
#'   \code{standardize = TRUE} only the signs of the priors are used, so the
#'   choice does not matter.
#' @param prior.anchor Standardized weight given to a supplied prior of
#'   median size (see Details): \code{"max"}, the largest absolute
#'   univariate correlation (binomial: standardized logistic slope), or
#'   \code{"median"}, their median. With \code{"median"} the anchor is about
#'   the size of a null predictor's correlation in sparse problems, so priors
#'   are penalized like noise variables; it is kept for comparison.
#'   \code{"none"} uses the priors at their supplied size, without
#'   rescaling. Ignored without nonzero priors. The default is \code{"max"}
#'   for supplied priors and, for a character \code{beta}, \code{"max"}
#'   (\code{"lasso"}, \code{"enet"}, \code{"ridge"}) or \code{"none"}
#'   (\code{"relaxed"}). A ridge prior should not be used with \code{"none"}:
#'   its overall size follows the selected ridge penalty, which can differ by
#'   orders of magnitude between the training folds of
#'   \code{\link{cv.suni2D}}, so that the shared penalty grid may fit no fold.
#' @param sign.penalty Predictors that receive the negative-side penalty
#'   \code{pf3}. \code{"all"} (default) penalizes every coefficient whose sign
#'   is opposite to its first-stage weight \eqn{\beta_j}, whether that sign
#'   comes from a supplied prior or from the univariate fit. \code{"prior"}
#'   sets \code{pf3} to zero for predictors without a nonzero prior, so tau
#'   enforces only the user-supplied signs and the other predictors get the
#'   symmetric L1 penalty. Only for \code{method = "zeta_tau"}, where
#'   \code{pf3} multiplies the extra negative penalty; it needs at least one
#'   nonzero prior with a positive \code{pf3}.
#' @param method Penalty parameterization: \code{"zeta_tau"} (default) or
#'   \code{"lambda_alpha"}.
#' @param family Response family, \code{"gaussian"} or \code{"binomial"}.
#'   \code{"gaussian"} uses the least-squares grid routines; \code{"binomial"}
#'   uses the logistic first-stage fit and logistic grid routines.
#' @param nzeta Requested number of automatically generated zeta values; default
#'   100. Ignored when \code{zeta} or other \code{method} is supplied.
#' @param ntau Requested number of automatically generated tau values per
#'   zeta, including tau = Inf and 0; default 20, at least 3. Ignored when
#'   \code{tau} or other \code{method} is supplied.
#' @param nlambda Requested number of rows (zeta values) of the automatic
#'   lambda-alpha ratio grid; default 100, at least 3. Rows whose
#'   sign-constrained fit is missing are dropped (see Details). Ignored when
#'   \code{lambda} or other \code{method} is supplied.
#' @param nalpha Requested number of automatically generated alpha values,
#'   from 1/2 to the sign-constrained fit; default 20, at least 2. Ignored
#'   when \code{alpha} or other \code{method} is supplied.
#' @param lambda.factor Ratio controlling the lower end of an automatically
#'   generated penalty path; default 0.0001. With \code{standardize = FALSE},
#'   the zeta value at which predictor \eqn{j} enters scales with its squared
#'   marginal correlation, so 0.0001 spans roughly the range that 0.01 spans
#'   on a lasso path. It sets the lower end of the zeta grid (for zeta_tau
#'   and for the rows of the lambda-alpha ratio grid) and, with
#'   \code{tau.grid = "rectangular"}, the smallest positive tau relative to
#'   the largest. Values below 1e-6 are raised to 1e-6.
#' @param zeta Optional nonnegative zeta grid, sorted in decreasing order.
#' \code{NULL} requests an automatically generated grid of length \code{nzeta}.
#' @param tau Optional nonnegative tau grid, sorted in decreasing order and
#'   used for every zeta. \code{Inf} is allowed and is fitted as the hard sign
#'   constraint (no predictor with a positive \code{pf3} takes the penalized
#'   sign). A matrix gives tau values that depend on zeta: one row per value
#'   of \code{zeta}, which must then be supplied in strictly decreasing order,
#'   each row in decreasing order (for example \code{fit$tau} and
#'   \code{fit$zeta} of a negative-threshold fit, to refit its grid on other
#'   data). \code{NULL} requests an automatically generated grid of
#'   \code{ntau} values per zeta (see \code{tau.grid}).
#' @param tau.grid How the automatic zeta-tau tau grid is built when
#'   \code{tau} is \code{NULL}: \code{"rectangular"} (default), one tau
#'   sequence for every zeta, or \code{"negative_threshold"}, tau values that
#'   depend on zeta. See Details. Ignored for the other \code{method}s.
#' @param lambda Optional nonnegative finite lambda values, which need
#'   \code{alpha}. A vector is used for every alpha (a rectangular grid). A
#'   matrix with one column per alpha is a ratio grid: every row needs one
#'   positive threshold \code{lambda * (1 - alpha)} across its columns (to a
#'   relative \eqn{10^{-8}}), with rows in strictly decreasing order (for
#'   example \code{fit$lambda} and \code{fit$alpha} of an automatic fit, to
#'   refit its grid on other data). \code{NULL} requests the automatic ratio
#'   grid of \code{nlambda} rows (see Details).
#' @param alpha Optional alpha values in [0.5, 1]. alpha equal to 1 is
#'   rejected when n < p, and needs a lambda vector. With a lambda matrix,
#'   one value per column in strictly increasing order; otherwise they are
#'   sorted and deduplicated. With \code{lambda = NULL} they give the ratio
#'   grid of these alphas on the automatic zeta grid. \code{NULL} requests
#'   the automatic ratio grid of \code{nalpha} values.
#' @param lambda2 Nonnegative quadratic-penalty tuning parameter; the penalty
#'   is \eqn{(\lambda_2/2)\sum_j \operatorname{pf2}_j\theta_j^2}. Default zero.
#' @param pf1 Length-p positive-side/L1 penalty factors; default ones. Negative
#'   entries are truncated to zero by the solver and at least one positive entry
#'   is required.
#' @param pf2 Length-p quadratic penalty factors; default ones. Negative entries
#'   are truncated to zero and at least one positive entry is required even if
#'   lambda2 is zero.
#' @param pf3 Length-p negative-side penalty factors; default ones. Negative
#'   entries are truncated to zero and at least one positive entry is
#'   required. These multiply the extra negative penalty in zeta-tau and the
#'   entire negative threshold in lambda-alpha.
#' @param exclude Optional vector of one-based predictor indices to exclude from
#'   the penalized fit.
#' @param pmax Maximum active-set size allowed at each grid cell; default p.
#'   Cells that would exceed it are skipped (left uncomputed) with a warning.
#' @param standardize Whether the native solver scales the columns of F;
#'   default \code{FALSE}. With \code{FALSE} the penalties act on F as
#'   constructed, so the magnitudes of the first-stage weights \eqn{\beta_j}
#'   (univariate slopes and rescaled priors) act as adaptive-lasso weights,
#'   \eqn{1/|\beta_j|} on the original scale. With \code{TRUE} standardizing
#'   \eqn{F_j} removes \eqn{|\beta_j|}: only the signs of \eqn{\beta_j} are
#'   used and the fit is a sign-penalized lasso on the standardized
#'   predictors. Returned coefficients are on the original scale either way.
#' @param pf3.adjust Whether to multiply \code{pf3} by the standardized size
#'   \eqn{|\beta_j|\operatorname{sd}(X_j)/\operatorname{sd}(y)} of the
#'   first-stage weights (the absolute univariate correlation, or the rescaled
#'   prior); default \code{FALSE}. The extra negative penalty is then the same
#'   for every predictor on the standardized-coefficient scale, while the L1
#'   part keeps its univariate weights. The automatic tau grid uses the
#'   adjusted factors. Only for Gaussian \code{"zeta_tau"} fits with
#'   \code{standardize = FALSE}.
#' @param intercept Whether to fit an intercept in the penalized stage.
#'   Univariate preprocessing, when used, computes its own predictor-specific
#'   intercepts.
#' @param eps Convergence threshold for the native coordinate solver; default
#'   1e-8. Coordinate descent at a grid cell stops when the largest weighted
#'   squared change of a coefficient in a full pass is below \code{eps} times
#'   the null deviance per observation. For \code{"gaussian"} the null
#'   deviance per observation is the variance of \code{y} (the mean of
#'   \code{y^2} when \code{intercept = FALSE}), so fits are invariant to
#'   rescaling \code{y}, and each squared change is weighted by the mean
#'   square of its column of F on the solver's scale (the variance of
#'   \eqn{F_j} after centering, 1 for a standardized column; 1 for the
#'   intercept), as in glmnet. The weighted change is the mean squared change
#'   of the fitted values, so the rule does not depend on \code{standardize}
#'   or on the scale of the predictors. For \code{"binomial"} the null
#'   deviance per observation is
#'   \eqn{-2[p \log p + (1 - p) \log(1 - p)]}{-2[p log p + (1 - p) log(1 - p)]}
#'   with \eqn{p} the proportion of the second class (\eqn{2 \log 2}{2 log 2}
#'   when \code{intercept = FALSE}), and each squared change is weighted by
#'   the coordinate's current curvature
#'   \eqn{\sum_i p_i(1 - p_i)F_{ij}^2/n} (the total weight for the
#'   intercept), as in glmnet; the same criterion ends the reweighting
#'   iterations.
#' @param maxit Coordinate-pass limit per second-coordinate value; default
#'   1e5. For \code{"gaussian"} the solver stops when the total number of
#'   passes over the whole grid exceeds \code{maxit} times the length of the
#'   second grid (capped at the largest integer), leaving the remaining cells
#'   uncomputed with a warning. For \code{"binomial"} each second-coordinate
#'   value has its own budget of \code{maxit} passes (capped so that the grid
#'   total is at most the largest integer): a value whose cells use it up
#'   stops at the cell that did not converge, its remaining cells are left
#'   uncomputed with a warning, and the traversal continues with the other
#'   values.
#'
#' @return A list of classes \code{suni2D} and \code{sunipath} with components:
#'   \describe{
#'     \item{gamma}{A list indexed by the second grid coordinate. Each element
#'       is a row p and column by first-grid-length sparse
#'       matrix of reconstructed coefficients
#'       on the original-predictor scale.}
#'     \item{gamma0}{A first-grid-length by second-grid-length matrix of
#'       reconstructed intercepts; NA marks grid cells that were not
#'       computed.}
#'     \item{df}{A first-grid-length by second-grid-length matrix giving the
#'       number of nonzero coefficients at each grid point (0 for uncomputed
#'       cells).}
#'     \item{dim}{Dimensions of the coefficient grid.}
#'     \item{zeta, tau}{Penalty-coordinate vectors for a \code{"zeta_tau"}
#'       fit. For \code{tau.grid = "negative_threshold"} or a supplied
#'       \code{tau} matrix, \code{tau} is a matrix with one row per zeta and
#'       one column per position, from the largest tau (Inf for the
#'       negative-threshold grid) down to the smallest; the elements of
#'       \code{gamma} follow its columns.}
#'     \item{tau.grid, tau.sat, kappa}{For a \code{"zeta_tau"} fit, how the
#'       tau grid was made (\code{"user"}, \code{"rectangular"} or
#'       \code{"negative_threshold"}), the saturation value of every zeta
#'       (see Details; NA where a supplied grid's first-column fit is
#'       missing), and the reference ratio \eqn{\kappa}, the median of
#'       \code{pf3}/\code{pf1} over the predictors with both positive (1 for
#'       the default factors).}
#'     \item{lambda, alpha}{Penalty coordinates of a \code{"lambda_alpha"}
#'       fit: the alpha vector and, for a ratio grid, the nlambda by nalpha
#'       lambda matrix (one lambda path per alpha; the elements of
#'       \code{gamma} follow its columns), or for a rectangular grid the
#'       lambda vector shared by every alpha.}
#'     \item{zeta, alpha.sat}{For a lambda-alpha ratio grid, the positive
#'       multiplier \eqn{\lambda(1 - \alpha)} of every row and its saturation
#'       alpha (see Details; NA where the row's fit of the largest alpha is
#'       missing). For a supplied grid, \code{alpha.sat} is at most the
#'       largest alpha, since no larger alpha was fitted.}
#'     \item{method}{The penalty parameterization used for the fit.}
#'     \item{family}{The response family requested for the fit.}
#'     \item{classnames}{For \code{family = "binomial"} only, the two class
#'       labels of \code{y}; the second is coded +1.}
#'     \item{npass}{Total number of coordinate passes made by the solver.}
#'     \item{jerr}{Integer error code returned by the solver.}
#'     \item{call}{The matched function call.}
#'     \item{penalty.path}{A matrix recording the penalty coordinates in the
#'       order traversed by the solver.}
#'     \item{beta, beta0}{The first-stage predictor weights and offsets used to
#'       construct the transformed design matrix.}
#'     \item{prior}{For a character \code{beta} only: the
#'       \code{type}, the priors \code{coef} on the original scale (after
#'       any \code{sign}), the selected \code{lambda}, the rule \code{s},
#'       whether the first stage was standardized (\code{standardize}), the
#'       \code{foldid} used to tune it, the absolute \code{lambda2} of
#'       \code{"enet"} (0 otherwise), the supplied \code{sign}, \code{zero}
#'       and the predictors it excluded (\code{drop}), and for
#'       \code{"relaxed"} whether the unpenalized refit was used
#'       (\code{refit}; a logistic refit that separates the classes keeps the
#'       lasso coefficients), and the \code{prior.anchor} used
#'       (\code{anchor}).}
#'     \item{inner}{A list containing \code{theta}, the coefficient paths on
#'       the transformed-predictor scale; \code{theta0}, their intercepts; and
#'       \code{f}, the n by p transformed design matrix.}
#'   }
#' @examples
#' set.seed(1)
#' nobs <- as.integer(100)
#' nvars <- as.integer(20)
#' x <- matrix(rnorm(nobs * nvars), nobs, nvars)
#' y <- rnorm(nobs)
#' fit <- suni2D(x, y)
#' @export
#' @useDynLib sulnet, .registration = TRUE, .fixes = "C_"
suni2D <- function(
  x, y, beta = NULL,
  method = c("zeta_tau", "lambda_alpha"),
  family = c("gaussian", "binomial"),
  nzeta = 100, ntau = 20, nlambda = 100, nalpha = 20,
  lambda.factor = 1e-04,
  zeta = NULL, tau = NULL, lambda = NULL, alpha = NULL,
  lambda2 = 0, pf1 = rep(1, nvars),
  pf2 = rep(1, nvars), pf3 = rep(1, nvars), exclude,
  pmax = nvars, standardize = FALSE,
  intercept = TRUE, eps = 1e-08, maxit = 1e+05, pf3.adjust = FALSE,
  prior.scale = c("standardized", "raw"), sign.penalty = c("all", "prior"),
  prior.anchor = c("max", "median", "none"),
  tau.grid = c("rectangular", "negative_threshold"),
  prior.control = list()
) {
  method <- match.arg(method)
  family <- match.arg(family)
  prior.scale <- match.arg(prior.scale)
  sign.penalty <- match.arg(sign.penalty)
  anchor.default <- missing(prior.anchor)
  prior.anchor <- match.arg(prior.anchor)
  tau.grid <- match.arg(tau.grid)
  this.call <- match.call()
  y <- drop(y)
  x <- as.matrix(x)
  np <- dim(x)
  nobs <- as.integer(np[1])
  nvars <- as.integer(np[2])
  vnames <- colnames(x)
  if (is.null(vnames)) {
    vnames <- paste("V", seq(nvars), sep = "")
  }
  if (NROW(y) != nobs) {
    stop("x and y have different number of observations")
  }
  if (NCOL(y) > 1L && family != "cox") stop("Multivariate response is not supported now")
  if (family == "binomial") {
    if (anyNA(y)) {
      stop("y should not contain missing values")
    }
    y <- factor(y)
    if (nlevels(y) != 2L) {
      stop("y should have exactly two classes when family = \"binomial\"")
    }
    classnames <- levels(y)
    y <- c(-1, 1)[as.integer(y)]
  }
  ## parameter setup
  if (length(pf1) != nvars) {
    stop("The size of L1 penalty factor must be same as the number of input variables")
  }
  if (length(pf2) != nvars) {
    stop("The size of L2 penalty factor must be same as the number of input variables")
  }
  if (length(pf3) != nvars) {
    stop("The size of L1 penalty factor must be same as the number of input variables")
  }
  if (lambda2 < 0) {
    stop("lambda2 must be non-negative")
  }
  lam2 <- as.double(lambda2)
  pf1 <- as.double(pf1)
  pf2 <- as.double(pf2)
  pf3 <- as.double(pf3)
  if (!is.logical(pf3.adjust) || length(pf3.adjust) != 1L || is.na(pf3.adjust)) {
    stop("pf3.adjust must be TRUE or FALSE")
  }
  if (pf3.adjust && (family != "gaussian" || method != "zeta_tau")) {
    stop("pf3.adjust is currently available only for Gaussian zeta_tau fits")
  }
  if (pf3.adjust && isTRUE(as.logical(standardize))) {
    stop("pf3.adjust = TRUE currently requires standardize = FALSE")
  }
  isd <- as.integer(standardize)
  intr <- as.integer(intercept)
  eps <- as.double(eps)
  pmax <- as.integer(pmax)
  maxit <- as.integer(maxit)
  if (!missing(exclude)) {
    jd <- match(exclude, seq(nvars), 0)
    if (!all(jd > 0)) {
      stop("Some excluded variables out of range")
    }
    jd <- as.integer(c(length(jd), jd))
  } else {
    jd <- as.integer(0)
  }

  ### beta setup
  ## beta = "lasso", "enet", "relaxed" or "ridge": priors are the
  ## coefficients of a first-stage fit, on the original scale (priorFit.R)
  prior.fit <- NULL
  if (is.character(beta)) {
    if (length(beta) != 1L || !beta %in% PRIOR_TYPES) {
      stop("A character beta must be one of ",
        paste0("\"", PRIOR_TYPES, "\"", collapse = ", "))
    }
    ## default anchor of a data-derived prior: "max" for the lasso, the
    ## elastic net and the ridge. The lasso's and the elastic net's
    ## coefficients are partial and shrunken; at their own size ("none")
    ## they are often smaller than the univariate slopes that the predictors
    ## they set to zero fall back to, so those predictors would be the
    ## cheapest to select. The ridge's overall size follows its shrinkage,
    ## which can change by orders of magnitude between CV folds. The relaxed
    ## lasso's unpenalized refit is used at its own size ("none").
    if (anchor.default) prior.anchor <- if (beta == "relaxed") "none" else "max"
    prior.fit <- priorCoef(beta, x, y, family, isd, intr, pf1, pf2, jd, prior.control)
    prior.fit$anchor <- prior.anchor
    beta <- prior.fit$coef
    prior.scale <- "raw"
  }
  if (!is.null(beta)) {
    if (is.list(beta)) {
      if (length(beta) != 2L) {
        stop("A list beta must have two elements: predictor indices (or names) and prior values")
      }
      idx <- beta[[1]]
      if (is.character(idx) || is.factor(idx)) {
        idx <- as.character(idx)
        index <- match(idx, vnames)
        if (anyNA(index)) {
          stop("Unknown predictor names in beta[[1]]: ",
            paste(idx[is.na(index)], collapse = ", "))
        }
      } else {
        if (!is.numeric(idx) || anyNA(idx) || any(idx != round(idx)) ||
          any(idx < 1 | idx > nvars)) {
          stop("beta[[1]] must hold whole-number predictor indices between 1 and ",
            nvars, ", or column names of x")
        }
        index <- as.integer(idx)
      }
      if (anyDuplicated(index) > 0) {
        stop("Duplicate indices in beta[[1]] are not allowed")
      }
      vals <- beta[[2]]
      if (!is.numeric(vals) && !all(is.na(vals))) {
        stop("beta[[2]] must be numeric")
      }
      if (length(vals) != length(index)) {
        stop("The size of beta[[2]] must be same as the number of indices in beta[[1]]")
      }
      beta <- double(nvars)
      beta[index] <- as.double(vals)
    } else if (is.numeric(beta)) {
      if (length(beta) != nvars) {
        stop("The size of beta must be same as the number of input variables")
      }
      beta <- as.double(beta)
    } else {
      stop("beta must be either a list or a numeric vector")
    }
    ## zero and NA priors fall back to the univariate slopes
    beta[is.na(beta)] <- 0
    if (any(is.infinite(beta))) stop("beta should not contain infinite values")
    if (prior.scale == "raw" && any(beta != 0)) {
      ## original-scale priors to the standardized scale of these data. The
      ## binomial first stage divides by the population SD of x, so the same
      ## SD is used here: with prior.anchor = "none" a raw prior is then
      ## used exactly as given (the other anchors absorb a common factor).
      sdx <- apply(x, 2L, stats::sd)
      if (family == "binomial") sdx <- sdx * sqrt((nobs - 1) / nobs)
      beta <- beta * sdx
      if (family == "gaussian") {
        y.sd <- stats::sd(y)
        if (!is.finite(y.sd) || y.sd <= 0) {
          stop("prior.scale = \"raw\" requires a response with positive finite SD")
        }
        beta <- beta / y.sd
      }
      if (any(!is.finite(beta))) {
        stop("prior.scale = \"raw\" requires predictors with finite SD")
      }
    }
    beta_ju <- as.integer(beta != 0)
  } else {
    beta_ju <- integer(nvars)
    beta <- double(nvars)
  }
  ## betaFIT anchor code: 0 median, 1 max, 2 no rescaling
  ianchor <- match(prior.anchor, c("median", "max", "none")) - 1L

  ## lambda setup
  if (method == "zeta_tau") {
    nzeta <- as.integer(nzeta)
    ntau <- as.integer(ntau)
    if (is.null(zeta)) {
      lambda.factor <- as.double(lambda.factor)
      if (lambda.factor >= 1) {
        stop("lambda.factor should be less than 1")
      }
      if (lambda.factor <= 0) {
        stop("lambda.factor should be greater than 0")
      }
      if (nzeta < 3) {
        message("nzeta should be at least 3, set to 3")
        nzeta <- 3L
      }
      flminz <- as.double(lambda.factor)
      uzeta <- double(nzeta)
    } else {
      flminz <- as.double(1)
      if (any(zeta < 0)) {
        stop("zetas should be non-negative")
      }
      uzeta <- as.double(rev(sort(unique(zeta))))
      nzeta <- as.integer(length(uzeta))
    }
    if (is.null(tau)) {
      lambda.factor <- as.double(lambda.factor)
      if (lambda.factor >= 1) {
        stop("lambda.factor should be less than 1")
      }
      if (lambda.factor <= 0) {
        stop("lambda.factor should be greater than 0")
      }
      if (ntau < 3) {
        message("ntau should be at least 3, set to 3")
        ntau <- 3L
      }
      flmint <- as.double(lambda.factor)
      utau <- double(ntau)
    } else {
      flmint <- as.double(1)
      if (anyNA(tau) || any(tau < 0)) {
        stop("taus should be non-negative")
      }
      if (is.matrix(tau)) {
        ## one row of tau values per zeta (e.g. fit$tau of a
        ## negative-threshold fit, which cv.suni2D refits in every fold)
        if (is.null(zeta) || nrow(tau) != length(zeta) ||
          is.unsorted(rev(zeta), strictly = TRUE)) {
          stop("a tau matrix needs zeta in strictly decreasing order ",
            "and one row of tau per zeta")
        }
        if (any(apply(tau, 1L, function(v) is.unsorted(rev(v))))) {
          stop("every row of a tau matrix should be in decreasing order")
        }
        utau <- unname(tau)
        storage.mode(utau) <- "double"
        ntau <- as.integer(ncol(utau))
      } else {
        ## Inf is kept: it is fitted as the hard sign constraint
        utau <- as.double(rev(sort(unique(tau))))
        ntau <- as.integer(length(utau))
      }
    }
  }
  if (method == "lambda_alpha") {
    nlambda <- as.integer(nlambda)
    nalpha <- as.integer(nalpha)
    if (is.null(lambda) || is.null(alpha)) {
      lambda.factor <- as.double(lambda.factor)
      if (lambda.factor >= 1) {
        stop("lambda.factor should be less than 1")
      }
      if (lambda.factor <= 0) {
        stop("lambda.factor should be greater than 0")
      }
    }
    if (!is.null(alpha)) {
      alpha <- as.double(alpha)
      if (anyNA(alpha) || any(alpha < 0.5)) {
        stop("alpha should be at least 0.5")
      } else if (any(alpha > 1)) {
        stop("alpha should be at most 1")
      } else if (any(alpha == 1) && nobs < nvars) {
        stop("alpha should not be equal to 1 in high dimension settings")
      }
    }
    if (is.null(lambda)) {
      ## automatic zeta grid; the rows of the ratio grid share zeta
      if (nlambda < 3) {
        message("nlambda should be at least 3, set to 3")
        nlambda <- 3L
      }
      flminl <- as.double(lambda.factor)
      ulambda <- NULL
      if (is.null(alpha)) {
        ## automatic ratio grid, calibrated in the solver (itgrid 4)
        if (nalpha < 2) {
          message("nalpha should be at least 2, set to 2")
          nalpha <- 2L
        }
        ualpha <- double(nalpha)
        itgrid <- 4L
      } else {
        ## supplied alpha values with the automatic zeta grid (itgrid 3)
        if (any(alpha == 1)) {
          stop("alpha = 1 needs a supplied lambda vector: the automatic ",
            "lambda paths zeta / (1 - alpha) are infinite at alpha = 1")
        }
        ualpha <- sort(unique(alpha))
        nalpha <- as.integer(length(ualpha))
        itgrid <- 3L
      }
    } else {
      flminl <- as.double(1)
      if (is.null(alpha)) {
        stop("a supplied lambda needs alpha: a vector of alpha values for ",
          "a lambda vector, or one alpha per column of a lambda matrix. ",
          "Leave both NULL for the automatic grid")
      }
      if (anyNA(lambda) || any(!is.finite(lambda)) || any(lambda < 0)) {
        stop("lambdas should be non-negative and finite")
      }
      if (is.matrix(lambda)) {
        ## ratio grid with supplied values (e.g. fit$lambda and fit$alpha of
        ## an automatic fit, which cv.suni2D refits in every fold): column m
        ## is the lambda path zeta / (1 - alpha[m]) of one shared zeta grid
        if (length(alpha) != ncol(lambda) ||
          is.unsorted(alpha, strictly = TRUE)) {
          stop("a lambda matrix needs one alpha per column, in strictly ",
            "increasing order")
        }
        if (any(alpha == 1)) {
          stop("a lambda matrix needs alpha < 1")
        }
        zmat <- sweep(unname(lambda), 2L, 1 - alpha, "*")
        zrow <- zmat[, 1L]
        if (any(abs(zmat - zrow) > 1e-8 * pmax(abs(zrow), .Machine$double.xmin))) {
          stop("every row of a lambda matrix needs one positive threshold ",
            "lambda * (1 - alpha) across its columns")
        }
        if (is.unsorted(rev(zrow), strictly = TRUE)) {
          stop("the rows of a lambda matrix should be in strictly ",
            "decreasing order")
        }
        ulambda <- unname(lambda)
        storage.mode(ulambda) <- "double"
        ualpha <- alpha
        nlambda <- as.integer(nrow(ulambda))
        nalpha <- as.integer(ncol(ulambda))
        itgrid <- 3L
      } else {
        ## rectangle: one lambda vector for every alpha (itgrid 0)
        ulambda <- as.double(rev(sort(unique(lambda))))
        nlambda <- as.integer(length(ulambda))
        ualpha <- sort(unique(alpha))
        nalpha <- as.integer(length(ualpha))
        itgrid <- 0L
      }
    }
  }

  if (!missing(exclude)) {
    jd <- match(exclude, seq(nvars), 0)
    if (!all(jd > 0)) {
      stop("Some excluded variables out of range")
    }
    jd <- as.integer(c(length(jd), jd))
  } else {
    jd <- as.integer(0)
  }
  ## prior.control$zero = "exclude": predictors without a first-stage prior
  ## are excluded as well
  if (!is.null(prior.fit) && length(prior.fit$drop)) {
    ex <- sort(unique(c(if (jd[1L] > 0L) jd[-1L], prior.fit$drop)))
    jd <- as.integer(c(length(ex), ex))
  }

  ## maxit is a budget per second-coordinate value. The Gaussian solvers
  ## check the total over the grid; the binomial solver checks each value
  ## separately, capped so that the grid total stays an integer. Computed in
  ## double to avoid integer overflow.
  n2 <- switch(method,
    zeta_tau = ntau,
    lambda_alpha = nalpha
  )
  maxit <- if (family == "binomial") {
    as.integer(min(as.double(maxit), floor(.Machine$integer.max / n2)))
  } else {
    as.integer(min(as.double(maxit) * n2, .Machine$integer.max))
  }

  ## sign.penalty = "prior": tau acts only on user-supplied signs. Only in
  ## zeta-tau, where pf3 scales the extra negative penalty; in lambda-alpha
  ## pf3 = 0 would remove the whole negative threshold.
  if (sign.penalty == "prior") {
    if (method != "zeta_tau") {
      stop("sign.penalty = \"prior\" is only available for method = \"zeta_tau\"")
    }
    if (!is.null(prior.fit) && !any(beta_ju != 0 & pf3 > 0)) {
      ## a first-stage fit (e.g. the lasso) that kept no predictor gives no
      ## prior, so the fit is the default one with univariate slopes
      warning("the ", prior.fit$type, " prior has no nonzero coefficient; ",
        "sign.penalty = \"prior\" falls back to \"all\"")
    } else {
      if (!any(beta_ju != 0)) {
        stop("sign.penalty = \"prior\" requires at least one nonzero prior in beta")
      }
      pf3[beta_ju == 0] <- 0
      if (!any(pf3 > 0)) {
        stop("sign.penalty = \"prior\" requires a positive pf3 for some predictor with a prior")
      }
    }
  }

  fit <- switch(family,
    gaussian = switch(method,
      zeta_tau = suniZTpath(
        x, y, nzeta, ntau, flminz, flmint, uzeta,
        utau, isd, intr, beta, beta_ju, eps, pmax, jd, pf1, pf2, pf3,
        pf3.adjust, maxit, lam2, nobs, nvars, vnames, ianchor, tau.grid
      ),
      lambda_alpha = suniLApath(
        x, y, nlambda, nalpha, flminl, ulambda, ualpha, itgrid,
        isd, intr, beta, beta_ju, eps, pmax, jd, pf1,
        pf2, pf3, maxit, lam2, nobs, nvars, vnames, ianchor
      )
    ),
    binomial = switch(method,
      zeta_tau = suniZTlogpath(
        x, y, nzeta, ntau, flminz, flmint, uzeta,
        utau, isd, intr, beta, beta_ju, eps, pmax, jd, pf1, pf2, pf3,
        maxit, lam2, nobs, nvars, vnames, ianchor, tau.grid
      ),
      lambda_alpha = suniLAlogpath(
        x, y, nlambda, nalpha, flminl, ulambda, ualpha, itgrid,
        isd, intr, beta, beta_ju, eps, pmax, jd, pf1,
        pf2, pf3, maxit, lam2, nobs, nvars, vnames, ianchor
      )
    )
  )

  fit$call <- this.call
  fit$family <- family
  if (family == "binomial") {
    fit$classnames <- classnames
  }
  if (!is.null(prior.fit)) {
    fit$prior <- prior.fit[c("type", "coef", "lambda", "s", "standardize", "foldid",
      "lambda2", "sign", "zero", "drop", "refit", "anchor")]
  }
  ################################################################################
  class(fit) <- c("suni2D", class(fit))
  fit
}
