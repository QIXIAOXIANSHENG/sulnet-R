! Construct the univariate transformed design used by the grid solvers.
! Nonzero beta_ju entries mark supplied priors; other entries use univariate
! slopes. Scale priors by kappa/medpj, where kappa is the largest (ianchor = 1)
! or the median (ianchor = 0) absolute correlation over nonconstant
! predictors (ianchor = 2: no rescaling, the priors are standardized
! coefficients used as given), then return beta, predictor offsets beta0, and
! fit(:,j) = x(:,j)*beta(j) + beta0(j). No LOO step is performed.
! The standardized weights (rescaled priors and correlations) span at most
! 1/wfloor: a nonzero weight smaller than wfloor times the largest is raised
! to that size with its sign kept, so that no column of fit is a constant
! plus a variation lost to rounding. nfloor counts the raised priors.
SUBROUTINE betaFIT(nobs, nvars, x, y, beta0, beta, beta_ju, medpj, ianchor, fit, nfloor)
    ! -----------------------------------------------------------------------
    IMPLICIT NONE
    ! -------- INPUT VARIABLES -------- !
    INTEGER :: nobs
    INTEGER :: nvars
    INTEGER, INTENT(IN) :: beta_ju(nvars)
    INTEGER, INTENT(IN) :: ianchor
    DOUBLE PRECISION :: x(nobs, nvars)
    DOUBLE PRECISION :: y(nobs)
    DOUBLE PRECISION, INTENT(IN) :: medpj
    ! -------- OUTPUT VARIABLES -------- !
    DOUBLE PRECISION :: beta0(nvars)
    DOUBLE PRECISION :: beta(nvars)
    DOUBLE PRECISION :: fit(nobs, nvars)
    INTEGER :: nfloor
    ! -------- LOCAL DECLARATIONS -------- !
    INTEGER :: j
    DOUBLE PRECISION, PARAMETER :: wfloor = 1.0D-5
    DOUBLE PRECISION :: w(nvars)
    DOUBLE PRECISION :: wmax
    ! INTEGER :: lenju
    INTEGER :: ju(nvars)
    ! INTEGER :: ierr
    ! DOUBLE PRECISION :: beta0_temp
    ! DOUBLE PRECISION :: beta_temp
    DOUBLE PRECISION :: r
    DOUBLE PRECISION :: sdratio(nvars)
    DOUBLE PRECISION :: sjdsy
    DOUBLE PRECISION :: medr
    DOUBLE PRECISION :: c
    ! DOUBLE PRECISION :: Ri(nobs, nvars)
    ! DOUBLE PRECISION :: x_new(nobs, nvars)
    ! DOUBLE PRECISION :: maj(nvars)
    ! DOUBLE PRECISION :: xnorm(nvars)
    DOUBLE PRECISION :: xmj
    DOUBLE PRECISION :: ymean
    DOUBLE PRECISION :: xmean(nvars)
    ! DOUBLE PRECISION :: Z(nobs, nvars)
    ! DOUBLE PRECISION :: XY(nobs, nvars)
    ! DOUBLE PRECISION :: beta0_mat(nobs, nvars)
    ! DOUBLE PRECISION :: beta_mat(nobs, nvars)
    DOUBLE PRECISION :: xycor(nvars)
    ! DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: pj

    ! lenju = SUM(beta_ju)
    ! IF(lenju > 0) THEN
    !     ALLOCATE(pj(lenju), STAT = ierr)
    !     IF(ierr /=0 ) RETURN
    ! ELSE
    !     ALLOCATE(pj(1:nvars), STAT = ierr)
    !     IF(ierr /=0 ) RETURN
    !     lenju = nvars
    ! END IF
    CALL chkvars(nobs, nvars, x, ju)

    ymean = SUM(y)/DBLE(nobs)

    DO j = 1, nvars
        xmj = 0.0D0
        r = 0.0D0
        sjdsy = 0.0D0
        IF (ju(j) /= 0) CALL priorStandard(nobs, x(:,j), y, xmj, ymean, sjdsy, r)
        sdratio(j) = sjdsy
        xycor(j) = r
        xmean(j) = xmj
    END DO

    ! anchor: a prior of median size gets this standardized weight
    IF (ianchor == 1) THEN
        medr = 0.0D0
        IF (ANY(ju /= 0)) medr = MAXVAL(ABS(xycor), MASK = ju /= 0)
    ELSE
        CALL median(ABS(xycor), nvars, ju, medr)
    END IF
    c = medr / medpj
    ! ianchor = 2: priors are used at their supplied standardized size
    IF (ianchor == 2) c = 1.0D0

    ! standardized weights: rescaled priors, else correlations
    DO j = 1, nvars
        IF(beta_ju(j) /= 0) THEN
            w(j) = beta(j) * c
        ELSE
            w(j) = xycor(j)
        END IF
    END DO
    wmax = 0.0D0
    IF (ANY(ju /= 0)) wmax = MAXVAL(ABS(w), MASK = ju /= 0)
    nfloor = 0

    DO j = 1, nvars
        IF (ju(j) /= 0 .AND. w(j) /= 0.0D0 .AND. ABS(w(j)) < wfloor * wmax) THEN
            w(j) = SIGN(wfloor * wmax, w(j))
            IF (beta_ju(j) /= 0) nfloor = nfloor + 1
        END IF
        beta(j) = w(j) * sdratio(j)

        fit(:, j) = x(:, j) * beta(j)
        beta0(j) = ymean - SUM(fit(:, j)) / DBLE(nobs)
        fit(:, j) = fit(:, j) + beta0(j)
    END DO

END SUBROUTINE betaFIT

! Logistic version of betaFIT with y in {-1, 1}. jerr(j) is the unilogFIT code
! for predictor j: -1 (no convergence, typically separation) keeps the last
! iterate; 8001 or 8002 (invalid or single-class y) returns immediately.
! The anchor is taken over the standardized slopes b*sd(x) of nonconstant
! predictors; the largest one (ianchor = 1) skips fits that did not converge,
! whose slopes are inflated, unless no fit converged. The floor on the
! standardized weights is as in betaFIT, relative to the largest weight
! among priors and converged slopes; a raised slope gets its intercept refitted.
SUBROUTINE betalogFIT(nobs, nvars, x, y, beta0, beta, beta_ju, medpj, ianchor, fit, jerr, nfloor)
    ! -----------------------------------------------------------------------
    IMPLICIT NONE
    ! -------- INPUT VARIABLES -------- !
    INTEGER :: nobs
    INTEGER :: nvars
    INTEGER, INTENT(IN) :: beta_ju(nvars)
    INTEGER, INTENT(IN) :: ianchor
    DOUBLE PRECISION :: x(nobs, nvars)
    DOUBLE PRECISION :: y(nobs)
    DOUBLE PRECISION, INTENT(IN) :: medpj
    ! -------- OUTPUT VARIABLES -------- !
    DOUBLE PRECISION :: beta0(nvars)
    DOUBLE PRECISION :: beta(nvars)
    DOUBLE PRECISION :: fit(nobs, nvars)
    INTEGER :: jerr(nvars)
    INTEGER :: nfloor
    ! -------- LOCAL DECLARATIONS -------- !
    INTEGER :: j
    INTEGER :: ju(nvars)
    DOUBLE PRECISION, PARAMETER :: wfloor = 1.0D-5
    DOUBLE PRECISION :: w(nvars)
    DOUBLE PRECISION :: wmax
    LOGICAL :: raised
    LOGICAL :: ref(nvars)
    INTEGER, PARAMETER :: maxit = 1D5
    INTEGER :: npass
    DOUBLE PRECISION, PARAMETER :: eps = 1.0D-8
    DOUBLE PRECISION :: r(nvars)
    DOUBLE PRECISION :: medr
    DOUBLE PRECISION :: c
    DOUBLE PRECISION :: b
    DOUBLE PRECISION :: b0
    DOUBLE PRECISION :: xnorm(nvars)
    DOUBLE PRECISION :: xsd
    DOUBLE PRECISION :: w0

    r = 0.0D0
    jerr = 0

    CALL chkvars(nobs, nvars, x, ju)
    DO j = 1, nvars
        b = 0.0D0
        b0 = 0.0D0
        npass = 0
        xsd = 0.0D0
        IF (ju(j) /= 0) CALL unilogFIT(nobs, x(:, j), y, xsd, b0, b, maxit, eps, npass, jerr(j))
        IF (jerr(j) == 8001 .OR. jerr(j) == 8002) RETURN
        beta0(j) = b0
        xnorm(j) = xsd
        r(j) = b*xsd
    END DO
     
    IF (ianchor == 1) THEN
        medr = 0.0D0
        IF (ANY(ju /= 0 .AND. jerr == 0)) THEN
            medr = MAXVAL(ABS(r), MASK = ju /= 0 .AND. jerr == 0)
        ELSE IF (ANY(ju /= 0)) THEN
            medr = MAXVAL(ABS(r), MASK = ju /= 0)
        END IF
    ELSE
        CALL median(ABS(r), nvars, ju, medr)
    END IF
    c = medr / medpj
    ! ianchor = 2: priors are used at their supplied standardized size
    IF (ianchor == 2) c = 1.0D0

    ! standardized weights: rescaled priors, else standardized slopes
    w = 0.0D0
    DO j = 1, nvars
        IF (ju(j) /= 0) THEN
            IF (beta_ju(j) /= 0) THEN
                w(j) = beta(j) * c
            ELSE
                w(j) = r(j)
            END IF
        END IF
    END DO
    ! reference for the floor: priors and converged slopes (all if none)
    ref = ju /= 0 .AND. (beta_ju /= 0 .OR. jerr == 0)
    IF (.NOT. ANY(ref)) ref = ju /= 0
    wmax = 0.0D0
    IF (ANY(ref)) wmax = MAXVAL(ABS(w), MASK = ref)
    nfloor = 0

    DO j = 1, nvars
        w0 = 0.0D0
        IF(ju(j) /= 0) THEN
            raised = w(j) /= 0.0D0 .AND. ABS(w(j)) < wfloor * wmax
            IF (raised) THEN
                w(j) = SIGN(wfloor * wmax, w(j))
                IF (beta_ju(j) /= 0) nfloor = nfloor + 1
            END IF
            beta(j) = w(j) / xnorm(j)
            IF (beta_ju(j) /= 0 .OR. raised) THEN
                CALL logitIntercept(nobs, x(:, j), y, beta(j), maxit, eps, w0)
                beta0(j) = w0
            END IF
            fit(:, j) = x(:, j) * beta(j) + beta0(j)
        END IF
    END DO
END SUBROUTINE betalogFIT



