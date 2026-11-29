! Fit a zeta-tau grid on the supplied transformed predictor matrix.
! Apply exclusions and optional centering/scaling, then restore theta to the
! input scale. Compressed arrays use (active slot, zeta index, tau index);
! apenalty records traversal and napenalty counts completed grid fits.
!
! utau(nzeta, ntau) holds the tau value of every cell, so the tau grid may
! depend on zeta; a negative value is tau = infinity, fitted as the hard
! constraint theta_j >= 0 for every j with pf3_j > 0. itgrid = 0 fits the
! supplied utau, the same tau vector in every row. itgrid = 1 (rectangular)
! or 2 (negative threshold) builds the tau grid during the fit: the first
! column is the sign-constrained fit, and its saturation values tausat
! (output) set the other columns (see ztgrid in getlambda.f90; flmint and
! kappa are its parameters). utau returns the grid. itgrid = 3 fits supplied
! rows utau (one row per zeta, as returned by itgrid = 2, so that CV folds
! refit the full-data grid) in the order of the automatic grids: the first
! column first, then its saturation values seed the other columns. tausat is
! returned for every itgrid: the saturation value of each zeta from its
! first-column fit, capped at that column's tau when it is finite (-1 for a
! missing fit with itgrid = 0 or 3).
SUBROUTINE suniZTNET(lam2, nobs, nvars, x, y, jd, pf, pf2, pf3, pmax, nzeta,&
& ntau, uzeta, utau, eps, isd, intr, maxit, itgrid, flmint, kappa, &
& napenalty, theta0, theta, itheta, ntheta, apenalty, npass, tausat, &
& diffzeta, difftau, jerr)
    IMPLICIT NONE

    INTEGER :: nobs
    INTEGER :: nvars
    INTEGER :: pmax
    INTEGER :: nzeta
    INTEGER :: ntau
    INTEGER :: isd
    INTEGER :: intr
    INTEGER :: itgrid
    INTEGER :: napenalty
    INTEGER :: npass
    INTEGER :: jerr
    INTEGER :: maxit
    INTEGER :: jd(*)
    INTEGER :: itheta(pmax, nzeta, ntau)
    INTEGER :: ntheta(nzeta, ntau)
    DOUBLE PRECISION :: lam2
    DOUBLE PRECISION :: eps
    DOUBLE PRECISION :: flmint
    DOUBLE PRECISION :: kappa
    DOUBLE PRECISION :: diffzeta
    DOUBLE PRECISION :: difftau
    DOUBLE PRECISION :: x(nobs, nvars)
    DOUBLE PRECISION :: y(nobs)
    DOUBLE PRECISION :: pf(nvars)
    DOUBLE PRECISION :: pf2(nvars)
    DOUBLE PRECISION :: pf3(nvars)
    DOUBLE PRECISION :: uzeta(nzeta)
    DOUBLE PRECISION :: utau(nzeta, ntau)
    DOUBLE PRECISION :: tausat(nzeta)
    DOUBLE PRECISION :: theta0(1, nzeta, ntau)
    DOUBLE PRECISION :: theta(pmax, nzeta, ntau)
    DOUBLE PRECISION :: apenalty(nzeta * ntau, 2)

    INTEGER :: j
    INTEGER :: l
    INTEGER :: nk
    INTEGER :: iz
    INTEGER :: it
    INTEGER :: ierr
    INTEGER, DIMENSION(:), ALLOCATABLE :: ju
    INTEGER, DIMENSION(:,:), ALLOCATABLE :: ind
    DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: xmean
    DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: xnorm
    DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: maj

    ALLOCATE (ju(1:nvars), STAT=ierr)
    jerr = jerr + ierr
    ALLOCATE (xmean(1:nvars), STAT=ierr)
    jerr = jerr + ierr
    ALLOCATE (maj(1:nvars), STAT=ierr)
    jerr = jerr + ierr
    ALLOCATE (xnorm(1:nvars), STAT=ierr)
    jerr = jerr + ierr
    ALLOCATE (ind(1:(nzeta * ntau), 1:4), STAT=ierr)
    jerr = jerr + ierr
    IF (jerr /= 0) RETURN
    CALL chkvars(nobs, nvars, x, ju)
    IF (jd(1) > 0) ju(jd(2:(jd(1) + 1))) = 0
    IF (MAXVAL(ju) <= 0) THEN
        jerr = 7777
        RETURN
    END IF
    IF (MAXVAL(pf) <= 0.0D0) THEN
        jerr = 10000
        RETURN
    END IF
    IF (MAXVAL(pf2) <= 0.0D0) THEN
        jerr = 10000
        RETURN
    END IF
    IF (MAXVAL(pf3) <= 0.0D0) THEN
        jerr = 10000
        RETURN
    END IF
    pf = MAX(0.0D0, pf)
    pf2 = MAX(0.0D0, pf2)
    pf3 = MAX(0.0D0, pf3)
    CALL standard(nobs, nvars, x, ju, isd, intr, xmean, xnorm, maj)
    IF (itgrid == 0) THEN
        CALL gridIndexZT(nzeta, ntau, uzeta, utau(1, :), ind, diffzeta, &
            & difftau)
    ELSE
        ! Automatic tau grid: the first column is seeded along zeta; the
        ! other columns are re-seeded once their tau values are known.
        CALL gridIndexZT(nzeta, ntau, uzeta, utau(1, :), ind, 0.0D0, 1.0D0)
    END IF
    CALL suniZTNETpath(lam2, maj, nobs, nvars, x, y, ju, pf, pf2, pf3, &
        & pmax, nzeta, ntau, uzeta, utau, eps, maxit, itgrid, flmint, kappa, &
        & napenalty, theta0, theta, itheta, ntheta, apenalty, npass, tausat, &
        & ind, intr, jerr)
    IF (jerr > 0) RETURN

    ! -------- ORGANIZE THETA AFTERWARDS -------- !
    DO l = 1, napenalty
        iz = ind(l, 1)
        it = ind(l, 2)
        nk = ntheta(iz, it)
        IF (isd == 1 .AND. nk > 0) THEN
            DO j = 1, nk
                theta(j, iz, it) = theta(j, iz, it)/xnorm(itheta(j, iz, it))
            END DO
        END IF
        IF (nk>0) THEN
            theta0(1, iz, it) = theta0(1, iz, it) - &
            & DOT_PRODUCT(theta(1:nk, iz, it), xmean(itheta(1:nk, iz, it)))
        END IF
    END DO
    DEALLOCATE (ju, xmean, maj, xnorm, ind)
    RETURN
END SUBROUTINE suniZTNET


! Coordinate updates with positive threshold zeta*pf and negative
! threshold zeta*pf + tau*pf3 (no negative values for pf3 > 0 when tau < 0,
! that is tau = infinity). Reuse coefficients and residuals from the
! predecessor recorded in ind; return jerr for incomplete or failed fits.
! With itgrid = 1 or 2, the tau grid is built after the first nzeta cells (the
! first column; see suniZTNET); with itgrid = 3 those cells only set the
! saturation values that order the remaining cells.
SUBROUTINE suniZTNETpath(lam2, maj, nobs, nvars, x, y, ju, pf, pf2, pf3, &
    & pmax, nzeta, ntau, uzeta, utau, eps, maxit, itgrid, flmint, kappa, &
    & napenalty, theta0, theta, itheta, ntheta, apenalty, npass, tausat, &
    & ind, intr, jerr)

    IMPLICIT NONE

    INTEGER :: nobs
    INTEGER :: nvars
    INTEGER :: pmax
    INTEGER :: nzeta
    INTEGER :: ntau
    INTEGER :: maxit
    INTEGER :: itgrid
    INTEGER :: napenalty
    INTEGER :: npass
    INTEGER :: intr
    INTEGER :: jerr
    INTEGER :: ju(nvars)
    INTEGER :: itheta(pmax, nzeta, ntau)
    INTEGER :: ntheta(nzeta, ntau)
    INTEGER :: ind(nzeta*ntau, 4)

    DOUBLE PRECISION :: lam2
    DOUBLE PRECISION :: maj(nvars)
    DOUBLE PRECISION :: x(nobs, nvars)
    DOUBLE PRECISION :: y(nobs)
    DOUBLE PRECISION :: pf(nvars)
    DOUBLE PRECISION :: pf2(nvars)
    DOUBLE PRECISION :: pf3(nvars)
    DOUBLE PRECISION :: uzeta(nzeta)
    DOUBLE PRECISION :: utau(nzeta, ntau)
    DOUBLE PRECISION :: eps
    DOUBLE PRECISION :: flmint
    DOUBLE PRECISION :: kappa
    DOUBLE PRECISION :: tausat(nzeta)
    DOUBLE PRECISION :: theta0(1, nzeta, ntau)
    DOUBLE PRECISION :: theta(pmax, nzeta, ntau)
    DOUBLE PRECISION :: apenalty(nzeta*ntau, 2)

    DOUBLE PRECISION :: d
    DOUBLE PRECISION :: dif
    DOUBLE PRECISION :: thr
    DOUBLE PRECISION :: nulldev
    DOUBLE PRECISION :: ybar
    DOUBLE PRECISION :: oldt
    DOUBLE PRECISION :: u
    DOUBLE PRECISION :: zeta
    DOUBLE PRECISION :: tau
    DOUBLE PRECISION :: negpenalty
    DOUBLE PRECISION :: pospenalty
    DOUBLE PRECISION :: taumax
    DOUBLE PRECISION :: big
    DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: t
    DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: oldtheta
    DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: r

    INTEGER :: k
    INTEGER :: j
    INTEGER :: l
    INTEGER :: vrg
    INTEGER :: ierr
    INTEGER :: ni
    INTEGER :: iz
    INTEGER :: it
    INTEGER :: prevz
    INTEGER :: prevt
    INTEGER :: npenalty
    INTEGER :: hard
    INTEGER :: built
    INTEGER :: lp
    INTEGER, DIMENSION(:), ALLOCATABLE :: mm
    INTEGER, DIMENSION(:), ALLOCATABLE :: satok

    npenalty = nzeta * ntau
    big = HUGE(1.0D0)

    ALLOCATE (t(0:nvars), STAT=jerr)
    ALLOCATE (oldtheta(0:nvars), STAT = ierr)
    jerr = jerr + ierr
    ALLOCATE (mm(1:nvars), STAT=ierr)
    jerr = jerr + ierr
    ALLOCATE (r(1:nobs), STAT=ierr)
    jerr = jerr + ierr
    ALLOCATE (satok(1:nzeta), STAT=ierr)
    jerr = jerr + ierr
    IF (jerr /= 0) RETURN

    ! maj(k) is the mean square of column k (its variance after centering),
    ! so the coordinate update below is the exact minimizer along k, and
    ! maj(k)*d**2 is the mean squared change of the fitted values. Weighting
    ! the convergence test by it, as glmnet does, makes the stopping rule
    ! independent of the column scales (standardize = TRUE or FALSE).

    ! convergence threshold: eps times the null deviance per observation
    ! (variance of y, or mean of y**2 without intercept), so that the
    ! stopping rule does not depend on the scale of y
    IF (intr == 1) THEN
        ybar = SUM(y)/DBLE(nobs)
        nulldev = SUM((y - ybar)**2)/DBLE(nobs)
    ELSE
        nulldev = SUM(y**2)/DBLE(nobs)
    END IF
    IF (nulldev <= 0.0D0) nulldev = 1.0D0
    thr = eps*nulldev

    satok = 0
    tausat = 0.0D0
    taumax = 0.0D0
    built = 0
    IF (itgrid == 1 .OR. itgrid == 2) utau(:, 1) = -1.0D0

    cells: DO l = 1, npenalty
        iz = ind(l, 1)
        it = ind(l, 2)
        prevz = ind(l, 3)
        prevt = ind(l, 4)
        zeta = uzeta(iz)
        tau = utau(iz, it)
        hard = 0
        IF (tau < 0.0D0) hard = 1
        t = 0.0D0
        oldtheta = 0.0D0
        mm = 0
        r = y
        ni = 0
        ! a predecessor skipped for exceeding pmax gives no warm start
        IF (prevz > 0 .AND. prevt > 0) THEN
            IF (ntheta(prevz, prevt) < 0) prevz = 0
        END IF
        IF (prevz > 0 .AND. prevt > 0) THEN
            ni = ntheta(prevz, prevt)
            t(0) = theta0(1, prevz, prevt)
            r = r - t(0)
            DO j = 1, ni
                k = itheta(j, prevz, prevt)
                itheta(j, iz, it) = k
                mm(k) = j
                t(k) = theta(j, prevz, prevt)
                r = r - x(:, k)*t(k)
            END DO
        END IF
        ! -------- OUTER LOOP -------- !
        DO
            IF (intr == 1) oldtheta(0) = t(0)
            IF (ni > 0) oldtheta(itheta(1:ni, iz, it)) = t(itheta(1:ni, iz, it))
            ! -------- MIDDLE LOOP -------- !
            DO
                npass = npass + 1
                dif = 0.0D0
                DO k = 1, nvars
                    IF (ju(k) /= 0) THEN
                        oldt = t(k)
                        u = DOT_PRODUCT(r, x(:, k))
                        u = maj(k) * t(k) + u/DBLE(nobs)
                        pospenalty = zeta * pf(k)
                        negpenalty = tau * pf3(k) + pospenalty
                        IF (hard == 1 .AND. pf3(k) > 0.0D0) negpenalty = big
                        IF (u > pospenalty) THEN
                            t(k) = (u - pospenalty) / &
                                & (maj(k) + pf2(k)*lam2)
                        ELSE IF (u < -negpenalty) THEN
                            t(k) = (u + negpenalty) / &
                                & (maj(k) + pf2(k)*lam2)
                        ELSE
                            t(k) = 0.0D0
                        END IF
                        d = t(k) - oldt
                        IF (ABS(d) > 0.0D0) THEN
                            dif = MAX(dif, maj(k)*d**2)
                            r = r - x(:, k)*d
                            IF (mm(k) == 0) THEN
                                ni = ni + 1
                                IF (ni > pmax) EXIT
                                mm(k) = ni
                                itheta(ni, iz, it) = k
                            END IF
                        END IF
                    END IF
                END DO
                IF (ni > pmax) EXIT
                IF (intr == 1) THEN
                    d = SUM(r)/DBLE(nobs)
                    IF (d /= 0.0D0) THEN
                        t(0) = t(0) + d
                        r = r - d
                        dif = MAX(dif, d**2)
                    END IF
                END IF
                IF (dif < thr) EXIT
                IF (npass > maxit) THEN
                    jerr = -l
                    EXIT cells
                END IF
                ! -------- INNER LOOP -------- !
                DO
                    npass = npass + 1
                    dif = 0.0D0
                    DO j = 1, ni
                        k = itheta(j, iz, it)
                        oldt = t(k)
                        u = DOT_PRODUCT(r, x(:, k))
                        u = maj(k) * t(k) + u/DBLE(nobs)
                        pospenalty = zeta * pf(k)
                        negpenalty = tau * pf3(k) + pospenalty
                        IF (hard == 1 .AND. pf3(k) > 0.0D0) negpenalty = big
                        IF (u > pospenalty) THEN
                            t(k) = (u - pospenalty)/(maj(k) + pf2(k)*lam2)
                        ELSE IF (u < -negpenalty) THEN
                            t(k) = (u + negpenalty)/(maj(k) + pf2(k)*lam2)
                        ELSE
                            t(k) = 0.0D0
                        END IF
                        d = t(k) - oldt
                        IF (ABS(d) > 0.0D0) THEN
                            dif = MAX(dif, maj(k)*d**2)
                            r = r - x(:, k)*d
                        END IF
                    END DO
                    IF (intr == 1) THEN
                        d = SUM(r)/DBLE(nobs)
                        IF (d /= 0.0D0) THEN
                            t(0) = t(0) + d
                            r = r - d
                            dif = MAX(dif, d**2)
                        END IF
                    END IF
                    IF (dif < thr) EXIT
                    IF (npass > maxit) THEN
                        jerr = -l
                        EXIT cells
                    END IF
                END DO
            END DO
            IF (ni > pmax) EXIT
            !-------- FINAL CHECK -------- !
            vrg = 1
            IF ((t(0) - oldtheta(0))**2 >= thr) vrg = 0
            DO j = 1, ni
                k = itheta(j, iz, it)
                IF (maj(k)*(t(k) - oldtheta(k))**2 >= thr) THEN
                    vrg = 0
                    EXIT
                END IF
            END DO
            IF (vrg == 1) EXIT
        END DO
        ! -------- FINAL UPDATE & SAVE RESULTS -------- !
        IF (ni > pmax) THEN
            ! skip this cell and continue the grid; R reports the first skip
            IF (jerr == 0) jerr = -10000 - l
            ni = -1
        END IF
        IF (ni > 0) theta(1:ni, iz, it) = t(itheta(1:ni, iz, it))
        ntheta(iz, it) = ni
        theta0(1, iz, it) = t(0)
        apenalty(l, 1) = zeta
        apenalty(l, 2) = tau
        napenalty = l

        ! -------- SATURATION VALUES -------- !
        ! r is the residual of the first-column fit just computed, the
        ! sign-constrained fit when that column is tau = infinity.
        IF (it == 1 .AND. ni >= 0) THEN
            CALL ztsat(nobs, nvars, x, r, 1.0D0/DBLE(nobs), ju, pf, pf3, &
                & zeta, tausat(iz))
            ! supplied finite first column: no fitted tau exceeds it
            IF (hard == 0) tausat(iz) = MIN(tausat(iz), tau)
            satok(iz) = 1
        END IF
        ! -------- AUTOMATIC TAU GRID -------- !
        IF (itgrid == 3 .AND. l == nzeta) THEN
            ! supplied rows: keep utau, only re-seed the other columns
            CALL gridIndexZTauto(nzeta, ntau, uzeta, utau, tausat, kappa, ind)
        ELSE IF (itgrid > 0 .AND. l == nzeta) THEN
            CALL ztgrid(nzeta, ntau, uzeta, tausat, satok, itgrid, flmint, &
                & kappa, utau, taumax)
            built = 1
            ! the cells fitted so far (column 1) take their grid label
            DO lp = 1, napenalty
                apenalty(lp, 2) = utau(ind(lp, 1), ind(lp, 2))
            END DO
            ! taumax = 0: tau has no effect, so one column is enough
            IF (itgrid == 1 .AND. taumax <= 0.0D0) EXIT cells
            CALL gridIndexZTauto(nzeta, ntau, uzeta, utau, tausat, kappa, ind)
        END IF
    END DO cells

    ! The traversal stopped inside the first column: build the grid from the
    ! rows that were computed, so that utau is defined.
    IF ((itgrid == 1 .OR. itgrid == 2) .AND. built == 0) THEN
        CALL ztgrid(nzeta, ntau, uzeta, tausat, satok, itgrid, flmint, &
            & kappa, utau, taumax)
        DO lp = 1, napenalty
            apenalty(lp, 2) = utau(ind(lp, 1), ind(lp, 2))
        END DO
    END IF
    ! supplied grids: rows whose first-column fit is missing have no
    ! saturation value (-1, NA in R)
    IF (itgrid == 0 .OR. itgrid == 3) THEN
        WHERE (satok == 0) tausat = -1.0D0
    END IF
    DEALLOCATE (t, oldtheta, mm, r, satok)
    RETURN
END SUBROUTINE suniZTNETpath
