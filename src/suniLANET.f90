! Fit a lambda-alpha grid on the supplied transformed predictor matrix.
! Apply exclusions and optional centering/scaling, then restore theta to the
! input scale. Compressed arrays use (active slot, lambda index, alpha index);
! apenalty records traversal and napenalty counts completed grid fits.
!
! Cell (k, m) has positive threshold ulambda(k, m)*(1 - ualpha(m))*pf and
! negative threshold ulambda(k, m)*ualpha(m)*pf3; ualpha is increasing and
! ulambda(:, m) decreasing.
!
! itgrid = 0: a rectangle, the same lambda vector in every column of ulambda;
!   visited lambda level by lambda level (gridIndexLA).
! itgrid = 3: a ratio grid, one lambda path per alpha column whose rows share
!   their positive threshold (as returned by itgrid = 4, so that CV folds
!   refit the full-data grid). Visited as the zeta-tau grids are: the column
!   of the largest alpha first, then the other columns from the largest alpha
!   down (gridIndexLAratio). The first column's fits give the saturation
!   values that order the warm starts of the others.
! itgrid = 4: the automatic ratio grid (lagrid in getlambda.f90). The last
!   column is first fitted as the sign-constrained limit alpha -> 1 at
!   positive threshold uzeta(k)*pf; its saturation values set ualpha and
!   ulambda, and it takes the label of the largest alpha, which is at or
!   above saturation in every row. Rows whose sign-constrained fit is missing
!   (pmax, pass limit) are left out of the other columns.
!
! negsat returns, for itgrid 3 and 4, the saturation value of every row from
! its first-column fit: the smallest negative multiplier lambda*alpha at which
! that fit solves the problem at the row's positive threshold, capped at the
! column's own lambda*alpha when it is finite (itgrid = 3); -1 where the fit
! is missing and for itgrid = 0.
SUBROUTINE suniLANET(lam2, nobs, nvars, x, y, jd, pf, pf2, pf3, pmax, nlambda,&
& nalpha, ulambda, ualpha, uzeta, eps, isd, intr, maxit, itgrid, napenalty, &
& theta0, theta, itheta, ntheta, apenalty, npass, negsat, jerr)
    IMPLICIT NONE

    INTEGER :: nobs
    INTEGER :: nvars
    INTEGER :: pmax
    INTEGER :: nlambda
    INTEGER :: nalpha
    INTEGER :: isd
    INTEGER :: intr
    INTEGER :: itgrid
    INTEGER :: napenalty
    INTEGER :: npass
    INTEGER :: jerr
    INTEGER :: maxit
    INTEGER :: jd(*)
    INTEGER :: itheta(pmax, nlambda, nalpha)
    INTEGER :: ntheta(nlambda, nalpha)
    DOUBLE PRECISION :: lam2
    DOUBLE PRECISION :: eps
    DOUBLE PRECISION :: x(nobs, nvars)
    DOUBLE PRECISION :: y(nobs)
    DOUBLE PRECISION :: pf(nvars)
    DOUBLE PRECISION :: pf2(nvars)
    DOUBLE PRECISION :: pf3(nvars)
    DOUBLE PRECISION :: ulambda(nlambda, nalpha)
    DOUBLE PRECISION :: ualpha(nalpha)
    DOUBLE PRECISION :: uzeta(nlambda)
    DOUBLE PRECISION :: theta0(1, nlambda, nalpha)
    DOUBLE PRECISION :: theta(pmax, nlambda, nalpha)
    DOUBLE PRECISION :: apenalty(nlambda * nalpha, 2)
    DOUBLE PRECISION :: negsat(nlambda)

    INTEGER :: j
    INTEGER :: l
    INTEGER :: nk
    INTEGER :: iz
    INTEGER :: it
    INTEGER :: ierr
    INTEGER :: ncell
    INTEGER, DIMENSION(:), ALLOCATABLE :: ju
    INTEGER, DIMENSION(:), ALLOCATABLE :: keep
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
    ALLOCATE (ind(1:(nlambda * nalpha), 1:4), STAT=ierr)
    jerr = jerr + ierr
    ALLOCATE (keep(1:nlambda), STAT=ierr)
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
    ! cells never traversed (rows left out of an automatic grid) stay
    ! uncomputed and are never used as warm starts
    ntheta = -1
    negsat = -1.0D0
    ind = 0
    IF (itgrid == 0) THEN
        CALL gridIndexLA(nlambda, nalpha, ulambda(:, 1), ualpha, ind)
        ncell = nlambda*nalpha
    ELSE
        keep = 1
        CALL gridIndexLAratio(nlambda, nalpha, ulambda, ualpha, negsat, keep, &
            & ind, ncell)
    END IF
    CALL suniLANETpath(lam2, maj, nobs, nvars, x, y, ju, pf, pf2, pf3, &
        & pmax, nlambda, nalpha, ulambda, ualpha, uzeta, eps, maxit, itgrid, &
        & napenalty, theta0, theta, itheta, ntheta, apenalty, npass, negsat, &
        & ind, ncell, intr, jerr)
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
    DEALLOCATE (ju, xmean, maj, xnorm, ind, keep)
    RETURN
END SUBROUTINE suniLANET


! Coordinate updates with separate positive and negative thresholds:
! lambda*(1-alpha)*pf and lambda*alpha*pf3. Warm starts use the predecessor
! in ind; the quadratic coordinate denominator adds lam2*pf2. ncell cells of
! ind are traversed. With itgrid = 3 or 4 the first nlambda cells are the
! first column (the largest alpha); after them the saturation values are
! known, the automatic grid (itgrid = 4) is built, and ind and ncell are
! rebuilt for the other columns (see suniLANET).
SUBROUTINE suniLANETpath(lam2, maj, nobs, nvars, x, y, ju, pf, pf2, pf3, &
    & pmax, nlambda, nalpha, ulambda, ualpha, uzeta, eps, maxit, itgrid, &
    & napenalty, theta0, theta, itheta, ntheta, apenalty, npass, negsat, &
    & ind, ncell, intr, jerr)

    IMPLICIT NONE

    INTEGER :: nobs
    INTEGER :: nvars
    INTEGER :: pmax
    INTEGER :: nlambda
    INTEGER :: nalpha
    INTEGER :: maxit
    INTEGER :: itgrid
    INTEGER :: napenalty
    INTEGER :: npass
    INTEGER :: ncell
    INTEGER :: intr
    INTEGER :: jerr
    INTEGER :: ju(nvars)
    INTEGER :: itheta(pmax, nlambda, nalpha)
    INTEGER :: ntheta(nlambda, nalpha)
    INTEGER :: ind(nlambda*nalpha, 4)

    DOUBLE PRECISION :: lam2
    DOUBLE PRECISION :: maj(nvars)
    DOUBLE PRECISION :: x(nobs, nvars)
    DOUBLE PRECISION :: y(nobs)
    DOUBLE PRECISION :: pf(nvars)
    DOUBLE PRECISION :: pf2(nvars)
    DOUBLE PRECISION :: pf3(nvars)
    DOUBLE PRECISION :: ulambda(nlambda, nalpha)
    DOUBLE PRECISION :: ualpha(nalpha)
    DOUBLE PRECISION :: uzeta(nlambda)
    DOUBLE PRECISION :: eps
    DOUBLE PRECISION :: theta0(1, nlambda, nalpha)
    DOUBLE PRECISION :: theta(pmax, nlambda, nalpha)
    DOUBLE PRECISION :: apenalty(nlambda*nalpha, 2)
    DOUBLE PRECISION :: negsat(nlambda)

    DOUBLE PRECISION :: d
    DOUBLE PRECISION :: dif
    DOUBLE PRECISION :: thr
    DOUBLE PRECISION :: nulldev
    DOUBLE PRECISION :: ybar
    DOUBLE PRECISION :: oldt
    DOUBLE PRECISION :: u
    DOUBLE PRECISION :: plam
    DOUBLE PRECISION :: nlam
    DOUBLE PRECISION :: negpenalty
    DOUBLE PRECISION :: pospenalty
    DOUBLE PRECISION :: big
    DOUBLE PRECISION :: omax
    DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: t
    DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: oldtheta
    DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: r
    DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: pf0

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
    INTEGER :: hard
    INTEGER :: built
    INTEGER, DIMENSION(:), ALLOCATABLE :: mm
    INTEGER, DIMENSION(:), ALLOCATABLE :: satok
    INTEGER, DIMENSION(:), ALLOCATABLE :: keep

    big = HUGE(1.0D0)

    ALLOCATE (t(0:nvars), STAT=jerr)
    ALLOCATE (oldtheta(0:nvars), STAT = ierr)
    jerr = jerr + ierr
    ALLOCATE (mm(1:nvars), STAT=ierr)
    jerr = jerr + ierr
    ALLOCATE (r(1:nobs), STAT=ierr)
    jerr = jerr + ierr
    ALLOCATE (pf0(1:nvars), STAT=ierr)
    jerr = jerr + ierr
    ALLOCATE (satok(1:nlambda), STAT=ierr)
    jerr = jerr + ierr
    ALLOCATE (keep(1:nlambda), STAT=ierr)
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

    ! saturation of the negative multiplier: ztsat without the positive side
    pf0 = 0.0D0
    satok = 0
    built = 0
    omax = 0.0D0

    l = 0
    cells: DO
        l = l + 1
        IF (l > ncell) EXIT cells
        iz = ind(l, 1)
        it = ind(l, 2)
        prevz = ind(l, 3)
        prevt = ind(l, 4)
        ! the first column of an automatic grid: the sign-constrained limit
        ! alpha -> 1 at positive multiplier uzeta(iz)
        hard = 0
        IF (itgrid == 4 .AND. built == 0) hard = 1
        IF (hard == 1) THEN
            plam = uzeta(iz)
            nlam = 0.0D0
        ELSE
            plam = ulambda(iz, it) * (1.0D0 - ualpha(it))
            nlam = ulambda(iz, it) * ualpha(it)
        END IF
        t = 0.0D0
        oldtheta = 0.0D0
        mm = 0
        r = y
        ni = 0
        ! a predecessor that was skipped or never traversed gives no warm start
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
                        pospenalty = plam * pf(k)
                        negpenalty = nlam * pf3(k)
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
                        pospenalty = plam * pf(k)
                        negpenalty = nlam * pf3(k)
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
        ! the sign-constrained column gets its label once the grid is built
        apenalty(l, 1) = ulambda(iz, it)
        apenalty(l, 2) = ualpha(it)
        napenalty = l

        ! -------- SATURATION VALUES -------- !
        ! r is the residual of the first-column fit just computed
        IF (itgrid >= 3 .AND. l <= nlambda .AND. ni >= 0) THEN
            CALL ztsat(nobs, nvars, x, r, 1.0D0/DBLE(nobs), ju, pf0, pf3, &
                & plam, negsat(iz))
            ! supplied first column: no fitted alpha exceeds it
            IF (hard == 0) negsat(iz) = MIN(negsat(iz), nlam)
            satok(iz) = 1
        END IF
        ! -------- GRID AND ORDER OF THE OTHER COLUMNS -------- !
        IF (itgrid >= 3 .AND. l == nlambda) CALL labuild()
    END DO cells

    ! The traversal stopped inside the first column: build the grid from the
    ! rows that were computed, so that ulambda and ualpha are defined.
    IF (itgrid == 4 .AND. built == 0) CALL labuild()
    WHERE (satok == 0) negsat = -1.0D0
    DEALLOCATE (t, oldtheta, mm, r, pf0, satok, keep)
    RETURN

CONTAINS

    ! After the first column: build the automatic grid and relabel its
    ! sign-constrained column (itgrid = 4), then order the other columns.
    SUBROUTINE labuild()
        INTEGER :: lp
        IF (itgrid == 4) THEN
            CALL lagrid(nlambda, nalpha, uzeta, negsat, satok, ulambda, &
                & ualpha, omax)
            DO lp = 1, napenalty
                apenalty(lp, 1) = ulambda(ind(lp, 1), ind(lp, 2))
                apenalty(lp, 2) = ualpha(ind(lp, 2))
            END DO
            keep = 0
            WHERE (satok == 1 .AND. uzeta > 0.0D0) keep = 1
        ELSE
            keep = 1
        END IF
        built = 1
        WHERE (satok == 0) negsat = -1.0D0
        CALL gridIndexLAratio(nlambda, nalpha, ulambda, ualpha, negsat, keep, &
            & ind, ncell)
    END SUBROUTINE labuild

END SUBROUTINE suniLANETpath
