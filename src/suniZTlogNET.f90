! Binomial zeta-tau grid; the arguments are those of suniZTNET (utau holds
! one tau value per cell, a negative value is tau = infinity, itgrid = 1 or 2
! builds the tau grid from the sign-constrained first column, and itgrid = 3
! fits supplied rows in the order of the automatic grids; tausat is returned
! for every itgrid as in suniZTNET).
SUBROUTINE suniZTlogNET(lam2, nobs, nvars, x, y, jd, pf, pf2, pf3, pmax, nzeta,&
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
        CALL gridIndexZT(nzeta, ntau, uzeta, utau(1, :), ind, 0.0D0, 1.0D0)
    END IF
    CALL suniZTlogNETpath(lam2, nobs, nvars, x, y, ju, pf, pf2, pf3, &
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
END SUBROUTINE suniZTlogNET


! Positive threshold zeta*pf and negative threshold zeta*pf + tau*pf3,
! solved cell by cell by the shared IRLS grid solver in sunilogpath.f90.
! tau = infinity (utau < 0) gets a huge tau multiplier, so a column with
! pf3 > 0 never turns negative while one with pf3 = 0 keeps both signs.
! With itgrid > 0 the first column (tau = infinity) is solved first; its
! saturation values set the tau values of the other columns (ztgrid in
! getlambda.f90; itgrid = 3 keeps the supplied values) and order them, and
! those columns are then solved.
SUBROUTINE suniZTlogNETpath(lam2, nobs, nvars, x, y, ju, pf, pf2, pf3, &
    & pmax, nzeta, ntau, uzeta, utau, eps, maxit, itgrid, flmint, kappa, &
    & napenalty, theta0, theta, itheta, ntheta, apenalty, npass, tausat, &
    & ind, intr, jerr)

    IMPLICIT NONE

    DOUBLE PRECISION, PARAMETER :: bigtau = 1.0D300
    DOUBLE PRECISION, PARAMETER :: pmin = 1.0D-9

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

    DOUBLE PRECISION :: taumax
    DOUBLE PRECISION :: fmax
    DOUBLE PRECISION :: q
    DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: pen
    DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: eta
    DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: rr

    INTEGER :: i
    INTEGER :: j
    INTEGER :: k
    INTEGER :: l
    INTEGER :: iz
    INTEGER :: it
    INTEGER :: ierr
    INTEGER :: ncell
    INTEGER, DIMENSION(:), ALLOCATABLE :: satok

    ncell = nzeta*ntau
    ALLOCATE (pen(1:ncell, 1:3), STAT=jerr)
    ALLOCATE (eta(1:nobs), STAT=ierr)
    jerr = jerr + ierr
    ALLOCATE (rr(1:nobs), STAT=ierr)
    jerr = jerr + ierr
    ALLOCATE (satok(1:nzeta), STAT=ierr)
    jerr = jerr + ierr
    IF (jerr /= 0) RETURN

    satok = 0
    tausat = 0.0D0
    taumax = 0.0D0
    IF (itgrid == 1 .OR. itgrid == 2) utau(:, 1) = -1.0D0

    IF (itgrid == 0) THEN
        CALL ztlogpen(1, ncell)
        CALL sunilogpathrange(lam2, nobs, nvars, x, y, ju, pf, pf2, pf3, &
            & pmax, nzeta, ntau, pen, ind, 1, ncell, eps, maxit, intr, &
            & napenalty, theta0, theta, itheta, ntheta, npass, jerr)
        CALL colsat()
    ELSE
        ! -------- FIRST COLUMN: TAU = INFINITY -------- !
        CALL ztlogpen(1, nzeta)
        CALL sunilogpathrange(lam2, nobs, nvars, x, y, ju, pf, pf2, pf3, &
            & pmax, nzeta, ntau, pen, ind, 1, nzeta, eps, maxit, intr, &
            & napenalty, theta0, theta, itheta, ntheta, npass, jerr)
        CALL colsat()
        IF (itgrid /= 3) THEN
            CALL ztgrid(nzeta, ntau, uzeta, tausat, satok, itgrid, flmint, &
                & kappa, utau, taumax)
        END IF
        ! -------- OTHER COLUMNS -------- !
        ! taumax = 0 (rectangular): tau has no effect, one column is enough
        IF (.NOT. (itgrid == 1 .AND. taumax <= 0.0D0) .AND. ntau > 1) THEN
            CALL gridIndexZTauto(nzeta, ntau, uzeta, utau, tausat, kappa, ind)
            CALL ztlogpen(nzeta + 1, ncell)
            CALL sunilogpathrange(lam2, nobs, nvars, x, y, ju, pf, pf2, &
                & pf3, pmax, nzeta, ntau, pen, ind, nzeta + 1, ncell, eps, &
                & maxit, intr, napenalty, theta0, theta, itheta, ntheta, &
                & npass, jerr)
        END IF
    END IF

    DO l = 1, napenalty
        iz = ind(l, 1)
        it = ind(l, 2)
        apenalty(l, 1) = uzeta(iz)
        apenalty(l, 2) = utau(iz, it)
    END DO
    ! supplied grids: rows whose first-column fit is missing have no
    ! saturation value (-1, NA in R)
    IF (itgrid == 0 .OR. itgrid == 3) THEN
        WHERE (satok == 0) tausat = -1.0D0
    END IF
    DEALLOCATE (pen, eta, rr, satok)
    RETURN

CONTAINS

    ! Saturation values from the loss gradient at the computed fits of
    ! column 1 (the sign-constrained fits when that column is tau =
    ! infinity), capped at that column's tau when it is finite.
    SUBROUTINE colsat()
        INTEGER :: lc
        fmax = LOG(1.0D0/pmin - 1.0D0)
        DO lc = 1, napenalty
            iz = ind(lc, 1)
            IF (ind(lc, 2) /= 1 .OR. ntheta(iz, 1) < 0) CYCLE
            eta = theta0(1, iz, 1)
            DO j = 1, ntheta(iz, 1)
                k = itheta(j, iz, 1)
                eta = eta + x(:, k)*theta(j, iz, 1)
            END DO
            DO i = 1, nobs
                IF (eta(i) < -fmax) THEN
                    q = 0.0D0
                ELSE IF (eta(i) > fmax) THEN
                    q = 1.0D0
                ELSE
                    q = 1.0D0/(1.0D0 + EXP(-eta(i)))
                END IF
                rr(i) = 0.5D0*(1.0D0 + y(i)) - q
            END DO
            CALL ztsat(nobs, nvars, x, rr, 1.0D0/DBLE(nobs), ju, pf, pf3, &
                & uzeta(iz), tausat(iz))
            IF (utau(iz, 1) >= 0.0D0) tausat(iz) = MIN(tausat(iz), utau(iz, 1))
            satok(iz) = 1
        END DO
    END SUBROUTINE colsat

    ! Multipliers of cells l1..l2: positive threshold zeta*pf, negative
    ! threshold tau*pf3 + zeta*pf.
    SUBROUTINE ztlogpen(l1, l2)
        INTEGER, INTENT(IN) :: l1, l2
        INTEGER :: ll
        DO ll = l1, l2
            pen(ll, 1) = uzeta(ind(ll, 1))
            pen(ll, 2) = utau(ind(ll, 1), ind(ll, 2))
            IF (pen(ll, 2) < 0.0D0) pen(ll, 2) = bigtau
            pen(ll, 3) = uzeta(ind(ll, 1))
        END DO
    END SUBROUTINE ztlogpen

END SUBROUTINE suniZTlogNETpath
