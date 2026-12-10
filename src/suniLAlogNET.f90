! Binomial lambda-alpha grid; the arguments are those of suniLANET (cell
! (k, m) has positive threshold ulambda(k, m)*(1 - ualpha(m))*pf and negative
! threshold ulambda(k, m)*ualpha(m)*pf3; itgrid = 0 is a rectangle, 3 a
! supplied ratio grid and 4 the automatic ratio grid, whose last column is
! first fitted as the sign-constrained limit alpha -> 1 at positive threshold
! uzeta(k)*pf; negsat is returned as in suniLANET).
SUBROUTINE suniLAlogNET(lam2, nobs, nvars, x, y, jd, pf, pf2, pf3, pmax, &
& nlambda, nalpha, ulambda, ualpha, uzeta, eps, isd, intr, maxit, itgrid, &
& napenalty, theta0, theta, itheta, ntheta, apenalty, npass, negsat, jerr)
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
    CALL suniLAlogNETpath(lam2, nobs, nvars, x, y, ju, pf, pf2, pf3, &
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
END SUBROUTINE suniLAlogNET


! Separate positive and negative thresholds lambda*(1-alpha)*pf and
! lambda*alpha*pf3, solved cell by cell by the shared IRLS grid solver in
! sunilogpath.f90. A rectangle (itgrid = 0) is solved in one stage. A ratio
! grid is solved in two: first its first column (the largest alpha; for
! itgrid = 4 the sign-constrained limit, with a huge negative multiplier, so
! that a column with pf3 > 0 never turns negative while one with pf3 = 0
! keeps an unpenalized negative side), whose saturation values build the
! automatic grid (itgrid = 4) and order the other columns, which are then
! solved.
SUBROUTINE suniLAlogNETpath(lam2, nobs, nvars, x, y, ju, pf, pf2, pf3, &
    & pmax, nlambda, nalpha, ulambda, ualpha, uzeta, eps, maxit, itgrid, &
    & napenalty, theta0, theta, itheta, ntheta, apenalty, npass, negsat, &
    & ind, ncell, intr, jerr)

    IMPLICIT NONE

    DOUBLE PRECISION, PARAMETER :: bignum = 1.0D300
    DOUBLE PRECISION, PARAMETER :: pmin = 1.0D-9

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

    DOUBLE PRECISION :: omax
    DOUBLE PRECISION :: fmax
    DOUBLE PRECISION :: q
    DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: pen
    DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: eta
    DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: rr
    DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: pf0

    INTEGER :: i
    INTEGER :: j
    INTEGER :: k
    INTEGER :: l
    INTEGER :: iz
    INTEGER :: ierr
    INTEGER, DIMENSION(:), ALLOCATABLE :: satok
    INTEGER, DIMENSION(:), ALLOCATABLE :: keep

    ALLOCATE (pen(1:(nlambda*nalpha), 1:3), STAT=jerr)
    ALLOCATE (eta(1:nobs), STAT=ierr)
    jerr = jerr + ierr
    ALLOCATE (rr(1:nobs), STAT=ierr)
    jerr = jerr + ierr
    ALLOCATE (pf0(1:nvars), STAT=ierr)
    jerr = jerr + ierr
    ALLOCATE (satok(1:nlambda), STAT=ierr)
    jerr = jerr + ierr
    ALLOCATE (keep(1:nlambda), STAT=ierr)
    jerr = jerr + ierr
    IF (jerr /= 0) RETURN

    ! saturation of the negative multiplier: ztsat without the positive side
    pf0 = 0.0D0
    satok = 0
    omax = 0.0D0

    IF (itgrid == 0) THEN
        CALL lapen(1, ncell)
        CALL sunilogpathrange(lam2, nobs, nvars, x, y, ju, pf, pf2, pf3, &
            & pmax, nlambda, nalpha, pen, ind, 1, ncell, eps, maxit, intr, &
            & napenalty, theta0, theta, itheta, ntheta, npass, jerr)
    ELSE
        ! -------- FIRST COLUMN: THE LARGEST ALPHA -------- !
        IF (itgrid == 4) THEN
            ! sign-constrained limit alpha -> 1 at positive multiplier zeta
            DO l = 1, nlambda
                pen(l, 1) = uzeta(ind(l, 1))
                pen(l, 2) = bignum
                pen(l, 3) = 0.0D0
            END DO
        ELSE
            CALL lapen(1, nlambda)
        END IF
        CALL sunilogpathrange(lam2, nobs, nvars, x, y, ju, pf, pf2, pf3, &
            & pmax, nlambda, nalpha, pen, ind, 1, nlambda, eps, maxit, intr, &
            & napenalty, theta0, theta, itheta, ntheta, npass, jerr)
        CALL colsat()
        IF (itgrid == 4) THEN
            CALL lagrid(nlambda, nalpha, uzeta, negsat, satok, ulambda, &
                & ualpha, omax)
            keep = 0
            WHERE (satok == 1 .AND. uzeta > 0.0D0) keep = 1
        ELSE
            keep = 1
        END IF
        WHERE (satok == 0) negsat = -1.0D0
        ! -------- OTHER COLUMNS -------- !
        CALL gridIndexLAratio(nlambda, nalpha, ulambda, ualpha, negsat, keep, &
            & ind, ncell)
        IF (ncell > nlambda) THEN
            CALL lapen(nlambda + 1, ncell)
            CALL sunilogpathrange(lam2, nobs, nvars, x, y, ju, pf, pf2, &
                & pf3, pmax, nlambda, nalpha, pen, ind, nlambda + 1, ncell, &
                & eps, maxit, intr, napenalty, theta0, theta, itheta, ntheta, &
                & npass, jerr)
        END IF
    END IF

    DO l = 1, napenalty
        apenalty(l, 1) = ulambda(ind(l, 1), ind(l, 2))
        apenalty(l, 2) = ualpha(ind(l, 2))
    END DO
    WHERE (satok == 0) negsat = -1.0D0
    DEALLOCATE (pen, eta, rr, pf0, satok, keep)
    RETURN

CONTAINS

    ! Saturation values of the negative multiplier from the loss gradient at
    ! the computed fits of the first column, capped at that column's own
    ! negative multiplier when it is finite (itgrid = 3).
    SUBROUTINE colsat()
        INTEGER :: lc
        fmax = LOG(1.0D0/pmin - 1.0D0)
        DO lc = 1, MIN(napenalty, nlambda)
            iz = ind(lc, 1)
            IF (ntheta(iz, nalpha) < 0) CYCLE
            eta = theta0(1, iz, nalpha)
            DO j = 1, ntheta(iz, nalpha)
                k = itheta(j, iz, nalpha)
                eta = eta + x(:, k)*theta(j, iz, nalpha)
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
            CALL ztsat(nobs, nvars, x, rr, 1.0D0/DBLE(nobs), ju, pf0, pf3, &
                & pen(lc, 1), negsat(iz))
            IF (itgrid == 3) negsat(iz) = MIN(negsat(iz), pen(lc, 2))
            satok(iz) = 1
        END DO
    END SUBROUTINE colsat

    ! Multipliers of cells l1..l2: positive threshold lambda*(1 - alpha)*pf,
    ! negative threshold lambda*alpha*pf3.
    SUBROUTINE lapen(l1, l2)
        INTEGER, INTENT(IN) :: l1, l2
        INTEGER :: ll, i1, i2
        DO ll = l1, l2
            i1 = ind(ll, 1)
            i2 = ind(ll, 2)
            pen(ll, 1) = ulambda(i1, i2)*(1.0D0 - ualpha(i2))
            pen(ll, 2) = ulambda(i1, i2)*ualpha(i2)
            pen(ll, 3) = 0.0D0
        END DO
    END SUBROUTINE lapen

END SUBROUTINE suniLAlogNETpath
