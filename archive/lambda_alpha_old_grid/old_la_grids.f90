! Archived 2026-12-07: the old automatic lambda-alpha grid (one lambda vector
! 2*zeta for every alpha, alpha linear from 1/2 to 1/(1 + lambda.factor)),
! replaced by the ratio grid (lagrid in src/getlambda.f90). Formerly in
! src/getlambda.f90.

SUBROUTINE getla(nobs, nvars, nlambda, nalpha, ulambda, ualpha,&
    & x, y, vp, flmin, flmina, isd, intr)
    IMPLICIT NONE
    DOUBLE PRECISION, PARAMETER :: mfl = 1.0E-6

    INTEGER :: i
    INTEGER :: nobs
    INTEGER :: nvars
    INTEGER :: nlambda
    INTEGER :: nalpha
    INTEGER :: isd
    INTEGER :: intr

    DOUBLE PRECISION :: x(nobs, nvars)
    DOUBLE PRECISION :: y(nobs)
    DOUBLE PRECISION :: ulambda(nlambda)
    DOUBLE PRECISION :: ualpha(nalpha)
    DOUBLE PRECISION :: flmin
    DOUBLE PRECISION :: flmina
    DOUBLE PRECISION :: vp(nvars)

    DOUBLE PRECISION :: diffz
    DOUBLE PRECISION :: difft
    DOUBLE PRECISION :: maxa
    DOUBLE PRECISION :: mina
    DOUBLE PRECISION :: max_l
    DOUBLE PRECISION :: max_a
    DOUBLE PRECISION :: min_a
    DOUBLE PRECISION :: min_l


    diffz = 0.0D0
    difft = 0.0D0

    CALL getzt(nobs, nvars, nlambda, nalpha, ulambda, ualpha &
    &, x, y, vp, flmin, flmina, isd, intr, diffz, difft)

    
    IF(flmina < 1.0D0) THEN
        max_l = MAXVAL(ulambda)
        max_a = MAXVAL(ualpha)
        min_a = MINVAL(ualpha)
        min_l = MINVAL(ulambda)
        maxa = MAX(0.5D0, min_a / (max_l + max_a))
        mina = MIN(1.0D0-mfl, &
            & MAX(max_l, max_a)/(MAX(max_l, max_a)+MIN(min_l, min_a)))
        IF (nalpha == 1) THEN
            ualpha(1) = mina
        ELSE
            DO i = 1, nalpha
                ualpha(i) = mina + (maxa - mina) * DBLE(i - 1) / DBLE(nalpha - 1)
            END DO
            ! exact endpoint, so the grid can be passed back in (alpha >= 0.5)
            ualpha(nalpha) = maxa
        END IF
    END IF
    IF(flmin < 1.0D0) THEN
        ulambda = ulambda * 2.0D0
    END IF
    
    
END SUBROUTINE getla

SUBROUTINE getlalog(nobs, nvars, nlambda, nalpha, ulambda, ualpha,&
    & x, y, vp, flmin, flmina, isd, intr)
    IMPLICIT NONE
    DOUBLE PRECISION, PARAMETER :: mfl = 1.0E-6

    INTEGER :: i
    INTEGER :: nobs
    INTEGER :: nvars
    INTEGER :: nlambda
    INTEGER :: nalpha
    INTEGER :: isd
    INTEGER :: intr

    DOUBLE PRECISION :: x(nobs, nvars)
    DOUBLE PRECISION :: y(nobs)
    DOUBLE PRECISION :: ulambda(nlambda)
    DOUBLE PRECISION :: ualpha(nalpha)
    DOUBLE PRECISION :: flmin
    DOUBLE PRECISION :: flmina
    DOUBLE PRECISION :: vp(nvars)

    DOUBLE PRECISION :: diffz
    DOUBLE PRECISION :: difft
    DOUBLE PRECISION :: maxa
    DOUBLE PRECISION :: mina
    DOUBLE PRECISION :: max_l
    DOUBLE PRECISION :: max_a
    DOUBLE PRECISION :: min_a
    DOUBLE PRECISION :: min_l


    diffz = 0.0D0
    difft = 0.0D0

    CALL getztlog(nobs, nvars, nlambda, nalpha, ulambda, ualpha &
    &, x, y, vp, flmin, flmina, isd, intr, diffz, difft)

    
    IF(flmina < 1.0D0) THEN
        max_l = MAXVAL(ulambda)
        max_a = MAXVAL(ualpha)
        min_a = MINVAL(ualpha)
        min_l = MINVAL(ulambda)
        maxa = MAX(0.5D0, min_a / (max_l + max_a))
        mina = MIN(1.0D0-mfl, &
            & MAX(max_l, max_a)/(MAX(max_l, max_a)+MIN(min_l, min_a)))
        IF (nalpha == 1) THEN
            ualpha(1) = mina
        ELSE
            DO i = 1, nalpha
                ualpha(i) = mina + (maxa - mina) * DBLE(i - 1) / DBLE(nalpha - 1)
            END DO
            ! exact endpoint, so the grid can be passed back in (alpha >= 0.5)
            ualpha(nalpha) = maxa
        END IF
    END IF
    IF(flmin < 1.0D0) THEN
        ulambda = ulambda * 2.0D0
    END IF
    
    
END SUBROUTINE getlalog
