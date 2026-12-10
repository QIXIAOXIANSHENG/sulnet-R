! Archived 2026-12-07: automatic sum-rate grids, removed with the sum_rate
! method. Formerly in src/getlambda.f90 (getsr, getsrlog) and
! src/auxiliary.f90 (gridIndexSR).

SUBROUTINE getsr(nobs, nvars, nsum, nrate, usum, urate,&
    & x, y, vp, flmins, flminr, isd, intr)
    IMPLICIT NONE
    DOUBLE PRECISION, PARAMETER :: mfl = 1.0E-6

    INTEGER :: i
    INTEGER :: nobs
    INTEGER :: nvars
    INTEGER :: nsum
    INTEGER :: nrate
    INTEGER :: isd
    INTEGER :: intr

    DOUBLE PRECISION :: x(nobs, nvars)
    DOUBLE PRECISION :: y(nobs)
    DOUBLE PRECISION :: usum(nsum)
    DOUBLE PRECISION :: urate(nrate)
    DOUBLE PRECISION :: flmins
    DOUBLE PRECISION :: flminr
    DOUBLE PRECISION :: vp(nvars)

    DOUBLE PRECISION :: diffz
    DOUBLE PRECISION :: difft
    DOUBLE PRECISION :: maxr
    DOUBLE PRECISION :: minr
    DOUBLE PRECISION :: max_s
    DOUBLE PRECISION :: max_r
    DOUBLE PRECISION :: min_s
    DOUBLE PRECISION :: min_r
    DOUBLE PRECISION :: step


    diffz = 0.0D0
    difft = 0.0D0

    CALL getzt(nobs, nvars, nsum, nrate, usum, urate &
    &, x, y, vp, flmins, flminr, isd, intr, diffz, difft)

    
    IF(flminr < 1.0D0) THEN
        max_s = MAXVAL(usum)
        max_r = MAXVAL(urate)
        min_r = MINVAL(urate)
        min_s = MINVAL(usum)
        maxr = MAX(0.5D0, min_r / (max_s + max_r))
        minr = MIN(1.0D0-mfl, &
            & MAX(max_s, max_r)/(MAX(max_s, max_r)+MIN(min_s, min_r)))
        maxr = maxr / (1 - maxr)
        minr = minr / (1 - minr)
        IF (nrate == 1) THEN
            urate(1) = minr
        ELSE
            step = (LOG(maxr) - LOG(minr)) / DBLE(nrate-1)
            DO i = 1, nrate
                urate(i) = minr * EXP(DBLE(i-1) * step)
            END DO
            ! exact endpoint, so the grid can be passed back in (rate >= 1)
            urate(nrate) = maxr
        END IF
    END IF
    IF(flmins < 1.0D0) THEN
        usum = usum * 2.0D0
    END IF
    
    
END SUBROUTINE getsr

SUBROUTINE getsrlog(nobs, nvars, nsum, nrate, usum, urate,&
    & x, y, vp, flmins, flminr, isd, intr)
    IMPLICIT NONE
    DOUBLE PRECISION, PARAMETER :: mfl = 1.0E-6

    INTEGER :: i
    INTEGER :: nobs
    INTEGER :: nvars
    INTEGER :: nsum
    INTEGER :: nrate
    INTEGER :: isd
    INTEGER :: intr

    DOUBLE PRECISION :: x(nobs, nvars)
    DOUBLE PRECISION :: y(nobs)
    DOUBLE PRECISION :: usum(nsum)
    DOUBLE PRECISION :: urate(nrate)
    DOUBLE PRECISION :: flmins
    DOUBLE PRECISION :: flminr
    DOUBLE PRECISION :: vp(nvars)

    DOUBLE PRECISION :: diffz
    DOUBLE PRECISION :: difft
    DOUBLE PRECISION :: maxr
    DOUBLE PRECISION :: minr
    DOUBLE PRECISION :: max_s
    DOUBLE PRECISION :: max_r
    DOUBLE PRECISION :: min_s
    DOUBLE PRECISION :: min_r
    DOUBLE PRECISION :: step


    diffz = 0.0D0
    difft = 0.0D0

    CALL getztlog(nobs, nvars, nsum, nrate, usum, urate &
    &, x, y, vp, flmins, flminr, isd, intr, diffz, difft)

    
    IF(flminr < 1.0D0) THEN
        max_s = MAXVAL(usum)
        max_r = MAXVAL(urate)
        min_r = MINVAL(urate)
        min_s = MINVAL(usum)
        maxr = MAX(0.5D0, min_r / (max_s + max_r))
        minr = MIN(1.0D0-mfl, &
            & MAX(max_s, max_r)/(MAX(max_s, max_r)+MIN(min_s, min_r)))
        maxr = maxr / (1 - maxr)
        minr = minr / (1 - minr)
        IF (nrate == 1) THEN
            urate(1) = minr
        ELSE
            step = (LOG(maxr) - LOG(minr)) / DBLE(nrate-1)
            DO i = 1, nrate
                urate(i) = minr * EXP(DBLE(i-1) * step)
            END DO
            ! exact endpoint, so the grid can be passed back in (rate >= 1)
            urate(nrate) = maxr
        END IF
    END IF
    IF(flmins < 1.0D0) THEN
        usum = usum * 2.0D0
    END IF


END SUBROUTINE getsrlog

! Visit rate values within decreasing sum levels and select a
! componentwise-stronger predecessor by log side-penalty distance.
! Columns 1:2 of ind are current indices, 3:4 are seed indices (zero if none).
SUBROUTINE gridIndexSR(ns, nr, us, ur, ind)

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: ns, nr
    DOUBLE PRECISION, INTENT(IN) :: us(ns), ur(nr)
    INTEGER, INTENT(OUT) :: ind(ns*nr, 4)

    INTEGER :: i, j, k, l
    INTEGER :: row, bestk, bestl
    DOUBLE PRECISION :: lambda1c, lambda2c
    DOUBLE PRECISION :: lambda1p, lambda2p
    DOUBLE PRECISION :: dist, bestdist
    DOUBLE PRECISION :: tol

    ! us must be ordered from large to small.
    ! ur can be ordered arbitrarily, although increasing order is recommended.
    !
    ! For each current point (us(i), ur(j)), search all points from
    ! stronger S levels and select the closest componentwise-stronger
    ! point in the (log(lambda1), log(lambda2)) space.
    !
    ! lambda1 = S / (1 + r)
    ! lambda2 = S * r / (1 + r)

    ind = 0
    tol = 100.0D0 * EPSILON(1.0D0)

    DO i = 1, ns

        DO j = 1, nr

            row = (i - 1) * nr + j

            ind(row, 1) = i
            ind(row, 2) = j

            ! No stronger S level is available for the first layer.
            IF (i == 1) THEN
                ind(row, 3) = 0
                ind(row, 4) = 0
                CYCLE
            END IF

            lambda1c = us(i) / (1.0D0 + ur(j))
            lambda2c = us(i) * ur(j) / (1.0D0 + ur(j))

            bestdist = HUGE(1.0D0)
            bestk = 0
            bestl = 0

            ! Search from the nearest stronger S layer first.
            DO k = i - 1, 1, -1

                DO l = 1, nr

                    lambda1p = us(k) / (1.0D0 + ur(l))
                    lambda2p = us(k) * ur(l) / (1.0D0 + ur(l))

                    ! The warm-start point must be at least as strongly
                    ! penalized in both directions.
                    IF (lambda1p >= lambda1c * (1.0D0 - tol) .AND. &
                        lambda2p >= lambda2c * (1.0D0 - tol)) THEN

                        dist = (LOG(lambda1p) - LOG(lambda1c))**2 + &
                               (LOG(lambda2p) - LOG(lambda2c))**2

                        IF (dist < bestdist) THEN
                            bestdist = dist
                            bestk = k
                            bestl = l
                        END IF

                    END IF

                END DO

            END DO

            ind(row, 3) = bestk
            ind(row, 4) = bestl

        END DO

    END DO

END SUBROUTINE gridIndexSR
