
 SUBROUTINE SpecifyPhiAtxy( x, y, PhiAtxy )
 ! Boundary value at (x,y) for the Laplace problem of phi1 (eq. (5)):
 !
 !    f(r; rs) = 1/(2 pi) ln|r - rs|
 !
 ! or one of its derivatives with respect to the source position rs.
 ! The Laplace problem is linear, so the solution obtained with the
 ! differentiated boundary value is the derivative of phi1 w.r.t. rs.
 !
 ! Everything is read from the file 'SourceData' on the first call:
 !    xs, ys       ! Source position.
 !    nxs, nys     ! Order of the derivative w.r.t. xs and ys, nxs+nys <= 2.
 USE Kinds, ONLY : idknd
 IMPLICIT NONE
 REAL(KIND= idknd), INTENT(IN) :: x, y
 REAL(KIND= idknd), INTENT(OUT) :: PhiAtxy

 REAL(KIND= idknd), SAVE :: xs, ys
 INTEGER, SAVE :: nxs, nys
 LOGICAL, SAVE :: FirstCall= .TRUE.
 REAL(KIND= idknd) :: PI, dx, dy, r2
 INTEGER :: iu

    IF (FirstCall) THEN
       OPEN( NEWUNIT= iu, FILE= 'SourceData', STATUS= 'OLD' )
       READ (UNIT= iu, FMT= *) xs, ys
       READ (UNIT= iu, FMT= *) nxs, nys
       CLOSE( UNIT= iu, STATUS= 'KEEP' )
       WRITE (*,*) 'SpecifyPhiAtxy: xs, ys, nxs, nys:', xs, ys, nxs, nys
       IF (nxs < 0 .OR. nys < 0 .OR. nxs + nys > 2) THEN
          STOP 'SpecifyPhiAtxy: need nxs, nys >= 0 and nxs+nys <= 2.'
       END IF
       FirstCall= .FALSE.
    END IF

    PI= 4.d0*atan(1.d0)
    dx= x - xs
    dy= y - ys
    r2= dx**2 + dy**2

    SELECT CASE (10*nxs + nys)
    CASE (0)                                    ! f
       PhiAtxy= log(r2) / (4*PI)
    CASE (10)                                   ! df/dxs
       PhiAtxy= -dx / (2*PI*r2)
    CASE (1)                                    ! df/dys
       PhiAtxy= -dy / (2*PI*r2)
    CASE (20)                                   ! d2f/dxs2
       PhiAtxy= (dy**2 - dx**2) / (2*PI*r2**2)
    CASE (2)                                    ! d2f/dys2
       PhiAtxy= (dx**2 - dy**2) / (2*PI*r2**2)
    CASE (11)                                   ! d2f/dxs dys
       PhiAtxy= -dx*dy / (PI*r2**2)
    END SELECT

 END SUBROUTINE SpecifyPhiAtxy
