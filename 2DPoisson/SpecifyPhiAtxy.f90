
 SUBROUTINE SpecifyPhiAtxy( x, y, PhiAtxy )
 USE Kinds, ONLY : idknd
 IMPLICIT NONE
 REAL(KIND=idknd) :: r, PI
 REAL(KIND= idknd),save :: xs,ys
 LOGICAL, SAVE :: FirstCall= .TRUE.
 REAL(KIND= idknd), INTENT(IN) :: x, y
 REAL(KIND= idknd), INTENT(OUT) :: PhiAtxy
 integer :: iu

   IF (FirstCall) then
    OPEN( NEWUNIT= iu, FILE= 'SourceData', STATUS= 'OLD' )
    READ (UNIT= iu, FMT= *) xs, ys
    CLOSE(iu)
    FirstCall = .FALSE.
   END IF

    PI = 4.d0*atan(1.d0)
    r = sqrt((x-xs)**2+(y-ys)**2)
    PhiAtxy= (1/(2.d0*PI))*log(r)

 END SUBROUTINE SpecifyPhiAtxy
