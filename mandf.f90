PROGRAM mand
  USE omp_lib
  IMPLICIT NONE

  INTEGER :: i, j, it
  INTEGER, PARAMETER :: Nx = 2000, Ny = 2000
  INTEGER, PARAMETER :: max_steps = 1000
  REAL*8 :: x, y
  COMPLEX*16 :: z0
  REAL*8 :: ext(4) = (/ -2.0d0, 1.0d0, -1.5d0, 1.5d0 /)

  !$OMP PARALLEL DO PRIVATE(j,x,y,z0,it)
  DO i = 1, Nx
     DO j = 1, Ny
        x = ext(1) + (ext(2)-ext(1))*(i-1.d0)/(Nx-1.d0)
        y = ext(3) + (ext(4)-ext(3))*(j-1.d0)/(Ny-1.d0)
        z0 = DCMPLX(x,y)

        it = Mandelb(z0, max_steps)

        IF (it == max_steps) THEN
           PRINT *, x, y, 0.0
        ELSE
           PRINT *, x, y, it
        END IF
     END DO
  END DO
  !$OMP END PARALLEL DO

CONTAINS

  INTEGER FUNCTION Mandelb(z0, max_steps)
    IMPLICIT NONE
    COMPLEX*16, INTENT(IN) :: z0
    INTEGER, INTENT(IN)    :: max_steps
    COMPLEX*16 :: z
    INTEGER :: k

    z = (0.0d0, 0.0d0)

    DO k = 1, max_steps
       IF (ABS(z) > 2.0d0) THEN
          Mandelb = k
          RETURN
       END IF
       z = z*z + z0
    END DO

    Mandelb = max_steps
  END FUNCTION Mandelb

END PROGRAM mand
