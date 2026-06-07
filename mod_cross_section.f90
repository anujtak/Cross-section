PROGRAM cross_section

IMPLICIT NONE

INTEGER, PARAMETER :: ne = 2998
INTEGER, PARAMETER :: jcapmax = 120
INTEGER, PARAMETER :: jrot = 1

INTEGER :: ijcap, ie, iomega
INTEGER :: maxOmega
INTEGER :: ios

REAL*8 :: energy(ne)
REAL*8 :: prob(0:0, 0:jcapmax, ne)
REAL*8 :: sigma(ne)
REAL*8 :: gk
REAL*8 :: dummyE

CHARACTER(len=200) :: input

! -------------------------------------------------------
! ASSUMPTION (same physics, made explicit)
! Probability files are TOTAL-J resolved only
! No Ω-resolved probabilities exist in totprob.in
! -------------------------------------------------------

maxOmega = 0      ! ***** CRITICAL FIX *****

input = 'totprob.in'

OPEN(UNIT=10, FILE=TRIM(input), STATUS='old')

! -------------------------------------------------------
! READ PROBABILITIES
! File structure:
! J = 0 → 120
! Each J block has exactly ne lines
! -------------------------------------------------------
OPEN(UNIT=10, FILE=TRIM(input), STATUS='old')

DO ijcap = 0, jcapmax
   DO ie = 1, ne

      IF (ijcap == 0) THEN
         READ(10,*,IOSTAT=ios) energy(ie), prob(0,ijcap,ie)
      ELSE
         READ(10,*,IOSTAT=ios) dummyE, prob(0,ijcap,ie)
      END IF

      IF (ios /= 0) THEN
         PRINT *, 'EOF ERROR at J =', ijcap, ' ie =', ie
         STOP
      END IF

   END DO
END DO

CLOSE(10)

! -------------------------------------------------------
! INITIALIZE CROSS SECTION
! -------------------------------------------------------

sigma(:) = 0.0D0

! -------------------------------------------------------
! CROSS SECTION SUMMATION (UNCHANGED PHYSICS)
! -------------------------------------------------------

DO ijcap = 0, jcapmax

   iomega = 0

   ! degeneracy factor (unchanged logic)
   IF (iomega == 0) THEN
      gk = 1.0D0
   ELSE
      gk = 2.0D0
   ENDIF

   DO ie = 1, ne
      sigma(ie) = sigma(ie) + gk * (2.0D0*ijcap + 1.0D0) * prob(0,ijcap,ie)
   END DO

END DO

! -------------------------------------------------------
! OUTPUT
! -------------------------------------------------------

OPEN(20, FILE='cross_section.out', STATUS='replace')

DO ie = 1, ne
   WRITE(20, '(2E20.10)')energy(ie), sigma(ie)
END DO

CLOSE(20)

PRINT *, 'Cross section calculation completed successfully.'

END PROGRAM cross_section

