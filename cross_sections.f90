      PROGRAM  cross_sections 
      IMPLICIT NONE
      INTEGER, PARAMETER      :: ne=2001, jcapmax=119, jrot=0, nvib=0
      INTEGER, PARAMETER      :: maxOmega=jrot        
      REAL*8,  PARAMETER      :: wa=14.0067d0, wb=15.000109d0, wc=15.000109d0,    &
                                 evj=0.d0
      REAL*8, PARAMETER       :: pi=4.d0*datan(1.d0),           & 
                                 hcross=0.12217863d0,           &
                                 bh2ang=0.52918d0
      CHARACTER*10, PARAMETER :: etype="collision"    ! collision or total
      CHARACTER*40, PARAMETER :: input="totprob.in"
      CHARACTER*40, PARAMETER :: output="shift_crsctn.dat"
      character*48            ::line

      REAL*8, PARAMETER       :: reducm = (wa*(wb+wc))/(wa+wb+wc)
      INTEGER                 :: ie,ijcap,iomega
      REAL*8                  :: prob(0:maxOmega,0:jcapmax,1:ne)
      REAL*8                  :: xsn_vjk(0:maxOmega,1:ne)
      REAL*8                  :: xsn_vj(1:ne), energy(1:ne), ksq(1:ne)
      REAL*8                  :: gk,tot,ecol,pre

!-----Reading probabilites
      OPEN (UNIT=10,FILE=TRIM(input),status="old")
      DO iomega=0,maxOmega
        DO ijcap=iomega,jcapmax
           DO ie=1,ne
              READ(10,*)energy(ie),prob(iomega,ijcap,ie)
           ENDDO
        ENDDO
      ENDDO

!-----Finding k^2 = square of wave vector 
      DO ie=2,ne
          ecol=energy(ie)
        ksq(ie)=(2.d0*reducm*ecol)/hcross**2
      ENDDO 

!-----Finding omega dependent initial state specific cross sections
      DO ie=2,ne           
         pre=pi/(ksq(ie)*DBLE(2*jrot+1))
         DO iomega=0,maxOmega
!------------Finding degeneracy over omega
             IF (iomega==0)THEN
                 gk=1.d0
             ELSE 
                 gk=2.d0
             ENDIF  
!------------Sum over J
             tot=0.d0
             DO ijcap = iomega,jcapmax
                tot=tot+DBLE(2*ijcap+1)*prob(iomega,ijcap,ie)
             ENDDO   
!------------omega-dependent cross sections
             xsn_vjk(iomega,ie)=pre*gk*tot
          ENDDO
      ENDDO 
                              
!-----Sum over Omega-dependent cross sections
          DO ie=2,ne
            tot = 0.d0
            DO iomega=0,maxOmega
               tot=tot+xsn_vjk(iomega,ie)
            ENDDO
            xsn_vj(ie)=tot
          ENDDO

!-----Writing our cross sections
      OPEN (UNIT=20,FILE=TRIM(output))
      DO ie=2,ne
         WRITE(20,*)energy(ie),xsn_vj(ie)*bh2ang**2
      ENDDO 
 

      END PROGRAM  cross_sections
