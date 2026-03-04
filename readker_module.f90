MODULE readkermod

  CHARACTER*150 eventid,staid
  REAL, DIMENSION (:), ALLOCATABLE :: klon,klat,kdep,tl
  INTEGER :: npp,ipp,Ier

CONTAINS
!  SUBROUTINE readker(infile,phig,thetag,r,ker)
  SUBROUTINE readker(infile)
  CHARACTER*150 infile


  npp = 0

  OPEN(1,FILE=trim(infile),STATUS='old')
  DO
    IF(Ier < 0) EXIT
    npp = npp + 1 
  END DO
  
  REWIND 1
  
  ALLOCATE(klon(npp),klat(npp),kdep(npp),tl(npp))
  
  DO ipp = 1,npp
    READ(1,*) klon(ipp),klat(ipp),kdep(ipp),tl(ipp)
  END DO

  CLOSE(1)

  END SUBROUTINE readker

END MODULE readkermod
