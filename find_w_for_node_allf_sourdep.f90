MODULE grid
  REAL,DIMENSION(:,:),ALLOCATABLE :: glon,glat,gx,gy
END MODULE grid

MODULE tranco
  real :: trans(3,3)
END MODULE tranco

PROGRAM buildG3D
  USE grid
  USE tranco
  IMPLICIT NONE
  REAL,DIMENSION(:,:),ALLOCATABLE :: xy_ray,w_node
  REAL,DIMENSION(:,:),ALLOCATABLE :: G,Cm
  REAL,DIMENSION(:,:),ALLOCATABLE :: dat,dcd,datc,ieve,ista,indd
  REAL,DIMENSION(:),ALLOCATABLE :: sumG,sumG2,sumGZ,sumG3
  LOGICAL,DIMENSION(:),ALLOCATABLE :: ll
  INTEGER :: ipath,lp,np,ip,j_last,i,j,k,l,iv,jj,iif
  INTEGER :: nx,ny,nz,ix,iy,iz,lx,ly,lz
  INTEGER :: n1,n2,n3,n4,nnp,lof,sta,iolenGd
  INTEGER :: j1,j2,j3,j4,j5,j6,j7,j8,pha
  INTEGER :: inot,nface,nnode,neve,nsta,tneve,newieve
  INTEGER :: ngmatc,ngmatr,ngmatr2,cmc
  INTEGER :: a,iix,iiy,iiz,x1,x2,y1,y2,z1,z2,z3,z4,n
  INTEGER :: prec,minf,maxf,nf,ii,kk,nneve
  REAL :: x0,y0,z0,dx,dy,dz,rpd,xx,yy,zz,f
  REAL :: pi,ga,dQ,datc2,dQp,dQs,ga1D
  REAL :: dxx,dyy,dzz,tt,x,y,z,prior
  REAL :: tmp,xm,ym,zm,damp1,datsq
  REAL :: xi,eta,lamd,igc,jgc,lonp,latp
  REAL :: xc,xc1,xc2,yc,yc1,yc2,zc,dx2,dy2,dz2
  REAL :: w1,w2,w3,w4,w5,w6,w7,w8
  REAL :: depth(61),Q0S(61),Q0P(61),QSi(61),QPi(61)
  REAL :: damp2(61),dQP1(61),dQS1(61),dQP2(61),dQS2(61)
  CHARACTER :: infile*100,ray*100,outform*500,dfile*100,phase*1

  pi = asin(1.0)*2

! Read ray paths file--------------------------
  PRINT *,' input raypath coordinates file'
  READ(*,'(a)')infile
  PRINT *,' how many paths?'
  READ(*,*)nnp
  PRINT *,' phase (Enter 1 or 2, 1=P, 2=S)?'
  READ(*,*) pha
!  PRINT *,' frequency?'
!  READ(*,*)f
  PRINT *,' number of events and stations?'
  READ(*,*) neve,nsta
  PRINT *,' minf and maxf?'
  READ(*,*) minf,maxf
  PRINT *,' how much is the prior?'
  READ(*,*) prior
!  PRINT *,' input the data file'
!  READ(*,'(a)') dfile

!-----------------------------------------------

! Read mesh.config-------------------------------
  OPEN(72,FILE='mesh.config')
  READ(72,'(6i5,3f15.5)')lx,ly,lz,nx,ny,nz
  READ(72,'(6f15.5)')x0,y0,z0,dx,dy,dz
  READ(72,'(3f15.5)')((trans(i,j),j=1,3),i=1,3)
  CLOSE(72)
!-----------------------------------------------


  nf=maxf-minf+1
  nface=nx*ny
  nnode=nx*ny*nz
  tneve=neve*nf
  ngmatc=nnode+tneve+nsta*2
  ngmatr=nnode+tneve+nsta*2+1
  ngmatr2=nnp*nf+nnode+tneve+nsta*2+1
!  ngmatc=nnode
!  ngmatr=nnp+nnode
!  ngmatr=nnp+nnode*2
  dx2=dx/2.
  dy2=dy/2.
  dz2=dz/2.


  OPEN (99,FILE='Gram.txt',FORM='UNFORMATTED')
  WRITE(99) ngmatr2,nx,ny,nz

! Read data and error of the data---------------
  ALLOCATE (dat(nf,nnp),ieve(nf,nnp),ista(nf,nnp),dcd(nf,nnp))
  ALLOCATE(datc(nf,nnp),indd(nf,nnp))
  ALLOCATE(ll(nnp))

  IF (pha .EQ. 1) THEN
    WRITE(phase,'(a1)') "P"
!    ga1D=0.31
  ELSE IF (pha .EQ. 2) THEN
    WRITE(phase,'(a1)') "S"
!    ga1D=0.37
  ENDIF

  ii = 1 
  datsq=0.

  DO iif = minf,maxf
    

    IF (iif .EQ. 10) THEN
!      WRITE(dfile,'(i2,a,a1,a)') iif,"Hz",phase,"_data_v6.txt"
      WRITE(dfile,'(i2,a,a1,a)') iif,"Hz",phase,"_post1D_v3.txt"
    ELSE
!      WRITE(dfile,'(i1,a,a1,a)') iif,"Hz",phase,"_data_v6.txt"
      WRITE(dfile,'(i1,a,a1,a)') iif,"Hz",phase,"_post1D_v3.txt"
    ENDIF
    l = index(dfile,' ')
    IF (dfile(l:l) .EQ. ' ') THEN
      l = l-1
    ENDIF

    WRITE(*,*) dfile(1:l)

    OPEN(12,FILE=dfile(1:l))
    DO i = 1,nnp
!     READ(12,*) ieve(i),ista(i),dat(i),dcd(i),tmp
      READ(12,*) ieve(ii,i),ista(ii,i),dat(ii,i),dcd(ii,i),tmp,indd(ii,i),tmp
!     READ(12,*) ieve(i),ista(i),tmp,dcd(i),dat(i)
      datsq=datsq+dat(ii,i)**2
!      datc(ii,i)=(dat(ii,i)+0.35)/SQRT(dcd(ii,i))
      datc(ii,i)=(dat(ii,i))/SQRT(dcd(ii,i))
    ENDDO
    CLOSE(12)
    ii = ii + 1
  ENDDO
  datc2=0.

!------------------------------------------------

  write(*,*) "check"

! Read Mesh---------------------------------
  ALLOCATE(glon(nx,ny),glat(nx,ny),gx(nx,ny),gy(nx,ny))

  OPEN(73,FILE='mesh.xy2')
  DO j = 1,ny
    DO i = 1,nx
      READ(73,'(4F10.3)') glon(i,j),glat(i,j),gx(i,j),gy(i,j)
    ENDDO
  ENDDO
  CLOSE(73)
!--------------------------------------------

  ALLOCATE (G(2,ngmatc))
  ALLOCATE (w_node(nnp,nnode))
  w_node=0.

  l = index(infile,' ')
  IF (infile(l:l) .EQ. ' ') THEN
    l = l-1
  ENDIF

  ALLOCATE(sumG(nnode),sumG2(ngmatc),sumGZ(nz),sumG3(ngmatc))
  sumG=0.
  sumG2=0.
  sumGZ=0.
  OPEN(4,FILE="kernel.dat")
  OPEN(14,FILE="precon.dat")

  OPEN(1,FILE=infile(1:l))

! Distribute the ray path (segmented travel time for attenuation)
! onto the mesh

  DO ipath = 1,nnp
    write(*,*) ipath
    READ(1,'(i4,1x,a95)') np,ray
    lp=index(ray,' ')
    IF(ray(lp:lp) .EQ. ' ') THEN
      lp = lp - 1
    ENDIF

!    write(*,*) ray(1:lp),np

    OPEN(2,FILE=ray(1:lp)) 
!    READ(2,*) np

    ALLOCATE (xy_ray(4,np))

    READ(2,*)(xy_ray(1,ip),xy_ray(2,ip),xy_ray(3,ip),xy_ray(4,ip),ip=1,np)
!    write(*,*) (xy_ray(1,ip),xy_ray(2,ip),xy_ray(3,ip),xy_ray(4,ip),ip=1,1)
!    write(*,*) (xy_ray(1,ip),xy_ray(2,ip),xy_ray(3,ip),xy_ray(4,ip),ip=np,np)

!    write(*,*) ray(1:lp),np
    CLOSE(2)
!-------------------------------------------------------
!   for point at xy_ray, find the grid index for the upper-left node ix,iy
!   ix,iy will be the 4th point; j1,j2,j3,j4 is ordered from
!   the lower-left and counter-colckwise
!-------------------------------------------------------
!       do j = 1,nnode
!        w_node(ipath,j)=0.
!  or         w_node(ipath,j)=0.
!       enddo

    DO ip=1,np
!    WRITE(*,*)ipath,ip

!---------------- find the node index for xm,ym
!      xm=(xy_ray(1,ip)+xy_ray(1,ip+1))/2.
!      ym=(xy_ray(2,ip)+xy_ray(2,ip+1))/2.
!      zm=(xy_ray(3,ip)+xy_ray(3,ip+1))/2.
      
      xm=xy_ray(1,ip)
      ym=xy_ray(2,ip)
      zm=xy_ray(3,ip)
!      write(*,*) xm,ym,zm
      IF (zm .lt. 0.) zm=0.

      iz=int(zm/dz+1.0001)

      DO j = 1,ny-1
        DO i = 1,nx-1
!          IF (xm .GT. glon(i,j) .AND. xm .LT. glon(i+1,j+1) &
!        .AND. ym .GT. glat(i+1,j) .AND. ym .LT. glat(i,j+1)) THEN
          IF (xm .GT. glon(i,j) .AND. xm .LT. glon(i+1,j+1) &
        .AND. ym .GT. glat(i,j) .AND. ym .LT. glat(i+1,j+1)) THEN
            CALL area(xm,ym,i,j,inot)
            IF (inot .EQ. 1) THEN
              ix=i
              iy=j
              EXIT
            ENDIF
          ENDIF
        ENDDO
      ENDDO


!     write(*,*) ix,iy,iz,zm

!---------------- find the center of the cell
      zc=(iz-1)*dz+dz2

      xc1=0.5*(glon(ix,iy)+glon(ix+1,iy))
      xc2=0.5*(glon(ix,iy+1)+glon(ix+1,iy+1))
      xc=0.5*(xc1+xc2)

      yc1=0.5*(glat(ix,iy)+glat(ix+1,iy))
      yc2=0.5*(glat(ix,iy+1)+glat(ix+1,iy+1))
      yc=0.5*(yc1+yc2)

!---------------- construct local coordinate and find out weighs
      igc=(ix-1)*dx+x0+dx2
      jgc=(iy-1)*dy+y0+dy2
      CALL tran(xm,ym,lonp,latp,xx,yy,zz,1)

      xi =(lonp-igc)/dx2
      eta=(latp-jgc)/dy2
      lamd=(zm-zc)/dz2
      
      IF (xi .GT. 1.0) xi=1.0
      IF (eta .GT. 1.0) eta=1.0
      IF (lamd .GT. 1.0) lamd=1.0

      CALL shape_tomo (xi,eta,lamd,w1,w2,w3,w4,w5,w6,w7,w8)

!---------------- locate global index for the 8 nodes, counter-clockwise
      j8=(iz-1)*ny*nx+(iy-1)*nx+ix
      j7=j8+1
      j5=j8+nx
      j6=j5+1

      j4=j8+nx*ny
      j3=j4+1
      j1=j4+nx
      j2=j1+1


!      dxx=xy_ray(1,ip)-xy_ray(1,ip-1)
!      dyy=xy_ray(2,ip)-xy_ray(2,ip-1)
!      dzz=xy_ray(3,ip)-xy_ray(3,ip-1)
!      dd=sqrt(dxx*dxx+dyy*dyy+dzz*dzz)
!      tt=xy_ray(4,ip)*(-pi)*f 
      tt=xy_ray(4,ip)*(pi)*(-1.)

      w_node(ipath,j1)=w_node(ipath,j1)+w1*tt
      w_node(ipath,j2)=w_node(ipath,j2)+w2*tt
      w_node(ipath,j3)=w_node(ipath,j3)+w3*tt
      w_node(ipath,j4)=w_node(ipath,j4)+w4*tt
      w_node(ipath,j5)=w_node(ipath,j5)+w5*tt
      w_node(ipath,j6)=w_node(ipath,j6)+w6*tt
      w_node(ipath,j7)=w_node(ipath,j7)+w7*tt
      w_node(ipath,j8)=w_node(ipath,j8)+w8*tt
    ENDDO

    ii = 1

    DO iif = minf,maxf
      
      G=0.

      nneve = (int(ieve(ii,ipath))-1)*nf+ii
  
      IF (pha .EQ. 1) THEN
        IF (iif .LE. 5) THEN
          ga1D=0.38
        ELSE
          ga1D=0.38
        ENDIF        
      ELSE IF (pha .EQ. 2) THEN
        IF (iif .LE. 5) THEN
          ga1D=0.40
        ELSE
          ga1D=0.40
        ENDIF        
      ENDIF

!      write(*,*) ((REAL(5)/REAL(iif))**(0.4))

! mutiply the diagonal data covariance matrix
      IF (indd(ii,ipath) .NE. 0.) THEN
      G(1,1:nnode)=w_node(ipath,1:nnode)*REAL(iif)*(REAL(5)/REAL(iif))**(ga1D)/SQRT(dcd(ii,ipath))
!      G(1,1:nnode)=w_node(ipath,1:nnode)*iif/SQRT(dcd(ii,ipath))
!    G(ipath,nnode+ieve(ipath))=10/SQRT(dcd(ipath))     SCEC result
!    G(ipath,nnode+neve+ista(ipath))=10/SQRT(dcd(ipath))  SCEC result
      G(1,nnode+nneve)=1./SQRT(dcd(ii,ipath))
      G(1,nnode+tneve+ista(ii,ipath))=1./SQRT(dcd(ii,ipath))
      G(1,nnode+tneve+nsta+ista(ii,ipath))=10.*(-pi)*REAL(iif-5)/SQRT(dcd(ii,ipath))
!      G(1,nnode+tneve+nsta*2+1)=0.01/SQRT(dcd(ii,ipath))

      WRITE(99) ngmatc,(k,G(1,k),k=1,ngmatc),datc(ii,ipath)

      ELSE
        WRITE(99) ngmatc,(k,G(2,k),k=1,ngmatc),datc2

      ENDIF

      ii = ii + 1
    ENDDO


    sumG(1:nnode)= w_node(ipath,1:nnode)+sumG(1:nnode)
    sumG2(1:nnode)= w_node(ipath,1:nnode)*w_node(ipath,1:nnode)+sumG2(1:nnode)

    DO iiz=1,nz

      z1=(nx*ny)*(iiz-1)+1
      z2=nx*ny*iiz

      sumGZ(iiz)=SUM(w_node(ipath,z1:z2)*w_node(ipath,z1:z2))+sumGZ(iiz)

    ENDDO

    DEALLOCATE(xy_ray)
  ENDDO
  sumG2(nnode+1:ngmatc)=1.

!-----------------------------------------------------------

  DO i = 1,ngmatc
    IF (i .LE. nnode) then 
      iiz=int((i-1)/nface)+1
      iiy=int(((i-(iiz-1)*nface)-1)/nx)+1
      iix=i-(iiz-1)*nface-(iiy-1)*nx   
      WRITE(4,'(4(f10.4,1x))') glon(iix,iiy),glat(iix,iiy),(iiz-1)*dz,sumG(i)
      sumG3(i)=sumGZ(iiz)
      IF (sumGZ(iiz) .EQ. 0.) sumG3(i)=1.
    ENDIF
    IF (i .GT. nnode) sumG3(i)=1.

    IF (sumG2(i) .EQ. 0.) sumG2(i)=1.
    WRITE(14,'(2(f10.4,1x))') SQRT(sumG2(i)),SQRT(sumG3(i))



  ENDDO
  CLOSE(4)
  CLOSE(14)

! Read Initial model and calculate dQ-------------------
  ga=0.4
  dQ=200.
  IF (pha .EQ. 1) THEN
    ga1D=0.38
  ELSE IF (pha .EQ. 2) THEN
    ga1D=0.40
  ENDIF
  OPEN(11,FILE="1D_d25Hz.txt")
  DO i=1,47
    READ(11,*) depth(i),Q0S(i),Q0P(i)
    QPi(i)=Q0P(i)*(5./5.)**ga1D
    QSi(i)=Q0S(i)*(5./5.)**ga1D
    dQp=QPi(i)*prior/100.
    dQs=QSi(i)*prior/100.
    dQP1(i)=ABS((QPi(i)*(QPi(i)-dQp))/dQp)
    dQP2(i)=ABS((QPi(i)*(QPi(i)+dQp))/dQp)
    dQS1(i)=ABS((QSi(i)*(QSi(i)-dQs))/dQs)
    dQS2(i)=ABS((QSi(i)*(QSi(i)+dQs))/dQs)
!    write(*,*)dQP(i)
  ENDDO
  CLOSE(11)

  IF (pha .EQ. 1) THEN
    damp2=dQP1
  ELSE IF (pha .EQ. 2) THEN
    damp2=dQS1
  ENDIF

! Smooth operater and damping-----------------------------------------------
  ALLOCATE(Cm(ngmatr,ngmatc))

  damp1 = 1.0
!  damp1 = 200.0

  DO i = 1,nnode

    iiz=int((i-1)/nface)+1
    iiy=int(((i-(iiz-1)*nface)-1)/nx)+1
    iix=i-(iiz-1)*nface-(iiy-1)*nx

    n=0
    z1=iiz-2
    IF (z1 .GT. 0 .AND. z1 .LE. nz) THEN
      a=(z1-1)*nface+(iiy-1)*nx+iix
      Cm(i,a)=-100.*damp1
      n=n+100
    ENDIF

    z2=iiz-1
    IF (z2 .GT. 0 .AND. z2 .LE. nz) THEN
      a=(z2-1)*nface+(iiy-1)*nx+iix
      Cm(i,a)=-100.*damp1
      n=n+100
    ENDIF

    z3=iiz+1
    IF (z3 .GT. 0 .AND. z3 .LE. nz) THEN
      a=(z3-1)*nface+(iiy-1)*nx+iix
      Cm(i,a)=-100.*damp1
      n=n+100
    ENDIF

    z4=iiz+2
    IF (z4 .GT. 0 .AND. z4 .LE. nz) THEN
      a=(z4-1)*nface+(iiy-1)*nx+iix
      Cm(i,a)=-100.*damp1
      n=n+100
    ENDIF

    x1=iix-1
    IF (x1 .GT. 0 .AND. x1 .LE. nx) THEN
      a=(iiz-1)*nface+(iiy-1)*nx+x1
      Cm(i,a)=-200*damp1
      n=n+200
    ENDIF

    x2=iix+1
    IF (x2 .GT. 0 .AND. x2 .LE. nx) THEN
      a=(iiz-1)*nface+(iiy-1)*nx+x2
      Cm(i,a)=-200*damp1
      n=n+200
    ENDIF

    y1=iiy-1
    IF (y1 .GT. 0 .AND. y1 .LE. ny) THEN
      a=(iiz-1)*nface+(y1-1)*nx+iix
      Cm(i,a)=-200*damp1
      n=n+200
    ENDIF

    y2=iiy+1
    IF (y2 .GT. 0 .AND. y2 .LE. ny) THEN
      a=(iiz-1)*nface+(y2-1)*nx+iix
      Cm(i,a)=-200*damp1
      n=n+200
    ENDIF

    Cm(i,i)=n*damp1+damp2(iiz)
!    G(nnp+i,i)=n*damp1
    WRITE(99) ngmatc,(k,Cm(i,k),k=1,ngmatc),datc2
  ENDDO

!  DO i = 1,nnode
!    iiz=int((i-1)/nface)+1
!    G(nnp+nnode+i,i)=damp2(iiz)
!  ENDDO

  cmc=1
  
  DO i = 1,tneve
!    G(nnp+nnode+i,nnode+i)=5.
    Cm(nnode+i,nnode+i)=1.
!    Cm(nnode+i,nnode+i)=100.
    WRITE(99) cmc,nnode+i,Cm(nnode+i,nnode+i),datc2
!    WRITE(*,*) cmc,nnode+i,Cm(nnode+i,nnode+i),datc2
  ENDDO

  DO i = 1,nsta
!    G(nnp+nnode+neve+i,nnode+neve+i)=50.
   Cm(nnode+tneve+i,nnode+tneve+i)=1.
!    Cm(nnode+neve+i,nnode+neve+i)=1000.
    WRITE(99) cmc,nnode+tneve+i,Cm(nnode+tneve+i,nnode+tneve+i),datc2
!    WRITE(*,*) cmc,nnode+neve+i,Cm(nnode+neve+i,nnode+neve+i),datc2
  ENDDO
  DO i = 1,nsta
!    Cm(nnode+neve+nsta+i,nnode+neve+nsta+i)=1e-5
    Cm(nnode+tneve+nsta+i,nnode+tneve+nsta+i)=10000.
    WRITE(99) cmc,nnode+tneve+nsta+i,Cm(nnode+tneve+nsta+i,nnode+tneve+nsta+i),datc2
  ENDDO

! kk = 0
! DO i = 1,neve
!    ll = ieve(1,1:nnp) .EQ. i
!    IF (count(ll) .GE. 5) THEN
!      kk = kk + 1
!      Cm(nnode+tneve+2*nsta+1,nnode+i)=1.
!    ELSE
!      WRITE(*,*) i
!    ENDIF
! ENDDO
! WRITE(99) neve,(k,Cm(nnode+tneve+2*nsta+1,k)/kk,k=nnode+1,nnode+neve),datc2

  kk = 0
  DO i = 1,nsta
     ll = ista(1,1:nnp) .EQ. i
     IF (count(ll) .GE. 5) THEN
       kk = kk + 1
       Cm(nnode+tneve+2*nsta+1,nnode+tneve+i)=1.
     ELSE
       WRITE(*,*) i
     ENDIF
  ENDDO
  WRITE(99) nsta,(k,Cm(nnode+tneve+2*nsta+1,k)/kk,k=nnode+tneve+1,nnode+tneve+nsta),datc2
!  WRITE(*,*) kk,nsta,(k,Cm(nnode+neve+2*nsta+2,k)/kk,k=nnode+neve+1,nnode+neve+nsta),datc2

!  OPEN (99,FILE='Gram.txt',FORM='UNFORMATTED')
!  WRITE(99) ngmatr,nx,ny,nz
!  DO i=1,ngmatr
!    WRITE(99) ngmatc,(k,Cm(i,k),k=1,ngmatc),datc2
!  ENDDO
  CLOSE(99)

  DEALLOCATE(G)
  DEALLOCATE(Cm)
  
! WRITE(4,outform(1:lof)) (w_node(i,jj),jj=1,nnode)

!  OPEN(11,FILE="check_kern.dat")
!  WRITE(11,outform(1:lof)) G(1,:)
!  CLOSE(11)
  
!  INQUIRE(IOLENGTH=iolenGd) w_node(1,:),dat(1)
!  WRITE(*,*) SIZE(w_node(1,:)), iolenGd

!  OPEN(21,FILE="Gramdd_001.Gd2D",STATUS='unknown', &
!          FORM='unformatted',ACCESS='direct',RECL=iolenGd)
!  DO i = 1,nnp
!        write(*,*) dat(i)
!    WRITE(21,REC=i) (w_node(i,j),j=1,nnode),dat(i)
!        write(21) dat(1:nnp)
!  ENDDO
!  CLOSE(21)

!      open(22,file="Gramdd_001.Gd2D",status='unknown',
!     1    form='unformatted',access='direct',recl=iolenGd)
!      do i = 1,nnp
!      read(22,rec=i) w_node(i,:),dat(i)
!      write(*,*) dat(i)
!      end do
!      close(22)


  DEALLOCATE(w_node)
  DEALLOCATE(sumG,sumG2)
  DEALLOCATE(sumGZ,sumG3)
END PROGRAM buildG3D
           
SUBROUTINE tran(on,at,onp,atp,x,y,z,id)
! (on,at) is lat,lon of Geographic Earth
! (onp,atp) is lat,lon where center of the region is (0,0)
! id = 1 --> (on,at) to (onp,atp)
!    =-1 --> (onp,atp) to (on,at)

  USE tranco
  REAL :: pi,rad
  PARAMETER(pi=3.14159265,rad=180.0/pi)
  REAL :: on,at,onp,atp,x,y,z,xp,yp,zp,ontmp,attmp

  IF (id.EQ.1) THEN
    ontmp=on/rad
    attmp=at/rad
    x=cos(attmp)*cos(ontmp)
    y=cos(attmp)*sin(ontmp)
    z=sin(attmp)
    xp=trans(1,1)*x+trans(1,2)*y+trans(1,3)*z
    yp=trans(2,1)*x+trans(2,2)*y+trans(2,3)*z
    zp=trans(3,1)*x+trans(3,2)*y+trans(3,3)*z
    r=sqrt(xp*xp+yp*yp+zp*zp)
    atp=asin(zp/r)*rad
    onp=atan2(yp,xp)*rad
! if(onp.lt.0.d0)onp=onp+360.d0
    IF (onp.GT.180.0) onp=onp-360.0
    x=xp/r
    y=yp/r
    z=zp/r
  ELSEIF(id.EQ.-1)THEN
    ontmp=onp/rad
    attmp=atp/rad
    xp=cos(attmp)*cos(ontmp)
    yp=cos(attmp)*sin(ontmp)
    zp=sin(attmp)
    x=trans(1,1)*xp+trans(2,1)*yp+trans(3,1)*zp
    y=trans(1,2)*xp+trans(2,2)*yp+trans(3,2)*zp
    z=trans(1,3)*xp+trans(2,3)*yp+trans(3,3)*zp
    r=sqrt(x*x+y*y+z*z)
    at=asin(z/r)*rad
    on=atan2(y,x)*rad
    IF (on.LT.0.0) on=on+360.0
    x=x/r
    y=y/r
    z=z/r
  ELSE
    STOP ' not permitted in tran !'
  END IF
  RETURN
END


SUBROUTINE area(xm,ym,i,j,inot)
!------------------------------------------------------------------
!     determine the point weather is in the cell 
!     by calculating the area of the rectangle and four triangles
!     
!     Ar:     B(i,j+1)
!            /  \
!           /    \
!      A(i,j)    C(i+1,j+1)   
!           \   /
!            \ /
!             D(i+1,j)
!     
!     arbitrary point P(xm,ym) which may be inside or outside of the cell
!     At=0.5*ABS(x1*(y2-y3)+x2*(y3-y1)+x3*(y1-y2))
!
!          123
!     At1: ABP
!     At2: ADP
!     At3: DCP
!     At4: BCP
!
!------------------------------------------------------------------
  USE grid
  IMPLICIT NONE
  REAL :: xm,ym,Ar,At1,At2,At3,At4,At,dif
  INTEGER :: i,j,inot

  Ar=0.5*ABS((glat(i,j)-glat(i+1,j+1))*(glon(i+1,j)-glon(i,j+1)) &
            +(glat(i,j+1)-glat(i+1,j))*(glon(i,j)-glon(i+1,j+1)))

  At1=0.5*ABS(glon(i,j)*(ym-glat(i,j+1))+xm*(glat(i,j+1)-glat(i,j))+glon(i,j+1)*(glat(i,j)-ym))
  At2=0.5*ABS(glon(i,j)*(glat(i+1,j)-ym)+glon(i+1,j)*(ym-glat(i,j))+xm*(glat(i,j)-glat(i+1,j)))
  At3=0.5*ABS(xm*(glat(i+1,j)-glat(i+1,j+1))+glon(i+1,j)*(glat(i+1,j+1)-ym)+glon(i+1,j+1)*(ym-glat(i+1,j)))
  At4=0.5*ABS(xm*(glat(i+1,j+1)-glat(i,j+1))+glon(i+1,j+1)*(glat(i,j+1)-ym)+glon(i,j+1)*(ym-glat(i+1,j+1)))

  At=At1+At2+At3+At4
  dif=At-Ar

  IF (dif .LT. 1e-5) THEN
    inot = 1
  ELSE
    inot = 0
  ENDIF

  RETURN
END


SUBROUTINE shape_tomo (xi,eta,lamd,n1,n2,n3,n4,n5,n6,n7,n8)
!-------------------------------------------------------
!  input: real*4 values on 4 corners (ordered from lower-left
!                                     and counter-clockwise)
!               xi (-1,1) from left to right
!              eta (-1,1) from bottom to top
!              lamd(-1,1) from bottom to top
! output: weight for the 4 nodes
!
!  n4(-1,1,-1) --------- (1,1,-1)n3        
!              |   |   |
!              ----x----
!              |   |   |
!  n1(-1,-1,-1)--------- (1,-1,-1) n2
!
!  n8(-1,1,1)  --------- (1,1,1)n7        
!              |   |   |
!              ----x----
!              |   |   |
!  n5(-1,-1,1) --------- (1,-1,1) n6
!-------------------------------------------------------
  IMPLICIT NONE
  REAL*4 :: xi,eta,lamd,n1,n2,n3,n4,n5,n6,n7,n8,quater2

  quater2=0.125
  n1=quater2*(1.d0-xi)*(1.d0-eta)*(1.d0-lamd)
  n2=quater2*(1.d0+xi)*(1.d0-eta)*(1.d0-lamd)
  n3=quater2*(1.d0+xi)*(1.d0+eta)*(1.d0-lamd)
  n4=quater2*(1.d0-xi)*(1.d0+eta)*(1.d0-lamd)
  n5=quater2*(1.d0-xi)*(1.d0-eta)*(1.d0+lamd)
  n6=quater2*(1.d0+xi)*(1.d0-eta)*(1.d0+lamd)
  n7=quater2*(1.d0+xi)*(1.d0+eta)*(1.d0+lamd)
  n8=quater2*(1.d0-xi)*(1.d0+eta)*(1.d0+lamd)
!         n1=quater*abs((-1.d0-xi)*(1.d0-eta))
!         n2=quater*abs((1.d0-xi)*(1.d0-eta))
!         n3=quater*abs((1.d0-xi)*(-1.d0-eta))
!         n4=quater*abs((-1.d0-xi)*(-1.d0-eta))
!         n1=quater*abs((1.d0-xi)*(-1.d0-eta))
!         n2=quater*abs((-1.d0-xi)*(-1.d0-eta))
!         n3=quater*abs((-1.d0-xi)*(1.d0-eta))
!         n4=quater*abs((1.d0-xi)*(1.d0-eta))
  RETURN
END


