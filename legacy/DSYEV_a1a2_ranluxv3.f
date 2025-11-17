!# on prime
!module load intel-parallel-studio

!  module load intel/2018.2.046 
! ifort -mcmodel=large -i8 -mkl=parallel -liomp5 -lpthread -ldl Sxy_eig_a1a2_ssyevx_v2.f

!ifort -mcmodel=large -i8 -mkl=sequential -lpthread -ldl CHEEV_Sxyv4.f

!  ifort -i8 -I /gpfs1/apps/centos7/modulefiles/intel/2018.2.046/include CHEEV_4.f

! ifort -mcmodel=medium -i8 -I /gpfs1/apps/centos7/opt/intel_psxe2018_cluster/mkl/include CHEEV_Sxyv1.f

! ifort -mcmodel=large -i8 -I /gpfs1/apps/centos7/opt/intel_psxe2018_cluster/mkl/include CHEEV_Sxyv1.f 

	program example

	implicit none 

	integer*8, parameter :: n = 162266

!!! LWORK >= max(1,3*n-1) !!!
!!! run first with arbitrary value
!!! and print out work(1) only
!!! then run with proper work(1)
!!! and print out eigenvals/eigenfuns

!for #PBS -l select=1:mem=280gb:ncpus=8:ompthreads=8
!	integer*8, parameter :: lwork = 548474042

!for #PBS -l select=1:mem=280gb:ncpus=32:ompthreads=32
        integer*8, parameter :: lwork = 552368426

	DOUBLE PRECISION :: Cd, Ce, r, xx, yy, x, y, ds
!	DOUBLE PRECISION, dimension(n) :: w, b, a1, a2, r1, r2
!	DOUBLE PRECISION, dimension(lwork) :: work
!	DOUBLE PRECISION, dimension(n,n) :: a
	integer*8 :: i, j, k, l, info, lda, ldb, nrhs, ctr
	integer*8, dimension(n) :: ipiv
	integer*8, dimension(n,2) :: lbl
	integer*8 :: nHO, nbandmin, nbandmax, ddo, du, kk, ll
	integer*8 :: v1,v2,t, wAp, nband, wAtot, ne, nd, Nc, tt, Nrnd

	DOUBLE PRECISION :: eband, Occ,ccc,exc

	real, allocatable :: eiej(:), enpop(:)
        integer, allocatable :: l1(:),l2(:)
	complex :: dir

	character*1 :: jobz, uplo
	
	character(20) filename

        REAL, ALLOCATABLE :: xrnd(:)


        DOUBLE PRECISION, allocatable :: a(:,:)
        DOUBLE PRECISION, allocatable :: w(:)
        DOUBLE PRECISION, allocatable :: work(:)
        DOUBLE PRECISION, allocatable :: b(:) 
        DOUBLE PRECISION, allocatable :: a1(:), a2(:), r1(:), r2(:)

        allocate(a(n,n))
        allocate(w(n))
        allocate(work(lwork))
        allocate(b(n))
        allocate(a1(n))
        allocate(a2(n))
        allocate(r1(n))
        allocate(r2(n))


       open(151,file=
     $  "tread")

        read(151,*)t
        read(151,*)v1
        read(151,*)v2

        close(151)

        write(*,*) 't=',t

	a = (0.0, 0.0 )

        open(150,file=
     $  "/mmfs1/scratch/professor.k/temp/Eg3/ad2a")

        read(150,*)nd

        if (t.eq.1) then
         ccc=1.0
        else
         ccc=2.0
        endif 
         
        write(*,*)t,ccc

	do i = 1,nd
	 read(150,*) k,l,x
!  maf = -2*ad2a - mf; w=/=0
!  maf = -ad2a - mf; w=0
         a(k,l)=-ccc*x
         a(l,k)=-ccc*x
!           write(*,*) i,k,l,a(k,l)
	end do 

	close(150)
	
	open(1213,file="wAlength_Nt42T03")
         read(1213,*) wAtot!number of wA frequencies positive and negative
         wAp=wAtot/2!number of pos. wA frequencies
         close(1213)
         
        allocate(l1(1:wAp))
        allocate(l2(1:wAp))
        
	open(423,file=
     $  "/mmfs1/scratch/professor.k/temp/Eg3/Mfcount")        

        do i = 1,wAp
           read(423,*) tt,k,l
            l1(i)=k
            l2(i)=l
        end do

       close(423)

	open(425,file=
     $  "/mmfs1/scratch/professor.k/temp/Eg3/Mf_f")!Mf_NC_T03ddo100_noVxc_f

        read(425,*)nd

        do i = 1,nd
           read(425,*) tt,k,l,ccc
           IF ((i.GT.l1(t)).AND.(i.LE.l2(t))) THEN
            x=a(k,l)
            a(k,l)=x-ccc
            a(l,k)=x-ccc
            ne=tt
            kk=k
            ll=l
!           write(*,*) i,k,l,a(k,l)
           END IF
        end do

       close(425)

        write(*,*)'a(i,j) is read'
        write(*,*)'t=',ne,' l1=',l1(t),' l2=',l2(t)
        write(*,*) a(1,1)
        write(*,*) kk,ll,a(kk,ll)
        write(*,*) n,n,a(n,n)

! jobz = 'N'  !!for eigv only
	jobz = 'V' !! for eigv and eigf
	uplo = 'U'

	lda = n

        call dsyev(jobz, uplo, n, a, lda, w, work, lwork, info)

        open(201,file='work1.txt')
        write(201,*) work(1)
        close(201)
        write(*,*) info

	open(15, file='eigv')

	do i = 1,n
	   write(15,*) w(i)
	end do 
	close(15)
	
	open(26,file="eigf")
	
	do i = 1, 10
	   do j = 1, n
	      write(26,*)i, a(j,i)	
	   end do
	end do

	close(26)

        open(719,file='ortho_check')
        do i = 1, 30
         do k = i, n
!              write(719,*)i
         exc=0.0
          do j = 1, n
           exc=exc+a(j,i)*a(j,k)
          end do
          if (ABS(exc)>0.0001) then
           write(719,*)i,k,exc
          end if
         end do
        end do

        do i = 3001, 3030
         do k = i, n
!              write(719,*)i
         exc=0.0
          do j = 1, n
           exc=exc+a(j,i)*a(j,k)
          end do
          if (ABS(exc)>0.0001) then
           write(719,*)i,k,exc
          end if
         end do
        end do

        do i = 10001, 10030
         do k = i, n
!              write(719,*)i
         exc=0.0
          do j = 1, n
           exc=exc+a(j,i)*a(j,k)
          end do
          if (ABS(exc)>0.0001) then
           write(719,*)i,k,exc
          end if
         end do
        end do

        do i = 40001, 40030
         do k = i, n
!              write(719,*)i
         exc=0.0
          do j = 1, n
           exc=exc+a(j,i)*a(j,k)
          end do
          if (ABS(exc)>0.0001) then
           write(719,*)i,k,exc
          end if
         end do
        end do

	close(719)

       write(*,*)'orthocheck is written'

! in Mathematica:
! Chi = Eigenvectors[M];
! v_i=Chi(i,j), i,j=1..n
! ith eigenvector is ith row of Chi(i,j)
! M(k,j)v_i(j)=eps_i*v_i(k)
! writing eigenvalue equation as matrix multiplication
! M(k,j).(Chi^T)(j,i)=eps_i*(Chi^T)(k,i)
! Inverse of Chi^T: (Chi^T)(k,i).(Chi)(i,j)=v_i(k).v_i(j)=delta(k,j), by completeness 1=\sum |v_i><v_i|
! Original integrand
! S=x(i).M(i,j).x(j)= x(i)(Chi^T)(i,m).Chi(m,s).M(s,l).(Chi^T)(l,k).Chi(k,j).x(j)=
! =[x(i)(Chi^T)(i,k)].[eps_k].[Chi(k,j).x(j)]
! Let lambda(k)=Chi(k,j).x(j)
! S=eps_k.lambda(k)^2=p^2(k)/2 if let lambda(k)=p(k)/(2*eps_k)^1/2
! Normally distributed p(k) => lambda(k) => x(i)=(Chi^T)(i,j).lambda(j)
! a1x = (Transpose[Chi]).xx

! Output of DSYEV:
! ith eigenvector v_i(j)=a(j,i), i,j = 1..n
! ith eigenvector is ith column of a(j,i)
! M(k,j).a(j,i)=eps_i*a(k,i) 
! Inverse of a: a(k,i).a^T(i,j)=v_i(k).v_i(j)=delta(k,j), by completeness 1=\sum |v_i><v_i|
! Original integrand
! S=x(i).M(i,j).x(j)= x(i).a(i,m).a^T(m,s).M(s,l).a(l,k).a^T(k,j).x(j)=
! =[x(i).a(i,m)].[a^T(m,s).eps_k.a(s,k)].[a^T(k,j).x(j)]
! Let lambda(k)=a^T(k,j).x(j)
! S=eps_k.lambda(k)^2=p^2(k)/2 if let lambda(k)=p(k)/(2*eps_k)^1/2
! Normally distributed p(k) => lambda(k) => x(i)=a(i,j).lambda(j)
! x(i)=\sum_{j=2}^n a(i,j)*lambda_j 
! NOTE: omitting the lowest eigenvalue

       Nc=1000

        Nrnd = (v2-v1+1)*n*2*20!Ngridpoints*2*Nt
         write(*,*) 'Nrand=',Nrnd

      ALLOCATE(xrnd(1:Nrnd))
      CALL RANLUX (xrnd, Nrnd)
      write(*,*) xrnd(1),xrnd(Nrnd-1),xrnd(Nrnd)
      ctr = 0


      do k = v1, v2
!@@@@@@@@@ loop over v @@@@@@@@@@@@@        
        a1=0.0
        a2=0.0
                
        r1=0.0
        r2=0.0

        do j = 2, n! loop over eigenvalues; 1st lowest one is excluded 
!r = 1; While[r >= 1, {
!  xx = 2*(Random[] - 0.5);
!  yy = 2*(Random[] - 0.5);
!  r = xx*xx + yy*yy;
!  }];
!x = xx*Sqrt[(-2.0*Log[r])/r];
!y = yy*Sqrt[(-2.0*Log[r])/r];

        r=1.0

        DO WHILE ( r .GE. 1 ) 

         ctr=ctr+1
         x=2.0*xrnd(ctr)-1.0
!        xrnd 0..1
         ctr=ctr+1
         y=2.0*xrnd(ctr)-1.0

         r=x*x+y*y    
        END DO

! p(k) distributed by exp(-p(k)^2/2)
! xx, yy are distributed by exp(-xx^2/2)
       xx=x*dsqrt(-2.0*log(r)/r)
       yy=y*dsqrt(-2.0*log(r)/r)

! lambda(k)=p(k)/(2*eps_k)^1/2
       r1(j)=xx/dsqrt(2*ABS(w(j)))
       r2(j)=yy/dsqrt(2*ABS(w(j)))
       end do

       a1=MATMUL(a,r1)
       a2=MATMUL(a,r2)
       
      write(*,*) x,y,r
      write(*,*) xx,yy
       
      write(*,*) a1(1234)
      write(*,*) a2(1234)

       write(filename,'(a,i0,a,i0,a)') 'a1t',t,'v',k,'.txt'
       open(10,file=filename,status='replace')
       write(filename,'(a,i0,a,i0,a)') 'a2t',t,'v',k,'.txt'
       open(11,file=filename,status='replace')

       do i = 1, n!  loop over x,y,z grid points
       	write(10,*) a1(i)
       	write(11,*) a2(i)
       end do

       close(10)
       close(11) 
!@@@@@@@@@ END loop over v @@@@@@@@@@@@@        
       enddo               

       deallocate( a, w, work, b, a1, a2, r1, r2)

       end program
!==================================================================================
      SUBROUTINE RANLUX(RVEC,LENV)
C         Subtract-and-borrow random number generator proposed by
C         Marsaglia and Zaman, implemented by F. James with the name
C         RCARRY in 1991, and later improved by Martin Luescher
C         in 1993 to produce "Luxury Pseudorandom Numbers".
C     Fortran 77 coded by F. James, 1993
C          
C       references: 
C  M. Luscher, Computer Physics Communications  79 (1994) 100
C  F. James, Computer Physics Communications 79 (1994) 111
C
C   LUXURY LEVELS.
C   ------ ------      The available luxury levels are:
C
C  level 0  (p=24): equivalent to the original RCARRY of Marsaglia
C           and Zaman, very long period, but fails many tests.
C  level 1  (p=48): considerable improvement in quality over level 0,
C           now passes the gap test, but still fails spectral test.
C  level 2  (p=97): passes all known tests, but theoretically still
C           defective.
C  level 3  (p=223): DEFAULT VALUE.  Any theoretically possible
C           correlations have very small chance of being observed.
C  level 4  (p=389): highest possible luxury, all 24 bits chaotic.
C
C!!! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
C!!!  Calling sequences for RANLUX:                                  ++
C!!!      CALL RANLUX (RVEC, LEN)   returns a vector RVEC of LEN     ++
C!!!                   32-bit random floating point numbers between  ++
C!!!                   zero (not included) and one (also not incl.). ++
C!!!      CALL RLUXGO(LUX,INT,K1,K2) initializes the generator from  ++
C!!!               one 32-bit integer INT and sets Luxury Level LUX  ++
C!!!               which is integer between zero and MAXLEV, or if   ++
C!!!               LUX .GT. 24, it sets p=LUX directly.  K1 and K2   ++
C!!!               should be set to zero unless restarting at a break++ 
C!!!               point given by output of RLUXAT (see RLUXAT).     ++
C!!!      CALL RLUXAT(LUX,INT,K1,K2) gets the values of four integers++
C!!!               which can be used to restart the RANLUX generator ++
C!!!               at the current point by calling RLUXGO.  K1 and K2++
C!!!               specify how many numbers were generated since the ++
C!!!               initialization with LUX and INT.  The restarting  ++
C!!!               skips over  K1+K2*E9   numbers, so it can be long.++
C!!!   A more efficient but less convenient way of restarting is by: ++
C!!!      CALL RLUXIN(ISVEC)    restarts the generator from vector   ++
C!!!                   ISVEC of 25 32-bit integers (see RLUXUT)      ++
C!!!      CALL RLUXUT(ISVEC)    outputs the current values of the 25 ++
C!!!                 32-bit integer seeds, to be used for restarting ++
C!!!      ISVEC must be dimensioned 25 in the calling program        ++
C!!! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
      DIMENSION RVEC(LENV)
      DIMENSION SEEDS(24), ISEEDS(24), ISDEXT(25)
      PARAMETER (MAXLEV=4, LXDFLT=3)
      DIMENSION NDSKIP(0:MAXLEV)
      DIMENSION NEXT(24)
      PARAMETER (TWOP12=4096., IGIGA=1000000000,JSDFLT=314159265)
      PARAMETER (ITWO24=2**24, ICONS=2147483563)
      SAVE NOTYET, I24, J24, CARRY, SEEDS, TWOM24, TWOM12, LUXLEV
      SAVE NSKIP, NDSKIP, IN24, NEXT, KOUNT, MKOUNT, INSEED

      REAL rnd
 ! ----- variables for portable seed setting -----
         INTEGER :: i_seed
         INTEGER, DIMENSION(:), ALLOCATABLE :: a_seed
         INTEGER, DIMENSION(1:8) :: dt_seed
  ! ----- end of variables for seed setting -----

      INTEGER LUXLEV
      LOGICAL NOTYET
      DATA NOTYET, LUXLEV, IN24, KOUNT, MKOUNT /.TRUE., LXDFLT, 0,0,0/
      DATA I24,J24,CARRY/24,10,0./
C                               default
C  Luxury Level   0     1     2   *3*    4
      DATA NDSKIP/0,   24,   73,  199,  365 /
Corresponds to p=24    48    97   223   389
C     time factor 1     2     3     6    10   on slow workstation
C                 1    1.5    2     3     5   on fast mainframe
C
C  NOTYET is .TRUE. if no initialization has been performed yet.
C              Default Initialization by Multiplicative Congruential

  ! ----- Set up random seed portably -----
         CALL RANDOM_SEED(size=i_seed)
         ALLOCATE(a_seed(1:i_seed))
         CALL RANDOM_SEED(get=a_seed)
         CALL DATE_AND_TIME(values=dt_seed)
         a_seed(i_seed)=dt_seed(8)
         a_seed(1)=dt_seed(8)*dt_seed(7)*dt_seed(6)
         CALL RANDOM_SEED(put=a_seed)
         DEALLOCATE(a_seed)
  ! ----- Done setting up random seed -----

         CALL RANDOM_NUMBER(rnd)
         write(*,*) 'rand. number used to start ranlux =',rnd

      IF (NOTYET) THEN
         NOTYET = .FALSE.
C   this part is modified
C ------------------------------------
         JSEED = INT(ABS((1.0+rnd)*JSDFLT))  
C ------------------------------------
C original 
C        JSEED = JSDFLT
         INSEED = JSEED
         WRITE(6,'(A,I12)') ' RANLUX DEFAULT INITIALIZATION: ',JSEED
         LUXLEV = LXDFLT
         NSKIP = NDSKIP(LUXLEV)
         LP = NSKIP + 24
         IN24 = 0
         KOUNT = 0
         MKOUNT = 0
         WRITE(6,'(A,I2,A,I4)')  ' RANLUX DEFAULT LUXURY LEVEL =  ',
     +        LUXLEV,'      p =',LP
            TWOM24 = 1.
         DO 25 I= 1, 24
            TWOM24 = TWOM24 * 0.5
         K = JSEED/53668
         JSEED = 40014*(JSEED-K*53668) -K*12211
         IF (JSEED .LT. 0)  JSEED = JSEED+ICONS
         ISEEDS(I) = MOD(JSEED,ITWO24)
   25    CONTINUE
         TWOM12 = TWOM24 * 4096.
         DO 50 I= 1,24
         SEEDS(I) = REAL(ISEEDS(I))*TWOM24
         NEXT(I) = I-1
   50    CONTINUE
         NEXT(1) = 24
         I24 = 24
         J24 = 10
         CARRY = 0.
         IF (SEEDS(24) .EQ. 0.) CARRY = TWOM24
      ENDIF
C
C          The Generator proper: "Subtract-with-borrow",
C          as proposed by Marsaglia and Zaman,
C          Florida State University, March, 1989
C
      DO 100 IVEC= 1, LENV
      UNI = SEEDS(J24) - SEEDS(I24) - CARRY 
      IF (UNI .LT. 0.)  THEN
         UNI = UNI + 1.0
         CARRY = TWOM24
      ELSE
         CARRY = 0.
      ENDIF
      SEEDS(I24) = UNI
      I24 = NEXT(I24)
      J24 = NEXT(J24)
      RVEC(IVEC) = UNI
C  small numbers (with less than 12 "significant" bits) are "padded".
      IF (UNI .LT. TWOM12)  THEN
         RVEC(IVEC) = RVEC(IVEC) + TWOM24*SEEDS(J24)
C        and zero is forbidden in case someone takes a logarithm
         IF (RVEC(IVEC) .EQ. 0.)  RVEC(IVEC) = TWOM24*TWOM24
      ENDIF
C        Skipping to luxury.  As proposed by Martin Luscher.
      IN24 = IN24 + 1
      IF (IN24 .EQ. 24)  THEN
         IN24 = 0
         KOUNT = KOUNT + NSKIP
         DO 90 ISK= 1, NSKIP
         UNI = SEEDS(J24) - SEEDS(I24) - CARRY
         IF (UNI .LT. 0.)  THEN
            UNI = UNI + 1.0
            CARRY = TWOM24
         ELSE
            CARRY = 0.
         ENDIF
         SEEDS(I24) = UNI
         I24 = NEXT(I24)
         J24 = NEXT(J24)
   90    CONTINUE
      ENDIF
  100 CONTINUE
      KOUNT = KOUNT + LENV
      IF (KOUNT .GE. IGIGA)  THEN
         MKOUNT = MKOUNT + 1
         KOUNT = KOUNT - IGIGA
      ENDIF
      RETURN
C
C           Entry to input and float integer seeds from previous run
      ENTRY RLUXIN(ISDEXT)
C--------------------------added to fix `bug'---------------------------
      IF (NOTYET) THEN
*****$#--1----_----2----_----3----_----4----_----5----_----6----_----7--
         WRITE(6,'(A)')  ' PROPER RESULTS ONLY WITH INITIALISATION FROM 
     $25 INTEGERS OBTAINED WITH RLUXUT'
         NOTYET = .FALSE.
C-----------------------------------------------------------------------
      ENDIF
         TWOM24 = 1.
         DO 195 I= 1, 24
         NEXT(I) = I-1
  195    TWOM24 = TWOM24 * 0.5
         NEXT(1) = 24
         TWOM12 = TWOM24 * 4096.
      WRITE(6,'(A)') ' FULL INITIALIZATION OF RANLUX WITH 25 INTEGERS:'
      WRITE(6,'(5X,5I12)') ISDEXT
      DO 200 I= 1, 24
      SEEDS(I) = REAL(ISDEXT(I))*TWOM24
  200 CONTINUE
      CARRY = 0.
      IF (ISDEXT(25) .LT. 0)  CARRY = TWOM24
      ISD = IABS(ISDEXT(25))
      I24 = MOD(ISD,100)
      ISD = ISD/100
      J24 = MOD(ISD,100)
      ISD = ISD/100
      IN24 = MOD(ISD,100)
      ISD = ISD/100
      LUXLEV = ISD
        IF (LUXLEV .LE. MAXLEV) THEN
          NSKIP = NDSKIP(LUXLEV)
          WRITE (6,'(A,I2)') ' RANLUX LUXURY LEVEL SET BY RLUXIN TO: ',
     +                         LUXLEV
        ELSE  IF (LUXLEV .GE. 24) THEN
          NSKIP = LUXLEV - 24
          WRITE (6,'(A,I5)') ' RANLUX P-VALUE SET BY RLUXIN TO:',LUXLEV
        ELSE
          NSKIP = NDSKIP(MAXLEV)
          WRITE (6,'(A,I5)') ' RANLUX ILLEGAL LUXURY RLUXIN: ',LUXLEV
          LUXLEV = MAXLEV
        ENDIF
      INSEED = -1
      RETURN
C
C                    Entry to ouput seeds as integers
      ENTRY RLUXUT(ISDEXT)
      DO 300 I= 1, 24
         ISDEXT(I) = INT(SEEDS(I)*TWOP12*TWOP12)
  300 CONTINUE
      ISDEXT(25) = I24 + 100*J24 + 10000*IN24 + 1000000*LUXLEV
      IF (CARRY .GT. 0.)  ISDEXT(25) = -ISDEXT(25)
      RETURN
C
C                    Entry to output the "convenient" restart point
      ENTRY RLUXAT(LOUT,INOUT,K1,K2)
      LOUT = LUXLEV
      INOUT = INSEED
      K1 = KOUNT
      K2 = MKOUNT
      RETURN
C
C                    Entry to initialize from one or three integers
      ENTRY RLUXGO(LUX,INS,K1,K2)
         IF (LUX .LT. 0) THEN
            LUXLEV = LXDFLT
         ELSE IF (LUX .LE. MAXLEV) THEN
            LUXLEV = LUX
         ELSE IF (LUX .LT. 24 .OR. LUX .GT. 2000) THEN
            LUXLEV = MAXLEV
            WRITE (6,'(A,I7)') ' RANLUX ILLEGAL LUXURY RLUXGO: ',LUX
         ELSE
            LUXLEV = LUX
            DO 310 ILX= 0, MAXLEV
              IF (LUX .EQ. NDSKIP(ILX)+24)  LUXLEV = ILX
  310       CONTINUE
         ENDIF
      IF (LUXLEV .LE. MAXLEV)  THEN
         NSKIP = NDSKIP(LUXLEV)
         WRITE(6,'(A,I2,A,I4)') ' RANLUX LUXURY LEVEL SET BY RLUXGO :',
     +        LUXLEV,'     P=', NSKIP+24
      ELSE
          NSKIP = LUXLEV - 24
          WRITE (6,'(A,I5)') ' RANLUX P-VALUE SET BY RLUXGO TO:',LUXLEV
      ENDIF
      IN24 = 0
      IF (INS .LT. 0)  WRITE (6,'(A)')   
     +   ' Illegal initialization by RLUXGO, negative input seed'
      IF (INS .GT. 0)  THEN
        JSEED = INS
        WRITE(6,'(A,3I12)') ' RANLUX INITIALIZED BY RLUXGO FROM SEEDS',
     +      JSEED, K1,K2
      ELSE
C        JSEED = JSDFLT
C   this part is modified
C ------------------------------------
         JSEED = INT(ABS((1.0+rnd)*JSDFLT))
C ------------------------------------
        WRITE(6,'(A)')' RANLUX INITIALIZED BY RLUXGO FROM DEFAULT SEED'
      ENDIF
      INSEED = JSEED
      NOTYET = .FALSE.
      TWOM24 = 1.
         DO 325 I= 1, 24
           TWOM24 = TWOM24 * 0.5
         K = JSEED/53668
         JSEED = 40014*(JSEED-K*53668) -K*12211
         IF (JSEED .LT. 0)  JSEED = JSEED+ICONS
         ISEEDS(I) = MOD(JSEED,ITWO24)
  325    CONTINUE
      TWOM12 = TWOM24 * 4096.
         DO 350 I= 1,24
         SEEDS(I) = REAL(ISEEDS(I))*TWOM24
         NEXT(I) = I-1
  350    CONTINUE
      NEXT(1) = 24
      I24 = 24
      J24 = 10
      CARRY = 0.
      IF (SEEDS(24) .EQ. 0.) CARRY = TWOM24
C        If restarting at a break point, skip K1 + IGIGA*K2
C        Note that this is the number of numbers delivered to
C        the user PLUS the number skipped (if luxury .GT. 0).
      KOUNT = K1
      MKOUNT = K2
      IF (K1+K2 .NE. 0)  THEN
        DO 500 IOUTER= 1, K2+1
          INNER = IGIGA
          IF (IOUTER .EQ. K2+1)  INNER = K1
          DO 450 ISK= 1, INNER
            UNI = SEEDS(J24) - SEEDS(I24) - CARRY 
            IF (UNI .LT. 0.)  THEN
               UNI = UNI + 1.0
               CARRY = TWOM24
            ELSE
               CARRY = 0.
            ENDIF
            SEEDS(I24) = UNI
            I24 = NEXT(I24)
            J24 = NEXT(J24)
  450     CONTINUE
  500   CONTINUE
C         Get the right value of IN24 by direct calculation
        IN24 = MOD(KOUNT, NSKIP+24)
        IF (MKOUNT .GT. 0)  THEN
           IZIP = MOD(IGIGA, NSKIP+24)
           IZIP2 = MKOUNT*IZIP + IN24
           IN24 = MOD(IZIP2, NSKIP+24)
        ENDIF
C       Now IN24 had better be between zero and 23 inclusive
        IF (IN24 .GT. 23) THEN
           WRITE (6,'(A/A,3I11,A,I5)')  
     +    '  Error in RESTARTING with RLUXGO:','  The values', INS,
     +     K1, K2, ' cannot occur at luxury level', LUXLEV
           IN24 = 0
        ENDIF
      ENDIF
      RETURN
      END
