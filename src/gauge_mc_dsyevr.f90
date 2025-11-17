! =============================================================================
!
! Modernized Quantum Lattice Monte Carlo for
! Gauge Field Sampling 
! 
! This code performs Monte Carlo sampling on a lattice gauge theory model. 
! As with the original, it uses the KS orbitals and off-diagonal `ad2a` terms
! to compute a gauge-invariant, positive-definite symmetric in a time
! discretized path integral formulation, which is then perturbed  
!
! Overall, this provides a system ensemble defined by this quadratic action, 
! A^*_0 [\nabla^2 + W_{xy}(\omega_m)] A_0, 
!   for A^*_0 ~ \eta(0, \frac{1}{\sqrt{2 \lambda}).
!   for \lambda eigenvalues of the operator (defined by the eigensolved matrix)
!   and W_{xy}(\omega_m) being the frequency 
! 
! Monte Carlo sampling is then performed using the Box-Muller transform to 
! generate Gaussian random numbers, and sample the gauge field configurations,
! transforming back to the original coordinate space before being output.
!
! Key Improvements Over Original Code:
!  1. Using MKL/LAPACK DSYEVR for parallel eigendecomposition
!  2. Command-line argument parsing instead of hard-coded parameters 
!  
! =============================================================================
! 
! Compilation Instructions:
! 
! To compile this code, ensure you have the necessary libraries installed and 
! loaded:
!   - Intel MKL/LAPACK/BLACS 
!   - Intel compiler 
! 
! Example compilation command using Intel compiler: 
! $ ifx -mcmodel=large -O3 -i8 -qopenmp -qmkl=parallel \
!   -o gauge_mc_dense gauge_mc_dense.f90 
!
! Execution Instructions: 
! 
! To run the compiled program, use the following command: 
! $ gauge_mc_refactor <t> <v1> <v2> <ad2a> <wAlength> <mfcount> <mf_f> 
!   where:
!     <t>          : Number of time slices
!     <v1>         : first field configuration parameter 
!     <v2>         : second field configuration parameter 
!     <ad2a>       : off-diagonal coupling term (path to file)
!     <wAlength>   : perturbation term (path to file) 
!     <mfcount>    : mfcount (path to file)
!     <mf_f>       : input matrix file (path to file) 
! ============================================================================= 
!
!
! The following notes are original code comments retained for reference:
! 
! 1. [wAtot] is number of frequencies, positive and negative from wA file 
! 2. [wAtot]/2 is number of positive frequencies 
! 3. Mf_f input uses !Mf_NC_T03ddo100_noVxc_f functional 
! 4. Mathematica implementation:
! 
! ```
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
! 
! ! Output of DSYEV:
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
! ``` 
! 
! 5. Ngridpoints*2*Nt = Nrnd 
! 6. looping over v1 to v2 field configurations, 1st lowest is excluded 
! 7. General form of Box-Muller transform to generate Gaussian random numbers
!
! ```
! r = 1; While [r >= 1, {
!   xx = 2*(Random[] - 0.5);
!   yy = 2*(Random[] - 0.5);
!   r = xx*xx + yy*yy;
!   }];
! x = xx*Sqrt[-2.0*Log[r]/r];
! y = yy*Sqrt[-2.0*Log[r]/r];
! ```
! 
! 8. p(k) distributed by -exp(-p(k)^2/2); xx, yy are distributed by -exp(-xx^2/2)
! 9. lambda(k)=p(k)/(2*eps_k)^1/2 
! 10. Commentary on RANLUX implementation:
!
! ```
!         Subtract-and-borrow random number generator proposed by
!         Marsaglia and Zaman, implemented by F. James with the name
!         RCARRY in 1991, and later improved by Martin Luescher
!         in 1993 to produce "Luxury Pseudorandom Numbers".
!         Fortran 77 coded by F. James, 1993
!          
!       references: 
!  M. Luscher, Computer Physics Communications  79 (1994) 100
!  F. James, Computer Physics Communications 79 (1994) 111
!
!   LUXURY LEVELS.
!   ------ ------      The available luxury levels are:
!
!  level 0  (p=24): equivalent to the original RCARRY of Marsaglia
!           and Zaman, very long period, but fails many tests.
!  level 1  (p=48): considerable improvement in quality over level 0,
!           now passes the gap test, but still fails spectral test.
!  level 2  (p=97): passes all known tests, but theoretically still
!           defective.
!  level 3  (p=223): DEFAULT VALUE.  Any theoretically possible
!           correlations have very small chance of being observed.
!  level 4  (p=389): highest possible luxury, all 24 bits chaotic.
!
!!!! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!!!!  Calling sequences for RANLUX:                                  ++
!!!!      CALL RANLUX (RVEC, LEN)   returns a vector RVEC of LEN     ++
!!!!                   32-bit random floating point numbers between  ++
!!!!                   zero (not included) and one (also not incl.). ++
!!!!      CALL RLUXGO(LUX,INT,K1,K2) initializes the generator from  ++
!!!!               one 32-bit integer INT and sets Luxury Level LUX  ++
!!!!               which is integer between zero and MAXLEV, or if   ++
!!!!               LUX .GT. 24, it sets p=LUX directly.  K1 and K2   ++
!!!!               should be set to zero unless restarting at a break++ 
!!!!               point given by output of RLUXAT (see RLUXAT).     ++
!!!!      CALL RLUXAT(LUX,INT,K1,K2) gets the values of four integers++
!!!!               which can be used to restart the RANLUX generator ++
!!!!               at the current point by calling RLUXGO.  K1 and K2++
!!!!               specify how many numbers were generated since the ++
!!!!               initialization with LUX and INT.  The restarting  ++
!!!!               skips over  K1+K2*E9   numbers, so it can be long.++
!!!!   A more efficient but less convenient way of restarting is by: ++
!!!!      CALL RLUXIN(ISVEC)    restarts the generator from vector   ++
!!!!                   ISVEC of 25 32-bit integers (see RLUXUT)      ++
!!!!      CALL RLUXUT(ISVEC)    outputs the current values of the 25 ++
!!!!                 32-bit integer seeds, to be used for restarting ++
!!!!      ISVEC must be dimensioned 25 in the calling program        ++
!!!! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
! ``` 

program gauge_mc 
    use omp_lib 
    implicit none 

    ! command line and control parameters 
    character(len=256) :: ad2a_file, wAlength_file 
    character(len=256) :: mfcount_file, mf_f_file
    integer(8) :: t, v1, v2 
    integer(8) :: n, test_n
    logical :: test_mode
    real(8) :: ccc 

    ! matrix and eigendecomposition data
    ! a is the action matrix 
    ! w (omega) eigenvalues for the action matrix in frequency space 
    real(8), allocatable :: a(:,:), w(:), eigenvectors(:,:)

    ! test-only matrix generation 
    integer(8) :: nnz_target, nz_count
    real(8) :: random_val

    ! timing 
    real(8) :: start_time, end_time 
    integer :: num_threads 

    ! loop variables 
    integer(8) :: i, j, k, l, nd, ctr  
    real(8) :: temp_value 
    integer(8) :: wAtot, wAp, np, tt 
    integer(8) :: l1, l2 
    integer(8) :: num_perturbations

    ! DSYEVR variables 
    character(len=1) :: jobz = 'V', drange = 'A', uplo = 'U'
    real(8) :: abstol
    integer(8) :: m 
    integer, allocatable :: isuppz(:)
    real(8), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    integer(8) :: lwork, liwork, info 
    real(8) :: work_query(1)
    integer :: iwork_query(1)

    ! Orthonormality check variables
    real(8) :: exc ! overlap integral dot product accumulator
    real(8), parameter :: tolerance = 1.0d-4 
    integer :: num_warnings 
    ! original code used these ranges for checks:
    ! 1 - 30, 3001-3030, 10001-10030, 40001 - 40030
    integer, dimension(4), parameter :: check_starts = [1, 3001, 10001, 40001] 
    integer, parameter :: check_length = 30 

    ! Gauge field sampling variables 
    integer :: nrnd 
    real, allocatable :: random_vector(:) 
    real(8), allocatable :: r1(:), r2(:) ! eigenspace vectors
    real(8), allocatable :: a1(:), a2(:) ! field configurations
    character(len=256) :: filename
    real(8) :: x, y, r, xx, yy

    ! ranlux interface 
    interface 
        subroutine ranlux(rvec, lenv)
            implicit none
            integer, intent(in) :: lenv
            real, intent(out) :: rvec(lenv)
        end subroutine ranlux
    end interface

    ! ========================================================================= 
    ! Main Program Execution 
    ! ========================================================================= 

    ! report OpenMP configuration 
    !$omp parallel
    !$omp master
        num_threads = omp_get_num_threads()
        print *, "Running with ", num_threads, " OpenMP threads."
    !$omp end master
    !$omp end parallel

    ! Parse command line arguments 
    call parse_command_line(t, v1, v2, ad2a_file, wAlength_file, mfcount_file, &
                            mf_f_file, test_mode, test_n)

    ! If in test mode, override n and skip to eigenvalue solve 
    if (test_mode) then
        n = test_n
        ! set other variables for later 
        t = 4 
        v1 = 1
        v2 = 10 

        call random_seed()
        allocate(a(n,n))
        a = 0.0d0

        ! Target ~1% density => 0.01 * n*(n-1)/2 non-zero off-diagonal elements
        nnz_target = int(0.01d0 * 0.5d0 * (n) * (n - 1))
        nz_count = 0
        do while (nz_count < nnz_target)
            call random_number(random_val)
            i = int(random_val * n) + 1
            call random_number(random_val)
            j = int(random_val * n) + 1 
            if (i /= j .and. a(i,j) == 0.0d0) then 
                call random_number(random_val)
                a(i,j) = 0.1d0 * (2.0d0 * random_val - 1.0d0) ! 0.1 scaled random 
                a(j,i) = a(i,j) ! symmetric 
                nz_count = nz_count + 1 
            end if
        end do

        ! make diagonal dominant for positive definiteness 
        do i = 1, n 
            a(i,i) = sum(abs(a(i,:))) + 1.0d0 
        end do 

        print *, "Generated SPD test matrix of size ", n, " with sparsity ~1%."
    ! otherwise, proceed with normal execution
    else  
        ! Determine time scaling factor ccc 
        if (t == 1) then 
            ccc = 1.0d0 
        else 
            ccc = 2.0d0 
        endif 
        write(*,*) "Time scaling factor ccc = ", ccc 

        ! Determine problem dimensions from input  
        open(unit=100, file=trim(ad2a_file), status='old', action='read')
        read(100, *) nd ! number of non-zero elements 
        n = 0 
        do i = 1, nd 
            read(100, *) k, l, temp_value 
            if (k > n) n = k 
            if (l > n) n = l 
        end do 
        close(100)

        ! Allocate matrices 
        allocate(a(n,n))
        a = 0.0d0
        write(*,*) "Allocated action matrix of size ", n, " x ", n 

        open(unit=101, file=trim(ad2a_file), status='old', action='read')
        read(101, *) nd ! number of elements
        do i = 1, nd 
            read(101, *) k, l, temp_value 
            a(k,l) = temp_value * -ccc 
            if (k /= l) then 
                a(l,k) = temp_value * -ccc ! symmetric
            end if 
        end do 
        close(101)
        print *, "Action matrix constructed from ad2a file." 

        open(unit=102, file=trim(wAlength_file), status='old', action='read')
        read(102, *) wAtot ! total number of frequencies 
        close(102) 
        wAp = wAtot / 2 ! number of positive frequencies 

        open(unit=103, file=trim(mfcount_file), status='old', action='read') 
        do i = 1, t 
            read(103, *) tt, l1, l2 
        end do 
        close(103)

        num_perturbations = l2 - l1
        print *, "Applying ", num_perturbations, " perturbations from indices ", l1+1, " to ", l2

        open(unit=104, file=trim(mf_f_file), status='old', action='read') 
        read(104, *) np ! number of elements
        do i = 1, np 
            read(104, *) tt, k, l, temp_value 
            if ( i > l1 .and. i <= l2 ) then 
                a(k,l) = a(k,l) - temp_value
                if (k /= l) then
                    a(l,k) = a(l,k) - temp_value ! symmetric
                end if
            end if 
        end do
        close(104)
        print *, "Perturbations applied to action matrix." 
    end if 

    ! Allocate eigenvalue and eigenvector arrays 
    allocate(w(n))
    allocate(eigenvectors(n,n))

    print *, "Solving dense eigenvalue problem with DSYEVR for all", n, " eigenvalues."
    abstol = -1.0d0 ! use default tolerance for eigenvalue convergence 

    ! workspace query 
    lwork = -1 
    liwork = -1
    
    call dsyevr(jobz, drange, uplo, n, a, n, 0.0d0, 0.0d0, 0, 0, &
        abstol, m, w, eigenvectors, n, isuppz, work_query, lwork, &
        iwork_query, liwork, info)
    lwork = int(work_query(1)) + 1000 
    liwork = iwork_query(1) + 10 
    allocate(work(lwork), iwork(liwork), isuppz(2*n))

    ! actual solver call 
    start_time = omp_get_wtime() 
    call dsyevr(jobz, drange, uplo, n, a, n, 0.0d0, 0.0d0, 0, 0, &
        abstol, m, w, eigenvectors, n, isuppz, work, lwork, &
        iwork, liwork, info)
    end_time = omp_get_wtime()
    print *, "Eigendecomposition completed in ", end_time - start_time, " seconds."
    if (info == 0) then 
        print *, "Successfully computed all ", m, " eigenvalues."
    else 
        print *, "ERROR: DSYEVR failed with info = ", info
        stop
    end if 

    ! reserved legacy behavior: write out files 
    open(unit=201, file='work1.txt')
    write(201, *) work(1)
    close(201)
    write(*,*) info 

    deallocate(work, iwork, isuppz)

    open(unit=202, file='eigv')
    do i = 1, n 
        write(202, *) w(i)
    end do 
    close(202)

    open(unit=203, file='eigf')
    do i = 1, min(10, n)
        do j = 1, n 
            write(203, *) eigenvectors(j,i)
        end do 
    end do
    close(203)

    ! deallocate action matrix to free memory 
    deallocate(a)

    ! Verify orthonormality 
    num_warnings = 0 
    open(unit=301, file='ortho_check')
    ! loop over specified ranges
    do i = 1, size(check_starts) 
        do j = check_starts(i), min(check_starts(i) + check_length - 1, n) 
            exc = dot_product(eigenvectors(:,check_starts(i)), eigenvectors(:,j))
            if (check_starts(i) == j) then ! check normalization 
                if ((abs(exc) - 1.0d0) > tolerance) then 
                    write(*,*) 'WARNING: Eigenvectors ', check_starts(i), ' and ', j, &
                        ' not normalized. Overlap = ', exc
                    write(301, *) check_starts(i), j, exc 
                    num_warnings = num_warnings + 1
                end if
            else ! check orthogonality
                if (abs(exc) > tolerance) then 
                    write(*,*) 'WARNING: Eigenvectors ', check_starts(i), ' and ', j, &
                        ' not orthogonal. Overlap = ', exc
                    write(301, *) check_starts(i), j, exc 
                    num_warnings = num_warnings + 1
                end if
            end if 
        end do 
    end do
    close(301)
    write(*,*) 'Orthonormality check completed with ', num_warnings, ' warnings.'
    write(*,*) 'orthocheck is written'

    ! Generate Monte Carlo samples of the gauge field configurations 
    nrnd = (v2 - v1 + 1) * n * 2 * 20 ! ngridpoints * 2 * ntimes 

    ! allocate field configuration arrays 
    allocate(a1(n), a2(n))
    allocate(r1(n), r2(n))
    ! use ranlux to produce a random state vector 
    allocate(random_vector(nrnd))
    call ranlux(random_vector, nrnd)
    ctr = 0 
    ! generate Gaussian samples in eigenspace
    do i = v1, v2 
        r1 = 0.0d0
        r2 = 0.0d0
        ! generate Gaussian samples in eigenspace, skipping lowest mode
        do j = 2, n
            ! Box-Muller transform to generate Gaussian random numbers
            r = 1.0d0 
            do while (r >= 1.0d0)
                ctr = ctr + 1  
                x = 2.0d0 * dble(random_vector(ctr)) - 1.0d0
                ctr = ctr + 1
                y = 2.0d0 * dble(random_vector(ctr)) - 1.0d0
                r = x*x + y*y 
            end do
            ! transform to Gaussian 
            xx = x * dsqrt(-2.0d0 * log(r) / r)
            yy = y * dsqrt(-2.0d0 * log(r) / r)
            ! scale by inverse sqrt of eigenvalue 
            r1(j) = xx / dsqrt(2.0d0 * abs(w(j)))
            r2(j) = yy / dsqrt(2.0d0 * abs(w(j)))
        end do
        a1 = matmul(eigenvectors, r1) 
        a2 = matmul(eigenvectors, r2)
        ! write out the field configurations
        write(filename,'(a,i0,a,i0,a)') 'a1t',t,'v',i,'.txt'
        open(unit=400, file=trim(filename), status='replace', action='write')
        write(filename,'(a,i0,a,i0,a)') 'a2t',t,'v',i,'.txt'
        open(unit=401, file=trim(filename), status='replace', action='write')
        do j = 1, n 
            write(400, '(ES25.16)') a1(j)
            write(401, '(ES25.16)') a2(j)
        end do
        close(400)
        close(401)
    end do 

    ! Deallocate arrays 
    deallocate(a1, a2, random_vector, r1, r2)
    deallocate(eigenvectors, w) 

    print *, "Gauge Monte Carlo sampling completed successfully." 

end program gauge_mc

! ========================================================================= 
! Subroutine: parse_command_line
! Purpose: Parse command line arguments for simulation parameters 
! ========================================================================= 
subroutine parse_command_line(t, v1, v2, ad2a_file, wAlength_file, &
    mfcount_file, mf_f_file, test_mode, test_n)
    implicit none
    character(len=*), intent(out) :: ad2a_file, wAlength_file 
    character(len=*), intent(out) :: mfcount_file, mf_f_file
    integer(8), intent(out) :: t, v1, v2
    logical, intent(out), optional :: test_mode
    integer(8), intent(out), optional :: test_n

    integer :: i
    logical :: exists 
    integer :: nargs 
    character(len=256) :: arg, command_name, path_buf 

    ! get number of command line arguments 
    nargs = command_argument_count() 
    call get_command_argument(0, command_name)
    
    ! case 1: test mode -- for internal testing only 
    if (nargs == 2) then 
        call get_command_argument(1, arg)
        if (trim(arg) == "--test" .or. trim(arg) == "-t") then 
            call get_command_argument(2, arg) 
            read(arg, *) test_n
            test_mode = .true.
            print *, "Running test mode with n = ", test_n
            return 
        else 
            print *, "Usage: \n", trim(command_name), & 
                " <t> <v1> <v2> <ad2a> <wAlength> <mfcount> <mf_f>\n or\n", &
                trim(command_name), " --test <n>" 
            stop 1 
        end if 
    end if 
    ! case 2: normal execution 
    test_mode = .false. 
    test_n = 0 

    if (nargs /= 7) then 
        print *, "Usage: ", trim(command_name), &
            " <t> <v1> <v2> <ad2a> <wAlength> <mfcount> <mf_f>\n or\n", &
            trim(command_name), " --test <n>"
        stop 1 
    end if 

    ! parse each argument 
    call get_command_argument(1, arg)
    read(arg, *) t 
    call get_command_argument(2, arg)
    read(arg, *) v1
    call get_command_argument(3, arg)
    read(arg, *) v2
    call get_command_argument(4, ad2a_file)
    call get_command_argument(5, wAlength_file)
    call get_command_argument(6, mfcount_file)
    call get_command_argument(7, mf_f_file)


    ! quick check to ensure all file paths resolve 
    inquire(file=trim(ad2a_file), exist=exists) 
    if (.not. exists) then 
        print *, "Error: ad2a file not found - ", trim(ad2a_file)
        stop 1 
    end if 
    inquire(file=trim(wAlength_file), exist=exists)
    if (.not. exists) then 
        print *, "Error: wAlength file not found - ", trim(wAlength_file)
        stop 1 
    end if 
    inquire(file=trim(mfcount_file), exist=exists) 
    if (.not. exists) then 
        print *, "Error: mfcount file not found - ", trim(mfcount_file)
        stop 1 
    end if 
    inquire(file=trim(mf_f_file), exist=exists)
    if (.not. exists) then 
        print *, "Error: mf_f file not found - ", trim(mf_f_file)
        stop 1 
    end if 

    ! quick check if all integer parameters are positive 
    if (t <= 0 .or. v1 <= 0 .or. v2 <= 0) then 
        print *, "Error: t, v1, and v2 must be positive integers."
        stop 1 
    end if

    ! print config 
    print *, "Configuration"
    print *, " t = ", t 
    print *, " v1 = ", v1 
    print *, " v2 = ", v2 
    print *, " ad2a_file = ", trim(ad2a_file)
    print *, " wAlength_file = ", trim(wAlength_file)
    print *, " mfcount_file = ", trim(mfcount_file)
    print *, " mf_f_file = ", trim(mf_f_file)

end subroutine parse_command_line

! =========================================================================
! Subroutine: ranlux
! Purpose:    Generate uniform random numbers in (0,1) using RANLUX
! References:
!   M. Luscher, Computer Physics Communications 79 (1994) 100
!   F. James,  Computer Physics Communications 79 (1994) 111
! =========================================================================
subroutine ranlux(rvec, lenv)
    implicit none
    integer, intent(in)  :: lenv
    real,    intent(out) :: rvec(lenv)

    !---------------------- RNG STATE / CONSTANTS -------------------------
    integer, parameter :: maxlev  = 4
    integer, parameter :: lxdflt  = 3
    integer, parameter :: igiga   = 1000000000
    integer, parameter :: jsdflt  = 314159265
    integer, parameter :: itwo24  = 2**24
    integer, parameter :: icons   = 2147483563
    real,    parameter :: twop12  = 4096.0

    ! Skip values for different luxury levels (Luscher’s table, updated)
    integer, parameter :: ndskip(0:maxlev) = (/ 0, 24, 73, 199, 365 /)

    ! Persistent state (SAVE so it survives between calls)
    integer, save :: iseeds(24), isdext(25)
    integer, save :: next(24)
    integer, save :: luxlev  = lxdflt
    integer, save :: nskip   = 0
    integer, save :: inseed  = 0
    integer, save :: jseed   = 0
    logical, save :: notyet  = .true.
    integer, save :: in24    = 0
    integer, save :: kount   = 0
    integer, save :: mkount  = 0
    integer, save :: i24     = 24
    integer, save :: j24     = 10
    real,    save :: seeds(24)
    real,    save :: carry   = 0.0
    real,    save :: twom24
    real,    save :: twom12

    ! Local variables (non-persistent)
    integer :: i_seed
    integer, allocatable :: a_seed(:)
    integer :: dt_seed(8)
    real    :: rnd
    integer :: i, k, isk, lp
    real    :: uni

    !---------------------- INITIALIZATION (ONCE) ------------------------
    if (notyet) then
        notyet = .false.

        ! Use system RNG + date/time to get a somewhat random starting seed
        call random_seed(size = i_seed)
        allocate(a_seed(i_seed))
        call random_seed(get = a_seed)
        call date_and_time(values = dt_seed)
        a_seed(i_seed) = dt_seed(8)
        a_seed(1)      = dt_seed(8) * dt_seed(7) * dt_seed(6)
        call random_seed(put = a_seed)
        deallocate(a_seed)

        call random_number(rnd)
        write (*,*) 'rand. number used to start ranlux = ', rnd

        jseed  = int(abs((1.0 + rnd) * jsdflt))
        luxlev = lxdflt
        nskip  = ndskip(luxlev)
        lp     = nskip + 24
        in24   = 0
        kount  = 0
        mkount = 0

        write(*,'(A,I12)')          ' RANLUX initialization: ', jseed
        write(*,'(A,I12,A,I4)') ' RANLUX default luxury level: ', luxlev, &
                                ' p = ', lp

        twom24 = 1.0d0
        do i = 1, 24
            twom24 = twom24 * 0.5d0
            k      = jseed / 53688
            jseed  = 40014 * (jseed - k * 53668) - k * 12211
            if (jseed < 0) jseed = jseed + icons
            iseeds(i) = mod(jseed, itwo24)
        end do

        twom12 = twom24 * 4096.0d0

        do i = 1, 24
            seeds(i) = real(iseeds(i)) * twom24
            next(i)  = i - 1
        end do
        next(1) = 24

        i24    = 24
        j24    = 10
        carry  = 0.0d0
        if (seeds(24) == 0.0d0) carry = twom24
    end if

    !---------------------- CORE GENERATOR -------------------------------
    do i = 1, lenv
        ! Marsaglia & Zaman subtract-with-borrow step
        uni = seeds(j24) - seeds(i24) - carry
        if (uni < 0.0d0) then
            uni   = uni + 1.0d0
            carry = twom24
        else
            carry = 0.0d0
        end if

        seeds(i24) = uni
        i24        = next(i24)
        j24        = next(j24)
        rvec(i)    = uni

        ! Small numbers are “padded”
        if (uni < twom12) then
            rvec(i) = rvec(i) + twom12 * seeds(j24)
            ! Zero is forbidden
            if (rvec(i) == 0.0d0) rvec(i) = twom12 * twom12
        end if

        ! Skipping to luxury, as per Luscher
        in24 = in24 + 1
        if (in24 == 24) then
            in24 = 0
            kount = kount + nskip
            do isk = 1, nskip
                uni = seeds(j24) - seeds(i24) - carry
                if (uni < 0.0d0) then
                    uni   = uni + 1.0d0
                    carry = twom24
                else
                    carry = 0.0d0
                end if
                seeds(i24) = uni
                i24        = next(i24)
                j24        = next(j24)
            end do
        end if
    end do

    kount = kount + lenv
    if (kount >= igiga) then
        mkount = mkount + 1
        kount  = kount  - igiga
    end if

contains

    !-----------------------------------------------------------------
    ! rluxin: initialize from 25 external integers (state restore)
    !-----------------------------------------------------------------
    subroutine rluxin(isdext_in)
        implicit none
        integer, intent(in) :: isdext_in(25)
        integer :: i, isd

        if (notyet) then
            write(*,'(A)') 'Proper results ONLY with initialisation from 25 ' // &
                           'integers obtained with RLUXUT'
            notyet = .false.
        end if

        twom24 = 1.0d0
        do i = 1, 24
            next(i) = i - 1
            twom24  = twom24 * 0.5d0
        end do
        twom12 = twom24 * 4096.0d0

        write(*,'(A)') 'Full initialization of RANLUX with 25 integers'
        write(*,'(5X,5I12)') isdext_in

        do i = 1, 24
            seeds(i) = real(isdext_in(i)) * twom24
        end do

        carry = 0.0d0
        if (isdext_in(25) < 0) carry = twom24

        isd = abs(isdext_in(25))
        i24 = mod(isd, 100)
        isd = isd / 100
        j24 = mod(isd, 100)
        isd = isd / 100
        in24 = mod(isd, 100)
        isd = isd / 100
        luxlev = isd

        if (luxlev <= maxlev) then
            nskip = ndskip(luxlev)
        else if (luxlev >= 24) then
            nskip = luxlev - 24
        else
            nskip  = ndskip(maxlev)
            luxlev = maxlev
        end if

        inseed = -1
    end subroutine rluxin

    !-----------------------------------------------------------------
    ! rluxut: extract current state as 25 integers
    !-----------------------------------------------------------------
    subroutine rluxut()
        implicit none
        integer :: i
        do i = 1, 24
            isdext(i) = int(seeds(i) * twop12 * twop12)
        end do
        isdext(25) = luxlev * 1000000 + in24 * 10000 + j24 * 100 + i24
        if (carry > 0.0d0) isdext(25) = -isdext(25)
    end subroutine rluxut

    !-----------------------------------------------------------------
    ! rluxat: inquire state (luxury level, seed, counters)
    !-----------------------------------------------------------------
    subroutine rluxat(lout, inout, k1, k2)
        implicit none
        integer, intent(out) :: lout, inout, k1, k2
        lout  = luxlev
        inout = inseed
        k1    = kount
        k2    = mkount
    end subroutine rluxat

    !-----------------------------------------------------------------
    ! rluxgo: user-controlled initialization / restart
    !-----------------------------------------------------------------
    subroutine rluxgo(lux, ins, k1, k2)
        implicit none
        integer, intent(in) :: lux, ins, k1, k2
        integer :: ilx, i, iouter, isk, k, inner, izip, izip2

        ! Choose luxury level
        if (lux < 0) then
            luxlev = lxdflt
        else if (lux <= maxlev) then
            luxlev = lux
        else if (lux < 24 .or. lux > 3000) then
            luxlev = maxlev
        else
            luxlev = maxlev
            do ilx = 0, maxlev
                if (lux == ndskip(ilx) + 24) luxlev = ilx
            end do
        end if

        if (luxlev <= maxlev) then
            nskip = ndskip(luxlev)
        else
            nskip = luxlev - 24
        end if

        in24 = 0
        if (ins < 0) then
            ! leave jseed as is
        else
            if (ins > 0) then
                jseed = ins
            else
                jseed = jsdflt
            end if
            inseed = jseed
        end if

        notyet = .false.

        twom24 = 1.0d0
        do i = 1, 24
            twom24 = twom24 * 0.5d0
            k      = jseed / 53688
            jseed  = 40014 * (jseed - k * 53668) - k * 12211
            if (jseed < 0) jseed = jseed + icons
            iseeds(i) = mod(jseed, itwo24)
        end do

        twom12 = twom24 * 4096.0d0
        do i = 1, 24
            seeds(i) = real(iseeds(i)) * twom24
            next(i)  = i - 1
        end do
        next(1) = 24

        i24   = 24
        j24   = 10
        carry = 0.0d0
        if (seeds(24) == 0.0d0) carry = twom24

        kount  = k1
        mkount = k2

        ! Skip ahead in the sequence if requested
        if (k1 + k2 /= 0) then
            do iouter = 1, mkount + 1
                inner = igiga
                if (iouter == mkount + 1) inner = k1
                do isk = 1, inner
                    uni = seeds(j24) - seeds(i24) - carry
                    if (uni <= 0.0d0) then
                        uni   = uni + 1.0d0
                        carry = twom24
                    else
                        carry = 0.0d0
                    end if
                    seeds(i24) = uni
                    i24        = next(i24)
                    j24        = next(j24)
                end do
            end do

            in24 = mod(kount, nskip + 24)
            if (mkount > 0) then
                izip  = mod(igiga, nskip + 24)
                izip2 = mkount * izip + in24
                in24  = mod(izip2, nskip + 24)
            end if
            if (in24 > 23) then
                write(6,*) ' RANLUX internal error in RESTARTING with RLUXGO'
                in24 = 0
            end if
        end if
    end subroutine rluxgo
end subroutine ranlux

