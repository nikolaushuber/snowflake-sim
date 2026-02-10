program snowflake
    implicit none

    real(8), allocatable, dimension(:,:) :: diff    ! diffusion mass
    real(8), allocatable, dimension(:,:) :: bound   ! boundry mass
    real(8), allocatable, dimension(:,:) :: cryst   ! crystal mass

    logical, allocatable, dimension(:,:) :: flake   ! the actual snowflake

    ! parameters
    real(8) :: beta, kappa, mu, theta, alpha, gamma
    real(8) :: rho
    integer :: radius           ! number of cells from centre
    integer :: steps            ! how many simulation steps to run

    integer :: t                ! epoch counter

    call parse_args()

    allocate (diff (-radius:radius, -radius:radius))
    allocate (bound (-radius:radius, -radius:radius))
    allocate (cryst (-radius:radius, -radius:radius))
    allocate (flake (-radius:radius, -radius:radius))

    diff = rho
    bound = 0.0
    cryst = 0.0
    flake = .false.

    ! initialise flake seed
    diff (0,0) = 0.0
    flake (0,0) = .true.
    cryst (0,0) = 1.0

    flake_radius = 1

    do t = 1, steps
        call diffusion(radius, diff, flake)
        call freezing(kappa, radius, flake, diff, bound, cryst)
        call attachment(beta, theta, alpha, radius, flake, diff, bound, cryst)
        call melting(gamma, mu, radius, flake, diff, bound, cryst)
    end do

    call print_flake()
contains
    subroutine parse_args()
        use, intrinsic :: iso_fortran_env, only: stderr => error_unit
        character(len=128) :: file_path
        integer :: rc, fu

        namelist /PARAMS/ beta, kappa, mu, theta, alpha, gamma, rho, radius, steps

        if (command_argument_count () /= 1) then
            print '("too few arguments")'
            call exit (-1)
        end if 

        call get_command_argument(1, file_path)

        ! Check whether file exists.
        inquire (file=file_path, iostat=rc)

        if (rc /= 0) then
            write (stderr, '("Error: input file ", a, " does not exist")') file_path
            return
        end if

        open (action='read', file=file_path, iostat=rc, newunit=fu)
        read (nml=PARAMS, iostat=rc, unit=fu)

        close (fu)

        write(*, '("#beta:   ", f0.5)') beta
        write(*, '("#kappa:  ", f0.5)') kappa
        write(*, '("#mu:     ", f0.5)') mu
        write(*, '("#theta:  ", f0.5)') theta
        write(*, '("#alpha:  ", f0.5)') alpha
        write(*, '("#gamma:  ", f0.5)') gamma
        write(*, '("#rho:    ", f0.5)') rho
        write(*, '("#radius: ", i0)') radius
        write(*, '("#steps:  ", i0)') steps
    end subroutine parse_args

    subroutine print_flake()
        integer :: i, j
        real(8) :: max_diff, max_cryst

        max_diff = maxval(diff)
        max_cryst = maxval(cryst)

        do i = -radius, radius
            do j = -radius, radius
                if ( flake(i,j) ) then
                    write(*, '(f0.10, " ")', advance='no') (cryst(i,j) / max_cryst)
                else
                    write(*, '(f0.10, " ")', advance='no') (-diff(i,j) / max_diff)
                end if
            end do
            write (*, *) ' '
        end do
    end subroutine print_flake
end program snowflake

subroutine diffusion(r, diff, flake)
    implicit none
    
    integer, intent(in) :: r
    real(8), dimension(-r:r, -r:r), intent(inout) :: diff
    logical, dimension(-r:r, -r:r), intent(in) :: flake

    real(8), dimension(-r:r, -r:r) :: diff_
        integer :: i, j

        logical, dimension(6) :: flake_neighbours
        real(8), dimension(6) :: neighbours

        diff_ = 0.0

    do i = -r, r
        do j = -r, r
            call flake_nearest(i, j, r, flake, flake_neighbours)
            call nearest(i, j, r, diff, neighbours)

                if (.not. flake(i,j)) then
                    diff_(i,j) = (1.0 + count(flake_neighbours)) * diff(i,j) / 7.0 &
                    + sum (neighbours, mask=(.not. flake_neighbours)) / 7.0
                end if
            end do
        end do

        diff = diff_
    end subroutine diffusion

subroutine nearest(i, j, r, field, out)
    implicit none 
    
    integer, intent(in) :: i, j, r
    real(8), dimension(-r:r, -r:r), intent(in) :: field
        real(8), dimension(6), intent(out) :: out
        
        integer :: id, iu, jl, jr

        id = i - 1
    if (id < -r) id = r
        iu = i + 1
    if (iu > r) iu = -r
        jr = j + 1
    if (jr > r) jr = -r
        jl = j - 1
    if (jl < -r) jl = r

        out(1) = field(iu, j)
        out(2) = field(iu, jr)
        out(3) = field(i,  jr)
        out(4) = field(id, j)
        out(5) = field(id, jl)
        out(6) = field(i,  jl)
    end subroutine nearest

    !   (i+1, j-1) (i+1, j) (i+1, j+1) 
    !   (i,   j-1) (i,   j) (i,   j+1)
    !   (i-1, j-1) (i-1, j) (i-1, j+1)
subroutine flake_nearest(i, j, r, flake, out)
    implicit none

    integer, intent(in) :: i, j, r
    logical, dimension(-r:r, -r:r), intent(in) :: flake
        logical, dimension(6), intent(out) :: out
        
        integer :: id, iu, jl, jr

        id = i - 1
        iu = i + 1
        jr = j + 1
        jl = j - 1

        out(1) = flake(iu, j)
        out(2) = flake(iu, jr)
        out(3) = flake(i,  jr)
        out(4) = flake(id, j)
        out(5) = flake(id, jl)
        out(6) = flake(i,  jl)
    end subroutine flake_nearest

subroutine freezing(kappa, r, flake, diff, bound, cryst)
    implicit none

    real(8), intent(in) :: kappa
    integer, intent(in) :: r
    logical, dimension(-r:r, -r:r), intent(in) :: flake
    real(8), dimension(-r:r, -r:r), intent(inout) :: diff, bound, cryst

        integer :: i, j

        logical, dimension(6) :: neighbours

    do i = -r, r
        do j = -r, r
                if (.not. flake(i, j)) then
                call flake_nearest(i, j, r, flake, neighbours)

                    if (any (neighbours)) then
                        bound(i,j) = bound(i,j) + (1.0 - kappa) * diff(i,j)
                        cryst(i,j) = cryst(i,j) + kappa * diff(i,j)
                        diff(i,j) = 0.0
                    end if
                end if
            end do
        end do
    end subroutine freezing

subroutine attachment(beta, theta, alpha, r, flake, diff, bound, cryst)
    implicit none
    
    real(8), intent(in) :: beta, theta, alpha
    integer, intent(in) :: r
    logical, dimension(-r:r, -r:r), intent(inout) :: flake
    real(8), dimension(-r:r, -r:r), intent(inout) :: diff, bound, cryst

    logical, dimension(-r:r, -r:r) :: flake_
        logical, dimension(6) :: flake_neighbours
        real(8), dimension(6) :: neighbours
        integer :: c
        real(8) :: difm
        integer :: i, j

        flake_ = flake

    do i = -r, r
        do j = -r, r
                if (.not. flake(i,j)) then
                call flake_nearest (i, j, r, flake, flake_neighbours)
                call nearest(i, j, r, diff, neighbours)
                    c = count (flake_neighbours)

                    if (c == 1 .or. c == 2) then
                        if ( bound(i,j) >= beta ) then
                            flake_(i,j) = .true.
                        end if
                    end if

                    if (c == 3) then
                        difm = diff(i,j) + sum(neighbours, mask=(.not. flake_neighbours))

                        if (difm < theta .and. bound(i,j) >= alpha) then
                            flake_(i,j) = .true.
                        end if
                    end if

                    if (c >= 4) then
                        flake_(i,j) = .true.
                    end if
                end if
            end do
        end do

    do i = -r, r
        do j = -r, r
                if (flake(i,j) .neqv. flake_(i,j)) then
                    flake(i,j) = flake_(i,j)
                    cryst(i,j) = cryst (i,j) + bound(i,j)
                    bound(i,j) = 0.0
                end if
            end do
        end do
    end subroutine attachment

subroutine melting(gamma, mu, r, flake, diff, bound, cryst)
    implicit none

    real(8), intent(in) :: gamma, mu
    integer, intent(in) :: r
    logical, dimension(-r:r, -r:r), intent(inout) :: flake
    real(8), dimension(-r:r, -r:r), intent(inout) :: diff, bound, cryst

        integer :: i, j
        logical, dimension(6) :: flake_neighbours

    do i = -r, r
        do j = -r, r
                if (.not. flake(i,j)) then
                call flake_nearest (i, j, r, flake, flake_neighbours)

                    if (any(flake_neighbours)) then
                        diff(i,j) = diff(i,j) + (bound(i,j) * mu + cryst(i,j) * gamma)
                        bound(i,j) = (1.0 - mu) * bound(i,j)
                        cryst(i,j) = (1.0 - gamma) * cryst(i,j)
                    end if 
                end if
            end do
        end do
    end subroutine