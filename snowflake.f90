program snowflake
    implicit none

    real(8), allocatable, dimension(:,:) :: diff    ! diffusion mass
    real(8), allocatable, dimension(:,:) :: bound   ! boundry mass
    real(8), allocatable, dimension(:,:) :: cryst   ! crystal mass

    logical, allocatable, dimension(:,:) :: flake   ! the actual snowflake

    ! parameters
    real(8) :: beta, kappa, mu, theta, alpha, gamma, sigma
    real(8) :: rho
    integer :: radius           ! number of cells from centre
    integer :: num_steps        ! how many simulation steps to run
    integer :: flake_radius     ! how big is the snowflake already?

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

    do t = 1, num_steps
        call diffusion()
        call freezing()
        call attachment()
        call melting()
        ! call noise(radius, diff, sigma)

        if (flake_radius > 4 * radius / 3) then
            print '("#epochs: ", i0)', t
            exit
        end if
    end do

    call print_flake()
contains
    subroutine parse_args()
        character(len=32) :: arg
        integer :: argc
        integer :: i

        real(8), dimension(8) :: arg_helper

        argc = command_argument_count ()

        if (argc /= 10) then
            print '("too few arguments")'
            call exit (-1)
        end if 

        do i = 1,8
            call get_command_argument(i, arg)
            read(arg, *) arg_helper(i)
        end do

        beta    = arg_helper(1)
        kappa   = arg_helper(2)
        mu      = arg_helper(3)
        theta   = arg_helper(4)
        alpha   = arg_helper(5)
        gamma   = arg_helper(6)
        sigma   = arg_helper(7)
        rho     = arg_helper(8)

        call get_command_argument(9, arg)
        read (arg, *) radius

        call get_command_argument(10, arg)
        read (arg, *) num_steps

        write(*, '("#beta:   ", f0.5)') beta
        write(*, '("#kappa:  ", f0.5)') kappa
        write(*, '("#mu:     ", f0.5)') mu
        write(*, '("#theta:  ", f0.5)') theta
        write(*, '("#alpha:  ", f0.5)') alpha
        write(*, '("#gamma:  ", f0.5)') gamma
        write(*, '("#sigma:  ", f0.5)') sigma
        write(*, '("#rho:    ", f0.5)') rho
        write(*, '("#radius: ", i0)') radius
        write(*, '("#steps:  ", i0)') num_steps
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

    subroutine diffusion()
        real(8), dimension(-radius:radius, -radius:radius) :: diff_
        integer :: i, j

        logical, dimension(6) :: flake_neighbours
        real(8), dimension(6) :: neighbours

        diff_ = 0.0

        do i = -radius, radius
            do j = -radius, radius
                call flake_nearest(i, j, flake_neighbours)
                call nearest(i, j, diff, neighbours)

                if (.not. flake(i,j)) then
                    diff_(i,j) = (1.0 + count(flake_neighbours)) * diff(i,j) / 7.0 &
                    + sum (neighbours, mask=(.not. flake_neighbours)) / 7.0
                end if
            end do
        end do

        diff = diff_
    end subroutine diffusion

    subroutine nearest(i, j, field, out)
        integer, intent(in) :: i, j
        real(8), dimension(-radius:radius, -radius:radius), intent(in) :: field
        real(8), dimension(6), intent(out) :: out
        
        integer :: id, iu, jl, jr

        id = i - 1
        if (id < -radius) id = radius
        iu = i + 1
        if (iu > radius) iu = -radius
        jr = j + 1
        if (jr > radius) jr = -radius
        jl = j - 1
        if (jl < -radius) jl = radius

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

    subroutine flake_nearest(i, j, out)
        integer, intent(in) :: i, j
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

    subroutine freezing()
        integer :: i, j

        logical, dimension(6) :: neighbours

        do i = -radius, radius
            do j = -radius, radius
                if (.not. flake(i, j)) then
                    call flake_nearest(i, j, neighbours)

                    if (any (neighbours)) then
                        bound(i,j) = bound(i,j) + (1.0 - kappa) * diff(i,j)
                        cryst(i,j) = cryst(i,j) + kappa * diff(i,j)
                        diff(i,j) = 0.0
                    end if
                end if
            end do
        end do
    end subroutine freezing

    subroutine attachment()
        logical, dimension(-radius:radius, -radius:radius) :: flake_
        logical, dimension(6) :: flake_neighbours
        real(8), dimension(6) :: neighbours
        integer :: c
        real(8) :: difm
        integer :: i, j, k

        flake_ = flake

        do i = -radius, radius
            do j = -radius, radius
                if (.not. flake(i,j)) then
                    call flake_nearest (i, j, flake_neighbours)
                    call nearest(i, j, diff, neighbours)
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

        do i = -radius, radius
            do j = -radius, radius
                if (flake(i,j) .neqv. flake_(i,j)) then
                    flake(i,j) = flake_(i,j)
                    cryst(i,j) = cryst (i,j) + bound(i,j)
                    bound(i,j) = 0.0

                    !k = norminf (i, j)
                    !if (k > flake_radius) flake_radius = k
                end if
            end do
        end do
    end subroutine attachment

    subroutine melting()
        integer :: i, j
        logical, dimension(6) :: flake_neighbours

        do i = -radius, radius
            do j = -radius, radius
                if (.not. flake(i,j)) then
                    call flake_nearest (i, j, flake_neighbours)

                    if (any(flake_neighbours)) then
                        diff(i,j) = diff(i,j) + (bound(i,j) * mu + cryst(i,j) * gamma)
                        bound(i,j) = (1.0 - mu) * bound(i,j)
                        cryst(i,j) = (1.0 - gamma) * cryst(i,j)
                    end if 
                end if
            end do
        end do
    end subroutine

    function norminf(i, j)
        integer :: i, j, norminf 

        if (i < 0) i = -i
        if (j < 0) j = -j
        norminf = j
        if (i > j) norminf = i
    end function norminf
end program snowflake