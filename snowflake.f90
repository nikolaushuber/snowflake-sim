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

    call parse_args(beta, kappa, mu, theta, alpha, gamma, sigma, rho, radius, num_steps)

    allocate (diff (-radius:radius, -radius:radius))
    allocate (bound (-radius:radius, -radius:radius))
    allocate (cryst (-radius:radius, -radius:radius))
    allocate (flake (-radius:radius, -radius:radius))

    diff = rho
    bound = 0.0
    cryst = 0.0
    flake = .false.

    diff (0,0) = 0.0
    flake (0,0) = .true.

    flake_radius = 1

    do t = 1, num_steps
        call diffusion(radius, flake, diff)
        call freezing(radius, flake, diff, bound, cryst, kappa)
        call attachment(radius, flake_radius, flake, diff, bound, cryst, alpha, theta)
        call melting(radius, flake_radius, flake, diff, bound, cryst, mu, gamma)
        call noise(radius, diff, sigma)

        if (flake_radius > 4 * radius / 3) then
            print '("#epochs: ", i0)', t
            exit
        end if
    end do

    call print_flake(radius, flake)
contains
    subroutine parse_args(beta, kappa, mu, theta, alpha, gamma, sigma, rho, radius, num_steps)
        real(8), intent(out) :: beta, kappa, mu, theta, alpha, gamma, sigma, rho
        integer, intent(out) :: radius, num_steps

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

    subroutine print_flake(r, flake)
        integer, intent(in) :: r
        logical, dimension(-r:r, -r:r), intent(in) :: flake

        integer :: i, j

        write (*, *) 'P1'

        do i = -r, r
            do j = -r, r
                if ( flake(i,j) ) then
                    write (*, '(a)', advance='no') '1 '
                else
                    write (*, '(a)', advance='no') '0 '
                end if
            end do
            write (*, *) ' '
        end do
    end subroutine print_flake

    subroutine diffusion(r,flake, diff)
        integer, intent(in) :: r
        logical, dimension(-r:r, -r:r), intent(in) :: flake
        real(8), dimension(-r:r, -r:r), intent(inout) :: diff
        real(8), dimension(-r:r, -r:r) :: diff_
        integer :: i, j
        integer :: c

        logical, dimension(6) :: flake_neighbours
        real(8), dimension(6) :: neighbours

        diff_ = diff
        c = 0

        do i = -r, r
            do j = -r, r
                call flake_nearest(i, j, r, flake, flake_neighbours)
                call nearest(i, j, r, diff, neighbours)

                if (.not. flake(i,j)) then
                    c = count(flake_neighbours)
                    diff_(i,j) = &
                            (1.0-c/7.0) * diff(i,j) &
                            + sum(neighbours, mask=flake_neighbours) / 7.0

                end if
            end do
        end do

        diff = diff_
    end subroutine diffusion

    subroutine nearest(i, j, r, field, out)
        integer, intent(in) :: i, j, r
        real(8), dimension(-r:r, -r:r), intent(in) :: field
        real(8), dimension(6), intent(out) :: out
        
        integer :: id, iu, jl, jr

        id = modulo(i + 1, r)
        iu = modulo(i + r - 1, r)
        jr = modulo(j + 1, r)
        jl = modulo(j + r - 1, r)

        out(1) = field(id, j)
        out(2) = field(iu, j)
        out(3) = field(i,  jl)
        out(4) = field(i,  jr)
        out(5) = field(iu, jr)
        out(6) = field(id, jl)
    end subroutine nearest

    subroutine flake_nearest(i, j, r, flake, out)
        integer, intent(in) :: i, j, r
        logical, dimension(-r:r, -r:r), intent(in) :: flake
        logical, dimension(6), intent(out) :: out
        
        integer :: id, iu, jl, jr

        id = modulo(i + 1, r)
        iu = modulo(i + r - 1, r)
        jr = modulo(j + 1, r)
        jl = modulo(j + r - 1, r)

        out(1) = flake(id, j)
        out(2) = flake(iu, j)
        out(3) = flake(i,  jl)
        out(4) = flake(i,  jr)
        out(5) = flake(iu, jr)
        out(6) = flake(id, jl)
    end subroutine flake_nearest

    subroutine freezing(r, flake, diff, bound, cryst, kappa)
        integer, intent(in) :: r
        logical, intent(in), dimension(-r:r, -r:r) :: flake
        real(8), intent(inout), dimension(-r:r, -r:r) :: diff, bound, cryst
        real(8), intent(in) :: kappa

        integer :: i, j
        real(8) :: offset

        logical, dimension(6) :: neighbours

        do i = -r, r
            do j = -r, r
                if (.not. flake(i, j)) then
                    call flake_nearest(i, j, r, flake, neighbours)

                    if (any (neighbours)) then
                        offset = (1.0 - kappa) * diff(i,j)
                        bound(i,j) = bound(i,j) + offset
                        diff(i,j) = 0.0
                        cryst(i,j) = cryst(i,j) + offset
                    end if
                end if
            end do
        end do
    end subroutine freezing

    subroutine attachment(r, fr, flake, diff, bound, cryst, alpha, theta)
        logical, dimension(-r:r, -r:r), intent(inout) :: flake
        real(8), dimension(-r:r, -r:r), intent(inout) :: diff, bound, cryst
        real(8), intent(in) :: alpha, theta
        integer, intent(in) :: r                ! image radius
        integer, intent(inout) :: fr            ! flake radius

        logical, dimension(-r:r, -r:r) :: flake_
        logical, dimension(6) :: flake_neighbours
        real(8), dimension(6) :: neighbours
        integer :: c
        real(8) :: difm
        integer :: i, j, k

        flake_ = flake

        do i = -fr, fr
            do j = -fr, fr
                if (.not. flake(i,j)) then
                    call flake_nearest (i, j, r, flake, flake_neighbours)
                    call nearest(i, j, r, diff, neighbours)
                    c = count (flake_neighbours)

                    if (c >= 1 .and. c <= 2) then
                        if ( bound(i,j) >= beta ) then
                            flake_(i,j) = .true.
                        end if
                    end if

                    if (c >= 3) then
                        difm = diff(i,j) + sum(neighbours, mask=flake_neighbours)

                        if (bound(i,j) >= 1.0 .or. (difm <= theta .and. bound(i,j) >= alpha)) then
                            flake_(i,j) = .true.
                        end if
                    end if

                    if (c >= 4) then
                        flake_(i,j) = .true.
                    end if
                end if
            end do
        end do

        do i = -fr, fr
            do j = -fr, fr
                if (flake(i,j) .neqv. flake_(i,j)) then
                    flake(i,j) = flake_(i,j)
                    cryst(i,j) = cryst (i,j) + bound(i,j)
                    bound(i,j) = 0.0

                    k = norminf (i, j)
                    if (k > fr) fr = k
                end if
            end do
        end do
    end subroutine attachment

    subroutine melting(r, fr, flake, diff, bound, cryst, mu, gamma)
        integer, intent(in) :: r, fr
        logical, dimension(-r:r, -r:r), intent(in) :: flake
        real(8), dimension(-r:r, -r:r), intent(inout) :: diff, bound, cryst
        real(8), intent(in) :: mu, gamma
        
        real(8) :: tmp, y
        integer :: i, j

        do i = -fr, fr
            do j = -fr, fr
                if (.not. flake(i,j)) then
                    tmp = bound(i,j)
                    y = mu * tmp

                    bound(i,j) = bound(i,j) - y
                    diff(i,j) = diff(i,j) + y

                    tmp = cryst(i,j)
                    if (tmp > 0.0) then
                        y = tmp * gamma
                        cryst(i,j) = cryst(i,j) - y
                        diff(i,j) = diff(i,j) + y
                    end if
                end if
            end do
        end do
    end subroutine

    subroutine noise(r, diff, sigma)
        integer, intent(in) :: r
        real(8), intent(in) :: sigma
        real(8), dimension(-r:r, -r:r), intent(inout) :: diff

        real(8) :: rand
        integer :: i, j

        if (sigma > 0.0) then
            do i = -r, r
                do j = -r, r
                    call random_number(rand)
                    if (rand < 0.5) then
                        diff(i,j) = diff(i,j) * (1.0 + sigma)
                    else
                        diff(i,j) = diff(i,j) * (1.0 - sigma)
                    end if
                end do
            end do
        end if
    end subroutine noise

    function norminf(i, j)
        integer :: i, j, norminf 

        if (i < 0) i = -i
        if (j < 0) j = -j
        norminf = j
        if (i > j) norminf = i
    end function norminf
end program snowflake