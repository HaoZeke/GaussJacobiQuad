! Median of 21 timed calls after 5 warm-up calls.
! Compile with gfortran -O2 -fcoarray=single
! or with gfortran -O3 -fcoarray=single.
program time_med
    use gjp_types, only: dp
    use gjp_rec, only: gauss_jacobi_rec
    implicit none
    integer :: n, i, k
    integer(8) :: rate, t0, t1
    real(dp) :: a, b, samp(21), tmp
    real(dp), allocatable :: x(:), w(:)
    character(len=64) :: arg
    call get_command_argument(1, arg)
    read (arg, *) n
    call get_command_argument(2, arg)
    read (arg, *) a
    call get_command_argument(3, arg)
    read (arg, *) b
    allocate (x(n), w(n))
    do i = 1, 5
        call gauss_jacobi_rec(n, a, b, x, w)
    end do
    do i = 1, 21
        call system_clock(t0, rate)
        call gauss_jacobi_rec(n, a, b, x, w)
        call system_clock(t1)
        samp(i) = real(t1 - t0, dp) / real(rate, dp)
    end do
    do i = 1, 20
        do k = i + 1, 21
            if (samp(k) < samp(i)) then
                tmp = samp(i)
                samp(i) = samp(k)
                samp(k) = tmp
            end if
        end do
    end do
    print '(F16.9)', samp(11)
end program time_med
