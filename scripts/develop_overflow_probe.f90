! Reads n, alpha, beta rows and prints the endpoints.
! A bad row has a non-finite node or weight, or a node outside (-1, 1).
program develop_overflow_probe
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use gjp_types, only: dp
    use gjp_rec, only: gauss_jacobi_rec
    implicit none
    integer :: n, ios, nbad_x, nbad_w, i, nrows, nbad_rows, n_out
    real(dp) :: a, b
    real(dp), allocatable :: x(:), w(:)
    character(len=256) :: line

    nrows = 0
    nbad_rows = 0
    do
        read (*, '(A)', iostat=ios) line
        if (ios /= 0) exit
        if (len_trim(line) == 0) cycle
        read (line, *) n, a, b
        allocate (x(n), w(n))
        call gauss_jacobi_rec(n, a, b, x, w)
        nbad_x = 0
        nbad_w = 0
        n_out = 0
        do i = 1, n
            if (.not. ieee_is_finite(x(i))) nbad_x = nbad_x + 1
            if (.not. ieee_is_finite(w(i))) nbad_w = nbad_w + 1
            if (ieee_is_finite(x(i))) then
                if (x(i) <= -1.0_dp .or. x(i) >= 1.0_dp) n_out = n_out + 1
            end if
        end do
        nrows = nrows + 1
        if (nbad_x > 0 .or. nbad_w > 0 .or. n_out > 0) nbad_rows = nbad_rows + 1
        print '(A,1X,I6,1X,ES24.16,1X,ES24.16,1X,I6,1X,I6,1X,I6,1X,ES24.16,1X,ES24.16)', &
            'ROW', n, a, b, nbad_x, nbad_w, n_out, x(1), x(n)
        deallocate (x, w)
    end do
    print '(A,1X,I8,1X,A,1X,I8)', 'rows', nrows, 'bad_rows', nbad_rows
end program develop_overflow_probe
