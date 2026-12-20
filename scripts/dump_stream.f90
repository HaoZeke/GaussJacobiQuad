! This program dumps gauss_jacobi_rec or gauss_jacobi_rec_caf.
! Compile with gfortran -O2 -fcoarray=single
! or with gfortran -O3 -fcoarray=single.
! Each row stores int32 n, two float64 parameters,
! n nodes, and n weights.
! Usage: dump_stream rec|caf list out
program dump_stream
    use gjp_types, only: dp
    use gjp_rec, only: gauss_jacobi_rec, gauss_jacobi_rec_caf
    implicit none
    character(len=16) :: which
    character(len=512) :: list_path, out_path
    integer :: u, v, n, ios, i
    real(dp) :: a, b
    real(dp), allocatable :: x(:), w(:)

    if (command_argument_count() /= 3) then
        error stop "dump_stream rec|caf list out"
    end if
    call get_command_argument(1, which)
    call get_command_argument(2, list_path)
    call get_command_argument(3, out_path)
    open (newunit=u, file=trim(list_path), status="old", action="read")
    open (newunit=v, file=trim(out_path), status="replace", &
          access="stream", form="unformatted")
    do
        read (u, *, iostat=ios) n, a, b
        if (ios /= 0) exit
        if (allocated(x)) deallocate (x, w)
        allocate (x(n), w(n))
        if (which == "caf") then
            call gauss_jacobi_rec_caf(n, a, b, x, w)
        else
            call gauss_jacobi_rec(n, a, b, x, w)
        end if
        write (v) n
        write (v) a, b
        write (v) (x(i), i=1, n)
        write (v) (w(i), i=1, n)
    end do
    close (u)
    close (v)
end program dump_stream
