! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
! Reachable out-of-memory rows for every stat= allocate
! in src/gjp_rec.f90.
! libc is used from this program only.
! The byte count is the pinned element count times the kind width.
! The ordinal is the malloc of that byte count during the call,
! at -O2, -O3, and with coverage.
module oom_state
    use, intrinsic :: iso_c_binding
    implicit none
    integer(c_size_t) :: seen_size = 0
    integer :: seen_ord = 0
    integer(c_size_t) :: fail_size = 0
    integer :: fail_ord = 0
    logical :: armed = .false.
    type(c_funptr) :: real_malloc = c_null_funptr
    integer(c_size_t) :: log_sizes(4096)
    integer :: nlog = 0
    interface
        function dlsym(handle, name) bind(c, name="dlsym") result(fun)
            import c_ptr, c_funptr, c_char
            type(c_ptr), value :: handle
            character(kind=c_char), intent(in) :: name(*)
            type(c_funptr) :: fun
        end function
    end interface
    abstract interface
        function malloc_iface(n) bind(c)
            import c_ptr, c_size_t
            integer(c_size_t), value :: n
            type(c_ptr) :: malloc_iface
        end function
    end interface
end module oom_state

function gjq_malloc(n) bind(c, name="malloc") result(ptr)
    use oom_state
    integer(c_size_t), value :: n
    type(c_ptr) :: ptr
    procedure(malloc_iface), pointer :: real
    type(c_ptr) :: next
    character(kind=c_char), dimension(7), parameter :: mname = &
        [character(kind=c_char) :: "m", "a", "l", "l", "o", "c", c_null_char]
    if (.not. c_associated(real_malloc)) then
        next = transfer(-1_c_intptr_t, next)
        real_malloc = dlsym(next, mname)
    end if
    if (armed .and. n == fail_size .and. fail_ord > 0) then
        seen_ord = seen_ord + 1
        if (seen_ord == fail_ord) then
            ptr = c_null_ptr
            return
        end if
    end if
    call c_f_procpointer(real_malloc, real)
    ptr = real(n)
    if (armed .and. nlog < size(log_sizes)) then
        nlog = nlog + 1
        log_sizes(nlog) = n
    end if
end function gjq_malloc

program rec_oom_harness
    use, intrinsic :: iso_c_binding
    use, intrinsic :: iso_fortran_env, only: output_unit
    use oom_state
    use gjp_types, only: dp
    use gjp_rec, only: gauss_jacobi_rec
    implicit none
    integer, parameter :: n_pin = 10
    integer, parameter :: n_bad_1000 = 567
    integer, parameter :: n_bad_256 = 3
    integer :: width_int, width_real, i, status, kid, got
    integer(c_size_t) :: bytes
    character(len=16) :: label
    character(len=512) :: errbuf
    integer :: nn(n_pin), ord(n_pin), elems(n_pin), kindv(n_pin)
    real(dp) :: aa(n_pin), bb(n_pin)
    interface
        function c_fork() bind(c, name="fork") result(pid)
            import c_int
            integer(c_int) :: pid
        end function
        function c_waitpid(pid, stat, opt) bind(c, name="waitpid") result(w)
            import c_int
            integer(c_int), value :: pid, opt
            integer(c_int), intent(out) :: stat
            integer(c_int) :: w
        end function
        function c_open(path, flags, mode) bind(c, name="open") result(fd)
            import c_int, c_char
            character(kind=c_char), intent(in) :: path(*)
            integer(c_int), value :: flags, mode
            integer(c_int) :: fd
        end function
        function c_dup2(oldfd, newfd) bind(c, name="dup2") result(rc)
            import c_int
            integer(c_int), value :: oldfd, newfd
            integer(c_int) :: rc
        end function
        subroutine c_exit(code) bind(c, name="_exit")
            import c_int
            integer(c_int), value :: code
        end subroutine
    end interface

    width_int = storage_size(1) / 8
    width_real = storage_size(1.0_dp) / 8
    if (width_int /= 4 .or. width_real /= 8) error stop "unexpected kind width"

    ! n=1000, alpha=-0.9504, beta=500. Direct scaled repair.
    ! ks is 1000 integers, ordinal 11 of that byte count.
    nn(1) = 1000
    aa(1) = -0.9504_dp
    bb(1) = 500.0_dp
    elems(1) = 1000
    kindv(1) = 1
    ord(1) = 11
    ! work is 7*567 reals. iwork is 2*567 integers.
    nn(2) = 1000
    aa(2) = -0.9504_dp
    bb(2) = 500.0_dp
    elems(2) = 7 * n_bad_1000
    kindv(2) = 2
    ord(2) = 1
    nn(3) = 1000
    aa(3) = -0.9504_dp
    bb(3) = 500.0_dp
    elems(3) = 2 * n_bad_1000
    kindv(3) = 1
    ord(3) = 1
    ! x_keep is 1000 reals, ordinal 2. d_keep is ordinal 3.
    nn(4) = 1000
    aa(4) = -0.9504_dp
    bb(4) = 500.0_dp
    elems(4) = 1000
    kindv(4) = 2
    ord(4) = 2
    nn(5) = 1000
    aa(5) = -0.9504_dp
    bb(5) = 500.0_dp
    elems(5) = 1000
    kindv(5) = 2
    ord(5) = 3
    ! n=256, alpha=20, beta=-0.9999. Finite sum, scalar repair.
    ! x_keep is 256 reals, ordinal 2. ks is 256 integers, ordinal 11.
    ! work is 7*3 reals. iwork is 2*3 integers.
    nn(6) = 256
    aa(6) = 20.0_dp
    bb(6) = -0.9999_dp
    elems(6) = 256
    kindv(6) = 2
    ord(6) = 2
    nn(7) = 256
    aa(7) = 20.0_dp
    bb(7) = -0.9999_dp
    elems(7) = 256
    kindv(7) = 1
    ord(7) = 11
    nn(8) = 256
    aa(8) = 20.0_dp
    bb(8) = -0.9999_dp
    elems(8) = 7 * n_bad_256
    kindv(8) = 2
    ord(8) = 1
    nn(9) = 256
    aa(9) = 20.0_dp
    bb(9) = -0.9999_dp
    elems(9) = 2 * n_bad_256
    kindv(9) = 1
    ord(9) = 1
    ! d_keep is 256 reals, the malloc of that byte count after x_keep.
    nn(10) = 256
    aa(10) = 20.0_dp
    bb(10) = -0.9999_dp
    elems(10) = 256
    kindv(10) = 2
    ord(10) = 3

    do i = 1, n_pin
        if (kindv(i) == 1) then
            bytes = int(elems(i), c_size_t) * int(width_int, c_size_t)
        else
            bytes = int(elems(i), c_size_t) * int(width_real, c_size_t)
        end if
        flush (output_unit)
        call count_row(nn(i), aa(i), bb(i))
        got = ordinal_of(bytes, ord(i))
        if (got /= int(bytes)) then
            print '(A,I0,A,I0)', "pin moved ", i, " saw ", got
            error stop "oom pin moved"
        end if
        kid = c_fork()
        if (kid == 0) then
            call redirect_stderr()
            fail_size = bytes
            fail_ord = ord(i)
            seen_ord = 0
            nlog = 0
            call run_row(nn(i), aa(i), bb(i))
            call c_exit(0)
        else if (kid < 0) then
            error stop "fork failed"
        end if
        if (c_waitpid(kid, status, 0) < 0) error stop "wait failed"
        if (iand(status, 127) /= 0 .or. iand(ishft(status, -8), 255) == 0) then
            print '(A,I0)', "child ran the allocate ", i
            error stop "oom row was not reached"
        end if
        call read_err(errbuf)
        if (index(errbuf, "rec workspace") == 0) then
            print '(A)', trim(errbuf)
            error stop "oom stop text mismatch"
        end if
        if (i == 1) label = "ks"
        if (i == 2) label = "work"
        if (i == 3) label = "iwork"
        if (i == 4) label = "x_keep"
        if (i == 5) label = "d_keep"
        if (i == 6) label = "x_keep"
        if (i == 7) label = "ks"
        if (i == 8) label = "work"
        if (i == 9) label = "iwork"
        if (i == 10) label = "d_keep"
        print '(A,1X,I0,1X,I0,1X,I0,1X,I0)', trim(label), nn(i), elems(i), &
            int(bytes), ord(i)
    end do

contains

    subroutine count_row(n, a, b)
        integer, intent(in) :: n
        real(dp), intent(in) :: a, b
        fail_size = 0
        fail_ord = 0
        seen_ord = 0
        nlog = 0
        call run_row(n, a, b)
    end subroutine count_row

    subroutine run_row(n, a, b)
        integer, intent(in) :: n
        real(dp), intent(in) :: a, b
        real(dp), allocatable :: x(:), w(:)
        allocate (x(n), w(n))
        armed = .true.
        nlog = 0
        call gauss_jacobi_rec(n, a, b, x, w)
        armed = .false.
    end subroutine run_row

    integer function ordinal_of(nbytes, nth) result(found)
        integer(c_size_t), intent(in) :: nbytes
        integer, intent(in) :: nth
        integer :: k, hit
        hit = 0
        found = -1
        do k = 1, nlog
            if (log_sizes(k) == nbytes) then
                hit = hit + 1
                if (hit == nth) then
                    found = int(nbytes)
                    return
                end if
            end if
        end do
    end function ordinal_of

    subroutine redirect_stderr()
        character(kind=c_char) :: path(12)
        integer(c_int) :: fd
        path = [character(kind=c_char) :: "o", "o", "m", "-", "r", "e", "c", ".", &
                "e", "r", "r", c_null_char]
        ! O_WRONLY=1, O_CREAT=64, O_TRUNC=512 on Linux.
        fd = c_open(path, 1 + 64 + 512, 420)
        if (fd < 0) call c_exit(2)
        if (c_dup2(fd, 2) < 0) call c_exit(2)
    end subroutine redirect_stderr

    subroutine read_err(buf)
        character(len=*), intent(out) :: buf
        integer :: u, ios
        character(len=256) :: line
        buf = ""
        open (newunit=u, file="oom-rec.err", status="old", action="read", iostat=ios)
        if (ios /= 0) return
        do
            read (u, '(A)', iostat=ios) line
            if (ios /= 0) exit
            buf = trim(buf) // trim(line)
        end do
        close (u, status="delete")
    end subroutine read_err

end program rec_oom_harness
