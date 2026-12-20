"""Section times and evaluator counts for one gauss_jacobi_rec.

The instrumented copy is compiled with gfortran -O2 -fcoarray=single.
Counters use iso_c_binding in that copy only.
system_clock uses an integer(8) count and count_rate.
Each printed second is the median of 21 runs after 5 warm-up runs.
The script launches 26 separate processes and drops the first 5.
The same row prints scalar and scaled call counts and point counts.
The branch is scaled, scalar, or restore.
The command that prints the branch reads the recurrence source.
The next arguments are a work directory and an include directory.
Pass the two rgsafemath link directories next.
The remaining arguments are object files linked unchanged.
"""
import shutil
import statistics
import subprocess
import sys
from pathlib import Path

FLAGS = ["-O2", "-fcoarray=single"]

HELPERS = """
subroutine rec_count_eval(n)
    integer, intent(in) :: n
    call rec_count_many(1, n)
end subroutine rec_count_eval

subroutine rec_count_many(n_calls, n_points)
    integer, intent(in) :: n_calls, n_points
    if (gjq_rec_eval_kind == 1) then
        gjq_rec_scalar_calls = gjq_rec_scalar_calls + n_calls
        gjq_rec_scalar_points = gjq_rec_scalar_points + n_points
    else
        gjq_rec_scaled_calls = gjq_rec_scaled_calls + n_calls
        gjq_rec_scaled_points = gjq_rec_scaled_points + n_points
    end if
end subroutine rec_count_many

subroutine rec_clock_start(t)
    integer(8), intent(out) :: t
    t = 0_8
    if (gjq_rec_profile /= 0) call system_clock(t)
end subroutine rec_clock_start

subroutine rec_clock_add(slot, t0)
    integer, intent(in) :: slot
    integer(8), intent(in) :: t0
    integer(8) :: t1, rate
    real(c_double) :: dt
    if (gjq_rec_profile == 0) return
    call system_clock(t1, rate)
    dt = real(t1 - t0, c_double) / real(rate, c_double)
    if (slot == 1) gjq_rec_sec_rec = gjq_rec_sec_rec + dt
    if (slot == 2) gjq_rec_sec_find = gjq_rec_sec_find + dt
    if (slot == 3) gjq_rec_sec_weight = gjq_rec_sec_weight + dt
    if (slot == 4) gjq_rec_sec_redo = gjq_rec_sec_redo + dt
end subroutine rec_clock_add
"""

DRIVER = r"""
module section_view
    use, intrinsic :: iso_c_binding
    implicit none
    integer(c_int), bind(c, name="gjq_rec_profile") :: gjq_rec_profile
    integer(c_int), bind(c, name="gjq_rec_branch") :: gjq_rec_branch
    integer(c_int), bind(c, name="gjq_rec_scalar_calls") :: gjq_rec_scalar_calls
    integer(c_int), bind(c, name="gjq_rec_scalar_points") :: gjq_rec_scalar_points
    integer(c_int), bind(c, name="gjq_rec_scaled_calls") :: gjq_rec_scaled_calls
    integer(c_int), bind(c, name="gjq_rec_scaled_points") :: gjq_rec_scaled_points
    real(c_double), bind(c, name="gjq_rec_sec_rec") :: gjq_rec_sec_rec
    real(c_double), bind(c, name="gjq_rec_sec_find") :: gjq_rec_sec_find
    real(c_double), bind(c, name="gjq_rec_sec_weight") :: gjq_rec_sec_weight
    real(c_double), bind(c, name="gjq_rec_sec_redo") :: gjq_rec_sec_redo
end module section_view

program section_row
    use section_view
    use gjp_types, only: dp
    use gjp_rec, only: gauss_jacobi_rec
    implicit none
    integer :: n
    real(dp) :: a, b
    real(dp), allocatable :: x(:), w(:)
    character(len=64) :: arg
    call get_command_argument(1, arg)
    read (arg, *) n
    call get_command_argument(2, arg)
    read (arg, *) a
    call get_command_argument(3, arg)
    read (arg, *) b
    allocate (x(n), w(n))
    gjq_rec_profile = 1
    call gauss_jacobi_rec(n, a, b, x, w)
    print '(A,1X,I0)', "branch", gjq_rec_branch
    print '(A,1X,I0,1X,I0)', "scalar", gjq_rec_scalar_calls, gjq_rec_scalar_points
    print '(A,1X,I0,1X,I0)', "scaled", gjq_rec_scaled_calls, gjq_rec_scaled_points
    print '(A,1X,ES16.8)', "rec", gjq_rec_sec_rec
    print '(A,1X,ES16.8)', "verify", gjq_rec_sec_find
    print '(A,1X,ES16.8)', "weight", gjq_rec_sec_weight
    print '(A,1X,ES16.8)', "redo", gjq_rec_sec_redo
end program section_row
"""

DECL = """
integer(c_int), bind(c, name="gjq_rec_profile") :: gjq_rec_profile = 0
integer(c_int), bind(c, name="gjq_rec_branch") :: gjq_rec_branch = 0
integer(c_int), bind(c, name="gjq_rec_eval_kind") :: gjq_rec_eval_kind = 1
integer(c_int), bind(c, name="gjq_rec_scalar_calls") :: gjq_rec_scalar_calls = 0
integer(c_int), bind(c, name="gjq_rec_scalar_points") :: gjq_rec_scalar_points = 0
integer(c_int), bind(c, name="gjq_rec_scaled_calls") :: gjq_rec_scaled_calls = 0
integer(c_int), bind(c, name="gjq_rec_scaled_points") :: gjq_rec_scaled_points = 0
real(c_double), bind(c, name="gjq_rec_sec_rec") :: gjq_rec_sec_rec = 0
real(c_double), bind(c, name="gjq_rec_sec_find") :: gjq_rec_sec_find = 0
real(c_double), bind(c, name="gjq_rec_sec_weight") :: gjq_rec_sec_weight = 0
real(c_double), bind(c, name="gjq_rec_sec_redo") :: gjq_rec_sec_redo = 0
"""


def must_replace(text, old, new, label):
    count = text.count(old)
    if count != 1:
        raise SystemExit("%s count %d" % (label, count))
    return text.replace(old, new, 1)


def instrument(src):
    text = src
    text = must_replace(
        text,
        "use rgsafemath, only: sincospi_certified_slice\n",
        "use rgsafemath, only: sincospi_certified_slice\n"
        "use, intrinsic :: iso_c_binding, only: c_int, c_double\n",
        "use",
    )
    text = must_replace(
        text,
        "public :: caf_root_owner, caf_owns_index, gjp_mu0_times_qsq\n",
        "public :: caf_root_owner, caf_owns_index, gjp_mu0_times_qsq\n" + DECL,
        "decl",
    )
    text = must_replace(
        text,
        "    integer :: n1, n2, idx\n"
        "    real(dp), allocatable :: x1(:), ders1(:), x2(:), ders2(:), ders(:)\n"
        "    real(dp), allocatable :: x_keep(:), d_keep(:)\n"
        "    real(dp) :: s_abs\n",
        "    integer :: n1, n2, idx\n"
        "    integer(8) :: tick\n"
        "    real(dp), allocatable :: x1(:), ders1(:), x2(:), ders2(:), ders(:)\n"
        "    real(dp), allocatable :: x_keep(:), d_keep(:)\n"
        "    real(dp) :: s_abs\n",
        "tick",
    )
    text = must_replace(
        text,
        "    call recurrence(npts, n1, alpha, beta, x1, ders1, conv1)\n",
        "    call rec_clock_start(tick)\n"
        "    call recurrence(npts, n1, alpha, beta, x1, ders1, conv1)\n"
        "    call rec_clock_add(1, tick)\n",
        "rec1",
    )
    text = must_replace(
        text,
        "        call recurrence(npts, n2, beta, alpha, x2, ders2, conv2)\n",
        "        call rec_clock_start(tick)\n"
        "        call recurrence(npts, n2, beta, alpha, x2, ders2, conv2)\n"
        "        call rec_clock_add(1, tick)\n",
        "rec2",
    )
    text = must_replace(
        text,
        "    if (.not. (s_abs <= huge(1.0_dp))) then\n"
        "        call verify_and_repair_rec_roots(npts, alpha, beta, x, ders, conv1 .and. conv2, &\n"
        "                                          eval_jacobi_scaled_tile, x_keep, d_keep)\n",
        "    if (.not. (s_abs <= huge(1.0_dp))) then\n"
        "        gjq_rec_branch = 1\n"
        "        gjq_rec_eval_kind = 2\n"
        "        call rec_clock_start(tick)\n"
        "        call verify_and_repair_rec_roots(npts, alpha, beta, x, ders, conv1 .and. conv2, &\n"
        "                                          eval_jacobi_scaled_tile, x_keep, d_keep)\n"
        "        call rec_clock_add(2, tick)\n",
        "direct",
    )
    text = must_replace(
        text,
        "        call verify_and_repair_rec_roots(npts, alpha, beta, x, ders, conv1 .and. conv2, &\n"
        "                                          eval_jacobi_scalar_precomp, x_keep, d_keep)\n",
        "        gjq_rec_branch = 2\n"
        "        gjq_rec_eval_kind = 1\n"
        "        call rec_clock_start(tick)\n"
        "        call verify_and_repair_rec_roots(npts, alpha, beta, x, ders, conv1 .and. conv2, &\n"
        "                                          eval_jacobi_scalar_precomp, x_keep, d_keep)\n"
        "        call rec_clock_add(2, tick)\n",
        "scalar",
    )
    text = must_replace(
        text,
        "            call verify_and_repair_rec_roots(npts, alpha, beta, x, ders, conv1 .and. conv2, &\n"
        "                                              eval_jacobi_scaled_tile, x_keep, d_keep)\n",
        "            gjq_rec_branch = 3\n"
        "            gjq_rec_eval_kind = 2\n"
        "            call rec_clock_start(tick)\n"
        "            call verify_and_repair_rec_roots(npts, alpha, beta, x, ders, conv1 .and. conv2, &\n"
        "                                              eval_jacobi_scaled_tile, x_keep, d_keep)\n"
        "            call rec_clock_add(4, tick)\n",
        "restore",
    )
    text = must_replace(
        text,
        "    call gjp_jacobi_weights(npts, alpha, beta, x, wts)\n"
        "    deallocate (ders)\n",
        "    call rec_clock_start(tick)\n"
        "    call gjp_jacobi_weights(npts, alpha, beta, x, wts)\n"
        "    call rec_clock_add(3, tick)\n"
        "    deallocate (ders)\n",
        "weight-start",
    )
    text = must_replace(
        text,
        "        call eval(xv, npts, alpha, beta, c_b, c_c, c_d, pv, ppv)\n"
        "        p_chk = pv(1)\n"
        "        pp_chk = ppv(1)\n"
        "        if (abs(pp_chk) <= tiny(1.0_dp) .or. abs(p_chk) > 1.0e-12_dp * abs(pp_chk) .or. &\n"
        "            rec_sturm_above(x(1), npts, alpha, beta, c_b, c_c, c_d, .false.) /= npts - 1) ok = .false.\n",
        "        call eval(xv, npts, alpha, beta, c_b, c_c, c_d, pv, ppv)\n"
        "        call rec_count_eval(1)\n"
        "        p_chk = pv(1)\n"
        "        pp_chk = ppv(1)\n"
        "        if (abs(pp_chk) <= tiny(1.0_dp) .or. abs(p_chk) > 1.0e-12_dp * abs(pp_chk) .or. &\n"
        "            rec_sturm_above(x(1), npts, alpha, beta, c_b, c_c, c_d, .false.) /= npts - 1) ok = .false.\n",
        "end1",
    )
    text = must_replace(
        text,
        "        call eval(xv, npts, alpha, beta, c_b, c_c, c_d, pv, ppv)\n"
        "        p_chk = pv(1)\n"
        "        pp_chk = ppv(1)\n"
        "        if (abs(pp_chk) <= tiny(1.0_dp) .or. abs(p_chk) > 1.0e-12_dp * abs(pp_chk) .or. &\n"
        "            rec_sturm_above(x(npts), npts, alpha, beta, c_b, c_c, c_d, .false.) /= 0) ok = .false.\n",
        "        call eval(xv, npts, alpha, beta, c_b, c_c, c_d, pv, ppv)\n"
        "        call rec_count_eval(1)\n"
        "        p_chk = pv(1)\n"
        "        pp_chk = ppv(1)\n"
        "        if (abs(pp_chk) <= tiny(1.0_dp) .or. abs(p_chk) > 1.0e-12_dp * abs(pp_chk) .or. &\n"
        "            rec_sturm_above(x(npts), npts, alpha, beta, c_b, c_c, c_d, .false.) /= 0) ok = .false.\n",
        "end2",
    )
    text = must_replace(
        text,
        "        call eval(xt(1:nb), npts, alpha, beta, c_b, c_c, c_d, pt(1:nb), ppt(1:nb))\n",
        "        call eval(xt(1:nb), npts, alpha, beta, c_b, c_c, c_d, pt(1:nb), ppt(1:nb))\n"
        "        call rec_count_eval(nb)\n",
        "scan",
    )
    text = must_replace(
        text,
        "pure subroutine rec_find_kth_bracketed",
        "subroutine rec_find_kth_bracketed",
        "pure",
    )
    text = must_replace(
        text,
        "    call eval(xv, npts, alpha, beta, c_b, c_c, c_d, pv, ppv)\n"
        "    p_lo = pv\n",
        "    call eval(xv, npts, alpha, beta, c_b, c_c, c_d, pv, ppv)\n"
        "    call rec_count_many(1, nk)\n"
        "    p_lo = pv\n",
        "find-lo",
    )
    text = must_replace(
        text,
        "        call eval(xv(1:n_act), npts, alpha, beta, c_b, c_c, c_d, pv(1:n_act), ppv(1:n_act))\n",
        "        call eval(xv(1:n_act), npts, alpha, beta, c_b, c_c, c_d, pv(1:n_act), ppv(1:n_act))\n"
        "        call rec_count_many(1, n_act)\n",
        "find-act",
    )
    text = must_replace(
        text,
        "    call eval(xv, npts, alpha, beta, c_b, c_c, c_d, pv, ppv)\n"
        "    do i = 1, nk\n"
        "        x(ks(i)) = xk(i)\n",
        "    call eval(xv, npts, alpha, beta, c_b, c_c, c_d, pv, ppv)\n"
        "    call rec_count_many(1, nk)\n"
        "    do i = 1, nk\n"
        "        x(ks(i)) = xk(i)\n",
        "find-end",
    )
    text = must_replace(
        text,
        "end subroutine eval_jacobi_scaled_tile\n",
        "end subroutine eval_jacobi_scaled_tile\n" + HELPERS,
        "helpers",
    )
    return text


def run(cmd):
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        sys.stderr.write(proc.stderr)
        raise SystemExit(proc.returncode)


def main():
    src = Path(sys.argv[1])
    work = Path(sys.argv[2])
    inc = sys.argv[3]
    lib1 = sys.argv[4]
    lib2 = sys.argv[5]
    objs = sys.argv[6:]
    work.mkdir(parents=True, exist_ok=True)
    mod = work / "mod"
    mod.mkdir(exist_ok=True)
    patched = instrument(src.read_text())
    (work / "gjp_rec.f90").write_text(patched)
    (work / "section_row.f90").write_text(DRIVER)
    run(
        ["gfortran", *FLAGS, "-I", inc, "-J", str(mod), "-c", str(work / "gjp_rec.f90"), "-o", str(work / "gjp_rec.o")]
    )
    run(
        ["gfortran", *FLAGS, "-I", inc, "-I", str(mod), "-c", str(work / "section_row.f90"), "-o", str(work / "section_row.o")]
    )
    run(
        [
            "gfortran",
            *FLAGS,
            str(work / "section_row.o"),
            str(work / "gjp_rec.o"),
            *objs,
            "-L",
            lib1,
            "-lrgsafemath_f90",
            "-L",
            lib2,
            "-lrgsafemath",
            "-o",
            str(work / "section_row"),
        ]
    )
    rows = [
        ("1000", "-0.9504", "500"),
        ("2048", "-0.9504", "500"),
        ("2048", "500", "-0.9504"),
    ]
    binary = str(work / "section_row")
    clocks = ("rec", "verify", "weight", "redo")
    for row in rows:
        print("row %s %s %s" % row, flush=True)
        samples = {name: [] for name in clocks}
        signature = None
        for rep in range(26):
            proc = subprocess.run(
                [binary, *row], capture_output=True, text=True, check=False
            )
            if proc.returncode != 0:
                sys.stderr.write(proc.stderr)
                raise SystemExit(proc.returncode)
            got = {}
            for line in proc.stdout.splitlines():
                bits = line.split()
                got[bits[0]] = bits[1:]
            mark = (
                got["branch"],
                got["scalar"],
                got["scaled"],
            )
            if signature is None:
                signature = mark
            elif mark != signature:
                raise SystemExit("section counts changed on %s" % (row,))
            if rep < 5:
                continue
            for name in clocks:
                samples[name].append(float(got[name][0]))
        branch, scalar, scaled = signature
        print("branch %s" % branch[0])
        print("scalar %s %s" % (scalar[0], scalar[1]))
        print("scaled %s %s" % (scaled[0], scaled[1]))
        print("launches 26")
        print("warmup_runs 5")
        print("median_runs 21")
        for name in clocks:
            mid = statistics.median(samples[name])
            print("%s %.8E" % (name, mid))


if __name__ == "__main__":
    main()
