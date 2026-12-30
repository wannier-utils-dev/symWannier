"""The k-point distribution under a real MPI launcher.

These run `symwannier wannierize` under mpirun and compare its output with the same
calculation done serially in this process. They need mpi4py importable by the
interpreter running the tests and an mpirun on PATH, and are skipped otherwise.
"""
import os
import re
import shutil
import subprocess
import sys

import numpy as np
import pytest

from symwannier.wannierize import Wannierize
from symwannier.expand_wannier_inputs import main as expand_main

pytest.importorskip("mpi4py")       # the package only; importing it does not start MPI
# Called by name, not by the path which() finds: Open MPI takes an absolute path to
# mpirun as --prefix, and refuses /bin/mpirun as the unsafe prefix "/"
MPIRUN = next((name for name in ("mpirun", "mpiexec") if shutil.which(name)), None)
pytestmark = pytest.mark.skipif(MPIRUN is None, reason="no mpirun on PATH")

_NUMBER = re.compile(r"-?\d+\.\d+(?:[eE][-+]?\d+)?")


def _numbers(path):
    """Every number in an hr/tb file after its first line, which holds a timestamp."""
    with open(path) as fp:
        fp.readline()
        return np.array([float(x) for x in _NUMBER.findall(fp.read())])


def _launch_env():
    """The environment for mpirun: one thread per rank, and more ranks than slots allowed.

    The tests start up to 4 ranks, more than a CI runner has slots. Oversubscription
    is allowed through the environment, which an MPI that does not know the variable
    ignores, rather than through --oversubscribe: that is an Open MPI option, and
    telling Open MPI from its version text fails where the text is missing, as with
    Ubuntu's Open MPI 5.0.10, whose mpirun --version prints only a "couldn't open the
    help file" notice on stderr. A value already set by the user is kept.
    """
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               PYTHONPATH=os.pathsep.join(sys.path))
    env.setdefault("OMPI_MCA_rmaps_base_oversubscribe", "1")                  # Open MPI 4
    env.setdefault("PRTE_MCA_rmaps_default_mapping_policy", ":oversubscribe")  # Open MPI 5 (PRRTE)
    return env


def _mpirun(n, args, cwd):
    cmd = [MPIRUN, "-n", str(n), sys.executable, "-c", "from symwannier.cli import main; main()"] + args
    r = subprocess.run(cmd, cwd=cwd, env=_launch_env(), capture_output=True, text=True, timeout=120)
    assert r.returncode == 0, r.stdout[-3000:] + r.stderr[-3000:]
    return r.stdout


def _serial(material, cwd, **kw):
    here = os.getcwd()
    try:
        os.chdir(cwd)
        wann = Wannierize(prefix=material, prec=True, log_level="ERROR", **kw)
        wann.run()
    finally:
        os.chdir(here)
    return wann


@pytest.mark.parametrize(
    "material, nproc, flags, kw",
    [
        ("diamond", 3, ["-s"], dict(lsym=True)),                     # 64 k-points, uneven blocks
        ("diamond", 2, ["-S"], dict(lsite_sym=True)),                # site symmetry gathers Umat
        ("Ni_atom_proj", 2, ["-s"], dict(lsym=True, dis_froz_proj=True)),     # projectability windows
        ("Ni_atom_proj", 3, ["-S"], dict(lsite_sym=True)),           # bands left out of the window
        ("diamond", 4, [], dict()),                                  # plain full-BZ files
        ("diamond", 3, ["-s", "--minimizer", "lbfgs"], dict(lsym=True, minimizer="lbfgs")),
        ("diamond", 2, ["-s", "--minimizer", "cg"], dict(lsym=True, minimizer="cg")),
        ("GaAs", 3, ["-S", "--target", "win"], dict(lsite_sym=True, target="win")),
        ("diamond", 3, ["--target", "win"], dict(target="win")),
        # cg enlarges the rounding errors to 1e-9 in hr.dat here, also without MPI
        ("diamond", 3, ["--auto", "free", "--minimizer", "lbfgs"],
         dict(auto="free", minimizer="lbfgs")),
        ("GaAs", 3, ["-S", "--auto", "atoms"], dict(lsite_sym=True, auto="atoms")),
        ("GaAs", 2, ["-s", "--auto", "free", "--minimizer", "lbfgs"],
         dict(lsym=True, auto="free", minimizer="lbfgs")),
        ("Ni_atom_proj", 2, ["-S", "--target", "win"],
         dict(lsite_sym=True, target="win")),
    ],
)
def test_mpi_matches_serial(tmp_path, copy_inputs, material, nproc, flags, kw):
    """Distributed over k-points, the result is the serial one up to the order of the sums.

    Measured over all bundled systems and 2, 3, 4 and 7 ranks, the spreads agree to
    3e-13 and hr.dat to 3e-12. The bound below leaves room for the summation order
    without hiding a missing or doubled k-point, which would move them by 1/nk.
    """
    kw = dict(kw)
    dis_froz_proj = kw.pop("dis_froz_proj", False)
    ser, par = tmp_path / "serial", tmp_path / "mpi"
    for d in (ser, par):
        d.mkdir()
        copy_inputs(material, d, dis_froz_proj=dis_froz_proj)
        if "-s" not in flags and "-S" not in flags:
            # the path without symmetry reads full-BZ files, made here by the expander
            here = os.getcwd()
            try:
                os.chdir(d)
                expand_main([material])
            finally:
                os.chdir(here)

    wann = _serial(material, ser, **kw)
    out = _mpirun(nproc, ["wannierize", "-H"] + flags + [material], par)

    # only rank 0 reports
    assert out.count("!   Final:") == 1
    # of the final U, as wann.spreads (with -S after its symmetrization)
    omega = float(re.search(r"^\s+Omega\s+(\S+) Ang\^2$", out, flags=re.M).group(1))
    assert omega == pytest.approx(np.sum(wann.spreads), abs=1e-8)

    for suffix in ("_hr.dat", "_tb.dat"):
        a = _numbers(ser / wann.output_dir / (material + suffix))
        b = _numbers(par / wann.output_dir / (material + suffix))
        assert a.shape == b.shape
        assert np.max(np.abs(a - b)) < 1e-9, suffix


def test_an_error_on_one_rank_stops_every_rank(tmp_path, copy_inputs):
    """An error raised at one k-point is raised only on the rank that holds it.

    Here the outer window keeps seven states at k-point 43 and at least eight
    everywhere else, which is too few for eight Wannier functions, and k-point 43 is
    on rank 1 of 2. Without the abort in main(), rank 0 waits for rank 1 in its next
    exchange for as long as the job runs; measured, it was still waiting when killed
    after 90 s. With it the job ends at once with the error of rank 1.
    """
    copy_inputs("Sb", tmp_path)
    win = tmp_path / "Sb.win"
    lines = [l for l in win.read_text().splitlines() if not l.startswith("dis_froz_max")]
    win.write_text("\n".join(lines) + "\ndis_froz_max = -100\ndis_win_min = -3.75\ndis_win_max = 13.75\n")

    cmd = [MPIRUN, "-n", "2", sys.executable, "-c", "from symwannier.cli import main; main()",
           "wannierize", "-s", "Sb"]
    r = subprocess.run(cmd, cwd=tmp_path, env=_launch_env(), capture_output=True, text=True, timeout=120)
    assert r.returncode != 0
    assert "the outer window holds 7 states at k-point 43, fewer than num_wann = 8" in r.stderr


@pytest.mark.parametrize("nproc, flags, kw", [(2, ["-s"], dict(lsym=True)), (3, ["-S"], dict(lsite_sym=True))])
def test_mpi_u_matrices(tmp_path, copy_inputs, nproc, flags, kw):
    """u.mat and u_dis.mat are split per rank and gathered: the same as the serial ones.

    The split into U_dis and U is fixed only up to phases (and rotations among
    degenerate states), so what is compared is their product, the final U.
    """
    from test_u_matrices import _read_mat

    material = "Ni_atom_proj"
    ser, par = tmp_path / "serial", tmp_path / "mpi"
    for d in (ser, par):
        d.mkdir()
        copy_inputs(material, d)
        with open(d / f"{material}.win", "a") as fp:
            fp.write("\nwrite_u_matrices = .true.\ndis_win_max = 86.0\n")

    wann = _serial(material, ser, **kw)
    _mpirun(nproc, ["wannierize"] + flags + [material], par)

    v = {}
    for d in (ser, par):
        _, u = _read_mat(d / wann.output_dir / f"{material}_u.mat")
        _, u_dis = _read_mat(d / wann.output_dir / f"{material}_u_dis.mat")
        v[d] = u_dis @ u
    assert np.max(np.abs(v[ser] - v[par])) < 1e-8
    for ik in range(wann.nk):
        assert np.allclose(v[ser][ik, :wann.ndimwin[ik]], wann.Umat[ik, wann.index_win[ik]], atol=1e-9)


@pytest.mark.parametrize("nproc, flags, kw", [(2, ["-s"], dict(lsym=True)), (3, ["-S"], dict(lsite_sym=True))])
def test_mpi_chk(tmp_path, copy_inputs, nproc, flags, kw):
    """prefix.chk: M is passed to rank 0 one rank at a time; U is gathered. The same
    file as the serial one, but for the date and the last bits of sums over ranks."""
    from test_chk import read_chk, parse

    material = "Sn"
    ser, par = tmp_path / "serial", tmp_path / "mpi"
    for d in (ser, par):
        d.mkdir()
        copy_inputs(material, d)
    wann = _serial(material, ser, **kw)
    _mpirun(nproc, ["wannierize", "-H"] + flags + [material], par)

    a, b = (parse(read_chk(d / wann.output_dir / f"{material}.chk")) for d in (ser, par))
    for key in a:
        if key == "header":
            continue
        if isinstance(a[key], np.ndarray):
            assert np.allclose(a[key], b[key], atol=1e-10), key
        else:
            assert a[key] == pytest.approx(b[key], abs=1e-10), key


def test_mpi_bands(tmp_path, copy_inputs):
    """prefix_band.* and prefix_wsvec.dat: H(R) is summed over the ranks, the files are
    written by rank 0."""
    from test_bands import read_band_dat

    material = "GaAs"
    ser, par = tmp_path / "serial", tmp_path / "mpi"
    for d in (ser, par):
        d.mkdir()
        copy_inputs(material, d)
    wann = _serial(material, ser, lsym=True)
    _mpirun(2, ["wannierize", "-s", material], par)
    a, b = (d / wann.output_dir / f"{material}_band" for d in (ser, par))
    for ext in (".kpt", ".labelinfo.dat"):
        assert a.with_name(a.name + ext).read_text() == b.with_name(b.name + ext).read_text()
    x, y = (read_band_dat(p.with_name(p.name + ".dat")) for p in (a, b))
    assert np.allclose(x, y, atol=1e-6)
    # the shifts of use_ws_distance, from the centres of the run
    w1, w2 = (d / wann.output_dir / f"{material}_wsvec.dat" for d in (ser, par))
    assert w1.read_text().split("\n", 1)[1] == w2.read_text().split("\n", 1)[1]


def test_spectral_error_reaches_every_rank(tmp_path, copy_inputs):
    """The functions are calculated on rank 0; an error there is raised on the others."""
    copy_inputs("graphene", tmp_path)
    code = ("from mpi4py import MPI\n"
            "from symwannier.wannierize import Wannierize\n"
            "from symwannier.spectral import SpectralError\n"
            "comm = MPI.COMM_WORLD\n"
            "w = Wannierize('graphene', lsym=True, comm=comm, target='win')\n"
            "w.win.dis_froz_max, w.win.dis_win_max = 11.0, 60.0\n"
            "try:\n"
            "    w.run()\n"
            "except SpectralError:\n"
            "    print('caught on rank', comm.Get_rank(), flush=True)\n")
    r = subprocess.run([MPIRUN, "-n", "2", sys.executable, "-c", code], cwd=tmp_path,
                       env=_launch_env(), capture_output=True, text=True, timeout=60)
    assert "caught on rank 0" in r.stdout and "caught on rank 1" in r.stdout, r.stdout + r.stderr


def test_an_error_of_the_search_reaches_every_rank(tmp_path, copy_inputs):
    copy_inputs("GaAs", tmp_path)
    code = ("from mpi4py import MPI\n"
            "from symwannier.wannierize import Wannierize\n"
            "import symwannier.band_representations as br\n"
            "comm = MPI.COMM_WORLD\n"
            "def missing(*args, **kwargs):\n"
            "    raise FileNotFoundError('no file')\n"
            "br.choose_target = missing\n"
            "try:\n"
            "    Wannierize('GaAs', lsite_sym=True, comm=comm, auto='atoms')\n"
            "except ValueError as e:\n"
            "    print(e, 'on rank', comm.Get_rank(), flush=True)\n")
    r = subprocess.run([MPIRUN, "-n", "2", sys.executable, "-c", code], cwd=tmp_path,
                       env=_launch_env(), capture_output=True, text=True, timeout=60)
    for rank in (0, 1):
        assert "no file on rank {}".format(rank) in r.stdout, r.stdout + r.stderr
