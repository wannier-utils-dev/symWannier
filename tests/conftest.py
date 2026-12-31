import os

# One BLAS thread, before numpy is imported, as the ranks of test_mpi.py have: the
# number of threads changes the last bits, and with them the choices that are free,
# the phases of the functions of --auto free and U_dis within its subspace with -S.
os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = "1"

import shutil
from pathlib import Path

import pytest

from symwannier.make_nnkp import make_nnkp
from symwannier.wannierize import Wannierize


@pytest.fixture
def test_data_dir():
    """Path to bundled test input files."""
    return Path(__file__).parent / "inputs"


@pytest.fixture
def copy_inputs(test_data_dir):
    def _copy(material: str, dest: Path, dis_froz_proj: bool = False) -> None:
        """Copy the inputs of material; dis_froz_proj = True adds dis_froz_proj = .true.
        to the win file, for the projectability windows."""
        for ext in ["nnkp", "isym", "iamn", "immn", "ieig", "win"]:
            source = test_data_dir / f"{material}.{ext}"
            destination = dest / f"{material}.{ext}"
            if source.exists():
                shutil.copy(source, destination)
            else:
                shutil.copy(Path(f"{source}.gz"), Path(f"{destination}.gz"))
        if dis_froz_proj:
            with open(dest / f"{material}.win", "a") as fp:
                fp.write("\ndis_froz_proj = .true.\n")
    return _copy


@pytest.fixture
def remove_projections():
    def _remove(prefix) -> None:
        """Make prefix.nnkp and prefix.isym those of a run of pw2wannier90 for no projections
        and no Amn: the rotation matrices are then "0" without a line for the operations."""
        prefix = str(prefix)
        make_nnkp(prefix, projections=False)
        lines = Path(prefix + ".isym").read_text().split("\n")
        i = next(i for i, line in enumerate(lines) if line.startswith(" Rotation matrix"))
        Path(prefix + ".isym").write_text("\n".join(lines[:i+1]) + "\n           0\n")
        for ext in [".iamn", ".iamn.gz"]:
            Path(prefix + ext).unlink(missing_ok=True)
    return _remove


@pytest.fixture
def run_wannier(copy_inputs, tmp_path):
    def _run(
        material: str,
        lsym: bool = True,
        lsite_sym: bool = False,
        num_iter=None,
        dis_froz_proj: bool = False,
        win_extra: str = "",
        variational: bool = False,
        variational_method: str = "cayley",
        keep_cut_bands: bool = False,
    ):
        copy_inputs(material, tmp_path, dis_froz_proj=dis_froz_proj)
        if win_extra:
            with open(tmp_path / f"{material}.win", "a") as fp:
                fp.write("\n" + win_extra + "\n")
        cwd = os.getcwd()
        try:
            os.chdir(tmp_path)
            wann = Wannierize(
                prefix=material,
                lsym=lsym,
                lsite_sym=lsite_sym,
                variational=variational,
                variational_method=variational_method,
                keep_cut_bands=keep_cut_bands,
            )
            if num_iter is not None:
                wann.win.num_iter = num_iter
            wann.run()
        finally:
            os.chdir(cwd)
        return wann, tmp_path
    return _run
