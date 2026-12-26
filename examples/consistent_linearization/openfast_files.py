"""Reading, editing and running OpenFAST cases."""

from __future__ import annotations

import re
import shutil
import subprocess
from pathlib import Path

import numpy as np

MODEL = Path(__file__).resolve().parent / "model"
PREFIX = "IEA-15-240-RWT-UMaineSemi"
FST = "Main.fst"
ELASTODYN = f"{PREFIX}_ElastoDyn.dat"
HYDRODYN = f"{PREFIX}_HydroDyn.dat"
SEASTATE = f"{PREFIX}_SeaState.dat"

DOFS = ("horizontal surge", "horizontal sway", "vertical heave", "roll tilt", "pitch tilt", "yaw rotation")


def new_case(folder: Path) -> Path:
    """Copy the model to a new folder."""
    if folder.exists():
        shutil.rmtree(folder)
    shutil.copytree(MODEL, folder)
    return folder


def _find(lines: list[str], key: str) -> int:
    hits = [i for i, line in enumerate(lines) if len(line.split()) > 1 and line.split()[1] == key]
    if len(hits) != 1:
        raise KeyError(f"{key}: {len(hits)} lines found")
    return hits[0]


def set_value(path: Path, key: str, value) -> None:
    """Set the value of an input given on a 'value  key  - description' line."""
    lines = path.read_text(encoding="utf-8").splitlines()
    i = _find(lines, key)
    lines[i] = f"{value!s:<14s} {lines[i].split(None, 1)[1]}"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def add_linearization_input(fst: Path, key: str, value, description: str) -> None:
    """Add one of the optional lines that follow LinOutMod in the primary input file."""
    lines = fst.read_text(encoding="utf-8").splitlines()
    lines.insert(_find(lines, "LinOutMod") + 1, f"{value!s:<14s} {key:<15s} - {description}")
    fst.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _matrix_row(lines: list[str], key: str) -> int:
    return next(i for i, line in enumerate(lines) if key in line.split())


def get_matrix(hydrodyn: Path, key: str) -> np.ndarray:
    """Read one of the 6 x 6 platform matrices of the HydroDyn input file."""
    lines = hydrodyn.read_text(encoding="utf-8").splitlines()
    i = _matrix_row(lines, key)
    return np.array([[float(v) for v in lines[i + r].split()[:6]] for r in range(6)])


def set_matrix(hydrodyn: Path, key: str, matrix: np.ndarray) -> None:
    """Write one of the 6 x 6 platform matrices of the HydroDyn input file."""
    lines = hydrodyn.read_text(encoding="utf-8").splitlines()
    i = _matrix_row(lines, key)
    for r in range(6):
        lines[i + r] = "  ".join(f"{v:.8e}" for v in matrix[r]) + (f"   {key}" if r == 0 else "")
    hydrodyn.write_text("\n".join(lines) + "\n", encoding="utf-8")


def set_preload(hydrodyn: Path, force: np.ndarray) -> None:
    """Write the constant platform force AddF0 of the HydroDyn input file."""
    lines = hydrodyn.read_text(encoding="utf-8").splitlines()
    i = _find(lines, "AddF0")
    for r in range(6):
        lines[i + r] = f"{force[r]:14.6e}" + ("   AddF0          - Additional preload (N, N-m)" if r == 0 else "")
    hydrodyn.write_text("\n".join(lines) + "\n", encoding="utf-8")


def add_stochastic_drag(hydrodyn: Path, covariance: np.ndarray, order: int) -> None:
    """Append the section that selects the stochastic linearization of the drag (LinDragMod = 2)."""
    lines = [
        "---------------------- EQUIVALENT LINEARIZATION OF VISCOUS DRAG ----------------",
        "2              LinDragMod     - Linearization of velocity-dependent nonlinear loads (switch)",
        f"{order:<14d} LinDragNQ      - Number of quadrature points (-)",
    ]
    for r in range(6):
        lines.append("  ".join(f"{v:.8g}" for v in covariance[r])
                     + ("   LinDragCov - Covariance of the platform velocities" if r == 0 else ""))
    with hydrodyn.open("a", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


def run(openfast: str, case: Path) -> None:
    """Run OpenFAST and stop with a message if it does not finish normally."""
    with (case / "run.log").open("w", encoding="utf-8") as log:
        subprocess.run([openfast, FST], cwd=case, stdout=log, stderr=subprocess.STDOUT, check=False)
    if not finished(case):
        raise RuntimeError(f"OpenFAST did not finish normally, see {case / 'run.log'}")


def finished(case: Path) -> bool:
    log = case / "run.log"
    return log.exists() and "terminated normally" in log.read_text(encoding="utf-8", errors="ignore")


def read_lin(path: Path) -> dict:
    """State-space matrices, operating point and names of a linearization file (.lin)."""
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()

    def table(title: str) -> list[tuple[str, str]]:
        i = next(k for k, line in enumerate(lines) if line.startswith(title)) + 3
        rows = []
        while lines[i].strip():
            m = re.match(r"\s*\d+\s+(.*?)\s+[TF]\s+(?:\d+\s+)?(\S.*)$", lines[i])
            rows.append((m.group(1), m.group(2).strip()))
            i += 1
        return rows

    def matrix(name: str) -> np.ndarray:
        i = next(k for k, line in enumerate(lines) if re.match(rf"{name}:\s+\d+ x \d+", line))
        n = int(lines[i].split()[1])
        return np.array([[float(v) for v in line.split()] for line in lines[i + 1:i + 1 + n]])

    states, outputs = table("Order of continuous states:"), table("Order of outputs:")
    names = [name for _, name in states]

    def index(dof: str, velocity: bool) -> int:
        return next(i for i, s in enumerate(names)
                    if f"Platform {dof}" in s and ("First time derivative" in s) == velocity)

    return dict(A=matrix("A"), C=matrix("C"),
                x0=np.array([float(value) for value, _ in states]),
                position=[index(d, False) for d in DOFS],
                velocity=[index(d, True) for d in DOFS],
                outputs=[name.split()[1].rstrip(",") for _, name in outputs])


def read_out(path: Path) -> dict[str, np.ndarray]:
    """Channels of a text output file (.out)."""
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, line in enumerate(lines) if line.split()[:1] == ["Time"])
    data = np.loadtxt(lines[i + 2:])
    return {name: data[:, j] for j, name in enumerate(lines[i].split())}
