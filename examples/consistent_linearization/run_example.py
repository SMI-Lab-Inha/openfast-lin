"""Consistent linear model of the parked IEA 15 MW turbine on the VolturnUS-S semisubmersible in a storm sea.

    python run_example.py linear --openfast PATH        # linear models and their damping ratios (minutes)
    python run_example.py nonlinear --openfast PATH     # nonlinear simulation of the same sea (20 minutes to an hour)
    python run_example.py compare                       # both linear models against the nonlinear simulation

The results are written to the folder "runs".
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

import openfast_files as of
import linear_model as lm

RUNS = Path(__file__).resolve().parent / "runs"
WAMIT = of.MODEL / of.PREFIX

HS, TP = 10.0, 15.0                                # significant wave height (m) and peak period (s)
T_START, T_RECORD = 3000.0, 3600.0                 # run-in and evaluated record (s)
SEED = 11

ORDER = 16                                         # order of the quadrature (LinDragNQ)
RELAXATION, TOLERANCE, MAX_ITERATIONS = 0.6, 0.01, 12
PROBE = np.array([1e6, 1e6, 1e6, 1e9, 1e9, 1e9])   # additional platform damping that gives the force matrices

# frequency bands of the resonant responses (rad/s) and slopes of the S-N curves
BANDS = {"surge": (0.03, 0.10), "heave": (0.25, 0.40), "pitch": (0.16, 0.28)}
LOADS = {"tower-base moment": ("TwrBsMyt", 4.0), "fairlead tension": ("T[1]", 3.0)}


def sea(w: np.ndarray) -> np.ndarray:
    return lm.jonswap(w, HS, TP)


# ---------------------------------------------------------------- linear models
def linearize(openfast: str, name: str, drift: np.ndarray | None = None, covariance: np.ndarray | None = None,
              probe: bool = False) -> dict:
    """Linearize at the static equilibrium in still water, or at the mean drift offset if a drift force is given."""
    case = of.new_case(RUNS / name)
    of.add_linearization_input(case / of.FST, "LinEquil", "True", "Static equilibrium before the linearization (flag)")
    of.add_linearization_input(case / of.FST, "LinStepCheck", "True", "Jacobians at h, h/2 and h/4 (flag)")
    if drift is not None:
        of.set_preload(case / of.HYDRODYN, drift)
    if covariance is not None:
        of.add_stochastic_drag(case / of.HYDRODYN, covariance, ORDER)
    if probe:
        of.set_matrix(case / of.HYDRODYN, "AddBLin", np.diag(PROBE))
    of.run(openfast, case)
    return of.read_lin(case / "Main.1.lin")


def stage_linear(openfast: str) -> None:
    # 1. Default linear model, and the matrices through which platform forces enter the linear model
    print("Default linearization", flush=True)
    default = linearize(openfast, "default")
    P, Py = lm.force_matrices(default, linearize(openfast, "probe", probe=True), PROBE)
    model = lm.LinearModel(default, P, Py)
    modes = {"default": model.platform_modes()}

    # 2. Wave forces and mean drift force in the sea
    w = np.linspace(lm.W_LOW, lm.W_HIGH, 4000)
    mu = np.linspace(0.002, lm.W_DIFFERENCE, 1200)
    first_order = lm.excitation(WAMIT.with_suffix(".3"), w)
    second_order = lm.DifferenceFrequencyForce(WAMIT.with_suffix(".12d"))
    drift, difference = second_order.mean(sea), second_order.spectrum(sea, mu)

    # 3. Fixed point of the drag linearization and the velocity covariance of the linear model
    used = None
    for iteration in range(1, MAX_ITERATIONS + 1):
        predicted = model.velocity_covariance(sea, first_order, w, difference, mu)
        if used is None:
            used = predicted
        else:
            s, s0 = np.sqrt(np.diag(predicted)), np.sqrt(np.diag(used))
            moving = s0 > 1e-3 * s0.max()
            change = float(np.max(np.abs(s - s0)[moving] / s0[moving]))
            print(f"  change of the velocity standard deviations {100 * change:.2f} %", flush=True)
            if change < TOLERANCE:
                break
            used = used + RELAXATION * (predicted - used)
        print(f"Stochastic linearization, iteration {iteration}", flush=True)
        model = lm.LinearModel(linearize(openfast, f"iteration_{iteration}", drift, used), P, Py)
        final = f"iteration_{iteration}"
    else:
        raise RuntimeError("the drag linearization did not converge")

    modes["consistent"] = model.platform_modes()
    offset = model.x0[model.position]
    np.savez(RUNS / "force_matrices.npz", P=P, Py=Py, covariance=used)
    (RUNS / "linear.json").write_text(json.dumps(dict(final=final, modes=modes, mean_drift_force=drift.tolist()), indent=1))
    print(f"\nMean position in the sea: surge {offset[0]:.2f} m, heave {offset[2]:.2f} m, pitch {np.degrees(offset[4]):.2f} deg")
    print(f"\n{'mode':8s}{'frequency (Hz)':>16s}{'default damping (%)':>22s}{'consistent damping (%)':>25s}")
    for k in ("surge", "heave", "pitch"):
        print(f"{k:8s}{modes['consistent'][k][0]:16.4f}{100 * modes['default'][k][1]:22.2f}{100 * modes['consistent'][k][1]:25.2f}")


# ---------------------------------------------------------------- nonlinear simulation
def stage_nonlinear(openfast: str) -> None:
    case = of.new_case(RUNS / "nonlinear")
    end = T_START + T_RECORD
    for key, value in (("TMax", end), ("Linearize", "False")):
        of.set_value(case / of.FST, key, value)
    for key, value in (("WaveMod", 2), ("WaveHs", HS), ("WaveTp", TP), ("WavePkShp", f"{lm.jonswap_gamma(HS, TP):.4f}"),
                       ("WaveTMax", end), ("WaveSeed(1)", SEED), ("WvLowCOffD", 0.0), ("WvHiCOffD", lm.W_DIFFERENCE)):
        of.set_value(case / of.SEASTATE, key, value)
    for key, value in (("ExctnMod", 1), ("DiffQTF", 12)):
        of.set_value(case / of.HYDRODYN, key, value)
    print("Nonlinear simulation", flush=True)
    of.run(openfast, case)


# ---------------------------------------------------------------- comparison
def linear_response(model: lm.LinearModel, elevation: np.ndarray, dt: float, second_order=None,
                    covariance: np.ndarray | None = None) -> dict[str, np.ndarray]:
    """Motions and loads of a linear model in the wave record of the nonlinear simulation."""
    n = len(elevation)
    w = 2 * np.pi * np.fft.rfftfreq(n, dt)
    band = (w >= 0.5 * lm.W_LOW) & (w <= 1.05 * lm.W_HIGH)
    F = np.zeros((len(w), 6), complex)
    F[band] = lm.excitation(WAMIT.with_suffix(".3"), w[band]) * np.fft.rfft(elevation)[band, None]
    if second_order is not None:                                   # difference-frequency force and slow drag residual
        F += second_order.series(elevation, dt)
        Q = of.get_matrix(of.MODEL / of.HYDRODYN, "AddBQuad")
        F += lm.slow_drag_force(model, model.states(w, F), w, n, dt, Q, covariance)
    x = model.history(model.states(w, F), n, dt)
    out = {name: x[:, model.position[k]] for name, k in (("surge", 0), ("heave", 2), ("pitch", 4))}
    for name, (channel, _) in LOADS.items():
        r = model.outputs.index(channel)
        out[name] = x @ model.C[r] + np.fft.irfft(F @ model.Py[r], n)
    return out


def damage_equivalent_load(x: np.ndarray, slope: float) -> float:
    """Damage-equivalent load at 1 Hz."""
    import rainflow
    return (sum(count * rng**slope for rng, count in rainflow.count_cycles(x)) / T_RECORD) ** (1 / slope)


def stage_compare() -> None:
    from scipy.signal import welch
    info = json.loads((RUNS / "linear.json").read_text())
    saved = np.load(RUNS / "force_matrices.npz")
    if not of.finished(RUNS / "nonlinear"):
        raise SystemExit("Run the nonlinear stage first.")
    o = of.read_out(RUNS / "nonlinear" / "Main.out")
    dt = float(o["Time"][1] - o["Time"][0])
    n = int(round((T_START + T_RECORD) / dt))
    record = o["Time"][:n] >= T_START
    elevation = o["Wave1Elev"][:n]
    second_order = lm.DifferenceFrequencyForce(WAMIT.with_suffix(".12d"))

    def load(name: str) -> lm.LinearModel:
        return lm.LinearModel(of.read_lin(RUNS / name / "Main.1.lin"), saved["P"], saved["Py"])

    series = {
        "nonlinear": {"surge": o["PtfmSurge"][:n], "heave": o["PtfmHeave"][:n], "pitch": np.radians(o["PtfmPitch"][:n]),
                      **{name: o[channel][:n] for name, (channel, _) in LOADS.items()}},
        "default": linear_response(load("default"), elevation, dt),
        "consistent": linear_response(load(info["final"]), elevation, dt, second_order, saved["covariance"]),
    }
    series = {m: {k: x[record] - x[record].mean() for k, x in s.items()} for m, s in series.items()}
    spectra = {}
    for m, s in series.items():
        for k, x in s.items():
            f, S = welch(x, fs=1 / dt, nperseg=int(1200 / dt))
            spectra[m, k] = S

    def band_rms(m: str, k: str) -> float:
        b = (2 * np.pi * f >= BANDS[k][0]) & (2 * np.pi * f < BANDS[k][1])
        return float(np.sqrt(np.trapezoid(spectra[m, k][b], f[b])))

    errors = {}
    for k in BANDS:
        errors[f"{k}, resonant motion"] = {m: 100 * (band_rms(m, k) / band_rms("nonlinear", k) - 1)
                                           for m in ("default", "consistent")}
    for k, (_, slope) in LOADS.items():
        d = {m: damage_equivalent_load(series[m][k], slope) for m in series}
        errors[f"{k}, fatigue load"] = {m: 100 * (d[m] / d["nonlinear"] - 1) for m in ("default", "consistent")}
    (RUNS / "errors.json").write_text(json.dumps(errors, indent=1))
    print(f"{'error relative to the nonlinear simulation (%)':50s}{'default':>10s}{'consistent':>12s}")
    for k, e in errors.items():
        print(f"{k:50s}{e['default']:10.1f}{e['consistent']:12.1f}")
    plot(f, spectra)


def plot(f: np.ndarray, spectra: dict) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.6), layout="constrained")
    panels = (("surge", "Surge (m$^2$/Hz)", 1.0), ("pitch", "Pitch (deg$^2$/Hz)", np.degrees(1) ** 2),
              ("tower-base moment", "Tower-base moment (MN$^2$m$^2$/Hz)", 1e-6))
    lines = (("nonlinear", "k", "-", 2.5), ("default", "r", "--", 1.2), ("consistent", "b", "-", 1.2))
    for ax, (k, label, scale) in zip(axes, panels):
        for m, color, style, width in lines:
            ax.semilogy(f, scale * spectra[m, k], color=color, ls=style, lw=width,
                        label="nonlinear OpenFAST" if m == "nonlinear" else f"{m} linear model")
        top = scale * spectra["nonlinear", k].max()
        ax.set(xlim=(0, 0.2), ylim=(1e-6 * top, 3 * top), xlabel="Frequency (Hz)", ylabel=label)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="outside upper center", ncols=3, frameon=False)
    fig.savefig(RUNS / "spectra.png", dpi=150)
    print(f"Figure: {RUNS / 'spectra.png'}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("stage", choices=("linear", "nonlinear", "compare"))
    parser.add_argument("--openfast", default="openfast", help="OpenFAST executable of this repository")
    args = parser.parse_args()
    RUNS.mkdir(exist_ok=True)
    {"linear": lambda: stage_linear(args.openfast), "nonlinear": lambda: stage_nonlinear(args.openfast),
     "compare": stage_compare}[args.stage]()
