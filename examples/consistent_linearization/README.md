# Consistent linear model of a semisubmersible in a storm sea

This example builds a linear model of the IEA 15 MW turbine on the VolturnUS-S semisubmersible that corresponds to a storm sea, and compares it with the default linear model and with a nonlinear OpenFAST simulation. The turbine is parked. The sea has a JONSWAP spectrum with a significant wave height of 10 m and a peak period of 15 s.

## Steps

1. **Default linearization.** The static equilibrium in still water is found with `LinEquil`. A second linearization with a known additional platform damping gives the matrices through which platform forces enter the linear model.
2. **Operating point in the sea.** The mean drift force of the sea is applied as a constant platform force (`AddF0`), so that the linearization is at the mean offset.
3. **Drag damping.** The drag is linearized for the covariance of the platform velocities (`LinDragMod = 2`). The linear model gives a new covariance in the sea, and the two are repeated until they agree. The covariance includes the response to the difference-frequency wave forces.
4. **Wave forces.** The linear model is driven by the first-order wave forces, by the difference-frequency forces from the full quadratic transfer function, and by the slow part of the drag that the linearization leaves out.

The default linear model is driven by the first-order wave forces only.

## Running the example

Compile OpenFAST from this repository and install the Python packages:

    pip install -r requirements.txt

Then run the three stages:

    python run_example.py linear --openfast PATH_TO_OPENFAST
    python run_example.py nonlinear --openfast PATH_TO_OPENFAST
    python run_example.py compare

The first stage takes a few minutes and prints the damping ratios of the platform modes. The nonlinear simulation takes 20 minutes to an hour on one core. The results are written to the folder `runs`.

## Expected results

| Mode | Default damping ratio (%) | Consistent damping ratio (%) |
|---|---|---|
| Surge | 1.96 | 31.1 |
| Heave | 0.62 | 7.2 |
| Pitch | 2.27 | 0.60 |

Error relative to the nonlinear simulation:

| Response | Default (%) | Consistent (%) |
|---|---|---|
| Surge, resonant motion | −58.8 | 1.6 |
| Heave, resonant motion | 99.7 | 0.2 |
| Pitch, resonant motion | −96.7 | 0.3 |
| Tower-base moment, fatigue load | −18.8 | −0.3 |
| Fairlead tension, fatigue load | −1.0 | −0.4 |

![Spectra of the platform motions and the tower-base moment](spectra.png)

The results are for one realization of the sea. Other realizations are obtained by changing `SEED` in `run_example.py`.

## Other platforms and conditions

The drag of this platform model depends on the platform velocity only. For drag on strip-theory members, the covariance of the relative velocity between the water and each member is used (`LinDragMod = 3`), and the drag also adds to the wave force. For an operating turbine, the periodic steady state is found with `CalcSteady` and `OrbitAccel`, and the linearizations are averaged over the rotor azimuth in multi-blade coordinates. The inputs are described in [linearization.rst](../../docs/source/user/glue-code/linearization.rst).

## Files

| File | Content |
|---|---|
| `run_example.py` | The three stages of the example |
| `linear_model.py` | Wave forces, velocity covariance, linear model and slow drag force |
| `openfast_files.py` | Reading, editing and running OpenFAST cases |
| `model/` | OpenFAST input files |

## Origin of the model

The input files in `model/` are from the [IEA 15 MW reference turbine](https://github.com/IEAWindSystems/IEA-15-240-RWT), distributed under the Apache License 2.0. They were changed as follows. The files were converted to the input format of this version. The rotor is parked, with no wind, aerodynamics or controller. The generator, yaw and drivetrain degrees of freedom are off. The platform starts at its equilibrium in still water. Paths, wave settings and output settings were adapted to this example.

- Gaertner, E., et al. (2020). Definition of the IEA 15-Megawatt Offshore Reference Wind Turbine. NREL/TP-5000-75698.
- Allen, C., et al. (2020). Definition of the UMaine VolturnUS-S Reference Platform Developed for the IEA Wind 15-Megawatt Offshore Reference Wind Turbine. NREL/TP-5000-76773.
