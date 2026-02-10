# Snowflake Simulator ❄️

This repository hosts a re-implementation of the snowflake simulation algorithm described in

> **Janko Gravner, David Griffeath**,
Modeling snow crystal growth II: A mesoscopic lattice map with plausible dynamics,
Physica D: Nonlinear Phenomena,
Volume 237, Issue 3,
2008,
Pages 385-404,
ISSN 0167-2789,
https://doi.org/10.1016/j.physd.2007.09.008.

The simulation is implemented in fortran, the visualisation code in Python (which was inspired by [this project](https://codesandbox.io/p/sandbox/richardcooper-snowflakes-nnbff))

## Installing

In order to run this code, you will need both a Fortran compiler and a Python runtime environment installed. This code has been tested with `gfortran` version `15.2.0` and Python `3.14.3`, though different versions will most likely work as well. 

The simulation code is self-contained, it should compile cleanly with 

```bash
gfortran -O3 snowflake.f90 -o snowflake
```

The visualisation script depends on `numpy`, `scipy`, and `matplotlib`. All off these can be installed with

```bash
pip install -r requirements.txt
```

## Running the simulation

The simulation depends on a set of parameters, which are described in the paper mentioned above. For each simulation, a Fortran ***namelist file*** which defines there parameters must be given. Examples for different kinds of snowflake parameters are in the `/params` directory of this repository.

The simulation can be run with:

```bash
./snowflake params/fernlike.nml > output.txt
```

The output is a 2D matrix with relatives mass values for the background and snowflake masses. 

## Visualisation

In order to create an image from the simulation results, you can call the provided Python script as follows:

```bash
python plot_snowflake.py output.txt
```

If you want to save the image to a file, you can run:

```bash
python plot_snowflake.py output.txt flake.png
```

## License

MIT
