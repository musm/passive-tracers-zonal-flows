# Passive Tracers in Zonal Flows

This repository contains MATLAB code for simulating and analyzing passive tracer transport in zonal flows, as described in the associated research paper. The code implements both linear and nonlinear models for tracer dynamics with stochastic forcing.

For details please see the preprint: https://arxiv.org/abs/2505.21688

## Overview

The codebase simulates passive tracer transport in zonal flows with:
- **Linear and nonlinear dynamics**: Single and multiple mode simulations
- **Stochastic forcing**: Additive and multiplicative noise terms
- **Statistical analysis**: PDF analysis, conditional variance, and realization modes

## Repository Structure

```
.
├── models/              # Main simulation scripts
│   ├── tracer.m                        # Linear one-mode QG tracer simulation
│   ├── tracer_nonlinear_cubic.m        # Nonlinear single mode (recommended)
│   ├── tracer_nonlinear_cubic_multiple.m # Nonlinear multiple modes (recommended)
│   └── ...
├── properties/          # Property analysis scripts
│   ├── zonal_flow.m     # Zonal flow PDF analysis
│   └── discriminant.m   # Discriminant analysis
├── utils/               # Utility functions
├── figs/                # Generated figures (PDFs and PNGs)
└── addpaths.m           # Path setup script
```

## Setup

1. **Clone or download** this repository

2. **Add paths** in MATLAB:
   ```matlab
   run('addpaths.m')
   ```
   This will automatically add all necessary directories to your MATLAB path.


## Usage

### Main Scripts

1. **`tracer_nonlinear_cubic.m`**: Nonlinear zonal flow single mode analysis

2. **`tracer_nonlinear_cubic_multiple.m`**: Nonlinear zonal flow multiple modes analysis
   - Similar functionality but for multiple wave modes

3. **`tracer.m`**: Linear zonal flow one-mode tracer
   - Generates figures in `figs/linear-onemode-qg/`

### Example Workflow

```matlab
% 1. Add paths
run('addpaths.m')

% 2. Run a simulation (e.g., nonlinear single mode)
% Edit parameters in tracer_nonlinear_cubic.m as needed
tracer_nonlinear_cubic

```

### Parameter Configuration

Key parameters that can be modified, see the paper for details on what these parameters represent:

- **`epsilon`**: Small parameter controlling time-scale separation
- **`B`**: Multiplicative noise coefficient (set to 0 for additive noise only)
- **`f`**: Forcing parameter
- **`a`, `b`, `c`**: Flow coefficients (linear, quadratic, cubic terms)
- **`sigma_U`**: Noise intensity for zonal flow
- **`Tmax`**: Maximum simulation time

## Output

Figures are saved in the `figs/` directory, organized by case:
- **Conditional variance plots**: `*conditionalvariance.pdf`
- **Realization modes**: `*realizationmodes.pdf`
- **PDFs**: `*realizationTx0PDF.pdf`, `*zonalpdf.pdf`
- **Spacetime plots**: `*spacetime.pdf` and `*spacetime.png`

## Paper Figures

To regenerate paper figures:

1. **Linear cases**: Run `tracer.m` and modify the `epsilon` parameter
2. **Nonlinear cases**: Run `tracer_nonlinear_cubic.m` and modify `B` and `f` parameters

## Dependencies

The code uses MATLAB built-in functions and includes utility functions in the `utils/` directory. The `discriminant.m` script optionally uses the `crameri` colormap package (available on MATLAB File Exchange) for enhanced visualization, but this is not required for the main simulations.

## Notes

- Random number generators are seeded for reproducibility
- Some scripts include commented-out parameter sets for different case studies



