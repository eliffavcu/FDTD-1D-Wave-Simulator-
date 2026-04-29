"""
Configuration parameters for 1D FDTD Electromagnetic Wave Simulation.

This file centralizes all simulation parameters, making it easy to modify
the physics without touching the solver code.

Physical Context (Normalized Units):
- We use normalized units where c = 1 (speed of light)
- Courant number: S = c * dt / dx = dt/dx (since c=1)
- Stability (classic 1D Yee/leapfrog): S <= 1

IMPORTANT NOTE (matching the book PDF):
- Some texts define a Courant-like parameter with a factor of 2 due to
  how indices are arranged (half-steps / doubled index). In that convention,
  you may see a condition like beta <= 1/2.
- Here we use the standard FDTD Courant number S = dt/dx.
"""

# =============================================================================
# GRID PARAMETERS
# =============================================================================

# To match the book example 0 <= z <= 200 with dz = 1, use NX = 201 (points 0..200)
NX = 201

# Spatial step size (normalized units)
DX = 1.0

# =============================================================================
# TIME PARAMETERS
# =============================================================================

# Number of time steps to simulate
NT = 500

# Courant number S = c*dt/dx, with c=1 -> S = dt/dx
# For stability (standard 1D FDTD): S <= 1
# You can set S=1 for minimal dispersion in 1D
COURANT_S = 1.0

# Time step derived from Courant: dt = S * dx / c (c=1)
DT = COURANT_S * DX

# =============================================================================
# 18.8 INITIAL CONDITIONS (SINE OVER FULL DOMAIN)
# =============================================================================

# Matches: sin(2π z / 100)
INITIAL_SINE_AMPLITUDE = 0.1
INITIAL_SINE_WAVELENGTH = 100.0  # in grid units (since DX=1)

# =============================================================================
# SOURCE PARAMETERS (for injected-source scenarios)
# =============================================================================

SOURCE_POSITION = 50

# Gaussian pulse parameters
PULSE_WIDTH = 20.0      # Width of the Gaussian pulse (in grid units)
PULSE_DELAY = 40.0      # Time delay before pulse peak (in time steps)

# Sinusoidal source parameters
SOURCE_FREQUENCY = 0.05  # cycles per time step

# =============================================================================
# DIELECTRIC MEDIUM PARAMETERS (Scenario C)
# =============================================================================

REFRACTIVE_INDEX = 1.5
DIELECTRIC_START = 120
DIELECTRIC_END = 170

# =============================================================================
# VISUALIZATION PARAMETERS
# =============================================================================

PLOT_INTERVAL = 5
FIELD_YLIM = (-1.5, 1.5)
