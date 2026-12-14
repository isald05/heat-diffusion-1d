# 1D transient heat conduction: cooking a steak

Python coursework from Year 2 of Mechanical Engineering at Imperial College London.

The model treats a 5 cm steak as a 1D slab: it starts at 20 °C, one face sits on a 250 °C pan and the other face is held at 75 °C. It solves the heat diffusion equation

∂T/∂t = α ∂²T/∂x², with α = 1.3 × 10⁻⁶ m²/s,

to show how heat moves through the meat over time.

## Methods

- **Explicit (forward in time, central in space).** Simple to write, but only stable when α·Δt/Δx² ≤ 0.5. The script compares results for different numbers of grid points N and different time steps Δt to show how the grid and stability limit change the answer.
- **Implicit (Crank–Nicolson).** Builds the tridiagonal matrices A and B and steps the solution forward with A·Tⁿ⁺¹ = B·Tⁿ + b. It is unconditionally stable, so it can use larger time steps.

## Results

| | |
| --- | --- |
| ![Explicit method for different grid sizes](figures/explicit-grid-comparison.png) | ![Explicit method for different time steps](figures/explicit-timestep-comparison.png) |
| Explicit method for N = 2, 10 and 50 grid points | Explicit method for Δt = 1, 0.1 and 0.01 s |
| ![Temperature profiles from the implicit method](figures/implicit-temperature-profiles.png) | ![Heat map from the implicit method](figures/implicit-heat-map.png) |
| Implicit method: temperature across the steak at five times | Implicit method: temperature over position and time |

![3D surface plot of temperature over position and time](figures/implicit-3d-surface.png)

## Running it

```
pip install -r requirements.txt
python heat_diffusion.py
```

The script opens each figure in turn; close one to see the next.
