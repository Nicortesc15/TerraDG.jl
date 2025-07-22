# TerraDG.jl

TerraDG is a Julia solver for two-dimensional hyperbolic PDEs on Cartesian grids. It uses a nodal discontinuous Galerkin (DG) discretization with configurable numerical fluxes, time integration, and slope limiting. YAML files define simulation runs, and the solver writes time series for visualization in ParaView.

![Density profiles at three times for the two-dimensional Sod shock tube simulation](docs/src/assets/sod-density.png)

The plot shows cell-averaged density across the domain for the included Sod benchmark, which starts with a high-pressure, high-density state in the upper-right quadrant.

## Quick start

From the repository root, using Julia 1.11:

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. src/main.jl src/euler_sodshock_tube.yaml
```

This runs the Sod shock tube with HLL flux, SSPRK3 time integration, and minmod limiting. Open `output/plot.pvd` in ParaView, select the density field (`ρ`), and step through the time series. Each run uses the same output filenames, so move the output before rerunning if you want to keep it.

## Example simulations

Substitute any of these configurations in the command above. From Julia, use `TerraDG.main("path/to/config.yaml")`.

| Model | Case | Configuration |
| --- | --- | --- |
| Linear advection | Planar waves | [advection.yaml](src/advection.yaml) |
| Linear acoustics | Gaussian pulse | [acoustic.yaml](src/acoustic.yaml) |
| Compressible Euler | Gaussian perturbation | [euler_gaussian.yaml](src/euler_gaussian.yaml) |
| Compressible Euler | Sod shock tube | [euler_sodshock_tube.yaml](src/euler_sodshock_tube.yaml) |
| Shallow water | Lake-at-rest initial condition | [swe.yaml](src/swe.yaml) |
| Shallow water | Dam break | [swe_damBreak.yaml](src/swe_damBreak.yaml) |

The `solver` section controls the DG order, Courant number, time integrator (`Euler`, `SSPRK2`, or `SSPRK3`), numerical flux (`rusanov` or `hll`), and slope limiter (`identity` or `minmod`). The solver reports error norms for scenarios with an analytical solution.

## Tests and documentation

```sh
julia --project=. test/runtests.jl
julia --project=. docs/make.jl
```

The tests cover mesh geometry, quadrature, basis functions, and discrete operators. Open `docs/build/index.html` to browse the generated API reference.

## Credits and license

Original TerraDG framework by Lukas Krenz and Anne Reinarz. Solver extensions and benchmark configurations were developed by Nicolas Cortes Cendales and María Árnadóttir, with contributions from Sebastian Wolf.

Released under the [MIT License](LICENSE).
