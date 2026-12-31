# PDE-FEM

**A triangular finite element solver for a two-dimensional reaction–diffusion equation.**

[![Project: interactive demo](https://img.shields.io/badge/project-interactive_demo-blue.svg)](https://huawenbo.github.io/PDE-FEM/) &nbsp;&nbsp; [![Solver: MATLAB](https://img.shields.io/badge/solver-MATLAB-orange.svg)](./PDE_main.m) &nbsp;&nbsp; [![Results: plots](https://img.shields.io/badge/results-plots-green.svg)](./plots/) &nbsp;&nbsp; [![License: MIT](https://img.shields.io/badge/license-MIT-lightgrey.svg)](./LICENSE)

[![From a boundary-value problem to a triangular mesh, finite element solution and error estimate](./docs/assets/overview.svg)](https://huawenbo.github.io/PDE-FEM/)

This MATLAB example follows a problem from its differential equation to its numerical solution. It builds a structured triangular mesh, assembles a Ritz–Galerkin system with piecewise-linear (P1) basis functions, applies mixed boundary conditions, and measures the error against a known exact solution. [Open the browser demonstration](https://huawenbo.github.io/PDE-FEM/) to explore the calculation without MATLAB.

## The boundary-value problem

On the square $\Omega=(-1,1)^2$, solve
```math
-\Delta u + u = -e^{x+y}.
```

| Boundary | Type | Prescribed data |
| --- | --- | --- |
| Left and right, $x=-1$ and $x=1$ | Dirichlet | $u=e^{x+y}$ |
| Top, $y=1$ | Dirichlet | $u=e^{x+1}$ |
| Bottom, $y=-1$ | Neumann | $\nabla u\cdot n=-e^{x-1}$ |

The manufactured solution is $u(x,y)=e^{x+y}$. Its values and derivatives let us check the approximation inside each element, not just at the nodes.

## Run the original solver

1. Open the repository root in MATLAB. The plotting routine includes `syms`, so the unmodified entry point requires the **Symbolic Math Toolbox** as well as MATLAB graphics.
2. Run:
   ```matlab
   PDE_main
   ```
3. To change the mesh, edit `h` near the top of [PDE_main.m](./PDE_main.m). Choose $h=2/N$ for a positive integer $N$. The default $h=0.25$ gives $N=8$, 81 nodes and 128 triangles.

The script displays the triangulation and the exact and numerical solution surfaces. In the Command Window, `error_L2` estimates the solution error in the $L^2$ norm, `error_diffL2` estimates the $L^2$ norm of the gradient error (the $H^1$ seminorm), and `error_H0` is the original script's name for their combined $H^1$ norm.

## How the calculation works

| Stage | Implementation |
| --- | --- |
| Mesh and connectivity | [connect_mat1.m](./connect_mat1.m) numbers triangular elements on the square grid; [paint.m](./paint.m) draws the mesh. |
| Element matrix | [elemstiff2d.m](./elemstiff2d.m) adds the diffusion and reaction contributions. |
| Loads and quadrature | [elemforce2d.m](./elemforce2d.m), [fun.m](./fun.m), and [gauss.m](./gauss.m) integrate the source over each triangle; the main script integrates the bottom-edge flux with a five-point Gauss–Legendre rule. |
| Assembly and solution | [PDE_main.m](./PDE_main.m) builds the sparse system, imposes the Dirichlet data and solves with MATLAB's backslash operator. [cg.m](./cg.m) is included for reference and is **not** called. Standard conjugate gradients require a symmetric positive-definite system; replacing only the Dirichlet rows generally breaks symmetry. |
| Error measurement | [error_num.m](./error_num.m) integrates elementwise errors using the six-point triangle rule; [exactsolution2d.m](./exactsolution2d.m) evaluates the analytic solution. |

## Mesh refinement check

These are reference values for the discrete problem, recomputed by the browser companion and independently checked by a direct sparse solve. The browser eliminates Dirichlet nodes before solving; the original MATLAB script enforces those nodal values by replacing rows. Both represent the same solution at the free nodes.

| Subdivisions per side | Triangles | Solution error ($L^2$) | Gradient error ($L^2$) |
| ---: | ---: | ---: | ---: |
| 4 | 32 | 0.20509012 | 1.61701321 |
| 8 | 128 | 0.05097880 | 0.82276433 |
| 16 | 512 | 0.01271073 | 0.41323310 |
| 32 | 2,048 | 0.00317505 | 0.20685031 |

On this smooth test problem, halving the mesh width roughly quarters the solution error and halves the gradient error.

**Translation check.** The upstream and English-commented `PDE_main.m` scripts were executed with GNU Octave 9.4.0, Symbolic 3.2.1, and headless gnuplot at the default resolution. All 81 nodal values and the three error measures matched bit for bit. The proprietary MATLAB runtime was not part of this check.

## Original MATLAB figures

The figures below are the original MATLAB outputs, with a default mesh width of $h=0.25$ ($N=8$).

### Triangular mesh

<p align="center">
  <a href="./plots/8Triangulation_diagram.jpg"><img src="./plots/8Triangulation_diagram.jpg" width="62%" alt="Eight-by-eight square grid divided into 128 triangular finite elements"></a>
</p>

<p align="center"><em>Figure 1. Structured triangulation with 81 nodes and 128 triangular elements.</em></p>

### Exact and finite element solutions

| Exact solution | Finite element solution |
| :---: | :---: |
| [![Exact exponential solution surface](./plots/real_solutions.jpg)](./plots/real_solutions.jpg) | [![Numerical solution surface on the default grid](./plots/8FEM1.jpg)](./plots/8FEM1.jpg) |
| **Figure 2.** Analytic reference field, $u=e^{x+y}$. | **Figure 3.** The computed nodal field on the $N=8$ mesh, visualized with MATLAB's mesh plot. |

## Project page and license

The static website is in [docs/](./docs/). See [DEPLOY.md](./DEPLOY.md) for local preview and GitHub Pages configuration. The MATLAB source, including its numerical formulas, and the original figures are retained in this edition. The project is distributed under the [MIT License](./LICENSE).
