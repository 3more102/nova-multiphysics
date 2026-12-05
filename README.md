<p align="center">
  <img src="docs/assets/toxal-readme-hero.svg" width="1200" alt="Toxal Multiphysics: C++20 finite-element SDK for Windows and Linux" />
</p>

# Build. Solve. Verify.

**Toxal Multiphysics** is a C++20 finite-element SDK for Windows and Linux. Run a heat-transfer model from the command line, explore waveguide and cavity modes, or embed the numerical core in a CMake project.

**Start here:** [Build from source](#quick-start) · [Run a thermal model](#run-your-first-simulation) · [See the 10 GUI screenshots](#toxal-thermal-desktop) · [Explore the benchmarks](#reproducible-examples)

**Reference:** [Capabilities](#implemented-capabilities) · [C++ SDK](#c-sdk-integration) · [Verification](#verification-and-quality) · [Roadmap](docs/ROADMAP.md)

> [!NOTE]
> **Version 0.8.0 · Development SDK.** Toxal is research software, not a production-qualified or certified general-purpose CAE package. Check results independently.

## Quick start

### Requirements

- A **C++20** compiler (GCC 11+, Clang 14+, or MSVC 2022 recommended).
- **CMake 3.21+** and **Ninja** for the included presets. Generator-independent builds require CMake 3.20+.
- **Python 3** is optional; some independent verification scripts are registered when Python is available.
- Supported development targets include **Windows and Linux**.

From a terminal, clone Toxal, build it in Release mode, and run the registered tests:

~~~bash
git clone https://github.com/3more102/toxal.git
cd toxal

cmake --preset default
cmake --build --preset default
ctest --preset default
~~~

Alternatively, without CMake presets:

~~~bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel
ctest --test-dir build -C Release --output-on-failure
~~~

On Windows with a multi-configuration generator, executables are typically found in `build/Release/`; with the default Ninja preset, they are in `build/`. A successful compilation is not a substitute for running the tests.

## Run your first simulation

From the repository root, solve the included steady-state heat-conduction model and open `wall.vtk` in ParaView to inspect temperature and heat flux. No external mesher or custom C++ is needed.

~~~bash
./build/nova-run solve examples/projects/convecting_wall.nova --vtk wall.vtk
~~~

With the default Ninja preset on Windows, use `.\build\nova-run.exe` in PowerShell. With a multi-configuration build, use `.\build\Release\nova-run.exe` instead.

> [!TIP]
> **Check your first result:** The analytical reference for this homogeneous wall is **325 K** at the cold surface and **75 W** of heat transfer. See the [thermal project guide](docs/THERMAL_PROJECT.md) for the derivation and model limits.

## Toxal Thermal desktop

Open a saved thermal box model, set materials and boundary conditions, solve it, and probe temperatures in the optional Qt desktop app. [Install and launch Toxal Thermal](docs/THERMAL_DESKTOP.md#development-installation).

These **10 screenshots** show the actual app after running three bundled models. Select any image to open the full-resolution capture.

### Two solved examples

**Heat conduction through a convecting wall.** The XY slice shows a **362.5 K** midpoint probe and **75 W** of heat transfer.

[![Solved convecting wall in Toxal Thermal with its boundary editor, an XY temperature slice, and a 362.5 K probe](docs/assets/toxal-thermal-wall.png)](docs/assets/toxal-thermal-wall.png)

**Internally heated cube.** The XY slice shows the center heating to **301.67643 K** while the exterior stays at **300 K**.

[![Toxal Thermal study settings and solved heated-cube center slice with a 301.67643 K probe](docs/assets/toxal-thermal-heated-cube.png)](docs/assets/toxal-thermal-heated-cube.png)

### Model setup

| Box dimensions | Mesh setup |
| --- | --- |
| [![Geometry editor alongside a YZ wall temperature slice](docs/assets/toxal-thermal-box-geometry.png)](docs/assets/toxal-thermal-box-geometry.png) | [![Mesh subdivision controls alongside an XY wall temperature slice](docs/assets/toxal-thermal-mesh-settings.png)](docs/assets/toxal-thermal-mesh-settings.png) |
| Inspect a wall cross-section in the Geometry editor. | Set the three subdivision counts and review the solved field. |

| Isotropic material | Anisotropic tensor |
| --- | --- |
| [![Isotropic conductivity control and XZ temperature slice](docs/assets/toxal-thermal-isotropic-material.png)](docs/assets/toxal-thermal-isotropic-material.png) | [![Anisotropic conductivity tensor editor with six entries and an XZ temperature slice](docs/assets/toxal-thermal-anisotropic.png)](docs/assets/toxal-thermal-anisotropic.png) |
| Set a single conductivity and inspect an XZ slice. | Inspect all six conductivity components for the shipped anisotropic wall. |

### Boundary conditions and results

| Mixed boundary conditions | Fixed-temperature faces |
| --- | --- |
| [![Boundary editor showing fixed temperature, convection, and signed face flux](docs/assets/toxal-thermal-tensor-boundaries.png)](docs/assets/toxal-thermal-tensor-boundaries.png) | [![Six fixed temperature settings and a heated-cube XZ temperature slice](docs/assets/toxal-thermal-cube-boundaries.png)](docs/assets/toxal-thermal-cube-boundaries.png) |
| See fixed temperature, convection, and signed heat flux in one study. | All six cube faces are held at 300 K. The interior is warmer. |

| Cold-face probe | Solver diagnostics |
| --- | --- |
| [![Cold wall face in the YZ plane with a 325 K probe](docs/assets/toxal-thermal-cold-face.png)](docs/assets/toxal-thermal-cold-face.png) | [![Heated-cube YZ temperature slice and solver diagnostics](docs/assets/toxal-thermal-solver-diagnostics.png)](docs/assets/toxal-thermal-solver-diagnostics.png) |
| At the wall’s cold face, the YZ slice reads **325 K**. | Review mesh size, CG iterations, and the reported energy balance. |

## Implemented capabilities

The following reflects functionality represented in the current source tree. **Experimental** indicates a limited-scope API or study, not a qualified engineering workflow.

| Area | Current implementation | Maturity |
| --- | --- | --- |
| **1D FEM** | Linear P1 Poisson; nonlinear P1 diffusion with Newton iterations and Armijo backtracking | Numerical prototypes |
| **2D scalar FEM** | Continuous triangular P1/P2 diffusion; spatially varying positive isotropic coefficients; Dirichlet, Neumann and Robin conditions | Numerical prototypes |
| **2D transient heat** | Consistent capacity matrix; Backward Euler and Crank–Nicolson; time-dependent loads and boundary data; adaptive timestep control and restart | Experimental |
| **3D steady diffusion / conduction** | Continuous P1 tetrahedra; isotropic or SPD tensor coefficients; material regions, heat sources, mixed boundaries and flux diagnostics | Experimental |
| **3D transient heat** | P1 tetrahedra; implicit time integration, adaptive steps, per-step energy accounting, time-varying boundary data, state checkpoints | Experimental |
| **3D electrothermal FEM** | Stationary DC conduction → Joule heating → thermal diffusion; temperature-dependent sigma(T)/k(T), segregated implicit transient coupling, adaptive step doubling and versioned step-boundary restart | Experimental C++ APIs |
| **Optics reference models** | Normal-incidence multilayer scattering, passive Drude dispersion, planar SPP and prescribed-intensity Kerr phase | Experimental analytical C++ API; not Maxwell FEM |
| **Guided modes and cavity resonances** | 2D scalar FEM for lossless dielectric guides and 3D edge-element FEM for lossless perfectly conducting cavities | Experimental benchmark workflows |
| **3D electrostatics** | Scalar/tensor permittivity, electric potential, field/displacement and energy; electrode-charge and capacitance diagnostics; restricted floating-terminal Schur workflow | Experimental |
| **3D linear elasticity** | Small-strain isotropic P1 tetrahedral solver with fully prescribed nodal displacements, body forces, face tractions, and stress/strain recovery | Experimental C++ API |
| **Mesh infrastructure** | Validated 2D triangle/3D tetrahedron topology, quality metrics, 2D uniform refinement, 3D uniform and marked local refinement, field transfer | Developing |
| **3D error indicators / adaptation** | P1 cell residuals, interior flux jumps and selected natural-boundary residuals; restricted one-cycle solve–estimate–mark–refine–resolve workflow | Experimental |
| **Numerical solvers** | CSR sparse algebra; CG, BiCGSTAB, restarted GMRES; Jacobi and CG-only IC(0); Newton nonlinear solves | Core components |
| **Generalized symmetric eigenproblems** | Bounded dense Cholesky/Jacobi reference solver and sparse Krylov/Rayleigh–Ritz solver for the largest algebraic eigenvalues; mass-normalized vectors and relative residuals | Experimental C++ APIs |
| **Interoperability / output** | First-order Gmsh MSH 2.2/4.1 ASCII import; legacy VTK, ParaView PVD time series; installable CMake SDK | Supported development workflows |

**Important scope boundaries:** Toxal contains experimental dedicated electrothermal coupling, but not a unified general-purpose multiphysics coupling framework. The optional Qt desktop supports native stationary thermal box studies. General CAD, automatic production-grade 3D meshing, qualified fluid/EM workflows and commercial release remain open.

### Physics and numerical documentation

For eigenproblems of the form `Kx = λMx`, `K` must be real symmetric and `M` symmetric positive definite. The [dense API](include/nova/linalg/symmetric_eigen.hpp) targets small reference problems. The [sparse API](include/nova/linalg/sparse_symmetric_eigen.hpp) uses a bounded projection: a small pairwise residual does not certify global eigenvalue ordering when the projection does not span the full space.

See [optics reference models and limitations](docs/OPTICS_FOUNDATION.md).

| Topic | Technical reference |
| --- | --- |
| Steady 3D conduction, materials, boundary groups and verification | [Steady conduction on tagged 3D solids](docs/STEADY_CONDUCTION_3D.md) |
| Transient 3D heat, time integrators and energy diagnostics | [Transient 3D heat](docs/TRANSIENT_HEAT_3D.md) |
| Imported-mesh transient CLI | [Gmsh transient heat](docs/GMSH_TRANSIENT_HEAT_3D.md) |
| 2D/3D temporal adaptation | [Adaptive heat 2D](docs/ADAPTIVE_HEAT_2D.md) · [Adaptive heat 3D](docs/ADAPTIVE_HEAT_3D.md) |
| Electrothermal adaptive stepping and restart | [Adaptive electrothermal integration](docs/ADAPTIVE_TRANSIENT_ELECTROTHERMAL_3D.md) · [Versioned checkpoint](docs/ADAPTIVE_ELECTROTHERMAL_CHECKPOINT_3D.md) |
| Electrostatics, capacitance and floating conductors | [3D electrostatics](docs/ELECTROSTATICS_3D.md) |
| 3D mesh refinement and residual indicators | [Tetrahedral refinement](docs/UNIFORM_TETRA_REFINEMENT_3D.md) · [Residual error indicators](docs/RESIDUAL_ERROR_ESTIMATOR_3D.md) |
| Conventions and analytical verification | [Numerical conventions](docs/NUMERICAL_CONVENTIONS.md) · [3D spatial error norms](docs/VERIFICATION_3D_ERROR_NORMS.md) |

## Reproducible examples

Choose a model below. Run its command from the repository root after building the examples.

### 1. Steady-state heat conduction through a layered 3D wall

The sample mesh has two material regions and tagged exterior surfaces. This run applies fixed temperature, convection, and two thermal conductivities, then exports a separate ParaView-readable VTK file.

~~~bash
./build/nova_gmsh_diffusion_3d \
  examples/gmsh_diffusion_3d/two_layer_wall.msh \
  --material 11 2 --material 22 6 \
  --temperature 101 400 \
  --convection 102 12 300 \
  --balance-report --vtk layered_wall.vtk
~~~

For the **zero-volumetric-source** reference case, the analytical 1D solution gives a **340 K material-interface temperature** and **240 W total heat transfer** through the 1 m² wall. The reference is a verification case, not evidence of accuracy for arbitrary geometries or materials.

Inspect mesh quality without performing a solve:

~~~bash
./build/nova_gmsh_diffusion_3d \
  tests/data/unit_tetrahedron.msh \
  --check-mesh --min-mean-ratio 0.8
~~~

Read the [model conventions, SI units, quality checks and verification criteria](docs/STEADY_CONDUCTION_3D.md).

### 2. Transient heat in a 3D solid

~~~bash
./build/nova_gmsh_transient_heat_3d \
  examples/gmsh_diffusion_3d/two_layer_wall.msh \
  --material 11 2 --material 22 6 \
  --capacity 11 2000000 --capacity 22 3500000 \
  --initial 300 --dt 0.5 --steps 40 --scheme cn \
  --temperature 101 310 --convection 102 12 290 \
  --heat-source 22 120 \
  --vtk-series heated_wall.pvd \
  --energy-csv heated_wall_energy.csv
~~~

Open `heated_wall.pvd` in **ParaView** to visualize temperature over time. The CSV provides per-step discrete energy accounting. Consult the [transient CLI documentation](docs/GMSH_TRANSIENT_HEAT_3D.md) for exact boundary semantics, supported mesh formats and limitations.

### 3. Waveguide and electromagnetic cavity benchmarks

~~~bash
./build/nova_waveguide_modes_2d
./build/nova_maxwell_cavity_sparse_3d
~~~

The [2D scalar waveguide example](examples/waveguide_modes_2d/main.cpp) reports effective index and an eigenpair residual for a lossless dielectric slab. It is not a full-vector waveguide solver. The [3D cavity example](examples/maxwell_cavity_sparse_3d/main.cpp) reports frequencies and residuals for a lossless cavity with perfectly conducting walls. It does not model open or lossy resonators.

### 4. Additional numerical demonstrations

~~~bash
./build/nova_poisson_1d
./build/nova_diffusion_2d
./build/nova_transient_heat_2d
./build/nova_adaptive_heat_2d
./build/nova_nonlinear_diffusion_1d
./build/nova_electrostatics_3d
~~~

The 3D elasticity and selected advanced electrostatic/adaptation workflows are currently exposed through **C++ APIs and test cases**, not dedicated end-user CLI applications.

## C++ SDK integration

Toxal's core can be installed and consumed using CMake package discovery. Existing commands (`nova-run`, `nova-desktop`), the `NOVA` CMake package and `NOVA::Core` target, and `.nova` project files keep their names and formats for compatibility:

~~~bash
cmake --install build --config Release --prefix ./nova-sdk
~~~

In a separate C++20 CMake project:

~~~cmake
find_package(NOVA 0.8 CONFIG REQUIRED)
target_link_libraries(your_target PRIVATE NOVA::Core)
~~~

Configure the consuming project with `CMAKE_PREFIX_PATH` pointing to the installation prefix. The package is **pre-1.0** and has **no guaranteed stable API or ABI**. For full external-consumer compilation and testing instructions, see [SDK installation and verification](docs/SDK_INSTALL.md).

## Verification and quality

Toxal's verification strategy combines multiple forms of evidence rather than treating a passing solver iteration as proof of physical correctness.

- **Analytical reference problems:** affine patches, layered conduction, capacitor fields and elastic displacement/stress cases.
- **Manufactured solutions:** controlled spatial and temporal convergence studies, including L2/H1 error measurements.
- **Conservation diagnostics:** discrete thermal energy budgets, weak-form reactions, flux jumps and selected face-integrated heat reconciliation.
- **Robustness tests:** invalid mesh topology, non-finite inputs, unsupported boundary configurations, incompatible Neumann data and solver breakdowns.
- **Regression automation:** CTest-registered C++ tests, CLI smoke tests and independent Python checks. The [CI workflow](.github/workflows/ci.yml) builds and tests on Windows and Linux and exercises an installed SDK consumer.

Run the currently configured suite with:

~~~bash
ctest --preset default --output-on-failure
~~~

The command reports the results for **your build and environment**. No numerical test pass count, platform matrix or performance benchmark is asserted without a corresponding run or published artifact.

**Interpretation matters:** discrete conservation, algebraic convergence and raw P1 flux recovery do not establish continuum accuracy, mesh independence, experimental agreement or engineering certification. See the [verification plan](docs/VERIFICATION_PLAN.md).

## Architecture and project structure

Toxal separates numerical infrastructure from physics modules and integration boundaries:

~~~text
include/nova/      Public C++ API headers
src/linalg/        Sparse matrices, iterative linear solvers and preconditioners
src/fem/           Meshes, finite elements, assembly, time integration and indicators
src/physics/       Physics-facing interfaces and operators
src/io/            Mesh import, VTK/PVD output and checkpoints
examples/          Standalone numerical demonstrations and sample meshes
tests/             Unit, regression, CLI and package-consumer tests
verification/      Independent analytical and result-checking scripts
docs/              Formulations, assumptions, limitations and development roadmap
cmake/             Build configuration and SDK package infrastructure
~~~

**Present:** an independently built FEM-oriented C++ core, solver library, mesh I/O, physics prototypes and installable SDK.

**Further development:** general geometry/CAD services, material and field registries, coupled native projects, broader physics, advanced postprocessing and automation.

Explore the [architecture design](docs/ARCHITECTURE.md) and [milestone roadmap](docs/ROADMAP.md). Milestones require documented acceptance tests and verification evidence; an implemented prototype alone does not signify product readiness.

## Engineering policies

- Document **units, signs, boundary conditions, assumptions and unsupported cases**.
- Report solver convergence and failures explicitly; do not silently substitute algorithms.
- Keep independently reproducible numerical benchmarks and regression tests.
- Review third-party dependencies for security, maintenance and future commercial licensing.
- Separate **verified implementation**, **experimental research** and **planned product features** in all external claims.

## Licensing and usage

**A public repository does not automatically grant permission to reuse or redistribute its contents.** Toxal's project-wide license and commercial distribution terms have not been finalized. Do not assume open-source or commercial redistribution rights, or redistribute the prototype commercially, without explicit authorization and a completed dependency/license review.

## Disclaimer

Toxal Multiphysics is ongoing experimental software research. It is **not safety-certified, production-qualified or validated for consequential engineering design decisions**. Independently check modeling assumptions, boundary conditions, spatial and temporal convergence, solver diagnostics and applicable standards before using any computed result.

