# Molecular Dynamics Simulation

A C++17 molecular dynamics simulator for short-range particle interactions, developed in a two-person team for the Scientific Computing bachelor practical course at TUM. 

## Key features

- **3D linked-cell algorithm:** partitions the simulation domain into cells, visits unique neighboring pairs and applies a distance cutoff to avoid unnecessary interactions.
- **Force models:** Lennard-Jones, smoothed Lennard-Jones, uniform gravity and harmonic membrane bonds.
- **Boundary conditions:** outflow, reflective ghost particles and periodic boundaries, including edge and corner images.
- **OpenMP parallelization:** thread-local force accumulation and cell-level locking; a serial strategy provides a reference implementation.
- **Simulation workflow:** velocity-Verlet integration, velocity-scaling thermostat, XML input, VTK visualization and restart checkpoints for Lennard-Jones simulations.
- **Automated verification:** GoogleTest unit tests and CLI integration tests, with a GitHub Actions CI workflow.

## Architecture

```mermaid
flowchart TD
    XML[XML configuration] --> Parser[Configuration and particle generation]
    Parser --> Container[3D linked-cell container]
    Container --> Step[Simulation time step]
    Step --> Position[Update positions and boundaries]
    Position --> Forces[Compute pair forces]
    Forces --> Velocity[Update velocities and thermostat]
    Velocity --> Step
    Velocity --> Writer[VTK / checkpoint output]
```

The linked-cell grid limits candidate interactions to the current cell and 13 forward neighbors in three dimensions. At fixed particle density and cutoff radius, this avoids the quadratic all-pairs search used by the direct-sum reference. The OpenMP buffer strategy accumulates forces per thread and reduces them after the parallel loop; the locking strategy protects shared cell updates.

## Performance evaluation

Use the same input, compiler settings and hardware for every thread count. Disable visualization and checkpoint output to measure simulation runtime rather than file I/O. The executable currently selects thread-local force buffers when OpenMP is available and the serial strategy otherwise. The cell-lock implementation is available in the linked-cell container and is exercised by the tests.

On an OpenMP-enabled Linux build, run from `src/`:

```bash
for threads in 1 2 4 8 16; do
  echo "Threads: $threads"
  OMP_NUM_THREADS=$threads OMP_DYNAMIC=FALSE ../build/MolSim contest_parallel.xml --no-output
done
```

Repeat runs and report the median simulation runtime, molecule updates per second and speedup relative to the one-thread baseline. Results depend on input size, compiler, processor and the chosen parallel strategy. The checked-in benchmark configuration uses two 50 x 20 x 50 particle cuboids.

## Quick start

Install a C++17 compiler, CMake 3.16 or later, Git, and Xerces-C. CMake downloads the pinned spdlog and GoogleTest dependencies on the first configure. OpenMP 3.0 or later enables parallel force calculation. The simulator runs serially when a compatible OpenMP toolchain is unavailable.

### Linux

On Ubuntu, install the dependencies with `sudo apt install build-essential cmake git libxerces-c-dev`. Then run these commands from the repository root.

```bash
cmake -S . -B build -DBUILD_DOCS=OFF
cmake --build build --parallel
(cd build && ctest --output-on-failure)
(cd src && OMP_NUM_THREADS=2 ../build/MolSim pipeline-example.xml)
```

### Windows

Install the Visual Studio C++ toolchain and a matching Xerces-C build. If CMake cannot locate Xerces-C, pass `-DXercesC_INCLUDE_DIR` and `-DXercesC_LIBRARY_RELEASE` with the paths to its include directory and release library. For a shared build of Xerces-C, add the directory containing its DLL to `PATH`.

Run these commands from the repository root in PowerShell. Use the CMake generator for your installed Visual Studio version. This example uses Visual Studio 2019.

```powershell
cmake -S . -B build -G 'Visual Studio 16 2019' -A x64 -DBUILD_DOCS=OFF
cmake --build build --config Release --parallel
Push-Location build
ctest -C Release --output-on-failure
Pop-Location
Push-Location src
..\build\Release\MolSim.exe pipeline-example.xml
Pop-Location
```

Open the resulting `src/MD_vtk_*.vtu` series in ParaView to view the particles. Run from `src/` so Xerces can find the XML schema.

For a benchmark without visualization or checkpoints, append `--no-output` to the run command or set `<NoOutput>true</NoOutput>` in the input.

Lennard-Jones runs write a restart XML every 10,000 steps when output is enabled. Run MolSim with that XML to resume from its saved time. Membrane runs currently write VTK frames only.

## XML Input Format
XML configurations follow `src/MolSimConfig.xsd`. See `src/pipeline-example.xml` for a 3D example with two cuboids and periodic boundaries.

- Simulation parameters include the end time, time step, thermostat, and output settings.
- Initial conditions can define cuboids, discs, or individual particles.
- The domain specifies its size, the interaction cutoff, and the condition for each of its six faces. In older planar inputs, omitted front and back faces default to outflow.

The checked-in configuration bindings can be regenerated with CodeSynthesis XSD 4.2.0. Use C++11 mode to match the VTK bindings.

```bash
xsd cxx-tree --std c++11 --generate-serialization \
  --namespace-map http://tum.de/molsim=molsim --output-dir src src/MolSimConfig.xsd
```

## Documentation (Doxygen)
### Enabling Documentation
The documentation generation is optional and can be controlled via CMake.
```bash
# By default, BUILD_DOCS is enabled. You can explicitly enable it:
cmake -S . -B build -DBUILD_DOCS=ON
```
If Doxygen is not installed or if you don't need the documentation:
```bash
cmake -S . -B build -DBUILD_DOCS=OFF
```
### Generating Documentation
Once the build files are configured, you can generate the documentation by running:
```bash
cmake --build build --target doc_doxygen
```
This will generate the documentation in the doxys_documentation/ folder.

## Logging
You can control which messages are printed by choosing a log level via:
```bash
cmake -S . -B build -DLOG_LEVEL=TRACE
```
TRACE is detailed, you can also choose DEBUG, INFO (default, for benchmarking), WARN, ERROR, CRITICAL and OFF
