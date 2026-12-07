# Molecular Dynamics Simulation

Bachelor Practical Course at TUM – Scientific Computing: Molecular Dynamics  
**Group A**

This project simulates particle interactions using molecular dynamics methods in C++.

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
