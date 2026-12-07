# Molecular Dynamics Simulation

Bachelor Practical Course at TUM – Scientific Computing: Molecular Dynamics  
**Group A**

This project simulates particle interactions using molecular dynamics methods in C++.

## Quick start on Ubuntu

Install a C++17 compiler, CMake 3.16 or later, Git, and Xerces-C. CMake downloads the pinned spdlog and GoogleTest dependencies on the first configure. OpenMP 3.0 or later enables parallel force calculation.

```bash
sudo apt install build-essential cmake git libxerces-c-dev
cmake -S . -B build -DBUILD_DOCS=OFF
cmake --build build --parallel
(cd build && ctest --output-on-failure)
(cd src && OMP_NUM_THREADS=2 ../build/MolSim pipeline-example.xml)
```

Open the resulting `src/MD_vtk_*.vtu` series in ParaView to view the particles. Run from `src/` so Xerces can find the XML schema.

For a benchmark without visualization or checkpoints, pass `--no-output` or set `<NoOutput>true</NoOutput>` in the input.

```bash
(cd src && OMP_NUM_THREADS=2 ../build/MolSim pipeline-example.xml --no-output)
```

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
