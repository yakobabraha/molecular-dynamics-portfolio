# Molecular Dynamics Simulation

Bachelor Practical Course at TUM – Scientific Computing: Molecular Dynamics  
**Group A**

This project simulates particle interactions using molecular dynamics methods in C++.

## Dependencies

Make sure the following dependencies are installed before building:

- CMake (>= 3.10)
- C++17 compatible compiler (GCC ≥ 9 recommended for full standard support)
- Xerces-C (`libxerces-c-dev`)

## Build Instructions
To compile the project, run:
```bash
mkdir build # prepare build Folder
cd build
cmake ..
make 
```

## Run Instructions
After building the project, you can run the simulation in src:
```bash
cd src
../build/MolSim <config.xml> 
```
For example:
```bash
cd src
../build/MolSim pipeline-example.xml 
```

You can also run the simulation in benchmarking mode, which disables all VTK output using:
```bash
cd src
../build/MolSim pipeline-example.xml --no-output
```

## XML Input Format
The XML configuration file must follow the MolSimConfig.xsd schema. It includes:

-Simulation parameters: End time, time step, output settings.

-Cuboids: 3D blocks of particles defined by origin, dimensions, spacing, etc.

-Discs (optional): 2D circular regions of particles with thermal motion.

-Domain settings: Domain size, cutoff radius.

-Boundary conditions: Specify per-direction reflective or outflow behavior.

Refer to MolSimConfig.xsd and provided example files under input/ for guidance.

## Documentation (Doxygen)
### Enabling Documentation
The documentation generation is optional and can be controlled via CMake.
```bash
# By default, BUILD_DOCS is enabled. You can explicitly enable it:
cmake -DBUILD_DOCS=ON ..
```
If Doxygen is not installed or if you don't need the documentation:
```bash
cmake -DBUILD_DOCS=OFF ..
```
### Generating Documentation
Once the build files are configured, you can generate the documentation by running the following command in the build directory:
```bash
make doc_doxygen
```
This will generate the documentation in the doxys_documentation/ folder.

## Testing
After building, you can run all our tests using: 
```bash
ctest
```

## Logging
You can control which messages are printed by choosing a log level via:
```bash
cmake -DLOG_LEVEL=TRACE ..
```
TRACE is detailed, you can also choose DEBUG, INFO (default, for benchmarking), WARN, ERROR, CRITICAL and OFF
