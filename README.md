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
After building the project, you can run the simulation using:
```bash
./MolSim <inputfile> end_time delta_t
```
For example:
```bash
./MolSim ../input/eingabe-sonne.txt 1000 0.014
```
The input file needs to have the following format:
```bash
x y z N1 N2 N3 h m vx vy vz thermalVel
```
You can also run the simulation in benchmarking mode, which disables all VTK output and Logging using:
```bash
./MolSim <inputfile> end_time delta_t --no-output
```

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