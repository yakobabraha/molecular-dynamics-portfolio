# Molecular Dynamics Simulation

Bachelor Practical Course at TUM – Scientific Computing: Molecular Dynamics  
**Group A**

This project simulates particle interactions using molecular dynamics methods in C++.

## Dependencies

Make sure the following dependencies are installed before building:

- CMake (>= 3.10)
- C++17 compatible compiler (e.g. g++ >= 7)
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
./MolSim <input>
```
For example:
```bash
./MolSim ../input/eingabe-sonne.txt
```