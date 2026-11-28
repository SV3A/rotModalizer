# rotModalizer

C++ code for performing modal analysis on a simple (finite element) rotorsystem.

The shaft is modelled with beam elements that include rotary inertia and
gyroscopic effects, with 4 degrees of freedom per node (two translations and
two rotations). Discs and bearings can be mounted at the nodes. Natural
frequencies and complex mode shapes are obtained by solving the generalized
eigenvalue problem of the state-space system with Eigen.

![Mode shape viewer](docs/modeViewer.gif)

## Requirements

- A C++11 compiler
- [Eigen 3.4](https://eigen.tuxfamily.org), either copied to `src/Eigen` or
  installed system-wide

## Build and run

```sh
make
./bin              # writes results to modes.json
./bin out.json     # or to a file of your choice
```

The natural frequencies are printed to the terminal, and the geometry and
mode shapes are written to the JSON file.

Build options:

| Option             | Effect                              |
| ------------------ | ----------------------------------- |
| `DEBUG=1`          | Debug build with `-g -Wall`         |
| `GCC=1`            | Compile with g++ instead of clang++ |
| `EIGEN_DIR=<path>` | Use Eigen headers from `<path>`     |

`make clean` removes the object files.

## Defining a rotor

The model is defined in `src/main.cc`. All quantities are in SI units.

```cpp
// Shaft sections, one column each: length, outer radius, inner radius,
// number of elements
Eigen::MatrixXd m(4, 1); m << 1.0, 0.0125, 0.0, 4;

Mesh mesh(m);
mesh.setDensity(2770.0);   // [kg/m^3]
mesh.setEmod(69.0e9);      // [Pa]

ModalAnalysis analysis(0.0, mesh.elements);   // spin speed [rad/s]

// Bearing: 4x4 stiffness matrix for (x, y, theta_x, theta_y)
Eigen::Matrix4d k = Eigen::Matrix4d::Zero();
k(0, 0) = k(1, 1) = 10e9;  // [N/m]
Bearing bearing(k);

// Disc: mass [kg], diametral and polar moment of inertia [kg m^2]
Disc disc(1.0, 0.5, 0.5);

// Nodes are numbered from 1
analysis.addNodeComponent(1, bearing);
analysis.addNodeComponent(4, bearing);
analysis.addNodeComponent(2, disc);

analysis.solve();
analysis.exportModes("modes.json", 8);   // first 8 modes
```

Add more columns to the mesh matrix to model a stepped shaft.

## Visualization

Open `modeViewer.html` in a browser and load the exported `modes.json`,
either with the "Open results file" button or by dropping the file onto the
page. The viewer shows:

- a drawing of the rotor with node numbers, discs and bearings
- tables of shaft elements, node components and eigenvalues
- the selected mode shape along the shaft, in x and y, with amplitude envelope
- an animated 3D view of the whirl motion with nodal orbits

Modes are classified as forward, backward or planar whirl. The viewer is a
single HTML file with no dependencies.
