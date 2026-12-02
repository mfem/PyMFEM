[![badge](https://raw.githubusercontent.com/mfem/PyMFEM/main/examples/jupyter/.assets/ex1.svg)](https://colab.research.google.com/github/mfem/pymfem/blob/main/examples/jupyter/ex1.ipynb)
[![badge](https://raw.githubusercontent.com/mfem/PyMFEM/main/examples/jupyter/.assets/ex9.svg)](https://colab.research.google.com/github/mfem/pymfem/blob/main/examples/jupyter/ex9.ipynb)

#  MFEM + PyMFEM (FEM library)

This repository provides Python binding for MFEM. MFEM is a high performance parallel finite element method (FEM) library (http://mfem.org/).

Installer (setup.py) builds both MFEM and binding together.
Binary package install is supported for Linux (x86) and MacOSX (Apple Silicon)
By default, "pip install mfem" downloads and builds the serial version of MFEM and PyMFEM.
Additionally, the installer supports building MFEM with specific options together with other external libraries, including MPI version.

## Install
### Using pip (Serial MFEM)
```shell
pip install mfem

```

### Using pip (MPICH parallel MFEM with GSLIB/HYPRE/METIS)
Parallel version of binary is also available for Linux x86_64 and AppleSilicon. This binary release
rely on the mpich PyPI package and mpi4py for the MPI functionality.

```shell
pip install "mfem[mpich]"
pip install --upgrade "mfem[mpich]"
```

### Build with additional features (MPI, GPU, GPU-Hypre, GSLIB, SuiteSparse, libCEED, LAPACK)

The setup script accept various options. Download the package manually and run the script. Examples below downloads and build parallel version of MFEM library (linked with Metis and Hypre) and installs under <prefix>/mfem. See [INSTALL](https://github.com/mfem/PyMFEM/blob/main/INSTALL.md) for various other options

#### Download source and build
```shell
$ git clone https://github.com/mfem/PyMFEM.git
$ cd PyMFEM

# Build it from local source with MPI
$ pip install ./ -C"with-parallel=Yes" --verbose
```

#### Cleaning
```shell
$ rm -rf build    # clean build directory
$ rm -rf external # clean external dependencies + wrapper code
$ git clean -f    # clean files under mfem/_ser and mfem/_par
```
#### Run test
```shell
cd test
python run_examples.py -serial
```

## Usage
This example (modified from `ex1.cpp`) solves the Poisson equation,
$$\nabla \cdot (\alpha \nabla u) = f$$
in a square and plots the result using matplotlib.
Use the badge above to open this in Colab.

```python
import mfem.ser as mfem

# Create a square mesh
mesh = mfem.Mesh(10, 10, "TRIANGLE")

# Define the finite element function space
fec = mfem.H1_FECollection(1, mesh.Dimension())   # H1 order=1
fespace = mfem.FiniteElementSpace(mesh, fec)

# Define the essential dofs
ess_tdof_list = mfem.intArray()
ess_bdr = mfem.intArray([1]*mesh.bdr_attributes.Size())
fespace.GetEssentialTrueDofs(ess_bdr, ess_tdof_list)

# Define constants for alpha (diffusion coefficient) and f (RHS)
alpha = mfem.ConstantCoefficient(1.0)
rhs = mfem.ConstantCoefficient(1.0)

"""
Note
-----
In order to represent a variable diffusion coefficient, you
must use a numba-JIT compiled function. For example:

>>> @mfem.jit.scalar
>>> def alpha(x):
>>>     return x+1.0
"""

# Define the bilinear and linear operators
a = mfem.BilinearForm(fespace)
a.AddDomainIntegrator(mfem.DiffusionIntegrator(alpha))
a.Assemble()
b = mfem.LinearForm(fespace)
b.AddDomainIntegrator(mfem.DomainLFIntegrator(rhs))
b.Assemble()

# Initialize a gridfunction to store the solution vector
x = mfem.GridFunction(fespace)
x.Assign(0.0)

# Form the linear system of equations (AX=B)
A = mfem.OperatorPtr()
B = mfem.Vector()
X = mfem.Vector()
a.FormLinearSystem(ess_tdof_list, x, b, A, X, B)
print("Size of linear system: " + str(A.Height()))

# Solve the linear system using PCG and store the solution in x
AA = mfem.OperatorHandle2SparseMatrix(A)
M = mfem.GSSmoother(AA)
mfem.PCG(AA, M, B, X, 1, 200, 1e-12, 0.0)
a.RecoverFEMSolution(X, b, x)

# Extract vertices and solution as numpy arrays
verts = mesh.GetVertexArray()
sol = x.GetDataArray()

# Plot the solution using matplotlib
import matplotlib.pyplot as plt
import matplotlib.tri as tri

triang = tri.Triangulation(verts[:,0], verts[:,1])

fig, ax = plt.subplots()
ax.set_aspect('equal')
tpc = ax.tripcolor(triang, sol, shading='gouraud')
fig.colorbar(tpc)
plt.show()
```
![](https://raw.githubusercontent.com/mfem/PyMFEM/main/docs/example_image.png)


## License

PyMFEM is licensed under the BSD 3-Clause license. All new contributions
must be made under this license. See [LICENSE](https://github.com/mfem/PyMFEM/blob/main/LICENSE) for details.

Binary distributions include the licenses and notices for bundled libraries:
[MFEM](https://github.com/mfem/PyMFEM/blob/main/Licenses/MFEM.txt) and, for parallel distributions,
[HYPRE](https://github.com/mfem/PyMFEM/blob/main/Licenses/HYPRE.txt), [METIS](https://github.com/mfem/PyMFEM/blob/main/Licenses/METIS.txt), and
[GSLIB](https://github.com/mfem/PyMFEM/blob/main/Licenses/GSLIB.txt). These libraries retain their respective licenses.

For more information about external libraries, see:

* MFEM: https://mfem.org/
* HYPRE: https://computing.llnl.gov/projects/hypre-scalable-linear-solvers-multigrid-methods
* METIS: http://glaros.dtc.umn.edu/gkhome/metis/metis/overview
* libCEED: https://github.com/CEED/libCEED
* GSLIB: https://github.com/Nek5000/gslib
