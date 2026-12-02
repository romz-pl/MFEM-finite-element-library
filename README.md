# MFEM: A Finite Element Library

[MFEM](https://mfem.org/) is an open-source C++ library for finite element discretizations, developed mainly at Lawrence Livermore National Laboratory (LLNL). It is released under the BSD-3-Clause license. Its name stands for "Modular Finite Element Methods." The library is designed for high-order methods, scalable parallel computing, and, more recently, GPU-accelerated computation on exascale-class machines. It is used both as a research platform for new discretization methods and as the foundation for production simulation codes in electromagnetics, fluid dynamics, solid mechanics, and related fields.

[MFEM on GitHub](https://github.com/mfem/mfem)

## Design Philosophy

MFEM is built around modularity. Mesh handling, finite element spaces, bilinear and linear forms, coefficients, integrators, linear algebra, and solvers are separate components that can be combined in flexible ways. Users generally write code at the level of the weak form of a PDE, specifying which integrators make up the bilinear and linear forms, rather than writing element-level loops by hand. The library handles quadrature, element assembly, degree-of-freedom numbering, constraint handling, and solver setup.

The library also emphasizes the separation of discretization from solution algorithms. Operators are represented through an abstract interface, which allows matrix-free methods, partial assembly, and custom preconditioners to coexist with traditional assembled sparse matrices.

## Supported Discretizations

MFEM supports a wide range of finite element families:

- **Continuous (H1) elements** of arbitrary polynomial order, including Lagrange-type bases on the standard reference elements.
- **Vector-valued H(curl) and H(div) elements**, such as Nédélec and Raviart–Thomas spaces, which are essential for electromagnetics and mixed formulations of flow in porous media.
- **Discontinuous Galerkin (L2) spaces** for DG methods and for representing fields with discontinuities.
- **Bernstein and other specialized bases**, along with alternative node distributions such as Gauss–Lobatto points, which improve conditioning at high order.
- **Mixed and hybridized formulations**, including static condensation, which eliminates interior degrees of freedom to reduce the size of the global system.

High-order discretization is one of MFEM's major strengths. Using higher polynomial degrees on relatively coarse meshes often yields much better accuracy per degree of freedom for smooth solutions, and MFEM's kernels are tuned to make this practical.

## Meshes and Mesh Refinement

MFEM supports conforming meshes built from triangles, quadrilaterals, tetrahedra, hexahedra, and prisms. It also supports non-conforming meshes with hanging nodes, which allow local adaptive refinement without propagating refinement through the whole domain. Adaptive mesh refinement (AMR) is supported in both h-refinement (subdividing elements) and p-refinement (increasing polynomial order), and combinations of the two are possible.

Other mesh capabilities include:

- Reading and writing common formats, including Gmsh, Netgen, VTK, and Exodus. Some mesh generators and pre-processing tools can export directly to these formats.
- NURBS meshes and isogeometric analysis support, which allow geometry defined by splines to be used directly in the discretization.
- Periodic meshes and mesh transformations.
- Parallel mesh partitioning, typically through METIS, with the partitioned mesh represented in the `ParMesh` class.

## Linear Algebra and Solvers

MFEM has its own sparse and dense matrix classes, including a CSR-based sparse matrix and block operator structures for multi-physics systems. For parallel computing, it integrates tightly with hypre, providing `HypreParMatrix` and interfaces to hypre's algebraic multigrid preconditioners (BoomerAMG and AMS, the latter specialized for H(curl) problems). The library also provides interfaces to PETSc, SuiteSparse, SuperLU, and STRUMPACK for direct and hybrid solvers.

On the solver side, MFEM includes conjugate gradient, GMRES, MINRES, and LOBPCG for eigenvalue problems, along with Newton-type solvers for nonlinear problems. Essential boundary conditions are handled through explicit lists of constrained degrees of freedom, and the library offers a range of smoothers and preconditioners that can be combined with these Krylov methods.

## Parallel Computing

Parallelism is handled with MPI. The parallel classes (`ParMesh`, `ParFiniteElementSpace`, `ParBilinearForm`, `ParGridFunction`) mirror their serial counterparts, so code can often be written once and adapted with modest changes. Ghost layers and degree-of-freedom ownership are managed internally. MFEM has been run at very large scale on leadership-class supercomputers, which is a central reason for its architecture.

## GPU and Accelerator Support

A major development direction in recent years has been performance on GPUs and other accelerators. MFEM supports CUDA, HIP (for AMD GPUs), and OpenMP target offload. Its memory model can keep data resident on the device and move it only when necessary, and it can use the Umpire memory manager for pool allocation. RAJA is available as an abstraction layer for portable kernel execution.

A key technique here is **partial assembly**, in which the global matrix is never formed explicitly. Instead, the action of the operator is computed element by element using precomputed quadrature data. This reduces memory traffic and suits GPU architectures well. MFEM also integrates with **libCEED**, a library developed in the CEED (Center for Efficient Exascale Discretizations) project, which provides optimized and portable kernels for high-order operator evaluation.

## Time Integration

MFEM includes a collection of ODE and time-stepping solvers, which can be applied to semi-discrete systems produced by spatial discretization. These include explicit Runge–Kutta methods, implicit and singly diagonally implicit Runge–Kutta methods, and generalized-alpha methods for second-order systems. Users typically define a `TimeDependentOperator` that describes the right-hand side and, if needed, its Jacobian, and then select an integrator that matches the stiffness and accuracy requirements of the problem.

## Software Architecture

Several core classes form the backbone of a typical MFEM program:

- **`Mesh`** and **`ParMesh`** store the geometric and topological data.
- **`FiniteElementCollection`** (for example, `H1_FECollection`, `ND_FECollection`, `RT_FECollection`) defines a family of basis functions.
- **`FiniteElementSpace`** combines a mesh with a collection and manages degrees of freedom.
- **`Coefficient`** objects (constant, function-based, or grid-function-based) supply material properties and source terms.
- **`BilinearForm`** and **`LinearForm`** accumulate integrators such as `DiffusionIntegrator`, `MassIntegrator`, or `DomainLFIntegrator`.
- **`GridFunction`** represents discrete solutions and can be interpolated, projected, or exported for visualization.
- **`Operator`**, **`Solver`**, and their derived classes provide the abstract interfaces for linear and nonlinear algebra.

A minimal serial Poisson solve, adapted from the library's introductory example, illustrates the workflow:

```cpp
Mesh mesh("star.mesh");
H1_FECollection fec(order, mesh.Dimension());
FiniteElementSpace fespace(&mesh, &fec);

Array<int> ess_tdof_list;
Array<int> ess_bdr(mesh.bdr_attributes.Max());
ess_bdr = 1;
fespace.GetEssentialTrueDofs(ess_bdr, ess_tdof_list);

LinearForm b(&fespace);
ConstantCoefficient one(1.0);
b.AddDomainIntegrator(new DomainLFIntegrator(one));
b.Assemble();

GridFunction x(&fespace);
x = 0.0;

BilinearForm a(&fespace);
a.AddDomainIntegrator(new DiffusionIntegrator(one));
a.Assemble();

OperatorPtr A;
Vector B, X;
a.FormLinearSystem(ess_tdof_list, x, b, A, X, B);
// Solve A X = B with PCG and a Gauss-Seidel smoother, then recover x
```

The same pattern extends to vector problems, nonlinear problems, and multi-physics systems by changing the spaces, forms, and integrators.

## Visualization and Output

MFEM writes solutions in VTK and VTU formats, which can be read by ParaView and VisIt. It also provides GLVis, a lightweight visualization tool developed alongside the library, which can display meshes and grid functions interactively and can connect to running simulations. Output of parallel data is handled through partitioned files and a collection mechanism that keeps time series organized.

## Example Problems and Miniapps

The distribution includes a large set of numbered examples (`ex1`, `ex2`, and so on) that demonstrate basic and advanced features, including serial and parallel versions of the same problems. Beyond these, MFEM has a set of **miniapps**, which are more complete applications covering electromagnetics, diffusion, elasticity, incompressible flow, and other physics. Several of the larger LLNL and CEED-related codes, such as Laghos (Lagrangian hydrodynamics) and Remhos (high-order remap for transport), are built on MFEM and serve as performance benchmarks for exascale hardware.

## Building and Installation

MFEM can be built with GNU Make or CMake. Its dependencies are optional, and the library can be compiled with only its core functionality or with hypre, METIS, PETSc, SUNDIALS, and other packages enabled as needed. Installation is also available through package managers such as Spack, which handles the dependency tree for parallel and GPU builds. The source is hosted on GitHub, and the project maintains user documentation, a reference manual, and a mailing list.

## Context and Comparison

MFEM is one of several major finite element frameworks. It is often compared with deal.II, which emphasizes adaptive methods and a broad feature set in C++; libMesh, which is widely used in engineering and multi-physics applications; FEniCS and DOLFINx, which use a high-level symbolic language in Python; Firedrake, which also targets automated code generation; and Nektar++, which focuses on spectral and hp-element methods. MFEM's particular strengths are its high-order and matrix-free capabilities, its scalability on large parallel systems, and its growing GPU support, which make it especially suitable for large-scale simulations on modern HPC hardware.

## Summary

MFEM is a comprehensive, modular, high-performance finite element library. It supports a broad range of element families and high polynomial orders, nonconforming adaptive refinement, large-scale MPI parallelism, and GPU acceleration through partial assembly and portable kernel frameworks. Its open-source nature, BSD license, and active development community make it a practical choice for both research prototypes and production-scale scientific software. For up-to-date version details, supported platforms, and the latest feature additions, the official documentation and the GitHub repository are the best references, since development is ongoing.
