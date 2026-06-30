# OpenParEM → Pure MFEM Mapping Guide (Serial Version)

This file is intended for RAG.  
Its goal is to help quickly understand how to rewrite any example from OpenParEM using **pure MFEM core** (serial/non-MPI version).

**OpenParEM** is a high-level wrapper over MFEM. Everything it does can be implemented directly with standard MFEM classes.

## 1. Main Class and Concept Mapping (Serial)

| OpenParEM Concept / Class               | Pure MFEM Equivalent (Serial)                     | Notes |
|-----------------------------------------|---------------------------------------------------|-------|
| `OpenParEMCommon::Mesh` / `Mesh`        | `mfem::Mesh`                                      | Main mesh object |
| `OpenParEMCommon::Field`                | `mfem::GridFunction`                              | Solution field |
| `OpenParEM3D::Solver` / `Solver`        | `mfem::BilinearForm` + `CGSolver` / `GMRES`       | Main solver |
| `Port` / `WavePort`                     | `mfem::Array<int>` + `mfem::LinearForm`           | Port excitation |
| `SParameters`                           | Manual calculation via surface integrals          | Post-processing |
| `OpenParEMCommon::Material`             | `mfem::Coefficient` (Permeability, Permittivity)  | ε and μ coefficients |
| `Builder` / `ProblemBuilder`            | Manual form assembly (`AddDomainIntegrator`)      | Replaced by simple code |

## 2. Main Integrators

| What OpenParEM Does                     | Pure MFEM Integrator (Serial)                     |
|-----------------------------------------|---------------------------------------------------|
| Curl-curl term                          | `mfem::CurlCurlIntegrator`                        |
| Mass term (ε)                           | `mfem::VectorFEMassIntegrator`                    |
| PML / absorbing boundaries              | `mfem::ComplexPML` or custom integrator           |
| Port excitation                         | `mfem::VectorFEDomainLFIntegrator` + `LinearForm` |

## 3. Typical Mapping by Solution Stages (Serial Version)

### Mesh
```cpp
// OpenParEM
auto mesh = OpenParEMCommon::Mesh(filename);

// Pure MFEM (serial)
Mesh mesh("model.msh");

// Finite Element Space (H(curl))
auto fec = std::make_unique<ND_FECollection>(order, dim);
FiniteElementSpace fespace(&mesh, fec.get());

// Boundary Conditions & Ports
Array<int> ess_bdr(mesh.bdr_attributes.Max());
ess_bdr = 1;                    // PEC boundaries
Array<int> ess_tdof_list;
fespace.GetEssentialTrueDofs(ess_bdr, ess_tdof_list);

// System Assembly
BilinearForm a(&fespace);
a.AddDomainIntegrator(new CurlCurlIntegrator);
a.AddDomainIntegrator(new VectorFEMassIntegrator(epsilon));
a.Assemble();

// Solver (serial)
CGSolver cg; // (but we can use GMRES instead of CGSolver)
cg.SetRelTol(1e-12);
cg.SetMaxIter(1000);
cg.SetPrintLevel(1);
cg.Mult(B, X);

// Recover Solution
GridFunction u(&fespace);
a.RecoverFEMSolution(X, B, u);
```

### How to Calculate S-Parameters
OpenParEM does this automatically. In pure MFEM:
- Solve the problem for each port in turn.
- Calculate the integrals over the port surfaces manually.

### Tutorial Correspondence
- tutorials/wr90/          → Classic WR90 waveguide (TE10 mode)
- tutorials/coaxial/       → Coaxial transmission line
- tutorials/microstrip/    → Microstrip line
- regression/              → Validation test cases

### Recommendation When Porting
1. Open the corresponding .tex file from openparem-docs/ to understand the physics.
2. Look at the implementation in openparem-code/.
3. Rewrite using the serial mapping above.
4. Strictly follow the coding style rules from 01-coding-style.md.