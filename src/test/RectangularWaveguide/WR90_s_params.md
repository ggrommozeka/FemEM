# S-Parameter Calculation for Rectangular Waveguide (WR-90)

**Frequency-domain FEM with the total-field formulation**

---

## Chapter 1: Vector Wave Equation Formulation

### 1.1 Governing Equations

The time-harmonic Maxwell equations with $e^{+j\omega t}$ convention:

$$
\nabla \times \mathbf{E} = -j\omega\mu_0\mu_r\mathbf{H},
\qquad
\nabla \times \mathbf{H} = j\omega\varepsilon_0\varepsilon_r\mathbf{E}.
$$

Eliminating $\mathbf{H}$ gives:

$$
\nabla \times \left( \frac{1}{\mu_r} \nabla \times \mathbf{E} \right)
- k_0^2 \varepsilon_r \mathbf{E} = \mathbf{0},
\qquad
k_0 = \omega\sqrt{\mu_0\varepsilon_0}.
$$

For the WR-90 waveguide ($a = 22.86$ mm, $b = 10.16$ mm, $L = 40$ mm, air-filled): $\mu_r = 1$, $\varepsilon_r = 1$.

### 1.2 Weak Form (Sesquilinear Form)

Multiply by $\mathbf{v} \in H(\text{curl}, \Omega)$ and integrate by parts:

$$
\int_\Omega \frac{1}{\mu_r} (\nabla \times \mathbf{v}) \cdot
(\nabla \times \mathbf{E}) \, d\Omega
- k_0^2 \varepsilon_r \int_\Omega \mathbf{v} \cdot \mathbf{E} \, d\Omega
= -\oint_{\partial\Omega} \mathbf{v} \cdot
(\mathbf{n} \times \nabla \times \mathbf{E}) \, dS.
$$

In MFEM, this is a `ParSesquilinearForm` with the `HERMITIAN` convention.
The complex operator $\underline{A} = A_r + j A_i$ acts as:

$$
\begin{pmatrix}
y_r \\ y_i
\end{pmatrix}
=
\begin{pmatrix}
A_r & -A_i \\
A_i &  A_r
\end{pmatrix}
\begin{pmatrix}
x_r \\ x_i
\end{pmatrix}.
$$

### 1.3 Finite Element Discretisation

Nédélec (curl-conforming) basis functions $\mathbf{w}_j$ of order $p$:

$$
\mathbf{E} = \sum_j \mathbf{w}_j \, e_j,
\qquad
e_j \in \mathbb{C}.
$$

The discretised weak form becomes $\underline{A} \, \underline{e} = \underline{b}$.

---

## Chapter 2: Boundary Conditions

### 2.1 Perfect Electric Conductor (PEC) Walls

$$
\mathbf{n} \times \mathbf{E} = \mathbf{0}
\quad \Rightarrow \quad
\mathbf{E}_{\text{tot}} = \mathbf{0} \;\; \text{on } \Gamma_{\text{walls}}.
$$

Imposed as essential (Dirichlet) BC via `FormLinearSystem`.

### 2.2 Driving Port (Essential BC Excitation)

The total field equals the incident TE$_{10}$ mode:

$$
\mathbf{E}_{\text{tot}} = \mathbf{E}_{\text{inc}} \quad \text{on }
\Gamma_{\text{drive}}.
$$

This matches the OpenParEM approach: the 2D mode solution is imposed directly
on the port DOFs (`Mode::fillX`). No volumetric RHS is needed.

### 2.3 Absorbing Boundary Condition (ABC) at the Non-Driving Port

First-order ABC:

$$
\mathbf{n} \times (\nabla \times \mathbf{E}) =
\gamma \, (\mathbf{n} \times \mathbf{E}) \times \mathbf{n}
\quad \text{on } \Gamma_{\text{ABC}}.
$$

The TE$_{10}$ propagation constant:

$$
\gamma = j\beta \; (k_0 > k_c),\qquad
\gamma = \alpha \; (k_0 < k_c),
$$

$$
k_c^2 = \left(\frac{\pi}{a}\right)^2,\qquad
\beta = \sqrt{k_0^2 - k_c^2},\qquad
\alpha = \sqrt{k_c^2 - k_0^2}.
$$

**Derivation.** For $\mathbf{E} = \mathbf{E}_0 e^{-j\beta z}$ at port~2
($\mathbf{n} = +\hat{z}$):

$$
\mathbf{n} \times \nabla \times \mathbf{E}
= \hat{z} \times (-j\beta \hat{z} \times \mathbf{E})
= j\beta \, (\mathbf{n} \times \mathbf{E}) \times \mathbf{n}
= \gamma \, (\mathbf{n} \times \mathbf{E}) \times \mathbf{n}.
$$

The ABC is reflectionless for TE$_{10}$.

**Weak form of the ABC.** Substituting into the boundary integral:

$$
\int_{\Gamma_{\text{ABC}}} \mathbf{v} \cdot
(\mathbf{n} \times \nabla \times \mathbf{E}) \, dS
= \gamma \int_{\Gamma_{\text{ABC}}}
\mathbf{v} \cdot \big((\mathbf{n} \times \mathbf{E}) \times \mathbf{n}\big) \, dS.
$$

For Nédélec functions on a surface, $\mathbf{v}$ and $\mathbf{E}$ are
tangential ($\mathbf{v} \cdot \mathbf{n} = 0$), so
$(\mathbf{n} \times \mathbf{E}) \times \mathbf{n} = \mathbf{E}$ and:

$$
\gamma \int_{\Gamma_{\text{ABC}}} \mathbf{v} \cdot \mathbf{E} \, dS.
$$

Green's identity puts a minus in front of that boundary integral, so the
sesquilinear form (moved entirely to the left-hand side) contains $+\gamma$
times the boundary mass. For $\gamma = j\beta$ the imaginary block is

$$
A_i = \beta \int_{\Gamma_{\text{ABC}}} \mathbf{v} \cdot \mathbf{E} \, dS.
$$

The opposite sign is the incoming sheet $e^{+j\beta z}$ (or $e^{+\alpha z}$
below cutoff). `|S|` is then not passive.

**Note on generality.** OpenParEM uses a more general 2D ABC~\footnote{
$\iint \hat{n} \times (\mu_r^{-1} \nabla \times \bar{E}) \cdot \bar{T} \, dS
= \iint \gamma^{-1} (\nabla_t \times \nabla_t \times \bar{E}_t -
k_0^2 \epsilon_{cr} \mu_r \bar{E}_t) \cdot \bar{T} \, dS$}
with both `CurlCurlIntegrator` and `VectorFEMassIntegrator` (coefficient
$1/\gamma$). For single-mode TE$_{10}$ operation with evanescent modes fully
decayed, the simple mass-type ABC is sufficient. At 10 GHz, $|S_{11}| = 0$ and
$|S_{21}| = 0.999978$ confirm this.

Below cutoff ($k_0 < k_c$), $\gamma = +\alpha$ (real). Setting $\beta = 0$
would drop the ABC and leave a driven cavity; the outgoing sheet is the
decaying exponential $e^{-\alpha z}$, not the growing one.

---

## Chapter 3: 2D Port Mode Analysis

### 3.1 Eigenvalue Problem on the Port Cross-Section

The transverse field $\mathbf{E}_t$ satisfies the 2D curl-curl eigenproblem:

$$
\nabla_t \times (\nabla_t \times \mathbf{E}_t) = k_c^2 \, \mathbf{E}_t
\quad \text{on } \Gamma_{\text{port}},
$$

with PEC BC on $\partial\Gamma_{\text{port}}$.

For TE$_{10}$ in WR-90:

$$
k_c^2 = \left( \frac{\pi}{a} \right)^2,\qquad
f_c = \frac{c}{2a} \approx 6.56~\text{GHz}.
$$

### 3.2 Discretised Eigenproblem

The port is extracted as a `ParSubMesh`. Using the same `ND_FECollection`
(Nédélec, order~$p$) on the 2D port mesh:

$$
K \, \mathbf{e} = \lambda \, M \, \mathbf{e},
$$

$$
K_{ij} = \int_{\Gamma_{\text{port}}}
(\nabla \times \mathbf{w}_i) \cdot (\nabla \times \mathbf{w}_j) \, dS,
\qquad
M_{ij} = \int_{\Gamma_{\text{port}}}
\mathbf{w}_i \cdot \mathbf{w}_j \, dS.
$$

PEC walls are eliminated from both $K$ and $M$.

### 3.3 SLEPc Shift-Invert Solve

Spectral transformation:

$$
(K - \sigma M)^{-1} M \, \mathbf{e} = \theta \, \mathbf{e},
\qquad
\theta = \frac{1}{\lambda - \sigma},
$$

with $\sigma = k_c^2$. The solver requests $\text{nev}+\text{buffer}$
eigenvalues (default 3~+~5) and selects the mode closest to TE$_{10}$.

### 3.4 Transfer to 3D

`ParSubMesh::Transfer()` extends the 2D boundary DOFs to the 3D volume.
The self-projection $\langle \mathbf{E}_{\text{mode}}, \mathbf{E}_{\text{mode}}
\rangle$ is verified to be $(1, 0)$ after the $2\text{D}\rightarrow
3\text{D}\rightarrow 2\text{D}$ round-trip.

---

## Chapter 4: FEM System Assembly and Solution

### 4.1 Total-Field Formulation

Solves $\underline{A} \, \underline{e}_{\text{tot}} = \underline{0}$ with
essential BC (driving port + PEC). No RHS at ports — the excitation is provided
entirely by the essential BC.

### 4.2 3D System Assembly (`Build3DSystem`)

**Real part** (volume):

$$
A_r = \int_\Omega (\nabla \times \mathbf{v}) \cdot (\nabla \times \mathbf{E}) \, dS
- k_0^2 \int_\Omega \mathbf{v} \cdot \mathbf{E} \, dS.
$$

| Integrator | Coefficient | Target |
|---|---|---|
| `CurlCurlIntegrator` | $1/\mu_r$ | $A_r$ |
| `VectorFEMassIntegrator` | $-k_0^2 \varepsilon_r$ | $A_r$ |

**Imaginary part** (ABC boundary):

$$
A_i = \beta \int_{\Gamma_{\text{ABC}}} \mathbf{v} \cdot \mathbf{E} \, dS.
$$

| Integrator | Coefficient | Target | Marker |
|---|---|---|---|
| `VectorFEMassIntegrator` | $\beta$ | $A_i$ | `abc_attr` |

### 4.3 Essential BC Elimination

`FormLinearSystem` with `copy_interleaved=0` (block real/imag layout)
eliminates DOFs on:
- Driving port attribute (1 or~2)
- PEC walls attribute (3)

After elimination:

$$
\begin{pmatrix}
\tilde{A}_r & -\tilde{A}_i \\
\tilde{A}_i & \tilde{A}_r
\end{pmatrix}
\begin{pmatrix}
\tilde{e}_r \\ \tilde{e}_i
\end{pmatrix}
=
\begin{pmatrix}
\tilde{b}_r \\ \tilde{b}_i
\end{pmatrix}.
$$

The solution $\tilde{e}$ is initialised with the incident mode on the
driving-port DOFs. The RHS $\tilde{b}$ captures the essential BC contribution.

### 4.4 Direct Solver (PETSc + MUMPS)

The block $2N \times 2N$ system is built via
`ComplexHypreParMatrix::GetSystemMatrix()`:

| Setting | Value |
|---|---|
| KSP type | `KSPPREONLY` |
| PC type | `PCLU` |
| Solver package | `MATSOLVERMUMPS` |

---

## Chapter 5: S-Parameter Extraction

### 5.1 Mode Projection

For a simulation driving port~$i$:

$$
S_{ii} = \frac{
\langle \mathbf{E}_{\text{tot}}, \mathbf{E}_{\text{mode},i} \rangle_i
}{
\langle \mathbf{E}_{\text{mode},i}, \mathbf{E}_{\text{mode},i} \rangle_i
} - 1,
\qquad
S_{ji} = \frac{
\langle \mathbf{E}_{\text{tot}}, \mathbf{E}_{\text{mode},j} \rangle_j
}{
\langle \mathbf{E}_{\text{mode},j}, \mathbf{E}_{\text{mode},j} \rangle_j
},\; i \neq j.
$$

Inner product on port~$p$:

$$
\langle \mathbf{a}, \mathbf{b} \rangle_p
= \int_{\Gamma_p} \mathbf{a} \cdot \overline{\mathbf{b}} \, dS
= \sum_{d=1}^3 \big[ a_d^{\text{re}} b_d^{\text{re}} + a_d^{\text{im}}
b_d^{\text{im}} \big] + j \big[ a_d^{\text{im}} b_d^{\text{re}} -
a_d^{\text{re}} b_d^{\text{im}} \big].
$$

### 5.2 Full 2$\times$2 S-Matrix

| Simulation | Drive attr | ABC attr | Extracts |
|---|---|---|---|
| 1 | 1 | 2 | $S_{11} = \text{amp}_1 - 1$, $S_{21} = \text{amp}_2$ |
| 2 | 2 | 1 | $S_{22} = \text{amp}_2 - 1$, $S_{12} = \text{amp}_1$ |

### 5.3 Verification

At 10 GHz: $S_{11} = S_{22} = 0$, $|S_{21}| = |S_{12}| = 0.999978$,
$|S_{11}|^2 + |S_{21}|^2 = 0.99996$. Energy conservation is satisfied.

---

## Chapter 6: Differences from the Scattered-Field and TD Formulations

### 6.1 Scattered-Field Formulation (Abandoned)

The scattered-field approach ($\mathbf{E}_{\text{scat}} = \mathbf{E}_{\text{tot}}
- \mathbf{E}_{\text{inc}}$) with ABC on both ports produces:

$$
\nabla \times (\nabla \times \mathbf{E}_{\text{scat}}) - k_0^2 \mathbf{E}_{\text{scat}} = \text{RHS},
$$

$$
\text{RHS} = +2j\beta \int \mathbf{v} \cdot \mathbf{E}_{\text{inc}} \, dS.
$$

This is the frequency-domain equivalent of the TD excitation vector
$\{f\} = 2E_0 \mu_r^{-1} [c^{-1} d f^{\text{inc}}/dt + h_{10} * f^{\text{inc}}]$.
The ABC at the driving port forces a non-zero scattered field even in a uniform
waveguide, making this formulation incorrect for our case.

### 6.2 TD Waveguide Port Formulation (From the Accompanying Document)

The TD formulation uses $\Gamma_{10} = c_0^{-1} d/dt * h_{10}(t)$ where
$h_{10}(t)$ is the Bessel-function impulse response. This produces:

- A convolution integral $\{q_{10}(t)\} = \int_0^t h_{10}(t-\tau) \{e(\tau)\} \, d\tau$,
- A damping matrix $[C] = \int_{\partial\text{Port}}
(\mathbf{n} \times \mathbf{w}_j) \cdot (\mathbf{n} \times \mathbf{v}_k) \, dS$.

In the FD formulation, $\gamma$ is evaluated directly at each frequency,
requiring no convolution or time marching. The boundary term
$\gamma \int \mathbf{v} \cdot \mathbf{E} \, dS$ enters the sesquilinear form as
a simple mass matrix.

### 6.3 Connection to OpenParEM

| Aspect | OpenParEM | This implementation |
|---|---|---|
| Port excitation | Essential BC (DOF imposition) | Essential BC (`FormLinearSystem`) |
| Non-excitation port | 2D ABC (`CurlCurl` + `Mass` with $1/\gamma$) | 1st-order ABC (`Mass` with $\beta$) |
| Solver | Complex FEM + direct solver | PETSc + MUMPS |
| Mode extraction | 2D eigenproblem at each port | SLEPc shift-invert |

---

## Chapter 7: Implementation Details

### 7.1 Code Structure

| File | Contents |
|---|---|
| `src/test/eigen/Auxiliary.hpp` | `WaveguideMeshTet`, `WaveguideBoundsMarkup`, `LinspaceFreqs`, `PatternAnalysisAll` (SLEPc solver) |
| `src/test/sparam/Auxiliary.hpp` | `Build3DSystem`, `ProjectOnPortMode`, `TE10_gamma` |
| `src/test/sparam/rectangular_waveguide.cpp` | Test cases (single-frequency and sweep) |
| `src/test/scripts/plot_sparam.py` | Post-processing and visualisation |

### 7.2 Mesh and FEM Parameters

| Parameter | Value |
|---|---|
| Waveguide dimensions | $22.86 \times 10.16 \times 40.0$ mm |
| Element size | $\approx 2$ mm (tetrahedra) |
| Element type | Nédélec (curl-conforming), order~1 |
| Global DOFs | $\approx 8\,900$ |

### 7.3 Boundary Attributes

| Attribute | Boundary |
|---|---|
| 1 | Port 1 ($z = -L/2$) |
| 2 | Port 2 ($z = +L/2$) |
| 3 | PEC walls (remaining faces) |

### 7.4 Simulation Flow

1. Generate tetrahedral mesh, apply boundary markup.
2. Extract port submeshes (`ParSubMesh::CreateFromBoundary`).
3. Compute TE$_{10}$ modes on both ports (`PatternAnalysisAll`, SLEPc).
4. Transfer modes to 3D volume, verify self-projection.
5. For each frequency:
   a. Build sesquilinear form with ABC on the non-driving port.
   b. Apply essential BC (driving port + PEC).
   c. Solve with PETSc + MUMPS.
   d. Extract port fields (`ParSubMesh::Transfer`).
   e. Compute S-parameters via mode projection.
6. Output CSV, generate plots.

### 7.5 Representative Results

At 10 GHz:

$$
S_{11} = S_{22} = 0,\quad
|S_{21}| = |S_{12}| = 0.999978,\quad
|S_{11}|^2 + |S_{21}|^2 = 0.99996.
$$

Frequency sweep (4--15 GHz, step 0.25 GHz) confirms $\beta$ phase progression,
evanescent coupling below cutoff, and energy conservation across the full band.

---

## References

1. J. Jin, *The Finite Element Method in Electromagnetics*, 2nd Ed., Wiley, 2002.
2. D. M. Pozar, *Microwave Engineering*, 4th Ed., Wiley, 2012.
3. OpenParEM documentation: <https://openparem.org>
4. MFEM library: <https://mfem.org>
5. SLEPc library: <https://slepc.upv.es>
6. R. Hiptmair and J. Ostrowski, "Electromagnetic Port Boundary Conditions:
   Topological and Variational Perspective," *IEEE Trans. MTT*, 2020.
