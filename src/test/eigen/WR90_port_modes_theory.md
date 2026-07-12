# WR-90 Rectangular Waveguide: Port Modes and Impedance

## 1. Physical Problem

We consider a section of WR-90 (X-band) rectangular waveguide with cross-section
dimensions

$$
a = 0.02286\;\text{m},\qquad b = 0.01016\;\text{m},
$$

and a finite length $L_z = 0.04$ m centred at the origin.
The waveguide walls are perfect electric conductor (PEC).
Inside the waveguide the medium is vacuum ($\varepsilon_r = 1$, $\mu_r = 1$,
loss tangent $\tan\delta = 0$).

Time-harmonic fields are assumed, with the phasor convention

$$
\mathbf{E}(x,y,z,t) = \operatorname{Re}\bigl\{\mathbf{E}(x,y,z)\,e^{j\omega t}\bigr\},
\qquad
\mathbf{H}(x,y,z,t) = \operatorname{Re}\bigl\{\mathbf{H}(x,y,z)\,e^{j\omega t}\bigr\},
$$

and the $z$-dependence of a propagating or evanescent mode is taken as

$$
\mathbf{E}(x,y,z) = \mathbf{E}_t(x,y)\,e^{-\gamma z},
\qquad
\mathbf{H}(x,y,z) = \mathbf{H}_t(x,y)\,e^{-\gamma z},
$$

where $\gamma = \alpha + j\beta$ is the complex propagation constant
($\alpha \ge 0$ — attenuation, $\beta \ge 0$ — phase constant).

---

## 2. Transverse Eigenvalue Problem

### 2.1 Curl-Curl Equation

Starting from the source-free Maxwell curl equations in the frequency domain,

$$
\nabla \times \mathbf{E} = -j\omega\mu_0\mathbf{H},
\qquad
\nabla \times \mathbf{H} = j\omega\varepsilon_0\varepsilon_r\mathbf{E},
$$

taking the curl of Faraday's law and substituting Ampère's law gives
the vector wave equation

$$
\nabla \times (\nabla \times \mathbf{E}) = k_0^2\varepsilon_r\mathbf{E},
\qquad
k_0^2 = \omega^2\mu_0\varepsilon_0.
$$

With the ansatz $\mathbf{E}(x,y,z) = \mathbf{E}_t(x,y)\,e^{-\gamma z}$
and splitting the operator $\nabla = \nabla_t - \gamma\hat{\mathbf{z}}$,
the transverse part satisfies

$$
\nabla_t \times (\nabla_t \times \mathbf{E}_t) = (\gamma^2 + k_0^2)\,\varepsilon_r\,\mathbf{E}_t.
$$

Defining the **cutoff wavenumber** (the eigenvalue)

$$
k_c^2 = \gamma^2 + k_0^2,
$$

we obtain the two-dimensional eigenvalue problem on the port cross-section:

$$
\boxed{\;\nabla_t \times (\nabla_t \times \mathbf{E}_t) = k_c^2\,\varepsilon_r\,\mathbf{E}_t\;}.
\tag{1}
$$

The fields satisfy the PEC boundary condition on the waveguide walls:

$$
\hat{\mathbf{n}} \times \mathbf{E}_t = 0.
$$

### 2.2 Weak Form

Let $\mathcal{V} = H_0(\mathrm{curl},\,\Omega)$ be the space of square-integrable
vector functions with square-integrable curl and vanishing tangential component
on the boundary.  Multiplying (1) by a test function $\mathbf{v}\in\mathcal{V}$
and integrating by parts yields the weak form:

$$
\int_\Omega (\nabla_t \times \mathbf{E}_t) \cdot (\nabla_t \times \mathbf{v})\,d\Omega
= k_c^2 \int_\Omega \varepsilon_r\,\mathbf{E}_t \cdot \mathbf{v}\,d\Omega,
\qquad \forall\mathbf{v}\in\mathcal{V}.
\tag{2}
$$

### 2.3 Finite Element Discretisation (MFEM)

We discretise (2) using **Nédélec (H(curl))**
edge elements of order 2 (`ND_FECollection`, `mfem::CurlCurlIntegrator`).
The discrete eigenvalue problem reads

$$
\mathbf{A}\,\mathbf{e} = k_c^2\,\mathbf{B}\,\mathbf{e},
\tag{3}
$$

where

$$
\mathbf{A}_{ij} = \int_\Omega (\nabla_t \times \mathbf{w}_i) \cdot
                 (\nabla_t \times \mathbf{w}_j)\,d\Omega,
\qquad
\mathbf{B}_{ij} = \int_\Omega \varepsilon_r\,\mathbf{w}_i \cdot
                 \mathbf{w}_j\,d\Omega,
$$

and $\{\mathbf{w}_i\}$ are the Nédélec basis functions.
In MFEM the two forms are assembled using

- `CurlCurlIntegrator` for $\mathbf{A}$,
- `VectorFEMassIntegrator` for $\mathbf{B}$.

The PEC condition is imposed by eliminating the degrees of freedom on the
boundary (`EliminateEssentialBCDiag`).

### 2.4 Block 2×2 Real Formulation

Equation (3) is a complex symmetric eigenvalue problem (for lossy media
$\varepsilon_r$ is complex).  MFEM reformulates it as a real
block 2×2 system (`ComplexOperator::HERMITIAN` convention).
Write $\mathbf{e} = \mathbf{e}_r + j\mathbf{e}_i$,
$\mathbf{A} = \mathbf{A}_r + j\mathbf{A}_i$,
$\mathbf{B} = \mathbf{B}_r + j\mathbf{B}_i$.
Then (3) is equivalent to

$$
\begin{pmatrix}
\mathbf{A}_r & -\mathbf{A}_i \\
\mathbf{A}_i &  \mathbf{A}_r
\end{pmatrix}
\begin{pmatrix} \mathbf{e}_r \\ \mathbf{e}_i \end{pmatrix}
= k_c^2
\begin{pmatrix}
\mathbf{B}_r & -\mathbf{B}_i \\
\mathbf{B}_i &  \mathbf{B}_r
\end{pmatrix}
\begin{pmatrix} \mathbf{e}_r \\ \mathbf{e}_i \end{pmatrix}.
\tag{4}
$$

For the lossless case ($\tan\delta = 0$) both $\mathbf{A}$ and $\mathbf{B}$
are real symmetric, so $\mathbf{A}_i = \mathbf{B}_i = 0$ and (4) decouples
into two identical copies of the real problem.

The block system is solved with SLEPc (`SlepcEigenSolver`) using
`SHIFT_INVERT` spectral transformation and `TARGET_REAL` selection,
with the shift target set midway between the smallest and largest
expected $k_c^2$.

---

## 3. Analytical TE Mode Solutions

### 3.1 Cutoff Wavenumbers

For a rectangular waveguide the transverse resonance condition gives the
cutoff wavenumbers of the $\mathrm{TE}_{mn}$ (and $\mathrm{TM}_{mn}$) modes:

$$
k_{c,mn}^2 = \left(\frac{m\pi}{a}\right)^2 +
             \left(\frac{n\pi}{b}\right)^2,
\qquad m,n = 0,1,2,\ldots\quad (m=n\neq0\text{ for TE}).
\tag{5}
$$

The first five modes of WR-90 are:

| Mode | $k_c^2$ (m$^{-2}$) | Formula |
|------|---------------------|---------|
| TE$_{10}$ | $1.8886\times 10^4$ | $(\pi/a)^2$ |
| TE$_{20}$ | $7.5545\times 10^4$ | $(2\pi/a)^2$ |
| TE$_{01}$ | $9.5630\times 10^4$ | $(\pi/b)^2$ |
| TE$_{11}$ | $1.1452\times 10^5$ | $(\pi/a)^2+(\pi/b)^2$ |
| TE$_{21}$ | $1.7118\times 10^5$ | $(2\pi/a)^2+(\pi/b)^2$ |

### 3.2 Propagation Constant

Once $k_c^2$ is known, the complex propagation constant follows from
$\gamma^2 + k_0^2 = k_c^2$:

$$
\gamma = \sqrt{\varepsilon_r\,(k_c^2 - k_0^2)},
\qquad k_0 = \frac{2\pi f}{c}.
\tag{6}
$$

- Below cutoff ($k_c^2 > k_0^2$): $\gamma = \alpha$ (real, evanescent).
- Above cutoff ($k_c^2 < k_0^2$): $\gamma = j\beta$ (imaginary, propagating).

### 3.3 TE$_{10}$ Field Pattern

For the dominant TE$_{10}$ mode in a waveguide centred at the origin
($x\in[-a/2,\,a/2]$, $y\in[-b/2,\,b/2]$):

$$
\begin{aligned}
E_y(x) &= E_0\cos\!\left(\frac{\pi x}{a}\right) e^{-\gamma z}, \\[2mm]
H_x(x) &= -\frac{E_y}{Z_{\mathrm{TE}}},
\end{aligned}
\tag{7}
$$

with the **TE wave impedance**

$$
Z_{\mathrm{TE}} = \frac{\omega\mu_0}{\beta}
                = \frac{\eta_0}{\sqrt{1 - (f_c/f)^2}},
\qquad
f_c = \frac{c}{2a},\qquad
\eta_0 = \sqrt{\frac{\mu_0}{\varepsilon_0}} \approx 376.73\;\Omega.
\tag{8}
$$

---

## 4. Characteristic Impedance $Z_0$ — Definition

For waveguides the characteristic impedance is **not uniquely defined**
(unlike TEM lines where $Z_0 = \sqrt{L/C}$).
OpenParEM2D [1] implements three common definitions:

- **Power-Voltage (PV):** $Z_{\mathrm{pv}} = \dfrac12 \dfrac{V V^*}{P_z^*}$,
- **Power-Current (PI):** $Z_{\mathrm{pi}} = \dfrac12 \dfrac{P_z}{I I^*}$,
- **Voltage-Current (VI):** $Z_{\mathrm{vi}} = \dfrac{V}{I}$.

In this test we use the **PV definition**, which is the most natural
for coupling problems where the voltage drives the port:

$$
\boxed{\;Z_0 \equiv Z_{\mathrm{pv}} = \frac12 \frac{V\,\overline{V}}{\overline{P_z}}\;}.
\tag{9}
$$

---

## 5. Voltage $V$

### 5.1 Definition

The voltage is the line integral of the transverse electric field along a
user-defined path on the port cross-section:

$$
V = \int_{\mathcal{C}} \mathbf{E}_t \cdot d\mathbf{l}.
\tag{10}
$$

### 5.2 Integration Path

In our test the path is a vertical line at the centre of the waveguide
($x = 0$, $y = -b/2 \to +b/2$), which for the TE$_{10}$ field (7)
samples the maximum of the $\cos(\pi x/a)$ distribution:

$$
V = \int_{-b/2}^{+b/2} E_y(x=0,\,y)\,dy.
\tag{11}
$$

### 5.3 Numerical Integration

The integral is evaluated by `ComputeVoltage` using point sampling via
MFEM's `FindPoints` followed by the trapezoidal rule:

$$
V = \sum_{j=0}^{n-1} w_j\,E_y(\mathbf{p}_j)\,\Delta y,
\qquad
w_0 = w_{n-1} = \frac12,\;
w_1 = \dots = w_{n-2} = 1,
\qquad
\Delta y = \frac{b}{n-1},
\tag{12}
$$

with $n = 201$ points ($\mathbf{p}_j = (0,\,-b/2 + j\Delta y,\,z_{\mathrm{port}})^T$).

---

## 6. Power $P_z$

### 6.1 Definition

The complex Poynting power flowing in the $+z$ direction through the port
cross-section is

$$
P_z = \frac12 \int_\Omega (\mathbf{E}_t \times \mathbf{H}_t^*)\cdot
      \hat{\mathbf{z}}\,dS.
\tag{13}
$$

### 6.2 Expressing $\mathbf{H}_t$ through $\mathbf{E}_t$

From Faraday's law $\nabla \times \mathbf{E} = -j\omega\mu_0\mathbf{H}$,
splitting the operator $\nabla = \nabla_t - \gamma\hat{\mathbf{z}}$
and taking the transverse component gives [1]

$$
j\omega\mu_0\mathbf{H}_t = -\nabla_t \times E_z\hat{\mathbf{z}}
                          + \gamma\,\hat{\mathbf{z}} \times \mathbf{E}_t.
\tag{14}
$$

For **TE modes** ($E_z = 0$) this simplifies to

$$
\mathbf{H}_t = \frac{\gamma}{j\omega\mu_0}\;(\hat{\mathbf{z}} \times
               \mathbf{E}_t).
\tag{15}
$$

### 6.3 Power in Terms of $\mathbf{E}_t$ Only

Substitute (15) into (13).  Using the vector identity
$(\mathbf{a}\times(\hat{\mathbf{z}}\times\mathbf{a}^*))\cdot\hat{\mathbf{z}}
= |\mathbf{a}|^2$:

$$
\begin{aligned}
P_z &= \frac12 \int_\Omega
      \Bigl(\mathbf{E}_t \times
      \overline{\frac{\gamma}{j\omega\mu_0}(\hat{\mathbf{z}}\times\mathbf{E}_t)}
      \Bigr)\!\cdot\!\hat{\mathbf{z}}\;dS \\[2mm]
    &= \frac12\,
       \overline{\left(\frac{\gamma}{j\omega\mu_0}\right)}\,
       \int_\Omega |\mathbf{E}_t|^2\,dS.
\end{aligned}
\tag{16}
$$

Thus $P_z$ is computed **without explicitly evaluating $\mathbf{H}_t$**.

### 6.4 Numerical Integration

In `ComputePz` the surface integral is evaluated element-by-element using
Gauss quadrature (`IntRules`, order 8):

$$
\int_\Omega |\mathbf{E}_t|^2\,dS
\approx \sum_{e}\sum_{q} |\mathbf{E}_t(\mathbf{x}_{eq})|^2\,
       w_q\,\mathcal{W}_e(\mathbf{x}_{eq}),
\tag{17}
$$

where $\mathcal{W}_e = \sqrt{|\mathbf{J}_e^T\mathbf{J}_e|}$ is the surface
measure computed by `ElementTransformation::Weight()` (the Jacobian
$\mathbf{J}_e$ is $3\times2$; `Weight()` returns $\sqrt{EG-F^2}$, which
is the correct surface element, whereas `Det()` would fail on a
non-square matrix).

---

## 7. Power-Voltage Impedance $Z_{\mathrm{pv}}$

### 7.1 Definition

Combining (9), (11), and (16):

$$
Z_{\mathrm{pv}} = \frac12\,
\frac{\displaystyle\Bigl|\int_{\mathcal{C}}\mathbf{E}_t\cdot d\mathbf{l}\Bigr|^2}
     {\displaystyle\overline{\frac12\,
      \overline{\frac{\gamma}{j\omega\mu_0}}\,
      \int_\Omega |\mathbf{E}_t|^2\,dS}}
= \frac12\,\frac{V\overline{V}}{\overline{P_z}}.
\tag{18}
$$

### 7.2 Simplification for Propagating TE Modes

Above cutoff $\gamma = j\beta$, so

$$
\overline{\frac{\gamma}{j\omega\mu_0}} =
\overline{\frac{j\beta}{j\omega\mu_0}} = \frac{\beta}{\omega\mu_0} \in \mathbb{R}.
$$

Hence $P_z$ is real and

$$
Z_{\mathrm{pv}} = \frac12\,\frac{|V|^2}{P_z}.
\tag{19}
$$

---

## 8. Verification for the Fundamental Mode TE$_{10}$

### 8.1 Analytical Voltage

For the TE$_{10}$ field (7) with the path $x=0$
($\cos(0) = 1$):

$$
V^{\mathrm{ana}} = \int_{-b/2}^{+b/2} E_0\,dy = E_0\,b,
\qquad
|V^{\mathrm{ana}}|^2 = E_0^2\,b^2.
\tag{20}
$$

### 8.2 Analytical Power

$$
\begin{aligned}
\int_\Omega |\mathbf{E}_t|^2\,dS
&= E_0^2\int_{-a/2}^{a/2}\!\int_{-b/2}^{b/2}
   \cos^2\!\Bigl(\frac{\pi x}{a}\Bigr)\,dy\,dx \\[2mm]
&= E_0^2\,b\cdot\frac{a}{2}
   = \frac12\,E_0^2\,a\,b.
\end{aligned}
\tag{21}
$$

Above cutoff ($\beta > 0$, $\gamma = j\beta$):

$$
P_z^{\mathrm{ana}} =
\frac12\cdot\frac{\beta}{\omega\mu_0}\cdot\frac12\,E_0^2\,a\,b
= \frac{\beta}{\omega\mu_0}\,\frac{E_0^2\,a\,b}{4}.
\tag{22}
$$

### 8.3 Analytical PV-Impedance

Substituting (20) and (22) into (19):

$$
\begin{aligned}
Z_{\mathrm{pv}}^{\mathrm{ana}}
&= \frac12\,
   \frac{E_0^2\,b^2}
        {\dfrac{\beta}{\omega\mu_0}\,\dfrac{E_0^2\,a\,b}{4}}
 = \frac12\,
   \frac{b^2}{\dfrac{\beta}{\omega\mu_0}\,\dfrac{a\,b}{4}} \\[2mm]
&= \frac{2b}{a}\cdot\frac{\omega\mu_0}{\beta}
 = \frac{2b}{a}\,Z_{\mathrm{TE}}.
\end{aligned}
\tag{23}
$$

Using the TE wave impedance (8):

$$
\boxed{\;Z_{\mathrm{pv}}^{\mathrm{ana}} =
       \frac{2b}{a}\,
       \frac{\eta_0}{\sqrt{1 - (f_c/f)^2}}\;},
\qquad
f_c = \frac{c}{2a}.
\tag{24}
$$

The factor $2b/a$ reflects the chosen voltage integration path:
the voltage scales with $b$ while the power scales with $a\,b$.

### 8.4 Summary of Checks

| Quantity | Tolerance | Condition |
|----------|-----------|-----------|
| $\dfrac{|k_c^2 - k_{c,\mathrm{ana}}^2|}{k_{c,\mathrm{ana}}^2}$ | $< 10^{-5}$ | All five TE modes, all frequencies |
| $\dfrac{|\operatorname{Re}Z_{\mathrm{pv}} - Z_{\mathrm{pv}}^{\mathrm{ana}}|}{Z_{\mathrm{pv}}^{\mathrm{ana}}}$ | $< 5\times10^{-2}$ | TE$_{10}$, $f > f_c$ |
| $|\operatorname{Im}Z_{\mathrm{pv}}|$ | $< 10^{-6}$ | TE$_{10}$, $f > f_c$ (lossless) |

---

## References

[1] OpenParEM2D, _Theory, Methodology, and Accuracy_,
    `doc/OpenParEM2D_Theory_Methodology_Accuracy.tex`.  
    The eigenvalue formulation follows the approach described in
    Jin-Fa Lee, _Finite Element Methods for Electromagnetics_.
