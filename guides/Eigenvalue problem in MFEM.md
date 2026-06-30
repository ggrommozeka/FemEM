# Wave Equation
Starting at the most fundamental level with Maxwell's equations, we have
$$
\label{eq:faraday}
\nabla\times\overline{E}=-\text{j}\omega\mu\overline{H}
$$
and
$$
\label{eq:ampere}
\nabla\times\overline{H}=\overline{J}+\text{j}\omega\epsilon\overline{E}.
$$
Let $\overline{J}=\sigma\overline{E}$ and $\epsilon_c=\frac{\sigma}{\text{j}\omega}+\epsilon$, then 
$$
\nabla\times\overline{H}=\text{j}\omega\epsilon_c\overline{E}.
$$ 
Eliminating $\overline{H}$ yields 
$$
\nabla\times(-\frac{1}{\text{j}\omega\mu}\nabla\times\overline{E})=\text{j}\omega\epsilon_c\overline{E}.
$$
Multiply through by $\text{j}\omega\mu_\circ$ and set $k_\circ^2=\omega^2\mu_\circ\epsilon_\circ$ to get the wave equation
$$
\label{eq:wave_equation}
\nabla\times(\frac{1}{\mu_r}\nabla\times\overline{E})=k_\circ^2\epsilon_{cr}\overline{E},
$$
where $\epsilon_{cr}=\epsilon_c/\epsilon_\circ$ and $\mu_r=\mu/\mu_{\circ}$.
# Galerkin's Procedure
Multiply wave_equation by a test field $\overline{T}$ and integrate over the volume, $\Omega$, to get 
$$
\iiint_{\Omega}\nabla\times(\frac{1}{\mu_r}\nabla\times\overline{E})\cdot\overline{T}dV=\iiint_{\Omega} k_\circ^2\epsilon_{cr}\overline{E}\cdot\overline{T}dV.
$$ The surface of $\Omega$ is designated by $\delta$. Conventionally, the normal to the volume at the surface is given by $\hat{n}$, which points out of the 3D volume. Apply the vector identity
$$
\iiint_{\Omega}\nabla\times\overline{u}\cdot\overline{v}\,d\Omega=\iiint_{\Omega}\overline{u}\cdot\nabla\times\overline{v}\,d\Omega-\iint_{\delta}(\overline{u}\times\hat{n})\cdot\overline{v}\,dS
$$
with $\overline{u}=\frac{1}{\mu_r}\nabla\times\overline{E}$ and $\overline{v}=\overline{T}$ and rearranging, then
$$
\iiint_{\Omega}\frac{1}{\mu_r}\nabla\times\overline{E}\cdot\nabla\times\overline{T}\,dV-k_\circ^2\iiint_{\Omega}\epsilon_{cr}\overline{E}\cdot\overline{T}dV-\iint_{\delta}(\frac{1}{\mu_r}\nabla\times\overline{E}\times\hat{n})\cdot\overline{T}\,dS=0.$$
Reorder the cross products involving $\hat{n}$ to get the weak form of the wave equation in $\overline{E}$ as
$$
\label{eq:weak_form}
\iiint_{\Omega}\frac{1}{\mu_r}\nabla\times\overline{E}\cdot\nabla\times\overline{T}\,dV-k_\circ^2\iiint_{\Omega}\epsilon_{cr}\overline{E}\cdot\overline{T}dV+\iint_{\delta}\hat{n}\times(\frac{1}{\mu_r}\nabla\times\overline{E})\cdot\overline{T}\,dS=0,
$$
which has two terms over the volume and one over the surface.

# Specialization for Transmission Lines and Waveguides 
Weak form of wave equation is general for 3D spaces, but for transmission lines and waveguides, the 3D problem is specialized as an electromagnetic field on a 2D surface in the x-y plane that changes in the z-direction only with the dependence $e^{-\gamma z}$. With this z-dependence, $\frac{\partial}{\partial z}\rightarrow -\gamma$. The electric field can be written in terms of its transverse and longitudinal components as
$$
\overline{E}=\overline{E}_t+E_z\hat{z}.


$$

as well as the operator
$$
\nabla=\nabla_t+\frac{\partial}{\partial z}\hat{z}=\nabla_t-\gamma\hat{z}.
$$
Substituting these into weak_form and equating the transverse components yields
$$
\nabla_t\times\frac{1}{\mu_r}\nabla_t\times\overline{E}_t-\gamma^2\frac{1}{\mu_r}\overline{E}_t-\gamma\frac{1}{\mu_r}\nabla_t E_z=k_{\circ}^2 \epsilon_{cr}\overline{E}_t
$$
while matching the longitudinal (z) components yields
$$
\nabla_t\cdot\frac{1}{\mu_r}\nabla_t E_z+\frac{1}{\mu_r}\gamma\nabla_t\cdot\overline{E}_t+k_{\circ}^2\epsilon_{cr}E_z=0.
$$
An issue is the presence of both $\gamma$ and $\gamma^2$ . The targeted generalized eigenvalue equation form is $\overline{\overline{A}}\,\overline{x}=\lambda\overline{\overline{B}}\,\overline{x}$, so a reformulation is needed. This can be accomplished by a change in variable equating $\overline{e}_t=\gamma\overline{E}_t$ along with $e_z=E_z$ for notational consistency. Multiplying through transverse equation by $\gamma$ then making these substitutions results in
$$
\nabla_t\times\frac{1}{\mu_r}\nabla_t\times\overline{e}_t-\gamma^2(\frac{1}{\mu_r}\overline{e}_t+\frac{1}{\mu_r}\nabla_t \, e_z)=k_{\circ}^2 \epsilon_{cr}\overline{e}_t
$$
and similarly for (\ref{eq:longitudinal1}) multiplying through by $\gamma^2$
$$
\gamma^2(\nabla_t\cdot\frac{1}{\mu_r}\nabla_t \, e_z+\frac{1}{\mu_r}\nabla_t\cdot\overline{e}_t+k_{\circ}^2\epsilon_{cr}e_z)=0.
$$
Now transverse and longitudinal components can be configured into a generalized eigenvalue problem of the form $\overline{\overline{A}}\,\overline{x}=\lambda\overline{\overline{B}}\,\overline{x}$ with $\lambda=\gamma^2$. Once the eigenvalue problem is solved for the eigenvalues and eigenvectors, $\gamma$ is found from the square root of $\lambda$ and the fields are found by dividing the $\overline{e}_t$ portion of the eigenvector with $\gamma$ and carrying over the $e_z$ portion to $E_z$.
## Building the Eigenvalue Problem
To build the standard generalized eigenvalue problem, transverse andlongitudinal equations are converted to matrix form using finite elements with the the methods in the MFEM library. Since the MFEM library is implemented only for real numbers, the methods must be called twice, once for the real part and once for the imaginary part, which are then combined into a complex matrix for solving as a complex eigenvalue problem. 

For simplicity, the needed methods are noted here once, while implementation of the full complex calculation requires. All of the operations are in the OpenParEM2D method `fem2D::fem2D`. For the finite element implementation of the fields, the two variables are the vector $\overline{e}_t$ and the scalar $e_z$. Different finite elements are needed to represent these since one is a vector and the other is a scalar. For $\overline{e}_t$, Nedelec finite elements are used because they are vectors and because the divergence is zero, inherently satisfying Gauss's law assuming no free charge. Use of Nedelec elements avoids spurious solutions.  For $e_z$, scalar H1 elements are used. Both sets of finite elements are used on the same mesh to set up and solve the eigenvalue problem for $\overline{e}_t$ and $e_z$. The finite elements must be tracked, but for the most part, the MFEM library takes care of the details in structures called finite element spaces. Finite elements implement mathematical operations using bilinear form integrators and mixed bilinear form integrators on finite element spaces. For vector-to-vector operations, such as for the curl operator, MFEM uses bilinear form integrators on a single finite element space, resulting in a square matrix. For vector-to-scalar and scalar-to-vector operations, such as the dot product (vector to scalar) and the gradient (scalar to vector), MFEM uses mixed bilinear form integrators on two finite element spaces, resulting in a non-square matrix. The bilinear form integrators support element-by-element variation in the permittivity and permeability. 

OpenParEM2D supports complex permittivity that can vary by regions, and by extension element-by-element. For permeability, only real permeability is supported, but it can very by region. Extension of OpenParEM2D to support complex permeability would require adding support for complex matrices similar to that used for the permittivity. All materials are assumed to be isotropic, but the MFEM library does support extension to anisotropic materials.

Implementing the four terms of transverse equation term-by-term, the first term is
$$
\nabla_t\times\frac{1}{\mu_r}\nabla_t\times\overline{e}_t,
$$
and it is implemented by the MFEM `CurlCurlIntegrator` using a bilinear form integrator on the Nedelec finite element space. The resulting matrix is called $\overline{\overline{S}}_t$, and it multiplies $\overline{e}_t$. The second term is 
$$
\frac{1}{\mu_r}\overline{e}_t,
$$
which is implemented by MFEM's `VectorFEMassIntegrator` using a bilinear form integrator on the Nedelec finite element space, resulting in the matrix
$\overline{\overline{T}}_{t\textnormal{\_mur}}$ multiplying $\overline{e}_t$. The third term is 
$$
\frac{1}{\mu_r}\nabla_t \, e_z,
$$
which is implemented by MFEM's `MixedVectorGradientIntegrator` using a mixed bilinear form integrator going from the H1 finite element space to the Nedelec finite element space, with the resulting matrix called $\overline{\overline{G}}$ multiplying $e_z$. Finally, the fourth term is 
$$
k_{\circ}^2 \epsilon_{cr}\overline{e}_t,
$$
which is implemented using MFEM's `VectorFEMassIntegrator` using a bilinear form integrator on the Nedelec finite element space, resulting in two matrices $\overline{\overline{T}}_{t\textnormal{\_eps\_re}}$ and $\overline{\overline{T}}_{t\textnormal{\_eps\_im}}$ for the real and imaginary parts, respectively,  multiplying $\overline{e}_t$.

Combining the matrices results in the implementation of transverse components in matrix form as
$$
\left[ \begin{array}{cc}
  \overline{\overline{S}}_t - \overline{\overline{T}}_{t\textnormal{\_eps}} & 0 \\
  ? & ? \\
\end{array} \right]
\left[ \begin{array}{c}
  \overline{e}_t \\
  e_z \\
\end{array} \right] = \gamma^2
\left[ \begin{array}{cc}
   \overline{\overline{T}}_{t\textnormal{\_mur}} & \overline{\overline{G}} \\
   ? & ? \\
\end{array} \right]
\left[ \begin{array}{c}
  \overline{e}_t \\
  e_z \\
\end{array} \right],
$$
where ? are place holders for longitudinal components.

Implementing the three terms of longitudinal term-by-term, the first term is
$$
\nabla_t\cdot\frac{1}{\mu_r}\nabla_t \, e_z,
$$
which is implemented using MFEM's `DiffusionIntegrator` with a bilinear form integrator on the H1 finite element space, resulting in the matrix $\overline{\overline{S}}_z$ multiplying $e_z$. The second term is
$$
\frac{1}{\mu_r}\nabla_t\cdot\overline{e}_t,
$$
which is implemented using MFEM's `MixedVectorGradientIntegrator` with a mixed bilinear form integrator going from the Nedelec finite element space to the H1 finite element space, resulting in the matrix $\overline{\overline{GT}}$ multiplying $e_z$. Finally, the third term is
$$
k_{\circ}^2\epsilon_{cr}e_z,
$$
which is implemented using MFEM's MassIntegrator with a bilinear form integrator on the H1 finite element space, resulting in the real and imaginary matrices $\overline{\overline{T}}_{z\textnormal{\_eps\_re}}$ and $\overline{\overline{T}}_{z\textnormal{\_eps\_im}}$ multiplying $e_z$.

Combining the matrices results in the implementation of (\ref{eq:longitudinal2}) in matrix form as
$$
\label{eq:eigen2}
\left[ \begin{array}{cc}
  ? & ? \\
  0 & 0 \\
\end{array} \right]
\left[ \begin{array}{c}
  \overline{e}_t \\
  e_z \\
\end{array} \right] = \gamma^2
\left[ \begin{array}{cc}
   ? & ? \\
  \overline{\overline{GT}} & \overline{\overline{S}}_z + \overline{\overline{T}}_{z\textnormal{\_eps}} \\
\end{array} \right]
\left[ \begin{array}{c}
  \overline{e}_t \\
  e_z \\
\end{array} \right],
$$
where ? are place holders for transverse components.

Combining eigen equations for transverse and longitudinal compone and (\ref{eq:eigen2}) yields the final eigenvalue problem to be solved as
$$
\left[ \begin{array}{cc}
  \overline{\overline{S}}_t - \overline{\overline{T}}_{t\textnormal{\_eps}} & 0 \\
  0 & 0 \\
\end{array} \right]
\left[ \begin{array}{c}
  \overline{e}_t \\
  e_z \\
\end{array} \right] = \gamma^2
\left[ \begin{array}{cc}
  \overline{\overline{T}}_{t\textnormal{\_mur}} & \overline{\overline{G}} \\
  \overline{\overline{GT}} & \overline{\overline{S}}_z + \overline{\overline{T}}_{z\textnormal{\_eps}} \\
\end{array} \right]
\left[ \begin{array}{c}
  \overline{e}_t \\
  e_z \\
\end{array} \right].
$$
For the eigenvalue problem of the form $\overline{\overline{A}}\,\overline{x}=\lambda\overline{\overline{B}}\,\overline{x}$, then
$$
\overline{\overline{A}}=\left[ \begin{array}{cc}
  \overline{\overline{S}}_t - \overline{\overline{T}}_{t\textnormal{\_eps}} & 0 \\
  0 & 0 \\
\end{array} \right]
\left[ \begin{array}{c}
  \overline{e}_t \\
  e_z \\
\end{array} \right]
$$
and
$$
\overline{\overline{B}}=
\left[ \begin{array}{cc}
  \overline{\overline{T}}_{t\textnormal{\_mur}} & \overline{\overline{G}} \\
  \overline{\overline{GT}} & \overline{\overline{S}}_z + \overline{\overline{T}}_{z\textnormal{\_eps}} \\
\end{array} \right]
\left[ \begin{array}{c}
  \overline{e}_t \\
  e_z \\
\end{array} \right],
$$
with $\lambda=\gamma^2$
The eigenvalue problem is solved using SLEPc.

## Boundary Conditions

Two boundary conditions are applied before the solution of the eigenvalue equation. For PEC boundaries, all rows and columns of $\overline{\overline{A}}$ for the PEC degrees of freedom (DOFs) are zero'ed out including the diagonal term, while for $\overline{\overline{B}}$ the rows and columns are zero'ed out and $\frac{1}{k_{\circ}^2}$ is placed on the diagonal for improved numerical performance. The default for all boundaries is PEC. For PMC boundaries, the row and column are simply left in place for the PMC DOFs. 
## Calculating $\overline{H}$ from $\overline{E}$ 

Slightly rearranging Faraday's law to find an expression for $\overline{H}$ produces
$$
\overline{H}=-\frac{1}{\text{j}\omega\mu}\nabla\times\overline{E}.
$$The electric and magnetic fields plus $\nabla$ can be written in terms of transverse and longitudinal components and the propagating assumption $e^{-\gamma z}$ can be applied. For $\overline{H}=\overline{H}_t+H_z\hat{z}$, then making the substitutions and equating the transverse (t) part of (\ref{sec:HfromE}) results in
$$
\label{eq:Ht1}
\overline{H}_t=-\frac{1}{j\omega\mu}\nabla_t\times E_z\hat{z}+\frac{\gamma}{j\omega\mu}\hat{z}\times\overline{E}_t,
$$
while equating the longitudinal (z) part results in
$$
H_z=-\frac{1}{j\omega\mu}\nabla_t \times\overline{E}_t.
$$
### $\overline{H}_t$

For programming convenience, multiplying through (\ref{eq:Ht1}) by $j\omega\mu$ results in the form
$$
j\omega\mu\overline{H}_t=-\nabla_t\times E_z\hat{z}+\gamma\hat{z}\times\overline{E}_t.
$$
It is also convenient to utilize matrix operations to better align with available MFEM methods. The identities
$$
\nabla_t\times E_z\hat{z}=-
\left[ \begin{array}{cc}
  0 & -1 \\
  1 & 0 \\
\end{array} \right] \nabla_t \, E_z,
$$
and
$$
\hat{z}\times\overline{E}_t=\left[ \begin{array}{cc}
  0 & -1 \\
  1 & 0 \\
\end{array} \right] \overline{E}_t
$$
enables to be re-written as
$$
j\omega\mu\overline{H}_t=\left[ \begin{array}{cc}
  0 & -1 \\
  1 & 0 \\
\end{array} \right] \nabla_t \, E_z+\gamma \left[ \begin{array}{cc}
  0 & -1 \\
  1 & 0 \\
\end{array} \right]\overline{E}_t.
$$Applying the Galerkin procedure by multiplying through by a weight $\overline{T}_t$ and integrating over the surface results in
$$
j\iint_S \omega\mu\overline{H}_t \cdot \overline{T}_t \,dS = \iint_S \left[ \begin{array}{cc}
  0 & -1 \\
  1 & 0 \\
\end{array} \right] \nabla_t \, E_z\cdot \overline{T}_t \,dS + \gamma\iint_S \left[ \begin{array}{cc}
  0 & -1 \\
  1 & 0 \\
\end{array} \right]\overline{E}_t \cdot \overline{T}_t \,dS.
$$ Using Nedelec finite elements for $\overline{H}_t$, the three terms can be converted to matrices using MFEM methods. The first term is
$$
j\iint_S \omega\mu\overline{H}_t \cdot \overline{T}_t \,dS,
$$
which is implemented using MFEM's VectorFEMassIntegrator with a bilinear form integrator on the Nedelec finite element space, resulting in the matrix $\overline{\overline{M}}_t$ multiplying $\overline{H}_t$. The second term is 
$$
\iint_S \left[ \begin{array}{cc}
  0 & -1 \\
  1 & 0 \\
\end{array} \right] \nabla_t \, E_z\cdot \overline{T}_t \,dS
$$
which is implemented using MFEM's MixedVectorGradientIntegrator with a mixed bilinear form integrator going from the H1 finite element space to the Nedelec finite element space, resulting in the matrix $\overline{\overline{C}}_z$ multiplying $E_z$. The third term is 
$$
\label{eq:Ht6}
\iint_S \left[ \begin{array}{cc}
  0 & -1 \\
  1 & 0 \\
\end{array} \right]\overline{E}_t \cdot \overline{T}_t \,dS,
$$
which is implemented using MFEM's VectorFEMassIntegrator with a bilinear form integrator on the Nedelec finite element space, resulting in the matrix $\overline{\overline{Z}}_t$ multiplying $\overline{E}_t$. Together, the three matrices form a linear algebra problem of the standard form $\overline{\overline{A}}\,\overline{x}=\overline{b}$ given as
$$
j\overline{\overline{M}}_t \overline{H}_t = \overline{\overline{C}}_z \, E_z + \gamma\overline{\overline{Z}}_t \overline{E}_t,
$$
where the only unknown is $\overline{H}_t$ and $\overline{\overline{C}}_z E_z + \overline{\overline{Z}}_t \overline{E}_t$ multiplies out to a vector, allowing $\overline{H}_t$ to be solved using PETSc.
### $H_z\hat{z}$

Rearranging then applying the Galerkin procedure by multiplying through (\ref{eq:Hz1}) by a weight $T_z$ and integrating over the surface yields
$$
j\iint_S \omega\mu H_z T_z\,dS=-\iint_S (\nabla_t \times\overline{E}_t)\, T_z\,dS.
$$

Using H1 finite elements for $H_z$, the two terms can be converted to matrices using MFEM methods. The first term is
$$
\iint_S \omega\mu H_z T_z\,dS,
$$
which is implemented using MFEM's MassIntegrator with a bilinear form integrator over the H1 finite element space, resulting in the matrix $\overline{\overline{M}}_z$ multiplying $H_z$. The second term is 
$$
\iint_S (\nabla_t \times\overline{E}_t)\, T_z\,dS,
$$
which is implemented using MFEM's MixedScalarCurlIntegrator with a mixed bilinear form integrator going from the Nedelec finite element space to the H1 finite element space, resulting in the matrix $\overline{\overline{C}}_t$ multiplying $\overline{E}_t$. The two matrices form a linear algebra problem of the standard form $\overline{\overline{A}}\,\overline{x}=\overline{b}$ given as
$$
\label{eq:Hzlinearalgebra}
j\overline{\overline{M}}_z H_z = -\overline{\overline{C}}_t \, \overline{E}_t,
$$
where the only unknown is $H_z$ and $\overline{\overline{C}}_t \, \overline{E}_t$ multiplies out to a vector, allowing $H_z$ to be solved using PETSc.
## Conductor Loss Adder

The solution to the eigenvalue problem includes dielectric losses through the complex permittivity, but all boundary conditions are PEC or PMC, so no conductor losses are directly included in the result. Conductor losses must be calculated separately and added to the dielectric losses to get the total loss. The power dissipated in the conductors can be calculated as follow (Pozar):
$$
P_{\textnormal{conductor}}=\frac{1}{2}R_s\int_{\ell}|\overline{H}_t|d\ell,
$$
where $R_s$ is the surface resistance and the integration goes over all PEC boundary lines. The calculation is performed using MFEM boundary integrators on `VectorFEDomainLFIntegrator` with $\overline{H}_t$ and `DomainLFIntegrator` on $H_z$. Surface roughness is modeled by increasing the surface resistance using the cannon-ball model of surface roughness (Dmitriev-Zdorov).
## $\overline{\overline{T}}_v$ and $\overline{\overline{T}}_i$

Since all solutions produced by OpenParEM2D are for modes of a transmission line or waveguide, voltage and current calculations require integration paths customized for each mode. When a single mode is being simulated, the needed paths are generally well known. For higher-order modes, the required paths may not be well understood. A common multi-mode simulation is for multiconductor transmission lines found in printed circuit boards and semiconductor packages, and except for differential pairs, the needed integration paths for the modes are not known. For the special case of multi-conductor transmission lines, OpenParEM2D allows the definition of integration paths for the individual conductors then derives the needed paths for the modes.