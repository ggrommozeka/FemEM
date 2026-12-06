/*! \file OperatorCache.hpp
*   \brief Frequency-independent blocks of a formulation.
*
*   A null pointer means the formulation does not have that block.
*   The cutoff problem has no gradient coupling and no scalar mass.
*   Pointers are not owned; the formulation owns the matrices.
*/

#pragma once

#include "mfem.hpp"

namespace femem::formulation
{

/*****************************************************************************/

/*! \class OperatorCache
*   \brief Non-owning view of the constant blocks.
*/
class OperatorCache
{
	public:

	/*! \brief True after AssembleConstant has stored the blocks. */
	bool Ready() const
	{
		return ready;
	}

	/*! \brief Curl-curl stiffness, coefficient 1/mu_r. */
	const mfem::HypreParMatrix *Stiffness() const
	{
		return stiffness;
	}

	/*! \brief Vector mass with the permittivity shape, without k0^2. */
	const mfem::HypreParMatrix *MassEpsilon() const
	{
		return mass_epsilon;
	}

	/*! \brief Vector mass with 1/mu_r. */
	const mfem::HypreParMatrix *MassMu() const
	{
		return mass_mu;
	}

	/*! \brief Mixed gradient coupling G from H1 into Nedelec. */
	const mfem::HypreParMatrix *GradientCoupling() const
	{
		return gradient;
	}

	/*! \brief Scalar diffusion of Ez, coefficient 1/mu_r. */
	const mfem::HypreParMatrix *ScalarStiffness() const
	{
		return scalar_stiffness;
	}

	/*! \brief Scalar mass of Ez with the permittivity shape, without k0^2. */
	const mfem::HypreParMatrix *ScalarMass() const
	{
		return scalar_mass;
	}

	/*! \brief Replace the whole view. Matrices are not owned. */
	void Reset
	(
		const mfem::HypreParMatrix *stiffness_,
		const mfem::HypreParMatrix *mass_epsilon_,
		const mfem::HypreParMatrix *mass_mu_,
		const mfem::HypreParMatrix *gradient_,
		const mfem::HypreParMatrix *scalar_stiffness_,
		const mfem::HypreParMatrix *scalar_mass_,
		bool ready_
	)
	{
		stiffness = stiffness_;
		mass_epsilon = mass_epsilon_;
		mass_mu = mass_mu_;
		gradient = gradient_;
		scalar_stiffness = scalar_stiffness_;
		scalar_mass = scalar_mass_;
		ready = ready_;
	}

	private:

	bool ready = false; //!< constant blocks have been assembled
	const mfem::HypreParMatrix *stiffness = nullptr;
	const mfem::HypreParMatrix *mass_epsilon = nullptr;
	const mfem::HypreParMatrix *mass_mu = nullptr;
	const mfem::HypreParMatrix *gradient = nullptr;
	const mfem::HypreParMatrix *scalar_stiffness = nullptr;
	const mfem::HypreParMatrix *scalar_mass = nullptr;
};

/*****************************************************************************/

} // namespace femem::formulation
