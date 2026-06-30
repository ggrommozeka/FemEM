#pragma ones

#include "mfem.hpp"

#include <format>

/*****************************************************************************/

mfem::Mesh WaveguideMeshHex
(
    std::array<double, 3> size,
    std::array<double, 3> step
)
{
    // Get waveguide size along axes:
    auto Lx = size[0];
    auto Ly = size[1];
    auto Lz = size[2];

    // Get mesh size along axes:
    auto hx = step[0];
    auto hy = step[1];
    auto hz = step[2];

    // Calculate number of cells:
    int nx = static_cast<int>(Lx / hx);
    int ny = static_cast<int>(Ly / hy);
    int nz = static_cast<int>(Lz / hz);

    auto cartesian_mesh = mfem::Mesh::MakeCartesian3D
    (
        nx, ny, nz, 
        mfem::Element::HEXAHEDRON, 
        Lx, Ly, Lz
    );     

    // Sweep vertices to make mesh centered to the origin:
	for (int i = 0; i < cartesian_mesh.GetNV(); i++)
	{
		double* v = cartesian_mesh.GetVertex(i);
		v[0] -= Lx / 2; // Сдвиг по X
		v[1] -= Ly / 2; // Сдвиг по Y
		v[2] -= Lz / 2; // Сдвиг по Z
	}

    return cartesian_mesh;
}

/*****************************************************************************/

mfem::Mesh WaveguideMeshTet
(
    std::array<double, 3> size,
    std::array<double, 3> step
)
{
    auto cartesian_mesh = WaveguideMeshHex(size, step);

    auto tetrahedral_mesh = mfem::Mesh::MakeSimplicial(cartesian_mesh);

    return tetrahedral_mesh;
}

/*****************************************************************************/

void WaveguideBoundsMarkup(mfem::Mesh& mesh)
{
    auto z_min = std::numeric_limits<double>::max();
	auto z_max = std::numeric_limits<double>::lowest();

    // Find zmin, zmax:
	for (int i = 0; i < mesh.GetNV(); i++)
    {
		auto v = mesh.GetVertex(i);
		auto z = v[2];  // z-coord of vertex

		// Update z_min и z_max:
		if (z < z_min) z_min = z;
		if (z > z_max) z_max = z;
	}

    // Iterate over boundary elements:
	for (int i = 0; i < mesh.GetNBE(); i++) 
    {
		// Get boundary element:
		auto element = mesh.GetBdrElement(i);

		// Get boundary element vertices:
		auto vertices = mfem::Array<int>{};
		mesh.GetBdrElementVertices(i, vertices);

		// Check if element on z_min/z_max: 
		auto is_z_min = true;
		auto is_z_max = true;

		for (int j = 0; j < vertices.Size(); j++) 
        {
			auto v = mesh.GetVertex(vertices[j]);
			auto z = v[2]; 

			if (std::abs(z - z_min) > 1e-10)
            {
                is_z_min = false;
            }

			if (std::abs(z - z_max) > 1e-10)
            {
                is_z_max = false;
            } 
		}

		// Set boundary attributes:
		if (is_z_min)
		{
			mesh.GetBdrElement(i)->SetAttribute(1);  // z = z_min
		} 
        else if (is_z_max)
		{
			mesh.GetBdrElement(i)->SetAttribute(2);  // z = z_max
		}
        else
		{
			mesh.GetBdrElement(i)->SetAttribute(3);  // PEC
		}
	}

	// Update mesh:
	mesh.SetAttributes();
}

/*****************************************************************************/

template<typename T> std::string ToString
(
    const mfem::Array<T>& array
)
{
    std::string_view sep = ", ";
    std::string_view brackets = "[]";

    if (array.IsEmpty())
        return std::string(brackets);

    std::string s;
    s += brackets.front();

    for (int i = 0; i < array.Size(); ++i)
    {
        if (i > 0)
            s += sep;

        s += std::format("{}", array[i]);
    }

    s += brackets.back();

    return s;
}

/*****************************************************************************/
