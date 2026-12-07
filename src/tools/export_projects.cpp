/*! \file export_projects.cpp
*   \brief Write the MFEM meshes committed under projects/.
*/

#include "test/PlanarLine.hpp"
#include "test/RectangularWaveguide/Auxiliary.hpp"

#include <filesystem>
#include <iostream>
#include <vector>

namespace
{

mfem::Mesh Extrude(const mfem::Mesh &source, int layers, double length, int port1, int port2)
{
	const int vertices = source.GetNV();
	const int elements = source.GetNE();
	const int boundaries = source.GetNBE();
	auto mesh = mfem::Mesh(
		3, vertices * (layers + 1), elements * layers,
		boundaries * layers + 2 * elements, 3);
	for (int layer = 0; layer <= layers; ++layer)
	{
		const double z = length * static_cast<double>(layer) / layers;
		for (int vertex = 0; vertex < vertices; ++vertex)
		{
			const double *coordinates = source.GetVertex(vertex);
			mesh.AddVertex(coordinates[0], coordinates[1], z);
		}
	}
	auto index = [&](int vertex, int layer)
	{
		return layer * vertices + vertex;
	};
	for (int layer = 0; layer < layers; ++layer)
	{
		for (int element = 0; element < elements; ++element)
		{
			mfem::Array<int> verts;
			source.GetElementVertices(element, verts);
			mesh.AddHex(
				index(verts[0], layer), index(verts[1], layer),
				index(verts[2], layer), index(verts[3], layer),
				index(verts[0], layer + 1), index(verts[1], layer + 1),
				index(verts[2], layer + 1), index(verts[3], layer + 1),
				source.GetAttribute(element));
		}
		for (int boundary = 0; boundary < boundaries; ++boundary)
		{
			mfem::Array<int> verts;
			source.GetBdrElementVertices(boundary, verts);
			mesh.AddBdrQuad(
				index(verts[0], layer), index(verts[1], layer),
				index(verts[1], layer + 1), index(verts[0], layer + 1),
				source.GetBdrAttribute(boundary));
		}
	}
	for (int element = 0; element < elements; ++element)
	{
		mfem::Array<int> verts;
		source.GetElementVertices(element, verts);
		mesh.AddBdrQuad(
			index(verts[0], 0), index(verts[3], 0),
			index(verts[2], 0), index(verts[1], 0), port1);
		mesh.AddBdrQuad(
			index(verts[0], layers), index(verts[1], layers),
			index(verts[2], layers), index(verts[3], layers), port2);
	}
	mesh.FinalizeTopology(false);
	mesh.Finalize();
	return mesh;
}

void Save(const mfem::Mesh &mesh, const std::string &path)
{
	std::filesystem::create_directories(std::filesystem::path(path).parent_path());
	mesh.Save(path);
	std::cout << path << " elements " << mesh.GetNE()
		<< " boundary " << mesh.GetNBE() << "\n";
}

mfem::Mesh MicrostripSection()
{
	constexpr double height = 0.635e-3;
	constexpr double width = 0.610e-3;
	constexpr double half = 12.0e-3;
	constexpr double cover = 10.0e-3;
	constexpr double growth = 1.55;
	const double edge = 0.5 * width;
	auto positive = planar::GeometricNodes(0.0, edge, 8, growth, false);
	planar::AppendNodes(positive, planar::GeometricNodes(edge, half, 16, growth, true));
	auto spec = planar::CrossSection{};
	spec.x = planar::Mirror(positive);
	spec.y = planar::GeometricNodes(0.0, height, 8, growth, false);
	planar::AppendNodes(spec.y, planar::GeometricNodes(height, height + cover, 14, growth, true));
	spec.substrate_y0 = 0.0;
	spec.substrate_y1 = height;
	spec.slit_y = height;
	spec.slits.push_back({-edge, edge, planar::STRIP_LOWER, planar::STRIP_UPPER});
	spec.shield_attribute = planar::SHIELD;
	return planar::BuildCrossSection(spec);
}

mfem::Mesh CpwSection()
{
	constexpr double height = 1.0e-3;
	constexpr double width = 1.0e-3;
	constexpr double gap = 0.38e-3;
	constexpr double half = 20.0e-3;
	constexpr double air = 12.0e-3;
	constexpr double growth = 1.55;
	const double edge = 0.5 * width;
	const double gap_middle = edge + 0.5 * gap;
	const double ground = edge + gap;
	auto positive = planar::GeometricNodes(0.0, edge, 8, growth, false);
	planar::AppendNodes(positive, planar::GeometricNodes(edge, gap_middle, 8, growth, true));
	planar::AppendNodes(positive, planar::GeometricNodes(gap_middle, ground, 8, growth, false));
	planar::AppendNodes(positive, planar::GeometricNodes(ground, half, 14, growth, true));
	auto spec = planar::CrossSection{};
	spec.x = planar::Mirror(positive);
	spec.y = planar::GeometricNodes(-air, 0.0, 10, growth, false);
	planar::AppendNodes(spec.y, planar::GeometricNodes(0.0, height, 8, growth, false));
	planar::AppendNodes(spec.y, planar::GeometricNodes(height, height + air, 10, growth, true));
	spec.substrate_y0 = 0.0;
	spec.substrate_y1 = height;
	spec.slit_y = height;
	spec.slits.push_back({-edge, edge, planar::STRIP_LOWER, planar::STRIP_UPPER});
	spec.slits.push_back({-half, -ground, planar::SHIELD, planar::SHIELD});
	spec.slits.push_back({ground, half, planar::SHIELD, planar::SHIELD});
	spec.shield_attribute = planar::SHIELD;
	return planar::BuildCrossSection(spec);
}

mfem::Mesh CoaxSection()
{
	constexpr double inner = 1.0e-3;
	constexpr double outer = inner * 2.718281828459045;
	constexpr int radial = 8;
	constexpr int angular = 48;
	const int vertices = (radial + 1) * angular;
	auto mesh = mfem::Mesh(2, vertices, radial * angular, 2 * angular, 2);
	for (int ring = 0; ring <= radial; ++ring)
	{
		const double radius = inner + (outer - inner) * ring / static_cast<double>(radial);
		for (int angle = 0; angle < angular; ++angle)
		{
			const double theta = 2.0 * M_PI * angle / static_cast<double>(angular);
			mesh.AddVertex(radius * std::cos(theta), radius * std::sin(theta));
		}
	}
	for (int ring = 0; ring < radial; ++ring)
	{
		for (int angle = 0; angle < angular; ++angle)
		{
			const int next = (angle + 1) % angular;
			mesh.AddQuad(
				ring * angular + angle,
				(ring + 1) * angular + angle,
				(ring + 1) * angular + next,
				ring * angular + next,
				1);
		}
	}
	for (int angle = 0; angle < angular; ++angle)
	{
		const int next = (angle + 1) % angular;
		mesh.AddBdrSegment(angle, next, 1);
		mesh.AddBdrSegment(
			radial * angular + next, radial * angular + angle, 2);
	}
	mesh.FinalizeTopology(false);
	mesh.Finalize();
	return mesh;
}

} // namespace

int main()
{
	const std::string root = "projects";
	{
		auto mesh = WaveguideMeshTet({0.02286, 0.01016, 0.04}, {0.002, 0.002, 0.002});
		WaveguideBoundsMarkup(mesh);
		Save(mesh, root + "/wr90_te10/wr90_te10.mesh");
		Save(mesh, root + "/wr90_sweep/wr90_sweep.mesh");
	}
	{
		auto mesh = WaveguideMeshTet({0.02286, 0.01016, 0.004}, {0.0005, 0.0005, 0.002});
		WaveguideBoundsMarkup(mesh);
		Save(mesh, root + "/wr90_modes/wr90_modes.mesh");
	}
	{
		constexpr double width = 0.02286;
		constexpr double height = 0.01016;
		auto section = mfem::Mesh::MakeCartesian2D(
			24, 12, mfem::Element::QUADRILATERAL, false, width, height);
		for (int vertex = 0; vertex < section.GetNV(); ++vertex)
		{
			double *coordinates = section.GetVertex(vertex);
			coordinates[0] -= 0.5 * width;
			coordinates[1] -= 0.5 * height;
		}
		for (int boundary = 0; boundary < section.GetNBE(); ++boundary)
		{
			section.GetBdrElement(boundary)->SetAttribute(3);
		}
		section.SetAttributes();
		Save(Extrude(section, 4, 0.008, 10, 11), root + "/tm11/tm11.mesh");
	}
	{
		auto mesh = PartiallyFilledWaveguideMesh(
			{0.02, 0.009, 0.1}, {0.001, 0.0005, 0.002}, 0.0045);
		Save(mesh, root + "/part_filled_slab/part_filled_slab.mesh");
	}
	{
		auto mesh = PartiallyFilledWaveguideMesh(
			{0.02, 0.009, 0.004}, {0.0005, 0.0005, 0.002}, 0.0045);
		Save(mesh, root + "/part_filled_clone/part_filled_clone.mesh");
	}
	{
		auto mesh = PartiallyFilledWaveguideMesh(
			{0.02, 0.009, 0.02}, {0.002, 0.001, 0.002}, 0.0045);
		Save(mesh, root + "/part_filled_extract/part_filled_extract.mesh");
	}
	Save(Extrude(MicrostripSection(), 4, 0.010, 10, 11), root + "/microstrip/microstrip.mesh");
	Save(Extrude(CpwSection(), 2, 0.008, 10, 11), root + "/cpw/cpw.mesh");
	Save(Extrude(CoaxSection(), 4, 0.010, 10, 11), root + "/coax_tem/coax_tem.mesh");
	return 0;
}
