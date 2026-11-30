/*! \file Auxiliary.hpp
*   \brief Auxiliary helper functions for rectangular waveguide tests.
*
*   Mesh construction and boundary markup, port eigenmode analysis
*   (block 2x2 real formulation, SLEPc) and S-parameter computation
*   (3D FEM with port ABC and mode projection).
*/

#pragma once

#include "mfem.hpp"

#include <array>
#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

#include <petscksp.h>
#include <slepceps.h>

/*****************************************************************************/

/*! \brief Generate a rectangular waveguide mesh (tets).
*
*  Creates a uniform tetrahedral mesh centered at the origin.
*  \param size   {Lx, Ly, Lz}
*  \param step   {hx, hy, hz}
*/
inline mfem::Mesh WaveguideMeshTet
(
    std::array<double, 3> size,
    std::array<double, 3> step
)
{
    double Lx = size[0], Ly = size[1], Lz = size[2];
    double hx = step[0], hy = step[1], hz = step[2];
    int nx = std::max(1, (int)(Lx / hx));
    int ny = std::max(1, (int)(Ly / hy));
    int nz = std::max(1, (int)(Lz / hz));

    mfem::Mesh mesh = mfem::Mesh::MakeCartesian3D
    (
        nx, ny, nz, mfem::Element::TETRAHEDRON, Lx, Ly, Lz
    );

    // Shift to center at origin
    for (int i = 0; i < mesh.GetNV(); i++)
    {
        double *v = mesh.GetVertex(i);
        v[0] -= Lx / 2;
        v[1] -= Ly / 2;
        v[2] -= Lz / 2;
    }

    return mesh;
}

/*****************************************************************************/

/*! \brief Set boundary attributes for waveguide.
*
*  Attributes: 1 = port1 (z = −Lz/2), 2 = port2 (z = +Lz/2), 3 = walls.
*/
inline void WaveguideBoundsMarkup(mfem::Mesh &mesh)
{
    // Determine Lz from vertices
    double zmin = 1e30, zmax = -1e30;
    for (int i = 0; i < mesh.GetNV(); i++)
    {
        const double *v = mesh.GetVertex(i);
        zmin = std::min(zmin, v[2]);
        zmax = std::max(zmax, v[2]);
    }

    // Tolerance for floating-point comparison
    double eps = 1e-12 * (zmax - zmin);

    for (int i = 0; i < mesh.GetNBE(); i++)
    {
        mfem::Element *el = mesh.GetBdrElement(i);
        mfem::Array<int> verts;
        el->GetVertices(verts);
        bool on_zmin = true, on_zmax = true;
        for (int j = 0; j < verts.Size(); j++)
        {
            const double *v = mesh.GetVertex(verts[j]);
            if (std::abs(v[2] - zmin) > eps) on_zmin = false;
            if (std::abs(v[2] - zmax) > eps) on_zmax = false;
        }
        if (on_zmin)      el->SetAttribute(1);
        else if (on_zmax) el->SetAttribute(2);
        else              el->SetAttribute(3);
    }
}

/*****************************************************************************/

/*! \brief Generate a partially-filled rectangular waveguide mesh (tets).
*
*  Creates a uniform tetrahedral mesh centered at the origin, with two
*  volume material regions separated by the y-coordinate, and marks
*  the boundary of the waveguide.
*
*  Volume attributes:
*    1 — lower region  (y ∈ [−b/2, slab_thickness − b/2])
*    2 — upper region  (y ∈ [slab_thickness − b/2, +b/2])
*
*  Boundary attributes (via WaveguideBoundsMarkup):
*    1 — port1 (z = −L/2), 2 — port2 (z = +L/2), 3 — walls
*
*  \param size            {a, b, L} waveguide cross-section and length [m]
*  \param step            {hx, hy, hz} mesh spacing [m]
*  \param slab_thickness  thickness of the lower material region along y [m]
*
*  OpenParEM / Harrington defaults (if used by callers):
*    a = 0.02 m, b = 0.009 m, slab_thickness = 0.0045 m,
*    L = 0.1 m (OpenParEM3D), εr = {2.45, 1}.
*  WR-90 air-filled validation: a = 0.02286, b = 0.01016, L = 0.04,
*  slab_thickness = b/2 (two equal regions, both εr = 1).
*/
inline mfem::Mesh PartiallyFilledWaveguideMesh
(
    std::array<double, 3> size,
    std::array<double, 3> step,
    double slab_thickness
)
{
    double width = size[0];
    double height = size[1];
    double length = size[2];
    double thickness = slab_thickness;

    double hx = step[0], hy = step[1], hz = step[2];
    int nx = std::max(1, (int)(width / hx));
    int ny = std::max(1, (int)(height / hy));
    int nz = std::max(1, (int)(length / hz));

    mfem::Mesh mesh = mfem::Mesh::MakeCartesian3D
    (
        nx, ny, nz, mfem::Element::TETRAHEDRON, width, height, length
    );

    // Shift to center at origin
    for (int i = 0; i < mesh.GetNV(); i++)
    {
        double *v = mesh.GetVertex(i);
        v[0] -= width / 2;
        v[1] -= height / 2;
        v[2] -= length / 2;
    }

    // Volume attributes: 1 = lower (slab), 2 = upper (air)
    double y_boundary = thickness - height / 2;
    for (int e = 0; e < mesh.GetNE(); e++)
    {
        mfem::Element *el = mesh.GetElement(e);
        mfem::Array<int> verts;
        el->GetVertices(verts);
        double y_sum = 0.0;
        for (int j = 0; j < verts.Size(); j++)
        {
            y_sum += mesh.GetVertex(verts[j])[1];
        }
        double y_centroid = y_sum / verts.Size();
        el->SetAttribute((y_centroid < y_boundary) ? 1 : 2);
    }

    // Boundary attributes: 1 = port1, 2 = port2, 3 = walls
    WaveguideBoundsMarkup(mesh);

    return mesh;
}

/*****************************************************************************/

/*****************************************************************************/

/*! \brief Speed of light in vacuum, m/s. */
static constexpr double LIGHT_SPEED = 299792458.0;

/*****************************************************************************/

/*! \brief Normalized (sorted) pair of vertex indices identifying an edge.
*/
using EdgeKey = std::pair<int, int>;

/*! \brief Make a normalized edge key from two vertex indices.
*/
inline EdgeKey MakeEdgeKey(int a, int b)
{
    return (a < b) ? EdgeKey{a, b} : EdgeKey{b, a};
}

/*****************************************************************************/

/*! \brief Extract a standalone 2D triangular mesh of one marked port.
*
*  Analyzes the boundary of the 3D tetrahedral mesh, collects the boundary
*  triangles carrying `port_attr` and builds a new 2D mesh from them
*  manually (embedded into the 3D space of the parent).
*
*  Attribute handling:
*    - every port triangle inherits the attribute of the adjacent volume
*      element, so piecewise materials remain distinguishable on the
*      cross-section;
*    - perimeter edges (edges used by exactly one port triangle) become
*      boundary segments; each segment inherits the attribute of the parent
*      boundary element containing that edge (waveguide walls), with
*      fallback attribute 1 when no such parent element exists.
*
*  \param mesh      serial 3D volume mesh with marked ports
*  \param port_attr boundary attribute of the port to extract
*  \return 2D triangular mesh of the port (spaceDim = 3)
*/
inline mfem::Mesh ExtractPortMesh(const mfem::Mesh &mesh, int port_attr)
{
    // Collect the boundary elements carrying the port attribute
    std::vector<int> port_bdr;
    for (int i = 0; i < mesh.GetNBE(); i++)
    {
        if (mesh.GetBdrAttribute(i) == port_attr)
        {
            port_bdr.push_back(i);
        }
    }
    MFEM_VERIFY(!port_bdr.empty(), "ExtractPortMesh(): port attribute "
                << port_attr << " not found on the mesh boundary.");

    // Gather port triangles as parent vertex triples with material attrs
    std::vector<std::array<int, 3>> tri_parent(port_bdr.size());
    std::vector<int> tri_attr(port_bdr.size());
    for (size_t t = 0; t < port_bdr.size(); t++)
    {
        mfem::Array<int> verts;
        mesh.GetBdrElementVertices(port_bdr[t], verts);

        int vol_el = 0, info = 0;
        mesh.GetBdrElementAdjacentElement(port_bdr[t], vol_el, info);

        for (int j = 0; j < verts.Size(); j++)
        {
            tri_parent[t][j] = verts[j];
        }
        tri_attr[t] = mesh.GetAttribute(vol_el);
    }

    // Deduplicate vertices: map parent index -> new index
    std::unordered_map<int, int> vertex_map;
    std::vector<int> parent_of_new;
    auto NewVertex = [&](int parent_v) -> int
    {
        auto it = vertex_map.find(parent_v);
        if (it != vertex_map.end())
        {
            return it->second;
        }
        int new_index = (int)parent_of_new.size();
        vertex_map.emplace(parent_v, new_index);
        parent_of_new.push_back(parent_v);
        return new_index;
    };

    std::vector<std::array<int, 3>> tri_new(tri_parent.size());
    for (size_t t = 0; t < tri_parent.size(); t++)
    {
        for (int j = 0; j < 3; j++)
        {
            tri_new[t][j] = NewVertex(tri_parent[t][j]);
        }
    }

    // Perimeter edges are used by exactly one port triangle
    std::map<EdgeKey, int> edge_count;
    for (const auto &tv : tri_new)
    {
        for (int j = 0; j < 3; j++)
        {
            edge_count[MakeEdgeKey(tv[j], tv[(j + 1) % 3])]++;
        }
    }
    int num_segments = 0;
    for (const auto &[edge, count] : edge_count)
    {
        if (count == 1)
        {
            num_segments++;
        }
    }

    // Map every parent boundary edge to its boundary element attribute,
    // so perimeter segments can inherit the wall marking
    std::map<EdgeKey, int> parent_edge_attr;
    for (int i = 0; i < mesh.GetNBE(); i++)
    {
        if (mesh.GetBdrAttribute(i) == port_attr)
        {
            continue;
        }
        mfem::Array<int> verts;
        mesh.GetBdrElementVertices(i, verts);
        for (int j = 0; j < verts.Size(); j++)
        {
            parent_edge_attr[MakeEdgeKey(verts[j], verts[(j + 1) % verts.Size()])] =
                mesh.GetBdrAttribute(i);
        }
    }

    // Build the 2D mesh embedded into the 3D space of the parent
    mfem::Mesh port
    (
        2,
        (int)parent_of_new.size(),
        (int)tri_new.size(),
        num_segments,
        3
    );

    for (int v : parent_of_new)
    {
        const double *coord = mesh.GetVertex(v);
        port.AddVertex(coord[0], coord[1], coord[2]);
    }
    for (size_t t = 0; t < tri_new.size(); t++)
    {
        port.AddTriangle
        (
            tri_new[t][0], tri_new[t][1], tri_new[t][2], tri_attr[t]
        );
    }
    for (const auto &[edge, count] : edge_count)
    {
        if (count != 1)
        {
            continue;
        }
        int attr = 1; // fallback when no parent wall carries this edge
        EdgeKey parent_edge = MakeEdgeKey
        (
            parent_of_new[edge.first], parent_of_new[edge.second]
        );
        if (auto it = parent_edge_attr.find(parent_edge);
            it != parent_edge_attr.end())
        {
            attr = it->second;
        }
        port.AddBdrSegment(edge.first, edge.second, attr);
    }

    port.FinalizeTriMesh(1, 0, true);
    port.SetAttributes();

    return port;
}

/*****************************************************************************/

/*! \brief Extract standalone 2D meshes of all marked ports.
*
*  Discovers every unique boundary attribute of the 3D mesh and extracts
*  a separate 2D triangular mesh for each one (see ExtractPortMesh).
*  The caller selects ports or walls by key.
*
*  \param mesh serial 3D volume mesh with marked boundary
*  \return map: boundary attribute -> 2D mesh of that surface
*/
inline std::map<int, mfem::Mesh> ExtractPortMeshes(const mfem::Mesh &mesh)
{
    std::set<int> attrs;
    for (int i = 0; i < mesh.GetNBE(); i++)
    {
        attrs.insert(mesh.GetBdrAttribute(i));
    }

    std::map<int, mfem::Mesh> ports;
    for (int attr : attrs)
    {
        ports.emplace(attr, ExtractPortMesh(mesh, attr));
    }
    return ports;
}

/*****************************************************************************/

/*! \brief Quantized centroid key of a mesh element (by its vertex list).
 *
 *  Both the port mesh and the volume mesh store identical vertex
 *  coordinates, so rounding the element centroid to a fine grid (1e-10 m)
 *  yields a robust geometric identifier independent of any internal MFEM
 *  element-id mapping.
 */
using CentroidKey = std::tuple<long long, long long, long long>;

inline CentroidKey MakeCentroidKey
(
    const mfem::Mesh &mesh,
    const mfem::Array<int> &verts
)
{
    double c[3] = {0.0, 0.0, 0.0};
    for (int j = 0; j < verts.Size(); j++)
    {
        const double *v = mesh.GetVertex(verts[j]);
        c[0] += v[0];
        c[1] += v[1];
        c[2] += v[2];
    }
    const double q = 1e-10;
    return
    {
        (long long)std::llround(c[0] / verts.Size() / q),
        (long long)std::llround(c[1] / verts.Size() / q),
        (long long)std::llround(c[2] / verts.Size() / q)
    };
}

/*****************************************************************************/

/*! \brief Pair every port element with its parent boundary element.
 *
 *  The standalone port mesh reuses the volume boundary triangles verbatim
 *  (only vertex numbering differs), so each port element has exactly one
 *  parent boundary element with the same centroid. Matching is done on
 *  quantized centroids, independent of any internal MFEM id map.
 *
 *  \param pmesh     parallel volume mesh with marked ports
 *  \param port      parallel port mesh extracted from the same volume mesh
 *  \param port_attr boundary attribute of the port in the volume mesh
 *  \return map: port element index -> parent boundary element index
 */
inline std::map<int, int> PairPortFaces
(
    const mfem::ParMesh &pmesh,
    const mfem::ParMesh &port,
    int port_attr
)
{
    std::map<CentroidKey, int> parent_faces;
    for (int b = 0; b < pmesh.GetNBE(); b++)
    {
        if (pmesh.GetBdrAttribute(b) != port_attr) continue;
        mfem::Array<int> verts;
        pmesh.GetBdrElementVertices(b, verts);
        parent_faces.emplace(MakeCentroidKey(pmesh, verts), b);
    }

    std::map<int, int> pairing;
    for (int p = 0; p < port.GetNE(); p++)
    {
        mfem::Array<int> verts;
        port.GetElementVertices(p, verts);
        auto it = parent_faces.find(MakeCentroidKey(port, verts));
        MFEM_VERIFY(it != parent_faces.end(),
                    "PairPortFaces(): no parent face for a port element.");
        pairing.emplace(p, it->second);
    }
    return pairing;
}

/*****************************************************************************/

/*! \brief Copy a port eigenmode onto the 3D Nédélec space.
 *
 *  For every paired (port element, parent boundary element) the local
 *  edge dofs are matched by their endpoint coordinates and copied with the
 *  proper orientation sign. The tangential trace of an order-1 Nédélec
 *  field on a triangle is represented exactly, so the result reproduces
 *  the mode on the port surface and vanishes elsewhere.
 *
 *  \param pmesh     parallel volume mesh
 *  \param fespace   3D Nédélec space (order 1)
 *  \param port      parallel port mesh
 *  \param fes_port  Nédélec space on the port (order 1)
 *  \param pairing   port element -> parent boundary element map
 *  \param mode_r    real part of the mode (port space)
 *  \param mode_i    imaginary part of the mode (port space)
 *  \param out_r     real part of the mode in the 3D space
 *  \param out_i     imaginary part of the mode in the 3D space
 */
inline void ModeTo3D
(
    const mfem::ParMesh &pmesh,
    mfem::ParFiniteElementSpace &fespace,
    const mfem::ParMesh &port,
    mfem::ParFiniteElementSpace &fes_port,
    const std::map<int, int> &pairing,
    const mfem::ParGridFunction &mode_r,
    const mfem::ParGridFunction &mode_i,
    mfem::ParGridFunction &out_r,
    mfem::ParGridFunction &out_i
)
{
    out_r = 0.0;
    out_i = 0.0;

    const double eps = 1e-12;

    auto match_pt = [&](const double a[3], const double b[3]) -> bool
    {
        return std::abs(a[0] - b[0]) < eps &&
               std::abs(a[1] - b[1]) < eps &&
               std::abs(a[2] - b[2]) < eps;
    };

    for (const auto &entry : pairing)
    {
        int p = entry.first;
        int b = entry.second;

        mfem::Array<int> v3, vp;
        pmesh.GetBdrElementVertices(b, v3);
        port.GetElementVertices(p, vp);
        MFEM_VERIFY(v3.Size() == 3 && vp.Size() == 3,
                    "ModeTo3D(): triangular elements expected.");

        double vc3[3][3], vcp[3][3];
        for (int k = 0; k < 3; k++)
        {
            for (int d = 0; d < 3; d++)
            {
                vc3[k][d] = pmesh.GetVertex(v3[k])[d];
                vcp[k][d] = port.GetVertex(vp[k])[d];
            }
        }

        mfem::Array<int> vdp, vd3;
        fes_port.GetElementVDofs(p, vdp);
        fespace.GetBdrElementVDofs(b, vd3);
        MFEM_VERIFY(vdp.Size() == 3 && vd3.Size() == 3,
                    "ModeTo3D(): three edge dofs expected per element.");

        mfem::Vector port_r(3), port_i(3), three_r(3), three_i(3);
        mode_r.GetSubVector(vdp, port_r);
        mode_i.GetSubVector(vdp, port_i);

        // Local reference edge k uses local vertices (k, (k+1)%3) in both
        // meshes; match the physical edges by endpoint coordinates.
        for (int k3 = 0; k3 < 3; k3++)
        {
            int a = k3, bb = (k3 + 1) % 3;
            const double *pa = vc3[a];
            const double *pb = vc3[bb];

            int kp = -1, flip = 0;
            for (int q = 0; q < 3; q++)
            {
                int c = q, dd = (q + 1) % 3;
                if (match_pt(vcp[c], pa) && match_pt(vcp[dd], pb))
                {
                    kp = q; flip = 1; break;
                }
                if (match_pt(vcp[c], pb) && match_pt(vcp[dd], pa))
                {
                    kp = q; flip = -1; break;
                }
            }
            MFEM_VERIFY(kp >= 0, "ModeTo3D(): cannot match an edge.");

            three_r[k3] = flip * port_r[kp];
            three_i[k3] = flip * port_i[kp];
        }

        // SetSubVector writes only locally-owned dofs and applies orientation
        // internally; shared edges receive the same physical value twice.
        out_r.SetSubVector(vd3, three_r);
        out_i.SetSubVector(vd3, three_i);
    }
}

/*****************************************************************************/

/*! \brief Extract a 3D tangential trace onto a standalone port mesh.
 *
 *  This is the inverse order-1 Nedelec mapping of ModeTo3D. It uses the same
 *  geometric face pairing and explicit physical-edge orientation matching,
 *  without requiring ParSubMesh.
 */
inline void ModeFrom3D
(
    const mfem::ParMesh &pmesh,
    mfem::ParFiniteElementSpace &fespace,
    const mfem::ParMesh &port,
    mfem::ParFiniteElementSpace &fes_port,
    const std::map<int, int> &pairing,
    const mfem::ParGridFunction &field_r,
    const mfem::ParGridFunction &field_i,
    mfem::ParGridFunction &out_r,
    mfem::ParGridFunction &out_i
)
{
    out_r = 0.0;
    out_i = 0.0;

    const double eps = 1e-12;
    auto match = [&](const double a[3], const double b[3])
    {
        return std::abs(a[0] - b[0]) < eps &&
               std::abs(a[1] - b[1]) < eps &&
               std::abs(a[2] - b[2]) < eps;
    };

    for (const auto &[p, b] : pairing)
    {
        mfem::Array<int> volume_vertices, port_vertices;
        pmesh.GetBdrElementVertices(b, volume_vertices);
        port.GetElementVertices(p, port_vertices);
        MFEM_VERIFY
        (
            volume_vertices.Size() == 3 && port_vertices.Size() == 3,
            "ModeFrom3D(): triangular elements expected."
        );

        double volume_coordinates[3][3], port_coordinates[3][3];
        for (int k = 0; k < 3; ++k)
        {
            for (int d = 0; d < 3; ++d)
            {
                volume_coordinates[k][d] =
                    pmesh.GetVertex(volume_vertices[k])[d];
                port_coordinates[k][d] =
                    port.GetVertex(port_vertices[k])[d];
            }
        }

        mfem::Array<int> volume_dofs, port_dofs;
        fespace.GetBdrElementVDofs(b, volume_dofs);
        fes_port.GetElementVDofs(p, port_dofs);
        MFEM_VERIFY
        (
            volume_dofs.Size() == 3 && port_dofs.Size() == 3,
            "ModeFrom3D(): three edge dofs expected per element."
        );

        mfem::Vector volume_r(3), volume_i(3), port_r(3), port_i(3);
        field_r.GetSubVector(volume_dofs, volume_r);
        field_i.GetSubVector(volume_dofs, volume_i);

        for (int kp = 0; kp < 3; ++kp)
        {
            const double *first = port_coordinates[kp];
            const double *second = port_coordinates[(kp + 1) % 3];
            int matched = -1;
            int sign = 0;
            for (int k3 = 0; k3 < 3; ++k3)
            {
                const double *start = volume_coordinates[k3];
                const double *end = volume_coordinates[(k3 + 1) % 3];
                if (match(start, first) && match(end, second))
                {
                    matched = k3;
                    sign = 1;
                    break;
                }
                if (match(start, second) && match(end, first))
                {
                    matched = k3;
                    sign = -1;
                    break;
                }
            }
            MFEM_VERIFY(matched >= 0, "ModeFrom3D(): cannot match an edge.");
            port_r[kp] = sign * volume_r[matched];
            port_i[kp] = sign * volume_i[matched];
        }

        out_r.SetSubVector(port_dofs, port_r);
        out_i.SetSubVector(port_dofs, port_i);
    }
}

/*****************************************************************************/

/*! \brief Generate a list of frequencies from start to end with given step.
*/
inline std::vector<double> LinspaceFreqs
(
    double start,
    double end,
    double step
)
{
    std::vector<double> freqs;
    for (double f = start; f <= end + 1e-12; f += step)
    {
        freqs.push_back(f);
    }
    return freqs;
}

/*****************************************************************************/

/*! \brief Compute voltage integral V = ∫ E·dl on the port.
*
*  Vertical path at x=0, y=-b/2 → +b/2, integrates Ey component
*  (per the TE10 field definition where Ey is dominant).
*  Uses point sampling via FindPoints + trapezoidal rule.
*/
inline void ComputeVoltage
(
    std::complex<double> &V,
    mfem::ParGridFunction &gf_r,
    mfem::ParGridFunction &gf_i,
    double a,
    double b,
    double z_port,
    mfem::ParMesh &pmesh
)
{
    int npts = 201;
    double dy = b / (npts - 1);
    mfem::DenseMatrix pt_mat(3, npts);
    for (int j = 0; j < npts; j++)
    {
        pt_mat(0, j) = 0.0;
        pt_mat(1, j) = -b/2 + j * dy;
        pt_mat(2, j) = z_port;
    }

    mfem::Array<int> elem_id;
    mfem::Array<mfem::IntegrationPoint> ips;
    pmesh.FindPoints(pt_mat, elem_id, ips, false);

    double Vr = 0.0, Vi = 0.0;
    for (int j = 0; j < npts; j++)
    {
        if (elem_id[j] < 0) continue;

        mfem::Vector Er, Ei;
        gf_r.GetVectorValue(elem_id[j], ips[j], Er);
        gf_i.GetVectorValue(elem_id[j], ips[j], Ei);

        double coeff = (j == 0 || j == npts - 1) ? 0.5 * dy : dy;
        if (Er.Size() >= 2)
        {
            Vr += Er[1] * coeff;
            Vi += Ei[1] * coeff;
        }
    }

    MPI_Comm comm = pmesh.GetComm();
    MPI_Allreduce(MPI_IN_PLACE, &Vr, 1, MPI_DOUBLE, MPI_SUM, comm);
    MPI_Allreduce(MPI_IN_PLACE, &Vi, 1, MPI_DOUBLE, MPI_SUM, comm);

    V = std::complex<double>(Vr, Vi);
}

/*****************************************************************************/

/*! \brief Modal voltage amplitude V_field / V_mode on a port face. */
inline std::complex<double> VoltageAmplitude
(
    mfem::ParGridFunction &er,
    mfem::ParGridFunction &ei,
    mfem::ParGridFunction &mode_r,
    mfem::ParGridFunction &mode_i,
    double a,
    double b,
    double z_port,
    mfem::ParMesh &pmesh
)
{
    std::complex<double> vt, vm;
    ComputeVoltage(vt, er, ei, a, b, z_port, pmesh);
    ComputeVoltage(vm, mode_r, mode_i, a, b, z_port, pmesh);
    if (std::abs(vm) > 0.0)
    {
        return vt / vm;
    }
    return std::complex<double>(0.0, 0.0);
}

/*****************************************************************************/

/*! \brief Compute Poynting flux Pz = ½ ∫ (E × H*)·ẑ dS on the port.
*
*  Uses the simplified formula (Eq. 16 from the theory doc):
*  Pz = 0.5 * conj(gamma/(j·ω·μ₀)) * ∫ |E_t|² dS
*  avoiding explicit H-field evaluation.
*/
inline void ComputePz
(
    std::complex<double> &Pz,
    mfem::ParGridFunction &gf_r,
    mfem::ParGridFunction &gf_i,
    std::complex<double> gamma,
    double freq,
    mfem::ParFiniteElementSpace &fespace,
    mfem::ParMesh &pmesh
)
{
    double MU0 = 4.0 * M_PI * 1e-7;
    double omega = 2.0 * M_PI * freq;

    // prefactor = conj(gamma / (j * omega * MU0))
    std::complex<double> j(0.0, 1.0);
    std::complex<double> pref =
        std::conj(gamma / (j * omega * MU0));

    double norm2 = 0.0;

    for (int e = 0; e < pmesh.GetNE(); e++)
    {
        mfem::ElementTransformation *tr =
            pmesh.GetElementTransformation(e);
        const mfem::FiniteElement &fe = *fespace.GetFE(e);
        int int_order = 2 * fe.GetOrder() + 3;
        const mfem::IntegrationRule &ir =
            mfem::IntRules.Get(tr->GetGeometryType(), int_order);

        for (int q = 0; q < ir.GetNPoints(); q++)
        {
            const mfem::IntegrationPoint &ip = ir.IntPoint(q);
            tr->SetIntPoint(&ip);

            mfem::Vector Er, Ei;
            gf_r.GetVectorValue(e, ip, Er);
            gf_i.GetVectorValue(e, ip, Ei);

            if (Er.Size() < 3) continue;

            double w = ip.weight * tr->Weight();
            norm2 += (Er[0]*Er[0] + Ei[0]*Ei[0]
                   +  Er[1]*Er[1] + Ei[1]*Ei[1]) * w;
        }
    }

    MPI_Comm comm = pmesh.GetComm();
    MPI_Allreduce(MPI_IN_PLACE, &norm2, 1, MPI_DOUBLE, MPI_SUM, comm);

    // Pz = 0.5 * conj(gamma / (j·ω·μ₀)) * ∫ |E_t|² dS
    Pz = 0.5 * pref * norm2;
}

/*****************************************************************************/

/*! \brief Complex eigenvalue analysis on a 2D port cross-section.
*
*  Solves curl-curl eigenproblem on port submesh using SLEPc shift-invert
*  spectral transformation around `target`.
*
*  \param[out] eigenvalues      Found eigenvalues (ne × 1)
*  \param mode                  Number of requested eigenvalues
*  \param buffer                Extra eigenvalues to help convergence
*  \param target                Target shift for shift-invert
*  \param freq                  Operating frequency (Hz)
*  \param epsilonr              Relative permittivity
*  \param tanloss               Loss tangent
*  \param waveguide_width       Width of waveguide (for kc threshold)
*  \param[out] initial_space    Eigenvectors as PetscParVectors
*  \param fespace               Port FE space
*  \param pmesh                 Port mesh
*/
inline void PatternAnalysisAll(
    std::vector<std::complex<double>> &eigenvalues,
    int mode,
    int buffer,
    double target,
    double freq,
    double epsilonr,
    double tanloss,
    double waveguide_width,
    std::vector<mfem::PetscParVector*> &initial_space,
    mfem::ParFiniteElementSpace &fespace,
    mfem::ParMesh &pmesh)
{
    MPI_Comm comm = pmesh.GetComm();
    int myrank, nranks;
    MPI_Comm_rank(comm, &myrank);
    MPI_Comm_size(comm, &nranks);

    for (auto *v : initial_space)
    {
        delete v;
    }
    initial_space.clear();

    int nlocal = fespace.GetTrueVSize();
    HYPRE_BigInt *tdof_offsets = fespace.GetTrueDofOffsets();

    mfem::Array<int> ess_bdr;
    if (pmesh.bdr_attributes.Size())
    {
        ess_bdr.SetSize(pmesh.bdr_attributes.Max());
        ess_bdr = 1;
    }

    mfem::ComplexOperator::Convention conv =
        mfem::ComplexOperator::HERMITIAN;
    mfem::ParSesquilinearForm a(&fespace, conv);
    mfem::ParSesquilinearForm b(&fespace, conv);

    mfem::ConstantCoefficient inv_mur(1.0);
    a.AddDomainIntegrator(
        new mfem::CurlCurlIntegrator(inv_mur), NULL);
    a.Assemble();
    a.real().EliminateEssentialBCDiag(ess_bdr, 1.0);
    a.imag().EliminateEssentialBCDiag(ess_bdr, 1.0);
    a.Finalize();

    mfem::ConstantCoefficient one(1.0);
    b.AddDomainIntegrator(
        new mfem::VectorFEMassIntegrator(one), nullptr);
    b.Assemble();
    mfem::Array<int> ess_tdofs;
    if (ess_bdr.Size() > 0)
    {
        fespace.GetEssentialTrueDofs(ess_bdr, ess_tdofs);
    }
    if (ess_tdofs.Size() > 0)
    {
        b.real().EliminateEssentialBCDiag(ess_bdr, 0.0);
        b.imag().EliminateEssentialBCDiag(ess_bdr, 0.0);
    }
    b.Finalize();

    mfem::HypreParMatrix *K = a.real().ParallelAssemble();
    mfem::HypreParMatrix *M = b.real().ParallelAssemble();

    mfem::PetscParMatrix pK(K);
    mfem::PetscParMatrix pM(M);

    Mat raw_K = pK;
    Mat raw_M = pM;

    Mat left_blocks[4] = {raw_K, NULL, NULL, raw_K};
    Mat pKK_raw;
    MatCreateNest(
        pmesh.GetComm(), 2, NULL, 2, NULL,
        left_blocks, &pKK_raw);

    Mat right_blocks[4] = {raw_M, NULL, NULL, raw_M};
    Mat pMM_raw;
    MatCreateNest(
        pmesh.GetComm(), 2, NULL, 2, NULL,
        right_blocks, &pMM_raw);

    mfem::PetscParMatrix *pKK =
        new mfem::PetscParMatrix(pKK_raw);
    mfem::PetscParMatrix *pMM =
        new mfem::PetscParMatrix(pMM_raw);

    int total = mode + buffer;
    mfem::Array<double> eigenvalue_r, eigenvalue_i;
    eigenvalue_r.SetSize(total);
    eigenvalue_i.SetSize(total);

    mfem::SlepcEigenSolver *eps_solver =
        new mfem::SlepcEigenSolver(pmesh.GetComm());
    eps_solver->SetNumModes(total);
    eps_solver->SetWhichEigenpairs(
        mfem::SlepcEigenSolver::TARGET_REAL);
    eps_solver->SetTarget(target);
    eps_solver->SetSpectralTransformation(
        mfem::SlepcEigenSolver::SHIFT_INVERT);
    eps_solver->SetOperators(*pKK, *pMM);

    if (!initial_space.empty())
    {
        PetscInt n = initial_space.size();
        std::vector<Vec> vecs(n);
        for (int i = 0; i < n; i++)
        {
            vecs[i] = static_cast<Vec>(
                *initial_space[i]);
        }
        EPSSetInitialSpace(
            static_cast<mfem::slepc::EPS>(*eps_solver),
            n, vecs.data());
    }

    eps_solver->Solve();

    eigenvalues.resize(total);
    for (int i = 0; i < total; i++)
    {
        eps_solver->GetEigenvalue(
            i, eigenvalue_r[i], eigenvalue_i[i]);
        eigenvalues[i] = std::complex<double>(
            eigenvalue_r[i], eigenvalue_i[i]);
    }

    HYPRE_BigInt local_tdofs =
        tdof_offsets[myrank + 1] - tdof_offsets[myrank];

    for (int i = 0; i < total; i++)
    {
        mfem::PetscParVector *pv = NULL;
        if (local_tdofs > 0)
        {
            int local_vec_size = 2 * (int)local_tdofs;
            mfem::Vector eigen_vec(local_vec_size);
            eps_solver->GetEigenvector(i, eigen_vec);
            pv = new mfem::PetscParVector(
                pmesh.GetComm(), eigen_vec, true);
        }
        else
        {
            pv = new mfem::PetscParVector(
                pmesh.GetComm(), tdof_offsets[nranks], tdof_offsets);
        }
        initial_space.push_back(pv);
    }

    delete eps_solver;
    delete pKK;
    delete pMM;
    delete K;
    delete M;
}

/*****************************************************************************/

/*! \brief Scalar coefficient equal to a constant scale times another coefficient.
*
*  Helper for building material-dependent forms (e.g. −k₀²·εᵣ) without
*  duplicating the piecewise material definition by hand.
*/
class ScaledCoefficient : public mfem::Coefficient
{
	public:

	using Parent = mfem::Coefficient;

	/*!
	*  \brief Class constructor.
	*  \param scale constant multiplier
	*  \param base underlying coefficient
	*/
	ScaledCoefficient(double scale, mfem::Coefficient &base)
	:
	scale(scale),
	base(base)
	{
	}

	/*!
	*  \brief Evaluate the scaled coefficient.
	*  \param T element transformation
	*  \param ip integration point
	*  \return scale · base(T, ip)
	*/
	double Eval(mfem::ElementTransformation &T,
	            const mfem::IntegrationPoint &ip) override
	{
		return scale * base.Eval(T, ip);
	}

	private:

	double scale; //!< constant multiplier

	mfem::Coefficient &base; //!< underlying coefficient
};

/*****************************************************************************/

/*! \class AdjacentVolumeCoefficient
*   \brief Evaluate a volume coefficient using the element adjacent to a
*          boundary element.
*/
class AdjacentVolumeCoefficient final : public mfem::Coefficient
{
	public:

	/*! \brief Class constructor.
	*   \param coefficient volume coefficient
	*/
	explicit AdjacentVolumeCoefficient(mfem::Coefficient &coefficient_)
	:
	coefficient(coefficient_)
	{
	}

	/*! \brief Evaluate the coefficient for the adjacent volume material.
	*   \param transformation boundary element transformation
	*   \param point boundary integration point
	*   \return coefficient value of the adjacent volume element
	*/
	double Eval
	(
		mfem::ElementTransformation &transformation,
		const mfem::IntegrationPoint &point
	) override
	{
		if (transformation.ElementType != mfem::ElementTransformation::BDR_ELEMENT)
		{
			return coefficient.Eval(transformation, point);
		}

		MFEM_VERIFY
		(
			transformation.mesh,
			"AdjacentVolumeCoefficient requires a mesh transformation."
		);
		auto *mesh = const_cast<mfem::Mesh *>(transformation.mesh);
		int element = 0;
		int information = 0;
		mesh->GetBdrElementAdjacentElement
		(
			transformation.ElementNo, element, information
		);
		auto *volume = mesh->GetElementTransformation(element);
		const auto &center =
			mfem::Geometries.GetCenter(volume->GetGeometryType());
		return coefficient.Eval(*volume, center);
	}

	private:

	mfem::Coefficient &coefficient; //!< coefficient defined on volume elements
};

/*****************************************************************************/

/*! \brief Complex eigenvalue analysis on a 2D port with piecewise dielectric.
*
*  Solves the transverse eigenproblem reformulated so the eigenvalues are the
*  squared propagation constant directly:
*
*    (∇t×∇t×(·) − k₀²·εᵣ·(·)) x = −kz² · εᵣ · x
*
*  via SLEPc shift-invert spectral transformation around −β_guess². The
*  propagation constant of each mode is returned as kz = √(−λ).
*
*  \param[out] kz_values          Propagation constants (real = propagating)
*  \param mode                    Number of requested eigenvalues
*  \param buffer                  Extra eigenvalues to help convergence
*  \param beta_guess              Expected β for the shift-invert target
*  \param freq                    Operating frequency (Hz)
*  \param epsilonr                Relative permittivity coefficient
*  \param[out] initial_space      Eigenvectors as PetscParVectors
*  \param fespace                 Port FE space
*  \param pmesh                   Port mesh
*/
inline void PatternAnalysisBeta
(
    std::vector<std::complex<double>> &kz_values,
    int mode,
    int buffer,
    double beta_guess,
    double freq,
    mfem::Coefficient &epsilonr,
    std::vector<mfem::PetscParVector*> &initial_space,
    mfem::ParFiniteElementSpace &fespace,
    mfem::ParMesh &pmesh
)
{
    MPI_Comm comm = pmesh.GetComm();
    int myrank, nranks;
    MPI_Comm_rank(comm, &myrank);
    MPI_Comm_size(comm, &nranks);

    for (auto *v : initial_space)
    {
        delete v;
    }
    initial_space.clear();

    mfem::Array<int> ess_bdr;
    if (pmesh.bdr_attributes.Size())
    {
        ess_bdr.SetSize(pmesh.bdr_attributes.Max());
        ess_bdr = 1;
    }

    mfem::ComplexOperator::Convention conv =
        mfem::ComplexOperator::HERMITIAN;
    mfem::ParSesquilinearForm a(&fespace, conv);
    mfem::ParSesquilinearForm b(&fespace, conv);

    mfem::ConstantCoefficient inv_mur(1.0);
    a.AddDomainIntegrator(
        new mfem::CurlCurlIntegrator(inv_mur), NULL);

    double k0 = 2.0 * M_PI * freq / LIGHT_SPEED;
    ScaledCoefficient neg_k0sq_epsr(-k0 * k0, epsilonr);
    a.AddDomainIntegrator(
        new mfem::VectorFEMassIntegrator(neg_k0sq_epsr), NULL);
    a.Assemble();
    a.real().EliminateEssentialBCDiag(ess_bdr, 1.0);
    a.imag().EliminateEssentialBCDiag(ess_bdr, 1.0);
    a.Finalize();

    b.AddDomainIntegrator(
        new mfem::VectorFEMassIntegrator(epsilonr), nullptr);
    b.Assemble();
    mfem::Array<int> ess_tdofs;
    if (ess_bdr.Size() > 0)
    {
        fespace.GetEssentialTrueDofs(ess_bdr, ess_tdofs);
    }
    if (ess_tdofs.Size() > 0)
    {
        b.real().EliminateEssentialBCDiag(ess_bdr, 0.0);
        b.imag().EliminateEssentialBCDiag(ess_bdr, 0.0);
    }
    b.Finalize();

    mfem::HypreParMatrix *K = a.real().ParallelAssemble();
    mfem::HypreParMatrix *M = b.real().ParallelAssemble();

    mfem::PetscParMatrix pK(K);
    mfem::PetscParMatrix pM(M);

    Mat raw_K = pK;
    Mat raw_M = pM;

    Mat left_blocks[4] = {raw_K, NULL, NULL, raw_K};
    Mat pKK_raw;
    MatCreateNest(
        pmesh.GetComm(), 2, NULL, 2, NULL,
        left_blocks, &pKK_raw);

    Mat right_blocks[4] = {raw_M, NULL, NULL, raw_M};
    Mat pMM_raw;
    MatCreateNest(
        pmesh.GetComm(), 2, NULL, 2, NULL,
        right_blocks, &pMM_raw);

    mfem::PetscParMatrix *pKK =
        new mfem::PetscParMatrix(pKK_raw);
    mfem::PetscParMatrix *pMM =
        new mfem::PetscParMatrix(pMM_raw);

    int total = mode + buffer;
    mfem::Array<double> eigenvalue_r, eigenvalue_i;
    eigenvalue_r.SetSize(total);
    eigenvalue_i.SetSize(total);

    mfem::SlepcEigenSolver *eps_solver =
        new mfem::SlepcEigenSolver(pmesh.GetComm());
    eps_solver->SetNumModes(total);
    eps_solver->SetWhichEigenpairs(
        mfem::SlepcEigenSolver::TARGET_REAL);
    eps_solver->SetTarget(-beta_guess * beta_guess);
    eps_solver->SetSpectralTransformation(
        mfem::SlepcEigenSolver::SHIFT_INVERT);
    eps_solver->SetOperators(*pKK, *pMM);

    eps_solver->Solve();

    kz_values.resize(total);
    for (int i = 0; i < total; i++)
    {
        eps_solver->GetEigenvalue(
            i, eigenvalue_r[i], eigenvalue_i[i]);
        // eigenvalue lambda = -kz^2  ->  kz = sqrt(-lambda)
        std::complex<double> lambda(eigenvalue_r[i], eigenvalue_i[i]);
        kz_values[i] = std::sqrt(-lambda);
    }

    HYPRE_BigInt local_tdofs =
        fespace.GetTrueDofOffsets()[myrank + 1] -
        fespace.GetTrueDofOffsets()[myrank];

    for (int i = 0; i < total; i++)
    {
        mfem::PetscParVector *pv = NULL;
        if (local_tdofs > 0)
        {
            int local_vec_size = 2 * (int)local_tdofs;
            mfem::Vector eigen_vec(local_vec_size);
            eps_solver->GetEigenvector(i, eigen_vec);
            pv = new mfem::PetscParVector(
                pmesh.GetComm(), eigen_vec, true);
        }
        else
        {
            pv = new mfem::PetscParVector(
                pmesh.GetComm(),
                fespace.GetTrueDofOffsets()[nranks],
                fespace.GetTrueDofOffsets());
        }
        initial_space.push_back(pv);
    }

    delete eps_solver;
    delete pKK;
    delete pMM;
    delete K;
    delete M;
}

/*****************************************************************************/

/*! \brief Mixed ND+H1 port eigenproblem (OpenParEM2D-style).
 *
 *  A x = λ B x, λ = γ², x = (E_t, E_z):
 *
 *    A = [ St − k₀² Tε_t , 0 ]
 *        [ 0             , 0 ]
 *    B = [ Tμ_t , G      ]
 *        [ GT   , Sz−k₀² Tε_z ]
 *
 *  Propagating modes have λ ≈ −β². Returns β = Re(√(−λ)).
 */
inline void PatternAnalysisMixed
(
    std::vector<std::complex<double>> &kz_values,
    int mode,
    int buffer,
    double beta_guess,
    double freq,
    mfem::Coefficient &epsilonr,
    std::vector<mfem::PetscParVector*> &et_space,
    mfem::ParFiniteElementSpace &fes_nd,
    mfem::ParFiniteElementSpace &fes_h1,
    mfem::ParMesh &port_mesh,
    std::vector<mfem::PetscParVector*> *ez_space = nullptr
)
{
    MPI_Comm comm = port_mesh.GetComm();
    int myrank, nranks;
    MPI_Comm_rank(comm, &myrank);
    MPI_Comm_size(comm, &nranks);

    for (auto *v : et_space) delete v;
    et_space.clear();
    if (ez_space)
    {
        for (auto *v : *ez_space) delete v;
        ez_space->clear();
    }

    mfem::Array<int> ess_bdr;
    if (port_mesh.bdr_attributes.Size())
    {
        ess_bdr.SetSize(port_mesh.bdr_attributes.Max());
        ess_bdr = 1;
    }

    const double k0 = 2.0 * M_PI * freq / LIGHT_SPEED;
    mfem::ConstantCoefficient inv_mur(1.0);
    ScaledCoefficient k0sq_eps(k0 * k0, epsilonr);

    mfem::ParBilinearForm st(&fes_nd);
    st.AddDomainIntegrator(new mfem::CurlCurlIntegrator(inv_mur));
    st.Assemble();
    st.Finalize();

    mfem::ParBilinearForm teps(&fes_nd);
    teps.AddDomainIntegrator(new mfem::VectorFEMassIntegrator(k0sq_eps));
    teps.Assemble();
    teps.Finalize();

    mfem::ParBilinearForm tmur(&fes_nd);
    tmur.AddDomainIntegrator(new mfem::VectorFEMassIntegrator(inv_mur));
    tmur.Assemble();
    tmur.Finalize();

    mfem::ParBilinearForm sz(&fes_h1);
    sz.AddDomainIntegrator(new mfem::DiffusionIntegrator(inv_mur));
    sz.Assemble();
    sz.Finalize();

    mfem::ParBilinearForm tzeps(&fes_h1);
    tzeps.AddDomainIntegrator(new mfem::MassIntegrator(k0sq_eps));
    tzeps.Assemble();
    tzeps.Finalize();

    mfem::ParMixedBilinearForm g(&fes_h1, &fes_nd);
    g.AddDomainIntegrator(new mfem::MixedVectorGradientIntegrator(inv_mur));
    g.Assemble();
    g.Finalize();

    mfem::HypreParMatrix *St = st.ParallelAssemble();
    mfem::HypreParMatrix *Teps = teps.ParallelAssemble();
    mfem::HypreParMatrix *Tmur = tmur.ParallelAssemble();
    mfem::HypreParMatrix *Sz = sz.ParallelAssemble();
    mfem::HypreParMatrix *Tzeps = tzeps.ParallelAssemble();
    mfem::HypreParMatrix *G = g.ParallelAssemble();
    mfem::HypreParMatrix *GT = G->Transpose();

    mfem::HypreParMatrix *Att = mfem::Add(1.0, *St, -1.0, *Teps);
    mfem::HypreParMatrix *Bzz = mfem::Add(1.0, *Sz, -1.0, *Tzeps);

    mfem::ConstantCoefficient zero(0.0);
    mfem::ParBilinearForm azz(&fes_h1);
    azz.AddDomainIntegrator(new mfem::MassIntegrator(zero));
    azz.Assemble();
    azz.Finalize();
    mfem::HypreParMatrix *Azz = azz.ParallelAssemble();

    mfem::PetscParMatrix pAtt(Att);
    mfem::PetscParMatrix pAzz(Azz);
    mfem::PetscParMatrix pBtt(Tmur);
    mfem::PetscParMatrix pBtz(G);
    mfem::PetscParMatrix pBzt(GT);
    mfem::PetscParMatrix pBzz(Bzz);

    Mat A_blocks[4] = {pAtt, NULL, NULL, pAzz};
    Mat B_blocks[4] = {pBtt, pBtz, pBzt, pBzz};
    Mat pA_nest, pB_nest, pA_raw, pB_raw;
    MatCreateNest(comm, 2, NULL, 2, NULL, A_blocks, &pA_nest);
    MatCreateNest(comm, 2, NULL, 2, NULL, B_blocks, &pB_nest);
    MatConvert(pA_nest, MATAIJ, MAT_INITIAL_MATRIX, &pA_raw);
    MatConvert(pB_nest, MATAIJ, MAT_INITIAL_MATRIX, &pB_raw);
    MatDestroy(&pA_nest);
    MatDestroy(&pB_nest);

    // OpenParEM applies PEC after assembling the complete block matrices.
    // This also removes the boundary couplings in G and GT.
    mfem::Array<int> ess_nd, ess_h1;
    fes_nd.GetEssentialTrueDofs(ess_bdr, ess_nd);
    fes_h1.GetEssentialTrueDofs(ess_bdr, ess_h1);
    auto indices = std::vector<PetscInt>{};
    const auto *nd_offsets = fes_nd.GetTrueDofOffsets();
    const auto *h1_offsets = fes_h1.GetTrueDofOffsets();
    const PetscInt global_nd = nd_offsets[nranks];
    indices.reserve(ess_nd.Size() + ess_h1.Size());
    for (int tdof : ess_nd)
    {
        indices.push_back(nd_offsets[myrank] + tdof);
    }
    MatZeroRowsColumns
    (
        pA_raw, indices.size(), indices.data(), 0.0, nullptr, nullptr
    );
    for (int tdof : ess_h1)
    {
        indices.push_back(global_nd + h1_offsets[myrank] + tdof);
    }
    MatZeroRowsColumns
    (
        pB_raw, indices.size(), indices.data(), 1.0 / (k0 * k0),
        nullptr, nullptr
    );

    mfem::PetscParMatrix *pA = new mfem::PetscParMatrix(pA_raw);
    mfem::PetscParMatrix *pB = new mfem::PetscParMatrix(pB_raw);

    int total = mode + buffer;
    mfem::SlepcEigenSolver *eps = new mfem::SlepcEigenSolver(comm);
    eps->SetNumModes(total);
    if (beta_guess != 0.0)
    {
        eps->SetWhichEigenpairs(mfem::SlepcEigenSolver::TARGET_REAL);
        const double target = beta_guess > 0.0
            ? -beta_guess * beta_guess : beta_guess * beta_guess;
        eps->SetTarget(target);
        eps->SetSpectralTransformation(mfem::SlepcEigenSolver::SHIFT_INVERT);
    }
    else
    {
        // Since lambda = -beta^2, the smallest real eigenvalue is the
        // dominant propagating mode and requires no analytic beta estimate.
        eps->SetWhichEigenpairs(mfem::SlepcEigenSolver::SMALLEST_REAL);
    }
    eps->SetOperators(*pA, *pB);
    eps->Solve();

    const int converged = std::min(total, eps->GetNumConverged());
    kz_values.resize(converged);
    for (int i = 0; i < converged; i++)
    {
        double lr = 0.0, li = 0.0;
        eps->GetEigenvalue(i, lr, li);
        std::complex<double> lambda(lr, li);
        kz_values[i] = std::sqrt(-lambda);
    }

    const int n_nd = fes_nd.GetTrueVSize();
    const int n_h1 = fes_h1.GetTrueVSize();
    const int n_mixed = n_nd + n_h1;

    for (int i = 0; i < converged; i++)
    {
        mfem::Vector full_r(n_mixed), full_i(n_mixed);
        full_i = 0.0;
        // This lossless problem has real matrices and can use a real
        // eigenvector. MFEM 4.9's two-vector overload mismatches
        // PlaceArray/ResetMemory and cannot safely retrieve the zero
        // imaginary component.
        eps->GetEigenvector(i, full_r);

        auto et = std::vector<std::complex<double>>(n_nd);
        auto ez = std::vector<std::complex<double>>(n_h1);
        const std::complex<double> gamma
        {
            std::abs(kz_values[i].imag()), kz_values[i].real()
        };
        const double gamma_norm = std::norm(gamma);
        for (int j = 0; j < n_nd; j++)
        {
            et[j] = {full_r[j], full_i[j]};
            if (gamma_norm > 0.0)
            {
                et[j] /= gamma;
            }
        }
        for (int j = 0; j < n_h1; j++)
        {
            ez[j] = {full_r[n_nd + j], full_i[n_nd + j]};
        }

        // Match OpenParEM2D: rotate and scale all fields by the largest Et
        // component, making the arbitrary eigenvector phase deterministic.
        double local_max = 0.0;
        std::complex<double> local_scale{1.0, 0.0};
        for (const auto &value : et)
        {
            if (std::abs(value) > local_max)
            {
                local_max = std::abs(value);
                local_scale = value;
            }
        }
        struct
        {
            double value;
            int rank;
        } local{local_max, myrank}, global{};
        MPI_Allreduce(&local, &global, 1, MPI_DOUBLE_INT, MPI_MAXLOC, comm);
        double scale_data[2] = {local_scale.real(), local_scale.imag()};
        MPI_Bcast(scale_data, 2, MPI_DOUBLE, global.rank, comm);
        const std::complex<double> scale{scale_data[0], scale_data[1]};
        if (std::norm(scale) > 0.0)
        {
            for (auto &value : et) value /= scale;
            for (auto &value : ez) value /= scale;
        }

        mfem::Vector et_pack(2 * n_nd);
        for (int j = 0; j < n_nd; j++)
        {
            et_pack[j] = et[j].real();
            et_pack[n_nd + j] = et[j].imag();
        }
        et_space.push_back(new mfem::PetscParVector(comm, et_pack, true));

        if (ez_space)
        {
            mfem::Vector ez_pack(2 * n_h1);
            for (int j = 0; j < n_h1; j++)
            {
                ez_pack[j] = ez[j].real();
                ez_pack[n_h1 + j] = ez[j].imag();
            }
            ez_space->push_back
            (
                new mfem::PetscParVector(comm, ez_pack, true)
            );
        }
    }

    delete eps;
    delete pA;
    delete pB;
    delete Att;
    delete Azz;
    delete Bzz;
    delete GT;
    delete G;
    delete St;
    delete Teps;
    delete Tmur;
    delete Sz;
    delete Tzeps;
}

/*****************************************************************************/

/*! \brief Build complex 3D FEM matrix for waveguide simulation.
 *
 *  Total-field formulation: solves for E_total with ABC only at the
 *  NON-DRIVING port. The driving port uses essential BC (E_total = E_inc).
 *
 *  Volume terms: CurlCurl(1/μᵣ) − k₀²·VectorFEMass(εᵣ).
 *
 *  Outgoing ABC, n × curl E = γ E_t, with γ = α + jβ the propagation
 *  constant of a wave e^{−γ s} along the outward normal (TE10_gamma).
 *  Green's identity
 *    ∫ (curl v)·(curl E) − k² ∫ v·E = −∫ v·(n × curl E)
 *  therefore adds +γ times the boundary mass (real part α, imaginary
 *  part β). A minus here is the incoming/growing sheet: |S| leaves the
 *  unit disk and, below cutoff, the evanescent field blows up.
 *
 *  A real `double` must not be passed as γ. It converts to complex(β, 0),
 *  which is neither jβ nor α. The scalar overload that would accept it
 *  is deleted.
 *
 *  PEC walls and driving port have essential BC via FormLinearSystem.
 *
 *  \param[out] a          Assembled sesquilinear form (not BC-eliminated)
 *  \param fespace         3D finite element space
 *  \param k0              Free-space wavenumber
 *  \param epsilonr        Relative permittivity coefficient (piecewise)
 *  \param gamma           Outgoing propagation constant α + jβ
 *  \param abc_attr        Boundary attribute of the ABC port (non-driving)
 *  \param waveguide_abc   if true, OpenParEM (1/γ)(curlcurl − k₀²ε) ABC,
 *                         which reduces to +γ on a single TE mode
 */
inline void Build3DSystem
(
    mfem::ParSesquilinearForm &a,
    mfem::ParFiniteElementSpace &fespace,
    double k0,
    mfem::Coefficient &epsilonr,
    std::complex<double> gamma,
    int abc_attr,
    bool waveguide_abc = false
)
{
    mfem::ConstantCoefficient inv_mur(1.0);
    a.AddDomainIntegrator(
        new mfem::CurlCurlIntegrator(inv_mur), NULL);

    mfem::ConstantCoefficient neg_k0sq(-k0 * k0);
    mfem::ProductCoefficient neg_k0sq_epsr(neg_k0sq, epsilonr);
    a.AddDomainIntegrator(
        new mfem::VectorFEMassIntegrator(neg_k0sq_epsr), NULL);

    mfem::Array<int> abc_attr_arr(1);
    abc_attr_arr[0] = abc_attr;

    AdjacentVolumeCoefficient adjacent_epsilon(epsilonr);
    if (std::abs(gamma) > 0.0)
    {
        if (waveguide_abc)
        {
            const auto inverse_gamma = 1.0 / gamma;
            mfem::ConstantCoefficient curl_real(inverse_gamma.real());
            mfem::ConstantCoefficient curl_imag(inverse_gamma.imag());
            ScaledCoefficient mass_real
            (
                -k0 * k0 * inverse_gamma.real(), adjacent_epsilon
            );
            ScaledCoefficient mass_imag
            (
                -k0 * k0 * inverse_gamma.imag(), adjacent_epsilon
            );
            a.AddBoundaryIntegrator
            (
                new mfem::CurlCurlIntegrator(curl_real),
                new mfem::CurlCurlIntegrator(curl_imag), abc_attr_arr
            );
            a.AddBoundaryIntegrator
            (
                new mfem::VectorFEMassIntegrator(mass_real),
                new mfem::VectorFEMassIntegrator(mass_imag), abc_attr_arr
            );

            a.Assemble();
            a.real().Finalize();
            a.imag().Finalize();
            return;
        }
        else
        {
            // +γ on the boundary mass: α on the real block, β on the
            // imaginary block. Negating γ selects the incoming sheet.
            mfem::ConstantCoefficient abc_real(gamma.real());
            mfem::ConstantCoefficient abc_imag(gamma.imag());
            a.AddBoundaryIntegrator
            (
                new mfem::VectorFEMassIntegrator(abc_real),
                new mfem::VectorFEMassIntegrator(abc_imag), abc_attr_arr
            );

            a.Assemble();
            a.real().Finalize();
            a.imag().Finalize();
            return;
        }
    }

    a.Assemble();
    a.real().Finalize();
    a.imag().Finalize();
}

/*****************************************************************************/

/*! \brief Build complex 3D FEM matrix for waveguide simulation (scalar εᵣ).
 *
 *  Convenience wrapper delegating to the piecewise-coefficient overload.
 *
 *  \param[out] a          Assembled sesquilinear form (not BC-eliminated)
 *  \param fespace         3D finite element space
 *  \param k0              Free-space wavenumber
 *  \param epsilonr        Relative permittivity (uniform medium)
 *  \param gamma           Complex propagation constant alpha + i beta
 *  \param abc_attr        Boundary attribute of the ABC port (non-driving)
 */
inline void Build3DSystem
(
    mfem::ParSesquilinearForm &a,
    mfem::ParFiniteElementSpace &fespace,
    double k0,
    double epsilonr,
    std::complex<double> gamma,
    int abc_attr,
    bool waveguide_abc = false
)
{
    mfem::ConstantCoefficient epsr(epsilonr);
    Build3DSystem(a, fespace, k0, epsr, gamma, abc_attr, waveguide_abc);
}

/*****************************************************************************/

/*! \brief Reject a real number where an outgoing γ is required.
 *
 *  std::complex<double> converts a double to (value, 0). The driven
 *  solver would then assemble a real Robin term −β or +β instead of
 *  jβ, and a caller that substitutes 0 below cutoff would drop the
 *  evanescent ABC entirely. Pass TE10_gamma or an explicit complex γ.
 */
inline void Build3DSystem
(
    mfem::ParSesquilinearForm &,
    mfem::ParFiniteElementSpace &,
    double,
    double,
    double,
    int,
    bool = false
) = delete;

/*****************************************************************************/

/*! \brief Solve the 2×2 block system with PETSc + MUMPS direct solver.
*
*  System (block real representation):
*    [Ar  -Ai] [Er]   [b_r]
*    [Ai   Ar] [Ei] = [b_i]
*
*  \param[out] sol_r      Real part of solution (true DOFs)
*  \param[out] sol_i      Imaginary part of solution (true DOFs)
*  \param A_re            Real part matrix (essential BC pre-applied)
*  \param A_im            Imaginary part matrix
*  \param rhs_r           Real part of RHS (true DOFs)
*  \param rhs_i           Imaginary part of RHS (true DOFs)
*  \param comm            MPI communicator
*/
inline void SolveBlockSystem
(
    mfem::Vector &sol_r,
    mfem::Vector &sol_i,
    mfem::HypreParMatrix &A_re,
    mfem::HypreParMatrix &A_im,
    const mfem::HypreParVector &rhs_r,
    const mfem::HypreParVector &rhs_i,
    MPI_Comm comm
)
{
    int nlocal = A_re.GetNumRows();
    HYPRE_BigInt nglobal = A_re.GetGlobalNumRows();

    // Build combined 2N×2N system matrix via ComplexHypreParMatrix
    mfem::ComplexHypreParMatrix A_complex(
        &A_re, &A_im, false, false,
        mfem::ComplexOperator::HERMITIAN);

    mfem::HypreParMatrix *A_sys = A_complex.GetSystemMatrix();

    // Convert to PETSc and solve with MUMPS
    mfem::PetscParMatrix pA_sys(A_sys);

    // Combined RHS vector [br; bi]
    Vec b;
    VecCreateMPI(comm, 2 * nlocal, 2 * nglobal, &b);
    {
        PetscScalar *b_arr;
        VecGetArray(b, &b_arr);
        const double *rr = rhs_r.GetData();
        const double *ri = rhs_i.GetData();
        for (int i = 0; i < nlocal; i++)
        {
            b_arr[i] = rr[i];
            b_arr[nlocal + i] = ri[i];
        }
        VecRestoreArray(b, &b_arr);
    }

    // Solution vector
    Vec x;
    VecCreateMPI(comm, 2 * nlocal, 2 * nglobal, &x);
    VecSet(x, 0.0);

    // Solve with MUMPS direct solver
    KSP ksp;
    KSPCreate(comm, &ksp);
    KSPSetOperators(ksp, pA_sys, pA_sys);
    KSPSetType(ksp, KSPPREONLY);
    PC pc;
    KSPGetPC(ksp, &pc);
    PCSetType(pc, PCLU);
    PCFactorSetMatSolverType(pc, MATSOLVERMUMPS);
    KSPSetFromOptions(ksp);

    KSPConvergedReason reason = KSP_CONVERGED_ITERATING;
    KSPSolve(ksp, b, x);
    KSPGetConvergedReason(ksp, &reason);
    if (reason < 0)
    {
        mfem::out << "WARNING: KSP did not converge, reason = "
                  << reason << std::endl;
    }

    // Extract real and imaginary parts
    {
        PetscScalar *x_arr;
        VecGetArray(x, &x_arr);
        sol_r.SetSize(nlocal);
        sol_i.SetSize(nlocal);
        for (int i = 0; i < nlocal; i++)
        {
            sol_r[i] = PetscRealPart(x_arr[i]);
            sol_i[i] = PetscRealPart(x_arr[nlocal + i]);
        }
        VecRestoreArray(x, &x_arr);
    }

    KSPDestroy(&ksp);
    VecDestroy(&x);
    VecDestroy(&b);
    delete A_sys;
}

/*****************************************************************************/

/*! \brief Project total field onto a port mode.
*
*  Computes: amp = ⟨E, E_mode⟩ / ⟨E_mode, E_mode⟩
*  where ⟨a, b⟩ = ∫ a·conj(b) dS on the port surface.
*
*  Uses quadrature integration on the port submesh.
*
*  \param er           Real part of total field on port submesh
*  \param ei           Imaginary part of total field on port submesh
*  \param mode_r       Real part of mode field on port submesh
*  \param mode_i       Imaginary part of mode field on port submesh
*  \param fespace      FE space on port submesh
*  \param port_mesh    Port submesh
*  \return Complex amplitude of total field along the mode
*/
inline std::complex<double> ProjectOnPortMode
(
    const mfem::ParGridFunction &er,
    const mfem::ParGridFunction &ei,
    const mfem::ParGridFunction &mode_r,
    const mfem::ParGridFunction &mode_i,
    mfem::ParFiniteElementSpace &fespace,
    mfem::ParMesh &port_mesh
)
{
    std::complex<double> numerator(0.0, 0.0);
    double denominator = 0.0;

    for (int e = 0; e < port_mesh.GetNE(); e++)
    {
        mfem::ElementTransformation *tr =
            port_mesh.GetElementTransformation(e);
        const mfem::FiniteElement &fe = *fespace.GetFE(e);
        int int_order = 2 * fe.GetOrder() + 3;
        const mfem::IntegrationRule &ir =
            mfem::IntRules.Get(tr->GetGeometryType(), int_order);

        for (int q = 0; q < ir.GetNPoints(); q++)
        {
            const mfem::IntegrationPoint &ip = ir.IntPoint(q);
            tr->SetIntPoint(&ip);

            mfem::Vector Er, Ei, Emr, Emi;
            er.GetVectorValue(e, ip, Er);
            ei.GetVectorValue(e, ip, Ei);
            mode_r.GetVectorValue(e, ip, Emr);
            mode_i.GetVectorValue(e, ip, Emi);

            int vdim = Er.Size();
            double w = ip.weight * tr->Weight();

            double n_re = 0.0, n_im = 0.0;
            double den = 0.0;
            for (int d = 0; d < vdim; d++)
            {
                n_re += Er[d] * Emr[d] + Ei[d] * Emi[d];
                n_im += Ei[d] * Emr[d] - Er[d] * Emi[d];
                den += Emr[d] * Emr[d] + Emi[d] * Emi[d];
            }
            numerator += std::complex<double>(n_re, n_im) * w;
            denominator += den * w;
        }
    }

    double num_re = numerator.real();
    double num_im = numerator.imag();
    double den = denominator;

    MPI_Comm comm = port_mesh.GetComm();
    MPI_Allreduce(MPI_IN_PLACE, &num_re, 1, MPI_DOUBLE,
                  MPI_SUM, comm);
    MPI_Allreduce(MPI_IN_PLACE, &num_im, 1, MPI_DOUBLE,
                  MPI_SUM, comm);
    MPI_Allreduce(MPI_IN_PLACE, &den, 1, MPI_DOUBLE,
                  MPI_SUM, comm);

    if (den > 0.0)
    {
        return std::complex<double>(num_re / den, num_im / den);
    }
    return std::complex<double>(0.0, 0.0);
}

/*****************************************************************************/

/*! \brief Raw surface inner product ⟨A, B⟩ over the port faces of the 3D
 *         mesh.
 *
 *  Computes
 *    ⟨A, B⟩ = ∫_port (A_r·B_r + A_i·B_i)
 *             + i ∫_port (A_i·B_r − A_r·B_i) dS
 *  by quadrature over the volume-mesh boundary elements carrying
 *  `port_attr`. Both fields live in the same 3D Nédélec space.
 *
 *  \param ar           Real part of field A
 *  \param ai           Imaginary part of field A
 *  \param br           Real part of field B
 *  \param bi           Imaginary part of field B
 *  \param fespace      3D Nédélec space
 *  \param pmesh        3D parallel mesh
 *  \param port_attr    boundary attribute of the port
 *  \return complex value of the integral
 */
inline std::complex<double> SurfaceInnerProduct3D
(
    const mfem::ParGridFunction &ar,
    const mfem::ParGridFunction &ai,
    const mfem::ParGridFunction &br,
    const mfem::ParGridFunction &bi,
    mfem::ParFiniteElementSpace &fespace,
    mfem::ParMesh &pmesh,
    int port_attr
)
{
    double num_re = 0.0, num_im = 0.0;

    for (int b = 0; b < pmesh.GetNBE(); b++)
    {
        if (pmesh.GetBdrAttribute(b) != port_attr) continue;

        mfem::ElementTransformation *tr = pmesh.GetBdrElementTransformation(b);
        const mfem::FiniteElement &fe = *fespace.GetBE(b);
        int int_order = 2 * fe.GetOrder() + 3;
        const mfem::IntegrationRule &ir =
            mfem::IntRules.Get(tr->GetGeometryType(), int_order);

        for (int q = 0; q < ir.GetNPoints(); q++)
        {
            const mfem::IntegrationPoint &ip = ir.IntPoint(q);
            tr->SetIntPoint(&ip);

            // Physical tangential vectors via GetVectorValue (Piola-correct).
            // For H(curl) on BDR_ELEMENT MFEM evaluates in the adjacent volume.
            mfem::Vector va_r, va_i, vb_r, vb_i;
            ar.GetVectorValue(*tr, ip, va_r);
            ai.GetVectorValue(*tr, ip, va_i);
            br.GetVectorValue(*tr, ip, vb_r);
            bi.GetVectorValue(*tr, ip, vb_i);

            double w = ip.weight * tr->Weight();
            int vdim = va_r.Size();
            for (int d = 0; d < vdim; d++)
            {
                num_re += w * (va_r[d] * vb_r[d] + va_i[d] * vb_i[d]);
                num_im += w * (va_i[d] * vb_r[d] - va_r[d] * vb_i[d]);
            }
        }
    }

    MPI_Comm comm = pmesh.GetComm();
    MPI_Allreduce(MPI_IN_PLACE, &num_re, 1, MPI_DOUBLE, MPI_SUM, comm);
    MPI_Allreduce(MPI_IN_PLACE, &num_im, 1, MPI_DOUBLE, MPI_SUM, comm);

    return std::complex<double>(num_re, num_im);
}

/*****************************************************************************/

/*! \brief Raw surface inner product ⟨A, B⟩ over all elements of a port mesh.
 *
 *  Same integral as SurfaceInnerProduct3D but evaluated over the standalone
 *  2D port mesh (volume elements, not boundary elements), used to verify
 *  that ModeTo3D reproduces the port mode exactly.
 */
inline std::complex<double> SurfaceInnerProductPort
(
    const mfem::ParGridFunction &ar,
    const mfem::ParGridFunction &ai,
    const mfem::ParGridFunction &br,
    const mfem::ParGridFunction &bi,
    mfem::ParFiniteElementSpace &fespace,
    mfem::ParMesh &port
)
{
    double num_re = 0.0, num_im = 0.0;

    for (int e = 0; e < port.GetNE(); e++)
    {
        mfem::ElementTransformation *tr = port.GetElementTransformation(e);
        const mfem::FiniteElement &fe = *fespace.GetFE(e);
        int int_order = 2 * fe.GetOrder() + 3;
        const mfem::IntegrationRule &ir =
            mfem::IntRules.Get(tr->GetGeometryType(), int_order);

        for (int q = 0; q < ir.GetNPoints(); q++)
        {
            const mfem::IntegrationPoint &ip = ir.IntPoint(q);
            tr->SetIntPoint(&ip);

            mfem::Vector va_r, va_i, vb_r, vb_i;
            ar.GetVectorValue(e, ip, va_r);
            ai.GetVectorValue(e, ip, va_i);
            br.GetVectorValue(e, ip, vb_r);
            bi.GetVectorValue(e, ip, vb_i);

            double w = ip.weight * tr->Weight();
            int vdim = va_r.Size();
            for (int d = 0; d < vdim; d++)
            {
                num_re += w * (va_r[d] * vb_r[d] + va_i[d] * vb_i[d]);
                num_im += w * (va_i[d] * vb_r[d] - va_r[d] * vb_i[d]);
            }
        }
    }

    MPI_Comm comm = port.GetComm();
    MPI_Allreduce(MPI_IN_PLACE, &num_re, 1, MPI_DOUBLE, MPI_SUM, comm);
    MPI_Allreduce(MPI_IN_PLACE, &num_im, 1, MPI_DOUBLE, MPI_SUM, comm);

    return std::complex<double>(num_re, num_im);
}

/*****************************************************************************/

/*! \brief Project the total field onto a port mode (3D-side quadrature).
 *
 *  Computes amp = ⟨E, E_mode⟩ / ⟨E_mode, E_mode⟩ with
 *  ⟨a, b⟩ = ∫ a·conj(b) dS over the boundary faces carrying `port_attr`.
 *  Both fields live in the same 3D Nédélec space, so plain quadrature
 *  over the volume-mesh boundary elements is used (delegating to
 *  SurfaceInnerProduct3D).
 *
 *  \param er           Real part of total field (3D space)
 *  \param ei           Imaginary part of total field (3D space)
 *  \param mode_r       Real part of mode field (3D space)
 *  \param mode_i       Imaginary part of mode field (3D space)
 *  \param fespace      3D Nédélec space
 *  \param pmesh        3D parallel mesh
 *  \param port_attr    boundary attribute of the port
 *  \return Complex amplitude of total field along the mode
 */
inline std::complex<double> ProjectOnPortMode3D
(
    const mfem::ParGridFunction &er,
    const mfem::ParGridFunction &ei,
    const mfem::ParGridFunction &mode_r,
    const mfem::ParGridFunction &mode_i,
    mfem::ParFiniteElementSpace &fespace,
    mfem::ParMesh &pmesh,
    int port_attr
)
{
    std::complex<double> num = SurfaceInnerProduct3D
    (
        er, ei, mode_r, mode_i, fespace, pmesh, port_attr
    );
    std::complex<double> den = SurfaceInnerProduct3D
    (
        mode_r, mode_i, mode_r, mode_i, fespace, pmesh, port_attr
    );
    if (std::abs(den) > 0.0)
    {
        return num / den;
    }
    return std::complex<double>(0.0, 0.0);
}

/*****************************************************************************/

/*! \brief Compute TE10 propagation constant.
*
*  γ = j·√(k₀² − kc²) for k₀ > kc (propagating)
*  γ = √(kc² − k₀²) for k₀ < kc (evanescent)
*/
inline std::complex<double> TE10_gamma(double k0, double kc2)
{
    double val = k0 * k0 - kc2;
    if (val >= 0.0)
    {
        // Outgoing propagating sheet: γ = +jβ, wave e^{-jβz}.
        return std::complex<double>(0.0, std::sqrt(val));
    }
    // Outgoing evanescent sheet: γ = +α, decay e^{-αz}. Not −α.
    return std::complex<double>(std::sqrt(-val), 0.0);
}

/*****************************************************************************/

/*! \brief Rotate a port mode so its dominant field moment is real and positive.
 *
 *  SLEPc may flip the sign of a real eigenvector or park it in the
 *  imaginary block, and it normalises the DOF vector rather than the
 *  port L2 norm. arg(S21) equals −βL only when both ports share the
 *  TE10 sign, and |S21| equals 1 only when both ports share the L2
 *  norm. The strongest Cartesian moment (Ey for TE10) is made real
 *  and positive, then the mode is scaled to unit ∫|E|² dS.
 */
inline void AlignPortModePhase
(
    mfem::ParGridFunction &mode_r,
    mfem::ParGridFunction &mode_i,
    mfem::ParMesh &port
)
{
    auto &fes = *mode_r.ParFESpace();
    double moment_re[3] = {0.0, 0.0, 0.0};
    double moment_im[3] = {0.0, 0.0, 0.0};
    double norm2 = 0.0;

    for (int e = 0; e < port.GetNE(); e++)
    {
        mfem::ElementTransformation *tr = port.GetElementTransformation(e);
        const mfem::FiniteElement &fe = *fes.GetFE(e);
        int int_order = 2 * fe.GetOrder() + 2;
        const mfem::IntegrationRule &ir =
            mfem::IntRules.Get(tr->GetGeometryType(), int_order);

        for (int q = 0; q < ir.GetNPoints(); q++)
        {
            const mfem::IntegrationPoint &ip = ir.IntPoint(q);
            tr->SetIntPoint(&ip);

            mfem::Vector vr, vi;
            mode_r.GetVectorValue(e, ip, vr);
            mode_i.GetVectorValue(e, ip, vi);

            double w = ip.weight * tr->Weight();
            int vdim = vr.Size();
            if (vdim > 3)
            {
                vdim = 3;
            }
            double point_norm2 = 0.0;
            for (int d = 0; d < vdim; d++)
            {
                moment_re[d] += w * vr[d];
                moment_im[d] += w * vi[d];
                point_norm2 += vr[d] * vr[d] + vi[d] * vi[d];
            }
            norm2 += w * point_norm2;
        }
    }

    MPI_Allreduce
    (
        MPI_IN_PLACE, moment_re, 3, MPI_DOUBLE, MPI_SUM, port.GetComm()
    );
    MPI_Allreduce
    (
        MPI_IN_PLACE, moment_im, 3, MPI_DOUBLE, MPI_SUM, port.GetComm()
    );
    MPI_Allreduce
    (
        MPI_IN_PLACE, &norm2, 1, MPI_DOUBLE, MPI_SUM, port.GetComm()
    );

    int best = 0;
    double best_mag = -1.0;
    for (int d = 0; d < 3; d++)
    {
        double mag = std::hypot(moment_re[d], moment_im[d]);
        if (mag > best_mag)
        {
            best_mag = mag;
            best = d;
        }
    }
    if (!(best_mag > 0.0))
    {
        return;
    }

    std::complex<double> moment(moment_re[best], moment_im[best]);
    // Unit-modulus rotation (TE10 sign) and a common L2 norm. SLEPc's
    // vector 2-norm is not the port power: higher-order edge orientations
    // then make |S21| leave 1 even though the phase −βL is correct.
    std::complex<double> scale = std::conj(moment) / best_mag;
    if (norm2 > 0.0)
    {
        scale /= std::sqrt(norm2);
    }
    double cr = scale.real();
    double ci = scale.imag();

    int n = mode_r.Size();
    mfem::Vector rotated_r(n), rotated_i(n);
    for (int i = 0; i < n; i++)
    {
        rotated_r(i) = cr * mode_r(i) - ci * mode_i(i);
        rotated_i(i) = cr * mode_i(i) + ci * mode_r(i);
    }
    mode_r = rotated_r;
    mode_i = rotated_i;
}

/*****************************************************************************/

/*! \brief Free-space wavenumber k₀ = 2π f / c.
*/
inline double FreeSpaceK0(double freq)
{
    return 2.0 * M_PI * freq / LIGHT_SPEED;
}

/*****************************************************************************/

/*! \brief Copy a PetscParVector eigenvector into real/imag GridFunctions.
*
*  Expects the SLEPc real-block layout: [real | imag] of length 2·Ntrue.
*/
inline void ExtractModeFromEigenvector
(
    mfem::ParFiniteElementSpace &fes,
    mfem::PetscParVector *ev,
    mfem::ParGridFunction &x_r,
    mfem::ParGridFunction &x_i
)
{
    Vec vec = static_cast<Vec>(*ev);
    PetscScalar *arr;
    VecGetArray(vec, &arr);
    int n = fes.GetTrueVSize();
    mfem::Vector tr(n), ti(n);
    for (int j = 0; j < n; j++)
    {
        tr[j] = arr[j];
        ti[j] = arr[n + j];
    }
    VecRestoreArray(vec, &arr);
    x_r.SetFromTrueDofs(tr);
    x_i.SetFromTrueDofs(ti);
}

/*****************************************************************************/

/*! \brief Pick the fundamental propagating mode (largest real β, small Im).
*
*  \return index into kz, or -1 if none found
*/
inline int PickFundamentalMode
(
    const std::vector<std::complex<double>> &kz
)
{
    int best = -1;
    double best_re = 0.0;
    for (int i = 0; i < (int)kz.size(); i++)
    {
        double re = kz[i].real();
        double im = std::abs(kz[i].imag());
        if (re <= 0.0) continue;
        if (im > 0.1 * re) continue;
        if (re > best_re)
        {
            best_re = re;
            best = i;
        }
    }
    return best;
}

/*****************************************************************************/

/*! \brief Pick the propagating mode nearest to a target β.
*/
inline int PickNearestBetaMode
(
    const std::vector<std::complex<double>> &kz,
    double beta_target
)
{
    int best = -1;
    double best_dist = 1e30;
    for (int i = 0; i < (int)kz.size(); i++)
    {
        double re = kz[i].real();
        double im = std::abs(kz[i].imag());
        if (re <= 0.0) continue;
        if (im > 0.1 * std::max(re, 1.0)) continue;
        double dist = std::abs(re - beta_target);
        if (dist < best_dist)
        {
            best_dist = dist;
            best = i;
        }
    }
    return best;
}

/*****************************************************************************/

/*! \brief Pick the mode whose eigenvalue (kc²) is nearest to a target.
*
*  Skips near-zero eigenvalues (spurious / DC).
*  \return index, or -1 if none found
*/
inline int PickNearestCutoffMode
(
    const std::vector<std::complex<double>> &eigenvalues,
    double kc2_target,
    double kc2_threshold
)
{
    int best = -1;
    double best_dist = 1e30;
    for (int i = 0; i < (int)eigenvalues.size(); i++)
    {
        double re = eigenvalues[i].real();
        if (std::abs(re) < kc2_threshold) continue;
        double dist = std::abs(re - kc2_target);
        if (dist < best_dist)
        {
            best_dist = dist;
            best = i;
        }
    }
    return best;
}

/*****************************************************************************/

/*! \struct PortModeResult
*   \brief Dominant port eigenmode at one frequency (standalone-capable).
*/
struct PortModeResult
{
    std::complex<double> beta{0.0, 0.0}; //!< propagation constant β ≈ Re(kz)
    double kc2 = 0.0;                   //!< cutoff² when available (kc² path)
    int mode_index = -1;                //!< index among computed eigenpairs
    std::unique_ptr<mfem::ParGridFunction> e_r; //!< real part of E_mode on port
    std::unique_ptr<mfem::ParGridFunction> e_i; //!< imag part of E_mode on port
};

/*****************************************************************************/

/*! \brief Solve the 2D port eigenproblem (β-formulation) and pick dominant.
*
*  Standalone entry point for port-only analysis (OpenParEM2D-like).
*  Uses PatternAnalysisBeta + PickFundamentalMode.
*
*  \param[out] result     filled mode fields owned by the result
*  \param freq            frequency [Hz]
*  \param nev             number of eigenpairs requested
*  \param buffer          extra eigenpairs for SLEPc
*  \param beta_guess      shift-invert target β
*  \param epsilonr        relative permittivity on the port mesh
*  \param fes_port        Nédélec space on the port
*  \param port_mesh       parallel port mesh
*  \return true if a propagating fundamental mode was found
*/
inline bool SolvePortModes
(
    PortModeResult &result,
    double freq,
    int nev,
    int buffer,
    double beta_guess,
    mfem::Coefficient &epsilonr,
    mfem::ParFiniteElementSpace &fes_port,
    mfem::ParMesh &port_mesh
)
{
    result = PortModeResult{};

    std::vector<std::complex<double>> kz;
    std::vector<mfem::PetscParVector *> space;
    PatternAnalysisBeta
    (
        kz, nev, buffer, beta_guess, freq, epsilonr, space, fes_port, port_mesh
    );

    int idx = PickNearestBetaMode(kz, beta_guess);
    if (idx < 0)
    {
        idx = PickFundamentalMode(kz);
    }
    if (idx < 0)
    {
        for (auto *v : space) delete v;
        return false;
    }

    result.mode_index = idx;
    result.beta = kz[idx];
    result.e_r = std::make_unique<mfem::ParGridFunction>(&fes_port);
    result.e_i = std::make_unique<mfem::ParGridFunction>(&fes_port);
    *result.e_r = 0.0;
    *result.e_i = 0.0;
    ExtractModeFromEigenvector(fes_port, space[idx], *result.e_r, *result.e_i);

    for (auto *v : space) delete v;
    return true;
}

/*****************************************************************************/

/*! \brief Mixed ND+H1 port eigen solve; fills Et of the dominant mode. */
inline bool SolvePortModesMixed
(
    PortModeResult &result,
    double freq,
    int nev,
    int buffer,
    double beta_guess,
    mfem::Coefficient &epsilonr,
    mfem::ParFiniteElementSpace &fes_nd,
    mfem::ParMesh &port_mesh
)
{
    result = PortModeResult{};

    const int order = fes_nd.FEColl()->GetOrder();
    mfem::H1_FECollection fec_h1(order, 2);
    mfem::ParFiniteElementSpace fes_h1(&port_mesh, &fec_h1);

    std::vector<std::complex<double>> kz;
    std::vector<mfem::PetscParVector *> space;
    PatternAnalysisMixed
    (
        kz, nev, buffer, beta_guess, freq, epsilonr, space, fes_nd, fes_h1,
        port_mesh
    );

    int idx = PickNearestBetaMode(kz, beta_guess);
    if (idx < 0)
    {
        idx = PickFundamentalMode(kz);
    }
    if (idx < 0)
    {
        for (auto *v : space) delete v;
        return false;
    }

    result.mode_index = idx;
    result.beta = kz[idx];
    result.e_r = std::make_unique<mfem::ParGridFunction>(&fes_nd);
    result.e_i = std::make_unique<mfem::ParGridFunction>(&fes_nd);
    *result.e_r = 0.0;
    *result.e_i = 0.0;
    ExtractModeFromEigenvector(fes_nd, space[idx], *result.e_r, *result.e_i);

    for (auto *v : space) delete v;
    return true;
}

/*****************************************************************************/

/*! \brief Solve the 2D port eigenproblem (kc²-formulation) and pick TE-like.
*
*  Matches the baseline rectangular_waveguide_te10_sweep path.
*  Propagation constant is NOT filled (caller uses β = √(k₀² − kc²)).
*/
inline bool SolvePortModesCutoff
(
    PortModeResult &result,
    double freq,
    int nev,
    int buffer,
    double kc2_target,
    double epsilonr,
    double tanloss,
    double waveguide_width,
    mfem::ParFiniteElementSpace &fes_port,
    mfem::ParMesh &port_mesh
)
{
    result = PortModeResult{};

    std::vector<std::complex<double>> eigvals;
    std::vector<mfem::PetscParVector *> space;
    PatternAnalysisAll
    (
        eigvals, nev, buffer, kc2_target, freq, epsilonr, tanloss,
        waveguide_width, space, fes_port, port_mesh
    );

    double thr = kc2_target * 0.01;
    int idx = PickNearestCutoffMode(eigvals, kc2_target, thr);
    if (idx < 0)
    {
        for (auto *v : space) delete v;
        return false;
    }

    result.mode_index = idx;
    result.kc2 = eigvals[idx].real();
    result.e_r = std::make_unique<mfem::ParGridFunction>(&fes_port);
    result.e_i = std::make_unique<mfem::ParGridFunction>(&fes_port);
    *result.e_r = 0.0;
    *result.e_i = 0.0;
    ExtractModeFromEigenvector(fes_port, space[idx], *result.e_r, *result.e_i);

    for (auto *v : space) delete v;
    return true;
}

/*****************************************************************************/

/*! \struct DriveResult
*   \brief Total-field 3D solution for one driven port.
*/
struct DriveResult
{
    std::unique_ptr<mfem::ParGridFunction> e_r; //!< real part of E_total
    std::unique_ptr<mfem::ParGridFunction> e_i; //!< imag part of E_total
};

/*****************************************************************************/

/*! \brief Solve the 3D total-field driven problem with port ABC.
*
*  Assembles Ax = B via Build3DSystem, essential BC on drive port + walls
*  (attribute 3), incident field on drive DOFs, PETSc+MUMPS LU.
*  Standalone entry point for a single drive column of the S-matrix.
*
*  \param[out] result      solution GridFunctions owned by the result
*  \param fespace          3D Nédélec space
*  \param pmesh            3D parallel mesh
*  \param k0               free-space wavenumber
*  \param epsilonr         volume relative permittivity coefficient
 *  \param gamma_abc        complex propagation constant on the ABC port
*  \param drive_attr       boundary attribute of the driven port
*  \param abc_attr         boundary attribute of the absorbing port
*  \param e_inc_r          real part of incident mode (3D space)
*  \param e_inc_i          imag part of incident mode (3D space)
*  \param wall_attr        PEC wall attribute (default 3)
*/
inline void SolveDriven3D
(
    DriveResult &result,
    mfem::ParFiniteElementSpace &fespace,
    mfem::ParMesh &pmesh,
    double k0,
    mfem::Coefficient &epsilonr,
    std::complex<double> gamma_abc,
    int drive_attr,
    int abc_attr,
    const mfem::ParGridFunction &e_inc_r,
    const mfem::ParGridFunction &e_inc_i,
    int wall_attr = 3,
    bool waveguide_abc = false
)
{
    MPI_Comm comm = pmesh.GetComm();

    mfem::ParSesquilinearForm par_a
    (
        &fespace, mfem::ComplexOperator::HERMITIAN
    );
    Build3DSystem
    (
        par_a, fespace, k0, epsilonr, gamma_abc, abc_attr, waveguide_abc
    );

    mfem::Array<int> ess_bdr(pmesh.bdr_attributes.Max());
    ess_bdr = 0;
    ess_bdr[drive_attr - 1] = 1;
    ess_bdr[wall_attr - 1] = 1;

    mfem::Array<int> ess_tdofs;
    fespace.GetEssentialTrueDofs(ess_bdr, ess_tdofs);

    int vsize = fespace.GetVSize();
    mfem::Vector x(2 * vsize);
    for (int i = 0; i < vsize; i++)
    {
        x(i) = e_inc_r(i);
        x(vsize + i) = e_inc_i(i);
    }

    mfem::ParComplexLinearForm b(&fespace);
    b = 0.0;
    b.Assemble();

    mfem::OperatorHandle A_handle;
    mfem::Vector X, B;
    par_a.FormLinearSystem(ess_tdofs, x, b, A_handle, X, B, 0);

    mfem::ComplexHypreParMatrix *Ac = NULL;
    A_handle.Get(Ac);
    mfem::HypreParMatrix *Ah = Ac->GetSystemMatrix();
    mfem::PetscParMatrix pA(Ah);

    int nlocal = Ah->GetNumRows();
    Vec pB, pX;
    VecCreateMPI(comm, nlocal, PETSC_DECIDE, &pB);
    VecCreateMPI(comm, nlocal, PETSC_DECIDE, &pX);
    VecSet(pX, 0.0);

    {
        PetscScalar *arr;
        VecGetArray(pB, &arr);
        const double *bdata = B.GetData();
        for (int i = 0; i < nlocal; i++)
        {
            arr[i] = bdata[i];
        }
        VecRestoreArray(pB, &arr);
    }

    KSP ksp;
    KSPCreate(comm, &ksp);
    KSPSetOperators(ksp, pA, pA);
    KSPSetType(ksp, KSPPREONLY);
    PC pc;
    KSPGetPC(ksp, &pc);
    PCSetType(pc, PCLU);
    PCFactorSetMatSolverType(pc, MATSOLVERMUMPS);
    KSPSetFromOptions(ksp);
    KSPSolve(ksp, pB, pX);
    KSPDestroy(&ksp);
    VecDestroy(&pB);

    {
        PetscScalar *arr;
        VecGetArray(pX, &arr);
        for (int i = 0; i < nlocal; i++)
        {
            X(i) = PetscRealPart(arr[i]);
        }
        VecRestoreArray(pX, &arr);
    }
    VecDestroy(&pX);
    delete Ah;

    par_a.RecoverFEMSolution(X, b, x);

    result.e_r = std::make_unique<mfem::ParGridFunction>(&fespace);
    result.e_i = std::make_unique<mfem::ParGridFunction>(&fespace);
    *result.e_r = 0.0;
    *result.e_i = 0.0;
    for (int i = 0; i < vsize; i++)
    {
        (*result.e_r)(i) = x(i);
        (*result.e_i)(i) = x(vsize + i);
    }
}

/*****************************************************************************/

/*! \brief Scalar-εr overload of SolveDriven3D.
*/
inline void SolveDriven3D
(
    DriveResult &result,
    mfem::ParFiniteElementSpace &fespace,
    mfem::ParMesh &pmesh,
    double k0,
    double epsilonr,
    std::complex<double> gamma_abc,
    int drive_attr,
    int abc_attr,
    const mfem::ParGridFunction &e_inc_r,
    const mfem::ParGridFunction &e_inc_i,
    int wall_attr = 3,
    bool waveguide_abc = false
)
{
    mfem::ConstantCoefficient epsr(epsilonr);
    SolveDriven3D
    (
        result, fespace, pmesh, k0, epsr, gamma_abc, drive_attr, abc_attr,
        e_inc_r, e_inc_i, wall_attr, waveguide_abc
    );
}

/*****************************************************************************/

/*! \brief Write real/imag E fields to a ParaView collection at one cycle.
*
*  \param prefix_path  directory for the .pvd / .vtu tree
*  \param name         collection base name
*  \param pmesh        mesh owning the fields
*  \param e_r          real part
*  \param e_i          imag part
*  \param cycle        ParaView cycle index (e.g. frequency index)
*  \param time         ParaView time value (e.g. freq in GHz)
*  \param order        levels of detail for HO output
*/
inline void SaveComplexFieldParaView
(
    const std::string &prefix_path,
    const std::string &name,
    mfem::ParMesh &pmesh,
    mfem::ParGridFunction &e_r,
    mfem::ParGridFunction &e_i,
    int cycle,
    double time,
    int order
)
{
    mfem::ParaViewDataCollection dc(name, &pmesh);
    dc.SetPrefixPath(prefix_path);
    dc.SetHighOrderOutput(true);
    dc.SetLevelsOfDetail(order);
    dc.SetDataFormat(mfem::VTKFormat::BINARY);
    dc.SetCycle(cycle);
    dc.SetTime(time);
    dc.RegisterField("E_real", &e_r);
    dc.RegisterField("E_imag", &e_i);
    dc.Save();
}

/*****************************************************************************/

/*! \brief Create directories recursively (no-op if they already exist). */
inline void EnsureDirectory(const std::string &path)
{
    std::filesystem::create_directories(path);
}

/*****************************************************************************/

/*! \brief Format a frequency tag like "f_10.00GHz". */
inline std::string FrequencyTag(double freq_hz)
{
    std::ostringstream os;
    os << "f_" << std::fixed << std::setprecision(2) << (freq_hz / 1e9) << "GHz";
    return os.str();
}

/*****************************************************************************/

/*! \brief Save a serial mesh in MFEM native ASCII format (.mesh / .msh).
*
*  Preserves volume (element) attributes and boundary attributes
*  (materials + PEC wall segments on extracted ports).
*/
inline void SaveMeshMFEM(const mfem::Mesh &mesh, const std::string &path)
{
    std::ofstream ofs(path);
    MFEM_VERIFY(ofs, "SaveMeshMFEM(): cannot open " << path);
    ofs.precision(16);
    mesh.Print(ofs);
}

/*****************************************************************************/

/*! \brief Save a GridFunction in MFEM native ASCII format (.gf). */
inline void SaveGridFunctionMFEM
(
    const mfem::GridFunction &gf,
    const std::string &path
)
{
    std::ofstream ofs(path);
    MFEM_VERIFY(ofs, "SaveGridFunctionMFEM(): cannot open " << path);
    ofs.precision(16);
    gf.Save(ofs);
}

/*****************************************************************************/

/*! \brief Save dominant port mode fields and metadata under dir.
*
*  Writes mode_r.gf, mode_i.gf, meta.txt and ParaView E_real/E_imag.
*/
inline void SavePortModeResult
(
    const std::string &dir,
    PortModeResult &result,
    mfem::ParMesh &port_mesh,
    int cycle,
    double freq_hz,
    int order,
    bool write_paraview = true
)
{
    EnsureDirectory(dir);
    if (result.e_r)
    {
        SaveGridFunctionMFEM(*result.e_r, dir + "/mode_r.gf");
    }
    if (result.e_i)
    {
        SaveGridFunctionMFEM(*result.e_i, dir + "/mode_i.gf");
    }
    std::ofstream meta(dir + "/meta.txt");
    MFEM_VERIFY(meta, "SavePortModeResult(): cannot open meta.txt");
    meta << std::setprecision(16);
    meta << "freq_Hz " << freq_hz << "\n";
    meta << "mode_index " << result.mode_index << "\n";
    meta << "beta_real " << result.beta.real() << "\n";
    meta << "beta_imag " << result.beta.imag() << "\n";
    meta << "kc2 " << result.kc2 << "\n";
    if (write_paraview && result.e_r && result.e_i)
    {
        SaveComplexFieldParaView
        (
            dir + "/paraview", "E", port_mesh, *result.e_r, *result.e_i,
            cycle, freq_hz / 1e9, order
        );
    }
}

/*****************************************************************************/

/*! \brief Save 3D drive solution (MFEM .gf + optional ParaView). */
inline void SaveDriveResult
(
    const std::string &dir,
    DriveResult &result,
    mfem::ParMesh &pmesh,
    int cycle,
    double freq_hz,
    int order,
    bool write_paraview = true
)
{
    EnsureDirectory(dir);
    if (result.e_r)
    {
        SaveGridFunctionMFEM(*result.e_r, dir + "/E_real.gf");
    }
    if (result.e_i)
    {
        SaveGridFunctionMFEM(*result.e_i, dir + "/E_imag.gf");
    }
    if (write_paraview && result.e_r && result.e_i)
    {
        SaveComplexFieldParaView
        (
            dir + "/paraview", "E", pmesh, *result.e_r, *result.e_i,
            cycle, freq_hz / 1e9, order
        );
    }
}

/*****************************************************************************/
