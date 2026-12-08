#pragma once
// Cross-section of a slanted cabinet (MODEL §5.6): the internal polygon Ω of §5.6.1, its P2 finite-element mesh and the
// Neumann eigenproblem of §5.6.2. Exposed so that the mesh, the solver and the boundary integral can be tested against the
// rectangle (§16 rows 25–28). Internal frame (MODEL §5.1, §5.6.1): y' = y − t_w, z' = −(z + t_b).
#include <array>
#include <vector>

#include "boxwright/config/cabinet_config.hpp"

namespace bw::cavity {

// Ω in the internal frame (MODEL §5.6.1): the rectangle [0, Ly] × [0, Lz] with the right triangle (Ly2, 0), (Ly, 0),
// (Ly, h3) removed. At θ = 0 it is the rectangle, with h3 = 0 and Ly2 = H/2 − t_w.
struct SlantSection {
    double Ly = 0.0, Lz = 0.0;  // bounding dimensions L_y, L_z, m
    double Ly2 = 0.0;           // y' of the hinge vertex on the lower wall, m
    double h3 = 0.0;            // z' of the vertex (Ly, h3) on the far side, m
    double area = 0.0;          // A_Ω = Ly·Lz − ½(Ly − Ly2)·h3, m²
    double perimeter = 0.0;     // P_Ω, m
    // (y', z') of (0,0), (Ly2,0), (Ly,h3), (Ly,Lz), (0,Lz): counter-clockwise, so the interior is on the left of each side.
    std::array<std::array<double, 2>, 5> vertices{};
};

// Geometry of Ω for a configuration whose slant angle is admissible (MODEL §5.6.1). Throws std::invalid_argument if the
// angle is outside [0°, 90°) or Ω is not admissible (L_y2 > 0 and L_z > h_3, §5.6.1, §5.6.7(iv)).
SlantSection slantSection(const CabinetConfig& c);

// True if (y', z') lies in the closed Ω, to within tol (m): on the interior side of every side (MODEL §5.6.1).
bool insideSection(const SlantSection& s, double y, double z, double tol);

// The rear face of a driver (MODEL §5.6.3) is the disk of radius a in the plane through its centre (y', z') that is spanned by
// x̂ and the unit tangent (ty, tz) of the baffle. Its footprint in the (y', z') plane is the segment (y', z') ± a(ty, tz), which
// lies in Ω iff both ends do, since Ω is convex. The disk must lie in Ω (§5.6.7(v)): a cutout may sit on one face only.
bool rearDiskInsideSection(const SlantSection& s, double y, double z, double ty, double tz, double a);

// P2 triangulation of Ω (MODEL §5.6.2): the shear-mapped quadrilateral grid, each cell split into two triangles, with
// six-node Lagrange elements (corners 0, 1, 2 then the midpoints of edges 01, 12, 20). The grid is refined until the longest
// corner-to-corner edge of the realised mesh is at most hTarget (§5.6.2: element edge h ≤ λ₁/5, with P2 nodes at h/2).
struct SectionMesh {
    std::vector<std::array<double, 2>> nodes;  // (y', z') of every P2 node, m
    std::vector<std::array<int, 6>> tris;      // node indices of each triangle
    std::vector<std::array<int, 3>> boundary;  // boundary edges: end a, end b, midpoint (P2 node index)
    double maxEdge = 0.0;                      // longest edge of the realised mesh, m
};
SectionMesh buildSectionMesh(const SlantSection& s, double hTarget);

// A point of Ω with its triangle and barycentric coordinates, for evaluating a P2 field there.
struct SectionPoint {
    int tri = -1;
    std::array<double, 3> bary{0.0, 0.0, 0.0};
};
// Finds the triangle containing (y', z'). Returns false if the point lies outside Ω.
bool locateInSection(const SectionMesh& m, double y, double z, SectionPoint& p);
// Value of a P2 nodal field at a located point.
double sectionValue(const SectionMesh& m, const std::vector<double>& nodal, const SectionPoint& p);

// Cross-section modes (MODEL §5.6.2): every mode with κ < κmax, ascending, with κ_0 ≈ 0 first. Nodal values are normalised
// so that ∫Φ_m² dA = A_Ω, the normalisation of §5.6.2. Modes above f_1 are not returned (they carry no weight, §5.6.2).
struct CrossSectionModes {
    std::vector<double> kappa;              // κ_m, m⁻¹
    std::vector<std::vector<double>> phi;   // Φ_m at every P2 node
    int inertiaCount = 0;                   // negative pivots of K − κmax²M, i.e. eigenvalues below κmax² (Sylvester)
    double maxResidual = 0.0;               // max_m ‖Kφ − κ²Mφ‖ / (κmax²‖Mφ‖): relative residual of the returned pairs
};
// Solves K φ = κ² M φ on the mesh, with Neumann walls (MODEL §5.6.2). Throws std::runtime_error if the Ritz set cannot be
// made complete with the Krylov space the mesh allows (the count of Sylvester's law must be matched).
CrossSectionModes solveCrossSection(const SectionMesh& m, double area, double kappaMax);

// ∮_∂Ω Φ² ds (MODEL §5.6.4): 3-point Gauss rule on every boundary edge, exact for Φ² on a P2 edge (a quartic).
double boundarySquaredIntegral(const SectionMesh& m, const std::vector<double>& nodal);

} // namespace bw::cavity
