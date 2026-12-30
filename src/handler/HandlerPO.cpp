#include "../scattering/ReturnedBeams.h"
#include "HandlerPO.h"
#include "../CpuTraceSchedule.h"
#include <future>
#include "HandlerPO_fast.h"
#include "HandlerPO_avx.h"
#include "PoleMueller.h"
#include "BigIntegerUtils.hh"

#include "Mueller.hpp"
#include <iostream>
#include <iomanip>
#include <fstream>
#include <cmath>
#include <chrono>
#include <algorithm>
#include <cfloat>
#include <cerrno>
#include <cstdlib>
#include <stdexcept>

bool HandlerPO::IsParticleBeam(const Beam &beam)
{
    return beam.lastFacetId != __INT_MAX__ && beam.lastFacetId != -1;
}

bool HandlerPO::HasInternalOpticalPath(const Beam &beam)
{
    return IsParticleBeam(beam) && beam.nActs > 0;
}

namespace {
double SurfaceOrientationSign(const Particle& particle, const Beam& beam,
                              const Point3f& polygonNormal)
{
    if (beam.lastFacetId == __INT_MAX__ || beam.lastFacetId == -1) return -1.;
    // Aperture winding differs between convex and clipped nonconvex tracing.
    // The surface-current normal must be consistent regardless of path depth.
    return DotProduct(polygonNormal,
                      particle.facets[beam.lastFacetId].in_normal) >= 0. ? 1. : -1.;
}
}

// ---- Timing accumulators (static, printed at program exit) ----
static double g_time_rotateJones_us    = 0;
static double g_time_diffractFast_us   = 0;
static double g_time_computeFnJones_us = 0;
static double g_time_matmul_us         = 0;
static double g_time_mueller_us        = 0;
static double g_time_addToMueller_us   = 0;
static double g_time_beamLoop_us       = 0;
static double g_time_handleBeams_us    = 0;
static long long g_count_directions    = 0;
static long long g_count_beams         = 0;
static int g_handleBeams_calls         = 0;

static struct TimingPrinter {
    ~TimingPrinter() {
        if (g_handleBeams_calls == 0) return;
        std::cerr << "\n===== HandlerPO TIMING BREAKDOWN =====\n";
        std::cerr << "HandleBeams calls: " << g_handleBeams_calls << "\n";
        std::cerr << "Total beams processed: " << g_count_beams << "\n";
        std::cerr << "Total direction evaluations: " << g_count_directions << "\n";
        std::cerr << std::fixed << std::setprecision(3);
        std::cerr << "HandleBeams total:    " << g_time_handleBeams_us/1e6 << " s\n";
        std::cerr << "  Beam loop total:    " << g_time_beamLoop_us/1e6 << " s\n";
        std::cerr << "  RotateJones:        " << g_time_rotateJones_us/1e6 << " s\n";
        std::cerr << "  DiffractInclineFast:" << g_time_diffractFast_us/1e6 << " s\n";
        std::cerr << "  ComputeFnJones:     " << g_time_computeFnJones_us/1e6 << " s\n";
        std::cerr << "  MatMul (fres*rot*fn):" << g_time_matmul_us/1e6 << " s\n";
        std::cerr << "  Mueller conversion: " << g_time_mueller_us/1e6 << " s\n";
        std::cerr << "  AddToMueller:       " << g_time_addToMueller_us/1e6 << " s\n";
        double accounted = g_time_rotateJones_us + g_time_diffractFast_us
                         + g_time_computeFnJones_us + g_time_matmul_us
                         + g_time_mueller_us + g_time_addToMueller_us;
        std::cerr << "  Accounted:          " << accounted/1e6 << " s\n";
        std::cerr << "  Unaccounted:        " << (g_time_beamLoop_us - accounted)/1e6 << " s\n";
        if (g_count_directions > 0) {
            std::cerr << "  Per direction (ns): " << (g_time_beamLoop_us*1000.0)/g_count_directions << "\n";
        }
        std::cerr << "======================================\n";
    }
} g_timingPrinter;

HandlerPO::HandlerPO(Particle *particle, Light *incidentLight, int nTheta,
                     double wavelength)
    : Handler(particle, incidentLight, nTheta, wavelength)
{
    m_beamCutoffStatistics = std::make_shared<BeamCutoffStatistics>();
    m_fftStatistics = std::make_shared<FftInterpolationStatistics>();
    m_Lp = new matrix(4, 4);

    (*m_Lp)[0][0] = 1;
    (*m_Lp)[0][1] = 0;
    (*m_Lp)[0][2] = 0;
    (*m_Lp)[0][3] = 0;

    (*m_Lp)[1][0] = 0;
    (*m_Lp)[1][3] = 0;

    (*m_Lp)[2][0] = 0;
    (*m_Lp)[2][3] = 0;

    (*m_Lp)[3][0] = 0;
    (*m_Lp)[3][1] = 0;
    (*m_Lp)[3][2] = 0;
    (*m_Lp)[3][3] = 1;

    m_Ln = new matrix(4, 4);

    (*m_Ln) = (*m_Lp);
}

HandlerPO::~HandlerPO()
{
    delete m_Lp;
    delete m_Ln;
}

void HandlerPO::CleanJ()
{
    m_diffractedMatrices.clear();
    Arr2DC tmp(m_sphere.nAzimuth + 1, m_sphere.nZenith + 1, 2, 2);
    tmp.ClearArr();

    for (unsigned q = 0; q < m_tracks->size() + 1; q++)
    {
        m_diffractedMatrices.push_back(tmp);
    }
}

void HandlerPO::WriteMatricesToFile(std::string &destName, double nrg)
{
//    if (!m_tracks->shouldComputeTracksOnly)
    {
        std::ofstream outFile(destName + ".dat", std::ios::app);
        if (!outFile.is_open())
            throw std::runtime_error(
                "cannot open Mueller output '" + destName
                + ".dat'.\n  Fix: verify output permissions and free disk space.");

		outFile << std::setprecision(17);

        outFile /*<< std::to_string(m_sphere.radius) << ' '*/
                << std::to_string(m_sphere.nZenith) << ' '
                << std::to_string(m_sphere.nAzimuth);

        for (int t = 0; t <= m_sphere.nZenith; ++t)
        {
            double tt = RadToDeg(m_sphere.GetZenith(t));

            for (int p = 0; p < m_sphere.nAzimuth; ++p)
            {
                double fi = -((double)p)*m_sphere.azinuthStep;
                double degPhi = RadToDeg(-fi);
                outFile << std::endl << tt << " " << degPhi << " " << nrg << " ";

                matrix m = M(p, t);
                outFile << m;
            }
        }
        outFile.flush();
        if (!outFile)
            throw std::runtime_error(
                "failed while writing Mueller output '" + destName
                + ".dat'.\n  Fix: verify free disk space and filesystem health.");
    }
}

void HandlerPO::WriteGroupMatrices(Arr2D &matrices, const std::string &name)
{
    auto &Lp = *m_Lp;

    std::ofstream outFile(name, std::ios::out);
    if (!outFile.is_open())
        throw std::runtime_error(
            "cannot open group output '" + name
            + "'.\n  Fix: verify output permissions and free disk space.");

    outFile << std::setprecision(17);

    outFile /*<< std::to_string(m_sphere.radius) << ' '*/
            << std::to_string(m_sphere.nZenith) << ' '
            << std::to_string(m_sphere.nAzimuth);

    matrix sum(4, 4);

    for (int t = m_sphere.nZenith; t >= 0; --t)
    {
        sum.Fill(0.0);
        const double outputTheta = m_sphere.zenithEnd - m_sphere.GetZenith(t);
        const bool isForwardPole = PoleMueller::IsForward(outputTheta);
        const bool isBackwardPole = PoleMueller::IsBackward(outputTheta);
        double tt = RadToDeg(outputTheta);

        for (int p = 0; p < m_sphere.nAzimuth; ++p)
        {
            double fi = -((double)p)*m_sphere.azinuthStep;
            matrix m = matrices(p, t);

            Lp[1][1] = cos(2*fi);
            Lp[1][2] = sin(2*fi);
            Lp[2][1] = -Lp[1][2];
            Lp[2][2] = Lp[1][1];

            if (isForwardPole || isBackwardPole)
                sum += m;
            else
                sum += m*Lp;
        }

        sum /= m_sphere.nAzimuth;
        if (isBackwardPole)
            PoleMueller::ApplyBackward(sum);
        else if (isForwardPole)
            PoleMueller::ApplyForward(sum);

        outFile << std::endl << tt << " ";
        outFile << sum;
    }
    outFile.flush();
    if (!outFile)
        throw std::runtime_error(
            "failed while writing group output '" + name
            + "'.\n  Fix: verify free disk space and filesystem health.");
}

void HandlerPO::WriteJonesToFile(const std::string &destName)
{
    std::string jonesFile = destName + "_jones.dat";
    std::ofstream outFile(jonesFile, std::ios::out);
    if (!outFile.is_open())
        throw std::runtime_error(
            "cannot open Jones output '" + jonesFile
            + "'.\n  Fix: verify output permissions and free disk space.");
    outFile << std::scientific << std::setprecision(15);

    outFile << "# theta(deg) phi(deg)"
            << " J00_re J00_im J01_re J01_im"
            << " J10_re J10_im J11_re J11_im" << std::endl;

    for (int t = 0; t <= m_sphere.nZenith; ++t)
    {
        double theta_deg = RadToDeg(m_sphere.GetZenith(t));

        for (int p = 0; p < m_sphere.nAzimuth; ++p)
        {
            double phi_deg = RadToDeg(p * m_sphere.azinuthStep);

            // Sum Jones matrices from all groups (coherent sum)
            complex j00(0, 0), j01(0, 0), j10(0, 0), j11(0, 0);

            for (size_t q = 0; q < m_diffractedMatrices.size(); ++q)
            {
                matrixC jq = m_diffractedMatrices[q](p, t);
                j00 += jq[0][0];
                j01 += jq[0][1];
                j10 += jq[1][0];
                j11 += jq[1][1];
            }

            outFile << theta_deg << " " << phi_deg
                    << " " << real(j00) << " " << imag(j00)
                    << " " << real(j01) << " " << imag(j01)
                    << " " << real(j10) << " " << imag(j10)
                    << " " << real(j11) << " " << imag(j11)
                    << std::endl;
        }
    }
    outFile.flush();
    if (!outFile)
        throw std::runtime_error(
            "failed while writing Jones output '" + jonesFile
            + "'.\n  Fix: verify free disk space and filesystem health.");
}

void HandlerPO::WriteTotalMatricesToFile(const std::string &destName)
{
    if (m_tracks->shouldOutputGroups)
    {
        for (size_t i = 0; i < m_diffractedMatrices.size(); ++i)
        {
            if ((*m_tracks)[i].size != 0)
            {
                const std::string subname = (*m_tracks)[i].CreateGroupName();
                const std::string &filename = destName + '_' +  subname;
                WriteGroupMatrices(m_groupMatrices[i], filename);
            }
        }

        WriteGroupMatrices(M, destName + "_total.dat");
    }
}

// double HandlerPO::ComputeTotalScatteringEnergy()
// {
//     double D_tot = 0;

//     for (int t = 0; t <= m_sphere.nZenith; ++t)
//     {
//         for (int p = 0; p <= m_sphere.nAzimuth; ++p)
//         {
//             matrix m = M(p, t);
//             D_tot += m[0][0];
//         }
//     }

//     return D_tot;
// }

void HandlerPO::RotateJones(const Beam &beam, const BeamInfo &info,
                            const Vector3d &vf, const Vector3d &direction,
                            matrixC &matrix) const
{
    auto &dir = direction;

    Vector3d vt = CrossProductD(vf, dir);
    double vtLength = LengthD(vt);
    if (!(vtLength > std::sqrt(DBL_EPSILON)) || !std::isfinite(vtLength))
    {
        Point3d reference = std::fabs(dir.x) <= std::fabs(dir.y)
                          && std::fabs(dir.x) <= std::fabs(dir.z)
                          ? Point3d(1, 0, 0)
                          : (std::fabs(dir.y) <= std::fabs(dir.z)
                             ? Point3d(0, 1, 0) : Point3d(0, 0, 1));
        vt = CrossProductD(reference, dir);
        vtLength = LengthD(vt);
    }
    if (!(vtLength > DBL_MIN) || !std::isfinite(vtLength))
    {
        matrix.Fill(complex(0.0, 0.0));
        return;
    }
    vt = vt/vtLength;

    Vector3f NT = CrossProduct(info.normal, info.beamBasis);
    Vector3f NE = CrossProduct(info.normal, beam.polarizationBasis);

    Vector3d NTd = Vector3d(NT.cx, NT.cy, NT.cz);
    Vector3d NPd = Vector3d(NE.cx, NE.cy, NE.cz);

    Point3f DT = CrossProduct(beam.direction, info.beamBasis);
    Point3f DP = CrossProduct(beam.direction, beam.polarizationBasis);

    Point3d DTd = Point3d(DT.cx, DT.cy, DT.cz);
    Point3d DPd = Point3d(DP.cx, DP.cy, DP.cz);

    const Point3d nd = info.normal;

    // BAC-CAB: dir × (dir × X) = dir(dir·X) - X  (dir is unit vector)
    // So: dir×NT - dir×(dir×(n×DT)) = dir×NT + (n×DT) - dir*(dir·(n×DT))
    Point3d nxDT = CrossProductD(nd, DTd);
    Point3d cpT = CrossProductD(dir, NTd) + nxDT - dir * DotProductD(dir, nxDT);

    Point3d nxDP = CrossProductD(nd, DPd);
    Point3d cpP = CrossProductD(dir, NPd) + nxDP - dir * DotProductD(dir, nxDP);

    matrix[0][0] = DotProductD(cpT, vt)/2.0;
    matrix[0][1] = DotProductD(cpP, vt)/2.0;
    matrix[1][0] = DotProductD(cpT, vf)/2.0;
    matrix[1][1] = DotProductD(cpP, vf)/2.0;
}

void HandlerPO::PrecomputePolData(const Beam &beam, const BeamInfo &info,
                                   BeamPolData &pd)
{
    Vector3f NT = CrossProduct(info.normal, info.beamBasis);
    Vector3f NE = CrossProduct(info.normal, beam.polarizationBasis);
    pd.NTd = Vector3d(NT.cx, NT.cy, NT.cz);
    pd.NPd = Vector3d(NE.cx, NE.cy, NE.cz);

    Point3f DT = CrossProduct(beam.direction, info.beamBasis);
    Point3f DP = CrossProduct(beam.direction, beam.polarizationBasis);
    Point3d DTd(DT.cx, DT.cy, DT.cz);
    Point3d DPd(DP.cx, DP.cy, DP.cz);

    Point3d nd(info.normal.cx, info.normal.cy, info.normal.cz);
    pd.nxDT = CrossProductD(nd, DTd);
    pd.nxDP = CrossProductD(nd, DPd);
}

void HandlerPO::RotateJonesFast(const BeamPolData &pd,
                                 const Vector3d &vf, const Vector3d &dir,
                                 matrixC &matrix)
{
    Vector3d vt = CrossProductD(vf, dir);
    double vtLen = LengthD(vt);
    if (vtLen > 1e-15) vt = vt / vtLen;

    // cpT = dir×NTd + nxDT - dir*(dir·nxDT)
    Point3d cpT = CrossProductD(dir, pd.NTd) + pd.nxDT - dir * DotProductD(dir, pd.nxDT);
    Point3d cpP = CrossProductD(dir, pd.NPd) + pd.nxDP - dir * DotProductD(dir, pd.nxDP);

    matrix[0][0] = complex(DotProductD(cpT, vt) * 0.5, 0);
    matrix[0][1] = complex(DotProductD(cpP, vt) * 0.5, 0);
    matrix[1][0] = complex(DotProductD(cpT, vf) * 0.5, 0);
    matrix[1][1] = complex(DotProductD(cpP, vf) * 0.5, 0);
}

void HandlerPO::KarczewskiJones(const Beam &beam, const BeamInfo &info,
                                 const Vector3d &vf_out, const Vector3d &direction,
                                 matrixC &matrix) const
{
    const auto useStableDefault = [&]() {
        RotateJones(beam, info, vf_out, direction, matrix);
    };
    const double basisTolerance = std::sqrt(DBL_EPSILON);
    // =========================================================================
    // GOAD-compatible Karczewski pipeline (replicates diff2.rs)
    // =========================================================================
    //
    // IMPORTANT: This implementation computes the Karczewski matrix in aperture
    // frame but does NOT fully replicate GOAD's 5-step coordinate pipeline.
    // As a result:
    //   - M11 is IDENTICAL to RotateJones (proven: ||R|| = ||K||, same Frobenius
    //     norm, so M11 = (1/2)||A||^2_F is the same regardless of formalism).
    //   - M33, M34, M44 DIFFER from GOAD at phi != 0 because the matrix STRUCTURE
    //     differs (off-diagonal elements reach ±0.87 for RotateJones vs ±0.001
    //     for Karczewski).
    //   - Fixing M33/M34/M44 to match GOAD would require replicating the full
    //     coordinate transformation pipeline, which is extremely complex.
    //
    // STATUS: Experimental. Use for M33/M34/M44 research only.
    // For M11: results are identical to default RotateJones.
    // =========================================================================
    //
    // GOAD pipeline:
    //   1. Build rot3: lab -> aperture frame (face in xy, beam e_perp along +y)
    //   2. Transform prop and k_obs into aperture frame
    //   3. Compute Karczewski matrix + e_perp (m vector) in aperture frame
    //   4. Compute rot4: rotation from Karczewski basis to scattering plane basis
    //   5. Compute prerotation: rotation from incident beam frame to scattering plane
    //   6. result = rot4 × Karczewski × prerotation  (ampl is handled separately)
    //
    // In MBS, beam.J (the amplitude matrix) is multiplied in ApplyDiffraction,
    // so here we only return: rot4 × Karczewski × prerotation
    // =========================================================================

    // --- Step 1: Build aperture coordinate system ---
    // z_ap = face normal (pointing in beam propagation direction)
    Point3d z_ap = info.normald;
    const double zLength = LengthD(z_ap);
    if (!(zLength > basisTolerance) || !std::isfinite(zLength))
    {
        useStableDefault();
        return;
    }
    z_ap = z_ap/zLength;

    // Project beam's polarizationBasis (e_perp) onto the face plane -> y_ap
    Point3f bp = beam.polarizationBasis;
    Point3d e_perp_beam(bp.cx, bp.cy, bp.cz);
    double dot_en = DotProductD(e_perp_beam, z_ap);
    Point3d y_ap(e_perp_beam.x - dot_en*z_ap.x,
                 e_perp_beam.y - dot_en*z_ap.y,
                 e_perp_beam.z - dot_en*z_ap.z);
    double y_len = LengthD(y_ap);
    if (!(y_len > basisTolerance) || !std::isfinite(y_len)) {
        // Fallback: beam e_perp is parallel to normal, use MBS default axes
        y_ap = info.verAxis - z_ap*DotProductD(info.verAxis, z_ap);
        y_len = LengthD(y_ap);
    }
    if (!(y_len > basisTolerance) || !std::isfinite(y_len))
    {
        Point3d reference = std::fabs(z_ap.x) <= std::fabs(z_ap.y)
                          && std::fabs(z_ap.x) <= std::fabs(z_ap.z)
                          ? Point3d(1, 0, 0)
                          : (std::fabs(z_ap.y) <= std::fabs(z_ap.z)
                             ? Point3d(0, 1, 0) : Point3d(0, 0, 1));
        y_ap = CrossProductD(z_ap, reference);
        y_len = LengthD(y_ap);
    }
    if (!(y_len > basisTolerance) || !std::isfinite(y_len))
    {
        useStableDefault();
        return;
    }
    y_ap = y_ap / y_len;

    // x_ap completes right-handed system: x = y × z
    Point3d x_ap = CrossProductD(y_ap, z_ap);
    double x_len = LengthD(x_ap);
    if (!(x_len > basisTolerance) || !std::isfinite(x_len))
    {
        useStableDefault();
        return;
    }
    x_ap = x_ap / x_len;

    // rot3 matrix: transforms lab vector v to aperture frame
    // rot3 * v = (v·x_ap, v·y_ap, v·z_ap)
    // Row 0 = x_ap, Row 1 = y_ap, Row 2 = z_ap

    // --- Step 2: Transform directions into aperture frame ---
    Point3f bd = beam.direction;
    Point3d prop(bd.cx*x_ap.x + bd.cy*x_ap.y + bd.cz*x_ap.z,
                 bd.cx*y_ap.x + bd.cy*y_ap.y + bd.cz*y_ap.z,
                 bd.cx*z_ap.x + bd.cy*z_ap.y + bd.cz*z_ap.z);

    Point3d k(direction.x*x_ap.x + direction.y*x_ap.y + direction.z*x_ap.z,
              direction.x*y_ap.x + direction.y*y_ap.y + direction.z*y_ap.z,
              direction.x*z_ap.x + direction.y*z_ap.y + direction.z*z_ap.z);

    const double propLength = LengthD(prop);
    const double kLength = LengthD(k);
    if (!(propLength > basisTolerance) || !(kLength > basisTolerance)
        || !std::isfinite(propLength) || !std::isfinite(kLength))
    {
        useStableDefault();
        return;
    }
    prop = prop/propLength;
    k = k/kLength;

    // --- Step 3: Karczewski matrix in aperture frame ---
    double Kx = prop.x, Ky = prop.y, Kz = prop.z;
    double kx = k.x, ky = k.y, kz = k.z;

    const double r_k = std::hypot(kx, kz);
    const double r_K = std::hypot(Kx, Kz);
    if (!(r_k > basisTolerance) || !(r_K > basisTolerance)
        || !std::isfinite(r_k) || !std::isfinite(r_K))
    {
        useStableDefault();
        return;
    }
    const double frac = r_k/r_K;

    double a1m = -Kz * frac;
    double b2m = -kz / frac;
    double a1e = b2m;
    double b2e = a1m;
    double b1m = -kx*ky/frac + Kx*Ky*frac;
    double a2e = -b1m;

    double D00 = 0.5*(a1m + a1e);
    double D01 = 0.5*b1m;
    double D10 = 0.5*a2e;
    double D11 = 0.5*(b2m + b2e);

    // Karczewski e_perp (m vector) in aperture frame
    Point3d m_vec(-kx*ky/r_k, r_k, -ky*kz/r_k);

    // --- Step 4: rot4 in aperture frame ---
    // GOAD: hc = rot3 * scattering_e_perp (vf_out in lab)
    // Transform vf_out (scattering e_perp, lab frame) into aperture frame
    Point3d hc(vf_out.x*x_ap.x + vf_out.y*x_ap.y + vf_out.z*x_ap.z,
               vf_out.x*y_ap.x + vf_out.y*y_ap.y + vf_out.z*y_ap.z,
               vf_out.x*z_ap.x + vf_out.y*z_ap.y + vf_out.z*z_ap.z);

    // GOAD rotation_matrix(e_perp_in=m_vec, e_perp_out=hc, prop=k):
    //   dot1 = hc · m_vec
    //   evo2 = k × m_vec, normalized
    //   dot2 = hc · evo2
    //   result = [[dot1, dot2], [-dot2, dot1]] / sqrt(|det|)
    double dot1 = DotProductD(hc, m_vec);
    Point3d evo2 = CrossProductD(k, m_vec);
    double evo2_len = LengthD(evo2);
    if (!(evo2_len > basisTolerance) || !std::isfinite(evo2_len))
    {
        useStableDefault();
        return;
    }
    evo2 = evo2 / evo2_len;
    double dot2 = DotProductD(hc, evo2);

    double det4 = dot1*dot1 + dot2*dot2;
    if (!(det4 > basisTolerance*basisTolerance) || !std::isfinite(det4))
    {
        useStableDefault();
        return;
    }
    double inv_sqrt_det4 = 1.0/std::sqrt(det4);

    double r4_00 = dot1*inv_sqrt_det4, r4_01 = dot2*inv_sqrt_det4;
    double r4_10 = -dot2*inv_sqrt_det4, r4_11 = dot1*inv_sqrt_det4;

    // --- Step 5: prerotation ---
    // GOAD: prerotation = rotation_matrix(incident.e_perp, scattering_e_perp, incident.prop)^T
    // incident.e_perp = m_incidentLight->polarizationBasis (lab frame)
    // scattering_e_perp = vf_out (lab frame)
    // incident.prop = -m_incidentLight->direction (GOAD uses prop pointing along beam travel)
    //
    // In MBS, beam.polarizationBasis has already been rotated from incident
    // to the beam's own frame. The Jones matrix beam.J encodes this.
    // But KarczewskiJones is a replacement for RotateJones which does the
    // coordinate transformation from beam frame to scattering frame.
    // The prerotation in GOAD handles the same thing: rotating from the
    // incident beam's polarization frame into the scattering plane frame.
    //
    // MBS incident beam: polarizationBasis and direction are in lab frame
    Point3d inc_e_perp(m_incidentLight->polarizationBasis.cx,
                       m_incidentLight->polarizationBasis.cy,
                       m_incidentLight->polarizationBasis.cz);
    Point3d inc_prop(-m_incidentLight->direction.cx,
                     -m_incidentLight->direction.cy,
                     -m_incidentLight->direction.cz);

    // rotation_matrix(e_perp_in=inc_e_perp, e_perp_out=vf_out, prop=inc_prop)
    double pre_dot1 = DotProductD(vf_out, inc_e_perp);
    Point3d pre_evo2 = CrossProductD(inc_prop, inc_e_perp);
    double pre_evo2_len = LengthD(pre_evo2);
    if (!(pre_evo2_len > basisTolerance) || !std::isfinite(pre_evo2_len))
    {
        useStableDefault();
        return;
    }
    pre_evo2 = pre_evo2 / pre_evo2_len;
    double pre_dot2 = DotProductD(vf_out, pre_evo2);

    double pre_det = pre_dot1*pre_dot1 + pre_dot2*pre_dot2;
    if (!(pre_det > basisTolerance*basisTolerance) || !std::isfinite(pre_det))
    {
        useStableDefault();
        return;
    }
    double pre_norm = 1.0/std::sqrt(pre_det);

    // rotation_matrix result (before transpose)
    double pr_00 = pre_dot1*pre_norm, pr_01 = pre_dot2*pre_norm;
    double pr_10 = -pre_dot2*pre_norm, pr_11 = pre_dot1*pre_norm;

    // Transpose for prerotation
    double pre_00 = pr_00, pre_01 = pr_10;
    double pre_10 = pr_01, pre_11 = pr_11;

    // --- Step 6: Combine: rot4 × Karczewski × prerotation ---
    // First: temp = rot4 × Karczewski
    double t00 = r4_00*D00 + r4_01*D10;
    double t01 = r4_00*D01 + r4_01*D11;
    double t10 = r4_10*D00 + r4_11*D10;
    double t11 = r4_10*D01 + r4_11*D11;

    // Then: result = temp × prerotation
    matrix[0][0] = complex(t00*pre_00 + t01*pre_10, 0);
    matrix[0][1] = complex(t00*pre_01 + t01*pre_11, 0);
    matrix[1][0] = complex(t10*pre_00 + t11*pre_10, 0);
    matrix[1][1] = complex(t10*pre_01 + t11*pre_11, 0);
    for (int row = 0; row < 2; ++row)
    {
        for (int column = 0; column < 2; ++column)
        {
            if (!std::isfinite(real(matrix[row][column]))
                || !std::isfinite(imag(matrix[row][column])))
            {
                useStableDefault();
                return;
            }
        }
    }
}

matrixC HandlerPO::ApplyDiffractionFast(const Beam &beam, const BeamInfo &info,
                                        const BeamEdgeData &edgeData,
                                        const Point3d &beamDirD,
                                        const Vector3d &direction,
                                        const Vector3d &vf)
{
    auto t0 = std::chrono::high_resolution_clock::now();
    matrixC fnJones = ComputeFnJones(beam.J, info, direction);
    fnJones *= SurfaceOrientationSign(*m_particle, beam, info.normal);
    auto t1 = std::chrono::high_resolution_clock::now();

    matrixC jones_rot(2, 2);
    if (useKarczewski)
        KarczewskiJones(beam, info, vf, direction, jones_rot);
    else
        RotateJones(beam, info, vf, direction, jones_rot);
    auto t2 = std::chrono::high_resolution_clock::now();

    complex fresnel = DiffractInclineFast(info, edgeData, beamDirD, direction);
    auto t3 = std::chrono::high_resolution_clock::now();

    if (isnan(real(fresnel)))
        return matrixC(2, 2);

    matrixC result = fresnel*jones_rot*fnJones;
    auto t4 = std::chrono::high_resolution_clock::now();

    g_time_computeFnJones_us += std::chrono::duration<double, std::micro>(t1 - t0).count();
    g_time_rotateJones_us    += std::chrono::duration<double, std::micro>(t2 - t1).count();
    g_time_diffractFast_us   += std::chrono::duration<double, std::micro>(t3 - t2).count();
    g_time_matmul_us         += std::chrono::duration<double, std::micro>(t4 - t3).count();

    return result;
}

matrixC HandlerPO::ApplyDiffractionFast2(const Beam &beam, const BeamInfo &info,
                                         const BeamEdgeData &edgeData,
                                         const Point3d &beamDirD,
                                         const matrixC &J_phased,
                                         bool isExternal,
                                         const Vector3d &direction,
                                         const Vector3d &vf)
{
    // Every aperture, including an incident-field (shadow) facet, carries
    // the phase exp(ik[(k_in-k_out).center + opticalPath]).
    const complex dirPhase = exp_im(-m_waveIndex * DotProductD(direction, info.center));
    matrixC jones_rot(2, 2);
    RotateJones(beam, info, vf, direction, jones_rot);

    complex fresnel = DiffractInclineFast(info, edgeData, beamDirD, direction);

    if (isnan(real(fresnel)))
        return matrixC(2, 2);

    complex combined_phase = fresnel * dirPhase;
    matrixC scaled_rot = jones_rot * combined_phase;
    matrixC result = scaled_rot * J_phased;

    return result;
}

// Fastest version: precomputed polData + edgeData + J_phased
matrixC HandlerPO::ApplyDiffractionFast3(const BeamPolData &polData,
                                          const BeamInfo &info,
                                          const BeamEdgeData &edgeData,
                                          const Point3d &beamDirD,
                                          const matrixC &J_phased,
                                          bool isExternal,
                                          const Vector3d &direction,
                                          const Vector3d &vf)
{
    // Direction-dependent phase
    complex dirPhase = fast_exp_im(-m_waveIndex * DotProductD(direction, info.center));

    // Polarization rotation (uses precomputed beam-independent data)
    matrixC jones_rot(2, 2);
    RotateJonesFast(polData, vf, direction, jones_rot);

    // Diffraction integral (uses precomputed edge vertices)
    complex fresnel = DiffractInclineFast(info, edgeData, beamDirD, direction);

    if (isnan(real(fresnel)))
        return matrixC(2, 2);

    complex combined_phase = fresnel * dirPhase;
    matrixC scaled_rot = jones_rot * combined_phase;
    return scaled_rot * J_phased;
}

void PreparedBeam::Scale(double scale, double waveIndex, double cAbs)
{
    PreparedBeam &pb = *this;
    const double scale2 = scale * scale;
    if (pb.fallback)
    {
        pb.fallback = std::make_shared<PreparedBeamFallback>(*pb.fallback);
    }
    for (int e = 0; e < pb.edgeData.nVertices; ++e)
    {
        pb.edgeData.x[e] *= scale;
        pb.edgeData.y[e] *= scale;
    }

    pb.cenx *= scale;
    pb.ceny *= scale;
    pb.cenz *= scale;
    pb.beam_area *= scale2;
    pb.opticalPath *= scale;
    pb.projLength *= scale;
    if (pb.fallback)
    {
        BeamInfo &info = pb.fallback->info;
        info.area *= scale2;
        info.projLenght *= scale;
        info.center.x *= scale;
        info.center.y *= scale;
        info.center.z *= scale;
        info.projectedCenter.x *= scale;
        info.projectedCenter.y *= scale;
        info.projectedCenter.z *= scale;
        for (double &v : info.opticalLengths)
            v *= scale;
        info.lenIndices.z *= scale;
        Beam &beam = pb.fallback->beam;
        for (int v = 0; v < beam.nVertices; ++v)
            beam.arr[v] = beam.arr[v] * scale;
        beam.front *= scale;
        beam.opticalPath *= scale;
    }

    ::complex absorption(1.0, 0.0);
    if (!pb.absorptionPaths.empty())
    {
        double sum = 0.0;
        int count = 0;
        for (double path : pb.absorptionPaths)
        {
            sum += (path > DBL_EPSILON) ? std::exp(cAbs * path * scale) : 1.0;
            ++count;
        }
        if (count > 0)
            absorption = sum / count;
    }

    if (pb.fallback)
        pb.fallback->beam.J = pb.rawJ * absorption;

    // The incident-field surface patches have the same aperture-center
    // phase as particle beams. Preserve the actual polygon orientation
    // recorded during preparation when reconstructing the scaled field.
    matrixC J_phased = pb.rawJ * absorption
        * exp_im(waveIndex * pb.projLength) * pb.phaseSign;

    ::complex jp00 = J_phased[0][0], jp01 = J_phased[0][1];
    ::complex jp10 = J_phased[1][0], jp11 = J_phased[1][1];
    pb.jp00r = real(jp00); pb.jp00i = imag(jp00);
    pb.jp01r = real(jp01); pb.jp01i = imag(jp01);
    pb.jp10r = real(jp10); pb.jp10i = imag(jp10);
    pb.jp11r = real(jp11); pb.jp11i = imag(jp11);
}

matrixC HandlerPO::ApplyPreparedFallback(const PreparedBeam &pb,
                                       const Vector3d &direction,
                                       const Vector3d &vf, double waveIndex) const
{
    if (waveIndex <= 0.0) waveIndex = m_waveIndex;
    matrixC result(2, 2);
    result.Fill(complex(0.0, 0.0));
    if (!pb.fallback)
        return result;

    const Beam &beam = pb.fallback->beam;
    const BeamInfo &info = pb.fallback->info;
    const complex fresnel = DiffractIncline(info, beam, direction, waveIndex);
    if (std::isnan(real(fresnel)))
        return result;

    matrixC rotation(2, 2), phased(2, 2);
    if (useKarczewski)
        KarczewskiJones(beam, info, vf, direction, rotation);
    else
        RotateJones(beam, info, vf, direction, rotation);
    // Preparation already captured absorption, path phase and surface sign.
    // The live particle can have another orientation when this batch is read.
    phased[0][0] = complex(pb.jp00r, pb.jp00i);
    phased[0][1] = complex(pb.jp01r, pb.jp01i);
    phased[1][0] = complex(pb.jp10r, pb.jp10i);
    phased[1][1] = complex(pb.jp11r, pb.jp11i);
    return fresnel * exp_im(-waveIndex * DotProductD(direction, info.center))
        * rotation * phased;
}

matrixC HandlerPO::ApplyDiffraction(const Beam &beam, const BeamInfo &info,
                                    const Vector3d &direction,
                                    const Vector3d &vf,
                                    bool useAbsorptionIntegral)
{
    auto t0 = std::chrono::high_resolution_clock::now();
    matrixC fnJones = ComputeFnJones(beam.J, info, direction);
    fnJones *= SurfaceOrientationSign(*m_particle, beam, info.normal);
    auto t1 = std::chrono::high_resolution_clock::now();

    matrixC jones_rot(2, 2);
    if (useKarczewski)
        KarczewskiJones(beam, info, vf, direction, jones_rot);
    else
        RotateJones(beam, info, vf, direction, jones_rot);
    auto t2 = std::chrono::high_resolution_clock::now();

    complex fresnel = (useAbsorptionIntegral && m_hasAbsorption && HasInternalOpticalPath(beam))
            ? DiffractInclineAbs(info, beam, direction)
            : DiffractIncline(info, beam, direction);
    auto t3 = std::chrono::high_resolution_clock::now();

    if (isnan(real(fresnel)))
    {
        return matrixC(2, 2);
    }

    matrixC difracted = fresnel*jones_rot*fnJones;
    auto t4 = std::chrono::high_resolution_clock::now();

    g_time_computeFnJones_us += std::chrono::duration<double, std::micro>(t1 - t0).count();
    g_time_rotateJones_us    += std::chrono::duration<double, std::micro>(t2 - t1).count();
    g_time_diffractFast_us   += std::chrono::duration<double, std::micro>(t3 - t2).count();
    g_time_matmul_us         += std::chrono::duration<double, std::micro>(t4 - t3).count();
#ifdef _DEBUG // DEB
    complex ddd[4];
    ddd[0] = jones_rot[0][0];
    ddd[1] = jones_rot[0][1];
    ddd[2] = jones_rot[1][0];
    ddd[3] = jones_rot[1][1];

    complex qqq[4];
    qqq[0] = fnJones[0][0];
    qqq[1] = fnJones[0][1];
    qqq[2] = fnJones[1][0];
    qqq[3] = fnJones[1][1];

    complex bbb[4];
    bbb[0] = difracted[0][0];
    bbb[1] = difracted[0][1];
    bbb[2] = difracted[1][0];
    bbb[3] = difracted[1][1];
#endif
    return difracted;
}

matrixC HandlerPO::ComputeFnJones(const Matrix2x2c &matrix, const BeamInfo &info,
                                  const Vector3d &direction)
{
    double dp = DotProductD(direction, info.center);
    double arg = m_waveIndex*(info.projLenght - dp);
    return matrix*exp_im(arg);
}

void HandlerPO::AddToMueller()
{
    for (size_t q = 0; q < m_diffractedMatrices.size(); ++q)
    {
        for (int t = 0; t <= m_sphere.nZenith; ++t)
        {
            for (int p = 0; p < m_sphere.nAzimuth; ++p)
            {
                const complex j00 = m_diffractedMatrices[q](p, t, 0, 0);
                const complex j01 = m_diffractedMatrices[q](p, t, 0, 1);
                const complex j10 = m_diffractedMatrices[q](p, t, 1, 0);
                const complex j11 = m_diffractedMatrices[q](p, t, 1, 1);
                AddMuellerFromJones(M.RawCell(p, t),
                                    j00, j01, j10, j11, m_normIndex);
                AddMuellerFromJones(m_groupMatrices[q].RawCell(p, t),
                                    j00, j01, j10, j11, m_normIndex);
            }
        }
    }
}

BeamInfo HandlerPO::ComputeBeamInfo(Beam &beam,
                                    const std::vector<int> *track,
                                    const Point3f *extraPoint, double *extraPath)
{
    BeamInfo info;
    info.normal = beam.Normal();
    info.normald = Point3d(info.normal.cx, info.normal.cy, info.normal.cz);

    info.order = DotProduct(info.normal, beam.direction) > 0;

    if (!info.order)
    {
        //info.normal = -info.normal;
//        info.normald = -info.normald;
    }

    info.isBad = false;
    m_isBadBeam = false;

    ComputeCoordinateSystemAxes(info.normald, info.horAxis, info.verAxis);

    info.center = beam.Center();
    info.projectedCenter = ChangeCoordinateSystem(info.horAxis, info.verAxis,
                                                  info.normald, info.center);

    if (m_hasAbsorption && HasInternalOpticalPath(beam))
    {
        ComputeOpticalLengths(beam, info, track, extraPoint, extraPath);
    }

    info.area = beam.Area();

    info.projLenght = beam.opticalPath + DotProductD(info.center, beam.direction);
//#ifdef _DEBUG // DEB
//	std::vector<int> tr;
//	Tracks::RecoverTrack(beam, m_particle->nFacets, tr);

//	double sss = m_scattering->ComputeInternalOpticalPath(
//				beam, beam.Center(), tr);
//#endif
    info.beamBasis = CrossProduct(beam.polarizationBasis, beam.direction);
    const double beamBasisLength = Length(info.beamBasis);
    if (!(beamBasisLength > EPS_PROJECTION) || !std::isfinite(beamBasisLength))
    {
        info.beamBasis = Point3f(0, 0, 0);
        info.isBad = true;
        m_isBadBeam = true;
        ++m_nBadBeams;
    }
    else
    {
        info.beamBasis = info.beamBasis/beamBasisLength;
    }

    return info;
}

void HandlerPO::SetBackScatteringConus(double radAngle)
{
    isBackScatteringConusEnabled = true;
    backScatteringConus = cos(radAngle);
}

void HandlerPO::SetGpuEnabled(bool value)
{
    m_gpuEnabled = value;
}

bool HandlerPO::IsGpuEnabled() const
{
    return m_gpuEnabled;
}

void HandlerPO::SetFftEnabled(bool value)
{
    m_fftEnabled = value;
}

bool HandlerPO::IsFftEnabled() const
{
    return m_fftEnabled;
}

void HandlerPO::SetFftPhiFactor(int value)
{
    m_fftPhiFactor = value > 0 ? value : 0;
}

int HandlerPO::FftPhiFactor() const
{
    return m_fftPhiFactor;
}

void HandlerPO::SetFftTolerance(double value)
{
    m_fftTolerance = value > 0.0 ? value : 0.0;
}

double HandlerPO::FftTolerance() const
{
    return m_fftTolerance;
}

std::string HandlerPO::FftReport() const
{
    return FormatFftInterpolationReport(*m_fftStatistics, m_fftEnabled,
                                        m_fftPhiFactor, m_fftTolerance);
}

void HandlerPO::AutoSelectFftPhiFactor(double eps)
{
    SetFftPhiFactor(SelectAutoFftPhiFactor(m_sphere.nAzimuth, eps));
}

bool HandlerPO::HasNumericFftPhiFactorOverride()
{
    const char *value = std::getenv("MBS_FFT_PHI_FACTOR");
    if (!value || !*value)
        return false;
    char *end = nullptr;
    errno = 0;
    long parsed = std::strtol(value, &end, 10);
    return errno == 0 && end && *end == '\0' && parsed >= 1 && parsed <= 64;
}

int HandlerPO::SelectAutoFftPhiFactor(int nPhi, double eps)
{
    if (nPhi < 2)
        return 1;

    int minDirectPhi = 100;
    int maxFactor = 6;
    if (eps > 0.0 && eps <= 0.0025)
    {
        minDirectPhi = 150;
        maxFactor = 4;
    }
    else if (eps > 0.0 && eps <= 0.005)
    {
        minDirectPhi = 120;
        maxFactor = 5;
    }

    int factor = nPhi / minDirectPhi;
    if (factor < 2)
        return 1;
    return std::min(factor, maxFactor);
}

void HandlerPO::SetFullOnly(bool value)
{
    m_fullOnly = value;
}

bool HandlerPO::IsFullOnly() const
{
    return m_fullOnly;
}

bool HandlerPO::ComputeNoShadow() const
{
    return !m_fullOnly;
}

bool HandlerPO::HasAbsorptionAccounting() const
{
    return m_hasAbsorption;
}

std::string HandlerPO::BeamCutoffReport() const
{
    const double jRel = (m_beamCutoffJRel >= 0.0)
        ? m_beamCutoffJRel : m_targetEps;
    const double areaRel = (m_beamCutoffAreaRel >= 0.0)
        ? m_beamCutoffAreaRel : m_targetEps;
    const double importanceRel = std::max(0.0, m_beamCutoffImportanceRel);
    return FormatBeamCutoffReport(*m_beamCutoffStatistics,
                                  m_cutoffProfileName,
                                  jRel, areaRel, importanceRel);
}

void HandlerPO::ConfigureForThreadLocalPrepare(const HandlerPO &source,
                                                Scattering *scattering)
{
    m_scattering = scattering;
    m_keepIntegralRayBudget = source.m_keepIntegralRayBudget;
    m_sphere = source.m_sphere;
#ifdef USE_CUDA
    // This worker only prepares beams. Discard any prior per-cell azimuth grid.
    m_quadraturePhi.clear();
#endif
    m_tracks = source.m_tracks;
    m_hasAbsorption = source.m_hasAbsorption;
    m_normIndex = source.m_normIndex;
    m_cAbs = source.m_cAbs;
    m_ri = source.m_ri;
    m_riIm = source.m_riIm;
    m_absMag = source.m_absMag;
    m_absorptionPointCount = source.m_absorptionPointCount;
    m_beamCutoff = source.m_beamCutoff;
    m_targetEps = source.m_targetEps;
    m_beamCutoffJRel = source.m_beamCutoffJRel;
    m_beamCutoffAreaRel = source.m_beamCutoffAreaRel;
    m_beamCutoffImportanceRel = source.m_beamCutoffImportanceRel;
    m_cutoffProfileName = source.m_cutoffProfileName;
    m_beamCutoffStatistics = source.m_beamCutoffStatistics;
    m_legacySign = source.m_legacySign;
    useKarczewski = source.useKarczewski;
    isCoh = source.isCoh;
    m_gpuEnabled = source.m_gpuEnabled;
    m_fftEnabled = source.m_fftEnabled;
    m_fftPhiFactor = source.m_fftPhiFactor;
    m_fftTolerance = source.m_fftTolerance;
    m_fftStatistics = source.m_fftStatistics;
    m_transverseBasis = source.m_transverseBasis;
    m_scatteringBasisSoA = source.m_scatteringBasisSoA;
    m_transverseThetaStride = source.m_transverseThetaStride;
    m_otFarReferencePath = source.m_otFarReferencePath;
    m_otPingDistance = source.m_otPingDistance;
    m_otPhaseAverage = source.m_otPhaseAverage;
    isBackScatteringConusEnabled = source.isBackScatteringConusEnabled;
    backScatteringConus = source.backScatteringConus;
}

void HandlerPO::SetScatteringSphere(const ScatteringRange &grid)
{
#ifdef USE_CUDA
    m_quadraturePhi.clear();
#endif
    m_sphere = grid;
    M = Arr2D(m_sphere.nAzimuth+1, m_sphere.nZenith+1, 4, 4);
    M_noshadow = ComputeNoShadow()
        ? Arr2D(m_sphere.nAzimuth+1, m_sphere.nZenith+1, 4, 4)
        : Arr2D();

    m_sphere.ComputeSphereDirections(*m_incidentLight);

    m_transverseThetaStride = m_sphere.nZenith + 1;
    std::shared_ptr<std::vector<Point3d>> transverseBasis =
        std::make_shared<std::vector<Point3d>>(
            m_sphere.nAzimuth * m_transverseThetaStride);
    std::shared_ptr<ScatteringBasisSoA> scatteringBasisSoA =
        std::make_shared<ScatteringBasisSoA>(
            m_sphere.nAzimuth * m_transverseThetaStride);
    std::vector<double> sinTheta(m_transverseThetaStride);
    std::vector<double> cosTheta(m_transverseThetaStride);
    for (int j = 0; j <= m_sphere.nZenith; ++j)
        fast_sincos(m_sphere.GetZenith(j), sinTheta[j], cosTheta[j]);
    for (int i = 0; i < m_sphere.nAzimuth; ++i)
    {
        double sinPhi, cosPhi;
        fast_sincos(i * m_sphere.azinuthStep, sinPhi, cosPhi);
        for (int j = 0; j <= m_sphere.nZenith; ++j)
        {
            const Point3d &vf = m_sphere.vf[i][j];
            Point3d &vt = (*transverseBasis)[
                i * m_transverseThetaStride + j];
            compute_transverse_basis_inline(
                vf.x, vf.y, vf.z,
                sinTheta[j] * cosPhi, sinTheta[j] * sinPhi, -cosTheta[j],
                vt.x, vt.y, vt.z);
            const int index = i * m_transverseThetaStride + j;
            scatteringBasisSoA->vfx[index] = vf.x;
            scatteringBasisSoA->vfy[index] = vf.y;
            scatteringBasisSoA->vfz[index] = vf.z;
            scatteringBasisSoA->vtx[index] = vt.x;
            scatteringBasisSoA->vty[index] = vt.y;
            scatteringBasisSoA->vtz[index] = vt.z;
        }
    }
    m_transverseBasis = transverseBasis;
    m_scatteringBasisSoA = scatteringBasisSoA;
}

void HandlerPO::ComputeOpticalLengths(const Beam &beam, BeamInfo &info,
                                      const std::vector<int> *track,
                                      const Point3f *extraPoint, double *extraPath)
{
    int vertices[3] = {0, 1, 2};
    const Point3f a = beam.arr[1] - beam.arr[0];
    const Point3f b = beam.arr[2] - beam.arr[0];
    const double tolerance = geometry_area_tolerance(m_geometryScale);
    if (Length(CrossProduct(a, b)) <= tolerance)
    {
        // Collinear subdivisions are valid aperture vertices. Pick a broad
        // triangle only when the usual first three cannot determine a plane.
        double farthest = 0.0;
        for (int i = 1; i < beam.nVertices; ++i)
        {
            const Point3f delta = beam.arr[i] - beam.arr[0];
            const double distance = DotProduct(delta, delta);
            if (distance > farthest)
            {
                farthest = distance;
                vertices[1] = i;
            }
        }
        const Point3f edge = beam.arr[vertices[1]] - beam.arr[0];
        double largest = 0.0;
        for (int i = 1; i < beam.nVertices; ++i)
        {
            const double area = Length(CrossProduct(edge, beam.arr[i] - beam.arr[0]));
            if (area > largest)
            {
                largest = area;
                vertices[2] = i;
            }
        }
    }
    std::vector<int> recoveredTrack;
    if (!track)
    {
        Tracks::RecoverTrack(beam, m_particle->nFacets, recoveredTrack);
        track = &recoveredTrack;
    }

    // Preparation-only optimization; use 0 to compare with scalar recovery.
    static const bool batchPaths = []() {
        const char *value = std::getenv("MBS_BATCH_INTERNAL_PATHS");
        return value == nullptr || std::string(value) != "0";
    }();
    if (batchPaths)
    {
        const Point3f sources[4] = {
            beam.arr[vertices[0]], beam.arr[vertices[1]], beam.arr[vertices[2]],
            extraPoint ? *extraPoint : beam.arr[vertices[0]]};
        double paths[4];
        if (extraPoint && extraPath)
        {
            m_scattering->ComputeInternalOpticalPaths4(beam, sources, *track, paths);
            *extraPath = paths[3];
        }
        else
            m_scattering->ComputeInternalOpticalPaths3(beam, sources, *track, paths);
        for (int i = 0; i < 3; ++i)
            info.opticalLengths[i] = paths[i];
    }
    else
    {
        for (int i = 0; i < 3; ++i)
            info.opticalLengths[i] = m_scattering->ComputeInternalOpticalPath(
                beam, beam.arr[vertices[i]], *track);
    }
    if (!batchPaths && extraPoint && extraPath)
        *extraPath = m_scattering->ComputeInternalOpticalPath(beam, *extraPoint, *track);
    ComputeLengthIndices(beam, info, vertices);

//#ifdef _DEBUG // DEB
//	if (info.opticalLengths[0] > 200)
//		int fff = 0;
//#endif

//	double path = m_scattering->ComputeInternalOpticalPath(beam, beam.Center(), tr);

//	if (path > DBL_EPSILON)
//	{
//		double abs = exp(m_cAbs*path);
//		beam.J *= abs;
//	}

    //	ExtropolateOpticalLenght(beam, tr);
}

void HandlerPO::HandleBeams(std::vector<Beam> &beams, double sinZenith)
{
    m_geometryScale = m_particle->MaximalDimention();
    auto hb_start = std::chrono::high_resolution_clock::now();
    ++g_handleBeams_calls;

    m_sinZenith = sinZenith;
#ifdef _DEBUG
    double sum = 0;
#endif
    int groupId;
    CleanJ();

    const char *coherenceAuditPath = std::getenv("MBS_COHERENCE_AUDIT");
    std::ofstream coherenceAudit;
    if (coherenceAuditPath && *coherenceAuditPath)
    {
        coherenceAudit.open(coherenceAuditPath, std::ios::out);
        if (!coherenceAudit.is_open())
        {
            throw std::runtime_error(
                std::string("cannot open MBS_COHERENCE_AUDIT path '")
                + coherenceAuditPath + "'");
        }
        coherenceAudit << "# beam\ttrack_id\tpath\texternal\tn_acts\tlast_facet"
                       << "\tarea\tbeam_jones_norm2\toptical_path\tprojected_path"
                       << "\tj00_re\tj00_im\tj01_re\tj01_im"
                       << "\tj10_re\tj10_im\tj11_re\tj11_im\n";
        coherenceAudit << std::scientific << std::setprecision(17);
    }

    const char *beamLogPath = std::getenv("MBS_BEAM_LOG");
    if (beamLogPath && *beamLogPath)
    {
        static std::once_flag beamLogOnce;
        std::call_once(beamLogOnce, [&]() {
            std::ofstream logFile(beamLogPath);
            if (!logFile.is_open())
            {
                std::cerr << "WARNING: cannot open MBS_BEAM_LOG path '"
                          << beamLogPath << "'.\n";
                return;
            }
            logFile << "# beam_num  trackId  lastFacet  location  nActs  area  opticalPath  |Jones|  cx  cy  cz  nVertices\n";
            logFile << std::scientific << std::setprecision(8);
            int beamCounter = 0;
            for (const Beam &b : beams)
            {
                const double jonesNorm = std::sqrt(b.J.Norm());
                logFile << beamCounter
#ifdef _DEBUG
                        << "  " << b.id
#else
                        << "  " << bigIntegerToString(b.id)
#endif
                        << "  " << b.lastFacetId
                        << "  " << (b.location == Location::Out ? "out" : "in")
                        << "  " << b.nActs
                        << "  " << b.Area()
                        << "  " << b.opticalPath
                        << "  " << jonesNorm
                        << "  " << b.direction.cx
                        << "  " << b.direction.cy
                        << "  " << b.direction.cz
                        << "  " << b.nVertices
                        << "\n";
                ++beamCounter;
            }
            std::cerr << "[beam_log] Logged " << beamCounter << " beams to "
                      << beamLogPath << "\n";
        });
    }

    auto beam_loop_start = std::chrono::high_resolution_clock::now();

    // Precompute sin(theta), cos(theta) for ALL theta bins (once for all beams)
    int nZen_global = m_sphere.nZenith;
    std::vector<double> sin_theta_arr(nZen_global+1), cos_theta_arr(nZen_global+1);
    for (int j = 0; j <= nZen_global; ++j) {
        double theta_rad = m_sphere.GetZenith(j);
        fast_sincos(theta_rad, sin_theta_arr[j], cos_theta_arr[j]);
    }
    // Precompute sin(phi), cos(phi) for all phi bins
    int nAz_global = m_sphere.nAzimuth;
    std::vector<double> sin_phi_arr(nAz_global), cos_phi_arr(nAz_global);
    for (int i = 0; i < nAz_global; ++i) {
        double phi_rad = i * m_sphere.azinuthStep;
        fast_sincos(phi_rad, sin_phi_arr[i], cos_phi_arr[i]);
    }

    int coherenceBeamIndex = 0;
    for (Beam &beam : beams)
    {
        //++g_count_beams;
        if (isBackScatteringConusEnabled && beam.direction.cz < backScatteringConus)
        {
            continue;
        }

        groupId = 0;
#ifdef _DEBUG // DEB
        // if (beam.id == 423)
        //     int dsdsdsd = 0;
//		std::vector<int> tr;
//		Tracks::RecoverTrack(beam, m_particle->nFacets, tr);
//		if (tr.size() == 2 && tr[0] == 2 && tr[1] == 4)
//			int fff = 0;
#endif
//		if (m_tracks->shouldComputeTracksOnly)
//		{
//			groupId = m_tracks->FindGroupByTrackId(beam.id);

            if (groupId < 0)
            {
//				groupId = 0;
//				continue;
            }
//		}

        beam.polarizationBasis = beam.RotateSpherical(
                    -m_incidentLight->direction,
                    m_incidentLight->polarizationBasis);

        BeamInfo info = ComputeBeamInfo(beam);

        if (m_isBadBeam)
        {
            continue;
        }

        // HandleBeams uses an inlined non-absorbing diffraction integral, so
        // absorption is applied once to the beam amplitude before diffraction.
        if (m_hasAbsorption && HasInternalOpticalPath(beam))
        {
            ApplyAbsorption(beam);
        }

        if (beam.lastFacetId != __INT_MAX__)
        {
            matrix m_ = Mueller(beam.J);
            m_outputEnergy += BeamCrossSection(beam)*m_[0][0]*m_sinZenith;
        }

        // Skip diffraction for negligible beams (importance cutoff)
        // Physical criterion: beam contributes < ε of geometric cross-section
        // contribution = |J|² × area (proportional to beam's scattering power)
        // threshold = C_geo × ε_rel  (where C_geo = incoming energy ≈ projected area)
        if (beam.lastFacetId != __INT_MAX__)
        {
            double contribution = beam.J.Norm() * info.area;
            double threshold = m_beamCutoff;  // set via SetBeamCutoff()
            if (contribution < threshold)
                continue;
        }

        // Precompute ONCE per beam
        BeamEdgeData edgeData;
        PrecomputeEdgeData(info, beam, edgeData);
        Point3d beamDirD(beam.direction.cx, beam.direction.cy, beam.direction.cz);

        BeamPolData polData;
        PrecomputePolData(beam, info, polData);

        bool isExternal = (beam.lastFacetId == __INT_MAX__);
        matrixC J_phased = beam.J * fast_exp_im(m_waveIndex * info.projLenght);
        J_phased *= SurfaceOrientationSign(*m_particle, beam, info.normal);

        // Extract scalars for inlined computation
        double horAx = info.horAxis.x, horAy = info.horAxis.y, horAz = info.horAxis.z;
        double verAx = info.verAxis.x, verAy = info.verAxis.y, verAz = info.verAxis.z;
        double bdx = beamDirD.x, bdy = beamDirD.y, bdz = beamDirD.z;
        double cenx = info.center.x, ceny = info.center.y, cenz = info.center.z;
        double beam_area = info.area;
        // PolData scalars
        double pNTx = polData.NTd.x, pNTy = polData.NTd.y, pNTz = polData.NTd.z;
        double pNPx = polData.NPd.x, pNPy = polData.NPd.y, pNPz = polData.NPd.z;
        double pnxDTx = polData.nxDT.x, pnxDTy = polData.nxDT.y, pnxDTz = polData.nxDT.z;
        double pnxDPx = polData.nxDP.x, pnxDPy = polData.nxDP.y, pnxDPz = polData.nxDP.z;
        // J_phased elements (double components for inline math)
        complex jp00 = J_phased[0][0], jp01 = J_phased[0][1];
        complex jp10 = J_phased[1][0], jp11 = J_phased[1][1];
        double jp00r=real(jp00),jp00i=imag(jp00),jp01r=real(jp01),jp01i=imag(jp01);
        double jp10r=real(jp10),jp10i=imag(jp10),jp11r=real(jp11),jp11i=imag(jp11);

        std::string coherenceTrack;
        if (coherenceAudit.is_open() && !isExternal)
        {
            std::vector<int> track;
            Tracks::RecoverTrack(beam, m_particle->nFacets, track);
            for (size_t k = 0; k < track.size(); ++k)
            {
                if (k != 0)
                    coherenceTrack += ',';
                coherenceTrack += std::to_string(track[k]);
            }
        }

#ifdef _DEBUG // DEB
        sum += beam.Area();
        for (int i = 0; i < m_sphere.nAzimuth; ++i)
        {
            for (int j = 0; j <= m_sphere.nZenith; ++j)
            {
                if (/*i == m_sphere.nAzimuth &&*/ j == m_sphere.nZenith)
                    int ddd = 0;
#else

        // Scattering directions and polarization bases are grid-invariant.
        int nAz_total = m_sphere.nAzimuth;
        int nZen_total = m_sphere.nZenith;

        // Every azimuth row owns disjoint Mueller/Jones cells.  Keep the
        // outer beam loop serial so each cell receives beam contributions in
        // the original order, but distribute the expensive direction grid.
        // This also makes --threads effective for fixed-orientation CPU PO.
        #pragma omp parallel for schedule(static) \
            if(nAz_total * (nZen_total + 1) >= 4096)
        for (int i = 0; i < nAz_total; ++i)
        {
            int nZen = nZen_total;

            // --- Theta-coefficients: precompute per-phi ---
            double cp = cos_phi_arr[i], sp = sin_phi_arr[i];

            ThetaCoeffs tc = {};
            if (edgeData.valid) {
                precompute_theta_coeffs(
                    edgeData.x, edgeData.y, edgeData.nVertices,
                    horAx, horAy, horAz, verAx, verAy, verAz,
                    bdx, bdy, bdz, cenx, ceny, cenz,
                    cp, sp, m_waveIndex,
                    pNTx, pNTy, pNTz, pNPx, pNPy, pNPz,
                    pnxDTx, pnxDTy, pnxDTz, pnxDPx, pnxDPy, pnxDPz,
                    tc);
            }

            // Batch phase trigonometry across theta. Concave-particle output
            // is dominated by triangular and quadrilateral clipped beams;
            // evaluating their short vertex lists independently would leave
            // most calls on the scalar sincos path. Per-thread buffers retain
            // capacity across beams and azimuth rows.
            const int nv = edgeData.valid ? tc.nv : 0;
            static thread_local std::vector<double> phaseScratch;
            static thread_local std::vector<double> phaseSinScratch;
            static thread_local std::vector<double> phaseCosScratch;
            static thread_local std::vector<double> directionPhaseScratch;
            static thread_local std::vector<double> directionSinScratch;
            static thread_local std::vector<double> directionCosScratch;
            if (nv > 0)
            {
                const int thetaCount = nZen_total + 1;
                const int phaseCount = thetaCount * nv;
                phaseScratch.resize(phaseCount);
                phaseSinScratch.resize(phaseCount);
                phaseCosScratch.resize(phaseCount);
                directionPhaseScratch.resize(thetaCount);
                directionSinScratch.resize(thetaCount);
                directionCosScratch.resize(thetaCount);

                for (int j = 0; j < thetaCount; ++j)
                {
                    const double sin_t = sin_theta_arr[j];
                    const double cos_t = cos_theta_arr[j];
                    const int base = j * nv;
                    for (int v = 0; v < nv; ++v)
                        phaseScratch[base + v] = sin_t * tc.psin[v]
                            + cos_t * tc.pcos[v] + tc.p0[v];
                }
                int phase = 0;
                for (; phase + 7 < phaseCount; phase += 8)
                    fast_sincos_8x(&phaseScratch[phase],
                                   &phaseSinScratch[phase],
                                   &phaseCosScratch[phase]);
                for (; phase + 3 < phaseCount; phase += 4)
                    fast_sincos_4x(&phaseScratch[phase],
                                   &phaseSinScratch[phase],
                                   &phaseCosScratch[phase]);
                for (; phase < phaseCount; ++phase)
                    fast_sincos(phaseScratch[phase],
                                phaseSinScratch[phase],
                                phaseCosScratch[phase]);

                {
                    for (int j = 0; j < thetaCount; ++j)
                        directionPhaseScratch[j] = -m_waveIndex
                            * (sin_theta_arr[j] * tc.dp_sin
                               + cos_theta_arr[j] * tc.dp_cos);
                    int j = 0;
                    for (; j + 7 < thetaCount; j += 8)
                        fast_sincos_8x(&directionPhaseScratch[j],
                                       &directionSinScratch[j],
                                       &directionCosScratch[j]);
                    for (; j + 3 < thetaCount; j += 4)
                        fast_sincos_4x(&directionPhaseScratch[j],
                                       &directionSinScratch[j],
                                       &directionCosScratch[j]);
                    for (; j < thetaCount; ++j)
                        fast_sincos(directionPhaseScratch[j],
                                    directionSinScratch[j],
                                    directionCosScratch[j]);
                }
            }

            for (int j = 0; j <= nZen; ++j)
            {
#endif
                complex d00(0,0), d01(0,0), d10(0,0), d11(0,0);

                if (edgeData.valid)
                {
                    double sin_t = sin_theta_arr[j];
                    double cos_t = cos_theta_arr[j];

                    // vf from sphere (direction-dependent)
                    Point3d &vf = m_sphere.vf[i][j];
                    double vfx = vf.x, vfy = vf.y, vfz = vf.z;
                    const Point3d &vt = (*m_transverseBasis)[
                        i * m_transverseThetaStride + j];

                    // A, B from theta-coefficients
                    double A = sin_t * tc.a_sin + cos_t * tc.a_cos + tc.a0;
                    double B = sin_t * tc.b_sin + cos_t * tc.b_cos + tc.b0;

                    double absA = fabs(A);
                    double absB = fabs(B);

                    complex fresnel;
                    double smallPhaseReal = 0.0, smallPhaseImag = 0.0;
                    if (small_phase_polygon_factor(
                            edgeData.x, edgeData.y, edgeData.nVertices,
                            A, B, m_waveIndex, smallPhaseReal, smallPhaseImag))
                    {
                        const complex areaLimit =
                            (m_legacySign ? m_invComplWave : -m_invComplWave) * beam_area;
                        fresnel = apply_small_phase_factor(
                            areaLimit, smallPhaseReal, smallPhaseImag);
                    }
                    else
                    {
                        const int phaseBase = j * nv;
                        const double *vc = &phaseCosScratch[phaseBase];
                        const double *vs = &phaseSinScratch[phaseBase];

                        double sr = 0, si = 0;
                        if (absB > absA)
                        {
                            for (int e = 0; e < nv; ++e)
                            {
                                if (!edgeData.edge_valid_x[e]) continue;
                                int enext = (e + 1 < nv) ? e + 1 : 0;
                                double Ci = A + edgeData.slope_yx[e] * B;
                                double absCi = fabs(Ci);
                                double inv_Ci = (absCi > m_eps1) ? (1.0 / Ci) : 0.0;
                                sr += (vc[enext] - vc[e]) * inv_Ci;
                                si += (vs[enext] - vs[e]) * inv_Ci;
                                if (__builtin_expect(absCi <= m_eps1, 0)) {
                                    add_stable_edge_quotient(
                                        vc[e], vs[e],
                                        edgeData.x[enext]-edgeData.x[e],
                                        Ci, m_waveIndex, sr, si);
                                }
                            }
                            double inv_B = 1.0 / B;
                            sr *= inv_B; si *= inv_B;
                        }
                        else
                        {
                            for (int e = 0; e < nv; ++e)
                            {
                                if (!edgeData.edge_valid_y[e]) continue;
                                int enext = (e + 1 < nv) ? e + 1 : 0;
                                double Ei = A * edgeData.slope_xy[e] + B;
                                double absEi = fabs(Ei);
                                double inv_Ei = (absEi > m_eps1) ? (1.0 / Ei) : 0.0;
                                sr += (vc[enext] - vc[e]) * inv_Ei;
                                si += (vs[enext] - vs[e]) * inv_Ei;
                                if (__builtin_expect(absEi <= m_eps1, 0)) {
                                    add_stable_edge_quotient(
                                        vc[e], vs[e],
                                        edgeData.y[enext]-edgeData.y[e],
                                        Ei, m_waveIndex, sr, si);
                                }
                            }
                            double inv_nA = -1.0 / A;
                            sr *= inv_nA; si *= inv_nA;
                        }

                        fresnel = m_complWave * complex(sr, si);
                    }

                    if (!isnan(real(fresnel)))
                    {
                        const double dpr = directionCosScratch[j];
                        const double dpi = directionSinScratch[j];

                        double r00, r01, r10, r11;
                        rotate_jones_precomputed_inline(
                            pNTx, pNTy, pNTz, pNPx, pNPy, pNPz,
                            pnxDTx, pnxDTy, pnxDTz, pnxDPx, pnxDPy, pnxDPz,
                            vfx, vfy, vfz, vt.x, vt.y, vt.z,
                            r00, r01, r10, r11);

                        double fr = real(fresnel), fi = imag(fresnel);
                        double cpr = fr*dpr - fi*dpi;
                        double cpi = fr*dpi + fi*dpr;
                        double sr00r = cpr*r00, sr00i = cpi*r00;
                        double sr01r = cpr*r01, sr01i = cpi*r01;
                        double sr10r = cpr*r10, sr10i = cpi*r10;
                        double sr11r = cpr*r11, sr11i = cpi*r11;
                        d00=complex(sr00r*jp00r-sr00i*jp00i+sr01r*jp10r-sr01i*jp10i,
                                    sr00r*jp00i+sr00i*jp00r+sr01r*jp10i+sr01i*jp10r);
                        d01=complex(sr00r*jp01r-sr00i*jp01i+sr01r*jp11r-sr01i*jp11i,
                                    sr00r*jp01i+sr00i*jp01r+sr01r*jp11i+sr01i*jp11r);
                        d10=complex(sr10r*jp00r-sr10i*jp00i+sr11r*jp10r-sr11i*jp10i,
                                    sr10r*jp00i+sr10i*jp00r+sr11r*jp10i+sr11i*jp10r);
                        d11=complex(sr10r*jp01r-sr10i*jp01i+sr11r*jp11r-sr11i*jp11i,
                                    sr10r*jp01i+sr10i*jp01r+sr11r*jp11i+sr11i*jp11r);

                    }
                }
                else
                {
                    Point3d &dir = m_sphere.directions[i][j];
                    Point3d &vf = m_sphere.vf[i][j];
                    matrixC tmp = ApplyDiffraction(beam, info, dir, vf, false);
                    d00 = tmp[0][0]; d01 = tmp[0][1];
                    d10 = tmp[1][0]; d11 = tmp[1][1];
                }

                if (coherenceAudit.is_open() && i == 0
                    && j == m_sphere.nZenith)
                {
                    coherenceAudit << coherenceBeamIndex << '\t'
#ifdef _DEBUG
                                   << beam.id
#else
                                   << bigIntegerToString(beam.id)
#endif
                                   << '\t' << (isExternal ? "external" : coherenceTrack)
                                   << '\t' << (isExternal ? 1 : 0)
                                   << '\t' << beam.nActs
                                   << '\t' << beam.lastFacetId
                                   << '\t' << info.area
                                   << '\t' << beam.J.Norm()
                                   << '\t' << beam.opticalPath
                                   << '\t' << info.projLenght
                                   << '\t' << real(d00) << '\t' << imag(d00)
                                   << '\t' << real(d01) << '\t' << imag(d01)
                                   << '\t' << real(d10) << '\t' << imag(d10)
                                   << '\t' << real(d11) << '\t' << imag(d11)
                                   << '\n';
                }

                if (!isCoh)
                {
                    AddMuellerFromJones(M.RawCell(i, j),
                                        d00, d01, d10, d11, m_sinZenith);
                }
                else
                {
                    m_diffractedMatrices[groupId].insert_2x2(i, j, d00, d01, d10, d11);
                }
            }
        }
#ifdef _DEBUG // DEB
        complex ddd = m_diffractedMatrices[0](0,0)[0][0];
        int fff = 0;
#endif
        ++coherenceBeamIndex;
    }

    auto beam_loop_end = std::chrono::high_resolution_clock::now();
    g_time_beamLoop_us += std::chrono::duration<double, std::micro>(beam_loop_end - beam_loop_start).count();

    if (isCoh)
    {
        auto atm0 = std::chrono::high_resolution_clock::now();
        AddToMueller();
        auto atm1 = std::chrono::high_resolution_clock::now();
        g_time_addToMueller_us += std::chrono::duration<double, std::micro>(atm1 - atm0).count();
    }

#ifdef _DEBUG // DEB
//    double mm = M(28, 20)[0][0];
    int fff = 0;
#endif

//    if (m_tracks->shouldComputeTracksOnly)
//    {
//        AddToMueller();
//    }

    auto hb_end = std::chrono::high_resolution_clock::now();
    g_time_handleBeams_us += std::chrono::duration<double, std::micro>(hb_end - hb_start).count();
}

void HandlerPO::SetTracks(Tracks *tracks)
{
    m_tracks = tracks;

    for (size_t i = 0; i < m_tracks->size() + 1; ++i)
    {
        Arr2D tmp = Arr2D(m_sphere.nAzimuth+1, m_sphere.nZenith+1, 4, 4);
        m_groupMatrices.push_back(tmp);
    }
}

// =============================================================================
// PrepareBeams: sequential preprocessing of beams from one orientation.
// Extracts all scalar data needed for the direction loop.
// =============================================================================
static double PreparedMueller00(const Matrix2x2c& j)
{
    // Same grouping as Mueller(j)[0][0], without allocating/computing the
    // other fifteen elements. Do not substitute .5*j.Norm(): its sum differs.
    const double a11=norm(j.m11),a12=norm(j.m12),a21=norm(j.m21),a22=norm(j.m22);
    const double A1=a11+a21,A2=a12+a22;
    return (A1+A2)/2.0;
}
void HandlerPO::PrepareBeams(std::vector<Beam> &beams, double sinZenith,
                              PreparedOrientation &out)
{
    PrepareBeamRange(beams, sinZenith, out);
}

namespace {
struct ReturnedSlice {
    const ReturnedBeams &source;
    size_t first,last;
    size_t size()const{return last-first;}
    ReturnedBeams::Iterator begin() const {return {source,first};}
    ReturnedBeams::Iterator end() const {return {source,last};}
};
}

void HandlerPO::PrepareBeams(ReturnedBeams &beams, double sinZenith, PreparedOrientation &out)
{
    // Use the scratch/CPU lanes released by root tracing. Only split an
    // unpruned single-depth pass. Each worker fills a disjoint contiguous
    // slice in DFS order. Fold energy and extinction in the original order.
    static const bool enabled=[](){
        const char* mode=std::getenv("MBS_ROSETTE_PREPARE_LANES");
        return !mode||std::strcmp(mode,"0")!=0;
    }();
    const double j=m_beamCutoffJRel>=0?m_beamCutoffJRel:m_targetEps;
    const double area=m_beamCutoffAreaRel>=0?m_beamCutoffAreaRel:m_targetEps;
    const size_t lanes=std::min<size_t>(beams.traceLanes,beams.size()/8192);
    if(!enabled||lanes<2||!m_scattering||j>0||area>0||m_beamCutoffImportanceRel>0||
       m_keepIntegralRayBudget||m_pairedLowerDepth||isBackScatteringConusEnabled){
        PrepareBeamRange(beams,sinZenith,out);
        return;
    }
    out.beams.clear();out.beams.resize(beams.size());
    out.integralRays.clear();out.sinZenith=sinZenith;out.extinctionOt=0;
    std::vector<double> energy(beams.size(),0.);
    // The usual optical theorem needs only Im(S00) and Im(S11). Compute
    // both while a prepared ray is hot, but fold them separately in DFS
    // order. The legacy phase rotation needs both complex components.
    const bool runOt=beams.shareTeam && m_otPingDistance==0.;
    std::vector<ForwardRay> forward(runOt ? beams.size() : 0);
    std::vector<PreparationSlice> slices(lanes);
    auto run=[&](size_t lane){
        const auto start=beams.profileRoots?CpuTraceSchedule::ThreadCpuSeconds():-1.;
        auto& slice=slices[lane];
        slice.first=beams.size()*lane/lanes;slice.energy=energy.data();
        slice.forward=runOt?forward.data():nullptr;
        ReturnedSlice portion{beams,slice.first,beams.size()*(lane+1)/lanes};
        if(lane){
            auto paths=m_scattering->OpticalPathWorker();
            HandlerPO worker(m_particle,m_incidentLight,nTheta,m_wavelength);
            worker.ConfigureForThreadLocalPrepare(*this,paths.get());
            worker.PrepareBeamRange(portion,sinZenith,out,&slice);
            slice.bad=worker.m_nBadBeams;slice.lastBad=worker.m_isBadBeam;
        }else PrepareBeamRange(portion,sinZenith,out,&slice);
        if(start>=0)slice.cpu=std::max(0.,CpuTraceSchedule::ThreadCpuSeconds()-start);
    };
    CpuTraceSchedule::RunLanes(unsigned(lanes),beams.shareTeam,run);
    m_isBadBeam=slices.back().lastBad;
    size_t kept=0;
    double sum=0.;
    double t00=0.,t11=0.;
    for(auto& part:slices){
        m_nBadBeams+=part.bad;
        if(part.first)beams.prepareHelperCpuSeconds+=part.cpu;
        for(size_t i=part.first;i<part.first+part.kept;++i){
            if(!out.beams[i].isExternal)sum+=energy[i]*sinZenith;
            if(runOt){t00+=forward[i].a00;t11+=forward[i].a11;}
            if(kept!=i)out.beams[kept]=std::move(out.beams[i]);
            ++kept;
        }
    }
    out.beams.resize(kept);
    if(runOt){
        const double t=m_wavelength*(t00+t11)*sinZenith;
        out.extinctionOt=std::isfinite(t)?t:0.;
    }else out.extinctionOt=ComputeForwardExtinctionOt(out);
    m_extinctionCrossSectionOt+=out.extinctionOt;
    m_hasExtinctionOt=true;m_outputEnergy+=sum;
    m_beamCutoffStatistics->prepareCalls.fetch_add(1,std::memory_order_relaxed);
}

template<class Range>
void HandlerPO::PrepareBeamRange(Range &beams, double sinZenith, PreparedOrientation &out,
                                 PreparationSlice* slice)
{
    // Particle size is invariant during this call but can change between
    // calls in multi-size workflows.  Cache the O(V^2) diameter once rather
    // than recomputing it for every beam edge.
    m_geometryScale = m_particle->MaximalDimention();
    // Sharing the centroid projection does not change its sampling point.
    static const bool batchCentroid = []() {
        const char *value = std::getenv("MBS_BATCH_ABSORPTION_CENTROID");
        return value == nullptr || std::string(value) != "0";
    }();
    if(!slice){
        out.beams.clear();out.integralRays.clear();
        out.beams.reserve(beams.size());
        out.sinZenith=sinZenith;out.extinctionOt=0.;
    }

    double jRel = (m_beamCutoffJRel >= 0) ? m_beamCutoffJRel : m_targetEps;
    double areaRel = (m_beamCutoffAreaRel >= 0) ? m_beamCutoffAreaRel : m_targetEps;
    double importanceRel = m_beamCutoffImportanceRel;
    const bool useBeamCutoff = (jRel > 0.0) || (areaRel > 0.0)
                            || (importanceRel > 0.0);

    // Pass 1: compute unabsorbed max |J|^2 and max area for relative cutoffs.
    double maxJnorm = 0, maxArea = 0, maxImportance = 0;
    if (useBeamCutoff)
    {
        for (Beam &beam : beams)
        {
            if (beam.lastFacetId != __INT_MAX__)
            {
                double jn = beam.J.Norm();  // |J|^2 (Frobenius norm^2)
                double ar = beam.Area();
                double importance = jn * ar;
                if (jn > maxJnorm) maxJnorm = jn;
                if (ar > maxArea) maxArea = ar;
                if (importance > maxImportance) maxImportance = importance;
            }
        }
    }
    // Two independent relative tests. A beam is skipped if either enabled
    // ratio is small. Ratios are dimensionless and independent of size scale.
    double jThreshold = maxJnorm * jRel;
    double areaThreshold = maxArea * areaRel;
    double importanceThreshold = maxImportance * importanceRel;
    int skippedBeams = 0;
    int skippedJ = 0;
    int skippedArea = 0;
    int skippedImportanceCount = 0;
    int candidateBeams = 0;

    // Pass 2: prepare beams, skip negligible ones
    double localEnergy = 0;
    std::vector<int> track;
    for (Beam &beam : beams)
    {
        if (isBackScatteringConusEnabled && beam.direction.cz < backScatteringConus)
            continue;

        beam.polarizationBasis = beam.RotateSpherical(
                    -m_incidentLight->direction,
                    m_incidentLight->polarizationBasis);

        const bool hasInternalPath =
            m_hasAbsorption && HasInternalOpticalPath(beam);
        if (hasInternalPath)
        {
            track.clear(); // RecoverTrack appends. Reuse this lane's capacity.
            Tracks::RecoverTrack(beam, m_particle->nFacets, track);
        }

        const bool useCentroid = batchCentroid && hasInternalPath
            && (m_absorptionPointCount == 1 || beam.nVertices <= 0);
        Point3f centroid;
        double centroidPath = 0;
        if (useCentroid)
            centroid = beam.AreaCentroid();
        BeamInfo info = ComputeBeamInfo(
            beam, hasInternalPath ? &track : nullptr,
            useCentroid ? &centroid : nullptr, useCentroid ? &centroidPath : nullptr);

        if (info.isBad)
            continue;

        const Matrix2x2c unabsorbedJ = beam.J;
        const double unabsorbedCrossSection =
            beam.lastFacetId != __INT_MAX__ ? BeamCrossSection(beam) : 0.0;
        const double unabsorbedMueller00 =
            beam.lastFacetId != __INT_MAX__ ? PreparedMueller00(unabsorbedJ) : 0.0;
        std::vector<double> absorptionPaths;
        if (hasInternalPath)
        {
            auto addPathAt = [&](const Point3f &point)
            {
                absorptionPaths.push_back(
                    m_scattering->ComputeInternalOpticalPath(beam, point, track));
            };
            if (m_absorptionPointCount == 1 || beam.nVertices <= 0)
            {
                // A vertex mean moves when an edge is subdivided. The area
                // centroid samples the same linear path field for the same
                // aperture, regardless of its polygon representation.
                if (useCentroid)
                    absorptionPaths.push_back(centroidPath);
                else
                    addPathAt(beam.AreaCentroid());
            }
            else
            {
                int count = (m_absorptionPointCount == -1)
                    ? beam.nVertices
                    : std::min(m_absorptionPointCount, beam.nVertices);
                for (int i = 0; i < count; ++i)
                {
                    int idx = (i * beam.nVertices) / count;
                    addPathAt(beam.arr[idx]);
                }
            }
        }

        // Apply absorption only to beams with an internal path. nActs == 0 is
        // the primary external reflection, which never enters the particle.
        if (hasInternalPath)
        {
            double absorption = 0.0;
            for (double path : absorptionPaths)
                absorption += (path > DBL_EPSILON) ? exp(m_cAbs*path) : 1.0;
            if (!absorptionPaths.empty())
                beam.J *= absorption / absorptionPaths.size();
        }

        if (beam.lastFacetId != __INT_MAX__)
        {
            if (m_keepIntegralRayBudget)
            {
                PreparedOrientation::IntegralRay ray;
                ray.unabsorbedEnergy = unabsorbedCrossSection * unabsorbedMueller00;
                ray.absorptionPaths = absorptionPaths;
                out.integralRays.push_back(std::move(ray));
            }
            ++candidateBeams;
            const double mueller00 = PreparedMueller00(beam.J);
            if(slice)slice->energy[slice->first+slice->kept]=unabsorbedCrossSection*mueller00;
            else localEnergy += unabsorbedCrossSection*mueller00*sinZenith;

            // Match the unabsorbed reference in pass 1. Comparing an absorbed
            // Jones matrix with that reference makes selection depend on k*L:
            // a size sweep silently drops internal paths and biases weak
            // polarization channels. Absorption belongs in the field above,
            // not in only one side of this relative geometry/Fresnel cutoff.
            double jn = unabsorbedJ.Norm();
            double ar = info.area;
            double importance = jn * ar;
            if (useBeamCutoff)
            {
                bool smallJ = (jRel > 0 && jn < jThreshold);
                bool smallArea = (areaRel > 0 && ar < areaThreshold);
                bool smallImportance = (importanceRel > 0 && importance < importanceThreshold);
                if (smallJ || smallArea || smallImportance)
                {
                    skippedBeams++;
                    if (smallJ) skippedJ++;
                    if (smallArea) skippedArea++;
                    if (smallImportance) skippedImportanceCount++;
                    continue;
                }
            }
        }
        if(!slice)out.beams.emplace_back();
        PreparedBeam &pb = slice?out.beams[slice->first+slice->kept++]:out.beams.back();
        pb.absorptionPaths = std::move(absorptionPaths);
        if (beam.lastFacetId != __INT_MAX__)
        {
            pb.outputCrossSection = unabsorbedCrossSection;
            pb.outputMueller00 = unabsorbedMueller00;
        }

        // Precompute edge and pol data
        BeamEdgeData edgeData;
        PrecomputeEdgeData(info, beam, edgeData);
        pb.edgeData.Assign(edgeData);
        BeamPolData polData;
        PrecomputePolData(beam, info, polData);

        pb.isExternal = (beam.lastFacetId == __INT_MAX__);
        const complex phase = fast_exp_im(m_waveIndex * info.projLenght);
        complex jp00=beam.J.m11*phase,jp01=beam.J.m12*phase;
        complex jp10=beam.J.m21*phase,jp11=beam.J.m22*phase;
        pb.phaseSign = SurfaceOrientationSign(*m_particle, beam, info.normal);
        jp00 *= pb.phaseSign; jp01 *= pb.phaseSign;
        jp10 *= pb.phaseSign; jp11 *= pb.phaseSign;

        // Extract scalars
        pb.horAx = info.horAxis.x; pb.horAy = info.horAxis.y; pb.horAz = info.horAxis.z;
        pb.verAx = info.verAxis.x; pb.verAy = info.verAxis.y; pb.verAz = info.verAxis.z;
        Point3d beamDirD(beam.direction.cx, beam.direction.cy, beam.direction.cz);
        pb.bdx = beamDirD.x; pb.bdy = beamDirD.y; pb.bdz = beamDirD.z;
        pb.cenx = info.center.x; pb.ceny = info.center.y; pb.cenz = info.center.z;
        pb.beam_area = info.area;
        pb.pNTx = polData.NTd.x; pb.pNTy = polData.NTd.y; pb.pNTz = polData.NTd.z;
        pb.pNPx = polData.NPd.x; pb.pNPy = polData.NPd.y; pb.pNPz = polData.NPd.z;
        pb.pnxDTx = polData.nxDT.x; pb.pnxDTy = polData.nxDT.y; pb.pnxDTz = polData.nxDT.z;
        pb.pnxDPx = polData.nxDP.x; pb.pnxDPy = polData.nxDP.y; pb.pnxDPz = polData.nxDP.z;

        pb.jp00r = real(jp00); pb.jp00i = imag(jp00);
        pb.jp01r = real(jp01); pb.jp01i = imag(jp01);
        pb.jp10r = real(jp10); pb.jp10i = imag(jp10);
        pb.jp11r = real(jp11); pb.jp11i = imag(jp11);

        // Store only the source fields used by CUDA and multikeq rescaling.
        // The full polygon is retained only for the rare legacy fallback.
        pb.rawJ = unabsorbedJ;
        pb.opticalPath = beam.opticalPath;
        pb.projLength = info.projLenght;
        pb.nActs = beam.nActs;
        if (!pb.edgeData.valid)
        {
            pb.fallback = std::make_shared<PreparedBeamFallback>(beam, info);
        }
        if(slice && slice->forward){
            complex a00,a11;
            if(ForwardDiagonalOt(pb,a00,a11)){
                auto &t=slice->forward[slice->first+slice->kept-1];
                t.a00=imag(a00);t.a11=imag(a11);
            }
        }
    }

    if(slice){
        m_beamCutoffStatistics->candidates.fetch_add(candidateBeams,std::memory_order_relaxed);
        m_beamCutoffStatistics->kept.fetch_add(candidateBeams,std::memory_order_relaxed);
        return;
    }
    if (m_pairedLowerDepth > 0)
        out.extinctionOt = ForwardExtinctionOt<true>(
            out, m_pairedLowerDepth, &m_pairedLowerExtinctionOt);
    else
        out.extinctionOt = ComputeForwardExtinctionOt(out);
    m_extinctionCrossSectionOt += out.extinctionOt;
    m_hasExtinctionOt = true;
    m_outputEnergy += localEnergy;
    m_beamCutoffStatistics->prepareCalls.fetch_add(1, std::memory_order_relaxed);
    m_beamCutoffStatistics->candidates.fetch_add(candidateBeams,
                                                  std::memory_order_relaxed);
    m_beamCutoffStatistics->kept.fetch_add(candidateBeams - skippedBeams,
                                            std::memory_order_relaxed);
    m_beamCutoffStatistics->rejected.fetch_add(skippedBeams,
                                                std::memory_order_relaxed);
    m_beamCutoffStatistics->rejectedJones.fetch_add(skippedJ,
                                                     std::memory_order_relaxed);
    m_beamCutoffStatistics->rejectedArea.fetch_add(skippedArea,
                                                    std::memory_order_relaxed);
    m_beamCutoffStatistics->rejectedImportance.fetch_add(
        skippedImportanceCount, std::memory_order_relaxed);
}

double HandlerPO::ComputeForwardExtinctionOt(
    const PreparedOrientation &prepared) const
{
    return ForwardExtinctionOt<false>(prepared, 0, nullptr);
}

bool HandlerPO::ForwardDiagonalOt(const PreparedBeam &pb, complex &a00, complex &a11) const
{
    const double cos_t = 1.0;
    const double cp = 1.0;
    const double sp = 0.0;
    const double dx = 0.0;
    const double dy = 0.0;
    const double dz = -1.0;
    const double vfx = 0.0;
    const double vfy = 1.0;
    const double vfz = 0.0;

    if (m_otPhaseAverage && !pb.isExternal)
        return false;
    if (!pb.edgeData.valid && pb.fallback)
    {
        const matrixC amplitude = ApplyPreparedFallback(
            pb, Point3d(dx, dy, dz), Point3d(vfx, vfy, vfz));
        const double reference = pb.isExternal
            ? pb.opticalPath : m_otFarReferencePath;
        const complex phase = exp_im(-m_waveIndex * reference);
        a00 = amplitude[0][0] * phase;
        a11 = amplitude[1][1] * phase;
        return true;
    }
    if (!pb.edgeData.valid
        || pb.edgeData.nVertices <= 0
        || pb.edgeData.nVertices >= BeamEdgeData::MAX_EDGES)
        return false;

    ThetaCoeffs tc;
    precompute_theta_coeffs(
        pb.edgeData.x, pb.edgeData.y, pb.edgeData.nVertices,
        pb.horAx, pb.horAy, pb.horAz,
        pb.verAx, pb.verAy, pb.verAz,
        pb.bdx, pb.bdy, pb.bdz,
        pb.cenx, pb.ceny, pb.cenz,
        cp, sp, m_waveIndex,
        pb.pNTx, pb.pNTy, pb.pNTz,
        pb.pNPx, pb.pNPy, pb.pNPz,
        pb.pnxDTx, pb.pnxDTy, pb.pnxDTz,
        pb.pnxDPx, pb.pnxDPy, pb.pnxDPz,
        tc);

    const double A = cos_t * tc.a_cos + tc.a0;
    const double B = cos_t * tc.b_cos + tc.b0;
    const double absA = std::fabs(A);
    const double absB = std::fabs(B);

    complex fresnel;
    double smallPhaseReal = 0.0, smallPhaseImag = 0.0;
    if (small_phase_polygon_factor(
            pb.edgeData.x, pb.edgeData.y, pb.edgeData.nVertices,
            A, B, m_waveIndex, smallPhaseReal, smallPhaseImag))
    {
        const complex areaLimit =
            (m_legacySign ? m_invComplWave : -m_invComplWave) * pb.beam_area;
        fresnel = apply_small_phase_factor(
            areaLimit, smallPhaseReal, smallPhaseImag);
    }
    else
    {
        const int nv = tc.nv;
        if (nv <= 0)
            return false;
        // The validated aperture has fewer than MAX_EDGES vertices.
        double phases[BeamEdgeData::MAX_EDGES], vc[BeamEdgeData::MAX_EDGES], vs[BeamEdgeData::MAX_EDGES];
        for (int v = 0; v < nv; ++v)
            phases[v] = cos_t * tc.pcos[v] + tc.p0[v];
        for (int v = 0; v < nv; ++v)
            fast_sincos(phases[v], vs[v], vc[v]);

        double sr = 0.0, si = 0.0;
        if (absB > absA)
        {
            for (int e = 0; e < nv; ++e)
            {
                if (!pb.edgeData.edge_valid_x[e])
                    continue;
                int en = (e + 1 < nv) ? e + 1 : 0;
                double Ci = A + pb.edgeData.slope_yx[e] * B;
                double absCi = std::fabs(Ci);
                double inv = (absCi > m_eps1) ? 1.0 / Ci : 0.0;
                sr += (vc[en] - vc[e]) * inv;
                si += (vs[en] - vs[e]) * inv;
                if (__builtin_expect(absCi <= m_eps1, 0))
                {
                    add_stable_edge_quotient(
                        vc[e], vs[e],
                        pb.edgeData.x[en]-pb.edgeData.x[e],
                        Ci, m_waveIndex, sr, si);
                }
            }
            if (std::fabs(B) <= m_eps1)
                return false;
            sr /= B;
            si /= B;
        }
        else
        {
            for (int e = 0; e < nv; ++e)
            {
                if (!pb.edgeData.edge_valid_y[e])
                    continue;
                int en = (e + 1 < nv) ? e + 1 : 0;
                double Ei = A * pb.edgeData.slope_xy[e] + B;
                double absEi = std::fabs(Ei);
                double inv = (absEi > m_eps1) ? 1.0 / Ei : 0.0;
                sr += (vc[en] - vc[e]) * inv;
                si += (vs[en] - vs[e]) * inv;
                if (__builtin_expect(absEi <= m_eps1, 0))
                {
                    add_stable_edge_quotient(
                        vc[e], vs[e],
                        pb.edgeData.y[en]-pb.edgeData.y[e],
                        Ei, m_waveIndex, sr, si);
                }
            }
            if (std::fabs(A) <= m_eps1)
                return false;
            double invNegA = -1.0 / A;
            sr *= invNegA;
            si *= invNegA;
        }
        fresnel = m_complWave * complex(sr, si);
    }
    if (std::isnan(real(fresnel)))
        return false;

    double phaseReference = pb.isExternal
        ? pb.opticalPath
        : m_otFarReferencePath;

    double dpr = 1.0, dpi = 0.0;
    double dpArg = -m_waveIndex * (cos_t * tc.dp_cos + phaseReference);
    fast_sincos(dpArg, dpi, dpr);

    double r00, r01, r10, r11;
    rotate_jones_inline(
        pb.pNTx, pb.pNTy, pb.pNTz,
        pb.pNPx, pb.pNPy, pb.pNPz,
        pb.pnxDTx, pb.pnxDTy, pb.pnxDTz,
        pb.pnxDPx, pb.pnxDPy, pb.pnxDPz,
        vfx, vfy, vfz, dx, dy, dz,
        r00, r01, r10, r11);

    const double fr = real(fresnel);
    const double fi = imag(fresnel);
    const double cpr = fr * dpr - fi * dpi;
    const double cpi = fr * dpi + fi * dpr;
    const double sr00r = cpr * r00, sr00i = cpi * r00;
    const double sr01r = cpr * r01, sr01i = cpi * r01;
    const double sr10r = cpr * r10, sr10i = cpi * r10;
    const double sr11r = cpr * r11, sr11i = cpi * r11;

    const double jp00r = pb.jp00r, jp00i = pb.jp00i;
    const double jp01r = pb.jp01r, jp01i = pb.jp01i;
    const double jp10r = pb.jp10r, jp10i = pb.jp10i;
    const double jp11r = pb.jp11r, jp11i = pb.jp11i;

    a00 = complex(sr00r * jp00r - sr00i * jp00i
                      + sr01r * jp10r - sr01i * jp10i,
                      sr00r * jp00i + sr00i * jp00r
                      + sr01r * jp10i + sr01i * jp10r);
    a11 = complex(sr10r * jp01r - sr10i * jp01i
                      + sr11r * jp11r - sr11i * jp11i,
                      sr10r * jp01i + sr10i * jp01r
                      + sr11r * jp11i + sr11i * jp11r);
    return true;
}

template<bool Paired>
double HandlerPO::ForwardExtinctionOt(
    const PreparedOrientation &prepared, int lowerDepth,
    double *lowerExtinction) const
{
    complex f00(0.0, 0.0), f11(0.0, 0.0);
    // Lower-depth subset sums (Paired only). Each beam adds exactly the
    // same term as to f00/f11, in the same order as a separate pass over
    // the subset would (PairedDepthSelect::Lower keeps the upper order).
    complex l00(0.0, 0.0), l11(0.0, 0.0);

    for(const PreparedBeam &pb : prepared.beams){
        complex a00,a11;
        if(!ForwardDiagonalOt(pb,a00,a11)) continue;
        f00+=a00; f11+=a11;
        if(Paired && (pb.nActs<=lowerDepth || pb.isExternal)){
            l00+=a00; l11+=a11;
        }
    }

    // Canonical optical-theorem amplitude: this is the object-centered
    // spherical-wave S amplitude of Gao/Yang/Kattawar Eq. (9), not a
    // far-screen field amplitude.  Therefore the physical default is Im(S).
    // --ot_ping is kept only to reproduce legacy files where the reported
    // forward amplitude still carried an exp(i k (r-z)) far-reference phase.
    const auto extinction = [&](const complex &s00, const complex &s11)
    {
        const complex forward = s00 + s11;
        double forwardExtinctionAmplitude = imag(forward);
        if (m_otPingDistance != 0.0)
        {
            const double phase = 2.0 * m_waveIndex * m_otPingDistance;
            double sn = 0.0, cs = 1.0;
            fast_sincos(phase, sn, cs);
            forwardExtinctionAmplitude = imag(forward) * cs - real(forward) * sn;
        }
        const double cext = m_wavelength * forwardExtinctionAmplitude
            * prepared.sinZenith;
        return std::isfinite(cext) ? cext : 0.0;
    };
    if (Paired && lowerExtinction)
        *lowerExtinction = extinction(l00, l11);
    return extinction(f00, f11);
}

double HandlerPO::ComputeForwardExtinctionOtScaled(
    const PreparedOrientation &prepared,
    double scale,
    double waveIndex,
    double absorptionCoefficient) const
{
    if (std::fabs(scale - 1.0) <= 1e-15)
        return ComputeForwardExtinctionOt(prepared);

    complex f00(0.0, 0.0), f01(0.0, 0.0);
    complex f10(0.0, 0.0), f11(0.0, 0.0);

    const double scale2 = scale * scale;
    const double scaledWaveIndex = waveIndex;
    const double cos_t = 1.0;
    const double cp = 1.0;
    const double sp = 0.0;
    const double dx = 0.0;
    const double dy = 0.0;
    const double dz = -1.0;
    const double vfx = 0.0;
    const double vfy = 1.0;
    const double vfz = 0.0;

    for (const PreparedBeam &pb : prepared.beams)
    {
        if (m_otPhaseAverage && !pb.isExternal)
            continue;
        if (!pb.edgeData.valid && pb.fallback)
        {
            PreparedBeam scaled = pb;
            scaled.Scale(scale, waveIndex, absorptionCoefficient);
            const matrixC amplitude = ApplyPreparedFallback(
                scaled, Point3d(dx, dy, dz), Point3d(vfx, vfy, vfz), waveIndex);
            const double reference = pb.isExternal
                ? scaled.opticalPath : m_otFarReferencePath;
            const complex phase = exp_im(-waveIndex * reference);
            f00 += amplitude[0][0] * phase;
            f11 += amplitude[1][1] * phase;
            continue;
        }
        if (!pb.edgeData.valid
            || pb.edgeData.nVertices <= 0
            || pb.edgeData.nVertices >= BeamEdgeData::MAX_EDGES)
            continue;

        PreparedEdgeData edge = pb.edgeData;
        for (int e = 0; e < edge.nVertices; ++e)
        {
            edge.x[e] *= scale;
            edge.y[e] *= scale;
        }

        ThetaCoeffs tc;
        precompute_theta_coeffs(
            edge.x, edge.y, edge.nVertices,
            pb.horAx, pb.horAy, pb.horAz,
            pb.verAx, pb.verAy, pb.verAz,
            pb.bdx, pb.bdy, pb.bdz,
            pb.cenx * scale, pb.ceny * scale, pb.cenz * scale,
            cp, sp, scaledWaveIndex,
            pb.pNTx, pb.pNTy, pb.pNTz,
            pb.pNPx, pb.pNPy, pb.pNPz,
            pb.pnxDTx, pb.pnxDTy, pb.pnxDTz,
            pb.pnxDPx, pb.pnxDPy, pb.pnxDPz,
            tc);

        const double A = cos_t * tc.a_cos + tc.a0;
        const double B = cos_t * tc.b_cos + tc.b0;
        const double absA = std::fabs(A);
        const double absB = std::fabs(B);

        complex fresnel;
        double smallPhaseReal = 0.0, smallPhaseImag = 0.0;
        if (small_phase_polygon_factor(
                edge.x, edge.y, edge.nVertices,
                A, B, scaledWaveIndex, smallPhaseReal, smallPhaseImag))
        {
            const complex areaLimit = (m_legacySign ? m_invComplWave : -m_invComplWave)
                                    * (pb.beam_area * scale2);
            fresnel = apply_small_phase_factor(
                areaLimit, smallPhaseReal, smallPhaseImag);
        }
        else
        {
            const int nv = tc.nv;
            if (nv <= 0)
                continue;
            double phases[BeamEdgeData::MAX_EDGES], vc[BeamEdgeData::MAX_EDGES], vs[BeamEdgeData::MAX_EDGES];
            for (int v = 0; v < nv; ++v)
                phases[v] = cos_t * tc.pcos[v] + tc.p0[v];
            for (int v = 0; v < nv; ++v)
                fast_sincos(phases[v], vs[v], vc[v]);

            double sr = 0.0, si = 0.0;
            if (absB > absA)
            {
                for (int e = 0; e < nv; ++e)
                {
                    if (!edge.edge_valid_x[e])
                        continue;
                    int en = (e + 1 < nv) ? e + 1 : 0;
                    double Ci = A + edge.slope_yx[e] * B;
                    double absCi = std::fabs(Ci);
                    double inv = (absCi > m_eps1) ? 1.0 / Ci : 0.0;
                    sr += (vc[en] - vc[e]) * inv;
                    si += (vs[en] - vs[e]) * inv;
                    if (__builtin_expect(absCi <= m_eps1, 0))
                    {
                        add_stable_edge_quotient(
                            vc[e], vs[e], edge.x[en]-edge.x[e],
                            Ci, scaledWaveIndex, sr, si);
                    }
                }
                if (std::fabs(B) <= m_eps1)
                    continue;
                sr /= B;
                si /= B;
            }
            else
            {
                for (int e = 0; e < nv; ++e)
                {
                    if (!edge.edge_valid_y[e])
                        continue;
                    int en = (e + 1 < nv) ? e + 1 : 0;
                    double Ei = A * edge.slope_xy[e] + B;
                    double absEi = std::fabs(Ei);
                    double inv = (absEi > m_eps1) ? 1.0 / Ei : 0.0;
                    sr += (vc[en] - vc[e]) * inv;
                    si += (vs[en] - vs[e]) * inv;
                    if (__builtin_expect(absEi <= m_eps1, 0))
                    {
                        add_stable_edge_quotient(
                            vc[e], vs[e], edge.y[en]-edge.y[e],
                            Ei, scaledWaveIndex, sr, si);
                    }
                }
                if (std::fabs(A) <= m_eps1)
                    continue;
                double invNegA = -1.0 / A;
                sr *= invNegA;
                si *= invNegA;
            }
            fresnel = m_complWave * complex(sr, si);
        }
        if (std::isnan(real(fresnel)))
            continue;

        double phaseReference = pb.isExternal
            ? pb.opticalPath * scale
            : m_otFarReferencePath;

        double dpr = 1.0, dpi = 0.0;
        double dpArg = -scaledWaveIndex * (cos_t * tc.dp_cos + phaseReference);
        fast_sincos(dpArg, dpi, dpr);

        double r00, r01, r10, r11;
        rotate_jones_inline(
            pb.pNTx, pb.pNTy, pb.pNTz,
            pb.pNPx, pb.pNPy, pb.pNPz,
            pb.pnxDTx, pb.pnxDTy, pb.pnxDTz,
            pb.pnxDPx, pb.pnxDPy, pb.pnxDPz,
            vfx, vfy, vfz, dx, dy, dz,
            r00, r01, r10, r11);

        double path = pb.projLength * scale;
        double sn = 0.0, cs = 1.0;
        fast_sincos(scaledWaveIndex * path, sn, cs);
        const double sign = pb.phaseSign;

        double absorption = 1.0;
        if (!pb.absorptionPaths.empty())
        {
            double sum = 0.0;
            int count = 0;
            for (double absPath : pb.absorptionPaths)
            {
                sum += (absPath > DBL_EPSILON)
                    ? std::exp(absorptionCoefficient * absPath * scale)
                    : 1.0;
                ++count;
            }
            if (count > 0)
                absorption = sum / count;
        }

        auto phased = [&](const ::complex &jc, double &reOut, double &imOut)
        {
            double jr = real(jc) * absorption;
            double ji = imag(jc) * absorption;
            reOut = sign * (jr * cs - ji * sn);
            imOut = sign * (jr * sn + ji * cs);
        };
        double jp00r, jp00i, jp01r, jp01i;
        double jp10r, jp10i, jp11r, jp11i;
        phased(pb.rawJ.m11, jp00r, jp00i);
        phased(pb.rawJ.m12, jp01r, jp01i);
        phased(pb.rawJ.m21, jp10r, jp10i);
        phased(pb.rawJ.m22, jp11r, jp11i);

        const double fr = real(fresnel);
        const double fi = imag(fresnel);
        const double cpr = fr * dpr - fi * dpi;
        const double cpi = fr * dpi + fi * dpr;
        const double sr00r = cpr * r00, sr00i = cpi * r00;
        const double sr01r = cpr * r01, sr01i = cpi * r01;
        const double sr10r = cpr * r10, sr10i = cpi * r10;
        const double sr11r = cpr * r11, sr11i = cpi * r11;

        f00 += complex(sr00r * jp00r - sr00i * jp00i
                       + sr01r * jp10r - sr01i * jp10i,
                       sr00r * jp00i + sr00i * jp00r
                       + sr01r * jp10i + sr01i * jp10r);
        f01 += complex(sr00r * jp01r - sr00i * jp01i
                       + sr01r * jp11r - sr01i * jp11i,
                       sr00r * jp01i + sr00i * jp01r
                       + sr01r * jp11i + sr01i * jp11r);
        f10 += complex(sr10r * jp00r - sr10i * jp00i
                       + sr11r * jp10r - sr11i * jp10i,
                       sr10r * jp00i + sr10i * jp00r
                       + sr11r * jp10i + sr11i * jp10r);
        f11 += complex(sr10r * jp01r - sr10i * jp01i
                       + sr11r * jp11r - sr11i * jp11i,
                       sr10r * jp01i + sr10i * jp01r
                       + sr11r * jp11i + sr11i * jp11r);
    }

    const complex forward = f00 + f11;
    double forwardExtinctionAmplitude = imag(forward);
    if (m_otPingDistance != 0.0)
    {
        const double phase = 2.0 * scaledWaveIndex * m_otPingDistance;
        double sn = 0.0, cs = 1.0;
        fast_sincos(phase, sn, cs);
        forwardExtinctionAmplitude = imag(forward) * cs - real(forward) * sn;
    }
    const double cext = m_wavelength * forwardExtinctionAmplitude
        * prepared.sinZenith;
    return std::isfinite(cext) ? cext : 0.0;
}

// =============================================================================
// HandleBeamsToLocal: Process prepared beams into a LOCAL Mueller accumulator.
// Thread-safe: only reads immutable handler data (m_sphere, wave constants)
// and writes to the provided localM / localJ arrays.
// =============================================================================
// =============================================================================
// DiffractControlPoints: fast diffraction for nPoints theta values,
// phi-averaged (same as full HandleBeamsToLocal but only at control thetas).
// Cost: nPoints × N_phi × beams — ~100× cheaper than full N_theta × N_phi.
// =============================================================================
void HandlerPO::DiffractControlPoints(const PreparedOrientation &prepared,
                                       const int *thetaIndices, int nPoints,
                                       double *m11_out)
{
    for (int k = 0; k < nPoints; ++k) m11_out[k] = 0;

    int nAz = m_sphere.nAzimuth;

    for (const PreparedBeam &pb : prepared.beams)
    {
        const PreparedEdgeData &edgeData = pb.edgeData;
        if (!edgeData.valid)
        {
            for (int p = 0; p < nAz; ++p)
                for (int k = 0; k < nPoints; ++k)
                {
                    const int t = thetaIndices[k];
                    const matrixC field = ApplyPreparedFallback(
                        pb, m_sphere.directions[p][t], m_sphere.vf[p][t]);
                    m11_out[k] += 0.5 * (norm(field[0][0]) + norm(field[0][1])
                        + norm(field[1][0]) + norm(field[1][1]))
                        * prepared.sinZenith / (nAz + 1);
                }
            continue;
        }

        double bdx = pb.bdx, bdy = pb.bdy, bdz = pb.bdz;
        double horAx = pb.horAx, horAy = pb.horAy, horAz = pb.horAz;
        double verAx = pb.verAx, verAy = pb.verAy, verAz = pb.verAz;
        double cenx = pb.cenx, ceny = pb.ceny, cenz = pb.cenz;
        double beam_area = pb.beam_area;
        double pNTx = pb.pNTx, pNTy = pb.pNTy, pNTz = pb.pNTz;
        double pNPx = pb.pNPx, pNPy = pb.pNPy, pNPz = pb.pNPz;
        double pnxDTx = pb.pnxDTx, pnxDTy = pb.pnxDTy, pnxDTz = pb.pnxDTz;
        double pnxDPx = pb.pnxDPx, pnxDPy = pb.pnxDPy, pnxDPz = pb.pnxDPz;
        double jp00r = pb.jp00r, jp00i = pb.jp00i;
        double jp01r = pb.jp01r, jp01i = pb.jp01i;
        double jp10r = pb.jp10r, jp10i = pb.jp10i;
        double jp11r = pb.jp11r, jp11i = pb.jp11i;
        bool isExternal = pb.isExternal;
        int nv = edgeData.nVertices;

        // Loop over ALL phi bins (same as HandleBeamsToLocal)
        for (int iPhi = 0; iPhi < nAz; ++iPhi)
        {
            double cp = cos(iPhi * m_sphere.azinuthStep);
            double sp = sin(iPhi * m_sphere.azinuthStep);

            ThetaCoeffs tc;
            precompute_theta_coeffs(
                edgeData.x, edgeData.y, nv,
                horAx, horAy, horAz, verAx, verAy, verAz,
                bdx, bdy, bdz, cenx, ceny, cenz,
                cp, sp, m_waveIndex,
                pNTx, pNTy, pNTz, pNPx, pNPy, pNPz,
                pnxDTx, pnxDTy, pnxDTz, pnxDPx, pnxDPy, pnxDPz,
                tc);

            // Only nPoints theta values (not full nZenith)
            for (int k = 0; k < nPoints; ++k)
            {
                int j = thetaIndices[k];
                double theta_rad = m_sphere.GetZenith(j);
                double sin_t, cos_t;
                fast_sincos(theta_rad, sin_t, cos_t);

                double dx = sin_t*cp, dy = sin_t*sp, dz = -cos_t;

                double A = sin_t*tc.a_sin + cos_t*tc.a_cos + tc.a0;
                double B = sin_t*tc.b_sin + cos_t*tc.b_cos + tc.b0;
                double absA = fabs(A), absB = fabs(B);

                complex fresnel;
                double smallPhaseReal = 0.0, smallPhaseImag = 0.0;
                if (small_phase_polygon_factor(
                        edgeData.x, edgeData.y, edgeData.nVertices,
                        A, B, m_waveIndex, smallPhaseReal, smallPhaseImag)) {
                    const complex areaLimit =
                        (m_legacySign ? m_invComplWave : -m_invComplWave) * beam_area;
                    fresnel = apply_small_phase_factor(
                        areaLimit, smallPhaseReal, smallPhaseImag);
                } else {
                    double phases[32], vc[32], vs[32];
                    for (int v = 0; v < nv; ++v)
                        phases[v] = sin_t*tc.psin[v] + cos_t*tc.pcos[v] + tc.p0[v];
                    for (int v = 0; v < nv; ++v)
                        fast_sincos(phases[v], vs[v], vc[v]);

                    double sr = 0, si = 0;
                    if (absB > absA) {
                        for (int e = 0; e < nv; ++e) {
                            if (!edgeData.edge_valid_x[e]) continue;
                            int en = (e+1<nv)?e+1:0;
                            double Ci = A + edgeData.slope_yx[e]*B;
                            const double absCi = fabs(Ci);
                            double inv = (absCi>m_eps1)?1.0/Ci:0.0;
                            sr += (vc[en]-vc[e])*inv; si += (vs[en]-vs[e])*inv;
                            if (__builtin_expect(absCi <= m_eps1, 0)) {
                                add_stable_edge_quotient(
                                    vc[e], vs[e], edgeData.x[en]-edgeData.x[e],
                                    Ci, m_waveIndex, sr, si);
                            }
                        }
                        sr /= B; si /= B;
                    } else {
                        for (int e = 0; e < nv; ++e) {
                            if (!edgeData.edge_valid_y[e]) continue;
                            int en = (e+1<nv)?e+1:0;
                            double Ei = A*edgeData.slope_xy[e]+B;
                            const double absEi = fabs(Ei);
                            double inv = (absEi>m_eps1)?1.0/Ei:0.0;
                            sr += (vc[en]-vc[e])*inv; si += (vs[en]-vs[e])*inv;
                            if (__builtin_expect(absEi <= m_eps1, 0)) {
                                add_stable_edge_quotient(
                                    vc[e], vs[e], edgeData.y[en]-edgeData.y[e],
                                    Ei, m_waveIndex, sr, si);
                            }
                        }
                        double inv_nA = -1.0/A; sr *= inv_nA; si *= inv_nA;
                    }
                    fresnel = m_complWave * complex(sr, si);
                }
                if (isnan(real(fresnel))) continue;

                double dpr=1.0, dpi=0.0;
                {
                    double dpArg = -m_waveIndex*(sin_t*tc.dp_sin+cos_t*tc.dp_cos);
                    fast_sincos(dpArg, dpi, dpr);
                }

                Point3d &vf = m_sphere.vf[iPhi][j];
                double r00,r01,r10,r11;
                rotate_jones_inline(pNTx,pNTy,pNTz,pNPx,pNPy,pNPz,
                    pnxDTx,pnxDTy,pnxDTz,pnxDPx,pnxDPy,pnxDPz,
                    vf.x,vf.y,vf.z,dx,dy,dz,r00,r01,r10,r11);

                double fr=real(fresnel),fi=imag(fresnel);
                double cpr=fr*dpr-fi*dpi, cpi=fr*dpi+fi*dpr;
                double sr00r=cpr*r00,sr00i=cpi*r00,sr01r=cpr*r01,sr01i=cpi*r01;
                double sr10r=cpr*r10,sr10i=cpi*r10,sr11r=cpr*r11,sr11i=cpi*r11;
                double d00r=sr00r*jp00r-sr00i*jp00i+sr01r*jp10r-sr01i*jp10i;
                double d00i=sr00r*jp00i+sr00i*jp00r+sr01r*jp10i+sr01i*jp10r;
                double d01r=sr00r*jp01r-sr00i*jp01i+sr01r*jp11r-sr01i*jp11i;
                double d01i=sr00r*jp01i+sr00i*jp01r+sr01r*jp11i+sr01i*jp11r;
                double d10r=sr10r*jp00r-sr10i*jp00i+sr11r*jp10r-sr11i*jp10i;
                double d10i=sr10r*jp00i+sr10i*jp00r+sr11r*jp10i+sr11i*jp10r;
                double d11r=sr10r*jp01r-sr10i*jp01i+sr11r*jp11r-sr11i*jp11i;
                double d11i=sr10r*jp01i+sr10i*jp01r+sr11r*jp11i+sr11i*jp11r;

                // Incoherent M11 (phi-averaged): (|d00|²+|d01|²+|d10|²+|d11|²)/2
                m11_out[k] += 0.5*(d00r*d00r+d00i*d00i + d01r*d01r+d01i*d01i
                                 + d10r*d10r+d10i*d10i + d11r*d11r+d11i*d11i)
                              * prepared.sinZenith / (nAz + 1);
            }
        }
    }
}

// Same as DiffractControlPoints but accepts arbitrary theta values (radians),
// not grid indices. Computes vf on the fly.
void HandlerPO::DiffractAtThetas(const PreparedOrientation &prepared,
                                  const double *theta_rads, int nPoints,
                                  double *m11_out)
{
    for (int k = 0; k < nPoints; ++k) m11_out[k] = 0;
    int nAz = m_sphere.nAzimuth;

    std::vector<double> sinTheta(nPoints), cosTheta(nPoints);
    for (int k = 0; k < nPoints; ++k)
        fast_sincos(theta_rads[k], sinTheta[k], cosTheta[k]);

    std::vector<double> sinPhi(nAz), cosPhi(nAz);
    for (int iPhi = 0; iPhi < nAz; ++iPhi)
    {
        double phi_rad = iPhi * m_sphere.azinuthStep;
        fast_sincos(phi_rad, sinPhi[iPhi], cosPhi[iPhi]);
    }

    for (const PreparedBeam &pb : prepared.beams)
    {
        const PreparedEdgeData &edgeData = pb.edgeData;
        if (!edgeData.valid)
        {
            for (int p = 0; p < nAz; ++p)
                for (int k = 0; k < nPoints; ++k)
                {
                    const Point3d direction(sinTheta[k] * cosPhi[p],
                                            sinTheta[k] * sinPhi[p], -cosTheta[k]);
                    const Point3d vf = PoleMueller::IsBackward(theta_rads[k])
                        ? Point3d(0, -1, 0) : (PoleMueller::IsForward(theta_rads[k])
                        ? Point3d(0, 1, 0) : Point3d(-sinPhi[p], cosPhi[p], 0));
                    const matrixC field = ApplyPreparedFallback(pb, direction, vf);
                    m11_out[k] += 0.5 * (norm(field[0][0]) + norm(field[0][1])
                        + norm(field[1][0]) + norm(field[1][1]))
                        * prepared.sinZenith / (nAz + 1);
                }
            continue;
        }

        double bdx=pb.bdx,bdy=pb.bdy,bdz=pb.bdz;
        double horAx=pb.horAx,horAy=pb.horAy,horAz=pb.horAz;
        double verAx=pb.verAx,verAy=pb.verAy,verAz=pb.verAz;
        double cenx=pb.cenx,ceny=pb.ceny,cenz=pb.cenz;
        double beam_area=pb.beam_area;
        double pNTx=pb.pNTx,pNTy=pb.pNTy,pNTz=pb.pNTz;
        double pNPx=pb.pNPx,pNPy=pb.pNPy,pNPz=pb.pNPz;
        double pnxDTx=pb.pnxDTx,pnxDTy=pb.pnxDTy,pnxDTz=pb.pnxDTz;
        double pnxDPx=pb.pnxDPx,pnxDPy=pb.pnxDPy,pnxDPz=pb.pnxDPz;
        double jp00r=pb.jp00r,jp00i=pb.jp00i,jp01r=pb.jp01r,jp01i=pb.jp01i;
        double jp10r=pb.jp10r,jp10i=pb.jp10i,jp11r=pb.jp11r,jp11i=pb.jp11i;
        bool isExternal=pb.isExternal;
        int nv=edgeData.nVertices;

        for (int iPhi = 0; iPhi < nAz; ++iPhi)
        {
            double cp = cosPhi[iPhi], sp = sinPhi[iPhi];

            ThetaCoeffs tc;
            precompute_theta_coeffs(
                edgeData.x, edgeData.y, nv,
                horAx,horAy,horAz,verAx,verAy,verAz,
                bdx,bdy,bdz,cenx,ceny,cenz,
                cp,sp,m_waveIndex,
                pNTx,pNTy,pNTz,pNPx,pNPy,pNPz,
                pnxDTx,pnxDTy,pnxDTz,pnxDPx,pnxDPy,pnxDPz,
                tc);

            for (int k = 0; k < nPoints; ++k)
            {
                double sin_t = sinTheta[k], cos_t = cosTheta[k];
                double dx=sin_t*cp, dy=sin_t*sp, dz=-cos_t;

                // vf: compute on the fly (same logic as ComputeSphereDirections)
                double vfx, vfy, vfz;
                const double theta = theta_rads[k];
                if (PoleMueller::IsBackward(theta)) { vfx=0; vfy=-1; vfz=0; }
                else if (PoleMueller::IsForward(theta)) { vfx=0; vfy=1; vfz=0; }
                else { vfx=-sp; vfy=cp; vfz=0; }                       // general

                double A=sin_t*tc.a_sin+cos_t*tc.a_cos+tc.a0;
                double B=sin_t*tc.b_sin+cos_t*tc.b_cos+tc.b0;
                double absA=fabs(A),absB=fabs(B);

                complex fresnel;
                double smallPhaseReal = 0.0, smallPhaseImag = 0.0;
                if (small_phase_polygon_factor(
                        edgeData.x, edgeData.y, edgeData.nVertices,
                        A, B, m_waveIndex, smallPhaseReal, smallPhaseImag)){
                    const complex areaLimit =
                        (m_legacySign?m_invComplWave:-m_invComplWave)*beam_area;
                    fresnel=apply_small_phase_factor(
                        areaLimit,smallPhaseReal,smallPhaseImag);
                } else {
                    double phases[32],vc[32],vs[32];
                    for(int v=0;v<nv;++v) phases[v]=sin_t*tc.psin[v]+cos_t*tc.pcos[v]+tc.p0[v];
                    for(int v=0;v<nv;++v) fast_sincos(phases[v],vs[v],vc[v]);
                    double sr=0,si=0;
                    if(absB>absA){
                        for(int e=0;e<nv;++e){
                            if(!edgeData.edge_valid_x[e])continue;
                            int en=(e+1<nv)?e+1:0;
                            double Ci=A+edgeData.slope_yx[e]*B;
                            const double absCi=fabs(Ci);
                            double inv=(absCi>m_eps1)?1.0/Ci:0.0;
                            sr+=(vc[en]-vc[e])*inv; si+=(vs[en]-vs[e])*inv;
                            if (__builtin_expect(absCi <= m_eps1, 0)) {
                                add_stable_edge_quotient(
                                    vc[e], vs[e], edgeData.x[en]-edgeData.x[e],
                                    Ci, m_waveIndex, sr, si);
                            }
                        }
                        sr/=B; si/=B;
                    } else {
                        for(int e=0;e<nv;++e){
                            if(!edgeData.edge_valid_y[e])continue;
                            int en=(e+1<nv)?e+1:0;
                            double Ei=A*edgeData.slope_xy[e]+B;
                            const double absEi=fabs(Ei);
                            double inv=(absEi>m_eps1)?1.0/Ei:0.0;
                            sr+=(vc[en]-vc[e])*inv; si+=(vs[en]-vs[e])*inv;
                            if (__builtin_expect(absEi <= m_eps1, 0)) {
                                add_stable_edge_quotient(
                                    vc[e], vs[e], edgeData.y[en]-edgeData.y[e],
                                    Ei, m_waveIndex, sr, si);
                            }
                        }
                        double inv_nA=-1.0/A; sr*=inv_nA; si*=inv_nA;
                    }
                    fresnel=m_complWave*complex(sr,si);
                }
                if(isnan(real(fresnel)))continue;

                double dpr=1.0,dpi=0.0;
                {
                    double dpArg=-m_waveIndex*(sin_t*tc.dp_sin+cos_t*tc.dp_cos);
                    fast_sincos(dpArg,dpi,dpr);
                }

                double r00,r01,r10,r11;
                rotate_jones_inline(pNTx,pNTy,pNTz,pNPx,pNPy,pNPz,
                    pnxDTx,pnxDTy,pnxDTz,pnxDPx,pnxDPy,pnxDPz,
                    vfx,vfy,vfz,dx,dy,dz,r00,r01,r10,r11);

                double fr=real(fresnel),fi=imag(fresnel);
                double cpr2=fr*dpr-fi*dpi, cpi2=fr*dpi+fi*dpr;
                double sr00r=cpr2*r00,sr00i=cpi2*r00,sr01r=cpr2*r01,sr01i=cpi2*r01;
                double sr10r=cpr2*r10,sr10i=cpi2*r10,sr11r=cpr2*r11,sr11i=cpi2*r11;
                double d00r=sr00r*jp00r-sr00i*jp00i+sr01r*jp10r-sr01i*jp10i;
                double d00i=sr00r*jp00i+sr00i*jp00r+sr01r*jp10i+sr01i*jp10r;
                double d01r=sr00r*jp01r-sr00i*jp01i+sr01r*jp11r-sr01i*jp11i;
                double d01i=sr00r*jp01i+sr00i*jp01r+sr01r*jp11i+sr01i*jp11r;
                double d10r=sr10r*jp00r-sr10i*jp00i+sr11r*jp10r-sr11i*jp10i;
                double d10i=sr10r*jp00i+sr10i*jp00r+sr11r*jp10i+sr11i*jp10r;
                double d11r=sr10r*jp01r-sr10i*jp01i+sr11r*jp11r-sr11i*jp11i;
                double d11i=sr10r*jp01i+sr10i*jp01r+sr11r*jp11i+sr11i*jp11r;

                m11_out[k] += 0.5*(d00r*d00r+d00i*d00i + d01r*d01r+d01i*d01i
                                 + d10r*d10r+d10i*d10i + d11r*d11r+d11i*d11i)
                              * prepared.sinZenith / (nAz + 1);
            }
        }
    }
}

void HandlerPO::HandleBeamsToLocal(const PreparedOrientation &prepared,
                                    Arr2D &localM,
                                    std::vector<Arr2DC> &localJ,
                                    std::vector<Arr2DC> *localJ_noshadow,
                                    PairedDepthSelect select,
                                    int pairedDepth)
{
    if (!ComputeNoShadow())
        localJ_noshadow = nullptr;

    double sinZenith = prepared.sinZenith;
    int nAz_global = m_sphere.nAzimuth;
    int nZen_global = m_sphere.nZenith;

    // Precompute sin/cos for theta and phi (same as HandleBeams)
    static thread_local std::vector<double> sin_theta_arr;
    static thread_local std::vector<double> cos_theta_arr;
    sin_theta_arr.resize(nZen_global + 1);
    cos_theta_arr.resize(nZen_global + 1);
    double *const sinTheta = sin_theta_arr.data();
    double *const cosTheta = cos_theta_arr.data();
    for (int j = 0; j <= nZen_global; ++j) {
        double theta_rad = m_sphere.GetZenith(j);
        fast_sincos(theta_rad, sinTheta[j], cosTheta[j]);
    }
    static thread_local std::vector<double> sin_phi_arr;
    static thread_local std::vector<double> cos_phi_arr;
    sin_phi_arr.resize(nAz_global);
    cos_phi_arr.resize(nAz_global);
    double *const sinPhi = sin_phi_arr.data();
    double *const cosPhi = cos_phi_arr.data();
    for (int i = 0; i < nAz_global; ++i) {
        double phi_rad = i * m_sphere.azinuthStep;
        fast_sincos(phi_rad, sinPhi[i], cosPhi[i]);
    }

    if (prepared.prismFrame)
    {
        if (!isCoh || localJ_noshadow)
            throw std::logic_error("conditional prism azimuth requires coherent full output");
        // All apertures of a coherent sum must share a detector and a
        // basis. Rotate the two incident columns after adding the fields.
        for(int p=0;p<nAz_global;++p)for(int t=0;t<=nZen_global;++t)
        {
            const auto v=prepared.prismFrame->draw(cosTheta[t],sinTheta[t],
                                                   double(p)/nAz_global,cosPhi[p],sinPhi[p]);
            const Point3d d(sinTheta[t]*v.c,sinTheta[t]*v.s,-cosTheta[t]);
            const Point3d f=v.densityInv==1. && v.rs==0. && v.rc==1.
                ? m_sphere.vf[p][t] : Point3d(-v.s,v.c,0.);
            double tx,ty,tz;
            compute_transverse_basis_inline(f.x,f.y,f.z,d.x,d.y,d.z,tx,ty,tz);
            complex a(0.,0.),b(0.,0.),c(0.,0.),e(0.,0.);
            for(const auto& beam:prepared.beams) {
                if(select!=PairedDepthSelect::All &&
                    (beam.nActs<=pairedDepth || beam.isExternal)!=(select==PairedDepthSelect::Lower))continue;
                const auto& edge=beam.edgeData;
                if(!edge.valid) {
                    const auto h=ApplyPreparedFallback(beam,d,f);
                    a+=h[0][0];b+=h[0][1];c+=h[1][0];e+=h[1][1];
                    continue;
                }
                const complex amplitude=diffract_inline(
                    edge.x,edge.y,edge.nVertices,edge.slope_yx,edge.edge_valid_x,
                    edge.slope_xy,edge.edge_valid_y,beam.horAx,beam.horAy,beam.horAz,
                    beam.verAx,beam.verAy,beam.verAz,beam.bdx,beam.bdy,beam.bdz,
                    d.x,d.y,d.z,beam.beam_area,m_waveIndex,m_wi2,m_eps1,m_eps2,
                    m_complWave,m_legacySign?m_invComplWave:-m_invComplWave);
                if(std::isnan(real(amplitude)))continue;
                const auto field=amplitude*exp_im(-m_waveIndex*(d.x*beam.cenx+d.y*beam.ceny+d.z*beam.cenz));
                double r00,r01,r10,r11;
                rotate_jones_precomputed_inline(
                    beam.pNTx,beam.pNTy,beam.pNTz,beam.pNPx,beam.pNPy,beam.pNPz,
                    beam.pnxDTx,beam.pnxDTy,beam.pnxDTz,beam.pnxDPx,beam.pnxDPy,beam.pnxDPz,
                    f.x,f.y,f.z,tx,ty,tz,r00,r01,r10,r11);
                const complex j00(beam.jp00r,beam.jp00i),j01(beam.jp01r,beam.jp01i);
                const complex j10(beam.jp10r,beam.jp10i),j11(beam.jp11r,beam.jp11i);
                a+=field*(r00*j00+r01*j10);b+=field*(r00*j01+r01*j11);
                c+=field*(r10*j00+r11*j10);e+=field*(r10*j01+r11*j11);
            }
            v.rotate(a,b);v.rotate(c,e);
            const double r=std::sqrt(v.densityInv);
            localJ[0].insert_2x2(p,t,a*r,b*r,c*r,e*r);
        }
        return;
    }

    int maxPreparedVertices = 0;
    for (const PreparedBeam &pb : prepared.beams)
    {
        if (pb.edgeData.valid)
            maxPreparedVertices = std::max(
                maxPreparedVertices, pb.edgeData.nVertices);
    }
    const size_t phaseCapacity = static_cast<size_t>(nZen_global + 1)
                               * static_cast<size_t>(maxPreparedVertices);
    static thread_local std::vector<double> all_vc;
    static thread_local std::vector<double> all_vs;
    static thread_local std::vector<double> all_phases;
    static thread_local std::vector<double> max_phases;
    static thread_local std::vector<double> dir_dpr;
    static thread_local std::vector<double> dir_dpi;
    static thread_local std::vector<double> dp_phases;
    static thread_local std::vector<double> a_values;
    static thread_local std::vector<double> b_values;
    static thread_local std::vector<double> fresnel_real;
    static thread_local std::vector<double> fresnel_imag;
    static thread_local std::vector<unsigned char> fresnel_ready;
    all_vc.resize(phaseCapacity);
    all_vs.resize(phaseCapacity);
    all_phases.resize(phaseCapacity);
    max_phases.resize(nZen_global + 1);
    dir_dpr.resize(nZen_global + 1);
    dir_dpi.resize(nZen_global + 1);
    dp_phases.resize(nZen_global + 1);
    a_values.resize(nZen_global + 1);
    b_values.resize(nZen_global + 1);
    fresnel_real.resize(nZen_global + 1);
    fresnel_imag.resize(nZen_global + 1);
    fresnel_ready.resize(nZen_global + 1);
    double *const allVc = all_vc.data();
    double *const allVs = all_vs.data();
    double *const allPhases = all_phases.data();
    double *const maxPhases = max_phases.data();
    double *const dirDpr = dir_dpr.data();
    double *const dirDpi = dir_dpi.data();
    double *const dpPhases = dp_phases.data();
    double *const aValues = a_values.data();
    double *const bValues = b_values.data();
    double *const fresnelReal = fresnel_real.data();
    double *const fresnelImag = fresnel_imag.data();
    unsigned char *const fresnelReady = fresnel_ready.data();

    for (const PreparedBeam &pb : prepared.beams)
    {
        if (select != PairedDepthSelect::All)
        {
            // Same rule as the tracer uses to build the lower-depth set.
            const bool lowerBeam = pb.nActs <= pairedDepth || pb.isExternal;
            if (lowerBeam != (select == PairedDepthSelect::Lower))
                continue;
        }
        const PreparedEdgeData &edgeData = pb.edgeData;
        double bdx = pb.bdx, bdy = pb.bdy, bdz = pb.bdz;
        double horAx = pb.horAx, horAy = pb.horAy, horAz = pb.horAz;
        double verAx = pb.verAx, verAy = pb.verAy, verAz = pb.verAz;
        double cenx = pb.cenx, ceny = pb.ceny, cenz = pb.cenz;
        double beam_area = pb.beam_area;
        double pNTx = pb.pNTx, pNTy = pb.pNTy, pNTz = pb.pNTz;
        double pNPx = pb.pNPx, pNPy = pb.pNPy, pNPz = pb.pNPz;
        double pnxDTx = pb.pnxDTx, pnxDTy = pb.pnxDTy, pnxDTz = pb.pnxDTz;
        double pnxDPx = pb.pnxDPx, pnxDPy = pb.pnxDPy, pnxDPz = pb.pnxDPz;
        double jp00r = pb.jp00r, jp00i = pb.jp00i;
        double jp01r = pb.jp01r, jp01i = pb.jp01i;
        double jp10r = pb.jp10r, jp10i = pb.jp10i;
        double jp11r = pb.jp11r, jp11i = pb.jp11i;
        bool isExternal = pb.isExternal;
        int nZen = nZen_global;

        for (int i = 0; i < nAz_global; ++i)
        {
            double cp = cosPhi[i], sp = sinPhi[i];

            ThetaCoeffs tc;
            if (edgeData.valid) {
                precompute_theta_coeffs(
                    edgeData.x, edgeData.y, edgeData.nVertices,
                    horAx, horAy, horAz, verAx, verAy, verAz,
                    bdx, bdy, bdz, cenx, ceny, cenz,
                    cp, sp, m_waveIndex,
                    pNTx, pNTy, pNTz, pNPx, pNPy, pNPz,
                    pnxDTx, pnxDTy, pnxDTz, pnxDPx, pnxDPy, pnxDPz,
                    tc);
            }

            // Pre-batch vertex sincos for ALL thetas at once (AVX-512/AVX2)
            int nv = edgeData.valid ? tc.nv : 0;
            if (edgeData.valid && nv > 0) {
                const int thetaStride = nZen + 1;
                {
                    const int base = 0;
                    for (int j = 0; j < thetaStride; ++j) {
                        const double sin_t = sinTheta[j];
                        const double cos_t = cosTheta[j];
                        const double phase = sin_t * tc.psin[0]
                                           + cos_t * tc.pcos[0] + tc.p0[0];
                        allPhases[base + j] = phase;
                        maxPhases[j] = std::fabs(phase);
                    }
                    int j = 0;
                    for (; j + 7 < thetaStride; j += 8)
                        fast_sincos_8x(&allPhases[base + j],
                                      &allVs[base + j], &allVc[base + j]);
                    for (; j + 3 < thetaStride; j += 4)
                        fast_sincos_4x(&allPhases[base + j],
                                      &allVs[base + j], &allVc[base + j]);
                    for (; j < thetaStride; ++j)
                        fast_sincos(allPhases[base + j],
                                    allVs[base + j], allVc[base + j]);
                }
                for (int v = 1; v < nv; ++v) {
                    const int base = v * thetaStride;
                    for (int j = 0; j < thetaStride; ++j) {
                        const double sin_t = sinTheta[j];
                        const double cos_t = cosTheta[j];
                        const double phase = sin_t * tc.psin[v]
                                           + cos_t * tc.pcos[v] + tc.p0[v];
                        allPhases[base + j] = phase;
                        maxPhases[j] = std::max(
                            maxPhases[j], std::fabs(phase));
                    }
                    int j = 0;
                    for (; j + 7 < thetaStride; j += 8)
                        fast_sincos_8x(&allPhases[base + j],
                                      &allVs[base + j], &allVc[base + j]);
                    for (; j + 3 < thetaStride; j += 4)
                        fast_sincos_4x(&allPhases[base + j],
                                      &allVs[base + j], &allVc[base + j]);
                    for (; j < thetaStride; ++j)
                        fast_sincos(allPhases[base + j],
                                    allVs[base + j], allVc[base + j]);
                }
                // A common unit-modulus phase cancels in every Mueller
                // element of a single beam. Keep it only for coherent sums.
                if (!isCoh)
                {
                    std::fill(dirDpr, dirDpr + nZen + 1, 1.0);
                    std::fill(dirDpi, dirDpi + nZen + 1, 0.0);
                }
                else
                {
                    for (int j = 0; j <= nZen; ++j)
                        dpPhases[j] = -m_waveIndex*(sinTheta[j]*tc.dp_sin + cosTheta[j]*tc.dp_cos);
                    int jj = 0;
                    for (; jj + 7 <= nZen; jj += 8)
                        fast_sincos_8x(&dpPhases[jj], &dirDpi[jj], &dirDpr[jj]);
                    for (; jj + 3 <= nZen; jj += 4)
                        fast_sincos_4x(&dpPhases[jj], &dirDpi[jj], &dirDpr[jj]);
                    for (; jj <= nZen; ++jj)
                        fast_sincos(dpPhases[jj], dirDpi[jj], dirDpr[jj]);
                }

                for (int j = 0; j <= nZen; ++j)
                {
                    const double sin_t = sinTheta[j];
                    const double cos_t = cosTheta[j];
                    aValues[j] = sin_t * tc.a_sin + cos_t * tc.a_cos + tc.a0;
                    bValues[j] = sin_t * tc.b_sin + cos_t * tc.b_cos + tc.b0;
                    fresnelReady[j] = 0;
                }
                for (int j = 0; j + 3 <= nZen; j += 4)
                {
                    if (maxPhases[j] <= 1e-3 || maxPhases[j + 1] <= 1e-3
                        || maxPhases[j + 2] <= 1e-3 || maxPhases[j + 3] <= 1e-3)
                        continue;
                    if (diffract_theta_4_regular(
                            allVc, allVs, j,
                            nZen + 1, nv,
                            aValues, bValues,
                            edgeData.slope_yx, edgeData.edge_valid_x,
                            edgeData.slope_xy, edgeData.edge_valid_y,
                            m_eps1, real(m_complWave), imag(m_complWave),
                            fresnelReal, fresnelImag, !m_hasAbsorption))
                    {
                        fresnelReady[j] = fresnelReady[j + 1] = 1;
                        fresnelReady[j + 2] = fresnelReady[j + 3] = 1;
                    }
                }
            }

            for (int j = 0; j <= nZen; ++j)
            {
                if (edgeData.valid && j + 3 <= nZen
                    && fresnelReady[j] && fresnelReady[j + 1]
                    && fresnelReady[j + 2] && fresnelReady[j + 3]
                    && all_not_nan_4(fresnelReal + j))
                {
                    const int basisIndex = i * m_transverseThetaStride + j;
                    __m256d r00v, r01v, r10v, r11v;
                    rotate_jones_4_precomputed_inline(
                        pNTx, pNTy, pNTz, pNPx, pNPy, pNPz,
                        pnxDTx, pnxDTy, pnxDTz,
                        pnxDPx, pnxDPy, pnxDPz,
                        m_scatteringBasisSoA->vfx.data() + basisIndex,
                        m_scatteringBasisSoA->vfy.data() + basisIndex,
                        m_scatteringBasisSoA->vfz.data() + basisIndex,
                        m_scatteringBasisSoA->vtx.data() + basisIndex,
                        m_scatteringBasisSoA->vty.data() + basisIndex,
                        m_scatteringBasisSoA->vtz.data() + basisIndex,
                        r00v, r01v, r10v, r11v);

                    JonesBatch4 batch;
                    compose_jones_4_regular(
                        fresnelReal + j, fresnelImag + j,
                        dirDpr + j, dirDpi + j,
                        r00v, r01v, r10v, r11v,
                        jp00r, jp00i, jp01r, jp01i,
                        jp10r, jp10i, jp11r, jp11i, batch);

                    if (!isCoh)
                    {
                        for (int lane = 0; lane < 4; ++lane)
                        {
                            const int theta = j + lane;
                            const complex d00(batch.cell[lane][0], batch.cell[lane][1]);
                            const complex d01(batch.cell[lane][2], batch.cell[lane][3]);
                            const complex d10(batch.cell[lane][4], batch.cell[lane][5]);
                            const complex d11(batch.cell[lane][6], batch.cell[lane][7]);
                            AddMuellerFromJones(localM.RawCell(i, theta),
                                                d00, d01, d10, d11, sinZenith);
                        }
                    }
                    else
                    {
                        localJ[0].insert_2x2_packed4(i, j, batch.cell);
                        if (localJ_noshadow && !isExternal)
                            (*localJ_noshadow)[0].insert_2x2_packed4(
                                i, j, batch.cell);
                    }
                    j += 3;
                    continue;
                }

                complex d00(0,0), d01(0,0), d10(0,0), d11(0,0);

                if (edgeData.valid)
                {
                    Point3d &vf = m_sphere.vf[i][j];
                    double vfx = vf.x, vfy = vf.y, vfz = vf.z;
                    const Point3d &vt = (*m_transverseBasis)[
                        i * m_transverseThetaStride + j];

                    double A = aValues[j];
                    double B = bValues[j];

                    double absA = fabs(A);
                    double absB = fabs(B);

                    complex fresnel;
                    double smallPhaseReal = 0.0, smallPhaseImag = 0.0;
                    if (fresnelReady[j])
                    {
                        fresnel = complex(fresnelReal[j], fresnelImag[j]);
                    }
                    else if (small_phase_polygon_factor(
                            edgeData.x, edgeData.y, edgeData.nVertices,
                            A, B, m_waveIndex, smallPhaseReal, smallPhaseImag,
                            maxPhases[j]))
                    {
                        const complex areaLimit =
                            (m_legacySign ? m_invComplWave : -m_invComplWave) * beam_area;
                        fresnel = apply_small_phase_factor(
                            areaLimit, smallPhaseReal, smallPhaseImag);
                    }
                    else
                    {
                        const int thetaStride = nZen + 1;

                        double sr = 0, si = 0;
                        if (absB > absA)
                        {
                            for (int e = 0; e < nv; ++e)
                            {
                                if (!edgeData.edge_valid_x[e]) continue;
                                int enext = (e + 1 < nv) ? e + 1 : 0;
                                double Ci = A + edgeData.slope_yx[e] * B;
                                double absCi = fabs(Ci);
                                double inv_Ci = (absCi > m_eps1) ? (1.0 / Ci) : 0.0;
                                const int edgeIndex = e*thetaStride + j;
                                const int nextIndex = enext*thetaStride + j;
                                sr += (allVc[nextIndex] - allVc[edgeIndex]) * inv_Ci;
                                si += (allVs[nextIndex] - allVs[edgeIndex]) * inv_Ci;
                                if (__builtin_expect(absCi <= m_eps1, 0)) {
                                    add_stable_edge_quotient(
                                        allVc[edgeIndex], allVs[edgeIndex],
                                        edgeData.x[enext]-edgeData.x[e],
                                        Ci, m_waveIndex, sr, si);
                                }
                            }
                            double inv_B = 1.0 / B;
                            sr *= inv_B; si *= inv_B;
                        }
                        else
                        {
                            for (int e = 0; e < nv; ++e)
                            {
                                if (!edgeData.edge_valid_y[e]) continue;
                                int enext = (e + 1 < nv) ? e + 1 : 0;
                                double Ei = A * edgeData.slope_xy[e] + B;
                                double absEi = fabs(Ei);
                                double inv_Ei = (absEi > m_eps1) ? (1.0 / Ei) : 0.0;
                                const int edgeIndex = e*thetaStride + j;
                                const int nextIndex = enext*thetaStride + j;
                                sr += (allVc[nextIndex] - allVc[edgeIndex]) * inv_Ei;
                                si += (allVs[nextIndex] - allVs[edgeIndex]) * inv_Ei;
                                if (__builtin_expect(absEi <= m_eps1, 0)) {
                                    add_stable_edge_quotient(
                                        allVc[edgeIndex], allVs[edgeIndex],
                                        edgeData.y[enext]-edgeData.y[e],
                                        Ei, m_waveIndex, sr, si);
                                }
                            }
                            double inv_nA = -1.0 / A;
                            sr *= inv_nA; si *= inv_nA;
                        }

                        fresnel = m_complWave * complex(sr, si);
                    }

                    if (!isnan(real(fresnel)))
                    {
                        double dpr = dirDpr[j], dpi = dirDpi[j];

                        double r00, r01, r10, r11;
                        rotate_jones_precomputed_inline(
                            pNTx, pNTy, pNTz, pNPx, pNPy, pNPz,
                            pnxDTx, pnxDTy, pnxDTz, pnxDPx, pnxDPy, pnxDPz,
                            vfx, vfy, vfz, vt.x, vt.y, vt.z,
                            r00, r01, r10, r11);

                        double fr = real(fresnel), fi = imag(fresnel);
                        double cpr = fr*dpr - fi*dpi;
                        double cpi = fr*dpi + fi*dpr;
                        double sr00r = cpr*r00, sr00i = cpi*r00;
                        double sr01r = cpr*r01, sr01i = cpi*r01;
                        double sr10r = cpr*r10, sr10i = cpi*r10;
                        double sr11r = cpr*r11, sr11i = cpi*r11;
                        d00=complex(sr00r*jp00r-sr00i*jp00i+sr01r*jp10r-sr01i*jp10i,
                                    sr00r*jp00i+sr00i*jp00r+sr01r*jp10i+sr01i*jp10r);
                        d01=complex(sr00r*jp01r-sr00i*jp01i+sr01r*jp11r-sr01i*jp11i,
                                    sr00r*jp01i+sr00i*jp01r+sr01r*jp11i+sr01i*jp11r);
                        d10=complex(sr10r*jp00r-sr10i*jp00i+sr11r*jp10r-sr11i*jp10i,
                                    sr10r*jp00i+sr10i*jp00r+sr11r*jp10i+sr11i*jp10r);
                        d11=complex(sr10r*jp01r-sr10i*jp01i+sr11r*jp11r-sr11i*jp11i,
                                    sr10r*jp01i+sr10i*jp01r+sr11r*jp11i+sr11i*jp11r);

                    }
                }
                else
                {
                    // Fallback path for beams without valid edge data
                    Point3d &dir = m_sphere.directions[i][j];
                    Point3d &vf = m_sphere.vf[i][j];
                    if (!pb.fallback)
                        continue;
                    matrixC tmp = ApplyPreparedFallback(pb, dir, vf);
                    d00 = tmp[0][0]; d01 = tmp[0][1];
                    d10 = tmp[1][0]; d11 = tmp[1][1];
                }

                if (!isCoh)
                {
                    AddMuellerFromJones(localM.RawCell(i, j),
                                        d00, d01, d10, d11, sinZenith);
                }
                else
                {
                    // For coherent mode, accumulate into localJ[0]
                    localJ[0].insert_2x2(i, j, d00, d01, d10, d11);
                    // Also accumulate without shadow beam (for separate output)
                    if (localJ_noshadow && !isExternal)
                        (*localJ_noshadow)[0].insert_2x2(i, j, d00, d01, d10, d11);
                }
            }
        }
    }
}

#ifndef USE_CUDA
bool HandlerPO::HandleBeamsToLocalGpu(const PreparedOrientation &/*prepared*/,
                                       Arr2D &/*localM*/,
                                       Arr2D &/*localM_noshadow*/)
{
    return false;
}

bool HandlerPO::HandleOrientationsToLocalGpu(const std::vector<PreparedOrientation> &/*prepared*/,
                                             Arr2D &/*localM*/,
                                             Arr2D &/*localM_noshadow*/)
{
    return false;
}

bool HandlerPO::HandleOrientationsToLocalGpuOnDevice(
                                             const std::vector<PreparedOrientation> &/*prepared*/,
                                             int /*start*/,
                                             int /*count*/,
                                             int /*device*/,
                                             Arr2D &/*localM*/,
                                             Arr2D &/*localM_noshadow*/,
                                             double /*scale*/,
                                             double /*waveIndex*/,
                                             unsigned long long /*cacheToken*/)
{
    return false;
}

bool HandlerPO::HandleOrientationsToLocalGpuCached(
                                             const std::vector<PreparedOrientation> &/*prepared*/,
                                             int /*start*/,
                                             int /*count*/,
                                             Arr2D &/*localM*/,
                                             Arr2D &/*localM_noshadow*/,
                                             double /*scale*/,
                                             double /*waveIndex*/,
                                             unsigned long long /*cacheToken*/)
{
    return false;
}

bool HandlerPO::HandleOrientationsToLocalGpu(const std::vector<PreparedOrientation> &/*prepared*/,
                                             int /*start*/,
                                             int /*count*/,
                                             Arr2D &/*localM*/,
                                             Arr2D &/*localM_noshadow*/,
                                             double /*scale*/,
                                             double /*waveIndex*/)
{
    return false;
}

bool HandlerPO::HandleOrientationsToLocalGpuFftPhi(const std::vector<PreparedOrientation> &/*prepared*/,
                                                   int /*start*/,
                                                   int /*count*/,
                                                   Arr2D &/*localM*/,
                                                   Arr2D &/*localM_noshadow*/,
                                                   double /*scale*/,
                                                   double /*waveIndex*/)
{
    return false;
}

bool HandlerPO::HandleOrientationsToLocalGpuMultiK(const std::vector<PreparedOrientation> &/*prepared*/,
                                                   int /*start*/,
                                                   int /*count*/,
                                                   const std::vector<double> &/*scales*/,
                                                   double /*waveIndex*/,
                                                   std::vector<Arr2D> &/*localMs*/)
{
    return false;
}

bool HandlerPO::HandleOrientationsToLocalGpuFftPhiMultiK(const std::vector<PreparedOrientation> &/*prepared*/,
                                                         int /*start*/,
                                                         int /*count*/,
                                                         const std::vector<double> &/*scales*/,
                                                         double /*waveIndex*/,
                                                         std::vector<Arr2D> &/*localMs*/)
{
    return false;
}

bool HandlerPO::DiffractThetasGpu(const std::vector<PreparedOrientation> &/*prepared*/,
                                   const double */*theta_rads*/,
                                   int /*nPoints*/,
                                   std::vector<double> &/*m11_out*/)
{
    return false;
}

int HandlerPO::SelectGpuOrientationBatchSize(const std::vector<PreparedOrientation> &/*prepared*/,
                                             int /*start*/,
                                             int maxCount) const
{
    return std::max(1, maxCount);
}
#endif

// =============================================================================
// AddToMuellerLocal: Convert Jones to Mueller for local arrays (static, thread-safe)
// =============================================================================
void HandlerPO::AddToMuellerLocal(const std::vector<Arr2DC> &localJ,
                                   double normIndex, Arr2D &localM,
                                   int nAz, int nZen)
{
    for (size_t q = 0; q < localJ.size(); ++q)
    {
        for (int t = 0; t <= nZen; ++t)
        {
            for (int p = 0; p < nAz; ++p)
            {
                const complex j00 = localJ[q](p, t, 0, 0);
                const complex j01 = localJ[q](p, t, 0, 1);
                const complex j10 = localJ[q](p, t, 1, 0);
                const complex j11 = localJ[q](p, t, 1, 1);
                AddMuellerFromJones(localM.RawCell(p, t),
                                    j00, j01, j10, j11, normIndex);
            }
        }
    }
}

// =============================================================================
// Phase 1: Cache beams from one orientation
// =============================================================================
void HandlerPO::CacheBeams(std::vector<Beam> &beams, double weight,
                            double D_ref, double incomingEnergy,
                            OrientationBeams &out)
{
    m_geometryScale = m_particle->MaximalDimention();
    out.beams.clear();
    out.weight = weight;
    out.incomingEnergy = incomingEnergy;
    double inv_D = 1.0 / D_ref;
    double inv_D2 = inv_D * inv_D;

    for (Beam &beam : beams)
    {
        if (isBackScatteringConusEnabled && beam.direction.cz < backScatteringConus)
            continue;

        beam.polarizationBasis = beam.RotateSpherical(
                    -m_incidentLight->direction,
                    m_incidentLight->polarizationBasis);

        BeamInfo info = ComputeBeamInfo(beam);

        if (m_isBadBeam)
            continue;

        // Apply absorption only to beams with an internal path. nActs == 0 is
        // the primary external reflection, which never enters the particle.
        if (m_hasAbsorption && HasInternalOpticalPath(beam))
            ApplyAbsorption(beam);

        // Precompute edge data
        BeamEdgeData edgeData;
        PrecomputeEdgeData(info, beam, edgeData);

        if (!edgeData.valid)
            continue; // skip beams we can't handle with fast path

        // Build cached beam
        CachedBeam cb;
        cb.nVertices = edgeData.nVertices;
        cb.edgeDataValid = edgeData.valid;

        // Normalize vertices by D_ref; slopes and validity are scale-invariant.
        for (int i = 0; i < cb.nVertices; ++i)
        {
            cb.vx_norm[i] = edgeData.x[i] * inv_D;
            cb.vy_norm[i] = edgeData.y[i] * inv_D;
            cb.slope_yx[i] = edgeData.slope_yx[i]; // dimensionless
            cb.slope_xy[i] = edgeData.slope_xy[i]; // dimensionless
            cb.edge_valid_x[i] = edgeData.edge_valid_x[i];
            cb.edge_valid_y[i] = edgeData.edge_valid_y[i];
        }

        // Orient surface currents consistently before coherent summation.
        cb.J = beam.J;
        cb.J *= SurfaceOrientationSign(*m_particle, beam, info.normal);

        // Normalized lengths
        cb.opticalPath_norm = beam.opticalPath * inv_D;
        cb.projLength_norm = info.projLenght * inv_D;
        cb.area_norm = info.area * inv_D2;

        cb.isExternal = (beam.lastFacetId == __INT_MAX__);

        // Polarization data (precomputed, direction-independent)
        PrecomputePolData(beam, info, cb.polData);

        // Beam direction (unit vector)
        cb.dirx = beam.direction.cx;
        cb.diry = beam.direction.cy;
        cb.dirz = beam.direction.cz;

        // Aperture axes (unit vectors)
        cb.horAx = info.horAxis.x; cb.horAy = info.horAxis.y; cb.horAz = info.horAxis.z;
        cb.verAx = info.verAxis.x; cb.verAy = info.verAxis.y; cb.verAz = info.verAxis.z;

        // Normalized center
        cb.cenx_norm = info.center.x * inv_D;
        cb.ceny_norm = info.center.y * inv_D;
        cb.cenz_norm = info.center.z * inv_D;

        out.beams.push_back(cb);
    }
}

// =============================================================================
// Phase 2: Compute Mueller matrices for multiple sizes from cache
// =============================================================================
void HandlerPO::ComputeFromCache(const BeamCache &cache,
                                  const std::vector<double> &x_sizes,
                                  std::vector<Arr2D> &results_M,
                                  std::vector<double> &results_energy)
{
    bool coherent = isCoh;
    int nSizes = x_sizes.size();
    int nAz = m_sphere.nAzimuth;
    int nZen = m_sphere.nZenith;

    // Allocate output Mueller arrays
    results_M.clear();
    results_M.reserve(nSizes);
    for (int s = 0; s < nSizes; ++s)
    {
        results_M.push_back(Arr2D(nAz + 1, nZen + 1, 4, 4));
        results_M[s].ClearArr();
    }

    results_energy.clear();
    results_energy.resize(nSizes, 0.0);

    // Precompute per-size constants
    // x = pi*D/lambda, so D = x*lambda/pi
    // waveIndex = 2*pi/lambda
    // k*D = waveIndex * D = 2*pi/lambda * x*lambda/pi = 2*x
    // But we need to work in terms of D/D_ref scaling
    // For cached beam vertices: actual_vertex = vx_norm * D_ref
    // phase = k * (A * actual_vx + B * actual_vy) where A,B depend on direction (not size)
    //       = k * D_ref * (A * vx_norm + B * vy_norm)
    //       = (2*pi/lambda) * (x*lambda/pi) * (D_ref/(x*lambda/pi)) * D_ref * (A*vx_norm+B*vy_norm)
    // Wait, let me think more carefully.
    //
    // The cached vertices are vx_norm = vx_actual / D_ref (where D_ref = x_ref * lambda / pi).
    // For a new size x, the actual particle is scaled by D/D_ref = x/x_ref.
    // The actual vertices become vx_actual_new = vx_norm * D_ref * (D/D_ref) = vx_norm * D
    //
    // k = 2*pi/lambda (fixed)
    // phase_vertex = k * (A * vx_actual_new + B * vy_actual_new)
    //              = k * D * (A * vx_norm + B * vy_norm)
    //              = (2*pi/lambda) * (x*lambda/pi) * (A * vx_norm + B * vy_norm)
    //              = 2*x * (A * vx_norm + B * vy_norm)
    //
    // Similarly:
    // dirPhase = exp(-i*k*D * (dir . center_norm))
    //          = exp(-i * 2*x * (dir . center_norm))
    //
    // J_phased = J * exp(i*k*D * projLength_norm) [internal]
    //          = J * exp(i * 2*x * projLength_norm) [internal]
    // or       = J * exp(i * 2*x * opticalPath_norm) [external]
    //
    // area_new = area_norm * D^2
    //
    // complWave = (-i * lambda) / (2*pi)^2  -- this scales with lambda, but lambda is fixed
    // invComplWave = i / lambda
    // These don't change with x (wavelength is fixed).
    //
    // The edge sum: sum (exp_next - exp_i) * inv_Ci / B_or_negA
    // The Ci = A + slope*B -- A and B are direction-dependent but NOT size-dependent
    //   because A = dot(k_k0, horAxis) where k_k0 = -dir + beamDir
    //   Wait: A is actually the projection of k_k0 onto aperture plane.
    //   In the original code: A,B come from ChangeCoordinateSystem which projects
    //   the difference vector. The key point is that A,B are dimensionless
    //   (they're components of a unit-ish vector difference), NOT multiplied by k.
    //   The phases are k*A*vx + k*B*vy.
    //
    //   But with scaling, the actual A,B don't change (they depend only on directions),
    //   and the actual vertex positions scale with D. So phase = k*(D/D_ref)*D_ref*(A*vx_norm+B*vy_norm)
    //   = k*D*(A*vx_norm+B*vy_norm) = 2*x*(A*vx_norm+B*vy_norm).
    //
    // The final diffraction integral result: complWave * edge_sum
    //   where edge_sum has units of (1/A or 1/B) * exp differences
    //   In the forward direction (A,B->0): result = invComplWave * area
    //   area scales as D^2. So the diffraction amplitude scales as D^2.
    //
    //   More precisely: the edge_sum involves exp(k*D*stuff)/Ci where Ci is
    //   independent of D. The exp's oscillate faster with D but their
    //   differences (exp_next-exp_i) don't have a simple D scaling.
    //   So we must recompute the full diffraction integral for each x.

    // Precompute 2*x for each size
    std::vector<double> two_x(nSizes);
    for (int s = 0; s < nSizes; ++s)
        two_x[s] = 2.0 * x_sizes[s];

    // D values for each size: D = x * lambda / pi
    std::vector<double> D_vals(nSizes);
    for (int s = 0; s < nSizes; ++s)
        D_vals[s] = x_sizes[s] * m_wavelength / M_PI;

    // k*D for each size
    std::vector<double> kD(nSizes);
    for (int s = 0; s < nSizes; ++s)
        kD[s] = m_waveIndex * D_vals[s]; // = 2*x

    // Hoist wave constants outside all loops (they never change)
    double cwr = real(m_complWave), cwi = imag(m_complWave);
    double icwr = real(m_invComplWave), icwi = imag(m_invComplWave);

    // Precompute sin/cos theta and phi ONCE for all beams
    std::vector<double> sin_theta_cache(nZen+1), cos_theta_cache(nZen+1);
    for (int j = 0; j <= nZen; ++j) {
        double theta_rad = m_sphere.GetZenith(j);
        fast_sincos(theta_rad, sin_theta_cache[j], cos_theta_cache[j]);
    }
    std::vector<double> cos_phi_cache(nAz), sin_phi_cache(nAz);
    for (int i = 0; i < nAz; ++i) {
        double phi_rad = i * m_sphere.azinuthStep;
        fast_sincos(phi_rad, sin_phi_cache[i], cos_phi_cache[i]);
    }

    // Process all orientations and beams (OpenMP parallel over orientations)
    int nOrient = cache.orientations.size();

    // Thread-local Mueller arrays for parallel accumulation
    #pragma omp parallel
    {
        std::vector<Arr2D> localResults_M(nSizes);
        for (int s = 0; s < nSizes; ++s)
        {
            localResults_M[s] = Arr2D(nAz + 1, nZen + 1, 4, 4);
            localResults_M[s].ClearArr();
        }
        std::vector<double> localResults_energy(nSizes, 0.0);

        // Coherent mode: thread-local Jones array [nSizes × (nAz+1) × (nZen+1) × 4]
        std::vector<complex> localJ_coh;
        if (coherent)
            localJ_coh.resize(nSizes * (nAz+1) * (nZen+1) * 4, complex(0,0));

        #pragma omp for schedule(dynamic, 4)
        for (int iOr = 0; iOr < nOrient; ++iOr)
        {
        const auto &orient = cache.orientations[iOr];
        double weight = orient.weight;

        for (const auto &cb : orient.beams)
        {
            if (!cb.edgeDataValid)
                continue;

            double pNTx = cb.polData.NTd.x, pNTy = cb.polData.NTd.y, pNTz = cb.polData.NTd.z;
            double pNPx = cb.polData.NPd.x, pNPy = cb.polData.NPd.y, pNPz = cb.polData.NPd.z;
            double pnxDTx = cb.polData.nxDT.x, pnxDTy = cb.polData.nxDT.y, pnxDTz = cb.polData.nxDT.z;
            double pnxDPx = cb.polData.nxDP.x, pnxDPy = cb.polData.nxDP.y, pnxDPz = cb.polData.nxDP.z;

            double bdx = cb.dirx, bdy = cb.diry, bdz = cb.dirz;
            double horAx = cb.horAx, horAy = cb.horAy, horAz = cb.horAz;
            double verAx = cb.verAx, verAy = cb.verAy, verAz = cb.verAz;
            int nv = cb.nVertices;

            // Precompute J_phased for each size
            // For internal: J * exp(i * kD * projLength_norm)
            // For external: J * exp(i * kD * opticalPath_norm)
            // J_phased elements — stack array, no heap allocation
            struct JPhased {
                double jp00r, jp00i, jp01r, jp01i;
                double jp10r, jp10i, jp11r, jp11i;
            };
            std::vector<JPhased> jp_vec(nSizes);

            // Hoist J component extraction out of size loop
            double j11r = real(cb.J.m11), j11i = imag(cb.J.m11);
            double j12r = real(cb.J.m12), j12i = imag(cb.J.m12);
            double j21r = real(cb.J.m21), j21i = imag(cb.J.m21);
            double j22r = real(cb.J.m22), j22i = imag(cb.J.m22);

            // Phase base: same for all sizes, differs only by kD[s] scale
            double phase_base = cb.projLength_norm;

            for (int s = 0; s < nSizes; ++s)
            {
                double phase_arg = kD[s] * phase_base;
                double pe_r, pe_i;
                fast_sincos(phase_arg, pe_i, pe_r);

                // J_phased = J * exp(i*phase_arg), store doubles directly
                jp_vec[s].jp00r = pe_r * j11r - pe_i * j11i;
                jp_vec[s].jp00i = pe_r * j11i + pe_i * j11r;
                jp_vec[s].jp01r = pe_r * j12r - pe_i * j12i;
                jp_vec[s].jp01i = pe_r * j12i + pe_i * j12r;
                jp_vec[s].jp10r = pe_r * j21r - pe_i * j21i;
                jp_vec[s].jp10i = pe_r * j21i + pe_i * j21r;
                jp_vec[s].jp11r = pe_r * j22r - pe_i * j22i;
                jp_vec[s].jp11i = pe_r * j22i + pe_i * j22r;
            }

            // Loop: direction → size (size loop is innermost)
            for (int i = 0; i < nAz; ++i)
            {
                double cp = cos_phi_cache[i], sp = sin_phi_cache[i];

                // Theta-coefficients: precompute A,B decomposition per phi
                double neg_cp = -cp, neg_sp = -sp;
                double a_sin = neg_cp*horAx + neg_sp*horAy;
                double a_cos = +horAz;
                double a0 = bdx*horAx + bdy*horAy + bdz*horAz;
                double b_sin = neg_cp*verAx + neg_sp*verAy;
                double b_cos = +verAz;
                double b0 = bdx*verAx + bdy*verAy + bdz*verAz;

                // Per-vertex base_phase coefficients (size-independent)
                double bp_sin[32], bp_cos[32], bp_0[32];
                for (int v = 0; v < nv; ++v) {
                    bp_sin[v] = a_sin*cb.vx_norm[v] + b_sin*cb.vy_norm[v];
                    bp_cos[v] = a_cos*cb.vx_norm[v] + b_cos*cb.vy_norm[v];
                    bp_0[v]   = a0   *cb.vx_norm[v] + b0   *cb.vy_norm[v];
                }

                // dirPhase geometric part
                double dp_sin_coeff = cp*cb.cenx_norm + sp*cb.ceny_norm;
                double dp_cos_coeff = -cb.cenz_norm;

                for (int j = 0; j <= nZen; ++j)
                {
                    double sin_t = sin_theta_cache[j], cos_t = cos_theta_cache[j];
                    Point3d &vf = m_sphere.vf[i][j];

                    double dx = sin_t*cp, dy = sin_t*sp, dz = -cos_t;
                    double vfx = vf.x, vfy = vf.y, vfz = vf.z;

                    // A, B from theta-coefficients (2 FMA each)
                    double A = sin_t*a_sin + cos_t*a_cos + a0;
                    double B = sin_t*b_sin + cos_t*b_cos + b0;

                    double absA = fabs(A);
                    double absB = fabs(B);

                    // Compute rotate_jones (size-independent)
                    double r00, r01, r10, r11;
                    rotate_jones_inline(
                        pNTx, pNTy, pNTz, pNPx, pNPy, pNPz,
                        pnxDTx, pnxDTy, pnxDTz, pnxDPx, pnxDPy, pnxDPz,
                        vfx, vfy, vfz, dx, dy, dz,
                        r00, r01, r10, r11);

                    // dirPhase from theta-coefficients
                    double dir_dot_cen = sin_t*dp_sin_coeff + cos_t*dp_cos_coeff;

                    // Precompute inv_Ci for each edge (size-independent)
                    double inv_Ci_arr[32];
                    bool use_B_branch = (absB > absA);

                    if (use_B_branch)
                    {
                        for (int e = 0; e < nv; ++e)
                        {
                            if (!cb.edge_valid_x[e]) { inv_Ci_arr[e] = 0; continue; }
                            double Ci = A + cb.slope_yx[e] * B;
                            double absCi = fabs(Ci);
                            inv_Ci_arr[e] = (absCi > m_eps1) ? (1.0 / Ci) : 0.0;
                        }
                    }
                    else
                    {
                        for (int e = 0; e < nv; ++e)
                        {
                            if (!cb.edge_valid_y[e]) { inv_Ci_arr[e] = 0; continue; }
                            double Ei = A * cb.slope_xy[e] + B;
                            double absEi = fabs(Ei);
                            inv_Ci_arr[e] = (absEi > m_eps1) ? (1.0 / Ei) : 0.0;
                        }
                    }

                    // base_phase from theta-coefficients (2 FMA per vertex instead of full A*vx+B*vy)
                    double base_phase[32];
                    for (int v = 0; v < nv; ++v)
                        base_phase[v] = sin_t*bp_sin[v] + cos_t*bp_cos[v] + bp_0[v];

                    // Precompute edge next-vertex indices (size-independent)
                    int enext_arr[32];
                    for (int e = 0; e < nv; ++e)
                        enext_arr[e] = (e + 1 < nv) ? e + 1 : 0;

                    // -------------------------------------------------------
                    // Batch sincos: compute ALL vertex sincos for ALL sizes
                    // before entering the size loop. Uses AVX to batch across
                    // sizes: for each vertex, compute sincos(kD[0..3]*bp)
                    // simultaneously with fast_sincos_4x.
                    // Layout: vc_all[s][v], vs_all[s][v]
                    // -------------------------------------------------------
                    double vc_all[32][32], vs_all[32][32]; // [size][vertex]

                    {
                        // For each vertex, batch the nSizes phases via AVX
                        // phase[s] = kD[s] * base_phase[v]
                        for (int v = 0; v < nv; ++v)
                        {
                            double bp = base_phase[v];
                            // Build array of phases across sizes for this vertex
                            double ph_sizes[32];
                            for (int s = 0; s < nSizes; ++s)
                                ph_sizes[s] = kD[s] * bp;

                            double sv_sizes[32], cv_sizes[32];
                            int ss = 0;
                            for (; ss + 7 < nSizes; ss += 8)
                                fast_sincos_8x(&ph_sizes[ss], &sv_sizes[ss], &cv_sizes[ss]);
                            for (; ss + 3 < nSizes; ss += 4)
                                fast_sincos_4x(&ph_sizes[ss], &sv_sizes[ss], &cv_sizes[ss]);
                            for (; ss < nSizes; ++ss)
                                fast_sincos(ph_sizes[ss], sv_sizes[ss], cv_sizes[ss]);

                            for (int s = 0; s < nSizes; ++s)
                            {
                                vc_all[s][v] = cv_sizes[s];
                                vs_all[s][v] = sv_sizes[s];
                            }
                        }
                    }

                    // Precompute dirPhase for all sizes (batch across sizes)
                    double dpr_all[32], dpi_all[32];
                    {
                        double dp_phases[32];
                        for (int s = 0; s < nSizes; ++s)
                            dp_phases[s] = -kD[s] * dir_dot_cen;

                        int ss = 0;
                        for (; ss + 7 < nSizes; ss += 8)
                            fast_sincos_8x(&dp_phases[ss], &dpi_all[ss], &dpr_all[ss]);
                        for (; ss + 3 < nSizes; ss += 4)
                            fast_sincos_4x(&dp_phases[ss], &dpi_all[ss], &dpr_all[ss]);
                        for (; ss < nSizes; ++ss)
                            fast_sincos(dp_phases[ss], dpi_all[ss], dpr_all[ss]);
                    }

                    // Now loop over sizes (the tight inner loop)
                    for (int s = 0; s < nSizes; ++s)
                    {
                        double D_s = D_vals[s];

                        double fr, fi; // fresnel result

                        // In the small-phase cone use the polygon-moment limit.
                        // Its validity depends on k*D, so it must be selected
                        // separately for every size rather than from A/B alone.
                        double smallPhaseReal = 0.0, smallPhaseImag = 0.0;
                        if (small_phase_polygon_factor(
                                cb.vx_norm, cb.vy_norm, nv, A, B, kD[s],
                                smallPhaseReal, smallPhaseImag))
                        {
                            double area_s = cb.area_norm * D_s * D_s;
                            fr = (m_legacySign ? icwr : -icwr) * area_s;
                            fi = (m_legacySign ? icwi : -icwi) * area_s;
                            const double limitedFr = fr*smallPhaseReal-fi*smallPhaseImag;
                            fi = fr*smallPhaseImag+fi*smallPhaseReal;
                            fr = limitedFr;
                        }
                        else
                        {
                            const double branch_inv = use_B_branch
                                ? (1.0 / B) : (-1.0 / A);
                            // Use precomputed sincos arrays
                            const double *vc = vc_all[s];
                            const double *vs_arr = vs_all[s];

                            // Edge sum
                            double esr = 0, esi = 0;
                            if (use_B_branch)
                            {
                                for (int e = 0; e < nv; ++e)
                                {
                                    if (!cb.edge_valid_x[e]) continue;
                                    int en = enext_arr[e];
                                    double ic = inv_Ci_arr[e];
                                    esr += (vc[en] - vc[e]) * ic;
                                    esi += (vs_arr[en] - vs_arr[e]) * ic;
                                    if (__builtin_expect(ic == 0.0 && cb.edge_valid_x[e], 0)) {
                                        double Ci = A + cb.slope_yx[e] * B;
                                        add_stable_edge_quotient(
                                            vc[e], vs_arr[e],
                                            (cb.vx_norm[en]-cb.vx_norm[e])*D_s,
                                            Ci, m_waveIndex, esr, esi);
                                    }
                                }
                                esr *= branch_inv;
                                esi *= branch_inv;
                            }
                            else
                            {
                                for (int e = 0; e < nv; ++e)
                                {
                                    if (!cb.edge_valid_y[e]) continue;
                                    int en = enext_arr[e];
                                    double ic = inv_Ci_arr[e];
                                    esr += (vc[en] - vc[e]) * ic;
                                    esi += (vs_arr[en] - vs_arr[e]) * ic;
                                    if (__builtin_expect(ic == 0.0 && cb.edge_valid_y[e], 0)) {
                                        double Ei = A * cb.slope_xy[e] + B;
                                        add_stable_edge_quotient(
                                            vc[e], vs_arr[e],
                                            (cb.vy_norm[en]-cb.vy_norm[e])*D_s,
                                            Ei, m_waveIndex, esr, esi);
                                    }
                                }
                                esr *= branch_inv;
                                esi *= branch_inv;
                            }

                            // fresnel = complWave * s
                            fr = cwr*esr - cwi*esi;
                            fi = cwr*esi + cwi*esr;

                            if (isnan(fr)) continue;
                        }

                        // dirPhase (precomputed above)
                        double dpr = dpr_all[s], dpi = dpi_all[s];

                        // combined = fresnel * dirPhase
                        double cpr = fr*dpr - fi*dpi;
                        double cpi = fr*dpi + fi*dpr;

                        // scaled_rot = combined * jones_rot
                        double sr00r = cpr*r00, sr00i = cpi*r00;
                        double sr01r = cpr*r01, sr01i = cpi*r01;
                        double sr10r = cpr*r10, sr10i = cpi*r10;
                        double sr11r = cpr*r11, sr11i = cpi*r11;

                        // result = scaled_rot * J_phased
                        const JPhased &jp = jp_vec[s];
                        double d00r=sr00r*jp.jp00r-sr00i*jp.jp00i+sr01r*jp.jp10r-sr01i*jp.jp10i;
                        double d00i=sr00r*jp.jp00i+sr00i*jp.jp00r+sr01r*jp.jp10i+sr01i*jp.jp10r;
                        double d01r=sr00r*jp.jp01r-sr00i*jp.jp01i+sr01r*jp.jp11r-sr01i*jp.jp11i;
                        double d01i=sr00r*jp.jp01i+sr00i*jp.jp01r+sr01r*jp.jp11i+sr01i*jp.jp11r;
                        double d10r=sr10r*jp.jp00r-sr10i*jp.jp00i+sr11r*jp.jp10r-sr11i*jp.jp10i;
                        double d10i=sr10r*jp.jp00i+sr10i*jp.jp00r+sr11r*jp.jp10i+sr11i*jp.jp10r;
                        double d11r=sr10r*jp.jp01r-sr10i*jp.jp01i+sr11r*jp.jp11r-sr11i*jp.jp11i;
                        double d11i=sr10r*jp.jp01i+sr10i*jp.jp01r+sr11r*jp.jp11i+sr11i*jp.jp11r;

                        if (coherent) {
                            // Coherent: accumulate Jones (sum across beams)
                            int idx = ((s*(nAz+1) + i)*(nZen+1) + j)*4;
                            localJ_coh[idx+0] += complex(d00r, d00i);
                            localJ_coh[idx+1] += complex(d01r, d01i);
                            localJ_coh[idx+2] += complex(d10r, d10i);
                            localJ_coh[idx+3] += complex(d11r, d11i);
                        } else {
                            // Incoherent: inline Mueller per-beam
                            double a11 = d00r*d00r+d00i*d00i, a12 = d01r*d01r+d01i*d01i;
                            double a21 = d10r*d10r+d10i*d10i, a22 = d11r*d11r+d11i*d11i;
                            double A1p = a11+a21, A2p = a12+a22;
                            double A1m = a11-a21, A2m = a12-a22;
                            double c1r = d00r*d01r+d00i*d01i, c1i = d00i*d01r-d00r*d01i;
                            double c2r = d11r*d10r+d11i*d10i, c2i = d11i*d10r-d11r*d10i;
                            double c3r = d00r*d10r+d00i*d10i, c3i = d00i*d10r-d00r*d10i;
                            double c4r = d11r*d01r+d11i*d01i, c4i = d11i*d01r-d11r*d01i;
                            double c5r = d00r*d11r+d00i*d11i, c5i = d00i*d11r-d00r*d11i;
                            double c6r = d01r*d10r+d01i*d10i, c6i = d01i*d10r-d01r*d10i;
                            double w2 = weight * 0.5;
                            localResults_M[s](i,j,0,0)+=(A1p+A2p)*w2; localResults_M[s](i,j,0,1)+=(A1p-A2p)*w2;
                            localResults_M[s](i,j,0,2)+=(-c1r-c2r)*weight; localResults_M[s](i,j,0,3)+=(c2i-c1i)*weight;
                            localResults_M[s](i,j,1,0)+=(A1m+A2m)*w2; localResults_M[s](i,j,1,1)+=(A1m-A2m)*w2;
                            localResults_M[s](i,j,1,2)+=(c2r-c1r)*weight; localResults_M[s](i,j,1,3)+=(-c1i-c2i)*weight;
                            localResults_M[s](i,j,2,0)+=(-c3r-c4r)*weight; localResults_M[s](i,j,2,1)+=(c4r-c3r)*weight;
                            localResults_M[s](i,j,2,2)+=(c5r+c6r)*weight; localResults_M[s](i,j,2,3)+=(c5i-c6i)*weight;
                            localResults_M[s](i,j,3,0)+=(c3i-c4i)*weight; localResults_M[s](i,j,3,1)+=(c4i+c3i)*weight;
                            localResults_M[s](i,j,3,2)+=(-c5i-c6i)*weight; localResults_M[s](i,j,3,3)+=(c5r-c6r)*weight;
                        }
                    } // end size loop
                } // end zenith
            } // end azimuth
        } // end beam

        // Coherent: convert Jones → Mueller after all beams of this orientation
        if (coherent) {
            for (int s = 0; s < nSizes; ++s)
                for (int ii = 0; ii < nAz; ++ii)
                    for (int jj = 0; jj <= nZen; ++jj) {
                        int idx = ((s*(nAz+1)+ii)*(nZen+1)+jj)*4;
                        complex j00=localJ_coh[idx], j01=localJ_coh[idx+1];
                        complex j10=localJ_coh[idx+2], j11=localJ_coh[idx+3];
                        double a11=norm(j00),a12=norm(j01),a21=norm(j10),a22=norm(j11);
                        double A1p=a11+a21,A2p=a12+a22,A1m=a11-a21,A2m=a12-a22;
                        complex C1=j00*conj(j01),C2=j11*conj(j10);
                        complex C3=j00*conj(j10),C4=j11*conj(j01);
                        complex C5=j00*conj(j11),C6=j01*conj(j10);
                        double w2=weight*0.5;
                        localResults_M[s](ii,jj,0,0)+=(A1p+A2p)*w2; localResults_M[s](ii,jj,0,1)+=(A1p-A2p)*w2;
                        localResults_M[s](ii,jj,0,2)+=(-real(C1)-real(C2))*weight;
                        localResults_M[s](ii,jj,0,3)+=(imag(C2)-imag(C1))*weight;
                        localResults_M[s](ii,jj,1,0)+=(A1m+A2m)*w2; localResults_M[s](ii,jj,1,1)+=(A1m-A2m)*w2;
                        localResults_M[s](ii,jj,1,2)+=(real(C2)-real(C1))*weight;
                        localResults_M[s](ii,jj,1,3)+=(-imag(C1)-imag(C2))*weight;
                        localResults_M[s](ii,jj,2,0)+=(-real(C3)-real(C4))*weight;
                        localResults_M[s](ii,jj,2,1)+=(real(C4)-real(C3))*weight;
                        localResults_M[s](ii,jj,2,2)+=(real(C5)+real(C6))*weight;
                        localResults_M[s](ii,jj,2,3)+=(imag(C5)-imag(C6))*weight;
                        localResults_M[s](ii,jj,3,0)+=(imag(C3)-imag(C4))*weight;
                        localResults_M[s](ii,jj,3,1)+=(imag(C4)+imag(C3))*weight;
                        localResults_M[s](ii,jj,3,2)+=(-imag(C5)-imag(C6))*weight;
                        localResults_M[s](ii,jj,3,3)+=(real(C5)-real(C6))*weight;
                        // Clear Jones for next orientation
                        localJ_coh[idx]=localJ_coh[idx+1]=localJ_coh[idx+2]=localJ_coh[idx+3]=complex(0,0);
                    }
        }
    } // end orientation (omp for)

        // Merge thread-local results into global
        #pragma omp critical
        {
            for (int s = 0; s < nSizes; ++s)
            {
                for (int ii = 0; ii < nAz; ++ii)
                    for (int jj = 0; jj <= nZen; ++jj)
                        for (int r = 0; r < 4; ++r)
                            for (int c = 0; c < 4; ++c)
                                results_M[s](ii, jj, r, c) += localResults_M[s](ii, jj, r, c);
            }
        }
    } // end omp parallel

    // Compute energy: scale incoming energy by (D/D_ref)^2
    for (int s = 0; s < nSizes; ++s)
    {
        double scale2 = (D_vals[s] / cache.D_ref) * (D_vals[s] / cache.D_ref);
        double energy = 0;
        for (const auto &orient : cache.orientations)
            energy += orient.incomingEnergy;
        results_energy[s] = energy * scale2;
    }
}
