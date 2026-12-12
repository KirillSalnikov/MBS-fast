// Host test of the fused double-single phase primitives (src/cuda/DoubleSingle.cuh):
// dot2, add_loose, mul_float, sincos_float_loose, sinc_small, and the complete
// vertex-phase and short-edge formulas as the CUDA kernel uses them.
// Every value is compared with long double arithmetic on the same FP32 inputs.
//
// Build and run:
//   g++ -O2 -std=gnu++11 -Isrc/cuda tests/test_double_single_fused.cpp -o /tmp/test_ds_fused && /tmp/test_ds_fused
#include "DoubleSingle.cuh"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>

using MbsDS::Number;

static long double value(Number x) { return (long double)x.hi + (long double)x.lo; }

int main()
{
    std::mt19937_64 rng(20261210);
    std::uniform_real_distribution<double> unit(-1.0, 1.0);
    const int samples = 400000;

    long double dotError = 0, addError = 0, mulError = 0;
    long double phaseError = 0;        // fused phase value against exact, in radians
    long double trigError = 0;         // sincos_float_loose against exact
    long double trigVsLegacy = 0;      // against the previous two-word path
    long double commonError = 0;       // fused beam-centre phase, in radians
    long double sincError = 0;
    long double shortEdgeError = 0;    // half-angle quotient, relative
    long double shortEdgeLegacy = 0;   // phasor-difference quotient on the same inputs, relative

    for (int i = 0; i < samples; ++i)
    {
        // Direction coefficients of order one, coordinates in wave-number units
        // from 0.01 to a few thousand: the range of real beams.
        const float A = (float)(unit(rng) * 2.0), B = (float)(unit(rng) * 2.0);
        const float x = (float)(unit(rng) * std::pow(10.0, (i % 6) - 2));
        const float y = (float)(unit(rng) * std::pow(10.0, ((i / 6) % 6) - 2));
        const long double exactDot = (long double)A * x + (long double)B * y;
        const long double dotScale = std::max(fabsl((long double)A * x), fabsl((long double)B * y));

        const Number dot = MbsDS::dot2(A, x, B, y);
        dotError = std::max(dotError, fabsl(value(dot) - exactDot) / std::max(dotScale, 1e-100L));

        // Beam-centre phase: -(sin_t*(cp*cx + sp*cy) - cos_t*cz), centre up to 2^18.
        const double theta = unit(rng) * 3.141592653589793, phi = unit(rng) * 3.141592653589793;
        const float sinT = (float)std::sin(theta), cosT = (float)std::cos(theta);
        const float cp = (float)std::cos(phi), sp = (float)std::sin(phi);
        const double centreScale = std::pow(2.0, (i % 19));
        const float cx = (float)(unit(rng) * centreScale), cy = (float)(unit(rng) * centreScale);
        const float cz = (float)(unit(rng) * centreScale);
        const long double exactCommon =
            -((long double)sinT * ((long double)cp * cx + (long double)sp * cy) - (long double)cosT * cz);
        const Number sinPart = MbsDS::mul_float(MbsDS::dot2(cp, cx, sp, cy), sinT);
        const float cosPart = MbsDS::mul_rn(cosT, cz);
        const float cosRemainder = MbsDS::fma_rn(cosT, cz, -cosPart);
        Number sum = MbsDS::two_sum(cosPart, -sinPart.hi);
        sum.lo = MbsDS::add_rn(sum.lo, MbsDS::add_rn(cosRemainder, -sinPart.lo));
        const Number common = MbsDS::normalize(sum);
        commonError = std::max(commonError, fabsl(value(common) - exactCommon));

        const Number added = MbsDS::add_loose(dot, common);
        const long double exactPhase = exactDot + value(common);
        addError = std::max(addError, fabsl(value(added) - exactPhase)
            / std::max(std::max(dotScale, fabsl(value(common))), 1e-100L));
        phaseError = std::max(phaseError, fabsl(value(added) - exactPhase));

        const float factor = (float)(unit(rng) * 3.0);
        const Number scaled = MbsDS::mul_float(dot, factor);
        // Scaled by the size of the products, not of their possibly cancelling sum:
        // a loose pair keeps absolute, not relative, accuracy after cancellation.
        mulError = std::max(mulError, fabsl(value(scaled) - value(dot) * factor)
            / std::max(dotScale * fabsl((long double)factor), 1e-100L));

        float s, c;
        MbsDS::sincos_float_loose(added, &s, &c);
        trigError = std::max(trigError,
            hypotl((long double)s - sinl(exactPhase), (long double)c - cosl(exactPhase)));

        // Previous path: general two-word operators, then sincos_float.
        const Number legacyPhase = Number(A) * Number(x) + Number(B) * Number(y) + common;
        float ls, lc;
        MbsDS::sincos_float(legacyPhase, &ls, &lc, false);
        trigVsLegacy = std::max(trigVsLegacy, hypotl((long double)s - ls, (long double)c - lc));

        // sinc for |z| < 0.125.
        const float z = (float)(unit(rng) * 0.125);
        const long double exactSinc = z == 0.0f ? 1.0L : sinl((long double)z) / (long double)z;
        sincError = std::max(sincError, fabsl((long double)MbsDS::sinc_small(z) - exactSinc));

        // Short edge: exp(i*p)*(exp(i*step)-1)/C with step = C*delta, |step| < 0.125.
        const float delta = (float)(unit(rng) * std::pow(10.0, (i % 4) - 1));
        float coefficient = (float)(unit(rng) * 0.125 / std::max(std::fabs((double)delta), 1e-3));
        if (std::fabs((double)coefficient * delta) >= 0.125 || coefficient == 0.0f || delta == 0.0f)
            continue;
        const float step = coefficient * delta;
        const long double exactStep = (long double)coefficient * delta;
        const long double exactReal = (cosl(exactPhase + exactStep) - cosl(exactPhase)) / coefficient;
        const long double exactImag = (sinl(exactPhase + exactStep) - sinl(exactPhase)) / coefficient;
        const float half = 0.5f * step;
        const float sincHalf = MbsDS::sinc_small(half);
        const float localReal = -half * delta * sincHalf * sincHalf;
        const float localImag = delta * MbsDS::sinc_small(step);
        const long double gotReal = (long double)c * localReal - (long double)s * localImag;
        const long double gotImag = (long double)c * localImag + (long double)s * localReal;
        const long double size = std::max(hypotl(exactReal, exactImag), 1e-100L);
        shortEdgeError = std::max(shortEdgeError, hypotl(gotReal - exactReal, gotImag - exactImag) / size);

        // The phasor-difference form on the same inputs, for comparison only:
        // both endpoint phasors rounded to FP32, as the regular path stores them.
        const float endS = (float)sinl(exactPhase + exactStep), endC = (float)cosl(exactPhase + exactStep);
        const long double differenceReal = ((long double)endC - c) / coefficient;
        const long double differenceImag = ((long double)endS - s) / coefficient;
        if (fabsl(exactStep) > 1e-3L)
            shortEdgeLegacy = std::max(shortEdgeLegacy,
                hypotl(differenceReal - exactReal, differenceImag - exactImag) / size);
    }

    // Cancelling products: A*x and B*y of size up to 2^23 whose sum is small.
    // The low word is then not small; the guarded path must stay accurate.
    long double cancelError = 0;
    for (int i = 0; i < samples / 4; ++i)
    {
        const float A = (float)(1.0 + unit(rng) * 0.5), B = (float)(1.0 + unit(rng) * 0.5);
        const float x = (float)(unit(rng) * std::pow(2.0, 8 + (i % 15)));
        const float y = (float)(-(double)A * x / B + unit(rng) * 3.0);
        const float c0 = (float)(unit(rng) * 2.0);
        const long double exactPhase = (long double)A * x + (long double)B * y + c0;
        if (fabsl(exactPhase) > 1048576.0L)
            continue;
        float s, c;
        MbsDS::sincos_float_loose(MbsDS::add_loose(MbsDS::dot2(A, x, B, y), Number(c0)), &s, &c);
        cancelError = std::max(cancelError,
            hypotl((long double)s - sinl(exactPhase), (long double)c - cosl(exactPhase)));
    }

    std::printf("{\"samples\":%d,\"dot2_scaled_error\":%.6Lg,\"add_loose_scaled_error\":%.6Lg,"
                "\"mul_float_scaled_error\":%.6Lg,\"phase_absolute_error_rad\":%.6Lg,"
                "\"common_phase_absolute_error_rad\":%.6Lg,\"trig_absolute_error\":%.6Lg,"
                "\"trig_difference_from_previous_path\":%.6Lg,\"sinc_absolute_error\":%.6Lg,"
                "\"short_edge_relative_error\":%.6Lg,\"short_edge_phasor_difference_relative_error\":%.6Lg,"
                "\"cancelling_products_trig_absolute_error\":%.6Lg}\n",
                samples, dotError, addError, mulError, phaseError, commonError, trigError,
                trigVsLegacy, sincError, shortEdgeError, shortEdgeLegacy, cancelError);

    const bool ok = dotError < 3e-14L && addError < 3e-14L && mulError < 3e-14L
        && phaseError < 3e-8L && commonError < 3e-8L
        && trigError < 3e-7L && trigVsLegacy < 3e-7L
        && sincError < 1.5e-7L && shortEdgeError < 1e-6L && cancelError < 3e-7L;
    std::printf("%s\n", ok ? "PASS" : "FAIL");
    return ok ? 0 : 1;
}
