#include "RunConfig.h"
#include "math/HollowHaar.h"
#include "OrientationPrefixCounts.h"
#include "PhiSubrules.h"

#include <algorithm>
#include <cerrno>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

#include "ArgPP.h"
#include "CliOptions.h"
#include "OrientationFile.h"
#include "GOMirror.h"

namespace
{

struct SelectedMode
{
    SelectedMode(const char *keyValue, OrientationMode modeValue)
        : key(keyValue), mode(modeValue)
    {
    }

    std::string key;
    OrientationMode mode;
};

bool IsFftRequested(const ArgPP &args)
{
    return args.IsCatched("fft") || args.IsCatched("fft_factor")
        || args.IsCatched("fft_tolerance");
}

bool HasCanonicalDiffractionOrientation(const ArgPP &args)
{
    return args.IsCatched("diffraction_sampling")
        || args.IsCatched("orientation_diffraction_sampling");
}

bool HasCanonicalDiffractionScattering(const ArgPP &args)
{
    return args.IsCatched("diffraction_sampling")
        || args.IsCatched("scattering_diffraction_sampling");
}

bool HasAnyDiffractionScattering(const ArgPP &args)
{
    return HasCanonicalDiffractionScattering(args)
        || args.IsCatched("diffraction_limit_grid");
}

std::string JoinFlags(const std::vector<std::string> &keys)
{
    std::ostringstream out;
    for (size_t i = 0; i < keys.size(); ++i)
    {
        if (i)
            out << (i + 1 == keys.size() ? " and " : ", ");
        out << CliCanonicalFlag(keys[i]);
    }
    return out.str();
}

[[noreturn]] void Fail(const std::string &problem, const std::string &fix)
{
    throw std::runtime_error(problem + "\n  Fix: " + fix);
}

double DoubleValue(const ArgPP &args, const std::string &key, size_t index = 0)
{
    try
    {
        return args.GetDoubleValue(key, index);
    }
    catch (const std::exception &)
    {
        std::string raw = args.GetStringValue(key, index);
        Fail(CliCanonicalFlag(key) + " expects a finite number at value "
             + std::to_string(index + 1) + "; got '" + raw + "'.",
             "replace '" + raw + "' with a finite numeric value.");
    }
}

void RequirePositiveFinite(const ArgPP &args, const std::string &key)
{
    if (!args.IsCatched(key))
        return;
    const double value = DoubleValue(args, key, 0);
    if (!(value > 0.0) || !std::isfinite(value))
        Fail(CliCanonicalFlag(key) + " Q must be finite and positive.",
             "use Q=1 for one interval per diffraction scale or Q=2 for step xi/2.");
}

int IntValue(const ArgPP &args, const std::string &key, size_t index = 0)
{
    try
    {
        return args.GetIntValue(key, index);
    }
    catch (const std::exception &)
    {
        std::string raw = args.GetStringValue(key, index);
        Fail(CliCanonicalFlag(key) + " expects an integer at value "
             + std::to_string(index + 1) + "; got '" + raw + "'.",
             "replace '" + raw + "' with an integer without a decimal part.");
    }
}

void RequireReadableFile(const ArgPP &args, const std::string &key)
{
    if (!args.IsCatched(key))
        return;
    const std::string path = args.GetStringValue(key, 0);
    std::ifstream input(path.c_str(), std::ios::in);
    if (!input.good())
    {
        Fail("cannot read " + CliCanonicalFlag(key) + " file '" + path + "'.",
             "check that the path exists and is readable from the current directory.");
    }
}

bool ReadDataToken(std::istringstream &line, std::string &token)
{
    if (!(line >> token))
        return false;
    return token.empty() || token[0] != '#';
}

double ParseFileDouble(const std::string &token, const std::string &path,
                       int lineNumber, const std::string &what)
{
    char *end = nullptr;
    errno = 0;
    const double value = std::strtod(token.c_str(), &end);
    if (errno == ERANGE || end == token.c_str() || *end != '\0'
        || !std::isfinite(value))
    {
        Fail("invalid " + what + " in '" + path + "' at line "
             + std::to_string(lineNumber) + ": '" + token + "'.",
             "replace that value with a finite number.");
    }
    return value;
}

void RejectUnexpectedFileToken(std::istringstream &line,
                               const std::string &path, int lineNumber)
{
    std::string extra;
    if (line >> extra && (extra.empty() || extra[0] != '#'))
    {
        Fail("unexpected extra value '" + extra + "' in '" + path
             + "' at line " + std::to_string(lineNumber) + ".",
             "keep only the documented columns, followed optionally by a # comment.");
    }
}

void ValidateThetaGridFile(const ArgPP &args)
{
    RequireReadableFile(args, "tgrid");
    if (!args.IsCatched("tgrid"))
        return;
    const std::string path = args.GetStringValue("tgrid", 0);
    std::ifstream input(path.c_str());
    std::vector<double> values;
    std::string text;
    int lineNumber = 0;
    while (std::getline(input, text))
    {
        ++lineNumber;
        std::istringstream line(text);
        std::string token;
        if (!ReadDataToken(line, token))
            continue;
        const double theta = ParseFileDouble(token, path, lineNumber, "theta angle");
        if (theta < 0.0 || theta > 180.0)
            Fail("theta angle in '" + path + "' at line "
                 + std::to_string(lineNumber) + " is outside [0, 180] degrees.",
                 "correct or remove that theta value.");
        RejectUnexpectedFileToken(line, path, lineNumber);
        values.push_back(theta);
    }
    std::sort(values.begin(), values.end());
    for (size_t i = 1; i < values.size(); ++i)
    {
        if (values[i] == values[i - 1])
        {
            std::ostringstream value;
            value << values[i];
            Fail("--theta-grid-file repeats theta=" + value.str() + " degrees.",
                 "remove duplicate theta rows; every grid point must be distinct.");
        }
    }
    if (values.size() < 2)
        Fail("--theta-grid-file must contain at least two distinct theta values.",
             "add two or more angles in [0, 180], one per line.");
}

void ValidateOrientationFile(const ArgPP &args)
{
    RequireReadableFile(args, "orientfile");
    if (!args.IsCatched("orientfile"))
        return;
    const std::string path = args.GetStringValue("orientfile", 0);
    try
    {
        (void)ReadOrientationFileDegrees(path);
    }
    catch (const std::exception &error)
    {
        Fail(error.what(),
             "write one BETA_DEG GAMMA_DEG pair per data line; beta must be in [0, 180].");
    }
}

void ValidatePositiveListFile(const ArgPP &args)
{
    RequireReadableFile(args, "multikeq_list");
    if (!args.IsCatched("multikeq_list"))
        return;
    const std::string path = args.GetStringValue("multikeq_list", 0);
    std::ifstream input(path.c_str());
    std::string text;
    int lineNumber = 0;
    int values = 0;
    while (std::getline(input, text))
    {
        ++lineNumber;
        std::istringstream line(text);
        std::string token;
        if (!ReadDataToken(line, token))
            continue;
        const double value = ParseFileDouble(token, path, lineNumber, "k_eq value");
        if (value <= 0.0)
            Fail("k_eq value in '" + path + "' at line "
                 + std::to_string(lineNumber) + " must be positive.",
                 "replace it with a value greater than zero.");
        RejectUnexpectedFileToken(line, path, lineNumber);
        ++values;
    }
    if (values == 0)
        Fail("--k-eq-list file '" + path + "' contains no sizes.",
             "add at least one positive k_eq value.");
}

void RequirePositiveInt(const ArgPP &args, const std::string &key, size_t index = 0)
{
    if (args.IsCatched(key) && IntValue(args, key, index) < 1)
    {
        Fail(CliCanonicalFlag(key) + " value " + std::to_string(index + 1)
             + " must be at least 1.",
             "pass a positive integer for this value.");
    }
}

void RequireNonnegativeInt(const ArgPP &args, const std::string &key, size_t index = 0)
{
    if (args.IsCatched(key) && IntValue(args, key, index) < 0)
    {
        Fail(CliCanonicalFlag(key) + " value " + std::to_string(index + 1)
             + " must not be negative.",
             "pass zero or a positive integer.");
    }
}

void RequirePositiveDouble(const ArgPP &args, const std::string &key, size_t index = 0)
{
    if (args.IsCatched(key) && DoubleValue(args, key, index) <= 0.0)
    {
        Fail(CliCanonicalFlag(key) + " value " + std::to_string(index + 1)
             + " must be greater than zero.",
             "pass a positive finite number.");
    }
}

void RequireRelativeTolerance(const ArgPP &args, const std::string &key)
{
    if (!args.IsCatched(key))
        return;
    const double value = DoubleValue(args, key, 0);
    if (!(value > 0.0 && value < 1.0))
    {
        Fail(CliCanonicalFlag(key)
             + " is a relative tolerance and must be in (0, 1); got "
             + args.GetStringValue(key, 0) + ".",
             "use a fraction such as 0.02 for 2% relative accuracy.");
    }
}

void RequireNonnegativeDouble(const ArgPP &args, const std::string &key,
                              size_t index = 0)
{
    if (args.IsCatched(key) && DoubleValue(args, key, index) < 0.0)
    {
        Fail(CliCanonicalFlag(key) + " value " + std::to_string(index + 1)
             + " must not be negative.",
             "pass zero or a positive finite number.");
    }
}

void RequireRelativeCutoff(const ArgPP &args, const std::string &key)
{
    if (!args.IsCatched(key))
        return;
    const double value = DoubleValue(args, key, 0);
    if (value < 0.0 || value > 1.0)
    {
        Fail(CliCanonicalFlag(key) + " is a relative threshold and must be in [0, 1]; got "
             + args.GetStringValue(key, 0) + ".",
             "use 0 to disable the cutoff or a fraction such as 1e-6.");
    }
}

bool IsPowerOfTwo(int value)
{
    return value > 0 && (value & (value - 1)) == 0;
}

int GreatestCommonDivisor(int a, int b)
{
    a = std::abs(a);
    b = std::abs(b);
    while (b != 0)
    {
        const int remainder = a % b;
        a = b;
        b = remainder;
    }
    return a;
}

void RequirePowerOfTwo(const ArgPP &args, const std::string &key, size_t index = 0)
{
    if (!args.IsCatched(key))
        return;
    const int value = IntValue(args, key, index);
    if (!IsPowerOfTwo(value))
    {
        Fail(CliCanonicalFlag(key) + " value " + std::to_string(index + 1)
             + " must be a power of two; got " + std::to_string(value) + ".",
             "use 64, 128, 256, 512, 1024, or another power of two.");
    }
}

void RejectTogether(const ArgPP &args, const std::string &a,
                    const std::string &b, const std::string &replacement)
{
    if (args.IsCatched(a) && args.IsCatched(b))
    {
        Fail(CliCanonicalFlag(a) + " and " + CliCanonicalFlag(b)
             + " cannot be used together.", replacement);
    }
}

void RequireProductFitsInt(const ArgPP &args, const std::string &key,
                           size_t firstIndex, size_t secondIndex,
                           const std::string &what)
{
    if (!args.IsCatched(key))
        return;
    const long long first = IntValue(args, key, firstIndex);
    const long long second = IntValue(args, key, secondIndex);
    if (first > 0 && second > 0
        && first * second > std::numeric_limits<int>::max())
    {
        Fail(what + " exceeds the supported 32-bit index range.",
             "reduce one or both counts so their product is at most "
                 + std::to_string(std::numeric_limits<int>::max()) + ".");
    }
}

void ValidateOutputTemplate(const ArgPP &args)
{
    if (!args.IsCatched("o"))
        return;

    const std::string path = args.GetStringValue("o", 0);
    if (!path.empty() && path[path.size() - 1] == '/')
        Fail("--output must include a result-name prefix after the final '/'.",
             "use a path such as results/run rather than results/.");
    const size_t finalSlash = path.find_last_of('/');
    const std::string finalComponent = finalSlash == std::string::npos
        ? path : path.substr(finalSlash + 1);
    if (finalComponent == "." || finalComponent == "..")
        Fail("--output cannot use '.' or '..' as its result-name prefix.",
             "append a result name, for example ./results/run.");
    size_t percent = 0;
    while ((percent = path.find('%', percent)) != std::string::npos)
    {
        const size_t end = path.find('_', percent + 1);
        if (end == std::string::npos)
            Fail("--output contains an unterminated '%' placeholder in '" + path + "'.",
                 "terminate it with '_', for example results/%0p_run, or remove the '%' character.");

        std::string placeholder = path.substr(percent + 1, end - percent - 1);
        size_t digitCount = 0;
        while (digitCount < placeholder.size()
               && std::isdigit(static_cast<unsigned char>(placeholder[digitCount])))
            ++digitCount;
        size_t valueIndex = 0;
        if (digitCount != 0)
        {
            const std::string rawIndex = placeholder.substr(0, digitCount);
            char *indexEnd = nullptr;
            errno = 0;
            const unsigned long parsed = std::strtoul(rawIndex.c_str(), &indexEnd, 10);
            if (errno == ERANGE || !indexEnd || *indexEnd != '\0'
                || parsed > std::numeric_limits<unsigned>::max())
                Fail("--output placeholder index '" + rawIndex + "' is too large.",
                     "use a zero-based value index that exists for the referenced option.");
            valueIndex = static_cast<size_t>(parsed);
            placeholder.erase(0, digitCount);
        }

        const CliOptionSpec *spec = FindCliOptionSpec(placeholder);
        if (placeholder.empty() || !spec)
            Fail("--output references unknown placeholder '%" + path.substr(percent + 1, end - percent - 1) + "_'.",
                 "use an option name from --help, such as %0p_, or remove the placeholder.");
        if (!args.IsCatched(spec->key))
            Fail("--output placeholder '%" + path.substr(percent + 1, end - percent - 1)
                 + "_' references " + CliCanonicalFlag(spec->key) + ", which is not present.",
                 "add that option to the command or remove its output placeholder.");
        if (spec->key == "o")
            Fail("--output cannot expand a placeholder that references --output itself.",
                 "remove the %o_/%output_ placeholder or reference another option.");
        if (valueIndex >= args.GetArgNumber(spec->key))
            Fail("--output placeholder for " + CliCanonicalFlag(spec->key)
                 + " requests value index " + std::to_string(valueIndex)
                 + ", but the option has " + std::to_string(args.GetArgNumber(spec->key))
                 + " value(s).",
                 "use an existing zero-based value index or remove the placeholder.");
        percent = end + 1;
    }
}

void ValidateBuiltinParticle(const ArgPP &args, std::vector<std::string> &warnings)
{
    const unsigned count = args.GetArgNumber("p");
    if (count == 0)
    {
        Fail("--particle requires a numeric particle type and its dimensions.",
             "for example, use --particle 1 100 70 for a 100 by 70 micrometer hexagonal column.");
    }

    const int type = IntValue(args, "p", 0);
    unsigned expectedMin = 0;
    unsigned expectedMax = 0;
    switch (type)
    {
    case 1:
    case 2:
        expectedMin = expectedMax = 3;
        break;
    case 3:
        expectedMin = 3;
        expectedMax = 4;
        break;
    case 10:
    case 12:
        expectedMin = expectedMax = 4;
        break;
    case 4:
        expectedMin = 2;
        expectedMax = 4;
        break;
    case 999:
        expectedMin = expectedMax = 2;
        break;
    default:
        Fail("unknown built-in particle type " + std::to_string(type) + ".",
             "use one of 1, 2, 3, 4, 10, 12, 999, or load geometry with --particle-file FILE.");
    }

    const bool invalidDroxtalArity = type == 4 && count != 2 && count != 4;
    if (count < expectedMin || count > expectedMax || invalidDroxtalArity)
    {
        std::ostringstream expected;
        if (type == 4)
            expected << "2 (TYPE SCALE) or legacy 4 (TYPE UNUSED UNUSED SCALE)";
        else if (expectedMin == expectedMax)
            expected << expectedMin;
        else
            expected << expectedMin << " or " << expectedMax;
        Fail("--particle type " + std::to_string(type) + " expects "
             + expected.str() + " values including TYPE; got "
             + std::to_string(count) + ".",
             "check --help for the dimensions required by this particle type.");
    }

    for (unsigned i = 1; i < count; ++i)
        (void)DoubleValue(args, "p", i);

    if (type == 1 || type == 2 || type == 3 || type == 10 || type == 12)
    {
        if (DoubleValue(args, "p", 1) <= 0.0 || DoubleValue(args, "p", 2) <= 0.0)
        {
            Fail("built-in particle length and diameter must both be positive.",
                 "pass --particle TYPE LENGTH_UM DIAMETER_UM with values greater than zero.");
        }
    }
    if (type == 3 && count == 4 && DoubleValue(args, "p", 3) <= 0.0)
        Fail("bullet-rosette cap height must be positive.",
             "omit the optional cap height or pass a value greater than zero.");
    if (type == 4)
    {
        const size_t scaleIndex = count == 2 ? 1 : 3;
        if (DoubleValue(args, "p", scaleIndex) <= 0.0)
            Fail("droxtal scale must be positive.",
                 "use --particle 4 SCALE with SCALE greater than zero.");
        if (count == 4)
            warnings.push_back(
                "legacy --particle 4 L D SCALE syntax ignores L and D; use --particle 4 SCALE.");
    }
    if (type == 10)
    {
        const double height = DoubleValue(args, "p", 1);
        const double diameter = DoubleValue(args, "p", 2);
        const double angle = DoubleValue(args, "p", 3);
        const double maxAngle = std::atan(height / diameter) * 180.0 / M_PI;
        if (!(angle > 0.0 && angle < maxAngle))
        {
            std::ostringstream limit;
            limit << maxAngle;
            Fail("concave-hexagonal cavity angle must be in (0, "
                     + limit.str() + ") degrees for the requested L/D.",
                 "reduce the angle so the top and bottom cavities remain distinct and inside the particle.");
        }
    }
    if (type == 12 && IntValue(args, "p", 3) != 2)
        Fail("built-in particle type 12 currently defines exactly two hexagonal components.",
             "pass --particle 12 LENGTH_UM DIAMETER_UM 2, or load a general aggregate with --particle-file FILE.");
    if (type == 999 && DoubleValue(args, "p", 1) <= 0.0)
        Fail("built-in aggregate scale must be positive.", "pass a positive second value to --particle 999.");
}

OrientationMode ResolveOrientation(const ArgPP &args)
{
    static const SelectedMode modes[] = {
        {"fixed", OrientationMode::Fixed},
        {"random", OrientationMode::EulerGrid},
        {"montecarlo", OrientationMode::MonteCarlo},
        {"orientfile", OrientationMode::File},
        {"sobol", OrientationMode::Sobol},
        {"so3_quat", OrientationMode::SO3Quaternion},
        {"so3_full_quat", OrientationMode::SO3FullQuaternion},
        {"so3_rule", OrientationMode::SO3Rule},
        {"sobol_seed", OrientationMode::SobolSeed},
        {"sobol_ring", OrientationMode::SobolRing},
        {"hammersley", OrientationMode::Hammersley},
        {"lattice", OrientationMode::Lattice},
        {"lattice_z", OrientationMode::LatticeGenerator},
        {"euler_quad", OrientationMode::EulerQuadrature},
        {"euler_adapt", OrientationMode::EulerAdaptive},
        {"adaptive_euler", OrientationMode::EulerConvergence},
        {"adaptive", OrientationMode::Adaptive},
        {"auto", OrientationMode::Auto},
        {"autofull", OrientationMode::AutoFull},
        {"fullauto", OrientationMode::AutoFull},
        {"oldautofull", OrientationMode::DiffractionAutoFull}
    };

    std::vector<std::string> selected;
    OrientationMode resolved = OrientationMode::Fixed;
    if (HasCanonicalDiffractionOrientation(args))
    {
        selected.push_back("diffraction_sampling");
        resolved = OrientationMode::DiffractionGrid;
    }
    if (args.IsCatched("oldauto"))
    {
        selected.push_back("oldauto");
        resolved = OrientationMode::DiffractionGrid;
    }
    for (const SelectedMode &mode : modes)
    {
        if (args.IsCatched(mode.key))
        {
            selected.push_back(mode.key);
            resolved = mode.mode;
        }
    }
    if (selected.empty())
    {
        Fail("orientation mode is missing.",
             "add exactly one mode, for example --fixed-orientation 0 0, --diffraction-sampling 2, or --sobol 1024.");
    }
    if (selected.size() > 1)
    {
        Fail("orientation mode is ambiguous: " + JoinFlags(selected)
             + " were provided together.",
             "keep exactly one primary orientation mode; modifiers such as --pole and --mirror-gamma may remain.");
    }
    return resolved;
}

void ValidateOrientationValues(const ArgPP &args, OrientationMode mode)
{
    switch (mode)
    {
    case OrientationMode::Fixed:
    {
        const double betaDeg = DoubleValue(args, "fixed", 0);
        (void)DoubleValue(args, "fixed", 1);
        if (betaDeg < 0.0 || betaDeg > 180.0)
            Fail("--fixed-orientation beta must be in [0, 180] degrees.",
                 "use a physical Euler beta angle between 0 and 180 degrees.");
        break;
    }
    case OrientationMode::EulerGrid:
        RequirePositiveInt(args, "random", 0);
        RequirePositiveInt(args, "random", 1);
        RequireProductFitsInt(args, "random", 0, 1, "the Euler-grid orientation count");
        if (args.IsCatched("mirror_gamma")
            && IntValue(args, "random", 1) == std::numeric_limits<int>::max())
            Fail("--mirror-gamma cannot round an INT_MAX Euler gamma count to an even value.",
                 "reduce NGAMMA by at least one.");
        break;
    case OrientationMode::MonteCarlo:
        RequirePositiveInt(args, "montecarlo");
        if (args.IsCatched("mirror_gamma")
            && IntValue(args, "montecarlo", 0) == std::numeric_limits<int>::max())
            Fail("--mirror-gamma cannot round an INT_MAX Monte Carlo count to an even value.",
                 "reduce the orientation count by at least one.");
        break;
    case OrientationMode::File:
        ValidateOrientationFile(args);
        break;
    case OrientationMode::SO3Rule:
        RequireReadableFile(args,"so3_rule");
        try{(void)ReadSO3RuleDegrees(args.GetStringValue("so3_rule"));}
        catch(const std::exception& e){Fail(e.what(),"supply a normalized full SO(3) rule with angles in degrees.");}
        break;
    case OrientationMode::DiffractionGrid:
        RequirePositiveFinite(args, "diffraction_sampling");
        RequirePositiveFinite(args, "orientation_diffraction_sampling");
        if (args.IsCatched("oldauto"))
            RequirePositiveInt(args, "oldauto");
        break;
    case OrientationMode::Sobol:
        RequirePositiveInt(args, "sobol");
        RequirePowerOfTwo(args, "sobol");
        break;
    case OrientationMode::SO3Quaternion:
        RequirePositiveInt(args, "so3_quat");
        if (args.IsCatched("so3_mirror_audit")
            && IntValue(args, "so3_quat", 0) % 2 != 0)
            Fail("--so3-mirror-audit requires an even --so3-quaternion count.",
                 "use an even full count N and compare it with N/2 --mirror-gamma.");
        break;
    case OrientationMode::SO3FullQuaternion:
        RequirePositiveInt(args, "so3_full_quat");
        break;
    case OrientationMode::SobolSeed:
        RequirePositiveInt(args, "sobol_seed", 0);
        RequirePowerOfTwo(args, "sobol_seed", 0);
        RequireNonnegativeInt(args, "sobol_seed", 1);
        break;
    case OrientationMode::SobolRing:
        RequirePositiveInt(args, "sobol_ring", 0);
        RequirePositiveInt(args, "sobol_ring", 1);
        RequireProductFitsInt(args, "sobol_ring", 0, 1, "the Sobol-ring orientation count");
        break;
    case OrientationMode::Hammersley:
        RequirePositiveInt(args, "hammersley");
        break;
    case OrientationMode::Lattice:
        RequirePositiveInt(args, "lattice");
        break;
    case OrientationMode::LatticeGenerator:
        RequirePositiveInt(args, "lattice_z", 0);
        RequirePositiveInt(args, "lattice_z", 1);
        if (GreatestCommonDivisor(IntValue(args, "lattice_z", 0),
                                  IntValue(args, "lattice_z", 1)) != 1)
        {
            Fail("--lattice-generator requires Z to be coprime with N.",
                 "choose Z with gcd(N, Z) = 1, for example --lattice-generator 64 35.");
        }
        break;
    case OrientationMode::EulerQuadrature:
        RequirePositiveInt(args, "euler_quad", 0);
        RequirePositiveInt(args, "euler_quad", 1);
        RequireProductFitsInt(args, "euler_quad", 0, 1, "the Euler-quadrature orientation count");
        break;
    case OrientationMode::EulerAdaptive:
        RequirePositiveInt(args, "euler_adapt", 0);
        RequirePositiveInt(args, "euler_adapt", 1);
        RequireProductFitsInt(args, "euler_adapt", 0, 1, "the adaptive-Euler upper orientation count");
        break;
    case OrientationMode::EulerConvergence:
        RequireRelativeTolerance(args, "adaptive_euler");
        break;
    case OrientationMode::Adaptive:
        RequireRelativeTolerance(args, "adaptive");
        break;
    case OrientationMode::Auto:
        RequireRelativeTolerance(args, "auto");
        break;
    case OrientationMode::AutoFull:
        RequireRelativeTolerance(args, args.IsCatched("fullauto") ? "fullauto" : "autofull");
        break;
    case OrientationMode::DiffractionAutoFull:
        RequireRelativeTolerance(args, "oldautofull");
        break;
    }

    if (args.IsCatched("b"))
    {
        if (mode != OrientationMode::EulerGrid)
            Fail("--beta-range-deg is only valid with --euler-grid.",
                 "remove --beta-range-deg or select --euler-grid NBETA NGAMMA.");
        const double lo = DoubleValue(args, "b", 0);
        const double hi = DoubleValue(args, "b", 1);
        if (lo >= hi)
            Fail("--beta-range-deg requires MIN < MAX.", "swap or correct the beta range endpoints.");
        if (lo < 0.0 || hi > 180.0)
            Fail("--beta-range-deg must stay within [0, 180] degrees.",
                 "use a physical Euler beta interval with 0 <= MIN < MAX <= 180.");
    }
    if (args.IsCatched("g"))
    {
        if (mode != OrientationMode::EulerGrid)
            Fail("--gamma-range-deg is only valid with --euler-grid.",
                 "remove --gamma-range-deg or select --euler-grid NBETA NGAMMA.");
        const double lo = DoubleValue(args, "g", 0);
        const double hi = DoubleValue(args, "g", 1);
        if (lo >= hi)
            Fail("--gamma-range-deg requires MIN < MAX.", "swap or correct the gamma range endpoints.");
        if (hi - lo > 360.0)
            Fail("--gamma-range-deg spans more than one full period.",
                 "use an interval no wider than 360 degrees.");
    }
}

bool UsesAdaptiveOrientationSearch(OrientationMode mode)
{
    return mode == OrientationMode::EulerConvergence
        || mode == OrientationMode::Adaptive
        || mode == OrientationMode::Auto
        || mode == OrientationMode::AutoFull
        || mode == OrientationMode::DiffractionAutoFull;
}

bool UsesAutoFull(OrientationMode mode)
{
    return mode == OrientationMode::AutoFull
        || mode == OrientationMode::DiffractionAutoFull;
}

bool UsesUnifiedThetaSearch(OrientationMode mode)
{
    return mode == OrientationMode::Auto
        || mode == OrientationMode::AutoFull
        || mode == OrientationMode::DiffractionAutoFull;
}

bool UsesUnifiedPhiSearch(OrientationMode mode)
{
    return UsesUnifiedThetaSearch(mode);
}

bool UsesAdaptiveEulerSearch(OrientationMode mode)
{
    return mode == OrientationMode::EulerConvergence
        || mode == OrientationMode::DiffractionAutoFull;
}

bool SupportsSymmetryOverride(OrientationMode mode)
{
    return mode == OrientationMode::SO3Rule || mode == OrientationMode::Sobol
        || mode == OrientationMode::SO3Quaternion
        || mode == OrientationMode::SobolSeed
        || mode == OrientationMode::SobolRing
        || mode == OrientationMode::Hammersley
        || mode == OrientationMode::Lattice
        || mode == OrientationMode::LatticeGenerator
        || mode == OrientationMode::EulerQuadrature
        || mode == OrientationMode::EulerAdaptive
        || mode == OrientationMode::EulerConvergence
        || mode == OrientationMode::Adaptive
        || mode == OrientationMode::Auto
        || mode == OrientationMode::AutoFull
        || mode == OrientationMode::DiffractionAutoFull;
}

bool SupportsOrientationChunk(OrientationMode mode)
{
    return mode != OrientationMode::Fixed
        && mode != OrientationMode::MonteCarlo
        && mode != OrientationMode::File;
}

bool SupportsSerialDmaxScan(OrientationMode mode)
{
    return mode == OrientationMode::EulerGrid
        || mode == OrientationMode::DiffractionGrid
        || mode == OrientationMode::Sobol
        || mode == OrientationMode::Lattice
        || mode == OrientationMode::LatticeGenerator
        || mode == OrientationMode::EulerQuadrature
        || mode == OrientationMode::DiffractionAutoFull;
}

bool SupportsSerialKeqScan(OrientationMode mode)
{
    return mode == OrientationMode::EulerGrid
        || mode == OrientationMode::DiffractionGrid
        || mode == OrientationMode::DiffractionAutoFull;
}

bool SupportsAdaptiveTheta(OrientationMode mode)
{
    return mode == OrientationMode::EulerGrid
        || mode == OrientationMode::Sobol
        || mode == OrientationMode::SO3Quaternion
        || mode == OrientationMode::SO3FullQuaternion
        || mode == OrientationMode::SobolSeed
        || mode == OrientationMode::SobolRing
        || mode == OrientationMode::Hammersley
        || mode == OrientationMode::Lattice
        || mode == OrientationMode::LatticeGenerator
        || mode == OrientationMode::EulerQuadrature
        || mode == OrientationMode::EulerAdaptive
        || mode == OrientationMode::EulerConvergence
        || UsesAdaptiveOrientationSearch(mode);
}

bool SupportsAutoPhi(OrientationMode mode)
{
    return mode == OrientationMode::Sobol
        || mode == OrientationMode::SO3Quaternion
        || mode == OrientationMode::SobolSeed
        || mode == OrientationMode::SobolRing
        || mode == OrientationMode::Hammersley
        || mode == OrientationMode::Lattice
        || mode == OrientationMode::LatticeGenerator
        || mode == OrientationMode::EulerQuadrature
        || mode == OrientationMode::EulerAdaptive
        || mode == OrientationMode::EulerConvergence
        || UsesAdaptiveOrientationSearch(mode);
}

void ValidateOrientationModifiers(const ArgPP &args, RunConfig &config)
{
    const OrientationMode mode = config.orientation;
    if(mode==OrientationMode::SO3Rule){
        if(config.method!=RunMethod::PhysicalOptics)Fail("--so3-rule requires PO.","select --method po.");
        if(args.IsCatched("mirror_gamma")||args.IsCatched("haar_mirror_audit"))Fail("--so3-rule uses full SO(3) without mirror reconstruction.","remove mirror modifiers.");
        if(args.IsCatched("symmetry")&&(IntValue(args,"symmetry",0)!=1||IntValue(args,"symmetry",1)!=1))
            Fail("--so3-rule requires full orientation symmetry 1 1.","use --symmetry 1 1.");
    }
    if(args.IsCatched("sobol_offset")){
        if(mode!=OrientationMode::SobolSeed || (config.method!=RunMethod::GeometricalOptics&&!args.IsCatched("haar_alpha")))
            Fail("--sobol-offset requires --sobol-seed and --haar-alpha.","select seeded Haar Sobol or remove the offset.");
        RequireNonnegativeInt(args,"sobol_offset");
        const long long end=static_cast<long long>(IntValue(args,"sobol_offset"))+IntValue(args,"sobol_seed",0);
        if(end>std::numeric_limits<int>::max())
            Fail("Sobol block endpoint overflows signed32bit.","reduce the offset or orientation count.");
    }
    for (const auto& spec : GetCliOptionSpecs())
        if (spec.key.compare(0, 9, "fullauto_") == 0 && args.IsCatched(spec.key)
            && !args.IsCatched("fullauto"))
            Fail(CliCanonicalFlag(spec.key) + " requires --fullauto EPS.", "select --fullauto or remove the controller setting.");
    if(args.IsCatched("fullauto")){
        for(const auto& spec:GetCliOptionSpecs())if(args.IsCatched(spec.key)&&std::string(FullAutoOptionPolicy(spec.key))=="unsupported")
            Fail(CliCanonicalFlag(spec.key)+" is incompatible with --fullauto.","remove this option or run the corresponding standalone mode; fullauto must not silently ignore it.");
        if(config.useFft)
            Fail("--fullauto requires a direct solver.","remove FFT.");
        if(args.IsCatched("fullauto_layout")){
            const auto layout=args.GetStringValue("fullauto_layout");
            if(layout!="compact"&&layout!="legacy")Fail("fullauto-layout expects compact or legacy.","choose a supported result layout.");
            if(layout=="compact"&&args.IsCatched("fullauto_refine_window"))Fail("compact layout does not support refinement import yet.","keep legacy layout for existing angular refinement windows.");
        }
        if(args.IsCatched("fullauto_storage")){
            const auto storage=args.GetStringValue("fullauto_storage");
            if(storage!="memory"&&storage!="legacy")
                Fail("--fullauto-storage expects memory or legacy.","choose the memory working store or legacy per-block recovery files.");
            if(storage=="legacy"&&(args.IsCatched("fullauto_checkpoint_seconds")||args.IsCatched("fullauto_memory_mib")))
                Fail("memory-store settings are unused with --fullauto-storage legacy.","remove fullauto-checkpoint-seconds/fullauto-memory-mib or select memory storage in a new output directory.");
        }
        if(args.IsCatched("fullauto_checkpoint_seconds"))
            RequireNonnegativeInt(args,"fullauto_checkpoint_seconds");
        if(args.IsCatched("fullauto_delete_checkpoint")){
            if((args.IsCatched("fullauto_storage")&&args.GetStringValue("fullauto_storage")=="legacy")
                    ||args.IsCatched("fullauto_refine_window"))
                Fail("--fullauto-delete-checkpoint is only for fullauto memory storage.",
                     "remove it for legacy files or a refinement window.");
            if(args.IsCatched("fullauto_checkpoint_seconds")
                    ? IntValue(args,"fullauto_checkpoint_seconds")<=0 : !args.IsCatched("checkpoint"))
                Fail("--fullauto-delete-checkpoint requires checkpointing.",
                     "supply --checkpoint or a positive --fullauto-checkpoint-seconds.");
        }
        if(args.IsCatched("fullauto_memory_mib"))
            RequirePositiveInt(args,"fullauto_memory_mib");
        if(args.IsCatched("fullauto_initial_model")){
            const auto mode=args.GetStringValue("fullauto_initial_model");if(mode!="empirical"&&mode!="xi")Fail("fullauto-initial-model expects empirical or xi.","choose a supported model.");
        }
        if(args.IsCatched("fullauto_depth_pilot")){RequirePositiveInt(args,"fullauto_depth_pilot");RequirePowerOfTwo(args,"fullauto_depth_pilot");
            if(args.IsCatched("n"))Fail("depth pilot is unused with explicit max-reflections.","remove the pilot setting.");}
        if((args.IsCatched("n")||(args.IsCatched("fullauto_depth_search")&&args.GetStringValue("fullauto_depth_search")=="off"))
            &&(args.IsCatched("fullauto_depth_pilot")||args.IsCatched("fullauto_depth_order")))
            Fail("depth pilot/order are unused when physical depth search is fixed or off.","remove the depth tuning settings or enable automatic depth.");
        if(args.IsCatched("fullauto_depth_order")){
            const auto mode=args.GetStringValue("fullauto_depth_order");if(mode!="auto"&&mode!="sampling-first"&&mode!="depth-first")Fail("fullauto-depth-order expects auto, sampling-first or depth-first.","choose a supported order.");
            if(config.method==RunMethod::GeometricalOptics&&mode=="sampling-first")Fail("GO has analytic alpha and fixed bins; use depth-first.","remove the sampling-first setting.");
        }
        if(args.IsCatched("fullauto_depth_search")){
            const auto policy=args.GetStringValue("fullauto_depth_search");
            if(policy!="on"&&policy!="off")Fail("fullauto-depth-search expects on or off.","use on or off.");
            if(args.IsCatched("n")&&policy=="on")Fail("explicit max-reflections fixes depth and conflicts with depth-search on.","remove the explicit target or disable depth search.");
        }
        if(args.IsCatched("fullauto_go_check_range")){
            const double lo=DoubleValue(args,"fullauto_go_check_range",0),hi=DoubleValue(args,"fullauto_go_check_range",1);
            if(config.method!=RunMethod::GeometricalOptics||!std::isfinite(lo)||!std::isfinite(hi)||lo<0||hi>180||lo>=hi)
                Fail("GO check range requires GO fullauto and 0 <= MIN < MAX <= 180.","use --method go --fullauto EPS --fullauto-go-check-range MIN MAX.");
        }
        if(args.IsCatched("fullauto_depth_percent")){
            const double share=DoubleValue(args,"fullauto_depth_percent");
            // Leave room for interpolation (25%), cutoffs (12.5%) and other active reserves.
            if(!std::isfinite(share)||share<=0||share>60)
                Fail("invalid fullauto depth percentage.","use a positive share up to 60 percent of the total tolerance.");
            if(args.IsCatched("n")||(args.IsCatched("fullauto_depth_search")&&args.GetStringValue("fullauto_depth_search")=="off"))
                Fail("depth percentage requires automatic depth search.","remove fixed depth or the percentage.");
        }
        const int depthStart=args.IsCatched("fullauto_depth_start")?IntValue(args,"fullauto_depth_start"):6;
        const int depthMax=args.IsCatched("fullauto_depth_max")?IntValue(args,"fullauto_depth_max"):18;
        if(depthStart<1||depthMax<depthStart||depthMax>28)Fail("invalid fullauto depth search range.","use 1 <= start <= max <=28; max+2 is checked independently.");
        if(args.IsCatched("n")&&(args.IsCatched("fullauto_depth_start")||args.IsCatched("fullauto_depth_max")))
            Fail("depth start/max are unused with explicit max-reflections.","remove the search settings or the fixed target.");
        if(args.IsCatched("fullauto_cpu_workers")){
            const int workers=IntValue(args,"fullauto_cpu_workers");
            if(config.useGpu||workers<1||workers>8)Fail("--fullauto-cpu-workers requires CPU and a count in 1..8.","select CPU and a valid worker count.");
        }
        if(config.method==RunMethod::GeometricalOptics){
            for(const char* key:{"analytic_facet_average","analytic_shadow_control","analytic_mean_cache","analytic_mean_threads","haar_alpha","orientation_pipeline","gpu_trace","no_gpu_trace","fullauto_angular_cache","fullauto_pilot","fullauto_kernel","fullauto_correction","fullauto_theta_start","fullauto_theta_audit","fullauto_theta_range","tgrid","max_phi_points","chunk"})
                if(args.IsCatched(key))Fail(CliCanonicalFlag(key)+" is not used by GO fullauto.","remove this PO-specific/grid modifier.");
            for(const char* key:{"fullauto_controls","fullauto_depth_share","fullauto_polar_controls","fullauto_phi_recheck","fullauto_rotation","fullauto_cutoffs","fullauto_resources","fullauto_local"})
                if(args.IsCatched(key)&&args.GetStringValue(key)!="off")Fail(CliCanonicalFlag(key)+" must be off for GO fullauto.","GO uses fixed finite bins, analytic alpha and explicit trace cutoffs.");
            if(args.IsCatched("cutoff_profile")){
                const std::string profile=args.GetStringValue("cutoff_profile");
                if(profile!="off"&&profile!="balanced")
                    Fail("GO fullauto supports cutoff-profile off or balanced.","choose a supported profile or explicit thresholds.");
                if(profile=="balanced"){
                    for(const char* key:{"fullauto_final_checks","fullauto_physics_audit"})
                        if(args.IsCatched(key)&&args.GetStringValue(key)=="off")
                            Fail("GO balanced requires final physics checks against cutoffs off.","enable final-checks and physics-audit, or use cutoff-profile off.");
                    if(config.maxReflections>28)
                        Fail("GO balanced depth+2 audit exceeds depth 30.","use target depth <=28.");
                }
            }
            if(args.IsCatched("nphi")&&IntValue(args,"nphi")!=1)Fail("GO fullauto has analytic alpha; phi-points must be 1.","remove phi-points or set 1.");
            if(args.IsCatched("grid")){
                if(args.GetArgNumber("grid")!=4||DoubleValue(args,"grid",0)!=0||DoubleValue(args,"grid",1)!=180||IntValue(args,"grid",2)!=1)
                    Fail("GO fullauto requires --scattering-grid 0 180 1 NTHETA.","use a full-sphere uniform bin grid; default 36 intervals.");
            }
        }
        if(args.IsCatched("n")&&config.maxReflections==0)
            Fail("--fullauto does not support --max-reflections 0.","use a standalone fixed-depth PO run at zero or choose a positive fullauto target.");
        for(const char* key:{"fullauto_pilot","fullauto_kernel","fullauto_initial","fullauto_correction"})if(args.IsCatched(key)){RequirePositiveInt(args,key);RequirePowerOfTwo(args,key);}
        for(const char* key:{"fullauto_rounds","fullauto_extend_rounds","fullauto_theta_start"})if(args.IsCatched(key))RequirePositiveInt(args,key);
        if(args.IsCatched("fullauto_theta_audit")){RequireNonnegativeInt(args,"fullauto_theta_audit");if(IntValue(args,"fullauto_theta_audit")>0)RequirePowerOfTwo(args,"fullauto_theta_audit");}
        if(args.IsCatched("maxorient"))for(const char* key:{"fullauto_initial","fullauto_correction"})if(args.IsCatched(key)&&IntValue(args,key)>IntValue(args,"maxorient"))
            Fail(CliCanonicalFlag(key)+" exceeds explicit --max-orientations.","remove or adjust one of the conflicting explicit settings.");
        if(args.IsCatched("fullauto_theta_start")&&args.IsCatched("max_theta_points")&&IntValue(args,"fullauto_theta_start")>IntValue(args,"max_theta_points"))
            Fail("initial theta support exceeds explicit --max-theta-points.","reduce the support or increase the limit.");
        if(args.IsCatched("fullauto_incremental")&&args.GetStringValue("fullauto_incremental")=="off"&&args.IsCatched("fullauto_orientation_block"))
            Fail("--fullauto-orientation-block requires incremental sampling on.","remove the block option or enable incremental sampling.");
        if(args.IsCatched("fullauto_physics_audit")&&args.GetStringValue("fullauto_physics_audit")=="on"&&config.maxReflections>28)
            Fail("depth+2 physics audit exceeds the supported depth 30.","use target depth <=28 or disable the physics audit.");
        if(args.IsCatched("fullauto_polar_controls")&&args.GetStringValue("fullauto_polar_controls")=="on"&&args.IsCatched("fullauto_controls")&&args.GetStringValue("fullauto_controls")=="off")
            Fail("polarization controls require analytic facet controls.","remove the polarization modifier or enable facet controls.");
        const int fixedPhi=args.IsCatched("nphi")?IntValue(args,"nphi"):(args.IsCatched("grid")?IntValue(args,"grid",args.GetArgNumber("grid")-2):0);
        if (args.IsCatched("fullauto_phi_cost")) {
            const auto cost=args.GetStringValue("fullauto_phi_cost");
            if (cost!="peak" && cost!="rows")
                Fail("Invalid --fullauto-phi-cost.","choose peak or rows.");
            if (config.method!=RunMethod::PhysicalOptics || fixedPhi)
                Fail("--fullauto-phi-cost requires automatic azimuth selection in PO.",
                     "remove the explicit phi count or remove --fullauto-phi-cost.");
            if (cost=="rows" && (args.IsCatched("incoh") ||
                (args.IsCatched("fullauto_local") && args.GetStringValue("fullauto_local")=="off")))
                Fail("--fullauto-phi-cost rows requires coherent local orientation refinement.",
                     "use the default scoring mode for global or incoherent sampling.");
        }
        if(fixedPhi&&args.IsCatched("max_phi_points")&&fixedPhi>IntValue(args,"max_phi_points"))
            Fail("fixed phi count exceeds --max-phi-points.","remove the conflicting explicit limit or increase it.");
        if(args.IsCatched("fullauto_controls")&&args.GetStringValue("fullauto_controls")=="off"&&(args.IsCatched("analytic_shadow_control")||args.IsCatched("analytic_mean_cache")||args.IsCatched("analytic_mean_threads")))
            Fail("analytic modifiers conflict with --fullauto-analytic-controls off.","remove the analytic modifiers or enable controls.");
    }
    if (args.IsCatched("haar_alpha"))
    {
        if (config.method!=RunMethod::PhysicalOptics
            || (mode!=OrientationMode::Sobol && mode!=OrientationMode::SobolSeed && mode!=OrientationMode::SO3Rule && !args.IsCatched("fullauto")))
            Fail("--haar-alpha requires PO Sobol or seeded Sobol.",
                 "use --method po --sobol-seed N SEED, or remove --haar-alpha.");
        if (args.IsCatched("multigrid") || args.IsCatched("multikeq") || args.IsCatched("multikeq_list")
            || args.IsCatched("auto_phi") || args.IsCatched("adaptive_phi") || args.IsCatched("auto_tgrid")
            || args.IsCatched("adaptive_reflections"))
            Fail("--haar-alpha requires a single size and fixed scattering/reflection grids.",
                 "remove multi-size/adaptive/mirror-gamma modifiers or run this size independently.");
    }
    if(args.IsCatched("analytic_mean_threads")&&IntValue(args,"analytic_mean_threads")<1)
        Fail("--analytic-mean-threads must be positive.","use a positive CPU thread count.");
    if ((args.IsCatched("analytic_shadow_control") || args.IsCatched("analytic_facet_samples") || args.IsCatched("analytic_mean_cache") || args.IsCatched("analytic_mean_threads") || args.IsCatched("analytic_mean_reference") || args.IsCatched("analytic_azimuth_gaussian") || args.IsCatched("analytic_control_weights"))
        && !args.IsCatched("analytic_facet_average") && !args.IsCatched("fullauto"))
        Fail("analytic facet controls/output require --analytic-facet-average.",
             "add --analytic-facet-average or remove its modifiers.");
    if (args.IsCatched("analytic_facet_average"))
    {
        const bool fullQuaternion=mode==OrientationMode::SO3FullQuaternion || mode==OrientationMode::SO3Rule;
        const bool haarSobol=(mode==OrientationMode::Sobol || mode==OrientationMode::SobolSeed)
            && args.IsCatched("haar_alpha");
        if (config.method!=RunMethod::PhysicalOptics || (!fullQuaternion && !haarSobol && !args.IsCatched("fullauto")))
            Fail("--analytic-facet-average requires PO full Haar orientations.",
                 "use --sobol-seed N SEED --haar-alpha, or --so3-full-quaternion N.");
        if (config.refractiveReal<1.0)
            Fail("--analytic-facet-average requires refractive REAL>=1.",
                 "use --refractive-index REAL IMAG with REAL>=1, or remove the flag.");
        if (args.IsCatched("multigrid") || args.IsCatched("multikeq")
            || args.IsCatched("multikeq_list") || args.IsCatched("auto_phi") || args.IsCatched("adaptive_phi")
            || args.IsCatched("auto_tgrid") || args.IsCatched("adaptive_reflections")
            || (args.IsCatched("mirror_gamma") && !haarSobol && !args.IsCatched("fullauto")))
            Fail("--analytic-facet-average requires one size and fixed grids.",
                 "remove multi-size/adaptive/mirror-gamma modifiers.");
        if (args.IsCatched("analytic_shadow_control"))
        {
            const std::string value=args.GetStringValue("analytic_shadow_control",0);
            if (value!="facets" && value!="circular" && value!="off")
                Fail("unknown --analytic-shadow-control model: "+value+".",
                     "choose facets, circular, or off.");
        }
    }
    if(args.IsCatched("orientation_pipeline") || args.IsCatched("profile_phases"))
    {
        const bool weighted=mode==OrientationMode::Sobol || mode==OrientationMode::SobolSeed
            || mode==OrientationMode::SO3FullQuaternion || mode==OrientationMode::SO3Rule || mode==OrientationMode::Hammersley
            || mode==OrientationMode::Lattice || mode==OrientationMode::LatticeGenerator
            || mode==OrientationMode::EulerQuadrature || args.IsCatched("fullauto");
        if(config.method!=RunMethod::PhysicalOptics || !weighted)
            Fail("orientation pipeline/profiling requires fixed weighted PO orientations.",
                 "use --sobol-seed N SEED or a fixed weighted orientation rule.");
        if(args.IsCatched("orientation_pipeline") && !config.useGpu)
            Fail("--orientation-pipeline requires CUDA.","use --backend cuda or remove the flag.");
        if(args.IsCatched("orientation_pipeline") && (args.IsCatched("analytic_facet_samples") || args.IsCatched("analytic_backscatter")))
            Fail("--orientation-pipeline cannot combine with per-orientation diagnostics.",
                 "remove --analytic-facet-samples/--analytic-backscatter or disable the pipeline.");
        if(args.IsCatched("multigrid") || args.IsCatched("multikeq") || args.IsCatched("multikeq_list")
            || args.IsCatched("auto_phi") || args.IsCatched("adaptive_phi") || args.IsCatched("auto_tgrid")
            || args.IsCatched("adaptive_reflections"))
            Fail("weighted orientation pipeline/profiling requires one size and fixed grids.",
                 "remove adaptive and multi-size modifiers.");
    }
    if (args.IsCatched("analytic_return_order"))
    {
        if (!args.IsCatched("analytic_backscatter"))
            Fail("--analytic-return-order requires --analytic-backscatter.",
                 "add --analytic-backscatter or remove --analytic-return-order.");
        const int order=IntValue(args,"analytic_return_order",0);
        if (order<1 || order>8)
            Fail("--analytic-return-order must be in [1, 8].",
                 "use a value from 1 to 8.");
        if (2*order+1>config.maxReflections)
            Fail("--analytic-return-order reaches paths beyond --max-reflections.",
                 "use --max-reflections >= 2*K+1, or reduce --analytic-return-order K.");
    }
    if (args.IsCatched("analytic_backscatter"))
    {
        const bool supported = mode == OrientationMode::Sobol
            || mode == OrientationMode::SobolSeed || mode == OrientationMode::Hammersley
            || mode == OrientationMode::Lattice || mode == OrientationMode::LatticeGenerator
            || mode == OrientationMode::EulerQuadrature;
        if (config.method != RunMethod::PhysicalOptics || !supported)
            Fail("--analytic-backscatter requires PO Sobol, Hammersley, lattice, or Euler quadrature.",
                 "use --method po --sobol-seed N SEED, or remove --analytic-backscatter.");
        if (config.refractiveImag != 0.0 || config.refractiveReal <= 1.0 || args.IsCatched("abs"))
            Fail("--analytic-backscatter currently requires nonabsorbing real refractive index > 1.",
                 "use --refractive-index REAL 0 with REAL > 1, without --absorption, or remove the flag.");
        if (args.IsCatched("incoh"))
            Fail("--analytic-backscatter requires coherent beam accumulation.",
                 "remove --incoherent or remove --analytic-backscatter.");
        if (args.IsCatched("multigrid") || args.IsCatched("multikeq") || args.IsCatched("multikeq_list")
            || args.IsCatched("adaptive_phi") || args.IsCatched("auto_phi")
            || args.IsCatched("auto_tgrid") || args.IsCatched("adaptive_reflections")
            || args.IsCatched("mirror_gamma"))
            Fail("--analytic-backscatter requires a single size and a fixed scattering/reflection grid without mirror-gamma.",
                 "run each size separately with --max-reflections and --scattering-grid, or remove the flag.");
    }
    if (args.IsCatched("deduplicate_orientations")
        && (config.method != RunMethod::PhysicalOptics
            || mode != OrientationMode::File || config.useGpu))
        Fail("--deduplicate-orientations requires CPU PO --orientation-file.",
             "use --method po --backend cpu --orientation-file FILE, or remove --deduplicate-orientations.");
    if (args.IsCatched("parallel_trace")
        && (config.method != RunMethod::PhysicalOptics
            || mode != OrientationMode::File || config.useGpu))
        Fail("--parallel-trace requires CPU PO --orientation-file.",
             "use --method po --backend cpu --orientation-file FILE, or remove --parallel-trace.");
    if (HasAnyDiffractionScattering(args))
    {
        if (config.method != RunMethod::PhysicalOptics
            || (mode != OrientationMode::DiffractionGrid
                && mode != OrientationMode::SO3Quaternion))
            Fail("diffraction-based scattering sampling is currently implemented for PO diffraction-grid and symmetry-reduced SO(3) paths.",
                 "use PO with --diffraction-sampling Q, or use --so3-quaternion N with --scattering-diffraction-sampling Q.");
        if (args.IsCatched("nphi"))
            Fail("--phi-points conflicts with the phi count computed by diffraction sampling.",
                 "remove --phi-points, or replace diffraction sampling with an explicit --scattering-grid.");
    }
    if (args.IsCatched("latitude_phi_grid"))
    {
        if (config.method != RunMethod::PhysicalOptics
            || (mode != OrientationMode::DiffractionGrid
                && mode != OrientationMode::SO3Quaternion))
            Fail("--latitude-phi-grid is currently implemented for PO diffraction-grid and symmetry-reduced SO(3) paths.",
                 "use PO with --diffraction-sampling Q, or use --so3-quaternion N with a scattering grid.");
        if (args.IsCatched("multigrid") || args.IsCatched("multikeq")
            || args.IsCatched("multikeq_list"))
            Fail("--latitude-phi-grid is not yet implemented for a shared multi-size trace.",
                 "run each size separately so every size gets its own diffraction-limit grid.");
    }
    const bool usesAdaptiveSettings = UsesAdaptiveOrientationSearch(mode)
        || args.IsCatched("auto_tgrid")
        || args.IsCatched("auto_phi")
        || args.IsCatched("adaptive_phi")
        || args.IsCatched("adaptive_reflections");
    if (args.IsCatched("adaptive_config") && !usesAdaptiveSettings)
        Fail("--adaptive-config does not affect the selected orientation mode.",
             "select an adaptive mode or add an individual adaptive theta, alpha, or reflection search.");
    if (args.IsCatched("maxorient") && !UsesAdaptiveOrientationSearch(mode))
        Fail("--max-orientations is only used by adaptive orientation modes.",
             "select --adaptive-orientations, --auto, --autofull, or --diffraction-autofull, or remove the limit.");
    const bool thetaSearch = args.IsCatched("fullauto") || args.IsCatched("auto_tgrid")
        || (UsesUnifiedThetaSearch(mode)
            && config.thetaGrid == ThetaGridMode::Default);
    const bool phiSearch = args.IsCatched("fullauto") || args.IsCatched("auto_phi")
        || args.IsCatched("adaptive_phi")
        || (UsesUnifiedPhiSearch(mode) && !args.IsCatched("nphi"));
    const bool eulerSearch = UsesAdaptiveEulerSearch(mode);
    const bool stablePassSearch = UsesAdaptiveOrientationSearch(mode)
        || args.IsCatched("auto_phi")
        || args.IsCatched("adaptive_phi")
        || args.IsCatched("adaptive_reflections");
    if (args.IsCatched("max_theta_points") && !thetaSearch)
        Fail("--max-theta-points was provided without an adaptive theta search.",
             "add --auto-theta-grid EPS/use a unified auto mode without an explicit theta grid, or remove this limit.");
    if (args.IsCatched("max_phi_points") && !phiSearch)
        Fail("--max-phi-points was provided without an adaptive phi search.",
             "add --adaptive-phi EPS/use a unified auto mode, or remove this limit.");
    if (args.IsCatched("max_beta_points") && !eulerSearch)
        Fail("--max-beta-points is only used by adaptive Euler searches.",
             "select --adaptive-euler-grid or --diffraction-autofull, or remove this limit.");
    if (args.IsCatched("max_gamma_points") && !eulerSearch)
        Fail("--max-gamma-points is only used by adaptive Euler searches.",
             "select --adaptive-euler-grid or --diffraction-autofull, or remove this limit.");
    if (args.IsCatched("convergence_passes") && !stablePassSearch)
        Fail("--convergence-passes was provided without a search that uses pass streaks.",
             "select an adaptive orientation/phi/reflection/Euler mode, or remove this setting.");
    if ((args.IsCatched("owen_avg") || args.IsCatched("owen_seeds"))
        && !UsesAutoFull(mode))
        Fail("Owen final-seed averaging is only used by autofull modes.",
             "select --autofull or --diffraction-autofull, or remove --owen-average/--owen-seeds.");
    if (args.IsCatched("owen_avg") && args.IsCatched("owen_seeds"))
        Fail("--owen-average and --owen-seeds define the same final averaging set.",
             "keep the generated seed count or the explicit seed list, not both.");
    if (args.IsCatched("ring_points"))
    {
        if (HasCanonicalDiffractionOrientation(args))
            Fail("--ring-points is a legacy setting and does not affect the new diffraction-sampling grid.",
                 "remove --ring-points; set the required density directly with --diffraction-sampling Q or --orientation-diffraction-sampling Q.");
        const bool used = mode == OrientationMode::DiffractionGrid
            || UsesAdaptiveOrientationSearch(mode)
            || (mode == OrientationMode::EulerGrid && args.IsCatched("auto_tgrid"));
        if (!used)
            Fail("--ring-points does not affect the selected orientation mode.",
                 "remove it or use --diffraction-grid/an adaptive orientation mode.");
    }
    if (args.IsCatched("pole"))
    {
        const bool supported = mode == OrientationMode::DiffractionGrid
            || mode == OrientationMode::EulerGrid
            || mode == OrientationMode::DiffractionAutoFull;
        if (!supported)
            Fail("--pole does not apply to the selected orientation mode.",
                 "remove it or use --diffraction-grid, --euler-grid, or --diffraction-autofull.");
    }
    if (args.IsCatched("haar_mirror_audit"))
    {
        if ((config.method==RunMethod::PhysicalOptics && !args.IsCatched("haar_alpha"))
            || (mode!=OrientationMode::Sobol && mode!=OrientationMode::SobolSeed))
            Fail("--haar-mirror-audit requires seeded Sobol (and --haar-alpha for PO).",
                 "select --sobol-seed N SEED; add --haar-alpha only for PO.");
        if (args.IsCatched("mirror_gamma"))
            Fail("--haar-mirror-audit cannot be combined with --mirror-gamma.",
                 "compare two separate runs with the same base count and seed.");
        int count=IntValue(args,args.IsCatched("sobol_seed")?"sobol_seed":"sobol",0);
        if (count>std::numeric_limits<int>::max()/2)
            Fail("--haar-mirror-audit doubles the count beyond signed32bit.","reduce N.");
    }
    if (args.IsCatched("fullauto_symmetry_checks"))
    {
        const std::string value=args.GetStringValue("fullauto_symmetry_checks");
        if (value!="on" && value!="off" && value!="audit")
            Fail("--fullauto-symmetry-checks expects on, off or audit.","choose on, off or audit.");
        if (!args.IsCatched("fullauto") || config.method!=RunMethod::PhysicalOptics
            || (value=="off" && !args.IsCatched("sym")))
            Fail("--fullauto-symmetry-checks requires PO fullauto; off also requires explicit --symmetry.",
                 "specify known rotational factors with --symmetry BETA GAMMA.");
    }
    if (args.IsCatched("fullauto_mirror"))
    {
        const std::string value=args.GetStringValue("fullauto_mirror");
        if (value!="auto" && value!="on" && value!="off")
            Fail("--fullauto-mirror expects auto, on or off.","choose auto, on or off.");
        if (value=="off" && args.IsCatched("mirror_gamma"))
            Fail("--fullauto-mirror off conflicts with --mirror-gamma.","remove one of the conflicting options.");
    }
    if (config.method==RunMethod::GeometricalOptics) {
        const bool seeded=mode==OrientationMode::Sobol||mode==OrientationMode::SobolSeed;
        const bool required=args.IsCatched("haar_mirror_audit")
            || (args.IsCatched("mirror_gamma")&&(seeded||args.IsCatched("fullauto")))
            || (args.IsCatched("fullauto_mirror")&&args.GetStringValue("fullauto_mirror")=="on");
        if (required&&!SupportsGOMirror(args))
            Fail("GO mirror reconstruction requires nonabsorbing built-in particle 1 or 10 and a supported symmetry domain.",
                 "use imaginary index zero, beta factor 1 or 2 and gamma factor 1, 2, 3 or 6; otherwise use fullauto-mirror off.");
        if (seeded&&args.IsCatched("mirror_gamma")&&args.IsCatched("tr"))
            Fail("GO mirror reconstruction does not support selected ray tracks.","use the total Mueller matrix.");
    }
    if(args.IsCatched("fullauto_work_queue")&&args.GetStringValue("fullauto_work_queue")=="on"&&args.IsCatched("fullauto_angular_cache")&&args.GetStringValue("fullauto_angular_cache")=="off")
        Fail("--fullauto-work-queue on requires --fullauto-angular-cache on.","enable the angular cache or disable the work queue.");
    if(args.IsCatched("trace_cache_mb"))RequireNonnegativeInt(args,"trace_cache_mb");
    if(args.IsCatched("po_prepare_threads")){RequirePositiveInt(args,"po_prepare_threads");if(config.method!=RunMethod::PhysicalOptics)Fail("--po-prepare-threads requires PO.","select --method po or remove the PO preparation override.");}
    if(args.IsCatched("fullauto_trace")&&args.IsCatched("po_trace_backend")&&args.GetStringValue("fullauto_trace")!="auto"&&args.GetStringValue("fullauto_trace")!=args.GetStringValue("po_trace_backend"))
        Fail("conflicting explicit PO tracing backends.","use one backend choice or matching values.");
    if(args.IsCatched("fullauto_workers")) {
        const auto value=args.GetStringValue("fullauto_workers");
        if(value!="auto"&&value!="persistent"&&value!="process")Fail("--fullauto-workers expects auto, persistent or process.","choose a supported worker lifetime.");
    }
    for(const char* key:{"fullauto_trace","po_trace_backend"})if(args.IsCatched(key)){
        const auto value=args.GetStringValue(key);
        if(value!="cpu"&&value!="resident"&&value!="hybrid"&&value!="packet-hybrid"&&!(std::string(key)=="fullauto_trace"&&value=="auto"))
            Fail("invalid PO trace backend.","choose cpu, resident, hybrid, packet-hybrid, or auto for fullauto.");
        if((value=="resident"||value=="hybrid"||value=="packet-hybrid")&&(!config.useGpu||config.method!=RunMethod::PhysicalOptics))
            Fail("resident/hybrid PO tracing requires --method po --backend cuda.","select cpu tracing for this backend/method.");
    }
    if(args.IsCatched("fullauto_work_queue")){
        const std::string value=args.GetStringValue("fullauto_work_queue");
        if(value!="auto"&&value!="on"&&value!="off")Fail("--fullauto-work-queue must be auto, on or off.","choose auto, on or off.");
    }
    if(args.IsCatched("fullauto_incremental")){
        const std::string value=args.GetStringValue("fullauto_incremental");
        if(value!="on"&&value!="off")Fail("--fullauto-incremental must be on or off.","choose on or off.");
    }
    if(args.IsCatched("fullauto_orientation_block")){
        RequirePositiveInt(args,"fullauto_orientation_block");
        RequirePowerOfTwo(args,"fullauto_orientation_block");
    }
    if(args.IsCatched("fullauto_hollow_rule")){
        const std::string rule=args.GetStringValue("fullauto_hollow_rule");
        if(!args.IsCatched("fullauto_hollow")||(rule!="auto" && rule!="sobol" && rule!="lattice"))
            Fail("--fullauto-hollow-rule requires --fullauto-hollow and auto, sobol or lattice.",
                 "use --fullauto-hollow for automatic selection.");
    }
    if(args.IsCatched("fullauto_hollow")){
        if(!args.IsCatched("fullauto") || !config.useGpu || config.useFft
           || config.method!=RunMethod::PhysicalOptics || args.IsCatched("incoh")
           || !args.IsCatched("p") || args.GetIntValue("p",0)!=10
           || !args.IsCatched("n") || args.GetIntValue("n")<8
           || (args.IsCatched("fullauto_symmetry_checks") && args.GetStringValue("fullauto_symmetry_checks")=="off")
           || (args.IsCatched("fullauto_mirror") && args.GetStringValue("fullauto_mirror")=="off")
           || (args.IsCatched("fullauto_rotation") && args.GetStringValue("fullauto_rotation")=="off"))
            Fail("--fullauto-hollow requires coherent CUDA PO fullauto on type 10 with --max-reflections 8 to 30.",
                 "use direct diffraction and enable the verified rotation and mirror sectors.");
    }
    if(args.IsCatched("prism_pair_control")){
        const int bins=IntValue(args,"prism_pair_control");
        if(bins<8 || bins>512 || !args.IsCatched("prism_azimuth"))
            Fail("--pair-control needs --prism-azimuth and 8 to 512 cells.",
                 "try --prism-azimuth --pair-control 64.");
        if(!(config.refractiveReal>1. && config.refractiveReal<=4.))
            Fail("The prism pair pilot requires 1 < Re(m) <= 4.", "omit --pair-control for this index.");
        if(args.IsCatched("p") && args.GetIntValue("p",0)==1){
            const double aspect=args.GetDoubleValue("p",2)/args.GetDoubleValue("p",1);
            if(!(aspect>=.05 && aspect<=4.))
                Fail("The prism pair pilot requires 0.05 <= D/H <= 4.", "omit --pair-control for this aspect ratio.");
        }
    }
    if(args.IsCatched("prism_azimuth")){
        for(const char* key:{"po_trace_backend","fullauto_trace"})
            if(args.IsCatched(key) && args.GetStringValue(key)!="cpu" && args.GetStringValue(key)!="auto")
                Fail("--prism-azimuth requires host beam preparation.","use --fullauto-trace-backend cpu.");
        if(args.IsCatched("noshadow_output") || args.IsCatched("gpu_trace"))
            Fail("--prism-azimuth requires ordinary coherent output and host beam preparation.",
                 "remove --no-shadow-output and --gpu-trace-prefilter.");
    }
    if(args.IsCatched("prism_backscatter") || args.IsCatched("prism_azimuth")){
        if(config.method!=RunMethod::PhysicalOptics || args.IsCatched("incoh") ||
           !args.IsCatched("p") || args.GetIntValue("p",0)!=1 ||
           (!args.IsCatched("fullauto") && (!args.IsCatched("sobol_seed") || !args.IsCatched("haar_alpha"))))
            Fail("Prism importance sampling requires coherent PO for particle 1.",
                 "use --fullauto or --sobol-seed N SEED --haar-alpha for a solid hexagonal column.");
        if(args.IsCatched("extinction_only") || args.IsCatched("multigrid") ||
           args.IsCatched("multikeq") || args.IsCatched("multikeq_list"))
            Fail("Prism importance sampling needs a single size and an angular output grid.",
                 "submit a separate coherent PO request per size.");
        if(args.IsCatched("analytic_facet_samples") || args.IsCatched("analytic_backscatter") ||
           args.IsCatched("analytic_azimuth_gaussian") || args.IsCatched("phi_fourier") ||
           args.IsCatched("phi_bandlimit") || config.useFft)
            Fail("Prism importance sampling requires a direct scattering grid without individual sample diagnostics.",
                 "remove FFT, Fourier and per-sample diagnostic options.");
        if(args.IsCatched("sym")){
            const int b=args.GetIntValue("sym",0),g=args.GetIntValue("sym",1);
            if((b!=1 && b!=2) || g<=0 || 6%g)
                Fail("Prism importance sampling requires whole body symmetry sectors.",
                     "use --symmetry 2 6 or omit the symmetry override.");
        }
    }
    if(args.IsCatched("haar_focus")){
        if(!args.IsCatched("sobol_seed") || !args.IsCatched("haar_alpha")
           || config.method!=RunMethod::PhysicalOptics || args.IsCatched("incoh")
           || !args.IsCatched("p") || args.GetIntValue("p",0)!=10)
            Fail("--haar-focus requires seeded coherent Haar PO for particle 10.",
                 "use --fullauto-hollow to fit a proposal.");
        try{(void)HollowHaar::Proposal::decode(args.GetStringValue("haar_focus"));}
        catch(const std::invalid_argument& e){
            Fail(e.what(),"use the complete nine-field worker recipe from --fullauto-hollow.");
        }
    }
    for(const char* key:{"fullauto_resources","fullauto_rotation","fullauto_cutoffs"})if(args.IsCatched(key)){
        const std::string value=args.GetStringValue(key);
        const bool fastCutoff=std::string(key)=="fullauto_cutoffs"&&(value=="fast"||value=="staged"||value=="staged-trace")&&config.method==RunMethod::PhysicalOptics;
        if(value!="auto"&&value!="off"&&!fastCutoff)Fail(std::string("--")+key+" has an invalid policy.","choose auto/off; PO fullauto-cutoffs also accepts fast, staged, or staged-trace.");
    }
    if(args.IsCatched("fullauto_short_packets")){
        const std::string value=args.GetStringValue("fullauto_short_packets");
        if(!args.IsCatched("fullauto")||(value!="auto"&&value!="off"))Fail("invalid --fullauto-short-packets policy.","select fullauto with auto or off.");
    }
    if(args.IsCatched("fullauto_audit_angular")){
        const std::string value=args.GetStringValue("fullauto_audit_angular");
        if(!args.IsCatched("fullauto")||config.method!=RunMethod::PhysicalOptics||(value!="auto"&&value!="on"&&value!="off"))
            Fail("--fullauto-audit-angular requires PO fullauto and auto, on or off.","select a supported audit policy.");
    }
    if(args.IsCatched("fullauto_gpu_workers")){
        const int workers=IntValue(args,"fullauto_gpu_workers");
        if(!args.IsCatched("fullauto")||!config.useGpu||config.method!=RunMethod::PhysicalOptics)
            Fail("--fullauto-gpu-workers requires CUDA PO fullauto.","select --method po --backend cuda --fullauto EPS.");
        if(workers!=1&&workers!=2&&workers!=4)
            Fail("fullauto GPU workers must be 1, 2 or 4.","choose a supported worker count.");
        if(args.IsCatched("fullauto_dispatch_gpus")||args.IsCatched("fullauto_resume_compatible"))
            Fail("GPU workers conflict with compatible dispatch overrides.","use one worker placement policy, including when workers=1.");
        if(workers>1){
            if(!args.IsCatched("fullauto_dispatch_threads"))
                Fail("GPU workers require explicit dispatch threads.","set --fullauto-dispatch-threads per worker.");
            if(args.IsCatched("fullauto_dispatch_gpus")||args.IsCatched("fullauto_resume_compatible")||
               (args.IsCatched("fullauto_gpus")&&args.GetStringValue("fullauto_gpus")=="auto"))
                Fail("GPU workers require fixed GPU selection without compatible dispatch overrides.","use compatible dispatch separately, or keep the original worker placement.");
        }
    }
    if(args.IsCatched("fullauto_extend_rounds")||args.IsCatched("fullauto_check_resume")){
        if(!args.IsCatched("fullauto")||!args.IsCatched("checkpoint")||config.method!=RunMethod::PhysicalOptics||
           args.IsCatched("fullauto_refine_window")||!args.IsCatched("o"))
            Fail("Round extension and resume checks require an existing PO memory checkpoint.",
                 "Pass --fullauto, --checkpoint and the original --output without a refinement window.");
        if(args.IsCatched("fullauto_check_resume")&&args.IsCatched("fullauto_relocate")&&args.GetStringValue("fullauto_relocate")=="check")
            Fail("Choose one verification mode.","Use --fullauto-relocate check for full checkpoint validation.");
    }
    if(args.IsCatched("fullauto_relocate")){
        const auto mode=args.GetStringValue("fullauto_relocate");
        if((mode!="check"&&mode!="run")||!args.IsCatched("fullauto")||!args.IsCatched("fullauto_resume_compatible")
            ||!args.IsCatched("fullauto_dispatch_gpus")||!args.IsCatched("fullauto_dispatch_threads")||!args.IsCatched("checkpoint"))
            Fail("Invalid certified relocation.","Use check or run with compatible fullauto, checkpoint and explicit dispatch resources.");
    }
    if(args.IsCatched("fullauto_dispatch_host_mib")){
        const int mb=IntValue(args,"fullauto_dispatch_host_mib");
        if(mb<64||mb>1048576)
            Fail("Invalid FullAuto worker RAM allowance.","Choose an integer from 64 to 1048576 MiB.");
        if(!args.IsCatched("fullauto")||!config.useGpu||config.method!=RunMethod::PhysicalOptics||
           !args.IsCatched("fullauto_resume_compatible")||!args.IsCatched("fullauto_dispatch_threads")||
           !args.IsCatched("fullauto_dispatch_gpus")||args.GetStringValue("fullauto_dispatch_gpus").find(',')!=std::string::npos)
            Fail("--fullauto-dispatch-host-mib requires a compatible CUDA PO resume.",
                 "Specify a single GPU with --fullauto-dispatch-gpus and set --fullauto-dispatch-threads.");
    }
    if(args.IsCatched("fullauto_dispatch_threads")){
        RequirePositiveInt(args,"fullauto_dispatch_threads");
        if(!args.IsCatched("fullauto")||!config.useGpu||config.method!=RunMethod::PhysicalOptics)
            Fail("--fullauto-dispatch-threads requires CUDA PO fullauto.","select --method po --backend cuda --fullauto EPS.");
        if(!args.IsCatched("fullauto_resume_compatible")&&
           (args.IsCatched("threads")||args.IsCatched("po_prepare_threads")||args.IsCatched("analytic_mean_threads")))
            Fail("dispatch threads conflict with explicit thread flags.","choose one CPU resource policy.");
    }
    for(const char* gpuKey:{"fullauto_gpus","fullauto_dispatch_gpus"})if(args.IsCatched(gpuKey)){
        const std::string value=args.GetStringValue(gpuKey);
        if(std::string(gpuKey)=="fullauto_dispatch_gpus"&&!args.IsCatched("fullauto_resume_compatible"))
            Fail("--fullauto-dispatch-gpus requires compatible resume.","use it only to relocate an existing CUDA checkpoint.");
        if(!config.useGpu)Fail("--fullauto-gpus requires CUDA.","select --backend cuda or remove the GPU list.");
        if(value!="auto"||std::string(gpuKey)=="fullauto_dispatch_gpus"){
            const bool dispatch=std::string(gpuKey)=="fullauto_dispatch_gpus";
            std::istringstream list(value);std::string token;std::map<int,int> seen;size_t slots=0;
            if(value.empty()||value.back()==',')Fail("invalid GPU list.","use comma-separated nonnegative indices.");
            while(std::getline(list,token,',')){char* end=nullptr;long id=std::strtol(token.c_str(),&end,10);
                if(token.empty()||end!=token.c_str()+token.size()||id<0||id>2147483646)
                    Fail("invalid GPU index.","use nonnegative integer indices.");
                ++slots;const int copies=++seen[int(id)];
                if(copies>(dispatch?4:1))Fail("too many worker slots on one GPU.","use distinct --fullauto-gpus indices; compatible dispatch allows at most four copies.");
                if(dispatch&&copies==2&&!args.IsCatched("fullauto_dispatch_threads"))
                    Fail("shared GPU dispatch needs a bounded CPU pool.","set --fullauto-dispatch-threads per worker.");
            }
            if(dispatch&&slots>8)Fail("too many dispatch slots.","use at most eight worker slots.");
        }
    }
    if(args.IsCatched("verified_rotation")||args.IsCatched("haar_rotation_audit")){
        if(config.method!=RunMethod::PhysicalOptics||!args.IsCatched("sobol_seed")||!args.IsCatched("haar_alpha"))
            Fail("rotation verification requires PO seeded Haar Sobol.","use --sobol-seed N SEED --haar-alpha.");
        if(args.IsCatched("verified_rotation")&&args.IsCatched("sym"))
            Fail("verified rotation conflicts with an explicit symmetry override.","keep one symmetry selection.");
        if(args.IsCatched("haar_rotation_audit")){
            const std::string axis=args.GetStringValue("haar_rotation_audit");
            if(axis!="beta"&&axis!="gamma"&&axis!="beta-partner"&&axis!="gamma-partner")
                Fail("rotation audit expects a supported axis.","choose beta, gamma, beta-partner or gamma-partner.");
            if(args.IsCatched("mirror_gamma")||args.IsCatched("haar_mirror_audit")||IntValue(args,"sobol_seed")>2147483647/2)
                Fail("rotation audit requires an undoubled non-mirror sample.","remove mirror options and reduce N.");
        }
    }
    for(const char* key:{"fullauto_local","fullauto_ratios","fullauto_phi_recheck","fullauto_polar_controls","fullauto_final_audit","fullauto_final_checks","fullauto_physics_audit","fullauto_depth_share"})if(args.IsCatched(key)){
        const std::string value=args.GetStringValue(key);
        if(value!="on"&&value!="off"&&!(std::string(key)=="fullauto_local"&&value=="auto"))Fail(std::string("--")+key+" expects on or off (local orientations also accept auto).","choose a supported mode.");
        if(!args.IsCatched("fullauto"))Fail(std::string("--")+key+" requires --fullauto.","select --fullauto EPS or remove the modifier.");
    }
    if(args.IsCatched("go_fullauto_worker")&&(config.method!=RunMethod::GeometricalOptics||mode!=OrientationMode::SobolSeed||args.IsCatched("fullauto")))
        Fail("--go-fullauto-worker is a seeded GO worker option.","use only a GO controller worker recipe.");
    if(args.IsCatched("orientation_prefix_output")){
        if(mode!=OrientationMode::SobolSeed||!args.IsCatched("haar_alpha")||
           config.method!=RunMethod::PhysicalOptics||args.IsCatched("fullauto"))
            Fail("--orientation-prefix-output requires a native PO seeded Haar Sobol worker.","use --sobol-seed N SEED --haar-alpha.");
        config.orientationPrefixCounts=OrientationPrefixCounts(args.GetStringValue("orientation_prefix_output"),IntValue(args,"sobol_seed"));
        if(config.orientationPrefixCounts.size()>1&&(args.IsCatched("paired_depth")||args.IsCatched("incoh")||
           (args.IsCatched("analytic_facet_average")&&!args.IsCatched("haar_focus")&&!args.IsCatched("prism_backscatter")&&!args.IsCatched("prism_azimuth"))))
            Fail("Multiple prefixes require coherent PO without paired depth. Multiple facet controls require a hollow or solid prism proposal.","request a single prefix for this worker mode.");
    }
    if(args.IsCatched("phi_subrules")){
        // Only the plain write path of TraceWeightedOrientations splits its
        // azimuth cells. Every other output path refuses the option.
        if(mode!=OrientationMode::SobolSeed||!args.IsCatched("haar_alpha")||
           config.method!=RunMethod::PhysicalOptics||args.IsCatched("fullauto")||!args.IsCatched("nphi"))
            Fail("--phi-subrules requires a native PO seeded Haar Sobol worker with explicit --phi-points.",
                 "use --sobol-seed N SEED --haar-alpha --phi-points P.");
        for(const char* key:{"paired_depth","orientation_prefix_output","analytic_backscatter","analytic_facet_samples",
                             "analytic_azimuth_gaussian","noshadow_output","fft","fft_factor","fft_tolerance",
                             "haar_mirror_audit","haar_rotation_audit","auto_tgrid","multigrid"})
            if(args.IsCatched(key))
                Fail("--phi-subrules cannot be combined with "+CliCanonicalFlag(key)+".",
                     "run that request without --phi-subrules.");
        try{config.phiSubrules=PhiSubrules(args.GetStringValue("phi_subrules"),IntValue(args,"nphi"));}
        catch(const std::invalid_argument& error){Fail(error.what(),"list increasing counts N with --phi-points/N a power of two.");}
    }
    if(args.IsCatched("paired_depth")){
        RequirePositiveInt(args,"paired_depth");
        if(args.IsCatched("p") && IntValue(args,"p",0)==10 && args.IsCatched("gpu_trace"))
            Fail("Hollow paired depths require depth-first CPU clipping.",
                 "remove --gpu-trace-prefilter. CUDA diffraction remains available.");
        if(!args.IsCatched("sobol_seed")||!args.IsCatched("haar_alpha")||config.method!=RunMethod::PhysicalOptics||IntValue(args,"paired_depth")>=config.maxReflections)
            Fail("--paired-depth requires PO seeded Haar Sobol and LOWER < --max-reflections.","set a smaller positive LOWER or remove the modifier.");
    }
    if (args.IsCatched("fullauto_angular_cache"))
    {
        const std::string value=args.GetStringValue("fullauto_angular_cache");
        if(value!="on"&&value!="off")
            Fail("--fullauto-angular-cache expects on or off.","choose on or off.");
    }
    if(args.IsCatched("fullauto_theta_range"))
    {
        double lo=args.GetDoubleValue("fullauto_theta_range",0),hi=args.GetDoubleValue("fullauto_theta_range",1);
        if(!(lo>=0&&hi<=180&&hi>lo))Fail("--fullauto-theta-range requires 0<=TH1<TH2<=180.","choose an increasing physical angular range.");
        if(args.IsCatched("grid")||args.IsCatched("tgrid"))Fail("--fullauto-theta-range conflicts with an explicit theta grid.","use the automatic range or an explicit grid.");
    }
    if(args.IsCatched("fullauto_controls"))
    {
        const std::string value=args.GetStringValue("fullauto_controls");
        if(value!="auto"&&value!="on"&&value!="off")
            Fail("--fullauto-analytic-controls expects auto, on or off.","choose auto, on or off.");
        if(value=="off"&&args.IsCatched("analytic_facet_average"))
            Fail("--fullauto-analytic-controls off conflicts with --analytic-facet-average.","remove one of the conflicting options.");
    }
    if (args.IsCatched("mirror_gamma")
        && (mode == OrientationMode::Fixed
            || mode == OrientationMode::File
            || mode == OrientationMode::SO3FullQuaternion))
        Fail("--mirror-gamma does not reduce the selected orientation mode.",
             "remove it or select a beta/gamma orientation-average mode.");
    if (args.IsCatched("so3_mirror_audit")
        && mode != OrientationMode::SO3Quaternion)
        Fail("--so3-mirror-audit applies only to --so3-quaternion.",
             "select --so3-quaternion N or remove the audit modifier.");
    if (args.IsCatched("so3_mirror_audit")
        && args.IsCatched("mirror_gamma"))
        Fail("--so3-mirror-audit explicitly traces the reflected half and cannot be combined with --mirror-gamma.",
             "compare two separate runs: full N with --so3-mirror-audit and mirror N/2 with --mirror-gamma.");
    if (args.IsCatched("sym")
        && !((config.method==RunMethod::PhysicalOptics&&SupportsSymmetryOverride(mode))
             || (config.method==RunMethod::GeometricalOptics&&(mode==OrientationMode::Sobol||mode==OrientationMode::SobolSeed||args.IsCatched("fullauto")))))
        Fail("--symmetry is not consumed by the selected orientation implementation.",
             "remove it or select a Sobol, lattice, quadrature, or adaptive PO orientation mode.");
    if (args.IsCatched("auto_tgrid") && !SupportsAdaptiveTheta(mode))
        Fail("--auto-theta-grid is not implemented for the selected orientation mode.",
             "use --scattering-grid/--theta-grid-file, or select a Sobol, Euler-grid, lattice, quadrature, or auto mode.");
    if (args.IsCatched("auto_phi") && !SupportsAutoPhi(mode))
        Fail("--auto-phi is not implemented for the selected orientation mode.",
             "set --phi-points explicitly or select a Sobol, lattice, quadrature, or auto mode.");
    if (args.IsCatched("adaptive_phi") && !SupportsAutoPhi(mode))
        Fail("--adaptive-phi is not implemented for the selected orientation mode.",
             "set --phi-points explicitly or select a Sobol, lattice, quadrature, or auto mode.");
    if (args.IsCatched("auto_phi") && args.IsCatched("adaptive_phi"))
        Fail("--auto-phi and --adaptive-phi request the same search with different tolerances.",
             "keep --adaptive-phi EPS, or keep --auto-phi to use its 0.02 default.");
    if ((args.IsCatched("auto_phi") || args.IsCatched("adaptive_phi"))
        && args.IsCatched("nphi"))
        Fail("adaptive phi search and --phi-points select phi sampling in different ways.",
             "keep exactly one of them.");
    if (args.IsCatched("adaptive_reflections")
        && !SupportsAutoPhi(mode))
        Fail("--adaptive-reflections is not implemented for the selected orientation mode.",
             "select a Sobol, lattice, quadrature, or auto mode, or set --max-reflections explicitly.");
    if ((UsesAutoFull(mode) || mode == OrientationMode::Auto)
        && (args.IsCatched("auto_tgrid")
            || args.IsCatched("auto_phi")
            || args.IsCatched("adaptive_phi")
            || args.IsCatched("adaptive_reflections")))
        Fail("--auto/--autofull already include the requested individual adaptive search.",
             "remove the redundant --auto-theta-grid/--auto-phi/--adaptive-phi/--adaptive-reflections modifier.");
    if (args.IsCatched("checkpoint") && !args.IsCatched("fullauto"))
    {
        const bool supported = mode == OrientationMode::File
            || mode == OrientationMode::DiffractionGrid
            || mode == OrientationMode::EulerGrid;
        if (config.method != RunMethod::PhysicalOptics || !supported)
            Fail("--checkpoint is not implemented for the selected orientation mode.",
                 "remove it or use PO with --orientation-file, --diffraction-grid, or --euler-grid.");
    }
    if (args.IsCatched("save_betas")
        && (config.method != RunMethod::PhysicalOptics
            || (mode != OrientationMode::EulerGrid
                && mode != OrientationMode::DiffractionGrid)))
        Fail("--save-betas is not available for the selected method/orientation mode.",
             "remove it or use PO with --diffraction-grid or --euler-grid.");
    if (args.IsCatched("coh_orient"))
        Fail("--coherent-orientations is disabled because its legacy implementation was a no-op.",
             "remove it for random-orientation ensembles; coherent accumulation across distinct particles requires their positions and relative incident phases.");
    if (args.IsCatched("chunk")
        && (config.method != RunMethod::PhysicalOptics
            || !SupportsOrientationChunk(mode)))
        Fail("--orientation-chunk is not consumed by the selected method/orientation mode.",
             "remove it or use an averaged PO regular-grid/Sobol/lattice/quadrature/adaptive mode.");
    if (args.IsCatched("filter")
        && (config.method != RunMethod::PhysicalOptics
            || mode != OrientationMode::EulerGrid))
        Fail("--backscatter-filter-deg is implemented only for the PO Euler-grid path.",
             "use --method po --euler-grid NBETA NGAMMA, or select the desired cone with --scattering-grid.");
    if (args.IsCatched("jones"))
    {
        if (config.method != RunMethod::PhysicalOptics
            || mode != OrientationMode::Fixed)
            Fail("--jones-output is implemented only for fixed-orientation PO.",
                 "use --method po --fixed-orientation BETA GAMMA, or remove Jones output.");
        if (args.IsCatched("incoh"))
            Fail("--jones-output is undefined with incoherent beam accumulation.",
                 "remove --incoherent or remove --jones-output.");
    }
    if (args.IsCatched("point"))
        Fail("--backscatter-point is no longer supported by the optimized calculation paths.",
             "use --scattering-grid 0 NPHI 1 for the exact backscatter direction, or a small cone radius for nearby angles.");
}

ThetaGridMode ValidateThetaGrid(const ArgPP &args, std::vector<std::string> &warnings)
{
    const bool canonicalDiffractionGrid = HasCanonicalDiffractionScattering(args);
    if (canonicalDiffractionGrid && args.IsCatched("diffraction_limit_grid"))
        Fail("new and legacy diffraction scattering-grid controls were provided together.",
             "keep --diffraction-sampling/--scattering-diffraction-sampling, or keep the legacy --diffraction-limit-grid, not both.");

    std::vector<std::string> selected;
    if (args.IsCatched("grid")) selected.push_back("grid");
    if (args.IsCatched("tgrid")) selected.push_back("tgrid");
    if (args.IsCatched("auto_tgrid")) selected.push_back("auto_tgrid");
    if (canonicalDiffractionGrid) selected.push_back("scattering_diffraction_sampling");
    else if (args.IsCatched("diffraction_limit_grid")) selected.push_back("diffraction_limit_grid");
    if (selected.size() > 1)
    {
        Fail("theta grid is ambiguous: " + JoinFlags(selected)
             + " were provided together.",
             "keep one theta source: --scattering-grid, --theta-grid-file, --auto-theta-grid, or diffraction sampling.");
    }

    RequirePositiveFinite(args, "diffraction_sampling");
    RequirePositiveFinite(args, "scattering_diffraction_sampling");

    if (args.IsCatched("diffraction_limit_grid"))
    {
        const double factor = DoubleValue(args, "diffraction_limit_grid", 0);
        if (!(factor > 0.0) || !std::isfinite(factor))
            Fail("--diffraction-limit-grid FACTOR must be finite and positive.",
                 "use --diffraction-limit-grid 1 for the estimate xi=0.69*lambda/lmax.");
    }

    if (args.IsCatched("grid"))
    {
        const unsigned count = args.GetArgNumber("grid");
        if (count != 3 && count != 4)
        {
            Fail("--scattering-grid expects either 3 values (R NPHI NTH) or 4 values (T1 T2 NPHI NTH); got "
                 + std::to_string(count) + ".",
                 "use, for example, --scattering-grid 0 180 600 180.");
        }
        if (count == 3)
        {
            const double radius = DoubleValue(args, "grid", 0);
            if (radius < 0.0 || radius > 180.0)
                Fail("backscatter cone radius must be in [0, 180] degrees.",
                     "correct the first --scattering-grid value.");
            RequirePositiveInt(args, "grid", 1);
            RequirePositiveInt(args, "grid", 2);
            if ((args.IsCatched("mirror_gamma") || IsFftRequested(args))
                && IntValue(args, "grid", 1) > std::numeric_limits<int>::max() - 5)
                Fail("NPHI is too large to round safely to a multiple of six.",
                     "reduce NPHI to at most "
                         + std::to_string(std::numeric_limits<int>::max() - 5) + ".");
            if ((long long)IntValue(args, "grid", 1)
                    * ((long long)IntValue(args, "grid", 2) + 1)
                > std::numeric_limits<int>::max())
                Fail("the scattering grid exceeds the supported 32-bit cell index range.",
                     "reduce NPHI or NTH so NPHI*(NTH+1) is at most "
                         + std::to_string(std::numeric_limits<int>::max()) + ".");
        }
        else
        {
            const double t1 = DoubleValue(args, "grid", 0);
            const double t2 = DoubleValue(args, "grid", 1);
            if (t1 < 0.0 || t1 > 180.0 || t2 < 0.0 || t2 > 180.0 || t1 >= t2)
                Fail("theta range must satisfy 0 <= T1 < T2 <= 180 degrees.",
                     "use distinct ordered endpoints, or use the three-value R NPHI NTH form for a backscatter cone.");
            RequirePositiveInt(args, "grid", 2);
            RequirePositiveInt(args, "grid", 3);
            if ((args.IsCatched("mirror_gamma") || IsFftRequested(args))
                && IntValue(args, "grid", 2) > std::numeric_limits<int>::max() - 5)
                Fail("NPHI is too large to round safely to a multiple of six.",
                     "reduce NPHI to at most "
                         + std::to_string(std::numeric_limits<int>::max() - 5) + ".");
            if ((long long)IntValue(args, "grid", 2)
                    * ((long long)IntValue(args, "grid", 3) + 1)
                > std::numeric_limits<int>::max())
                Fail("the scattering grid exceeds the supported 32-bit cell index range.",
                     "reduce NPHI or NTH so NPHI*(NTH+1) is at most "
                         + std::to_string(std::numeric_limits<int>::max()) + ".");
        }
        if (args.IsCatched("nphi"))
            warnings.push_back("--phi-points overrides NPHI from --scattering-grid.");
        return ThetaGridMode::Uniform;
    }
    if (args.IsCatched("tgrid"))
    {
        ValidateThetaGridFile(args);
        return ThetaGridMode::File;
    }
    if (args.IsCatched("auto_tgrid"))
    {
        RequireRelativeTolerance(args, "auto_tgrid");
        return ThetaGridMode::Adaptive;
    }
    if (canonicalDiffractionGrid || args.IsCatched("diffraction_limit_grid"))
        return ThetaGridMode::Uniform;
    return ThetaGridMode::Default;
}

void ValidateFourierAzimuth(const ArgPP &args, const RunConfig &config)
{
    if (!UsesIntegratedPhi(args)) return;
    const bool analytic=args.IsCatched("phi_fourier");
    const std::string flag=analytic?"--phi-fourier":"--phi-bandlimit";
    if (analytic && args.IsCatched("phi_bandlimit"))
        Fail("Select only one azimuth integrator.","choose --phi-fourier or --phi-bandlimit.");
    if (config.useGpu==analytic)
        Fail(flag+" requires "+(analytic?"CPU.":"CUDA."),
             analytic?"use --backend cpu.":"use --backend cuda.");
    if (config.method != RunMethod::PhysicalOptics ||
        (!args.IsCatched("fullauto") && config.orientation != OrientationMode::SO3Rule &&
         !(config.orientation == OrientationMode::SobolSeed && args.IsCatched("haar_alpha"))))
        Fail(flag+" requires weighted coherent PO.",
             "use --method po with --fullauto EPS, --so3-rule FILE or --sobol-seed N SEED --haar-alpha.");
    for (const char *name : {"incoh", "coh_orient", "legacy_sign", "karczewski",
         "analytic_facet_average", "analytic_backscatter", "noshadow_output", "paired_depth",
         "analytic_shadow_control", "analytic_mean_threads", "analytic_mean_cache", "fullauto_phi_cost",
         "phi_subrules", "max_phi_points", "fft", "fft_factor", "fft_tolerance", "auto_phi", "adaptive_phi",
         "auto_tgrid", "adaptive_reflections", "multigrid", "multikeq", "multikeq_list", "jones"})
        if (args.IsCatched(name))
            Fail(flag+" is incompatible with "+CliCanonicalFlag(name)+".",
                 "use one coherent particle size with a fixed theta grid and no control variates.");
    for (const char *name : {"fullauto_depth_share","fullauto_controls","fullauto_polar_controls",
                             "fullauto_phi_recheck"})
        if (args.IsCatched(name) && args.GetStringValue(name)=="on")
            Fail(flag+" is incompatible with "+CliCanonicalFlag(name)+" on.",
                 "omit the modifier or switch it off.");
    const int count = args.IsCatched("nphi") ? IntValue(args,"nphi") :
        (args.IsCatched("grid") ? IntValue(args,"grid",args.GetArgNumber("grid")-2) : 0);
    if (count > 1)
        Fail(flag+" writes the full azimuth integral into one phi cell.",
             "use --phi-points 1 or --scattering-grid 0 180 1 180.");
}

void ValidateSO3AzimuthIntegration(const ArgPP &args, OrientationMode mode)
{
    if (mode != OrientationMode::SO3Quaternion)
        return;

    int nPhi = 0;
    bool explicitlySet = false;
    if (args.IsCatched("nphi"))
    {
        nPhi = IntValue(args, "nphi", 0);
        explicitlySet = true;
    }
    else if (args.IsCatched("grid"))
    {
        const unsigned count = args.GetArgNumber("grid");
        nPhi = IntValue(args, "grid", count == 3 ? 1 : 2);
        explicitlySet = true;
    }

    if (explicitlySet && nPhi < 2)
        Fail("symmetry-reduced --so3-quaternion integrates Euler alpha through scattering azimuth and requires NPHI >= 2.",
             "set --phi-points 2 or larger, use an explicit scattering grid with NPHI >= 2, or use --so3-full-quaternion for direct full-SO(3) sampling.");
}

void ValidateGpuDeviceList(const ArgPP &args)
{
    if (!args.IsCatched("gpu_devices"))
        return;
    const std::string value = args.GetStringValue("gpu_devices", 0);
    std::istringstream input(value);
    std::string token;
    std::set<int> devices;
    while (std::getline(input, token, ','))
    {
        if (token.empty())
            Fail("--gpu-devices contains an empty device entry in '" + value + "'.",
                 "use a comma-separated list such as --gpu-devices 0,1,2,3.");
        char *end = nullptr;
        errno = 0;
        long device = std::strtol(token.c_str(), &end, 10);
        if (errno == ERANGE || end == token.c_str() || *end != '\0'
            || device < 0 || device > std::numeric_limits<int>::max())
        {
            Fail("--gpu-devices entry '" + token + "' is not a nonnegative CUDA device index.",
                 "use a comma-separated list such as --gpu-devices 0,1.");
        }
        if (!devices.insert((int)device).second)
            Fail("--gpu-devices repeats device " + token + ".",
                 "list each CUDA device once.");
    }
    if (devices.empty())
        Fail("--gpu-devices is empty.", "provide at least one CUDA device index, for example --gpu-devices 0.");
}

void ValidateScan(const ArgPP &args, const RunConfig &config)
{
    const int maxScanSizes = 100000;
    std::vector<std::string> scans;
    if (args.IsCatched("multigrid")) scans.push_back("multigrid");
    if (args.IsCatched("multikeq")) scans.push_back("multikeq");
    if (args.IsCatched("multikeq_list")) scans.push_back("multikeq_list");
    if (scans.size() > 1)
    {
        Fail("size scan is ambiguous: " + JoinFlags(scans) + " were provided together.",
             "keep exactly one of --dmax-grid, --k-eq-grid, or --k-eq-list.");
    }

    if (args.IsCatched("multigrid"))
    {
        RequirePositiveDouble(args, "multigrid", 0);
        RequirePositiveDouble(args, "multigrid", 1);
        RequirePositiveInt(args, "multigrid", 2);
        if (IntValue(args, "multigrid", 2) < 2)
            Fail("--dmax-grid requires at least two sizes.",
                 "use --resize-dmax-um for one size, or set N >= 2.");
        if (DoubleValue(args, "multigrid", 0) >= DoubleValue(args, "multigrid", 1))
            Fail("--dmax-grid requires DMIN < DMAX.", "use two distinct ordered endpoints.");
        if (IntValue(args, "multigrid", 2) > maxScanSizes)
            Fail("--dmax-grid requests more than " + std::to_string(maxScanSizes) + " sizes.",
                 "split the scan into smaller ranges or reduce N.");
    }
    if (args.IsCatched("multikeq"))
    {
        RequirePositiveDouble(args, "multikeq", 0);
        RequirePositiveDouble(args, "multikeq", 1);
        RequirePositiveInt(args, "multikeq", 2);
        if (IntValue(args, "multikeq", 2) < 2)
            Fail("--k-eq-grid requires at least two sizes.",
                 "use --k-eq for one size, or set N >= 2.");
        if (DoubleValue(args, "multikeq", 0) >= DoubleValue(args, "multikeq", 1))
            Fail("--k-eq-grid requires KMIN < KMAX.", "use two distinct ordered endpoints.");
        if (IntValue(args, "multikeq", 2) > maxScanSizes)
            Fail("--k-eq-grid requests more than " + std::to_string(maxScanSizes) + " sizes.",
                 "split the scan into smaller ranges or reduce N.");
    }
    ValidatePositiveListFile(args);

    const bool haveScan = !scans.empty();
    const bool parallelScan = args.IsCatched("multigrid_parallel")
        || (config.method == RunMethod::GeometricalOptics && haveScan);
    if (args.IsCatched("multigrid_parallel") && !haveScan)
        Fail("--scan-jobs requires a size scan.", "add --dmax-grid, --k-eq-grid, or --k-eq-list.");
    if (args.IsCatched("multigrid_threads") && !haveScan)
        Fail("--scan-threads requires a size scan.", "add --dmax-grid, --k-eq-grid, or --k-eq-list.");
    if (args.IsCatched("multigrid_threads") && !parallelScan)
        Fail("--scan-threads applies only to a process-parallel size scan.",
             "add --scan-jobs N, or use --threads N for a supported serial scan.");
    if (args.IsCatched("multigrid_threads") && args.IsCatched("threads"))
        Fail("--threads and --scan-threads both select child OpenMP workers.",
             "keep one thread-count option; use --scan-threads for an explicit parallel scan.");
    if (args.IsCatched("gpu_devices") && !args.IsCatched("multigrid_parallel"))
        Fail("--gpu-devices is used only by parallel size scans.", "add --scan-jobs N or remove --gpu-devices.");
    if (args.IsCatched("gpu_devices") && !config.useGpu)
        Fail("--gpu-devices requires the CUDA backend.", "select --backend cuda or remove the device list.");
    if (args.IsCatched("multikeq_shared_batches"))
    {
        if (!args.IsCatched("multikeq") && !args.IsCatched("multikeq_list"))
            Fail("--shared-k-eq-batches requires a k_eq scan.", "add --k-eq-grid or --k-eq-list.");
        if (!args.IsCatched("multigrid_parallel"))
            Fail("--shared-k-eq-batches requires --scan-jobs.", "add --scan-jobs 0 for automatic parallelism.");
        if (!config.useGpu)
            Fail("--shared-k-eq-batches requires the CUDA backend.", "select --backend cuda or remove shared batching.");
        if (!SupportsSerialKeqScan(config.orientation))
            Fail("--shared-k-eq-batches cannot execute the selected orientation mode in a batch child.",
                 "use --diffraction-grid, --euler-grid, or --diffraction-autofull, or remove --shared-k-eq-batches to run singleton scan children.");
    }
    if (args.IsCatched("multikeq_batch_ratio"))
    {
        if (!args.IsCatched("multikeq_shared_batches"))
            Fail("--k-eq-batch-ratio requires --shared-k-eq-batches.", "enable shared batching or remove the ratio.");
        if (DoubleValue(args, "multikeq_batch_ratio", 0) < 1.0)
            Fail("--k-eq-batch-ratio must be at least 1.", "use a value such as 1.05.");
    }
    RequireNonnegativeInt(args, "multigrid_parallel");
    RequirePositiveInt(args, "multigrid_threads");
    if (args.IsCatched("multigrid_threads")
        && IntValue(args, "multigrid_threads", 0) > 65536)
        Fail("--scan-threads exceeds the supported child-worker limit of 65536.",
             "use the per-child logical CPU count or a smaller value.");
    ValidateGpuDeviceList(args);

    if (haveScan && (args.IsCatched("rs") || args.IsCatched("k_eq")))
        Fail("a single-particle size override cannot be combined with a size scan.",
             "remove --resize-dmax-um/--k-eq and let the selected scan define every size.");

    if (config.method == RunMethod::PhysicalOptics && haveScan
        && !args.IsCatched("multigrid_parallel"))
    {
        if (args.IsCatched("multigrid")
            && !SupportsSerialDmaxScan(config.orientation) && !args.IsCatched("extinction_only"))
            Fail("--dmax-grid is not implemented by the selected serial PO orientation path.",
                 "add --scan-jobs N with --particle-file FILE, or use --diffraction-grid, --euler-grid, --sobol, --lattice, --euler-quadrature, or --diffraction-autofull.");
        if ((args.IsCatched("multikeq") || args.IsCatched("multikeq_list"))
            && !SupportsSerialKeqScan(config.orientation) && !args.IsCatched("extinction_only"))
            Fail("the selected serial PO orientation path does not consume a k_eq size scan.",
                 "add --scan-jobs N, or use --diffraction-grid, --euler-grid, or --diffraction-autofull.");
    }
}

} // namespace

RunConfig::RunConfig()
    : method(RunMethod::PhysicalOptics),
      backend(RunBackend::Auto),
      geometry(GeometryClassification::Auto),
      particleSource(ParticleSourceMode::Builtin),
      orientation(OrientationMode::Fixed),
      thetaGrid(ThetaGridMode::Default),
      useGpu(false),
      useFft(false),
      fftFactor(0),
      fftTolerance(0.0),
      refractiveReal(0.0),
      refractiveImag(0.0),
      wavelengthUm(0.0),
      maxReflections(6),
      threads(0),
      cutoffProfile("legacy-default")
{
}

RunConfig RunConfig::FromCommandLine(const ArgPP &args,
                                     bool gpuDefaultBuild,
                                     bool cudaCompiled)
{
    RunConfig config;

    std::vector<std::string> methodSelectors;
    if (args.IsCatched("method")) methodSelectors.push_back("method");
    if (args.IsCatched("po")) methodSelectors.push_back("po");
    if (args.IsCatched("go")) methodSelectors.push_back("go");
    if (methodSelectors.empty())
        Fail("calculation method is missing.", "add --method po or --method go.");
    if (methodSelectors.size() > 1)
        Fail("calculation method is ambiguous: " + JoinFlags(methodSelectors)
             + " were provided together.", "keep one method selector, preferably --method po or --method go.");
    if (args.IsCatched("method"))
    {
        const std::string value = args.GetStringValue("method", 0);
        if (value == "po" || value == "physical-optics")
            config.method = RunMethod::PhysicalOptics;
        else if (value == "go" || value == "geometrical-optics")
            config.method = RunMethod::GeometricalOptics;
        else
            Fail("unknown --method value '" + value + "'.", "use --method po or --method go.");
    }
    else
        config.method = args.IsCatched("po") ? RunMethod::PhysicalOptics
                                             : RunMethod::GeometricalOptics;

    std::vector<std::string> backendSelectors;
    if (args.IsCatched("backend")) backendSelectors.push_back("backend");
    if (args.IsCatched("gpu")) backendSelectors.push_back("gpu");
    if (args.IsCatched("cpu")) backendSelectors.push_back("cpu");
    if (backendSelectors.size() > 1)
        Fail("execution backend is ambiguous: " + JoinFlags(backendSelectors)
             + " were provided together.", "keep one backend selector, preferably --backend auto, cpu, or cuda.");
    if (args.IsCatched("backend"))
    {
        const std::string value = args.GetStringValue("backend", 0);
        if (value == "auto") config.backend = RunBackend::Auto;
        else if (value == "cpu") config.backend = RunBackend::Cpu;
        else if (value == "cuda" || value == "gpu") config.backend = RunBackend::Cuda;
        else Fail("unknown --backend value '" + value + "'.", "use --backend auto, --backend cpu, or --backend cuda.");
    }
    else if (args.IsCatched("gpu")) config.backend = RunBackend::Cuda;
    else if (args.IsCatched("cpu")) config.backend = RunBackend::Cpu;

    if (config.backend == RunBackend::Cuda && !cudaCompiled)
        Fail("the CUDA backend was requested, but this binary was built without CUDA support.",
             "run a gpu/bin/mbs_po_gpu_* binary or select --backend cpu.");
    if (config.method == RunMethod::GeometricalOptics
        && config.backend == RunBackend::Cuda)
        Fail("geometrical optics does not use the CUDA diffraction backend.",
             "select --backend cpu for GO, or select --method po to use CUDA diffraction.");
    config.useGpu = config.method == RunMethod::PhysicalOptics
        && (config.backend == RunBackend::Cuda
            || (config.backend == RunBackend::Auto && gpuDefaultBuild));
    config.useFft = IsFftRequested(args);
    if (args.IsCatched("fft_factor"))
    {
        config.fftFactor = IntValue(args, "fft_factor", 0);
        if (config.fftFactor < 1 || config.fftFactor > 64)
            Fail("--fft-factor must be an integer from 1 to 64.",
                 "use 1 for direct N_phi, 2 for half as many direct samples, or a moderate factor such as 3 or 4.");
    }
    if (args.IsCatched("fft_tolerance"))
    {
        config.fftTolerance = DoubleValue(args, "fft_tolerance", 0);
        if (!(config.fftTolerance > 0.0 && config.fftTolerance < 1.0))
            Fail("--fft-tolerance must be a relative tolerance in (0, 1).",
                 "use a fraction such as 0.01 for a 1% nested-grid estimate.");
    }
    if (config.useFft && config.method != RunMethod::PhysicalOptics)
        Fail("FFT interpolation is available only for physical optics.",
             "select --method po or remove --fft, --fft-factor, and --fft-tolerance.");
    if (config.useFft && !config.useGpu)
        Fail("FFT interpolation requires the CUDA backend.",
             "select --backend cuda or remove --fft, --fft-factor, and --fft-tolerance.");

    std::vector<std::string> geometrySelectors;
    if (args.IsCatched("geometry")) geometrySelectors.push_back("geometry");
    if (args.IsCatched("forced_convex")) geometrySelectors.push_back("forced_convex");
    if (args.IsCatched("forced_nonconvex")) geometrySelectors.push_back("forced_nonconvex");
    if (geometrySelectors.size() > 1)
        Fail("geometry classification is ambiguous: " + JoinFlags(geometrySelectors)
             + " were provided together.", "keep one selector, preferably --geometry auto, convex, or nonconvex.");
    if (args.IsCatched("geometry"))
    {
        const std::string value = args.GetStringValue("geometry", 0);
        if (value == "auto") config.geometry = GeometryClassification::Auto;
        else if (value == "convex") config.geometry = GeometryClassification::Convex;
        else if (value == "nonconvex" || value == "non-convex") config.geometry = GeometryClassification::Nonconvex;
        else Fail("unknown --geometry value '" + value + "'.", "use --geometry auto, convex, or nonconvex.");
    }
    else if (args.IsCatched("forced_convex")) config.geometry = GeometryClassification::Convex;
    else if (args.IsCatched("forced_nonconvex")) config.geometry = GeometryClassification::Nonconvex;

    if (args.IsCatched("p") == args.IsCatched("pf"))
        Fail("particle source is not unique.", "provide exactly one of --particle TYPE ... or --particle-file FILE.");
    config.particleSource = args.IsCatched("p") ? ParticleSourceMode::Builtin
                                                : ParticleSourceMode::File;
    if (config.particleSource == ParticleSourceMode::Builtin)
        ValidateBuiltinParticle(args, config.warnings);
    else
        RequireReadableFile(args, "pf");
    if (args.IsCatched("rosette_joined") && (!args.IsCatched("p") || IntValue(args, "p", 0) != 3))
        Fail("--rosette-joined requires built-in particle 3.", "use --particle 3 L D with --rosette-joined.");
    if (args.IsCatched("rs") && !args.IsCatched("pf"))
        Fail("--resize-dmax-um requires a file particle.", "add --particle-file FILE or remove --resize-dmax-um.");
    RejectTogether(args, "rs", "k_eq", "choose either Dmax scaling or k_eq scaling, not both.");
    RequirePositiveDouble(args, "rs");
    RequirePositiveDouble(args, "k_eq");

    if (!args.IsCatched("ri"))
        Fail("refractive index is missing.", "add --refractive-index REAL IMAG, for example --refractive-index 1.3116 0.");
    config.refractiveReal = DoubleValue(args, "ri", 0);
    config.refractiveImag = DoubleValue(args, "ri", 1);
    if (config.refractiveReal <= 0.0)
        Fail("the real refractive-index component must be positive.", "pass --refractive-index REAL IMAG with REAL > 0.");
    if (!args.IsCatched("w"))
        Fail("wavelength is missing.", "add --wavelength-um LAMBDA, for example --wavelength-um 0.532.");
    config.wavelengthUm = DoubleValue(args, "w", 0);
    if (config.wavelengthUm <= 0.0)
        Fail("wavelength must be greater than zero.", "pass a positive value in micrometers, for example --wavelength-um 0.532.");
    if (args.IsCatched("n"))
    {
        config.maxReflections = IntValue(args, "n", 0);
        if (config.maxReflections < 0)
            Fail("--max-reflections must not be negative.", "use zero or a positive integer.");
        if (config.maxReflections > 30)
            Fail("--max-reflections exceeds the supported limit of 30.",
                 "use a value from 0 to 30; deeper paths cannot be represented by the beam location history.");
    }

    config.orientation = ResolveOrientation(args);
    ValidateOrientationValues(args, config.orientation);
    if (args.IsCatched("extinction_only"))
    {
        if (config.method != RunMethod::PhysicalOptics || config.useGpu
            || config.orientation != OrientationMode::Hammersley
            || config.geometry != GeometryClassification::Convex)
            Fail("--extinction-only requires PO, CPU, explicit convex geometry and Hammersley orientations.",
                 "use --method po --backend cpu --geometry convex --hammersley N.");
        const char *incompatible[] = {"shadow_off", "mirror_gamma", "sym", "incoh", "coh_orient", "fft", "ot_phase_avg", "ot_ping", "ot_phase_shift", "multigrid_parallel", "tr", "filter", "point", "checkpoint", "save_betas", "jones", "legacy_sign", "karczewski", "noshadow_output"};
        for (const char *key : incompatible)
            if (args.IsCatched(key))
                Fail("--extinction-only does not support this modifier: " + std::string(key),
                     "remove it; extinction-only uses the full orientation domain and physical forward amplitude.");
    }
    config.thetaGrid = ValidateThetaGrid(args, config.warnings);
    ValidateFourierAzimuth(args, config);
    ValidateSO3AzimuthIntegration(args, config.orientation);
    ValidateOrientationModifiers(args, config);

    if (config.useGpu
        && (config.orientation == OrientationMode::Fixed
            || config.orientation == OrientationMode::MonteCarlo
            || config.orientation == OrientationMode::File))
    {
        Fail(std::string(OrientationModeName(config.orientation))
                 + " currently uses only the CPU diffraction path.",
             "select --backend cpu, or use a CUDA-enabled averaged mode such as --sobol, --euler-grid, or --diffraction-grid.");
    }

    if (config.method == RunMethod::GeometricalOptics)
    {
        const bool supported = config.orientation == OrientationMode::Fixed
            || config.orientation == OrientationMode::EulerGrid
            || config.orientation == OrientationMode::MonteCarlo
            || config.orientation == OrientationMode::DiffractionGrid
            || config.orientation == OrientationMode::Sobol
            || config.orientation == OrientationMode::SobolSeed
            || args.IsCatched("fullauto");
        if (!supported)
            Fail(std::string(OrientationModeName(config.orientation)) + " orientation mode is not implemented for GO.",
                 "use --fixed-orientation, --euler-grid, --monte-carlo, --diffraction-grid, --sobol, or --sobol-seed.");
        if (args.IsCatched("pole"))
            Fail("--pole is not used by the GO implementation.", "remove --pole or select --method po.");
        if (args.IsCatched("auto_tgrid") || args.IsCatched("auto_phi")
            || args.IsCatched("adaptive_phi")
            || args.IsCatched("adaptive_reflections"))
            Fail("automatic scattering-grid selection is not implemented for GO.",
                 "use --scattering-grid/--theta-grid-file and --phi-points explicitly, or select --method po.");
        if (args.IsCatched("incoh"))
            Fail("--incoherent is not consumed by the GO implementation.",
                 "remove --incoherent, or select --method po for incoherent per-beam Mueller accumulation.");
        if (args.IsCatched("beam_cutoff") || args.IsCatched("beam_cutoff_j")
            || args.IsCatched("beam_cutoff_area")
            || args.IsCatched("beam_cutoff_importance"))
            Fail("output-beam cutoffs are implemented only by PO diffraction.",
                 "remove the --beam-cutoff* options, or select --method po; GO tracing cutoffs use --trace-cutoff*.");
    }

    if (args.IsCatched("point"))
        Fail("--backscatter-point is not implemented in the optimized solver.",
             "remove it and use --scattering-grid R NPHI NTH with a small backscatter-cone radius R.");
    if (args.IsCatched("karczewski") && config.method != RunMethod::PhysicalOptics)
        Fail("--karczewski is available only for PO.", "select --method po or remove this option.");
    if (args.IsCatched("jones") && config.method != RunMethod::PhysicalOptics)
        Fail("--jones-output is available only for PO.", "select --method po or remove this option.");
    if (args.IsCatched("noshadow_output") && config.method != RunMethod::PhysicalOptics)
        Fail("--no-shadow-output is available only for PO.", "select --method po or remove this option.");
    if (args.IsCatched("shadow_off") && config.method != RunMethod::PhysicalOptics)
        Fail("--no-shadow-beam is available only for PO.", "select --method po or remove this option.");
    if (args.IsCatched("po_shadow_model"))
    {
        const std::string model = args.GetStringValue("po_shadow_model");
        if (config.method != RunMethod::PhysicalOptics)
            Fail("--po-shadow-model is available only for PO.", "select --method po or remove this option.");
        if (model != "projected" && model != "surface")
            Fail("unknown --po-shadow-model: " + model + ".", "choose projected or surface.");
        if (model == "surface" && args.IsCatched("incoh"))
            Fail("--po-shadow-model surface requires coherent PO.", "remove --incoherent or choose projected.");
    }
    if ((args.IsCatched("ot_phase_avg") || args.IsCatched("ot_phase_shift")
         || args.IsCatched("ot_ping"))
        && config.method != RunMethod::PhysicalOptics)
        Fail("optical-theorem phase diagnostics are available only for PO.",
             "select --method po or remove the --ot-* options.");
    if (args.IsCatched("gpu_trace") && !cudaCompiled)
        Fail("--gpu-trace-prefilter requires a CUDA-enabled binary.",
             "run a gpu/bin/mbs_po_gpu_* binary or remove this experimental option.");
    if (args.IsCatched("gpu_trace") && !config.useGpu)
        Fail("--gpu-trace-prefilter requires the CUDA PO backend.",
             "select --method po --backend cuda, or remove this option.");
    if (args.IsCatched("no_gpu_trace") && !cudaCompiled)
        Fail("--no-gpu-trace-prefilter applies only to a CUDA-enabled binary.",
             "remove this option from a CPU-only run.");

    RejectTogether(args, "gpu_trace", "no_gpu_trace",
                   "keep one CUDA tracing setting or remove both to use the automatic profile.");
    RejectTogether(args, "trace_prefilter", "no_trace_prefilter",
                   "keep one prefilter setting or remove both to use the default.");
    RejectTogether(args, "full_only", "noshadow_output",
                   "remove --full-only to request both full and no-shadow output.");
    RejectTogether(args, "shadow_off", "noshadow_output",
                   "keep --no-shadow-beam to calculate only without the shadow beam, or keep --no-shadow-output to write both variants.");

    RequirePositiveInt(args, "threads");
    if (args.IsCatched("threads") && IntValue(args, "threads", 0) > 65536)
        Fail("--threads exceeds the supported host-worker limit of 65536.",
             "use the number of available logical CPUs, or a smaller explicit worker count.");
    config.threads = args.IsCatched("threads") ? IntValue(args, "threads", 0) : 0;
    RequirePositiveInt(args, "ring_points");
    RequirePositiveInt(args, "nphi");
    if (args.IsCatched("nphi")
        && IntValue(args, "nphi", 0) >= std::numeric_limits<int>::max())
        Fail("--phi-points leaves no room for the required endpoint allocation.",
             "use a value below 2147483647 and size the grid to available memory.");
    if (args.IsCatched("nphi")
        && (args.IsCatched("mirror_gamma") || IsFftRequested(args))
        && IntValue(args, "nphi", 0) > std::numeric_limits<int>::max() - 5)
        Fail("--phi-points is too large to round safely to a multiple of six.",
             "reduce it to at most "
                 + std::to_string(std::numeric_limits<int>::max() - 5) + ".");
    RequirePositiveInt(args, "chunk");
    RequirePositiveInt(args, "owen_avg");
    RequirePositiveInt(args, "maxorient");
    RequirePowerOfTwo(args, "maxorient");
    RequireRelativeTolerance(args, "adaptive_phi");
    RequireRelativeTolerance(args, "adaptive_reflections");
    RequirePositiveInt(args, "max_theta_points");
    RequirePositiveInt(args, "max_phi_points");
    RequirePositiveInt(args, "max_beta_points");
    RequirePositiveInt(args, "max_gamma_points");
    RequirePositiveInt(args, "convergence_passes");
    if (args.IsCatched("max_theta_points")
        && IntValue(args, "max_theta_points", 0) < (args.IsCatched("fullauto") ? 2 : 17))
        Fail(args.IsCatched("fullauto")?"--max-theta-points must be at least 2.":"--max-theta-points must be at least 17.",
             "increase the explicit limit.");
    if (args.IsCatched("max_phi_points")
        && IntValue(args, "max_phi_points", 0) < (args.IsCatched("fullauto") ? 1 : 12))
        Fail(args.IsCatched("fullauto")?"--max-phi-points must be at least 1.":"--max-phi-points must be at least 12.",
             "increase the explicit limit.");
    if (args.IsCatched("max_phi_points")
        && IntValue(args, "max_phi_points", 0)
            > (std::numeric_limits<int>::max() - 6) / 2)
        Fail("--max-phi-points exceeds the safe adaptive candidate range.",
             "use at most 1073741820; the practical default is 2400.");
    if (args.IsCatched("max_beta_points")
        && IntValue(args, "max_beta_points", 0) < 2)
        Fail("--max-beta-points must be at least 2.",
             "use 2 or a larger safety limit; the default is 1024.");
    if (args.IsCatched("max_gamma_points")
        && IntValue(args, "max_gamma_points", 0) < 6)
        Fail("--max-gamma-points must be at least 6.",
             "use 6 or a larger safety limit; the default is 2400.");
    if (args.IsCatched("convergence_passes")
        && IntValue(args, "convergence_passes", 0) > 8)
        Fail("--convergence-passes above 8 is not supported.",
             "use 1 to 8 consecutive passing refinements; the default is 2.");

    const bool usesAdaptiveSettings = UsesAdaptiveOrientationSearch(config.orientation)
        || args.IsCatched("auto_tgrid")
        || args.IsCatched("auto_phi")
        || args.IsCatched("adaptive_phi")
        || args.IsCatched("adaptive_reflections");
    if (usesAdaptiveSettings)
    {
        if (args.IsCatched("adaptive_config"))
            config.adaptive = LoadAdaptiveConvergenceConfig(
                args.GetStringValue("adaptive_config", 0));
        const bool tunesReflections = (UsesAutoFull(config.orientation) && !args.IsCatched("fullauto"))
            || args.IsCatched("adaptive_reflections");
        if (args.IsCatched("n") && tunesReflections)
            config.adaptive.maxReflections = config.maxReflections;
        if (args.IsCatched("max_theta_points"))
            config.adaptive.maxThetaPoints = IntValue(
                args, "max_theta_points", 0);
        if (args.IsCatched("max_phi_points"))
        {
            const int requested = IntValue(args, "max_phi_points", 0);
            config.adaptive.maxPhiPoints = args.IsCatched("fullauto") ? requested : (requested / 6) * 6;
            if (config.adaptive.maxPhiPoints != requested)
                config.warnings.push_back(
                    "--max-phi-points was rounded down to "
                    + std::to_string(config.adaptive.maxPhiPoints)
                    + " because adaptive alpha grids use multiples of six.");
        }
        if (args.IsCatched("max_beta_points"))
            config.adaptive.maxBetaPoints = IntValue(
                args, "max_beta_points", 0);
        if (args.IsCatched("max_gamma_points"))
        {
            const int requested = IntValue(args, "max_gamma_points", 0);
            config.adaptive.maxGammaPoints = (requested / 6) * 6;
            if (config.adaptive.maxGammaPoints != requested)
                config.warnings.push_back(
                    "--max-gamma-points was rounded down to "
                    + std::to_string(config.adaptive.maxGammaPoints)
                    + " because periodic gamma grids use multiples of six.");
        }
        if (args.IsCatched("maxorient"))
            config.adaptive.maxOrientations = IntValue(args, "maxorient", 0);
        if (args.IsCatched("convergence_passes"))
            config.adaptive.stablePasses = IntValue(
                args, "convergence_passes", 0);
        if (!args.IsCatched("fullauto")) ValidateAdaptiveConvergenceLimits(
            config.adaptive,
            args.IsCatched("adaptive_config")
                ? "effective adaptive settings after command-line overrides"
                : "adaptive command-line settings");
    }
    RequireNonnegativeInt(args, "trace_max_beams");
    RequireNonnegativeInt(args, "trace_limit_retries");
    RequirePositiveDouble(args, "trace_retry_factor");
    const int traceRetries = args.IsCatched("trace_limit_retries")
        ? IntValue(args, "trace_limit_retries", 0) : 0;
    const int traceMaxBeams = args.IsCatched("trace_max_beams")
        ? IntValue(args, "trace_max_beams", 0) : 0;
    if (traceRetries > 0 && traceMaxBeams <= 0)
    {
        Fail("--trace-limit-retries requires a positive --trace-max-beams.",
             "set a finite initial beam limit, for example 500000.");
    }
    if (args.IsCatched("trace_retry_factor") && traceRetries <= 0)
    {
        Fail("--trace-retry-factor requires --trace-limit-retries above zero.",
             "enable retries or remove the unused factor.");
    }
    if (args.IsCatched("trace_retry_factor")
        && DoubleValue(args, "trace_retry_factor", 0) <= 1.0)
    {
        Fail("--trace-retry-factor must exceed 1.",
             "use a factor such as 10, or remove the option for the default.");
    }
    RequireNonnegativeInt(args, "log");
    RequirePositiveDouble(args, "r");
    if (args.IsCatched("r") && DoubleValue(args, "r", 0) < 1.0)
        Fail("--beam-area-ratio must be at least 1.",
             "use 1 or greater; use --cutoff-profile off to disable fragment simplification.");
    RequireNonnegativeDouble(args, "trace_prefilter_margin");
    if (args.IsCatched("ot_phase_shift"))
        (void)DoubleValue(args, "ot_phase_shift", 0);
    RequireNonnegativeDouble(args, "ot_ping");

    if (args.IsCatched("sym"))
    {
        RequirePositiveInt(args, "sym", 0);
        RequirePositiveInt(args, "sym", 1);
    }
    if (args.IsCatched("filter"))
    {
        const double angle = DoubleValue(args, "filter", 0);
        if (angle < 0.0 || angle > 180.0)
            Fail("--backscatter-filter-deg must be in [0, 180].", "pass an angle in degrees within that range.");
    }
    if (args.IsCatched("abs_points"))
    {
        if (!args.IsCatched("abs") && config.refractiveImag == 0.0)
            Fail("--abs-points was provided while absorption is disabled.",
                 "add --absorption or a nonzero imaginary refractive index, or remove --abs-points.");
        const std::string value = args.GetStringValue("abs_points", 0);
        if (value != "all" && IntValue(args, "abs_points", 0) < 1)
            Fail("--abs-points must be 'all' or a positive integer.", "use --abs-points all or --abs-points 1.");
    }
    if (args.IsCatched("owen_seeds"))
    {
        std::set<int> seeds;
        for (unsigned i = 0; i < args.GetArgNumber("owen_seeds"); ++i)
        {
            const int seed = IntValue(args, "owen_seeds", i);
            if (seed < 0)
                Fail("--owen-seeds values must not be negative.", "replace negative seeds with nonnegative integers.");
            if (!seeds.insert(seed).second)
                Fail("--owen-seeds repeats seed " + std::to_string(seed) + ".",
                     "list each Owen seed once so every final sample is independent.");
        }
    }

    const char *cutoffKeys[] = {
        "beam_cutoff", "beam_cutoff_j", "beam_cutoff_area",
        "beam_cutoff_importance", "trace_cutoff", "trace_cutoff_j",
        "trace_cutoff_area", "trace_cutoff_importance"
    };
    for (const char *key : cutoffKeys)
        RequireRelativeCutoff(args, key);

    const char *explicitCutoffKeys[] = {
        "r", "beam_cutoff", "beam_cutoff_j", "beam_cutoff_area",
        "beam_cutoff_importance", "trace_cutoff", "trace_cutoff_j",
        "trace_cutoff_area", "trace_cutoff_importance"
    };
    bool hasExplicitCutoff = false;
    for (const char *key : explicitCutoffKeys)
        hasExplicitCutoff = hasExplicitCutoff || args.IsCatched(key);
    if (args.IsCatched("cutoff_profile"))
    {
        const std::string profile = args.GetStringValue("cutoff_profile", 0);
        if (profile != "off" && profile != "safe"
            && profile != "balanced" && profile != "fast" && profile != "fast-trace")
        {
            Fail("unknown --cutoff-profile value '" + profile + "'.",
                 "use --cutoff-profile off, safe, balanced, fast, or fast-trace.");
        }
        if (hasExplicitCutoff)
        {
            Fail("--cutoff-profile cannot be combined with individual cutoff thresholds.",
                 "keep the profile alone, or remove it and configure --beam-cutoff*, --trace-cutoff*, and --beam-area-ratio explicitly.");
        }
        config.cutoffProfile = profile;
    }
    else if (hasExplicitCutoff)
    {
        config.cutoffProfile = "custom";
    }

    if (config.method == RunMethod::PhysicalOptics
        && !args.IsCatched("incoh") && hasExplicitCutoff)
    {
        config.warnings.push_back(
            "custom beam/trace cutoffs can bias coherent cross terms, especially at exact backscatter; validate the result against --cutoff-profile safe or off.");
    }

    if (args.IsCatched("beam_cutoff")
        && (args.IsCatched("beam_cutoff_j") || args.IsCatched("beam_cutoff_area")))
    {
        config.warnings.push_back(
            "--beam-cutoff supplies both legacy OR thresholds; a specific --beam-cutoff-jones/--beam-cutoff-area value overrides its corresponding side.");
    }
    if (args.IsCatched("trace_cutoff")
        && (args.IsCatched("trace_cutoff_j") || args.IsCatched("trace_cutoff_area")))
    {
        config.warnings.push_back(
            "--trace-cutoff supplies both legacy OR thresholds; a specific --trace-cutoff-jones/--trace-cutoff-area value overrides its corresponding side.");
    }

    if (args.IsCatched("all") && !args.IsCatched("tr"))
        Fail("--all-trajectories requires --trajectories FILE.", "add a trajectory file or remove --all-trajectories.");
    if (args.IsCatched("gr") && !args.IsCatched("tr"))
        Fail("--trajectory-groups requires --trajectories FILE.", "add a trajectory file or remove --trajectory-groups.");
    RequireReadableFile(args, "tr");

    if (args.IsCatched("o") && args.GetStringValue("o", 0).empty())
        Fail("--output path is empty.", "provide a nonempty output path.");
    if (args.IsCatched("save_geometry")
        && args.GetStringValue("save_geometry", 0).empty())
        Fail("--save-geometry path is empty.",
             "provide a writable file path such as examples/particles/column.particle.");
    ValidateOutputTemplate(args);

    ValidateScan(args, config);
    const bool haveScan = args.IsCatched("multigrid")
        || args.IsCatched("multikeq") || args.IsCatched("multikeq_list");
    const bool parallelScan = args.IsCatched("multigrid_parallel")
        || (config.method == RunMethod::GeometricalOptics && haveScan);
    if (parallelScan && args.IsCatched("multigrid")
        && config.particleSource != ParticleSourceMode::File)
        Fail("parallel --dmax-grid currently requires a file particle.",
             "use --particle-file FILE so each child can apply --resize-dmax-um, or run a supported serial scan.");
    if (args.IsCatched("shadow"))
        config.warnings.push_back("--shadow is deprecated and has no effect; remove it from the command.");
    if (args.IsCatched("full_only"))
        config.warnings.push_back("--full-only is redundant because full-only output is already the default.");
    if ((config.orientation == OrientationMode::Auto
         || config.orientation == OrientationMode::AutoFull
         || config.orientation == OrientationMode::DiffractionAutoFull)
        && config.thetaGrid != ThetaGridMode::Default)
        if (!args.IsCatched("fullauto")) config.warnings.push_back("the explicit theta grid overrides theta-grid selection from the auto orientation mode.");
    if (UsesUnifiedPhiSearch(config.orientation) && args.IsCatched("nphi"))
        config.warnings.push_back("--phi-points fixes N_phi and overrides phi selection from the auto orientation mode.");

    return config;
}

const char *RunMethodName(RunMethod method)
{
    return method == RunMethod::PhysicalOptics ? "physical optics" : "geometrical optics";
}

const char *RunBackendName(RunBackend backend)
{
    switch (backend)
    {
    case RunBackend::Auto: return "auto";
    case RunBackend::Cpu: return "cpu";
    case RunBackend::Cuda: return "cuda";
    }
    return "unknown";
}

const char *GeometryClassificationName(GeometryClassification geometry)
{
    switch (geometry)
    {
    case GeometryClassification::Auto: return "auto";
    case GeometryClassification::Convex: return "convex";
    case GeometryClassification::Nonconvex: return "nonconvex";
    }
    return "unknown";
}

const char *OrientationModeName(OrientationMode orientation)
{
    switch (orientation)
    {
    case OrientationMode::Fixed: return "fixed";
    case OrientationMode::EulerGrid: return "Euler grid";
    case OrientationMode::MonteCarlo: return "Monte Carlo";
    case OrientationMode::File: return "orientation file";
    case OrientationMode::DiffractionGrid: return "diffraction grid";
    case OrientationMode::Sobol: return "Sobol";
    case OrientationMode::SO3Quaternion: return "symmetry-reduced SO(3)";
    case OrientationMode::SO3FullQuaternion: return "full SO(3) quaternion audit";
    case OrientationMode::SO3Rule: return "full SO(3) weighted rule";
    case OrientationMode::SobolSeed: return "seeded Sobol";
    case OrientationMode::SobolRing: return "Sobol ring";
    case OrientationMode::Hammersley: return "Hammersley";
    case OrientationMode::Lattice: return "lattice";
    case OrientationMode::LatticeGenerator: return "explicit-generator lattice";
    case OrientationMode::EulerQuadrature: return "Euler quadrature";
    case OrientationMode::EulerAdaptive: return "adaptive Euler";
    case OrientationMode::EulerConvergence: return "converged Euler grid";
    case OrientationMode::Adaptive: return "adaptive orientations";
    case OrientationMode::Auto: return "auto";
    case OrientationMode::AutoFull: return "autofull";
    case OrientationMode::DiffractionAutoFull: return "diffraction autofull";
    }
    return "unknown";
}
