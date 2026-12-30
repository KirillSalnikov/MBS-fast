#include <cstdlib>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "ArgPP.h"
#include "CliOptions.h"
#include "IntegralCharacteristics.h"
#include "OrientationFile.h"
#include "RunConfig.h"

namespace
{

int failures = 0;

RunConfig ParseConfig(const std::vector<std::string> &arguments,
                      bool gpuDefault = false,
                      bool cudaCompiled = false)
{
    std::vector<std::string> storage;
    storage.push_back("mbs_po_test");
    storage.insert(storage.end(), arguments.begin(), arguments.end());
    std::vector<const char *> argv;
    for (const std::string &arg : storage)
        argv.push_back(arg.c_str());

    ArgPP parser;
    RegisterCliOptions(parser);
    parser.Parse((int)argv.size(), argv.data());
    return RunConfig::FromCommandLine(parser, gpuDefault, cudaCompiled);
}

void Pass(const std::string &name)
{
    std::cout << "PASS: " << name << '\n';
}

void FailTest(const std::string &name, const std::string &message)
{
    ++failures;
    std::cerr << "FAIL: " << name << ": " << message << '\n';
}

void ExpectSuccess(const std::string &name,
                   const std::vector<std::string> &arguments)
{
    try
    {
        (void)ParseConfig(arguments);
        Pass(name);
    }
    catch (const std::exception &ex)
    {
        FailTest(name, ex.what());
    }
}

void ExpectFailure(const std::string &name,
                   const std::vector<std::string> &arguments,
                   const std::string &expectedText)
{
    try
    {
        (void)ParseConfig(arguments);
        FailTest(name, "command unexpectedly passed validation");
    }
    catch (const std::exception &ex)
    {
        const std::string message(ex.what());
        if (message.find(expectedText) == std::string::npos)
            FailTest(name, "expected '" + expectedText + "' in: " + message);
        else if (message.find("Fix:") == std::string::npos)
            FailTest(name, "error is not actionable: " + message);
        else
            Pass(name);
    }
}

void ExpectFailureForBuild(const std::string &name,
                           const std::vector<std::string> &arguments,
                           bool gpuDefault, bool cudaCompiled,
                           const std::string &expectedText)
{
    try
    {
        (void)ParseConfig(arguments, gpuDefault, cudaCompiled);
        FailTest(name, "command unexpectedly passed validation");
    }
    catch (const std::exception &ex)
    {
        const std::string message(ex.what());
        if (message.find(expectedText) == std::string::npos)
            FailTest(name, "expected '" + expectedText + "' in: " + message);
        else if (message.find("Fix:") == std::string::npos)
            FailTest(name, "error is not actionable: " + message);
        else
            Pass(name);
    }
}

void ExpectSuccessForBuild(const std::string &name,
                           const std::vector<std::string> &arguments,
                           bool gpuDefault, bool cudaCompiled)
{
    try
    {
        (void)ParseConfig(arguments, gpuDefault, cudaCompiled);
        Pass(name);
    }
    catch (const std::exception &ex)
    {
        FailTest(name, ex.what());
    }
}

std::string TestRoot()
{
    const char *root = std::getenv("MBS_TEST_ROOT");
    if (!root || !*root)
        throw std::runtime_error("MBS_TEST_ROOT is not set");
    return root;
}

std::string WriteAdaptiveTestFile(const std::string &name,
                                  const std::string &contents)
{
    const std::string path = TestRoot() + "/tests/.build/" + name;
    std::ofstream output(path.c_str());
    output << contents;
    output.close();
    return path;
}

std::vector<std::string> AdaptiveBase(const std::string &configPath)
{
    return {
        "--method", "po",
        "--particle", "1", "10", "10",
        "--refractive-index", "1.31", "0",
        "--wavelength-um", "0.532",
        "--autofull", "0.2",
        "--adaptive-config", configPath,
        "--backend", "cpu"
    };
}

void CheckOrientationFileUnits()
{
    const std::string path = WriteAdaptiveTestFile(
        "orientation_degrees.txt",
        "# beta_deg gamma_deg\n0 0\n90 180 # inline comment\n180 -30\n");
    try
    {
        const std::vector<EulerOrientationRadians> values =
            ReadOrientationFileDegrees(path);
        if (values.size() != 3
            || std::fabs(values[0].beta) > 1e-14
            || std::fabs(values[1].beta - 0.5 * M_PI) > 1e-14
            || std::fabs(values[1].gamma - M_PI) > 1e-14
            || std::fabs(values[2].beta - M_PI) > 1e-14
            || std::fabs(values[2].gamma + M_PI / 6.0) > 1e-14)
        {
            FailTest("orientation file degree conversion",
                     "0/90/180-degree values were not converted to radians");
        }
        else
            Pass("orientation file degree conversion");
    }
    catch (const std::exception &error)
    {
        FailTest("orientation file degree conversion", error.what());
    }
}

std::vector<std::string> CanonicalBase();

void CheckAdaptiveConfig()
{
    const std::string example = TestRoot()
        + "/configs/adaptive.example.conf";
    try
    {
        RunConfig parsed = ParseConfig(AdaptiveBase(example));
        if (!parsed.adaptive.loadedFromFile
            || parsed.adaptive.minPhiPoints != 12
            || parsed.adaptive.maxPhiPoints != 2400
            || parsed.adaptive.minOrientations != 128
            || parsed.adaptive.maxOrientations != 262144
            || std::fabs(parsed.adaptive.thetaTolerance - 0.01) > 1e-12)
        {
            FailTest("adaptive config values", "loaded values do not match the example");
        }
        else
            Pass("adaptive config values");
    }
    catch (const std::exception &ex)
    {
        FailTest("adaptive config values", ex.what());
    }

    try
    {
        std::vector<std::string> command = AdaptiveBase(example);
        command.insert(command.end(), {
            "--max-reflections", "12",
            "--max-alpha-points", "600",
            "--max-orientations", "1024",
            "--convergence-passes", "1"
        });
        RunConfig parsed = ParseConfig(command);
        if (parsed.adaptive.maxReflections != 12
            || parsed.adaptive.maxPhiPoints != 600
            || parsed.adaptive.maxOrientations != 1024
            || parsed.adaptive.stablePasses != 1)
        {
            FailTest("adaptive CLI precedence", "explicit limits did not override the file");
        }
        else
            Pass("adaptive CLI precedence");
    }
    catch (const std::exception &ex)
    {
        FailTest("adaptive CLI precedence", ex.what());
    }

    const std::string typo = WriteAdaptiveTestFile(
        "adaptive_typo.conf",
        "alpha.min_points = 12\nalpha.max_pionts = 120\n");
    ExpectFailure("adaptive config typo", AdaptiveBase(typo),
                  "alpha.max_points");

    const std::string badRange = WriteAdaptiveTestFile(
        "adaptive_bad_range.conf",
        "theta.min_points = 65\ntheta.max_points = 33\n");
    ExpectFailure("adaptive config range", AdaptiveBase(badRange),
                  "cannot be refined");

    const std::string duplicate = WriteAdaptiveTestFile(
        "adaptive_duplicate.conf",
        "alpha.min_points = 12\nalpha.min_points = 18\n");
    ExpectFailure("adaptive config duplicate", AdaptiveBase(duplicate),
                  "repeats key");

    const std::string excessiveDepth = WriteAdaptiveTestFile(
        "adaptive_excessive_depth.conf",
        "reflections.min = 2\nreflections.max = 31\n");
    ExpectFailure("adaptive reflection history limit",
                  AdaptiveBase(excessiveDepth),
                  "supported limit of 30");

    ExpectFailure("missing adaptive config",
                  AdaptiveBase("/definitely/not/adaptive.conf"),
                  "cannot read adaptive config");

    std::vector<std::string> wrongMode = CanonicalBase();
    wrongMode.insert(wrongMode.end(), {"--adaptive-config", example});
    ExpectFailure("adaptive config wrong mode", wrongMode,
                  "does not affect the selected orientation mode");
}

std::vector<std::string> CanonicalBase()
{
    return {
        "--method", "po",
        "--particle", "1", "10", "10",
        "--refractive-index", "1.31", "0",
        "--wavelength-um", "0.532",
        "--max-reflections", "6",
        "--fixed-orientation", "0", "0",
        "--scattering-grid", "0", "180", "12", "24",
        "--backend", "cpu",
        "--close"
    };
}

std::vector<std::string> LegacyBase()
{
    return {
        "--po",
        "-p", "1", "10", "10",
        "--ri", "1.31", "0",
        "-w", "0.532",
        "-n", "6",
        "--fixed", "0", "0",
        "--grid", "0", "180", "12", "24",
        "--cpu",
        "--close"
    };
}

void CheckOptionSchema()
{
    const std::vector<CliOptionSpec> &specs = GetCliOptionSpecs();
    std::set<std::string> names;
    bool valid = !specs.empty();
    std::string problem;
    for (const CliOptionSpec &spec : specs)
    {
        if (spec.key.empty() || spec.canonical.empty() || spec.section.empty()
            || spec.description.empty())
        {
            valid = false;
            problem = "empty schema field for key '" + spec.key + "'";
            break;
        }

        std::vector<std::string> optionNames;
        optionNames.push_back(spec.key);
        if (spec.canonical != spec.key)
            optionNames.push_back(spec.canonical);
        optionNames.insert(optionNames.end(), spec.aliases.begin(), spec.aliases.end());
        for (const std::string &name : optionNames)
        {
            if (!names.insert(name).second)
            {
                valid = false;
                problem = "duplicate flag name '" + name + "'";
                break;
            }
        }
        if (!valid)
            break;
    }

    std::ostringstream generated;
    std::streambuf *oldBuffer = std::cout.rdbuf(generated.rdbuf());
    PrintGeneratedHelp(true);
    std::cout.rdbuf(oldBuffer);
    for (const CliOptionSpec &spec : specs)
    {
        const std::string flag = (spec.canonical.size() == 1 ? "-" : "--")
            + spec.canonical;
        if (generated.str().find(flag) == std::string::npos)
        {
            valid = false;
            problem = "generated help is missing '" + flag + "'";
            break;
        }
    }

    if (valid)
        Pass("option schema is unique and fully represented in help");
    else
        FailTest("option schema", problem);
}

} // namespace

int main()
{
    CheckOptionSchema();
    CheckAdaptiveConfig();
    CheckOrientationFileUnits();
    ExpectSuccess("canonical command", CanonicalBase());
    for (const std::string model : {"projected", "surface"})
    {
        auto command = CanonicalBase();
        command.insert(command.end(), {"--po-shadow-model", model});
        ExpectSuccess("PO shadow model " + model, command);
    }
    {
        auto command = CanonicalBase();
        command.insert(command.end(), {"--po-shadow-model", "unknown"});
        ExpectFailure("unknown shadow model", command, "unknown --po-shadow-model");
        command.back() = "surface";
        command.push_back("--incoherent");
        ExpectFailure("surface shadow requires coherence", command, "requires coherent PO");
    }
    ExpectFailure("fixed beta degree range", {
        "--method", "po", "--particle", "1", "1", "1",
        "--refractive-index", "1.31", "0", "--wavelength-um", "1",
        "--fixed-orientation", "181", "0", "--backend", "cpu"
    }, "beta must be in [0, 180] degrees");
    const std::string invalidOrientationFile = WriteAdaptiveTestFile(
        "orientation_bad_beta.txt", "181 0\n");
    ExpectFailure("orientation file beta degree range", {
        "--method", "po", "--particle", "1", "1", "1",
        "--refractive-index", "1.31", "0", "--wavelength-um", "1",
        "--orientation-file", invalidOrientationFile, "--backend", "cpu"
    }, "beta is outside [0, 180] degrees");
    ExpectSuccess("legacy aliases", LegacyBase());
    ExpectSuccess("adaptive Euler limits", {
        "--method", "po",
        "--particle", "1", "10", "10",
        "--refractive-index", "1.31", "0",
        "--wavelength-um", "0.532",
        "--max-reflections", "12",
        "--adaptive-euler-grid", "0.02",
        "--scattering-grid", "0", "180", "48", "180",
        "--max-beta-points", "512",
        "--max-gamma-points", "1200",
        "--max-orientations", "65536",
        "--backend", "cpu"
    });
    ExpectSuccess("native fullauto", {
        "--method", "po",
        "--particle", "1", "10", "10",
        "--refractive-index", "1.31", "0",
        "--wavelength-um", "0.532",
        "--fullauto", "0.02",
        "--backend", "cpu"
    });
    ExpectSuccess("single dash native fullauto and small fixed target", {
        "--method", "po", "--particle", "1", "1", "1",
        "--ri", "1.31", "0", "-w", "1", "--max-reflections", "2",
        "-fullauto", "0.01", "--fullauto-pilot", "32",
        "--fullauto-theta-start", "3", "--max-theta-points", "9",
        "--max-phi-points", "4", "--backend", "cpu"
    });
    {
        auto core=std::vector<std::string>{"--method","po","--backend","cpu","--particle","1",".2",".1","--ri","1.31","0","-w","1","--fullauto",".01"};
        auto fourier=core;
        fourier.push_back("--phi-fourier");
        ExpectSuccess("FullAuto with analytic azimuth",fourier);
        for(const auto& extra:std::vector<std::vector<std::string>>{
                {"--incoherent"},{"--fullauto-analytic-controls","on"},{"--fullauto-depth-sharing","on"},
                {"--fullauto-phi-cost","rows"},{"--fullauto-phi-recheck","on"},
                {"--max-phi-points","4"},{"--phi-points","16"}}) {
            auto bad=fourier;
            bad.insert(bad.end(),extra.begin(),extra.end());
            ExpectFailure("Fourier rejects "+extra.front(),bad,"--phi-fourier");
        }
        auto bands=core;
        bands.push_back("--phi-bandlimit");
        ExpectFailure("bandlimit needs CUDA",bands,"requires CUDA");
        bands[3]="cuda";
        (void)ParseConfig(bands,true,true);
        bands.back()="--phi-fourier";
        ExpectFailureForBuild("Fourier needs CPU",bands,true,true,"requires CPU");
        auto rows=core;
        rows.insert(rows.end(),{"--fullauto-phi-cost","rows"});
        ExpectSuccess("per-row FullAuto phi score",rows);
        for(const auto& extra:std::vector<std::vector<std::string>>{
                {"--phi-points","16"},{"--incoherent"},{"--fullauto-local-orientations","off"}}) {
            auto bad=rows;
            bad.insert(bad.end(),extra.begin(),extra.end());
            ExpectFailure("per-row score rejects "+extra.front(),bad,"--fullauto-phi-cost");
        }
        rows.back()="global";
        ExpectFailure("invalid phi score",rows,"choose peak or rows");
        auto inc=core;inc.push_back("--incoherent");ExpectSuccess("fullauto incoherent sampling",inc);
        auto controlled=inc;controlled.insert(controlled.end(),{"--fullauto-analytic-controls","on","--fullauto-polarization-controls","on"});ExpectSuccess("incoherent fullauto permits intensity controls",controlled);
        auto pairedInc=inc;pairedInc.insert(pairedInc.end(),{"--fullauto-depth-sharing","on"});ExpectSuccess("incoherent fullauto permits verified depth sharing",pairedInc);
        auto cache=core;cache.insert(cache.end(),{"--analytic-mean-cache","provided.cache","--analytic-shadow-control","facets","--checkpoint"});ExpectSuccess("fullauto owns analytic controls and checkpoint",cache);
        auto phi=core;phi.insert(phi.end(),{"--scattering-grid","0","180","7","32","--phi-points","3","--max-phi-points","4"});ExpectSuccess("explicit phi overrides embedded grid phi",phi);
        auto conflict=core;conflict.insert(conflict.end(),{"--scattering-grid","0","180","7","32","--max-phi-points","4"});ExpectFailure("fixed grid phi contradicts explicit phi limit",conflict,"fixed phi count exceeds");
        for(const auto& extra:std::vector<std::vector<std::string>>{{"--ring-points","3"},{"--pole"},{"--no-shadow-output"},{"--auto-phi"},{"--analytic-azimuth-gaussian"}}){
            auto bad=core;bad.insert(bad.end(),extra.begin(),extra.end());ExpectFailure("fullauto rejects unused "+extra[0],bad,"incompatible with --fullauto");}
        auto over=core;over.insert(over.end(),{"--fullauto-initial","256","--max-orientations","128"});ExpectFailure("fullauto explicit initial conflicts with explicit cap",over,"exceeds explicit");
        auto noBlocks=core;noBlocks.insert(noBlocks.end(),{"--fullauto-incremental","off","--fullauto-orientation-block","256"});ExpectFailure("fullauto rejects unused block",noBlocks,"requires incremental sampling on");
        auto tooDeep=core;tooDeep.insert(tooDeep.end(),{"--max-reflections","30","--fullauto-physics-audit","on"});ExpectFailure("fullauto rejects unsupported audit depth",tooDeep,"depth+2 physics audit");
        auto rounded=core;rounded.insert(rounded.end(),{"--fullauto-initial","17"});ExpectFailure("fullauto must not silently round explicit initial",rounded,"power of two");
        auto passes=core;passes.insert(passes.end(),{"--convergence-passes","1"});ExpectSuccess("explicit fullauto stability pass count",passes);
        for(const auto& spec:GetCliOptionSpecs()){
            const std::string policy=FullAutoOptionPolicy(spec.key);
            if(policy!="fixed"&&policy!="limit"&&policy!="controller"&&policy!="native equivalent"&&policy!="help"&&policy!="unsupported")throw std::runtime_error("missing fullauto policy for "+spec.key);
        }
    }
    {
        auto go=std::vector<std::string>{"--method","go","--backend","cpu","--particle","1",".2",".1","--ri","1.31","0","--wavelength-um","1","--fullauto",".01"};
        ExpectSuccess("GO native fullauto",go);
        auto rich=go;rich.insert(rich.end(),{"--scattering-grid","0","180","1","36","--symmetry","1","1","--fullauto-cpu-workers","4","--threads","2","--max-reflections","8","--fullauto-physics-audit","on"});
        ExpectSuccess("GO fullauto fixed bins and CPU workers",rich);
        for(const auto& extra:std::vector<std::vector<std::string>>{{"--fullauto-pilot","32"},{"--fullauto-min-correction","32"},{"--fullauto-theta-start","9"},{"--analytic-facet-average"},{"--haar-alpha"},{"--orientation-pipeline"}}){
            auto bad=go;bad.insert(bad.end(),extra.begin(),extra.end());ExpectFailure("GO rejects unused "+extra[0],bad,"not used by GO fullauto");}
        for(const auto& flag:std::vector<std::string>{"--fullauto-resources","--fullauto-cutoffs","--fullauto-analytic-controls","--fullauto-local-orientations","--fullauto-depth-sharing"}){
            auto bad=go;bad.insert(bad.end(),{flag,"on"});ExpectFailure("GO rejects active "+flag,bad,"must be off for GO fullauto");
            auto valid=go;valid.insert(valid.end(),{flag,"off"});ExpectSuccess("GO explicit off "+flag,valid);}
        auto preset=go;preset.insert(preset.end(),{"--cutoff-profile","balanced"});ExpectSuccess("GO fullauto accepts audited balanced",preset);
        auto unaudited=preset;unaudited.insert(unaudited.end(),{"--fullauto-final-checks","off"});ExpectFailure("GO balanced requires its audit",unaudited,"requires final physics checks");
        auto mirrorGo=go;mirrorGo.insert(mirrorGo.end(),{"--fullauto-mirror","on"});ExpectSuccess("GO supported mirror reconstruction",mirrorGo);
        auto phi=go;phi.insert(phi.end(),{"--phi-points","4"});ExpectFailure("GO analytic alpha rejects phi sampling",phi,"phi-points must be 1");
        auto grid=go;grid.insert(grid.end(),{"--scattering-grid","170","180","1","10"});ExpectFailure("GO fullauto rejects partial bins",grid,"requires --scattering-grid");
        for(const std::string count:{"0","9"}){auto bad=go;bad.insert(bad.end(),{"--fullauto-cpu-workers",count});ExpectFailure("GO CPU worker count "+count,bad,"count in 1..8");}
        auto direct=std::vector<std::string>{"--method","go","--backend","cpu","--particle","1",".2",".1","--ri","1.31","0","--wavelength-um","1","--sobol-seed","32","11","--sobol-offset","32","--go-fullauto-worker","--symmetry","1","1"};
        ExpectSuccess("GO exact Sobol offset worker",direct);
        auto gpu=go;gpu[3]="cuda";ExpectFailureForBuild("GO fullauto remains CPU",gpu,false,true,"geometrical optics does not use the CUDA");
    }
    {
        auto automatic=std::vector<std::string>{"--method","po","--backend","cpu","--particle","1",".2",".1","--ri","1.31","0","--wavelength-um","1","--fullauto",".01"};
        auto model=automatic;model.insert(model.end(),{"--fullauto-initial-model","empirical","--fullauto-depth-pilot","512","--fullauto-depth-order","sampling-first"});ExpectSuccess("empirical size hint and cheap startup tuning",model);
        auto oldmodel=automatic;oldmodel.insert(oldmodel.end(),{"--fullauto-initial-model","xi","--fullauto-depth-order","depth-first"});ExpectSuccess("explicit legacy proxy and depth-first order",oldmodel);
        auto badmodel=automatic;badmodel.insert(badmodel.end(),{"--fullauto-initial-model","bad"});ExpectFailure("invalid initial model",badmodel,"expects empirical or xi");
        auto search=automatic;search.insert(search.end(),{"--fullauto-depth-search","on","--fullauto-depth-start","6","--fullauto-depth-max","18"});ExpectSuccess("automatic physical depth search",search);
        auto fixed=automatic;fixed.insert(fixed.end(),{"--max-reflections","8","--fullauto-depth-search","off"});ExpectSuccess("explicit depth remains fixed",fixed);
        auto share=search;share.insert(share.end(),{"--fullauto-depth-percent","32.5"});
        ExpectSuccess("custom depth share",share);
        for(const char* x:{"0","-1","60.01"}){
            share.back()=x;ExpectFailure("invalid depth share",share,"depth");
        }
        auto fixedShare=fixed;fixedShare.insert(fixedShare.end(),{"--fullauto-depth-percent","25"});
        ExpectFailure("fixed depth rejects share",fixedShare,"automatic depth");
        auto conflict=fixed;conflict.back()="on";ExpectFailure("explicit depth rejects forced search",conflict,"explicit max-reflections fixes depth");
        for(const auto& extra:std::vector<std::vector<std::string>>{{"--fullauto-depth-start","19"},{"--fullauto-depth-max","29"},{"--fullauto-depth-search","auto"}}){auto bad=automatic;bad.insert(bad.end(),extra.begin(),extra.end());ExpectFailure("invalid depth setting "+extra[0],bad,"depth");}
        auto unused=fixed;unused.insert(unused.end(),{"--fullauto-depth-max","18"});ExpectFailure("fixed depth rejects unused ceiling",unused,"unused with explicit");
    }
    ExpectFailure("fullauto budget invalid", {
        "--method", "po", "--particle", "1", "1", "1", "--ri", "1.31", "0",
        "-w", "1", "--fullauto", "0", "--backend", "cpu"
    }, "must be in (0, 1)");
    ExpectFailure("fullauto settings require native mode", {
        "--method", "po", "--particle", "1", "1", "1", "--ri", "1.31", "0",
        "-w", "1", "--sobol", "32", "--fullauto-pilot", "16", "--backend", "cpu"
    }, "requires --fullauto");
    ExpectSuccess("alpha quadrature aliases", {
        "--method", "po",
        "--particle", "1", "10", "10",
        "--refractive-index", "1.31", "0",
        "--wavelength-um", "0.532",
        "--max-reflections", "6",
        "--sobol", "64",
        "--scattering-grid", "0", "180", "12", "24",
        "--adaptive-alpha", "0.1",
        "--max-alpha-points", "600",
        "--backend", "cpu"
    });

    ExpectSuccess("dependency order is irrelevant", {
        "--method", "go",
        "--resize-dmax-um", "10",
        "--particle-file", "/dev/null",
        "--refractive-index", "1.31", "0",
        "--wavelength-um", "0.532",
        "--fixed-orientation", "0", "0",
        "--scattering-grid", "0", "180", "12", "24",
        "--backend", "cpu"
    });

    std::vector<std::string> missingMethod = CanonicalBase();
    missingMethod.erase(missingMethod.begin(), missingMethod.begin() + 2);
    ExpectFailure("missing method", missingMethod,
                  "calculation method is missing");

    std::vector<std::string> twoMethods = LegacyBase();
    twoMethods.insert(twoMethods.begin() + 1, "--go");
    ExpectFailure("conflicting methods", twoMethods,
                  "calculation method is ambiguous");

    std::vector<std::string> twoOrientations = CanonicalBase();
    twoOrientations.insert(twoOrientations.end(), {"--sobol", "64"});
    ExpectFailure("conflicting orientations", twoOrientations,
                  "orientation mode is ambiguous");

    std::vector<std::string> twoGeometries = CanonicalBase();
    twoGeometries.insert(twoGeometries.end(), {
        "--force-convex", "--forced_nonconvex"
    });
    ExpectFailure("conflicting geometry", twoGeometries,
                  "geometry classification is ambiguous");

    std::vector<std::string> twoThetaGrids = CanonicalBase();
    twoThetaGrids.insert(twoThetaGrids.end(), {
        "--auto-theta-grid", "0.05"
    });
    ExpectFailure("conflicting theta grids", twoThetaGrids,
                  "theta grid is ambiguous");

    std::vector<std::string> nanWavelength = CanonicalBase();
    for (size_t i = 0; i + 1 < nanWavelength.size(); ++i)
        if (nanWavelength[i] == "--wavelength-um")
            nanWavelength[i + 1] = "nan";
    ExpectFailure("NaN rejected", nanWavelength,
                  "expects a finite number");

    std::vector<std::string> badCutoff = CanonicalBase();
    badCutoff.insert(badCutoff.end(), {"--beam-cutoff", "1.1"});
    ExpectFailure("relative cutoff range", badCutoff,
                  "must be in [0, 1]");

    std::vector<std::string> badAreaRatio = CanonicalBase();
    badAreaRatio.insert(badAreaRatio.end(), {"--beam-area-ratio", "0.5"});
    ExpectFailure("beam area ratio range", badAreaRatio, "at least 1");

    std::vector<std::string> badProfile = CanonicalBase();
    badProfile.insert(badProfile.end(), {"--cutoff-profile", "turbo"});
    ExpectFailure("unknown cutoff profile", badProfile,
                  "unknown --cutoff-profile");

    std::vector<std::string> profileConflict = CanonicalBase();
    profileConflict.insert(profileConflict.end(), {
        "--cutoff-profile", "safe", "--trace-cutoff-importance", "1e-8"
    });
    ExpectFailure("cutoff profile conflict", profileConflict,
                  "cannot be combined");

    std::vector<std::string> profileOff = CanonicalBase();
    profileOff.insert(profileOff.end(), {"--cutoff-profile", "off"});
    ExpectSuccess("cutoff profile off", profileOff);

    std::vector<std::string> traceRetry = CanonicalBase();
    traceRetry.insert(traceRetry.end(), {
        "--trace-max-beams", "50000",
        "--trace-limit-retries", "3",
        "--trace-retry-factor", "10"
    });
    ExpectSuccess("adaptive trace-limit retry", traceRetry);

    std::vector<std::string> badTraceRetryFactor = CanonicalBase();
    badTraceRetryFactor.insert(badTraceRetryFactor.end(), {
        "--trace-max-beams", "50000", "--trace-limit-retries", "3",
        "--trace-retry-factor", "1"
    });
    ExpectFailure("trace retry factor range", badTraceRetryFactor,
                  "must exceed 1");

    std::vector<std::string> retryWithoutLimit = CanonicalBase();
    retryWithoutLimit.insert(retryWithoutLimit.end(), {
        "--trace-limit-retries", "2"
    });
    ExpectFailure("trace retry requires limit", retryWithoutLimit,
                  "requires a positive --trace-max-beams");

    std::vector<std::string> factorWithoutRetry = CanonicalBase();
    factorWithoutRetry.insert(factorWithoutRetry.end(), {
        "--trace-retry-factor", "4"
    });
    ExpectFailure("trace retry factor requires retries", factorWithoutRetry,
                  "requires --trace-limit-retries above zero");

    std::vector<std::string> saveGeometry = CanonicalBase();
    saveGeometry.insert(saveGeometry.end(), {
        "--save-geometry", "saved.particle"
    });
    ExpectSuccess("save geometry option", saveGeometry);

    std::vector<std::string> badFftFactor = CanonicalBase();
    badFftFactor.insert(badFftFactor.end(), {"--fft-factor", "65"});
    ExpectFailure("FFT factor range", badFftFactor, "from 1 to 64");

    std::vector<std::string> badFftTolerance = CanonicalBase();
    badFftTolerance.insert(badFftTolerance.end(), {"--fft-tolerance", "1"});
    ExpectFailure("FFT tolerance range", badFftTolerance, "in (0, 1)");

    std::vector<std::string> fftCuda = CanonicalBase();
    for (size_t i = 0; i + 1 < fftCuda.size(); ++i)
    {
        if (fftCuda[i] == "--fixed-orientation")
        {
            fftCuda.erase(fftCuda.begin() + i, fftCuda.begin() + i + 3);
            fftCuda.insert(fftCuda.end(), {"--sobol", "16"});
            break;
        }
    }
    for (size_t i = 0; i + 1 < fftCuda.size(); ++i)
        if (fftCuda[i] == "--backend")
            fftCuda[i + 1] = "cuda";
    fftCuda.insert(fftCuda.end(), {
        "--fft-factor", "3", "--fft-tolerance", "0.02"
    });
    ExpectSuccessForBuild("explicit FFT controls", fftCuda, true, true);

    {auto command=CanonicalBase();command.insert(command.end(),{"--po-prepare-threads","0"});ExpectFailure("zero PO preparation threads",command,"must be at least 1");}
    const IntegralCharacteristics absorbing = ComputeIntegralCharacteristics(
        IntegralMethod::PhysicalOptics, 100.0, 150.0, 170.0,
        true, true, 0.002);
    if (std::fabs(absorbing.cAbs - 20.0) > 1e-12
        || std::fabs(absorbing.qExt - 1.7) > 1e-12
        || std::fabs(absorbing.cScaErrorEstimateRel - 0.002) > 1e-12)
        FailTest("absorbing integral balance",
                 "shared characteristics formula is inconsistent");
    else
        Pass("absorbing integral balance");

    const IntegralCharacteristics goAbsorbing = ComputeIntegralCharacteristics(
        IntegralMethod::GeometricalOptics, 100.0, 80.0, 0.0,
        false, true, std::numeric_limits<double>::quiet_NaN());
    if (std::fabs(goAbsorbing.cExt - 100.0) > 1e-12
        || std::fabs(goAbsorbing.cSca - 80.0) > 1e-12
        || std::fabs(goAbsorbing.cAbs - 20.0) > 1e-12)
        FailTest("GO integral balance",
                 "GO characteristics do not use projected-area balance");
    else
        Pass("GO integral balance");

    const std::string compactLog = FormatIntegralCharacteristicsLog(
        absorbing, "full");
    if (compactLog.find("legacy") != std::string::npos
        || compactLog.find("C_abs_GO") != std::string::npos
        || compactLog.find("C_ext_OT") != std::string::npos)
        FailTest("compact integral log", "alternate definitions leaked into output");
    else
        Pass("compact integral log");

    const auto partial = ComputeIntegralCharacteristics(IntegralMethod::PhysicalOptics,
        100., .01, 170., true, false, .002, false);
    const auto partialAbs = ComputeIntegralCharacteristics(IntegralMethod::PhysicalOptics,
        100., .01, 170., true, true, .002, false);
    const auto badFull = ComputeIntegralCharacteristics(IntegralMethod::PhysicalOptics,
        100., .01, 170., true, false, .002, true);
    if(IntegralCharacteristicsStatus(partial,"full")!="partial_angular_integral"
       ||partial.cScaErrorEstimateRel!=.002||std::isfinite(partialAbs.cAbs)
       ||IntegralCharacteristicsStatus(badFull,"full")!="check_csca_integration"
       ||FormatIntegralCharacteristicsLog(partial,"full").find("WARNING:")!=std::string::npos
       ||HasFullAngularCoverage({0.,.2})||!HasFullAngularCoverage({0.,M_PI/2,M_PI}))
        FailTest("partial angular integral", "partial grids mistaken for failed full-sphere closure");
    else Pass("partial angular integral");
    if(IntegralCharacteristicsStatus(partial,"fullauto_final")!="partial_angular_integral"
       ||IntegralCharacteristicsStatus(partialAbs,"fullauto_intermediate")!="partial_angular_integral"
       ||FormatIntegralCharacteristicsLog(partial,"fullauto_final").find("partial_integral_error_rel=")==std::string::npos)
        FailTest("fullauto integral labels", "fullauto summary mistaken for no-shadow output or partial error mislabeled");
    else Pass("fullauto integral labels");

    const std::vector<double> theta = {
        0.0, M_PI/4.0, M_PI/2.0, 3.0*M_PI/4.0, M_PI
    };
    const std::vector<double> constantM11(theta.size(), 1.0);
    const double quadratureError = EstimateAngularIntegralRelativeError(
        theta, constantM11, 4.0*M_PI);
    if (!std::isfinite(quadratureError) || quadratureError > 1e-12)
        FailTest("Csca quadrature estimate",
                 "constant angular integral should be exact");
    else
        Pass("Csca quadrature estimate");

    std::vector<std::string> badAdaptiveTolerance = CanonicalBase();
    for (size_t i = 0; i + 2 < badAdaptiveTolerance.size(); ++i)
    {
        if (badAdaptiveTolerance[i] == "--fixed-orientation")
        {
            badAdaptiveTolerance.erase(badAdaptiveTolerance.begin() + i,
                                       badAdaptiveTolerance.begin() + i + 3);
            badAdaptiveTolerance.insert(badAdaptiveTolerance.end(),
                                        {"--adaptive-orientations", "1.2"});
            break;
        }
    }
    ExpectFailure("adaptive tolerance range", badAdaptiveTolerance,
                  "must be in (0, 1)");

    std::vector<std::string> smallThetaLimit = CanonicalBase();
    for (size_t i = 0; i + 2 < smallThetaLimit.size(); ++i)
    {
        if (smallThetaLimit[i] == "--fixed-orientation")
        {
            smallThetaLimit.erase(smallThetaLimit.begin() + i,
                                  smallThetaLimit.begin() + i + 3);
            smallThetaLimit.insert(smallThetaLimit.end(), {"--sobol", "16"});
            break;
        }
    }
    for (size_t i = 0; i + 4 < smallThetaLimit.size(); ++i)
    {
        if (smallThetaLimit[i] == "--scattering-grid")
        {
            smallThetaLimit.erase(smallThetaLimit.begin() + i,
                                  smallThetaLimit.begin() + i + 5);
            break;
        }
    }
    smallThetaLimit.insert(smallThetaLimit.end(), {
        "--auto-theta-grid", "0.1", "--max-theta-points", "16"
    });
    ExpectFailure("adaptive theta safety limit", smallThetaLimit,
                  "must be at least 17");

    std::vector<std::string> missingFile = CanonicalBase();
    missingFile.erase(missingFile.begin() + 2, missingFile.begin() + 6);
    missingFile.insert(missingFile.begin() + 2, {
        "--particle-file", "/definitely/not/a/particle.dat"
    });
    ExpectFailure("missing input file", missingFile,
                  "cannot read --particle-file");

    std::vector<std::string> duplicateAlias = CanonicalBase();
    duplicateAlias.insert(duplicateAlias.end(), {"--ri", "1.31", "0"});
    ExpectFailure("canonical plus legacy duplicate", duplicateAlias,
                  "duplicate option");

    std::vector<std::string> typo = CanonicalBase();
    typo.insert(typo.end(), {"--therads", "4"});
    ExpectFailure("unknown flag suggestion", typo,
                  "Did you mean");

    std::vector<std::string> emptyThetaFile = CanonicalBase();
    for (size_t i = 0; i + 4 < emptyThetaFile.size(); ++i)
    {
        if (emptyThetaFile[i] == "--scattering-grid")
        {
            emptyThetaFile.erase(emptyThetaFile.begin() + i,
                                 emptyThetaFile.begin() + i + 5);
            emptyThetaFile.insert(emptyThetaFile.end(), {
                "--theta-grid-file", "/dev/null"
            });
            break;
        }
    }
    ExpectFailure("empty theta file", emptyThetaFile,
                  "at least two distinct theta values");

    std::vector<std::string> goUnsupported = CanonicalBase();
    goUnsupported[1] = "go";
    for (size_t i = 0; i + 2 < goUnsupported.size(); ++i)
    {
        if (goUnsupported[i] == "--fixed-orientation")
        {
            goUnsupported.erase(goUnsupported.begin() + i,
                                goUnsupported.begin() + i + 3);
            goUnsupported.insert(goUnsupported.end(), {"--hammersley", "64"});
            break;
        }
    }
    ExpectFailure("unsupported GO orientation", goUnsupported,
                  "not implemented for GO");

    std::vector<std::string> goIncoherent = CanonicalBase();
    goIncoherent[1] = "go";
    goIncoherent.push_back("--incoherent");
    ExpectFailure("GO rejects ignored incoherent mode", goIncoherent,
                  "not consumed by the GO implementation");

    std::vector<std::string> goBeamCutoff = CanonicalBase();
    goBeamCutoff[1] = "go";
    goBeamCutoff.insert(goBeamCutoff.end(), {"--beam-cutoff", "0.01"});
    ExpectFailure("GO rejects ignored output-beam cutoff", goBeamCutoff,
                  "implemented only by PO diffraction");

    ExpectSuccess("fixed reflection depth does not constrain theta search", {
        "--method", "po", "--particle", "1", "1", "1",
        "--refractive-index", "1.31", "0", "--wavelength-um", "10",
        "--max-reflections", "1", "--sobol", "16",
        "--auto-theta-grid", "0.1", "--backend", "cpu"
    });

    ExpectSuccess("diffraction-limit latitude grid flags work together", {
        "--method", "po", "--particle", "10", "1", "0.7", "43.4",
        "--refractive-index", "1.3116", "0", "--wavelength-um", "0.532",
        "--max-reflections", "1", "--diffraction-grid", "8",
        "--diffraction-limit-grid", "1", "--latitude-phi-grid",
        "--backend", "cpu"
    });
    ExpectSuccess("unified diffraction sampling accepts individual overrides", {
        "--method", "po", "--particle", "10", "1", "0.7", "43.4",
        "--refractive-index", "1.3116", "0", "--wavelength-um", "0.532",
        "--max-reflections", "1", "--diffraction-sampling", "2",
        "--orientation-diffraction-sampling", "4",
        "--scattering-diffraction-sampling", "1",
        "--latitude-phi-grid", "--backend", "cpu"
    });
    ExpectSuccess("symmetry-reduced SO3 accepts diffraction latitude grid", {
        "--method", "po", "--particle", "10", "1", "0.7", "43.4",
        "--refractive-index", "1.3116", "0", "--wavelength-um", "0.532",
        "--max-reflections", "1", "--so3-quaternion", "64",
        "--scattering-diffraction-sampling", "1", "--latitude-phi-grid",
        "--symmetry", "2", "6", "--backend", "cpu"
    });
    ExpectSuccess("symmetry-reduced SO3 accepts mirror gamma", {
        "--method", "po", "--particle", "10", "1", "0.7", "43.4",
        "--refractive-index", "1.3116", "0", "--wavelength-um", "0.532",
        "--max-reflections", "1", "--so3-quaternion", "64",
        "--scattering-grid", "0", "180", "12", "4",
        "--mirror-gamma", "--backend", "cpu"
    });
    ExpectSuccess("symmetry-reduced SO3 accepts paired mirror audit", {
        "--method", "po", "--particle", "10", "1", "0.7", "43.4",
        "--refractive-index", "1.3116", "0", "--wavelength-um", "0.532",
        "--max-reflections", "1", "--so3-quaternion", "64",
        "--scattering-grid", "0", "180", "12", "4",
        "--so3-mirror-audit", "--backend", "cpu"
    });
    ExpectFailure("paired mirror audit rejects an odd count", {
        "--method", "po", "--particle", "10", "1", "0.7", "43.4",
        "--refractive-index", "1.3116", "0", "--wavelength-um", "0.532",
        "--max-reflections", "1", "--so3-quaternion", "63",
        "--scattering-grid", "0", "180", "12", "4",
        "--so3-mirror-audit", "--backend", "cpu"
    }, "requires an even");
    ExpectFailure("paired mirror audit rejects mirror reconstruction", {
        "--method", "po", "--particle", "10", "1", "0.7", "43.4",
        "--refractive-index", "1.3116", "0", "--wavelength-um", "0.532",
        "--max-reflections", "1", "--so3-quaternion", "64",
        "--scattering-grid", "0", "180", "12", "4",
        "--so3-mirror-audit", "--mirror-gamma", "--backend", "cpu"
    }, "cannot be combined");
    ExpectSuccess("full SO3 quaternion audit remains available", {
        "--method", "po", "--particle", "10", "1", "0.7", "43.4",
        "--refractive-index", "1.3116", "0", "--wavelength-um", "0.532",
        "--max-reflections", "1", "--so3-full-quaternion", "64",
        "--scattering-grid", "0", "180", "12", "4",
        "--backend", "cpu"
    });
    ExpectFailure("symmetry-reduced SO3 rejects one explicit phi point", {
        "--method", "po", "--particle", "10", "1", "0.7", "43.4",
        "--refractive-index", "1.3116", "0", "--wavelength-um", "0.532",
        "--max-reflections", "1", "--so3-quaternion", "64",
        "--phi-points", "1", "--backend", "cpu"
    }, "requires NPHI >= 2");
    ExpectFailure("symmetry-reduced SO3 rejects a one-phi scattering grid", {
        "--method", "po", "--particle", "10", "1", "0.7", "43.4",
        "--refractive-index", "1.3116", "0", "--wavelength-um", "0.532",
        "--max-reflections", "1", "--so3-quaternion", "64",
        "--scattering-grid", "0", "180", "1", "4", "--backend", "cpu"
    }, "requires NPHI >= 2");
    ExpectFailure("unified diffraction sampling must be positive", {
        "--method", "po", "--particle", "10", "1", "0.7", "43.4",
        "--refractive-index", "1.3116", "0", "--wavelength-um", "0.532",
        "--max-reflections", "1", "--diffraction-sampling", "0",
        "--backend", "cpu"
    }, "must be finite and positive");
    ExpectFailure("new orientation sampling rejects legacy diffraction grid", {
        "--method", "po", "--particle", "10", "1", "0.7", "43.4",
        "--refractive-index", "1.3116", "0", "--wavelength-um", "0.532",
        "--max-reflections", "1", "--diffraction-sampling", "2",
        "--diffraction-grid", "2", "--backend", "cpu"
    }, "orientation mode is ambiguous");
    ExpectFailure("new scattering sampling rejects legacy factor", {
        "--method", "po", "--particle", "10", "1", "0.7", "43.4",
        "--refractive-index", "1.3116", "0", "--wavelength-um", "0.532",
        "--max-reflections", "1", "--diffraction-sampling", "2",
        "--diffraction-limit-grid", "0.5", "--backend", "cpu"
    }, "new and legacy diffraction scattering-grid controls");
    ExpectFailure("ring points do not alter unified diffraction sampling", {
        "--method", "po", "--particle", "10", "1", "0.7", "43.4",
        "--refractive-index", "1.3116", "0", "--wavelength-um", "0.532",
        "--max-reflections", "1", "--diffraction-sampling", "2",
        "--ring-points", "3", "--backend", "cpu"
    }, "legacy setting and does not affect");
    ExpectFailure("diffraction-limit factor must be positive", {
        "--method", "po", "--particle", "10", "1", "0.7", "43.4",
        "--refractive-index", "1.3116", "0", "--wavelength-um", "0.532",
        "--max-reflections", "1", "--diffraction-grid", "8",
        "--diffraction-limit-grid", "0", "--backend", "cpu"
    }, "must be finite and positive");
    ExpectFailure("diffraction-limit grid conflicts with explicit grid", {
        "--method", "po", "--particle", "10", "1", "0.7", "43.4",
        "--refractive-index", "1.3116", "0", "--wavelength-um", "0.532",
        "--max-reflections", "1", "--diffraction-grid", "8",
        "--scattering-grid", "0", "180", "120", "60",
        "--diffraction-limit-grid", "1", "--backend", "cpu"
    }, "theta grid is ambiguous");
    ExpectFailure("diffraction-limit grid rejects explicit phi override", {
        "--method", "po", "--particle", "10", "1", "0.7", "43.4",
        "--refractive-index", "1.3116", "0", "--wavelength-um", "0.532",
        "--max-reflections", "1", "--diffraction-grid", "8",
        "--diffraction-limit-grid", "1", "--phi-points", "120",
        "--backend", "cpu"
    }, "conflicts with the phi count");
    ExpectFailure("latitude grid rejects shared multi-size trace", {
        "--method", "po", "--particle", "10", "1", "0.7", "43.4",
        "--refractive-index", "1.3116", "0", "--wavelength-um", "0.532",
        "--max-reflections", "1", "--diffraction-grid", "8",
        "--diffraction-limit-grid", "1", "--latitude-phi-grid",
        "--multikeq", "1", "2", "2", "--backend", "cpu"
    }, "not yet implemented for a shared multi-size trace");

    std::vector<std::string> cudaOnCpu = CanonicalBase();
    for (size_t i = 0; i + 1 < cudaOnCpu.size(); ++i)
        if (cudaOnCpu[i] == "--backend")
            cudaOnCpu[i + 1] = "cuda";
    ExpectFailure("CUDA requested from CPU build", cudaOnCpu,
                  "built without CUDA support");

    ExpectFailureForBuild("fixed CUDA path is not silently ignored",
                          cudaOnCpu, true, true,
                          "currently uses only the CPU diffraction path");

    std::vector<std::string> hugePhi = CanonicalBase();
    hugePhi.insert(hugePhi.end(), {"--phi-points", "2147483647"});
    ExpectFailure("phi endpoint allocation overflow", hugePhi,
                  "required endpoint allocation");

    const std::string fastOrientations = WriteAdaptiveTestFile(
        "parallel_orientations.txt", "0 0\n60 90\n60 90\n");
    std::vector<std::string> fileParallel = {
        "--method", "po", "--particle", "1", "10", "10",
        "--refractive-index", "1.31", "0", "--wavelength-um", "0.532",
        "--orientation-file", fastOrientations, "--backend", "cpu",
        "--parallel-trace", "--threads", "4"
    };
    ExpectSuccess("parallel orientation-file tracing", fileParallel);
    fileParallel.push_back("--incoherent");
    ExpectSuccess("parallel incoherent orientation-file tracing", fileParallel);
    fileParallel.push_back("--deduplicate-orientations");
    ExpectSuccess("parallel duplicate orientation-file tracing", fileParallel);
    std::vector<std::string> invalidDedup = CanonicalBase();
    invalidDedup.push_back("--deduplicate-orientations");
    ExpectFailure("deduplication rejects fixed mode", invalidDedup,
                  "requires CPU PO --orientation-file");
    std::vector<std::string> cudaFileParallel = fileParallel;
    for (size_t i = 0; i + 1 < cudaFileParallel.size(); ++i)
        if (cudaFileParallel[i] == "--backend")
            cudaFileParallel[i + 1] = "cuda";
    ExpectFailureForBuild("parallel tracing rejects CUDA", cudaFileParallel,
                          true, true, "requires CPU PO --orientation-file");
    std::vector<std::string> invalidParallel = CanonicalBase();
    invalidParallel.push_back("--parallel-trace");
    ExpectFailure("parallel tracing rejects fixed mode", invalidParallel,
                  "requires CPU PO --orientation-file");

    std::vector<std::string> analytic = {
        "--method", "po", "--backend", "cpu", "--particle", "1", "10", "10",
        "--refractive-index", "1.31", "0", "--wavelength-um", ".532",
        "--max-reflections", "6", "--sobol-seed", "64", "42", "--analytic-backscatter"
    };
    ExpectSuccess("physical analytic backscatter control", analytic);
    auto analyticOrder=analytic;
    analyticOrder.insert(analyticOrder.end(),{"--analytic-return-order","2"});
    ExpectSuccess("longer physical return self terms",analyticOrder);
    auto tooDeepOrder=analytic;
    tooDeepOrder.insert(tooDeepOrder.end(),{"--analytic-return-order","3"});
    ExpectFailure("analytic order respects ray depth",tooDeepOrder,"beyond --max-reflections");
    auto missingControl=CanonicalBase();
    missingControl.insert(missingControl.end(),{"--analytic-return-order","2"});
    ExpectFailure("analytic order requires control",missingControl,"requires --analytic-backscatter");
    auto badOrder=analytic;
    badOrder.insert(badOrder.end(),{"--analytic-return-order","0"});
    ExpectFailure("analytic order positive range",badOrder,"must be in [1, 8]");
    auto fractionalOrder=analytic;
    fractionalOrder.insert(fractionalOrder.end(),{"--analytic-return-order","2.5"});
    ExpectFailure("analytic order rejects fractional values",fractionalOrder,"expects an integer");
    std::vector<std::string> analyticFixed = CanonicalBase();
    analyticFixed.push_back("--analytic-backscatter");
    ExpectFailure("analytic control rejects fixed orientation", analyticFixed,
                  "requires PO Sobol");
    for (const std::vector<std::string> &extra : {
        std::vector<std::string>{"--incoherent"},
        std::vector<std::string>{"--mirror-gamma"},
        std::vector<std::string>{"--auto-phi"},
        std::vector<std::string>{"--dmax-grid", "1", "2", "3"}
    })
    {
        auto invalid = analytic;
        invalid.insert(invalid.end(), extra.begin(), extra.end());
        const std::string expected = extra[0] == "--incoherent" ? "coherent beam" : "single size";
        ExpectFailure("analytic control rejects "+extra[0], invalid, expected);
    }
    auto absorbingAnalytic=analytic;
    for (size_t i=0; i+2<absorbingAnalytic.size(); ++i)
        if (absorbingAnalytic[i]=="--refractive-index") absorbingAnalytic[i+2]=".0018";
    ExpectFailure("analytic control rejects absorption", absorbingAnalytic,
                  "nonabsorbing real refractive index");
    auto cudaAnalytic=analytic;
    for (size_t i=0; i+1<cudaAnalytic.size(); ++i)
        if (cudaAnalytic[i]=="--backend") cudaAnalytic[i+1]="cuda";
    ExpectSuccessForBuild("analytic control supports CUDA",cudaAnalytic,true,true);

    std::vector<std::string> general={"--method","po","--backend","cpu","--particle","1","4","4",
        "--refractive-index","1.53",".0018","--wavelength-um",".532","--max-reflections","4",
        "--sobol-seed","64","42","--haar-alpha","--analytic-facet-average","--analytic-facet-samples"};
    ExpectSuccess("general analytic kernels with absorbing index and Haar alpha",general);
    auto cachedGeneral=general;cachedGeneral.insert(cachedGeneral.end(),{"--analytic-mean-cache","physical_means.cache"});
    ExpectSuccess("physical analytic means cache modifier",cachedGeneral);
    auto orphanCache=CanonicalBase();orphanCache.insert(orphanCache.end(),{"--analytic-mean-cache","physical_means.cache"});
    ExpectFailure("physical means cache requires analytic control",orphanCache,"require --analytic-facet-average");
    auto generalCuda=general;
    for(size_t i=0;i+1<generalCuda.size();++i)if(generalCuda[i]=="--backend")generalCuda[i+1]="cuda";
    ExpectSuccessForBuild("full Haar physical facet controls support CUDA",generalCuda,true,true);
    auto gaussian=general;gaussian.push_back("--analytic-azimuth-gaussian");
    ExpectSuccess("conditional Gaussian azimuth control",gaussian);
    auto gaussianCuda=generalCuda;gaussianCuda.push_back("--analytic-azimuth-gaussian");
    ExpectSuccessForBuild("conditional Gaussian azimuth supports CUDA",gaussianCuda,true,true);
    auto orphanGaussian=CanonicalBase();orphanGaussian.push_back("--analytic-azimuth-gaussian");
    ExpectFailure("Gaussian azimuth requires full Haar facet control",orphanGaussian,"require --analytic-facet-average");
    auto circular=general;circular.insert(circular.end(),{"--analytic-shadow-control","circular"});
    ExpectSuccess("circular analytic shadow",circular);
    auto badShadow=general;badShadow.insert(badShadow.end(),{"--analytic-shadow-control","fit_pdf"});
    ExpectFailure("general shadow validates physical model",badShadow,"unknown --analytic-shadow-control");
    auto missingHaar=general;
    missingHaar.erase(std::find(missingHaar.begin(),missingHaar.end(),"--haar-alpha"));
    ExpectFailure("general analytic mean rejects incomplete orientation measure",missingHaar,"full Haar orientations");
    auto fixedHaar=CanonicalBase();fixedHaar.push_back("--haar-alpha");
    ExpectFailure("Haar alpha rejects fixed mode",fixedHaar,"requires PO Sobol");
    auto orphanShadow=CanonicalBase();orphanShadow.insert(orphanShadow.end(),{"--analytic-shadow-control","off"});
    ExpectFailure("shadow model requires general control",orphanShadow,"require --analytic-facet-average");
    auto incoherentFacet=general;incoherentFacet.push_back("--incoherent");
    ExpectSuccess("facet self-intensity controls support incoherent PO",incoherentFacet);

    auto mirrorHaar=general;mirrorHaar.push_back("--mirror-gamma");
    ExpectSuccess("full Haar facet controls accept verified mirror reduction",mirrorHaar);
    auto pairedHaar=general;pairedHaar.push_back("--haar-mirror-audit");
    ExpectSuccess("paired Haar mirror audit",pairedHaar);
    auto badPaired=mirrorHaar;badPaired.push_back("--haar-mirror-audit");
    ExpectFailure("Haar mirror audit rejects reconstruction",badPaired,"cannot be combined");
    auto noHaarAudit=CanonicalBase();noHaarAudit.push_back("--haar-mirror-audit");
    ExpectFailure("Haar mirror audit requires Haar Sobol",noHaarAudit,"requires seeded Sobol");
    const std::vector<std::string> focused={"--method","po","--backend","cuda","--particle","10","1",".7","48.814",
        "--ri","1.3116","0","--wavelength-um",".532","--max-reflections","8","--fullauto",".04","--fullauto-hollow"};
    ExpectSuccessForBuild("focused hollow fullauto",focused,true,true);
    auto hollowRule=focused;
    hollowRule.insert(hollowRule.end(),{"--fullauto-hollow-rule","lattice"});
    ExpectSuccessForBuild("rank-one hollow fullauto",hollowRule,true,true);
    hollowRule.back()="sobol";
    ExpectSuccessForBuild("Sobol hollow fullauto",hollowRule,true,true);
    hollowRule.back()="invalid";
    ExpectFailureForBuild("unknown hollow rule",hollowRule,true,true,"--fullauto-hollow-rule");
    hollowRule.back()="auto";hollowRule.erase(hollowRule.end()-3);
    ExpectFailureForBuild("hollow rule without pilot",hollowRule,true,true,"requires --fullauto-hollow");
    auto noChecks=focused;noChecks.insert(noChecks.end(),{"--symmetry","2","6","--fullauto-symmetry-checks","off"});
    ExpectFailureForBuild("hollow profile needs verified symmetry",noChecks,true,true,"coherent CUDA");
    auto otherBody=focused;otherBody[5]="1";otherBody.erase(otherBody.begin()+8);
    ExpectFailureForBuild("focused sampling requires a hollow column",otherBody,true,true,"type 10");
    auto deep=focused;
    for(const char* limit:{"9","12","24","30"}){
        deep[15]=limit;
        ExpectSuccessForBuild("focused deep hollow fullauto",deep,true,true);
    }
    deep[15]="31";
    ExpectFailureForBuild("hollow depth cannot overflow the trace history",deep,true,true,"limit of 30");
    auto wrongDepth=focused;wrongDepth[15]="6";
    ExpectFailureForBuild("focused sampling requires a fixed depth",wrongDepth,true,true,"reflections 8");
    auto otherBackend=focused;otherBackend[3]="cpu";
    ExpectFailureForBuild("hollow acceleration needs CUDA",otherBackend,true,true,"coherent CUDA");
    auto badSampler=focused;badSampler.push_back("--incoherent");
    ExpectFailureForBuild("hollow pilot needs coherent fields",badSampler,true,true,"coherent CUDA");
    auto proposal=focused;proposal.resize(proposal.size()-3);
    proposal.insert(proposal.end(),{"--sobol-seed","32","13","--haar-alpha","--haar-focus",
        ".68,.53,.04,.05,.79,.64,.18,.23,4"});
    ExpectSuccessForBuild("frozen hollow proposal",proposal,true,true);
    proposal.back()="rank1-v1,"+proposal.back();
    ExpectSuccessForBuild("frozen lattice proposal",proposal,true,true);
    proposal.back()=".68,.53,.04,.05,.79,.64,.18,0,4";
    ExpectFailureForBuild("zero width in frozen hollow proposal",proposal,true,true,"invalid hollow-column");
    auto newMirror=std::vector<std::string>{"--method","po","--backend","cpu","--particle","1","10","3.1","--ri","1.3116","0","--wavelength-um",".532","--max-reflections","12","--fullauto",".01","--mirror-gamma"};
    ExpectSuccess("native fullauto accepts mirror verification",newMirror);
    newMirror.insert(newMirror.end(),{"--fullauto-mirror","off"});
    ExpectFailure("native mirror policy conflict",newMirror,"conflicts");
    auto orphanPolicy=CanonicalBase();orphanPolicy.insert(orphanPolicy.end(),{"--fullauto-mirror","auto"});
    ExpectFailure("mirror policy requires fullauto",orphanPolicy,"requires --fullauto");
    auto localAuto=std::vector<std::string>{"--method","po","--backend","cpu","--particle","1","1","1","--ri","1.3116","0","--wavelength-um","1","--max-reflections","4","--fullauto",".01","--fullauto-local-orientations","auto"};
    ExpectSuccess("cost gated local native fullauto",localAuto);
    {
        auto check=localAuto;
        check.insert(check.end(),{"--fullauto-go-check-range","150","180"});
        ExpectFailure("GO angular gate requires GO",check,"GO check range requires GO");
        auto pair=localAuto;
        pair.insert(pair.end(),{"--pair-control","64"});
        ExpectFailure("pair pilot requires prism azimuth",pair,"--pair-control needs --prism-azimuth");
        pair.insert(pair.end(),{"--prism-azimuth","--prism-backscatter"});
        ExpectSuccess("direct prism sampling with pair correction",pair);
        auto relocate=localAuto;
        relocate.insert(relocate.end(),{"--fullauto-relocate","check"});
        ExpectFailure("relocation needs explicit checkpoint resources",relocate,"Invalid certified relocation");
        for(const auto& option:std::vector<std::vector<std::string>>{
                {"--fullauto-extend-rounds","32"},{"--fullauto-check-resume"}}){
            auto mode=localAuto;
            mode.insert(mode.end(),option.begin(),option.end());
            ExpectFailure("reject missing checkpoint "+option.front(),mode,"require an existing PO memory checkpoint");
            mode.insert(mode.end(),{"--checkpoint","--output","resume-probe"});
            ExpectSuccess("resume argument "+option.front(),mode);
        }
        auto memory=localAuto;
        memory[3]="cuda";
        memory.insert(memory.end(),{"--fullauto-dispatch-host-mib","2048"});
        ExpectFailureForBuild("worker RAM requires explicit resume",memory,false,true,"requires a compatible CUDA PO resume");
        memory.insert(memory.end(),{"--fullauto-resume-compatible","/bin/true",
                      "--fullauto-dispatch-gpus","0","--fullauto-dispatch-threads","6"});
        ExpectSuccessForBuild("worker RAM limit for one GPU",memory,false,true);
    }
    for(const std::string flag:{"--fullauto-resources","--fullauto-rotation-symmetry","--fullauto-cutoffs"}){
        auto valid=localAuto;valid.insert(valid.end(),{flag,"auto"});ExpectSuccess("native tuning "+flag,valid);
        auto invalid=localAuto;invalid.insert(invalid.end(),{flag,"yes"});ExpectFailure("invalid tuning "+flag,invalid,"invalid policy");}
    auto gpuAuto=localAuto;gpuAuto[3]="cuda";gpuAuto.insert(gpuAuto.end(),{"--fullauto-gpus","auto"});
    try{ParseConfig(gpuAuto,false,true);Pass("native automatic visible GPUs");}catch(const std::exception& e){FailTest("native automatic visible GPUs",e.what());}
    auto badGpu=localAuto;badGpu[3]="cuda";badGpu.insert(badGpu.end(),{"--fullauto-gpus","0,0"});
    ExpectFailureForBuild("duplicate automatic GPU list",badGpu,false,true,"too many worker slots");
    auto sharedGpu=localAuto;sharedGpu[3]="cuda";
    sharedGpu.insert(sharedGpu.end(),{"--fullauto-resume-compatible","/bin/true","--fullauto-dispatch-gpus","0,0","--fullauto-dispatch-threads","6"});
    try{(void)ParseConfig(sharedGpu,false,true);Pass("two bounded dispatch workers on one GPU");}catch(const std::exception& ex){FailTest("two bounded dispatch workers",ex.what());}
    auto resumedQueue=sharedGpu;
    resumedQueue.insert(resumedQueue.end(),{"--fullauto-dispatch-pipeline","on","--fullauto-cutoff-upgrade","staged"});
    ExpectSuccessForBuild("resumed queue pipeline and staged cutoff",resumedQueue,false,true);
    auto joinedQueue=localAuto;
    joinedQueue[5]="3";
    joinedQueue.insert(joinedQueue.end(),{"--rosette-joined","--symmetry","2","2","--fullauto-layout","compact","--fullauto-storage","memory",
                                          "--fullauto-checkpoint-seconds","0","--fullauto-memory-mib","1024",
                                          "--fullauto-symmetry-checks","off","--no-text-reports"});
    ExpectSuccess("compact fullauto for joined rosettes",joinedQueue);
    auto retire=localAuto;
    retire.push_back("--fullauto-delete-checkpoint");
    ExpectFailure("retire requires a checkpoint",retire,"requires checkpointing");
    retire.push_back("--checkpoint");
    ExpectSuccess("explicitly retire after convergence",retire);
    retire.insert(retire.end(),{"--fullauto-checkpoint-seconds","0"});
    ExpectFailure("disabled recovery overrides shorthand",retire,"requires checkpointing");
    auto retireLegacy=localAuto;
    retireLegacy.insert(retireLegacy.end(),{"--checkpoint","--fullauto-delete-checkpoint","--fullauto-storage","legacy"});
    ExpectFailure("retire cannot target legacy storage",retireLegacy,"only for fullauto memory");
    auto tripleGpu=sharedGpu;*std::find(tripleGpu.begin(),tripleGpu.end(),"0,0")="0,0,0,0,0";
    ExpectFailureForBuild("five dispatch workers rejected",tripleGpu,false,true,"too many worker slots");
    auto unboundedGpu=sharedGpu;unboundedGpu.resize(unboundedGpu.size()-2);
    ExpectFailureForBuild("shared dispatch needs thread bound",unboundedGpu,false,true,"bounded CPU pool");
    for(const std::string flag:{"--threads","--po-prepare-threads","--analytic-mean-threads"}){
        auto resumeThreads=gpuAuto;
        resumeThreads.insert(resumeThreads.end(),{flag,"2","--fullauto-dispatch-threads","4"});
        ExpectFailureForBuild("fresh dispatch conflicts with "+flag,resumeThreads,false,true,"conflict with explicit thread flags");
        resumeThreads.insert(resumeThreads.end(),{"--fullauto-resume-compatible","/bin/true"});
        ExpectSuccessForBuild("compatible dispatch overrides saved "+flag,resumeThreads,false,true);
    }


    for(const std::string flag:{"--fullauto-ratio-accuracy","--fullauto-phi-recheck","--fullauto-polarization-controls","--fullauto-final-audit","--fullauto-physics-audit","--fullauto-depth-sharing"}){
        auto valid=localAuto;valid.insert(valid.end(),{flag,"on"});ExpectSuccess("native fullauto modifier "+flag,valid);
        auto invalid=localAuto;invalid.insert(invalid.end(),{flag,"maybe"});ExpectFailure("native fullauto invalid modifier "+flag,invalid,"expects on or off");}
    for(const std::string mode:{"auto","on","off"}){auto valid=localAuto;valid.insert(valid.end(),{"--fullauto-work-queue",mode});ExpectSuccess("native work queue "+mode,valid);}
    auto invalidQueue=localAuto;invalidQueue.insert(invalidQueue.end(),{"--fullauto-work-queue","maybe"});ExpectFailure("invalid native work queue",invalidQueue,"must be auto, on or off");
    auto queueNoCache=localAuto;queueNoCache.insert(queueNoCache.end(),{"--fullauto-work-queue","on","--fullauto-angular-cache","off"});ExpectFailure("queue requires angle cache",queueNoCache,"requires --fullauto-angular-cache on");
    auto joint=std::vector<std::string>{"--method","po","--backend","cpu","--particle","1","1","1","--ri","1.3116","0","--wavelength-um","1","--max-reflections","4","--sobol-seed","64","11","--haar-alpha","--paired-depth","2"};
    ExpectSuccess("coherent depth sharing CLI",joint);joint.back()="4";ExpectFailure("paired depth must be lower",joint,"LOWER <");
    // --phi-subrules: smaller azimuth rules from one request's cells. The
    // request count divided by each rule must be a power of two.
    const auto subrules=std::vector<std::string>{"--method","po","--backend","cpu","--particle","1","1","1","--ri","1.3116","0","--wavelength-um","1","--max-reflections","4","--sobol-seed","64","11","--haar-alpha","--phi-points","64"};
    {
        auto a=subrules;
        a.back()="1";
        a.push_back("--phi-fourier");
        ExpectSuccess("seeded Fourier mean",a);
        a.erase(std::find(a.begin(),a.end(),"--haar-alpha"));
        ExpectFailure("seeded Fourier needs Haar directions",a,"--haar-alpha");
    }
    for(const std::string good:{"1,2,4,8,16,32","32","8"}){auto a=subrules;a.insert(a.end(),{"--phi-subrules",good});ExpectSuccess("phi subrules "+good,a);}
    {auto a=subrules;a[a.size()-1]="48";a.insert(a.end(),{"--phi-subrules","3,6,12,24"});ExpectSuccess("phi subrules of 48",a);
     a.back()="16";ExpectFailure("phi subrule stride not a power of two",a,"power of two");}
    for(const std::string bad:{"64","0","3","8,4","2,,4","4,4","x"}){auto a=subrules;a.insert(a.end(),{"--phi-subrules",bad});ExpectFailure("invalid phi subrules "+bad,a,"--phi-subrules");}
    for(const auto& extra:std::vector<std::vector<std::string>>{{"--paired-depth","2"},{"--orientation-prefix-output","8"},
        {"--analytic-backscatter"},{"--no-shadow-output"},{"--haar-mirror-audit"}}){
        auto a=subrules;a.insert(a.end(),extra.begin(),extra.end());a.insert(a.end(),{"--phi-subrules","2"});
        ExpectFailure("phi subrules refuse "+extra[0],a,"--phi-subrules");}
    {auto a=subrules;a.erase(a.end()-2,a.end());a.insert(a.end(),{"--phi-subrules","2"});ExpectFailure("phi subrules need explicit phi points",a,"--phi-points");}
    {auto a=subrules;a.erase(std::find(a.begin(),a.end(),"--haar-alpha"));a.insert(a.end(),{"--phi-subrules","2"});ExpectFailure("phi subrules need Haar alpha",a,"--haar-alpha");}
    for(const std::string mode:{"auto","persistent","process"}){auto a=localAuto;a.insert(a.end(),{"--fullauto-workers",mode});ExpectSuccess("worker lifetime "+mode,a);}
    for(const std::string mode:{"auto","cpu","resident","hybrid"}){auto a=gpuAuto;a.insert(a.end(),{"--fullauto-trace-backend",mode});ExpectSuccessForBuild("GPU trace policy "+mode,a,false,true);}
    auto conflict=gpuAuto;conflict.insert(conflict.end(),{"--fullauto-trace-backend","resident","--po-trace-backend","hybrid"});ExpectFailureForBuild("conflicting trace choices",conflict,false,true,"conflicting explicit");
    auto cacheNegative=localAuto;cacheNegative.insert(cacheNegative.end(),{"--trace-cache-mib","-1"});ExpectFailure("negative trace cache",cacheNegative,"must not be negative");
    auto wrongBackend=localAuto;wrongBackend.insert(wrongBackend.end(),{"--po-trace-backend","hybrid"});ExpectFailure("CPU cannot select GPU tracing",wrongBackend,"requires --method po --backend cuda");
    // Release-interface coverage: fixed overrides, internal-worker guards and
    // newly merged extinction mode are checked by the real argument validator.
    for(const auto& extra:std::vector<std::vector<std::string>>{
        {"--fullauto-kernel-count","32"},{"--fullauto-max-rounds","8"},
        {"--fullauto-theta-range","170","180"},{"--fullauto-refine-window","170","176",".05"},
        {"--fullauto-theta-audit-count","32"},{"--fullauto-short-packets","off"},
        {"--fullauto-audit-angular","on"},{"--fullauto-final-checks","off"},
        {"--analytic-mean-threads","2"}}){
        auto a=localAuto;a.insert(a.end(),extra.begin(),extra.end());
        ExpectSuccess("release fullauto override "+extra[0],a);
    }
    for(const auto& extra:std::vector<std::vector<std::string>>{
        {"--analytic-mean-reference-grid","missing-grid.tsv"},
        {"--analytic-control-weights","missing-weights.tsv"},
        {"--so3-rule","missing-rule.tsv"},{"--verified-rotation-symmetry"},
        {"--haar-rotation-audit","gamma"},{"--orientation-prefix-output","8"},
        {"--profile-phases"},{"--extinction-only"}}){
        auto a=CanonicalBase();a.insert(a.end(),extra.begin(),extra.end());
        ExpectFailure("release rejects incompatible fixed mode "+extra[0],a,"");
    }
    for(const std::string workers:{"1","2","4"}){
        auto a=localAuto;a[3]="cuda";a.insert(a.end(),{"--fullauto-gpu-workers",workers,"--fullauto-dispatch-threads","3"});
        ExpectSuccessForBuild("GPU workers accepted "+workers,a,false,true);
    }
    for(const std::string workers:{"0","3","5","-1"}){
        auto a=localAuto;a[3]="cuda";a.insert(a.end(),{"--fullauto-gpu-workers",workers,"--fullauto-dispatch-threads","3"});
        ExpectFailureForBuild("GPU workers count rejected "+workers,a,false,true,"must be 1, 2 or 4");
    }
    {auto a=localAuto;a[3]="cuda";a.insert(a.end(),{"--fullauto-gpu-workers","4"});
        ExpectFailureForBuild("GPU workers require bounded CPU",a,false,true,"require explicit dispatch threads");}
    {auto a=gpuAuto;a.insert(a.end(),{"--fullauto-gpu-workers","4","--fullauto-dispatch-threads","3"});
        ExpectFailureForBuild("GPU workers reject automatic devices",a,false,true,"require fixed GPU selection");}
    {auto a=localAuto;a.insert(a.end(),{"--fullauto-gpu-workers","1"});
        ExpectFailure("CPU cannot select GPU workers",a,"requires CUDA PO fullauto");}
    {auto a=sharedGpu;a.insert(a.end(),{"--fullauto-gpu-workers","1"});
        ExpectFailureForBuild("explicit single worker is not silently overridden",a,false,true,"conflict with compatible dispatch overrides");}
    {auto a=sharedGpu;*std::find(a.begin(),a.end(),"0,0")="0,0,0,0";
        ExpectSuccessForBuild("four compatible dispatch workers",a,false,true);}
    if (failures != 0)
    {
        std::cerr << failures << " CLI test(s) failed\n";
        return EXIT_FAILURE;
    }
    std::cout << "All CLI tests passed\n";
    return EXIT_SUCCESS;
}
