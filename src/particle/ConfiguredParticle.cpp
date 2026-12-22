#include "ConfiguredParticle.h"
#include "ArgPP.h"
#include "Bullet.h"
#include "BulletRosette.h"
#include "CertainAggregate.h"
#include "ConcaveHexagonal.h"
#include "Droxtal.h"
#include "HexagonalAggregate.h"
#include "global.h"
#include <cfloat>
#include <cmath>

enum class ParticleType : int
{
    Hexagonal = 1,
    Bullet = 2,
    BulletRosette = 3,
    Droxtal = 4,
    ConcaveHexagonal = 10,
    TiltedHexagonal = 11,
    HexagonalAggregate = 12,
    CertainAggregate = 999
};


std::unique_ptr<Particle> CreateConfiguredParticle(const ArgPP& args,
        const ::complex& refrIndex,double wave,std::string& additionalSummary)
{
    Particle *particle = nullptr;
    std::unique_ptr<Particle> particleOwner;


    additionalSummary += "Particle: ";

    if (args.IsCatched("pf"))
    {
        std::string filename = args.GetStringValue("pf", 0);
        particleOwner.reset(new Particle());
        particle = particleOwner.get();
        particle->SetFromFile(filename);
        particle->SetRefractiveIndex(refrIndex);

        double origDMax = particle->MaximalDimention();
        additionalSummary += "from file: " + filename + "\n";
        additionalSummary += "\tOriginal Dmax: " + std::to_string(origDMax);

        if (args.IsCatched("rs"))
        {
//            std::string dimension = args.GetStringValue("resize", 0);
            double newSize = args.GetDoubleValue("rs", 0);

//            if (dimension == "d")
//            {
                particle->Resize(newSize);
//            }
//            else if (dimension == "v")
//            {
//                double oldV = particle->Volume();
//                double ratio = newSize/oldV;
//                ratio = pow(ratio, 1.0/3);
//                particle->Scale(ratio);
//            }
        }

        double newDMax = particle->MaximalDimention();
        additionalSummary += ", new Dmax: " + std::to_string(newDMax)
                + ", resize factor: " + std::to_string(newDMax/origDMax) + '\n';
    }
    else
    {
        ParticleType type = (ParticleType)args.GetIntValue("p", 0);
        double height;
        double diameter;

        double sup;
        int num;

        switch (type)
        {
        case ParticleType::Hexagonal:
            height = args.GetDoubleValue("p", 1);
            diameter = args.GetDoubleValue("p", 2);
            particleOwner.reset(new Hexagonal(refrIndex, diameter, height));
            particle = particleOwner.get();
            break;
        case ParticleType::Bullet:
            height = args.GetDoubleValue("p", 1);
            diameter = args.GetDoubleValue("p", 2);
            sup = (diameter*sqrt(3)*tan(DegToRad(62)))/4;
            particleOwner.reset(new Bullet(refrIndex, diameter, height, sup));
            particle = particleOwner.get();
            break;
        case ParticleType::BulletRosette:
            height = args.GetDoubleValue("p", 1);
            diameter = args.GetDoubleValue("p", 2);
            sup = (args.GetArgNumber("p") == 4)
                    ? args.GetDoubleValue("p", 3)
                    : diameter*sqrt(3)*tan(DegToRad(62))/4;
            particleOwner.reset(new BulletRosette(refrIndex, diameter, height, sup, args.IsCatched("rosette_joined")));
            particle = particleOwner.get();
            break;
        case ParticleType::Droxtal:
            sup = args.GetDoubleValue(
                "p", args.GetArgNumber("p") == 2 ? 1 : 3);
            particleOwner.reset(new Droxtal(
                refrIndex, DegToRad(32.35), DegToRad(71.81), sup));
            particle = particleOwner.get();
            break;
//		case ParticleType::TiltedHexagonal:
//			sup = parser.argToValue<double>(vec[3]);
//			particle = new TiltedHexagonal(r, hh, ri, sup);
//			break;
        case ParticleType::ConcaveHexagonal:
            height = args.GetDoubleValue("p", 1);
            diameter = args.GetDoubleValue("p", 2);
            sup = args.GetDoubleValue("p", 3);
            particleOwner.reset(new ConcaveHexagonal(
                refrIndex, diameter, height, sup));
            particle = particleOwner.get();
            break;
        case ParticleType::HexagonalAggregate:
            height = args.GetDoubleValue("p", 1);
            diameter = args.GetDoubleValue("p", 2);
            num = args.GetIntValue("p", 3);
            particleOwner.reset(new HexagonalAggregate(
                refrIndex, diameter, height, num));
            particle = particleOwner.get();
            break;
        case ParticleType::CertainAggregate:
            sup = args.GetDoubleValue("p", 1);
            particleOwner.reset(new CertainAggregate(refrIndex, sup));
            particle = particleOwner.get();
            break;
        default:
            throw std::invalid_argument("unsupported particle type");
            break;
        }
    }

    if (args.IsCatched("k_eq"))
    {
        double targetKEq = args.GetDoubleValue("k_eq", 0);
        if (targetKEq <= 0)
        {
            std::cerr << "ERROR: --k_eq must be positive." << std::endl;
            throw std::runtime_error("cannot apply --k-eq to this particle");
        }
        if (wave <= 0)
        {
            std::cerr << "ERROR: --k_eq requires positive wavelength (-w)." << std::endl;
            throw std::runtime_error("cannot apply --k-eq to this particle");
        }

        double currentVolume = particle->Volume();
        double currentReq = (currentVolume > 0)
            ? pow(3.0 * currentVolume / (4.0 * M_PI), 1.0 / 3.0)
            : 0.0;
        if (currentReq <= DBL_EPSILON)
        {
            std::cerr << "ERROR: cannot apply --k_eq because current equivalent radius is zero.\n"
                      << "  Fix: use a closed particle with nonzero volume, or remove --k-eq."
                      << std::endl;
            throw std::runtime_error("cannot apply --k-eq to this particle");
        }

        double targetReq = targetKEq * wave / (2.0 * M_PI);
        double ratio = targetReq / currentReq;
        double oldDMax = particle->MaximalDimention();
        particle->Resize(oldDMax * ratio);
        additionalSummary += "\tResized by k_eq: target " + std::to_string(targetKEq)
                + ", old r_eq: " + std::to_string(currentReq)
                + ", new Dmax: " + std::to_string(particle->MaximalDimention())
                + ", resize factor: " + std::to_string(ratio) + "\n";
    }

    return particleOwner;
}
