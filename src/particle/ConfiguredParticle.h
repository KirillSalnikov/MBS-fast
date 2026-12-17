#pragma once
#include "Particle.h"
#include <memory>

class ArgPP;

// Shared geometry and volume normalization for the CLI and PO Jones workers.
std::unique_ptr<Particle> CreateConfiguredParticle(const ArgPP& args,
        const ::complex& refrIndex, double wave, std::string& additionalSummary);
