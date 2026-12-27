#pragma once

#include <initializer_list>
#include <string>
#include <vector>

class ArgPP;

struct CliOptionSpec
{
    CliOptionSpec(const char *keyValue,
                  const char *canonicalValue,
                  char valueCountValue,
                  const char *valueSyntaxValue,
                  const char *sectionValue,
                  const char *descriptionValue,
                  bool debugOnlyValue = false,
                  std::initializer_list<const char *> extraAliases = {});

    std::string key;
    std::string canonical;
    char valueCount;
    std::string valueSyntax;
    std::string section;
    std::string description;
    bool debugOnly;
    std::vector<std::string> aliases;
};

const std::vector<CliOptionSpec> &GetCliOptionSpecs();
const CliOptionSpec *FindCliOptionSpec(const std::string &keyOrAlias);
std::string CliCanonicalFlag(const std::string &keyOrAlias);
// The worker hands the controller a single cell containing the azimuth mean.
bool UsesIntegratedPhi(const ArgPP &args);
// fullauto checks every registered option; unknown/unused settings are rejected.
const char *FullAutoOptionPolicy(const std::string &key);
void RegisterCliOptions(ArgPP &parser);
void PrintGeneratedHelp(bool includeDebugOptions);

