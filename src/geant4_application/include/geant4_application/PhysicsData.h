
#pragma once

#include <map>
#include <string>
#include <utility>
#include <vector>

namespace geant4_app {

/// A cross section of the user that replaces the one of a hadronic process.
struct UserCrossSection {
    std::string particle, process;
    int z = 0, a = 0;                    // a = 0: the whole element
    std::vector<double> energy, value;   // in Geant4's internal units; used inside this range only
    bool logarithmic = false;            // interpolation
    double factor = 1;                   // z = 0: multiply the cross section of the process instead
};

/// Asks the physics of the application for its data. Energies in MeV, needs an initialized
/// application.
class PhysicsData {
public:
    /// Set before the initialization.
    static std::vector<UserCrossSection> userCrossSections;
    /// Called for each thread by the physics list, after all other processes exist.
    static void ApplyUserCrossSections();

    /// Macroscopic cross sections in 1/cm by process.
    static std::map<std::string, std::vector<double>> CrossSections(const std::string& particle, const std::string& material, const std::vector<double>& energies);
    /// Electronic and nuclear stopping power in MeV/cm.
    static std::map<std::string, std::vector<double>> StoppingPowers(const std::string& particle, const std::string& material, const std::vector<double>& energies);
    /// Atoms per cm3 and density in g/cm3.
    static std::pair<double, double> MaterialDensities(const std::string& material);

    /// Lets a hadronic process happen n times and counts what comes out: products by name and
    /// number, without photons and electrons.
    static std::map<std::map<std::string, int>, long> SampleReactions(const std::string& particle, const std::string& process, const std::string& material, double energy, long n);

    struct Decay {
        double halfLife = 0;                                   // s; infinite if stable
        std::vector<std::pair<std::string, double>> daughters; // with their probabilities
    };
    /// Decay of a nuclide in its ground state or a level. Levels with half-lives below the
    /// shortest one (in s) are passed through, following their gamma transitions.
    static Decay DecayOf(const std::string& nuclide, double shortest);
};

}// namespace geant4_app
