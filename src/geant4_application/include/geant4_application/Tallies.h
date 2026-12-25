
#pragma once

#include <G4Step.hh>
#include <G4Track.hh>

#include <map>
#include <string>
#include <unordered_map>
#include <vector>

namespace geant4_app {

/// What to add up during a run, in Geant4's internal units.
struct TallyDefinition {
    enum class Kind { Fluence,
                      PulseHeight,
                      Nuclides };
    Kind kind;
    std::string volume;                               // physical or logical name
    bool daughters = false;                           // include the volumes inside of it
    std::vector<std::string> particles;               // Fluence: empty for all
    std::vector<double> edges;                        // energy bins; empty: one bin for everything
    std::vector<double> responseEnergy, responseValue;// Fluence: weight by this function of energy
    bool logarithmic = true;                          // interpolation of the response
    double size = 0;                                  // volume for the fluence; 0: that of the geometry
};

/// Sums over the events of a run. Errors come from the squares of what each event adds.
struct TallyResult {
    std::vector<double> sum, squares;
    std::map<std::string, std::pair<double, double>> nuclides;
    double size = 0;
    long events = 0;
};

/// Adds up tallies in one thread.
class TallyRecorder {
public:
    TallyRecorder();
    void BeginEvent();
    void TrackBegin(const G4Track* track);
    void Step(const G4Step* step);
    void EndEvent();
    /// Adds what this thread has to the results of the run. Not thread safe.
    void Merge();

    static bool Any() { return !definitions.empty(); }

    static std::map<std::string, TallyDefinition> definitions;
    static std::map<std::string, TallyResult> results;// of the last run
    /// Called on the master at the start of a run: finds the volumes and clears the results.
    static void Prepare();

private:
    struct Local {
        const TallyDefinition* definition = nullptr;
        TallyResult total;
        std::vector<double> event;// by bin (fluence) or by branch (pulse height)
        std::vector<int> touched;
        std::map<std::string, double> eventNuclides;
    };
    void AddPulseHeight(Local& tally);
    /// Deposits in all volumes that a branch can lead to, with their probabilities.
    std::vector<std::pair<double, double>> Deposits(const Local& tally, int branch) const;

    std::vector<Local> tallies;
    static std::unordered_map<const G4VPhysicalVolume*, std::vector<int>> byVolume;// indices of tallies
};

}// namespace geant4_app
