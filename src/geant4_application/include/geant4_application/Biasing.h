
#pragma once

#include <G4ParticleChange.hh>
#include <G4Step.hh>
#include <G4VProcess.hh>
#include <G4VUserTrackInformation.hh>
#include <G4WrapperProcess.hh>

#include <map>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>

class G4VPhysicalVolume;

namespace geant4_app {

/// Which copies of split particles belong to the same possible course of an event.
///
/// When a particle is split into n copies, exactly one of them would exist in reality. The
/// copies start one branch each; what happens in different branches must not be added up in
/// one event. Only recorded while there are pulse-height tallies, which need it. They switch
/// off Russian roulette, which would leave events with missing particles.
class Branches {
public:
    struct Split {
        int first, n;// the branches of the copies: first, ..., first + n - 1
    };
    /// Set between runs only.
    static bool active;

    static void Reset();
    /// Splits happened in a branch.
    static const std::vector<Split>& In(int branch);
    static int Count();
    /// Starts n new branches in a branch and returns the first of them.
    static int Add(int branch, int n);
};

/// What biasing has to know about a track. Secondaries inherit it.
class TrackInfo : public G4VUserTrackInformation {
public:
    explicit TrackInfo(double primaryWeight) : primaryWeight(primaryWeight) {}
    /// Information for a copy or a secondary that starts in this branch.
    TrackInfo* Inherit(int newBranch) const {
        auto* info = new TrackInfo(*this);
        info->branch = info->stepBranch = newBranch;
        info->survivor = false;
        return info;
    }
    int branch = 0;       // from now on
    int stepBranch = 0;   // during the current step
    double primaryWeight; // weight of the primary that this track comes from
    double importance = 1;// of the last volume that has one
    // What each biased process has left of the particle, by its number; 1 if not listed.
    std::vector<double> shares;
    bool survivor = false;// the rest of a particle that interacted, not a new one

    double Share(std::size_t i) const { return i < shares.size() ? shares[i] : 1; }
    void Reduce(std::size_t i, double part) {
        if (i >= shares.size()) { shares.resize(i + 1, 1); }
        shares[i] *= part;
    }

    /// Set between runs only: whether tracks have this.
    static bool needed;
    static TrackInfo* Of(const G4Track& track) { return static_cast<TrackInfo*>(track.GetUserInformation()); }
};

/// Makes n - 1 copies of the particle with this weight, and gives it the same weight.
void SplitTrack(const G4Track& track, const G4Step& step, int n, double weight, G4ParticleChange& change);

/// Physical volumes with a name of their own or of their logical volume, with all volumes
/// inside of them if asked for. Throws if there are none.
std::set<const G4VPhysicalVolume*> FindVolumes(const std::string& name, bool daughters);

/// Settings by name, and what they mean once the geometry exists.
struct BiasingSettings {
    struct Volume {
        std::string name;
        double value;
        bool daughters;
    };
    struct Collisions {
        std::string particle, process;
        std::vector<Volume> factors;// empty: `factor` everywhere
        double factor = 1;
    };
    std::vector<Volume> importances;
    std::set<std::string> importanceParticles;
    std::vector<Collisions> collisions;
};

/// Splits particles that enter a more important volume than the last one with an importance,
/// and plays roulette with those that enter a less important one.
class ImportanceProcess : public G4VProcess {
public:
    ImportanceProcess();

    G4double PostStepGetPhysicalInteractionLength(const G4Track&, G4double, G4ForceCondition* condition) override;
    G4VParticleChange* PostStepDoIt(const G4Track& track, const G4Step& step) override;

    G4double AlongStepGetPhysicalInteractionLength(const G4Track&, G4double, G4double, G4double&, G4GPILSelection*) override { return -1; }
    G4VParticleChange* AlongStepDoIt(const G4Track&, const G4Step&) override { return nullptr; }
    G4double AtRestGetPhysicalInteractionLength(const G4Track&, G4ForceCondition*) override { return -1; }
    G4VParticleChange* AtRestDoIt(const G4Track&, const G4Step&) override { return nullptr; }

    /// Read by all threads; only changed between runs. Other volumes leave particles as they are.
    static std::unordered_map<const G4VPhysicalVolume*, double> importances;

private:
    G4ParticleChange particleChange;
};

/// Makes a process happen f times as often, without changing what it does on average.
///
/// At each interaction a part 1/f of the particle interacts, and the rest flies on as if
/// nothing had happened. All products have the weight w/f, and the particle keeps w (1 - 1/f).
/// Weights only change at interactions, so all ways of scoring stay valid.
///
/// Particles of which only 1/f or less is left for this process interact as usual. Otherwise
/// the number of products of a frequent process would grow with each generation.
class CollisionProcess : public G4WrapperProcess {
public:
    using Factors = std::unordered_map<const G4VPhysicalVolume*, double>;
    CollisionProcess(G4VProcess* process, const Factors* factors, double factor, std::size_t number);

    G4double PostStepGetPhysicalInteractionLength(const G4Track& track, G4double previousStepSize, G4ForceCondition* condition) override;
    G4VParticleChange* PostStepDoIt(const G4Track& track, const G4Step& step) override;

private:
    double Factor(const G4Track& track) const;
    const Factors* factors;// null: the same factor everywhere
    double everywhere, current = 1;
    std::size_t number;// of this process among the biased ones
    G4Step result;
    G4ParticleChange particleChange;
};

/// Registers and prepares the biasing processes of a run.
class Biasing {
public:
    static BiasingSettings settings;
    /// Called for each thread by the physics list, after all other processes exist.
    static void ConstructProcesses();
    /// Called when the geometry exists, and whenever the importances change.
    static void ResolveVolumes();

private:
    static std::vector<CollisionProcess::Factors> factors;// by entry of settings.collisions
};

}// namespace geant4_app
