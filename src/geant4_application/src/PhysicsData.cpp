
#include "geant4_application/PhysicsData.h"
#include "geant4_application/PrimaryGeneratorAction.h"

#include <G4DecayTable.hh>
#include <G4DynamicParticle.hh>
#include <G4Element.hh>
#include <G4CrossSectionDataStore.hh>
#include <G4EmCalculator.hh>
#include <G4EmCorrections.hh>
#include <G4EmProcessSubType.hh>
#include <G4Gamma.hh>
#include <G4GenericIon.hh>
#include <G4HadronicProcess.hh>
#include <G4HadronicProcessStore.hh>
#include <G4HadronicProcessType.hh>
#include <G4IonTable.hh>
#include <G4Ions.hh>
#include <G4LevelManager.hh>
#include <G4LossTableManager.hh>
#include <G4Material.hh>
#include <G4MaterialCutsCouple.hh>
#include <G4NuclearDecay.hh>
#include <G4NuclearLevelData.hh>
#include <G4ParticleTable.hh>
#include <G4PhysicalConstants.hh>
#include <G4ProcessManager.hh>
#include <G4ProductionCutsTable.hh>
#include <G4Proton.hh>
#include <G4RadioactiveDecay.hh>
#include <G4Step.hh>
#include <G4SystemOfUnits.hh>
#include <G4Track.hh>
#include <G4Triton.hh>
#include <G4VCrossSectionDataSet.hh>
#include <G4VEmModel.hh>
#include <G4VEmProcess.hh>

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>

using namespace std;
using namespace geant4_app;

namespace {

class TableCrossSection : public G4VCrossSectionDataSet {
public:
    TableCrossSection(const G4ParticleDefinition* particle, vector<UserCrossSection> tables)
        : G4VCrossSectionDataSet("UserTable"), particle(particle), tables(std::move(tables)) {}

    G4bool IsElementApplicable(const G4DynamicParticle* particle, G4int z, const G4Material*) override {
        return Find(particle, z, 0) != nullptr;
    }
    G4bool IsIsoApplicable(const G4DynamicParticle* particle, G4int z, G4int a, const G4Element*, const G4Material*) override {
        return Find(particle, z, a) != nullptr;
    }
    G4double GetElementCrossSection(const G4DynamicParticle* particle, G4int z, const G4Material*) override {
        return Interpolate(*Find(particle, z, 0), particle->GetKineticEnergy());
    }
    G4double GetIsoCrossSection(const G4DynamicParticle* particle, G4int z, G4int a, const G4Isotope*, const G4Element*, const G4Material*) override {
        return Interpolate(*Find(particle, z, a), particle->GetKineticEnergy());
    }

private:
    const UserCrossSection* Find(const G4DynamicParticle* projectile, int z, int a) const {
        if (projectile->GetDefinition() != particle && particle != G4GenericIon::Definition()) { return nullptr; }
        const double energy = projectile->GetKineticEnergy();
        for (const auto& table: tables) {
            if (table.z == z && table.a == a && energy >= table.energy.front() && energy <= table.energy.back()) { return &table; }
        }
        return nullptr;
    }
    static double Interpolate(const UserCrossSection& table, double energy) {
        const auto &x = table.energy, &y = table.value;
        const size_t i = min<size_t>(upper_bound(x.begin(), x.end(), energy) - x.begin(), x.size() - 1);
        if (table.logarithmic && y[i - 1] > 0 && y[i] > 0) {
            return y[i - 1] * pow(y[i] / y[i - 1], log(energy / x[i - 1]) / log(x[i] / x[i - 1]));
        }
        return y[i - 1] + (y[i] - y[i - 1]) * (energy - x[i - 1]) / (x[i] - x[i - 1]);
    }
    const G4ParticleDefinition* const particle;
    vector<UserCrossSection> tables;
};

/// Geant4 takes the values of the data for the whole element for isotopes without a table,
/// which would give a wrong sum.
void RequireAllIsotopes(const vector<UserCrossSection>& tables) {
    for (const auto* element: *G4Element::GetElementTable()) {
        const UserCrossSection* first = nullptr;
        vector<int> missing;
        bool differ = false;
        const auto* abundance = element->GetRelativeAbundanceVector();
        for (size_t i = 0; i < element->GetNumberOfIsotopes(); ++i) {
            const int z = element->GetZasInt(), a = element->GetIsotope(static_cast<int>(i))->GetN();
            const auto it = find_if(tables.begin(), tables.end(), [&](const UserCrossSection& t) { return t.z == z && t.a == a; });
            if (it == tables.end()) {
                if (abundance[i] > 0) { missing.push_back(a); }
                continue;
            }
            if (first != nullptr) { differ |= it->energy.front() != first->energy.front() || it->energy.back() != first->energy.back(); }
            first = &*it;
        }
        if (first != nullptr && (!missing.empty() || differ)) {
            string others;
            for (const int a: missing) { others += (others.empty() ? "" : ", ") + to_string(a); }
            throw invalid_argument("A cross section of one isotope of " + element->GetName() + " needs one for every other isotope of the material, over the same energies" +
                                   (others.empty() ? string() : " (missing: " + others + ")") +
                                   ". Or give the table for the natural element, or use a material of that isotope alone");
        }
    }
}

G4ParticleDefinition* Particle(const string& name) {
    auto* particle = PrimaryGeneratorAction::FindParticle(name);
    if (particle == nullptr) { throw invalid_argument("Unknown particle '" + name + "'"); }
    return particle;
}

const G4Material* Material(const string& name) {
    const auto* material = G4Material::GetMaterial(name, false);
    if (material == nullptr) { throw invalid_argument("The geometry has no material '" + name + "'"); }
    return material;
}

/// Hadronic processes, also those hidden in a general process.
map<string, G4HadronicProcess*> HadronicProcesses(const G4ParticleDefinition* particle) {
    map<string, G4HadronicProcess*> found;
    for (const auto type: {fHadronElastic, fHadronInelastic, fCapture, fFission, fChargeExchange, fEMDissociation}) {
        if (auto* process = G4HadronicProcessStore::Instance()->FindProcess(particle, type)) { found[process->GetProcessName()] = process; }
    }
    return found;
}

/// Some levels lie an unknown energy above others; X, Y, ... tell them apart from the rest.
size_t FindLevel(const G4LevelManager& levels, const G4Ions* ion) {
    const double energy = ion->GetExcitationEnergy();
    const int floating = ion->GetFloatLevelBaseIndex();
    size_t best = levels.NearestLevelIndex(energy);
    for (size_t i = 0; i <= levels.NumberOfTransitions(); ++i) {
        if (levels.FloatingLevel(i) == floating && abs(levels.LevelEnergy(i) - energy) < 1 * keV &&
            (levels.FloatingLevel(best) != floating || abs(levels.LevelEnergy(i) - energy) < abs(levels.LevelEnergy(best) - energy))) {
            best = i;
        }
    }
    return best;
}

}// namespace

vector<UserCrossSection> PhysicsData::userCrossSections = {};

void PhysicsData::ApplyUserCrossSections() {
    map<pair<string, string>, vector<UserCrossSection>> tables;
    for (const auto& entry: userCrossSections) { tables[{entry.particle, entry.process}].push_back(entry); }
    for (const auto& [key, entries]: tables) {
        auto* manager = Particle(key.first)->GetProcessManager();
        G4HadronicProcess* process = nullptr;
        string names;
        for (size_t i = 0; manager != nullptr && i < manager->GetProcessList()->size(); ++i) {
            auto* candidate = dynamic_cast<G4HadronicProcess*>((*manager->GetProcessList())[i]);
            if (candidate == nullptr) { continue; }
            if (candidate->GetProcessName() == key.second) { process = candidate; }
            names += (names.empty() ? "" : ", ") + candidate->GetProcessName();
        }
        if (process == nullptr) {
            throw invalid_argument("'" + key.first + "' has no hadronic process '" + key.second + "'. With this physics list it has: " + names);
        }
        const auto* particle = Particle(key.first);
        vector<UserCrossSection> values;
        for (const auto& entry: entries) {
            if (entry.z == 0) {
                if (particle->GetParticleType() == "nucleus" && particle != G4GenericIon::Definition() &&
                    particle->GetProcessManager() == G4GenericIon::Definition()->GetProcessManager()) {
                    throw invalid_argument("'" + key.first + "' shares its processes with all heavier ions; give the particle 'GenericIon' to multiply the cross section of all of them");
                }
                process->MultiplyCrossSectionBy(max(entry.factor, 1e-100));// 0 is refused
            } else {
                values.push_back(entry);
            }
        }
        if (!values.empty()) {
            RequireAllIsotopes(values);
            process->AddDataSet(new TableCrossSection(particle, values));
        }
    }
}

map<string, vector<double>> PhysicsData::CrossSections(const string& particleName, const string& materialName, const vector<double>& energies) {
    const auto* particle = Particle(particleName);
    const auto* material = Material(materialName);
    map<string, vector<double>> result;
    for (const auto& [name, process]: HadronicProcesses(particle)) {
        auto& values = result[name];
        for (const double energy: energies) {
            // not G4HadronicProcess::ComputeCrossSection: its direction has the length 0.1,
            // which the models with data for Doppler broadening turn into 1/100 of the energy
            G4DynamicParticle projectile(particle, G4ThreeVector(0, 0, 1), energy * MeV);
            values.push_back(process->CrossSectionFactor() * process->GetCrossSectionDataStore()->ComputeCrossSection(&projectile, material) * cm);
        }
    }
    if (particle == G4Gamma::Definition()) {
        // G4EmCalculator does not find processes that are biased. Ask their models instead.
        const auto* couples = G4ProductionCutsTable::GetProductionCutsTable();
        const G4MaterialCutsCouple* couple = nullptr;
        for (size_t i = 0; i < couples->GetTableSize() && couple == nullptr; ++i) {
            const auto* candidate = couples->GetMaterialCutsCouple(static_cast<int>(i));
            if (candidate->GetMaterial() == material && candidate->IsUsed()) { couple = candidate; }
        }
        if (couple == nullptr) { throw invalid_argument("No volume is made of '" + materialName + "'"); }
        for (auto* process: G4LossTableManager::Instance()->GetEmProcessVector()) {
            if (process == nullptr || process->Particle() != particle || process->GetProcessSubType() == fGammaGeneralProcess) { continue; }
            vector<double> values;
            for (const double energy: energies) {
                auto* model = process->SelectModelForMaterial(energy * MeV, couple->GetIndex());
                model->SetCurrentCouple(couple);
                values.push_back(model->CrossSectionPerVolume(material, particle, energy * MeV) * cm);
            }
            result[process->GetProcessName()] = values;
        }
    }
    return result;
}

map<string, vector<double>> PhysicsData::StoppingPowers(const string& particleName, const string& materialName, const vector<double>& energies) {
    const auto* particle = Particle(particleName);
    const auto* material = Material(materialName);
    if (particle->GetPDGCharge() == 0) { throw invalid_argument("Only charged particles have a stopping power, not '" + particleName + "'"); }
    G4EmCalculator calculator;
    map<string, vector<double>> result;
    // For ions heavier than alpha, G4EmCalculator can be some 20 % below what a run does.
    // They lose as much as a proton of the same speed, times their effective charge squared.
    const bool heavy = particle->GetParticleType() == "nucleus" && particle->GetPDGCharge() > 2.5 * eplus;
    for (const double energy: energies) {
        const double nuclear = calculator.ComputeNuclearDEDX(energy * MeV, particle, material) / (MeV / cm);
        double electronic, total;
        if (heavy) {
            const double same = energy * MeV * proton_mass_c2 / particle->GetPDGMass();
            electronic = calculator.ComputeElectronicDEDX(same, G4Proton::Definition(), material) / (MeV / cm) *
                         G4LossTableManager::Instance()->EmCorrections()->EffectiveChargeSquareRatio(particle, material, energy * MeV);
            total = electronic + nuclear;
        } else {
            electronic = calculator.ComputeElectronicDEDX(energy * MeV, particle, material) / (MeV / cm);
            total = calculator.ComputeTotalDEDX(energy * MeV, particle, material) / (MeV / cm);
        }
        result["electronic"].push_back(electronic);
        result["nuclear"].push_back(nuclear);
        result["total"].push_back(total);
    }
    return result;
}

pair<double, double> PhysicsData::MaterialDensities(const string& name) {
    const auto* material = Material(name);
    return {material->GetTotNbOfAtomsPerVolume() * cm3, material->GetDensity() / (g / cm3)};
}

map<map<string, int>, long> PhysicsData::SampleReactions(const string& particleName, const string& processName, const string& materialName, double energy, long n) {
    const auto* particle = Particle(particleName);
    const auto* material = Material(materialName);
    const auto processes = HadronicProcesses(particle);
    const auto it = processes.find(processName);
    if (it == processes.end()) { throw invalid_argument("'" + particleName + "' has no hadronic process '" + processName + "'"); }
    auto* process = it->second;
    if (process->GetProcessSubType() == fHadronElastic) { return {}; }

    // a particle in the middle of an endless piece of the material; see the example Hadr09
    G4Track track(new G4DynamicParticle(particle, G4ThreeVector(0, 0, 1), energy * MeV), 0, G4ThreeVector());
    G4Step step;
    step.SetTrack(&track);
    step.GetPreStepPoint()->SetMaterial(const_cast<G4Material*>(material));
    step.GetPreStepPoint()->SetSafety(10000 * mm);
    *step.GetPostStepPoint() = *step.GetPreStepPoint();
    track.SetStep(&step);

    // Otherwise the cross section of the last tracked step would decide whether it happens.
    const auto integral = process->CrossSectionType();
    process->SetCrossSectionType(fHadNoIntegral);
    map<map<string, int>, long> counts;
    for (long i = 0; i < n; ++i) {
        track.SetTrackStatus(fAlive);
        track.SetKineticEnergy(energy * MeV);
        track.SetMomentumDirection(G4ThreeVector(0, 0, 1));
        process->GetCrossSectionDataStore()->ComputeCrossSection(track.GetDynamicParticle(), material);// for the choice of the element
        auto* change = process->PostStepDoIt(track, step);
        map<string, int> products;
        if (change->GetTrackStatus() == fAlive) { ++products[particleName]; }
        for (int j = 0; j < change->GetNumberOfSecondaries(); ++j) {
            const auto* secondary = change->GetSecondary(j);
            const auto* definition = secondary->GetParticleDefinition();
            if (definition->GetParticleType() != "gamma" && definition->GetParticleType() != "lepton") { ++products[definition->GetParticleName()]; }
            delete secondary;
        }
        change->Clear();
        ++counts[products];
    }
    track.SetStep(nullptr);
    process->SetCrossSectionType(integral);
    return counts;
}

PhysicsData::Decay PhysicsData::DecayOf(const string& nuclide, double shortest) {
    const auto* particle = Particle(nuclide);
    if (particle->GetParticleType() != "nucleus") { throw invalid_argument("'" + nuclide + "' is not a nuclide"); }
    // no dynamic_cast: the type information of G4Ions is private to its library in some builds
    const auto* ion = static_cast<const G4Ions*>(particle);

    G4RadioactiveDecay* process = nullptr;
    const auto* processes = G4GenericIon::Definition()->GetProcessManager()->GetProcessList();
    for (size_t i = 0; i < processes->size(); ++i) {
        if (auto* candidate = dynamic_cast<G4RadioactiveDecay*>((*processes)[i])) { process = candidate; }
    }
    if (process == nullptr) { throw runtime_error("The physics list has no radioactive decay. Add G4RadioactiveDecayPhysics"); }

    Decay result;
    const int z = ion->GetAtomicNumber(), a = ion->GetAtomicMass();
    const auto* levels = G4NuclearLevelData::GetInstance()->GetLevelManager(z, a);
    const bool excited = ion->GetExcitationEnergy() > 0 || ion->GetFloatLevelBase() != G4Ions::G4FloatLevelBase::no_Float;
    const size_t index = !excited || levels == nullptr ? 0 : FindLevel(*levels, ion);
    // Geant4 only knows the lifetimes of some excited ions; those of the levels are complete
    const double life = index > 0 ? levels->LifeTime(index) : ion->GetPDGLifeTime();
    // Geant4 marks tritium as stable, but knows how it decays.
    result.halfLife = (!excited && ion->GetPDGStable() && ion != G4Triton::Definition()) || life < 0 ? numeric_limits<double>::infinity() : life * log(2.) / s;

    map<string, double> daughters;
    // Where a level ends up when it only emits photons and conversion electrons.
    const function<void(int, int, const G4LevelManager*, size_t, double)> relax = [&](int z, int a, const G4LevelManager* levels, size_t i, double p) {
        auto* table = G4IonTable::GetIonTable();
        const auto* level = levels == nullptr || i == 0 ? nullptr : levels->GetLevel(i);
        if (i > 0 && levels != nullptr && levels->LifeTime(i) * log(2.) / s < shortest && level != nullptr && level->NumberOfTransitions() > 0) {
            double before = 0;
            for (size_t j = 0; j < level->NumberOfTransitions(); ++j) {
                const double cumulative = level->GammaCumProbability(j);
                if (cumulative > before) { relax(z, a, levels, level->FinalExcitationIndex(j), p * (cumulative - before)); }
                before = cumulative;
            }
            return;
        }
        // a level without known transitions goes to the ground state unless it lives long
        const bool isomer = i > 0 && levels != nullptr && levels->LifeTime(i) * log(2.) / s >= shortest;
        const auto* daughter = isomer ? table->GetIon(z, a, levels->LevelEnergy(i), G4Ions::FloatLevelBase(levels->FloatingLevel(i))) : table->GetIon(z, a, 0.);
        daughters[daughter->GetParticleName()] += p;
    };

    const G4NucLevel* own = index > 0 ? levels->GetLevel(index) : nullptr;
    if (own != nullptr && result.halfLife < shortest && own->NumberOfTransitions() > 0) {
        // Geant4's decay data have beta decays for some of these, which they hardly ever do.
        relax(z, a, levels, index, 1);
    } else if (isfinite(result.halfLife)) {
        const auto* table = process->GetDecayTable(ion);
        double total = 0;
        for (int i = 0; table != nullptr && i < table->entries(); ++i) { total += table->GetDecayChannel(i)->GetBR(); }
        for (int i = 0; table != nullptr && i < table->entries(); ++i) {
            auto* channel = dynamic_cast<G4NuclearDecay*>(table->GetDecayChannel(i));
            if (channel == nullptr || !(channel->GetBR() > 0)) { continue; }
            const double p = channel->GetBR() / total;
            if (channel->GetDecayMode() == IT) {
                // sampled from the levels, not from the decay data
                const auto* level = index == 0 ? nullptr : levels->GetLevel(index);
                if (level == nullptr || level->NumberOfTransitions() == 0) {
                    relax(z, a, levels, 0, p);
                    continue;
                }
                double before = 0;
                for (size_t j = 0; j < level->NumberOfTransitions(); ++j) {
                    const double cumulative = level->GammaCumProbability(j);
                    if (cumulative > before) { relax(z, a, levels, level->FinalExcitationIndex(j), p * (cumulative - before)); }
                    before = cumulative;
                }
                continue;
            }
            const auto* daughter = channel->GetDecayMode() == SpFission ? nullptr : channel->GetDaughterNucleus();
            if (daughter == nullptr) {
                daughters["fission"] += p;
                continue;
            }
            const int daughterZ = daughter->GetAtomicNumber(), daughterA = daughter->GetAtomicMass();
            const auto* daughterLevels = G4NuclearLevelData::GetInstance()->GetLevelManager(daughterZ, daughterA);
            relax(daughterZ, daughterA, daughterLevels, daughterLevels == nullptr ? 0 : FindLevel(*daughterLevels, static_cast<const G4Ions*>(daughter)), p);
        }
    }
    // Geant4 cannot tell some isomers from their ground state, which then decays to itself.
    const double itself = daughters.count(ion->GetParticleName()) > 0 ? daughters[ion->GetParticleName()] : 0;
    daughters.erase(ion->GetParticleName());
    for (const auto& [name, p]: daughters) { result.daughters.emplace_back(name, p / (1 - itself)); }
    return result;
}
