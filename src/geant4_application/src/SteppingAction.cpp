
#include "geant4_application/SteppingAction.h"

#include "geant4_application/DataModel.h"
#include "geant4_application/Biasing.h"
#include "geant4_application/RunAction.h"
#include <G4Step.hh>
#include <iostream>

using namespace std;
using namespace geant4_app;

SteppingAction::SteppingAction() : G4UserSteppingAction() {}

void SteppingAction::UserSteppingAction(const G4Step* step) {
    if (auto* tallies = RunAction::GetTallies()) { tallies->Step(step); }
    if (TrackInfo::needed) {
        // What the particle made on the step belongs to the branch before a split at its end.
        auto* info = TrackInfo::Of(*step->GetTrack());
        for (const auto* secondary: *step->GetSecondaryInCurrentStep()) {
            if (secondary->GetUserInformation() == nullptr) {
                secondary->SetUserInformation(info->Inherit(info->stepBranch));
            }
        }
        info->stepBranch = info->branch;
    }
    data::InsertStep(step, RunAction::GetBuilder());
}
