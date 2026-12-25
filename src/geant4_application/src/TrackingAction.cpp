
#include "geant4_application/TrackingAction.h"
#include "geant4_application/Biasing.h"
#include "geant4_application/RunAction.h"

#include <G4ParticleDefinition.hh>
#include <G4ParticleTypes.hh>
#include <G4SystemOfUnits.hh>
#include <G4Track.hh>
#include <G4UnitsTable.hh>
#include <G4ios.hh>
#include <iostream>

using namespace std;
using namespace geant4_app;

TrackingAction::TrackingAction() : G4UserTrackingAction() {}

void TrackingAction::PreUserTrackingAction(const G4Track* track) {
    if (TrackInfo::needed && track->GetUserInformation() == nullptr) {
        track->SetUserInformation(new TrackInfo(track->GetWeight()));// a primary
    }
    if (auto* tallies = RunAction::GetTallies()) { tallies->TrackBegin(track); }
    data::InsertTrackBegin(track, RunAction::GetBuilder());
    data::InsertTrack(track, RunAction::GetBuilder());
}

void TrackingAction::PostUserTrackingAction(const G4Track* track) {
    data::InsertTrackEnd(track, RunAction::GetBuilder());
}
