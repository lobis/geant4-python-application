
#include "geant4_application/RunAction.h"
#include "geant4_application/SteppingVerbose.h"

#include <iostream>

using namespace std;
using namespace geant4_app;

RunAction::RunAction() : G4UserRunAction() {}

void RunAction::BeginOfRunAction(const G4Run*) {
    lock_guard<std::mutex> lock(mutex);

    builder = make_unique<data::Builders>(Application::GetEventFields());
    tallies = TallyRecorder::Any() ? make_unique<TallyRecorder>() : nullptr;

    auto steppingVerbose = ((SteppingVerbose*) G4VSteppingVerbose::GetInstance());
    steppingVerbose->Initialize();

    if (IsMaster()) {
        container = make_unique<py::list>();
    }
}

void RunAction::EndOfRunAction(const G4Run*) {
    lock_guard<std::mutex> lock(mutex);

    if (!isMaster || !G4Threading::IsMultithreadedApplication()) {
        buildersToSnapshot.push_back(std::move(builder));
        if (tallies != nullptr) { tallies->Merge(); }
    }

    if (isMaster) {
        for (auto& builderToSnapshot: buildersToSnapshot) {
            auto data = SnapshotBuilder(*builderToSnapshot);
            container->append(data);
            builderToSnapshot = nullptr;
        }
        buildersToSnapshot.clear();
    }
}

data::Builders& RunAction::GetBuilder() {
    auto runAction = dynamic_cast<RunAction*>(const_cast<G4UserRunAction*>(G4RunManager::GetRunManager()->GetUserRunAction()));
    return *runAction->builder;
}

std::mutex RunAction::mutex;
thread_local unique_ptr<TallyRecorder> RunAction::tallies = nullptr;
unique_ptr<py::list> RunAction::container = nullptr;

unique_ptr<py::list> RunAction::GetContainer() {
    return std::move(RunAction::container);
}

vector<std::unique_ptr<data::Builders>> RunAction::buildersToSnapshot = {};
