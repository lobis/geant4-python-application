
#pragma once

#include <G4RunManager.hh>
#include <G4UserRunAction.hh>

#include "geant4_application/Application.h"
#include "geant4_application/DataModel.h"
#include "geant4_application/Tallies.h"

namespace py = pybind11;

namespace geant4_app {

class RunAction : public G4UserRunAction {
public:
    RunAction();

    void BeginOfRunAction(const G4Run*) override;
    void EndOfRunAction(const G4Run*) override;

    /// Only one instance of RunAction is created for each thread.
    static data::Builders& GetBuilder();
    static std::unique_ptr<py::list> GetContainer();
    /// Tallies of this thread, null without any.
    static TallyRecorder* GetTallies() { return tallies.get(); }

private:
    std::unique_ptr<data::Builders> builder = nullptr;
    static std::mutex mutex;// the threads add their results one after the other
    static thread_local std::unique_ptr<TallyRecorder> tallies;
    static std::unique_ptr<py::list> container;
    static std::vector<std::unique_ptr<data::Builders>> buildersToSnapshot;
};

}// namespace geant4_app
