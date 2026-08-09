#ifndef A2IonisationModel_h
#define A2IonisationModel_h 1

#include "globals.hh"

class A2DriftModel;
class G4Step;

// Convert continuous energy deposits in the TPC gas into ionisation
// electrons and pass them to the parametrised drift model.
class A2IonisationModel
{
public:
  A2IonisationModel(A2DriftModel*, G4double meanIonisationEnergy);
  void ProcessStep(const G4Step*) const;

private:
  A2DriftModel* fDriftModel;
  G4double fMeanIonisationEnergy;
};

#endif
