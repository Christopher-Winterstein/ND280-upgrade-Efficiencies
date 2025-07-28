#ifndef sfgCrossingSelection_h
#define sfgCrossingSelection_h

#include <SelectionBase.hxx>
#include <baseSelection.hxx>
#include <EventBoxId.hxx>
#include <SubDetId.hxx>
#include <BasicUtils.hxx>

#include <UpgradeUtils/ToyBoxUpgradeStopping.hxx>
#include <UpgradeUtils/UpgradeBaseSelectionSteps.hxx>
#include <UpgradeUtils/UpgradeStoppingSelectionSteps.hxx>
#include <UpgradeUtils/UpgradeStoppingSelectionUtils.hxx>
#include "sfgCrossingUtils.hxx"

class sfgCrossingSelection : public SelectionBase{

public:

  sfgCrossingSelection(bool forceBreak = true);
  virtual ~sfgCrossingSelection(){};

  // --------------------------------------------------
  // Mandatory functions

  // Define steps
  virtual void DefineSteps();

  // Set detector fudicial volume
  void DefineDetectorFV();

  inline ToyBoxB* MakeToyBox();

  void InitializeEvent(AnaEventC& event);

  // Fill event summary
  bool FillEventSummary(AnaEventC& event, Int_t allCutsPassed[]);
  SampleId_h GetSampleId(){return SampleId::kUnassigned;}

  bool IsRelevantSystematic(const AnaEventC&, const ToyBoxB&, Int_t syst_index, Int_t branch=0) const {return true;}

  Int_t GetRelevantRecObjectGroupsForSystematic(SystId_h systId, Int_t* IDs, Int_t branch) const {return 0;}

  Int_t GetRelevantTrueObjectGroupsForSystematic(SystId_h, Int_t*, Int_t) const {return 0;}

};

inline ToyBoxB* sfgCrossingSelection::MakeToyBox(){return new ToyBoxSFGCrossing();}

#endif
