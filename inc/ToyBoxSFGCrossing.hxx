#ifndef ToyBoxSFGCrossing_h
#define ToyBoxSFGCrossing_h

#include <DataClasses.hxx>

#include <UpgradeUtils/ToyBoxUpgrade.hxx>

class ToyBoxSFGCrossing : public ToyBoxUpgrade{

public:

  ToyBoxSFGCrossing();
  virtual ~ToyBoxSFGCrossing();

  virtual void Reset(); 

  // -------- Global reco objects --------

  // Selected stopping track, if any
  AnaTrackB *StoppingTrack;

  // Selected through going track, if any
  AnaTrackB *ThroughGoingTrack;

  // -------- Sub-det reco objects --------

  // SFG-<subdetector of choice> mached segments (manual matching)
  std::vector<std::tuple<std::vector<std::shared_ptr<AnaParticleMomB>>,std::shared_ptr<AnaParticleMomB>>> MatchCandSFG_Subdet1;
  
  // triple matched candidates are ordered as SFG - det_before - det_after
  std::vector<std::tuple<std::vector<std::shared_ptr<AnaParticleMomB>>,std::shared_ptr<AnaParticleMomB>,std::shared_ptr<AnaParticleMomB>>> MatchCandSFG_Subdet1_Subdet2;
};

#endif
