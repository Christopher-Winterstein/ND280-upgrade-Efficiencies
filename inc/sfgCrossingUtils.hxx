#ifndef SFGCrossingUtils_h
#define SFGCrossingUtils_h

#include <vector> 
#include <math.h>

#include <SelectionBase.hxx>
#include <EventBoxId.hxx>
#include <SubDetId.hxx>
#include <BasicUtils.hxx>
#include <CutUtils.hxx>
#include <EventBoxUtils.hxx>
#include <PIDUtils.hxx>
#include <ConstituentsUtils.hxx>
#include <UpgradeReconUtils/UpgradeSFGdEdXUtils.hxx>
#include <UpgradeUtils/UpgradeBaseSelectionUtils.hxx>
#include <UpgradeUtils/UpgradeStoppingSelectionSteps.hxx>
#include <UpgradeUtils/UpgradeStoppingSelectionUtils.hxx>

#include "ToyBoxSFGCrossing.hxx"

const int MAXNPARTICLES = 1000;


// --------------------------------
// ---- Selection utils ----
// --------------------------------

namespace SFGCrossingSelectionUtils{
    // method to check alignment of individual segments
    bool SubdetSegmentsAligned(AnaParticleB* first_particle, AnaParticleB* second_particle, float alpha_max, float dist_max);
    bool checkPositionAlignment(float pos1Start[3], float pos1End[3],
                            float pos2Start[3], float pos2End[3],
                            float positionTolerance);
    float distanceToLine(float P[3], float d[3], float Q[3]);
    void sortByLength(std::vector<std::shared_ptr<AnaParticleMomB>> particles);
    float getLength(std::shared_ptr<AnaParticleMomB> p);
    float calculateAngle(float vec1[3], float vec2[3]);
    bool checkDirectionAlignment(float vec1[3], float vec2[3], float angle_max);

}

// --------------------------------
// ---- Selection steps ----
// --------------------------------

namespace SFGCrossingSelectionSteps{

  // Check if there is a track segment in subdet (does not require main track)
  class TrackSegInSubdetCut: public StepBase{
    public:
      TrackSegInSubdetCut(SubDetId::SubDetEnum det){
        _det = det;
        assert(det != SubDetId::kInvalid);
      };
      using StepBase::Apply;
      bool Apply(AnaEventC& event, ToyBoxB& box) const;
      StepBase* MakeClone(){return new TrackSegInSubdetCut(_det);}
    private:
      SubDetId::SubDetEnum _det;
  };

  // Check if there is a track passing through the SFGD
  // pick the highest mom reco trk and assign to MainTrack
  class FindMainTrkCut: public StepBase{
    public:
      using StepBase::Apply;
      bool Apply(AnaEventC& event, ToyBoxB& box) const;
      StepBase* MakeClone(){return new FindMainTrkCut();}
  };

  // Get the main track and check if it is stopping or through going in the sfgd fv
  class GetRecoStopOrThroughTrackAction: public StepBase{
    public:
      using StepBase::Apply;
      bool Apply(AnaEventC& event, ToyBoxB& box) const;
      StepBase* MakeClone(){return new GetRecoStopOrThroughTrackAction();}
  };

  // Check if track stopping in SFG FV
  class TrackStoppingInSFGFVCut: public StepBase{
    public:
      using StepBase::Apply;
      bool Apply(AnaEventC& event, ToyBoxB& box) const;
      StepBase* MakeClone(){return new TrackStoppingInSFGFVCut();}
  };

  // Check if the main track has a segment in subdet det
  // requires a main track
  class GlobalTrackSegInSubdetCut: public StepBase{
    public:
      GlobalTrackSegInSubdetCut(SubDetId::SubDetEnum det){
        _det = det;
        assert(det != SubDetId::kInvalid);
      };
      using StepBase::Apply;
      bool Apply(AnaEventC& event, ToyBoxB& box) const;
      StepBase* MakeClone(){return new GlobalTrackSegInSubdetCut(_det);}
    private:
      SubDetId::SubDetEnum _det;
  };

  // --- manual matching related --- 

  // Check if a subdet segment is (roughly) in line with any segment in the SFGD
  // this also fills them to the toy box as (manually) matched candidates
  class FindSubDetSegInLineWithSFGSegCut: public StepBase{
    public:
      FindSubDetSegInLineWithSFGSegCut(SubDetId::SubDetEnum det,bool save){
        _det = det;
        _savetobox = save;
        assert(det != SubDetId::kInvalid);
      };
      using StepBase::Apply;
      bool Apply(AnaEventC& event, ToyBoxB& box) const;
      StepBase* MakeClone(){return new FindSubDetSegInLineWithSFGSegCut(_det,_savetobox);}
    private:
      SubDetId::SubDetEnum _det;
      bool _savetobox;
  };

  class NoSubDetSegInLineWithSFGSegCut: public StepBase{
    public:
      NoSubDetSegInLineWithSFGSegCut(SubDetId::SubDetEnum det){
        _det = det;
        assert(det != SubDetId::kInvalid);
      };
      using StepBase::Apply;
      bool Apply(AnaEventC& event, ToyBoxB& box) const;
      StepBase* MakeClone(){return new NoSubDetSegInLineWithSFGSegCut(_det);}
    private:
      SubDetId::SubDetEnum _det;
  };

  // SFG segment matched with two surrounding detectors
  // ie it is part of a FindSubDetSegInLineWithSFGSegCut in two entries 
  // with two different subdetectors A and B
  // this also fills the corresponding object in the toy box
  class FindDoubleAlignedSFGSegCut: public StepBase{
    public:
      FindDoubleAlignedSFGSegCut(SubDetId::SubDetEnum detA, SubDetId::SubDetEnum detB){
        _detA = detA;
        _detB = detB;
        assert(detA != SubDetId::kInvalid && detB != SubDetId::kInvalid);
      };
      using StepBase::Apply;
      bool Apply(AnaEventC& event, ToyBoxB& box) const;
      StepBase* MakeClone(){return new FindDoubleAlignedSFGSegCut(_detA, _detB);}
    private:
      SubDetId::SubDetEnum _detA;
      SubDetId::SubDetEnum _detB;
  };

  // Check if there are two active TOF planes in the event
  class TwoTOFModulesActive: public StepBase{
    public:
      using StepBase::Apply;
      bool Apply(AnaEventC& event, ToyBoxB& box) const;
      StepBase* MakeClone(){return new TwoTOFModulesActive();}
  };

  // Check if the global track has two (matched) TOF segments
  class GlobalTrackHasTwoTOFSegments: public StepBase{
    public:
      using StepBase::Apply;
      bool Apply(AnaEventC& event, ToyBoxB& box) const;
      StepBase* MakeClone(){return new GlobalTrackHasTwoTOFSegments();}
  };

  // Timing cut: is the track direction (from TOF hits) in positive x
  // (ie. hit with lower x has time stamp earlier than hit with higher x)
  class TrackDirectionFromTOFAlongPosX: public StepBase{
    public:
      using StepBase::Apply;
      bool Apply(AnaEventC& event, ToyBoxB& box) const;
      StepBase* MakeClone(){return new TrackDirectionFromTOFAlongPosX();}
  };

  // Timing cut: is the track direction (from TOF hits) in positive y
  // (ie. hit with lower y has time stamp earlier than hit with higher y,
  // in other words, it is a vertically downward going track)
  class TrackDirectionFromTOFAlongPosY: public StepBase{
    public:
      using StepBase::Apply;
      bool Apply(AnaEventC& event, ToyBoxB& box) const;
      StepBase* MakeClone(){return new TrackDirectionFromTOFAlongPosY();}
  };

  // Timing cut: is the track direction (from TOF hits) in positive z
  // (ie. hit with lower z has time stamp earlier than hit with higher z,
  // in other words, track goes from downstream to upstram)
  class TrackDirectionFromTOFAlongPosZ: public StepBase{
    public:
      using StepBase::Apply;
      bool Apply(AnaEventC& event, ToyBoxB& box) const;
      StepBase* MakeClone(){return new TrackDirectionFromTOFAlongPosZ();}
  };

  class HATorTPCSegQualityCut: public StepBase{
    public:
      HATorTPCSegQualityCut(SubDetId::SubDetEnum det){
        _det = det;
        assert(det != SubDetId::kInvalid);
      };
      using StepBase::Apply;
      bool Apply(AnaEventC& event, ToyBoxB& box) const;
      StepBase* MakeClone(){return new HATorTPCSegQualityCut(_det);}
    private:
      SubDetId::SubDetEnum _det;
  };
}

#endif
