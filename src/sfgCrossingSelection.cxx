#include "sfgCrossingSelection.hxx"

//********************************************************************
sfgCrossingSelection::sfgCrossingSelection(bool forceBreak): SelectionBase(forceBreak,EventBoxId::kEventBoxTracker){
//********************************************************************

}

//********************************************************************
void sfgCrossingSelection::DefineDetectorFV(){
//********************************************************************

  // Set the sub-detector where selection is applied
  SetDetectorFV(SubDetId::kSFG);

}

//********************************************************************
void sfgCrossingSelection::DefineSteps(){
//********************************************************************

  // Event quality
  AddStep(StepBase::kCut,"Event quality",new EventQualityCut(),true);
  // Correct track sense based on SFG - TOF time difference
  //AddStep(StepBase::kAction,"Corr sense from SFG - TOF",new UpgradeBaseSelectionSteps::CorrSenseFromSFGTOFAction());  

  // Collect all reconstructed objects in subdet of interest
  AddStep(StepBase::kAction,"Collect SFG objects",new UpgradeBaseSelectionSteps::CollectSFGObjectsAction());
  AddStep(StepBase::kAction,"Collect objs in TPC",new UpgradeBaseSelectionSteps::CollectTPCObjectsAction());
  AddStep(StepBase::kAction,"Collect objs in HAT",new UpgradeBaseSelectionSteps::CollectHATObjectsAction());
  AddStep(StepBase::kAction,"Collect objs in TOF",new UpgradeBaseSelectionSteps::CollectTOFObjectsAction());
  AddStep(StepBase::kAction,"Collect objs in US ECal",new UpgradeBaseSelectionSteps::FindECALVetoObjectsAction());

  // Find highest momentum global reco track with SFG segment, this will set
  // MainTrack, require one to be found (either stopping or through going)
  // this is the highest mom global track crossing the sfgd
  AddStep(StepBase::kCut,"Find highest-momentum track with SFG segment",new SFGCrossingSelectionSteps::FindMainTrkCut());

  // Check if the MainTrack is stopping or through-going 
  // and assign to StoppingTrack or ThroughGoingTrack
  AddStep(StepBase::kAction,"Check if stopping or through-going track",new SFGCrossingSelectionSteps::GetRecoStopOrThroughTrackAction());

  // Split into five major branches: entering from top HAT (0), entering from TPC1 (1), entering from US Ecal (3), entering from bottom HAT (4), 
  AddSplit(6);
  // A) samples with muon entering from the top HAT
  //    Check if reco objects in the top HAT exist 
  AddStep(0,StepBase::kCut,"At least one segment in topHAT",new SFGCrossingSelectionSteps::TrackSegInSubdetCut(SubDetId::kTopHAT));

  //    Check if reco objects in the top HAT are matched (manual check) 
  AddSplit(4,0);
  AddStep(0,0,StepBase::kCut,"At least one segment in bottomHAT",new SFGCrossingSelectionSteps::TrackSegInSubdetCut(SubDetId::kBottomHAT));
  AddStep(0,0,StepBase::kCut,"Segment in topHAT algned with SFG",new SFGCrossingSelectionSteps::FindSubDetSegInLineWithSFGSegCut(SubDetId::kTopHAT,true));
  //    Check if also reco objects in the bottom HAT are matched (manual check) 
  AddStep(0,0,StepBase::kCut,"Segment in botHAT aligned with SFG or topHAT",new SFGCrossingSelectionSteps::FindDoubleAlignedSFGSegCut(SubDetId::kTopHAT,SubDetId::kBottomHAT));
  AddStep(0,0,StepBase::kCut,"TopHAT segment quality",new SFGCrossingSelectionSteps::HATorTPCSegQualityCut(SubDetId::kTopHAT));
  AddStep(0,0,StepBase::kCut,"BotHAT segment quality",new SFGCrossingSelectionSteps::HATorTPCSegQualityCut(SubDetId::kBottomHAT));
  //    Finally, check those segments are also present in the global track
  AddStep(0,0,StepBase::kCut,"Global track has at least one segment in topHAT",new SFGCrossingSelectionSteps::GlobalTrackSegInSubdetCut(SubDetId::kTopHAT));
  AddStep(0,0,StepBase::kCut,"Global track has least one segment in bottomHAT",new SFGCrossingSelectionSteps::GlobalTrackSegInSubdetCut(SubDetId::kBottomHAT));
  // tof segment found
  AddStep(0,0,StepBase::kCut,"Two TOF modules active",new SFGCrossingSelectionSteps::TwoTOFModulesActive());
  // tof segment on global track
  AddStep(0,0,StepBase::kCut,"Global track has two TOF segments",new SFGCrossingSelectionSteps::GlobalTrackHasTwoTOFSegments());
  // sense from times on tof segments on global track
  AddSplit(2,0,0);
  AddStep(0,0,0,StepBase::kCut,"Global track TOF indicates negative y dir",new InvertedStep(new SFGCrossingSelectionSteps::TrackDirectionFromTOFAlongPosY()));
  AddStep(0,0,1,StepBase::kCut,"Global track TOF indicates positive y dir",new SFGCrossingSelectionSteps::TrackDirectionFromTOFAlongPosY());

  AddStep(0,1,StepBase::kCut,"At least one segment in TPC1",new SFGCrossingSelectionSteps::TrackSegInSubdetCut(SubDetId::kTPC1));
  AddStep(0,1,StepBase::kCut,"Segment in topHAT algned with SFG",new SFGCrossingSelectionSteps::FindSubDetSegInLineWithSFGSegCut(SubDetId::kTopHAT,true));
  AddStep(0,1,StepBase::kCut,"No matched segment in bottomHAT",new SFGCrossingSelectionSteps::NoSubDetSegInLineWithSFGSegCut(SubDetId::kBottomHAT),true);
  AddStep(0,1,StepBase::kCut,"Segment in TPC1 aligned with SFG or topHAT",new SFGCrossingSelectionSteps::FindDoubleAlignedSFGSegCut(SubDetId::kTopHAT,SubDetId::kTPC1));
  AddStep(0,1,StepBase::kCut,"TopHAT segment quality",new SFGCrossingSelectionSteps::HATorTPCSegQualityCut(SubDetId::kTopHAT));
  AddStep(0,1,StepBase::kCut,"TPC1 segment quality",new SFGCrossingSelectionSteps::HATorTPCSegQualityCut(SubDetId::kTPC1));
  AddStep(0,1,StepBase::kCut,"Global track has at least one segment in topHAT",new SFGCrossingSelectionSteps::GlobalTrackSegInSubdetCut(SubDetId::kTopHAT));
  AddStep(0,1,StepBase::kCut,"Global track has least one segment in TPC1",new SFGCrossingSelectionSteps::GlobalTrackSegInSubdetCut(SubDetId::kTPC1));
  // tof segment found
  AddStep(0,1,StepBase::kCut,"Two TOF modules active",new SFGCrossingSelectionSteps::TwoTOFModulesActive());
  // tof segment on global track
  AddStep(0,1,StepBase::kCut,"Global track has two TOF segments",new SFGCrossingSelectionSteps::GlobalTrackHasTwoTOFSegments());
  AddSplit(2,0,1);
  AddStep(0,1,0,StepBase::kCut,"Global track TOF indicates forward z dir",new SFGCrossingSelectionSteps::TrackDirectionFromTOFAlongPosZ());
  AddStep(0,1,1,StepBase::kCut,"Global track TOF indicates backward z dir",new InvertedStep(new SFGCrossingSelectionSteps::TrackDirectionFromTOFAlongPosZ()));

  AddStep(0,2,StepBase::kCut,"At least one segment in US-ECal",new SFGCrossingSelectionSteps::TrackSegInSubdetCut(SubDetId::kP0D));
  AddStep(0,2,StepBase::kCut,"Segment in topHAT algned with SFG",new SFGCrossingSelectionSteps::FindSubDetSegInLineWithSFGSegCut(SubDetId::kTopHAT,true));
  AddStep(0,2,StepBase::kCut,"No matched segment in bottomHAT",new SFGCrossingSelectionSteps::NoSubDetSegInLineWithSFGSegCut(SubDetId::kBottomHAT),true);
  AddStep(0,2,StepBase::kCut,"Segment in US-ECal aligned with SFG or topHAT",new SFGCrossingSelectionSteps::FindDoubleAlignedSFGSegCut(SubDetId::kTopHAT,SubDetId::kP0D),true);
  AddStep(0,2,StepBase::kCut,"TopHAT segment quality",new SFGCrossingSelectionSteps::HATorTPCSegQualityCut(SubDetId::kTopHAT));
  AddStep(0,2,StepBase::kCut,"Global track has at least one segment in topHAT",new SFGCrossingSelectionSteps::GlobalTrackSegInSubdetCut(SubDetId::kTopHAT));
  AddStep(0,2,StepBase::kCut,"Global track has least one segment in US-ECal",new SFGCrossingSelectionSteps::GlobalTrackSegInSubdetCut(SubDetId::kP0D));
  // tof segment found
  AddStep(0,2,StepBase::kCut,"Two TOF modules active",new SFGCrossingSelectionSteps::TwoTOFModulesActive());
  // tof segment on global track
  AddStep(0,2,StepBase::kCut,"Global track has two TOF segments",new SFGCrossingSelectionSteps::GlobalTrackHasTwoTOFSegments());
  AddSplit(2,0,2);
  AddStep(0,2,0,StepBase::kCut,"Global track TOF indicates backward z dir",new InvertedStep(new SFGCrossingSelectionSteps::TrackDirectionFromTOFAlongPosZ()));
  AddStep(0,2,1,StepBase::kCut,"Global track TOF indicates forward z dir",new SFGCrossingSelectionSteps::TrackDirectionFromTOFAlongPosZ());

  AddStep(0,3,StepBase::kCut,"Segment in topHAT algned with SFG",new SFGCrossingSelectionSteps::FindSubDetSegInLineWithSFGSegCut(SubDetId::kTopHAT,true));
  AddStep(0,3,StepBase::kCut,"No matched segment in bottomHAT",new SFGCrossingSelectionSteps::NoSubDetSegInLineWithSFGSegCut(SubDetId::kBottomHAT));
  AddStep(0,3,StepBase::kCut,"No matched segment for SFG-TPC",new SFGCrossingSelectionSteps::NoSubDetSegInLineWithSFGSegCut(SubDetId::kTPC1));
  AddStep(0,3,StepBase::kCut,"TopHAT segment quality",new SFGCrossingSelectionSteps::HATorTPCSegQualityCut(SubDetId::kTopHAT));
  AddStep(0,3,StepBase::kCut,"Global track has at least one segment in topHAT",new SFGCrossingSelectionSteps::GlobalTrackSegInSubdetCut(SubDetId::kTopHAT));
  AddSplit(3,0,3);
  AddStep(0,3,0,StepBase::kCut,"Global track stopping in SFGD FV",new SFGCrossingSelectionSteps::TrackStoppingInSFGFVCut());
  // tof segment found
  AddStep(0,3,1,StepBase::kCut,"Two TOF modules active",new SFGCrossingSelectionSteps::TwoTOFModulesActive());
  // tof segment on global track
  AddStep(0,3,1,StepBase::kCut,"Global track has two TOF segments",new SFGCrossingSelectionSteps::GlobalTrackHasTwoTOFSegments());
  AddStep(0,3,1,StepBase::kCut,"Global track TOF indicates positive x dir",new SFGCrossingSelectionSteps::TrackDirectionFromTOFAlongPosX());
  // tof segmens found
  AddStep(0,3,2,StepBase::kCut,"Two TOF modules active",new SFGCrossingSelectionSteps::TwoTOFModulesActive());
  // tof segment on global track
  AddStep(0,3,2,StepBase::kCut,"Global track has two TOF segments",new SFGCrossingSelectionSteps::GlobalTrackHasTwoTOFSegments());
  AddStep(0,3,2,StepBase::kCut,"Global track TOF indicates negative x dir",new InvertedStep(new SFGCrossingSelectionSteps::TrackDirectionFromTOFAlongPosX()));

  // B) samples with muon entering from the vertical TPC
  AddStep(1,StepBase::kCut,"At least one segment in TPC1",new SFGCrossingSelectionSteps::TrackSegInSubdetCut(SubDetId::kTPC1));
  AddSplit(3,1);
  AddStep(1,0,StepBase::kCut,"At least one segment in bottomHAT",new SFGCrossingSelectionSteps::TrackSegInSubdetCut(SubDetId::kBottomHAT));
  AddStep(1,0,StepBase::kCut,"Segment in TPC1 algned with SFG",new SFGCrossingSelectionSteps::FindSubDetSegInLineWithSFGSegCut(SubDetId::kTPC1,true));
  AddStep(1,0,StepBase::kCut,"Segment in TPC1 aligned with SFG or bottomHAT",new SFGCrossingSelectionSteps::FindDoubleAlignedSFGSegCut(SubDetId::kTPC1,SubDetId::kBottomHAT));
  AddStep(1,0,StepBase::kCut,"No segment in topHAT algned with SFG",new SFGCrossingSelectionSteps::NoSubDetSegInLineWithSFGSegCut(SubDetId::kTopHAT));
  AddStep(1,0,StepBase::kCut,"TPC1 segment quality",new SFGCrossingSelectionSteps::HATorTPCSegQualityCut(SubDetId::kTPC1));
  AddStep(1,0,StepBase::kCut,"BotHAT segment quality",new SFGCrossingSelectionSteps::HATorTPCSegQualityCut(SubDetId::kBottomHAT));
  AddStep(1,0,StepBase::kCut,"Global track has at least one segment in TPC1",new SFGCrossingSelectionSteps::GlobalTrackSegInSubdetCut(SubDetId::kTPC1));
  AddStep(1,0,StepBase::kCut,"Global track has at least one segment in botHAT",new SFGCrossingSelectionSteps::GlobalTrackSegInSubdetCut(SubDetId::kBottomHAT));
  // tof segment found
  AddStep(1,0,StepBase::kCut,"Two TOF modules active",new SFGCrossingSelectionSteps::TwoTOFModulesActive());
  // tof segment on global track
  AddStep(1,0,StepBase::kCut,"Global track has two TOF segments",new SFGCrossingSelectionSteps::GlobalTrackHasTwoTOFSegments());
  AddSplit(2,1,0);
  AddStep(1,0,0,StepBase::kCut,"Global track TOF indicates backward z dir",new InvertedStep(new SFGCrossingSelectionSteps::TrackDirectionFromTOFAlongPosZ()));
  AddStep(1,0,1,StepBase::kCut,"Global track TOF indicates forward z dir",new SFGCrossingSelectionSteps::TrackDirectionFromTOFAlongPosZ());


  AddStep(1,1,StepBase::kCut,"At least one segment in US-ECal",new SFGCrossingSelectionSteps::TrackSegInSubdetCut(SubDetId::kP0D));
  AddStep(1,1,StepBase::kCut,"Segment in TPC1 algned with SFG",new SFGCrossingSelectionSteps::FindSubDetSegInLineWithSFGSegCut(SubDetId::kTPC1,true));
  AddStep(1,1,StepBase::kCut,"No matched segment in bottomHAT",new SFGCrossingSelectionSteps::NoSubDetSegInLineWithSFGSegCut(SubDetId::kBottomHAT));
  AddStep(1,1,StepBase::kCut,"Segment in US-ECal aligned with SFG or TPC1",new SFGCrossingSelectionSteps::FindDoubleAlignedSFGSegCut(SubDetId::kTPC1,SubDetId::kP0D));
  AddStep(1,1,StepBase::kCut,"TPC1 segment quality",new SFGCrossingSelectionSteps::HATorTPCSegQualityCut(SubDetId::kTPC1));
  AddStep(1,1,StepBase::kCut,"Global track has at least one segment in TPC1",new SFGCrossingSelectionSteps::GlobalTrackSegInSubdetCut(SubDetId::kTPC1));
  AddStep(1,1,StepBase::kCut,"Global track has least one segment in US-ECal",new SFGCrossingSelectionSteps::GlobalTrackSegInSubdetCut(SubDetId::kP0D));
  // tof segment found
  AddStep(1,1,StepBase::kCut,"Two TOF modules active",new SFGCrossingSelectionSteps::TwoTOFModulesActive());
  // tof segment on global track
  AddStep(1,1,StepBase::kCut,"Global track has two TOF segments",new SFGCrossingSelectionSteps::GlobalTrackHasTwoTOFSegments());
  AddSplit(2,1,1);
  AddStep(1,1,0,StepBase::kCut,"Global track TOF indicates backward z dir",new InvertedStep (new SFGCrossingSelectionSteps::TrackDirectionFromTOFAlongPosZ()));
  AddStep(1,1,1,StepBase::kCut,"Global track TOF indicates forward z dir",new SFGCrossingSelectionSteps::TrackDirectionFromTOFAlongPosZ());


  AddStep(1,2,StepBase::kCut,"Segment in TPC1 algned with SFG",new SFGCrossingSelectionSteps::FindSubDetSegInLineWithSFGSegCut(SubDetId::kTPC1,true));
  AddStep(1,2,StepBase::kCut,"No segment in botHAT algned with SFG",new SFGCrossingSelectionSteps::NoSubDetSegInLineWithSFGSegCut(SubDetId::kBottomHAT));
  AddStep(1,2,StepBase::kCut,"No segment in topHAT algned with SFG",new SFGCrossingSelectionSteps::NoSubDetSegInLineWithSFGSegCut(SubDetId::kTopHAT));
  AddStep(1,2,StepBase::kCut,"TPC1 segment quality",new SFGCrossingSelectionSteps::HATorTPCSegQualityCut(SubDetId::kTPC1));
  AddStep(1,2,StepBase::kCut,"Global track has at least one segment in TPC1",new SFGCrossingSelectionSteps::GlobalTrackSegInSubdetCut(SubDetId::kTPC1));
  AddSplit(3,1,2);
  // stopping
  AddStep(1,2,0,StepBase::kCut,"Track stopping in SFGD FV",new SFGCrossingSelectionSteps::TrackStoppingInSFGFVCut());
  // going to pos x side
  AddStep(1,2,1,StepBase::kCut,"Two TOF modules active",new SFGCrossingSelectionSteps::TwoTOFModulesActive());
  AddStep(1,2,1,StepBase::kCut,"Global track has two TOF segments",new SFGCrossingSelectionSteps::GlobalTrackHasTwoTOFSegments());
  AddStep(1,2,1,StepBase::kCut,"Global track TOF indicates positive x dir",new SFGCrossingSelectionSteps::TrackDirectionFromTOFAlongPosX());
  // going to neg x side
  AddStep(1,2,2,StepBase::kCut,"Two TOF modules active",new SFGCrossingSelectionSteps::TwoTOFModulesActive());
  AddStep(1,2,2,StepBase::kCut,"Global track has two TOF segments",new SFGCrossingSelectionSteps::GlobalTrackHasTwoTOFSegments());
  AddStep(1,2,2,StepBase::kCut,"Global track TOF indicates negative x dir",new InvertedStep (new SFGCrossingSelectionSteps::TrackDirectionFromTOFAlongPosX()));

  // C) samples with muon entering from the US ECal
  AddStep(2,StepBase::kCut,"At least one segment in US-ECal",new SFGCrossingSelectionSteps::TrackSegInSubdetCut(SubDetId::kP0D));
  AddSplit(3,2);
  AddStep(2,0,StepBase::kCut,"At least one segment in bottomHAT",new SFGCrossingSelectionSteps::TrackSegInSubdetCut(SubDetId::kBottomHAT));
  AddStep(2,0,StepBase::kCut,"Segment in US-ECal algned with SFG",new SFGCrossingSelectionSteps::FindSubDetSegInLineWithSFGSegCut(SubDetId::kP0D,true));
  AddStep(2,0,StepBase::kCut,"Segment in botHAT aligned with SFG or US-ECal",new SFGCrossingSelectionSteps::FindDoubleAlignedSFGSegCut(SubDetId::kP0D,SubDetId::kBottomHAT));
  AddStep(2,0,StepBase::kCut,"BotHAT segment quality",new SFGCrossingSelectionSteps::HATorTPCSegQualityCut(SubDetId::kBottomHAT));
  AddStep(2,0,StepBase::kCut,"Global track has at least one segment in US-ECal",new SFGCrossingSelectionSteps::GlobalTrackSegInSubdetCut(SubDetId::kP0D));
  AddStep(2,0,StepBase::kCut,"Global track has least one segment in bottomHAT",new SFGCrossingSelectionSteps::GlobalTrackSegInSubdetCut(SubDetId::kBottomHAT));
  // tof segment found
  AddStep(2,0,StepBase::kCut,"Two TOF modules active",new SFGCrossingSelectionSteps::TwoTOFModulesActive());
  // tof segment on global track
  AddStep(2,0,StepBase::kCut,"Global track has two TOF segments",new SFGCrossingSelectionSteps::GlobalTrackHasTwoTOFSegments());
  AddSplit(2,2,0);
  AddStep(2,0,0,StepBase::kCut,"Global track TOF indicates forward z dir",new SFGCrossingSelectionSteps::TrackDirectionFromTOFAlongPosZ());
  AddStep(2,0,1,StepBase::kCut,"Global track TOF indicates backward z dir",new InvertedStep(new SFGCrossingSelectionSteps::TrackDirectionFromTOFAlongPosZ()));

  AddStep(2,1,StepBase::kCut,"Segment in US-ECal algned with SFG",new SFGCrossingSelectionSteps::FindSubDetSegInLineWithSFGSegCut(SubDetId::kP0D,true));
  AddStep(2,1,StepBase::kCut,"No matched segment in bottomHAT",new SFGCrossingSelectionSteps::NoSubDetSegInLineWithSFGSegCut(SubDetId::kBottomHAT));
  AddStep(2,1,StepBase::kCut,"No matched segment for SFG-TPC",new SFGCrossingSelectionSteps::NoSubDetSegInLineWithSFGSegCut(SubDetId::kTPC1));
  AddStep(2,1,StepBase::kCut,"No matched segment for SFG-topHAT",new SFGCrossingSelectionSteps::NoSubDetSegInLineWithSFGSegCut(SubDetId::kTopHAT));
  AddStep(2,1,StepBase::kCut,"Global track has at least one segment in US-ECal",new SFGCrossingSelectionSteps::GlobalTrackSegInSubdetCut(SubDetId::kP0D));
  AddSplit(3,2,1);
  AddStep(2,1,0,StepBase::kCut,"Global track stopping in SFGD FV",new SFGCrossingSelectionSteps::TrackStoppingInSFGFVCut());
  // tof segment found
  AddStep(2,1,1,StepBase::kCut,"Two TOF modules active",new SFGCrossingSelectionSteps::TwoTOFModulesActive());
  // tof segment on global track
  AddStep(2,1,1,StepBase::kCut,"Global track has two TOF segments",new SFGCrossingSelectionSteps::GlobalTrackHasTwoTOFSegments());
  AddStep(2,1,1,StepBase::kCut,"Global track TOF indicates positive x dir",new SFGCrossingSelectionSteps::TrackDirectionFromTOFAlongPosX());
  // tof segment found
  AddStep(2,1,2,StepBase::kCut,"Two TOF modules active",new SFGCrossingSelectionSteps::TwoTOFModulesActive());
  // tof segment on global track
  AddStep(2,1,2,StepBase::kCut,"Global track has two TOF segments",new SFGCrossingSelectionSteps::GlobalTrackHasTwoTOFSegments());
  AddStep(2,1,2,StepBase::kCut,"Global track TOF indicates negative x dir",new InvertedStep(new SFGCrossingSelectionSteps::TrackDirectionFromTOFAlongPosX()));

  // D) sanity check branch for entering from bottom hat and stopping
  // NOTE: all stopping branches are just for checks of events that should be through-going
  // for a proper selection of stopping tracks refer to the upgradeStoppingControl sample.
  AddStep(3,StepBase::kCut,"At least one segment in bottomHAT",new SFGCrossingSelectionSteps::TrackSegInSubdetCut(SubDetId::kBottomHAT));
  AddStep(3,StepBase::kCut,"Segment in bottomHAT algned with SFG",new SFGCrossingSelectionSteps::FindSubDetSegInLineWithSFGSegCut(SubDetId::kBottomHAT,true));
  AddStep(3,StepBase::kCut,"No matched segment in bottomHAT",new SFGCrossingSelectionSteps::NoSubDetSegInLineWithSFGSegCut(SubDetId::kBottomHAT));
  AddStep(3,StepBase::kCut,"No matched segment for SFG-TPC",new SFGCrossingSelectionSteps::NoSubDetSegInLineWithSFGSegCut(SubDetId::kTPC1));
  AddStep(3,StepBase::kCut,"BottomHAT segment quality",new SFGCrossingSelectionSteps::HATorTPCSegQualityCut(SubDetId::kBottomHAT));
  AddStep(3,StepBase::kCut,"Global track has at least one segment in bottomHAT",new SFGCrossingSelectionSteps::GlobalTrackSegInSubdetCut(SubDetId::kBottomHAT));
  AddSplit(3,3);
  AddStep(3,0,StepBase::kCut,"Global track stopping in SFGD FV",new SFGCrossingSelectionSteps::TrackStoppingInSFGFVCut());
  AddStep(3,1,StepBase::kCut,"Two TOF modules active",new SFGCrossingSelectionSteps::TwoTOFModulesActive());
  AddStep(3,1,StepBase::kCut,"Global track has two TOF segments",new SFGCrossingSelectionSteps::GlobalTrackHasTwoTOFSegments());
  AddStep(3,1,StepBase::kCut,"Global track TOF indicates positive x dir",new SFGCrossingSelectionSteps::TrackDirectionFromTOFAlongPosX());
  AddStep(3,2,StepBase::kCut,"Two TOF modules active",new SFGCrossingSelectionSteps::TwoTOFModulesActive());
  AddStep(3,2,StepBase::kCut,"Global track has two TOF segments",new SFGCrossingSelectionSteps::GlobalTrackHasTwoTOFSegments());
  AddStep(3,2,StepBase::kCut,"Global track TOF indicates negative x dir",new InvertedStep(new SFGCrossingSelectionSteps::TrackDirectionFromTOFAlongPosX()));

  // tof segment found
  AddStep(3,1,StepBase::kCut,"Two TOF modules active",new SFGCrossingSelectionSteps::TwoTOFModulesActive());
  // tof segment on global track
  AddStep(3,1,StepBase::kCut,"Global track has two TOF segments",new SFGCrossingSelectionSteps::GlobalTrackHasTwoTOFSegments());

  // Left right and right left tracks
  // tof segment found
  AddStep(4,StepBase::kCut,"Two TOF modules active",new SFGCrossingSelectionSteps::TwoTOFModulesActive());
  // tof segment on global track
  AddStep(4,StepBase::kCut,"Global track has two TOF segments",new SFGCrossingSelectionSteps::GlobalTrackHasTwoTOFSegments());
  AddSplit(2,4);
  AddStep(4,0,StepBase::kCut,"Global track TOF indicates positive x dir",new SFGCrossingSelectionSteps::TrackDirectionFromTOFAlongPosX());
  AddStep(4,1,StepBase::kCut,"Global track TOF indicates negative x dir",new InvertedStep(new SFGCrossingSelectionSteps::TrackDirectionFromTOFAlongPosX()));


  //// ---------------------------------------------------------------------------
  // Set branch alias
  SetBranchAlias(0,"tHAT-SFG-bHAT through",0,0,0);
  SetBranchAlias(1,"tHAT-SFG-USECal through",0,2,0);
  SetBranchAlias(2,"tHAT-SFG-TPC through",0,1,0);
  SetBranchAlias(3,"tHAT-SFG-leftTOF through",0,3,1);
  SetBranchAlias(4,"tHAT-SFG-rightTOF through",0,3,2);
  SetBranchAlias(5,"tHAT-SFG stop",0,3,0);

  SetBranchAlias(6,"TPC-SFG-bHAT through",1,0,0);
  SetBranchAlias(7,"TPC-SFG-USECal through",1,1,0);
  SetBranchAlias(8,"TPC-SFG-tHAT through",0,1,1);       // mirrored branch 1 (0,1,0) up to TOF cut
  SetBranchAlias(9,"TPC-SFG-leftTOF through",1,2,1);
  SetBranchAlias(10,"TPC-SFG-rightTOF through",1,2,2);
  SetBranchAlias(11,"TPC-SFG Cosmics stop",1,2,0);

  SetBranchAlias(12,"USECal-SFG-bHAT through",2,0,0);
  SetBranchAlias(13,"USECal-SFG-TPC through",1,1,1);    // mirrored branch 5 (1,1,0) up to TOF cut
  SetBranchAlias(14,"USECal-SFG-tHAT through",0,2,1);   // mirrored branch 2 (0,2,0) up to TOF cut
  SetBranchAlias(15,"USECal-SFG-leftTOF through",2,1,1); 
  SetBranchAlias(16,"USECal-SFG-rightTOF through",2,1,2); 
  SetBranchAlias(17,"USECal-SFG stop",2,1,0);

  SetBranchAlias(18,"bHAT-SFG-USECal through",2,0,1);   // mirrored branch 8 (2,0,0) up to TOF cut
  SetBranchAlias(19,"bHAT-SFG-TPC through",1,0,1);      // mirrored branch 4 (1,0,0) up to TOF cut
  SetBranchAlias(20,"bHAT-SFG-tHAT through",0,0,1);     // mirrored branch 0 (0,0,0) up to TOF cut
  SetBranchAlias(21,"bHAT-SFG-leftTOF through",3,1);
  SetBranchAlias(22,"bHAT-SFG-rightTOF through",3,2); 
  SetBranchAlias(23,"bHAT-SFG stop",3,0);

  SetBranchAlias(24,"leftTOF-SFG-rightTOF through",4,0);
  SetBranchAlias(25,"rightTOF-SFG-leftTOF through",4,1);
}


//********************************************************************
void sfgCrossingSelection::InitializeEvent(AnaEventC& eventC){
//********************************************************************

  AnaEventB& event = *static_cast<AnaEventB*>(&eventC);

  if(!event.EventBoxes[EventBoxId::kEventBoxTracker])
    event.EventBoxes[EventBoxId::kEventBoxTracker] = new EventBoxTracker();

  // Fill all objects needed by the selection in the event box
  boxUtils::FillTracksWithSFG(event);
  boxUtils::FillTracksWithTPC(event,SubDetId::kSFG);
  boxUtils::FillTracksWithHAT(event);
  boxUtils::FillTracksWithP0D(event);   // for upgrade, P0D  == US Ecal

  // Also fill truth info, if any
  boxUtils::FillTrajsChargedInSFG(event);
  boxUtils::FillTrajsChargedInTPC(event);
  boxUtils::FillTrajsChargedInHAT(event);
  boxUtils::FillTrajsChargedInP0D(event);      // for upgrade, P0D  == US Ecal
 
}


//********************************************************************
bool sfgCrossingSelection::FillEventSummary(AnaEventC& event, Int_t allCutsPassed[]){
//********************************************************************

  // TODO create samples
  if(allCutsPassed[0]){
    static_cast<AnaEventSummaryB*>(event.Summary)->EventSample = SampleId::kUnassigned;
  }
  else if(allCutsPassed[1]){
    static_cast<AnaEventSummaryB*>(event.Summary)->EventSample = SampleId::kUnassigned;
  }
  else if(allCutsPassed[2]){
    static_cast<AnaEventSummaryB*>(event.Summary)->EventSample = SampleId::kUnassigned;
  }
  else if(allCutsPassed[3]){
    static_cast<AnaEventSummaryB*>(event.Summary)->EventSample = SampleId::kUnassigned;
  }
  else if(allCutsPassed[4]){
    static_cast<AnaEventSummaryB*>(event.Summary)->EventSample = SampleId::kUnassigned;
  }
  else if(allCutsPassed[5]){
    static_cast<AnaEventSummaryB*>(event.Summary)->EventSample = SampleId::kUnassigned;
  }
  else if(allCutsPassed[6]){
    static_cast<AnaEventSummaryB*>(event.Summary)->EventSample = SampleId::kUnassigned;
  }
  else if(allCutsPassed[7]){
    static_cast<AnaEventSummaryB*>(event.Summary)->EventSample = SampleId::kUnassigned;
  }
  else if(allCutsPassed[8]){
    static_cast<AnaEventSummaryB*>(event.Summary)->EventSample = SampleId::kUnassigned;
  }
  else if(allCutsPassed[9]){
    static_cast<AnaEventSummaryB*>(event.Summary)->EventSample = SampleId::kUnassigned;
  }
  else if(allCutsPassed[10]){
    static_cast<AnaEventSummaryB*>(event.Summary)->EventSample = SampleId::kUnassigned;
  }
  else if(allCutsPassed[11]){
    static_cast<AnaEventSummaryB*>(event.Summary)->EventSample = SampleId::kUnassigned;
  }
  else if(allCutsPassed[12]){
    static_cast<AnaEventSummaryB*>(event.Summary)->EventSample = SampleId::kUnassigned;
  }
  else if(allCutsPassed[13]){
    static_cast<AnaEventSummaryB*>(event.Summary)->EventSample = SampleId::kUnassigned;
  }
  else if(allCutsPassed[14]){
    static_cast<AnaEventSummaryB*>(event.Summary)->EventSample = SampleId::kUnassigned;
  }
  else if(allCutsPassed[15]){
    static_cast<AnaEventSummaryB*>(event.Summary)->EventSample = SampleId::kUnassigned;
  }
  else if(allCutsPassed[16]){
    static_cast<AnaEventSummaryB*>(event.Summary)->EventSample = SampleId::kUnassigned;
  }
  else if(allCutsPassed[17]){
    static_cast<AnaEventSummaryB*>(event.Summary)->EventSample = SampleId::kUnassigned;
  }
  else if(allCutsPassed[18]){
    static_cast<AnaEventSummaryB*>(event.Summary)->EventSample = SampleId::kUnassigned;
  }
  else if(allCutsPassed[19]){
    static_cast<AnaEventSummaryB*>(event.Summary)->EventSample = SampleId::kUnassigned;
  }
  else if(allCutsPassed[20]){
    static_cast<AnaEventSummaryB*>(event.Summary)->EventSample = SampleId::kUnassigned;
  }
  else if(allCutsPassed[21]){
    static_cast<AnaEventSummaryB*>(event.Summary)->EventSample = SampleId::kUnassigned;
  }
  else if(allCutsPassed[22]){
    static_cast<AnaEventSummaryB*>(event.Summary)->EventSample = SampleId::kUnassigned;
  }
  else if(allCutsPassed[23]){
    static_cast<AnaEventSummaryB*>(event.Summary)->EventSample = SampleId::kUnassigned;
  }
  else if(allCutsPassed[24]){
    static_cast<AnaEventSummaryB*>(event.Summary)->EventSample = SampleId::kUnassigned;
  }
  else if(allCutsPassed[25]){
    static_cast<AnaEventSummaryB*>(event.Summary)->EventSample = SampleId::kUnassigned;
  }

  return (static_cast<AnaEventSummaryB*>(event.Summary)->EventSample != SampleId::kUnassigned);

}

