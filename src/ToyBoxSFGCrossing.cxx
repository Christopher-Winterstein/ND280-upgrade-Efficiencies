#include "ToyBoxSFGCrossing.hxx"

//********************************************************************
ToyBoxSFGCrossing::ToyBoxSFGCrossing() : ToyBoxUpgrade(){
//******************************************************************** 

  MatchCandSFG_Subdet1.clear();
  MatchCandSFG_Subdet1_Subdet2.clear();

  StoppingTrack = nullptr;
  ThroughGoingTrack = nullptr;
  
}


//********************************************************************
 ToyBoxSFGCrossing::~ToyBoxSFGCrossing(){
 //********************************************************************


 }

//********************************************************************
void ToyBoxSFGCrossing::Reset(){
//******************************************************************** 

  MatchCandSFG_Subdet1.clear();
  MatchCandSFG_Subdet1_Subdet2.clear();

  StoppingTrack = nullptr;
  ThroughGoingTrack = nullptr;

}
