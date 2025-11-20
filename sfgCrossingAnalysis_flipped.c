#include "sfgCrossingAnalysis.hxx"

// max values for vector an matrix output vars
const int NMAXHIT = 1000;
const int NMAXNODE = 1000;
const int MAXMATCH = 1000; // max nr manually matched track segment groups per evt
const int MAXSFGSEG = 1000; // max nr sfg segments in manually matched groups


// since
// int SubDetId::NumberOfSetBits(unsigned long v){
// is private, copy it here to use anyway.
int NumberOfSetBits(unsigned long v){
    int c; // c accumulates the total bits set in v
    for (c = 0; v; c++){
        v &= v - 1; // clear the least significant bit set
    }
    return c;
}


//********************************************************************
sfgCrossingControlSamples::sfgCrossingControlSamples(AnalysisAlgorithm *ana) : baseUpgradeAnalysis(ana){
//********************************************************************

  // Add the package version
  ND::versioning().AddPackage("sfgCrossingControlSamples", anaUtils::GetSoftwareVersionFromPath((std::string)getenv("SFGCROSSINGCONTROLSAMPLESROOT")));

}

//********************************************************************
bool sfgCrossingControlSamples::Initialize(){
//********************************************************************

  // Initialize the base class
  if(!baseUpgradeAnalysis::Initialize()) return false;

  // Define categories
  anaUtils::AddStandardCategories();

  // Minimum accum level to save event into the output Micro-trees
  SetMinAccumCutLevelToSave(ND::params().GetParameterI("sfgCrossingControlSamples.MinAccumLevelToSave"));

  // Whether to save SFG hits or nodes
  SaveSFGHits = (bool)ND::params().GetParameterI("sfgCrossingControlSamples.SaveSFGHits");
  SaveSFGNodes = (bool)ND::params().GetParameterI("sfgCrossingControlSamples.SaveSFGNodes");
  SaveAligned = (bool)ND::params().GetParameterI("sfgCrossingControlSamples.SaveManuallyAlignedObjs");

  return true;

}

//********************************************************************
void sfgCrossingControlSamples::DefineSelections(){
//********************************************************************

    sel().AddSelection("sfgCrossingSelection","upgrade cosmic muon selection", new sfgCrossingSelection(false));

}

//********************************************************************
void sfgCrossingControlSamples::DefineCorrections(){
//********************************************************************

  // Default corrections
  baseUpgradeAnalysis::DefineCorrections();

}

//********************************************************************
void sfgCrossingControlSamples::DefineSystematics(){
//********************************************************************

  // Default systematics
  baseUpgradeAnalysis::DefineSystematics();

}

//********************************************************************
void sfgCrossingControlSamples::DefineConfigurations(){
//********************************************************************

  // Default configurations
  baseUpgradeAnalysis::DefineConfigurations();

}

//********************************************************************
void sfgCrossingControlSamples::FillConfigTree(){
//********************************************************************

  // FOR NOW DO NOTHING

}

//********************************************************************
void sfgCrossingControlSamples::FillCategories(){
//********************************************************************

  anaUtils::FillCategories(&GetEvent(), static_cast<AnaTrack*>(box().MainTrack),"", SubDetId::kSFG, false, true); // antinu: false, sand: true

}

//********************************************************************
void sfgCrossingControlSamples::DefineMicroTrees(bool addBase){
//********************************************************************

  // Basic information by default
  if(addBase) baseUpgradeAnalysis::DefineMicroTrees(addBase);

  // ---- Define variables to be saved in micro tree ----
  // (True information -- for main track)
  AddVarI(output(),truetrk_pdg,"truetrk_pdg");
  AddVarF(output(),truetrk_inip,"truetrk_inip");
  AddVar3VF(output(),truetrk_inipos,"truetrk_inipos");
  AddVar3VF(output(),truetrk_inidir,"truetrk_inidir");
  AddVar3VF(output(),truetrk_finpos,"truetrk_finpos");
  AddVarF(output(),truetrk_hatp,"truetrk_hatp");
  AddVarF(output(),truetrk_sfgp,"truetrk_sfgp");

  AddVar3VF(output(),truetrk_sfg_inipos,"truetrk_sfg_inipos");
  AddVar3VF(output(),truetrk_sfg_finpos,"truetrk_sfg_finpos");
  AddVar3VF(output(),truetrk_sfginidir,"truetrk_sfginidir");
  AddVarI(output(),truetrk_sfgstop,"truetrk_sfgstop");

  //AddVarI(output(),truetrk_ndetcross,"truetrk_ndetcross");
  //AddVarI(output(),truetrk_ntof,"truetrk_ntof");
  AddVarVI(output(),truetrk_crossing_all_detenums,"truetrk_crossing_all_detenums",truetrk_ndetcross);
  //AddVarVI(output(),truetrk_crossing_all_tofenums,"truetrk_crossing_all_tofenums",truetrk_ntof);
  AddVarI(output(),truetrk_crossing_sum,"truetrk_crossing_sum");
  AddVarI(output(),truetrk_crossing_det1,"truetrk_crossing_det1");
  AddVarF(output(),truetrk_crossing_det1_inip,"truetrk_crossing_det1_inip");
  AddVarF(output(),truetrk_crossing_det1_exip,"truetrk_crossing_det1_exip");
  AddVar3VF(output(),truetrk_crossing_det1_inipos,"truetrk_crossing_det1_inipos")
  AddVar3VF(output(),truetrk_crossing_det1_finpos,"truetrk_crossing_det1_finpos")
  AddVar3VF(output(),truetrk_det1_inidir,"truetrk_det1_inidir");
  AddVar3VF(output(),truetrk_det1_findir,"truetrk_det1_findir");
  AddVar3VF(output(),truetrk_propagated_det1_sfg_pos,"truetrk_propagated_det1_sfg_pos");
  AddVar3VF(output(),truetrk_propagated_det1_sfg_dir,"truetrk_propagated_det1_sfg_dir");
  AddVarF(output(),truetrk_crossing_det1_len,"truetrk_crossing_det1_len");
  AddVarI(output(),truetrk_crossing_det1_detenum,"truetrk_crossing_det1_detenum");

  AddVarI(output(),truetrk_crossing_det2,"truetrk_crossing_det2");
  AddVarF(output(),truetrk_crossing_det2_inip,"truetrk_crossing_det2_inip");
  AddVarF(output(),truetrk_crossing_det2_exip,"truetrk_crossing_det2_exip");
  AddVar3VF(output(),truetrk_crossing_det2_inipos,"truetrk_crossing_det2_inipos")
  AddVar3VF(output(),truetrk_crossing_det2_finpos,"truetrk_crossing_det2_finpos")
  AddVar3VF(output(),truetrk_det2_inidir,"truetrk_det2_inidir");
  AddVar3VF(output(),truetrk_det2_findir,"truetrk_det2_findir");
  AddVar3VF(output(),truetrk_propagated_det2_sfg_pos,"truetrk_propagated_det2_sfg_pos");
  AddVar3VF(output(),truetrk_propagated_det2_sfg_dir,"truetrk_propagated_det2_sfg_dir");
  AddVarF(output(),truetrk_crossing_det2_len,"truetrk_crossing_det2_len");
  AddVarI(output(),truetrk_crossing_det2_detenum,"truetrk_crossing_det2_detenum");

  AddVarI(output(),truetrk_crossing_sfg,"truetrk_crossing_sfg");
  AddVarI(output(),truetrk_crossing_that,"truetrk_crossing_that");
  AddVarI(output(),truetrk_crossing_bhat,"truetrk_crossing_bhat");
  AddVarI(output(),truetrk_crossing_tpc,"truetrk_crossing_tpc");
  AddVarI(output(),truetrk_crossing_p0d,"truetrk_crossing_p0d");
  AddVarI(output(),truetrk_crossing_tof,"truetrk_crossing_tof");

  AddVarF(output(),truetrk_crossing_sfg_inip,"truetrk_crossing_sfg_inip");
  AddVarF(output(),truetrk_crossing_sfg_exip,"truetrk_crossing_sfg_exip");
  AddVar3VF(output(),truetrk_crossing_sfg_inipos,"truetrk_crossing_sfg_inipos")
  AddVar3VF(output(),truetrk_crossing_sfg_finpos,"truetrk_crossing_sfg_finpos")
  AddVar3VF(output(),truetrk_crossing_sfg_inidir,"truetrk_crossing_sfg_inidir")
  AddVar3VF(output(),truetrk_crossing_sfg_findir,"truetrk_crossing_sfg_findir")
  AddVarF(output(),truetrk_crossing_sfg_len,"truetrk_crossing_sfg_len");

  // (Recon information -- event)
  AddVarVF(output(),event_sfgobj_time,"event_sfgobj_time",event_nsfgobj);
  AddVarI(output(),event_nsfgtpcobj,"event_nsfgtpcobj");
  AddVarI(output(),event_nsfghatobj,"event_nsfghatobj");

  // (Recon information -- main track)
  // TODO clear out what is not used
  AddVar3VF(output(),seletrk_inipos,"seletrk_inipos");
  AddVarF(output(),seletrk_inip,"seletrk_inip");
  AddVar3VF(output(),seletrk_inidir,"seletrk_inidir");
  AddVar3VF(output(),seletrk_finpos,"seletrk_finpos");
  AddVarF(output(),seletrk_vertangle,"seletrk_vertangle");

  AddVarF(output(),seletrk_that_ymin,"seletrk_that_ymin");
  AddVarF(output(),seletrk_bhat_ymax,"seletrk_bhat_ymax");
  AddVar4VF(output(),seletrk_hat_llh,"seletrk_hat_llh");

  AddVar3VF(output(),seletrk_sfg_inipos,"seletrk_sfg_inipos");
  AddVar3VF(output(),seletrk_sfg_finpos,"seletrk_sfg_finpos");

  AddVar3VF(output(),seletrk_that_inipos,"seletrk_that_inipos");
  AddVar3VF(output(),seletrk_that_finpos,"seletrk_that_finpos");
  AddVar3VF(output(),seletrk_that_inidir,"seletrk_that_inidir");
  AddVar3VF(output(),seletrk_that_findir,"seletrk_that_findir");
  AddVar3VF(output(),seletrk_propagated_that_sfg_pos,"seletrk_propagated_that_sfg_pos");
  AddVar3VF(output(),seletrk_propagated_that_sfg_dir,"seletrk_propagated_that_sfg_dir");
  AddVarF(output(),seletrk_that_pullmu,"seletrk_that_pullmu");
  AddVarF(output(),seletrk_that_pullp,"seletrk_that_pullp");
  AddVarF(output(),seletrk_that_pullele,"seletrk_that_pullele");
  AddVarF(output(),seletrk_that_pullpi,"seletrk_that_pullpi");
  AddVar3VF(output(),seletrk_bhat_inipos,"seletrk_bhat_inipos");
  AddVar3VF(output(),seletrk_bhat_finpos,"seletrk_bhat_finpos");
  AddVar3VF(output(),seletrk_bhat_inidir,"seletrk_bhat_inidir");
  AddVar3VF(output(),seletrk_bhat_findir,"seletrk_bhat_findir");
  AddVar3VF(output(),seletrk_propagated_bhat_sfg_pos,"seletrk_propagated_bhat_sfg_pos");
  AddVar3VF(output(),seletrk_propagated_bhat_sfg_dir,"seletrk_propagated_bhat_sfg_dir");
  AddVarF(output(),seletrk_bhat_pullmu,"seletrk_bhat_pullmu");
  AddVarF(output(),seletrk_bhat_pullp,"seletrk_bhat_pullp");
  AddVarF(output(),seletrk_bhat_pullele,"seletrk_bhat_pullele");
  AddVarF(output(),seletrk_bhat_pullpi,"seletrk_bhat_pullpi");
  AddVar3VF(output(),seletrk_tpc1_inipos,"seletrk_tpc1_inipos");
  AddVar3VF(output(),seletrk_tpc1_finpos,"seletrk_tpc1_finpos");

  AddVarF(output(),seletrk_that_inip,"seletrk_that_inip");
  AddVarF(output(),seletrk_that_exip,"seletrk_that_exip");
  AddVarF(output(),seletrk_bhat_inip,"seletrk_bhat_inip");
  AddVarF(output(),seletrk_bhat_exip,"seletrk_bhat_exip");
  AddVarF(output(),seletrk_tpc1_inip,"seletrk_tpc1_inip");
  AddVarI(output(),seletrk_that_nnode,"seletrk_that_nnode");
  AddVarI(output(),seletrk_bhat_nnode,"seletrk_bhat_nnode");
  AddVarI(output(),seletrk_tpc1_nnode,"seletrk_tpc1_nnode");

  AddVar3VF(output(),seletrk_sfginidir,"seletrk_sfginidir");
  AddVar3VF(output(),seletrk_sfgfindir,"seletrk_sfgfindir");

  

  // sfg track segments on the global track
  AddVarI(output(),seletrk_nsfgseg,"seletrk_nsfgseg");
  AddVarVF(output(),seletrk_sfgedep,"seletrk_sfgedep",seletrk_nsfgseg);
  AddVarF(output(),seletrk_sfgedep_sum,"seletrk_sfgedep_sum");
  AddVarVF(output(),seletrk_sfglen,"seletrk_sfglen",seletrk_nsfgseg);
  AddVarF(output(),seletrk_sfglen_from_nodes,"seletrk_sfglen_from_nodes");

  // tof segments on the main track
  AddVarI(output(),seletrk_ntofseg,"seletrk_ntofseg");
  AddVarF(output(),seletrk_tof_timeA,"seletrk_tof_timeA")
  AddVarF(output(),seletrk_tof_timeB,"seletrk_tof_timeB")
  AddVarI(output(),seletrk_tof_detenumA,"seletrk_tof_detenumA")
  AddVarI(output(),seletrk_tof_detenumB,"seletrk_tof_detenumB")

  // sfg track hits
  AddVarMF(output(),seletrk_sfghit_pos,"seletrk_sfghit_pos",seletrk_nsfghit,-NMAXHIT,3);
  AddVarVF(output(),seletrk_sfghit_charge,"seletrk_sfghit_charge",seletrk_nsfghit);

  // sfg track nodes
  AddVarVF(output(),seletrk_sfgnode_nr,"seletrk_sfgnode_nr",seletrk_nsfgnode);
  AddVarMF(output(),seletrk_sfgnode_pos,"seletrk_sfgnode_pos",seletrk_nsfgnode,-NMAXNODE,3);
  AddVarVF(output(),seletrk_sfgnode_edepo,"seletrk_sfgnode_edepo",seletrk_nsfgnode);
  AddVarVF(output(),seletrk_sfgnode_edepo_smooth,"seletrk_sfgnode_edepo_smooth",seletrk_nsfgnode);

  // (Recon information -- individual subdetector segments)

  // manually matched segments
  if (SaveAligned) {
    // one entry per matched group of subdet segments
    AddVarVF(output(),matched_sfg_edep_sum,"matched_sfg_edep_sum",nmatched);
    AddVarVF(output(),matched_momloss,"matched_momloss",nmatched);
    AddVarVF(output(),matched_eneloss,"matched_eneloss",nmatched);
    AddVarVF(output(),matched_subdet1_inip,"matched_subdet1_inip",nmatch_subdet1);
    AddVarVF(output(),matched_subdet2_inip,"matched_subdet2_inip",nmatch_subdet2);
    AddVarMF(output(),matched_subdet1_inipos,"matched_subdet1_inipos",nmatch_subdet1,-MAXSFGSEG,3);
    AddVarMF(output(),matched_subdet2_inipos,"matched_subdet2_inipos",nmatch_subdet1,-MAXSFGSEG,3);
    AddVarMF(output(),matched_subdet1_finpos,"matched_subdet1_finpos",nmatch_subdet1,-MAXSFGSEG,3);
    AddVarMF(output(),matched_subdet2_finpos,"matched_subdet2_finpos",nmatch_subdet1,-MAXSFGSEG,3);
     
    // angles and orthogonal distances between segments
    // TODO update and do only d1 for closest start/end points
    // once track sense is reliable
    AddVarVF(output(),matched_sfg_subdet1_seg_d1,"matched_sfg_subdet1_seg_d1",nmatch_subdet1);
    AddVarVF(output(),matched_sfg_subdet1_seg_d2,"matched_sfg_subdet1_seg_d2",nmatch_subdet1);
    AddVarVF(output(),matched_sfg_subdet1_seg_angle,"matched_sfg_subdet1_seg_angle",nmatch_subdet1);
    AddVarVF(output(),matched_sfg_subdet2_seg_d1,"matched_sfg_subdet2_seg_d1",nmatch_subdet2);
    AddVarVF(output(),matched_sfg_subdet2_seg_d2,"matched_sfg_subdet2_seg_d2",nmatch_subdet2);
    AddVarVF(output(),matched_sfg_subdet2_seg_angle,"matched_sfg_subdet2_seg_angle",nmatch_subdet2);

    // details on the sfg segments that are part of manually matched track groups
    AddVarMF(output(),matched_sfg_inipos,"matched_sfg_inipos",nmatchsfg,-MAXSFGSEG,3);
    AddVarMF(output(),matched_sfg_finpos,"matched_sfg_finpos",nmatchsfg,-MAXSFGSEG,3);
    AddVarMF(output(),matched_sfg_inidir,"matched_sfg_inidir",nmatchsfg,-MAXSFGSEG,3);
    AddVarMF(output(),matched_sfg_findir,"matched_sfg_findir",nmatchsfg,-MAXSFGSEG,3);
    AddVarVF(output(),matched_sfgnode_nr,"matched_sfgnode_nr",nsfgnodes_matched);
    AddVarMF(output(),matched_sfgnode_pos,"matched_sfgnode_pos",nsfgnodes_matched,-NMAXNODE,3);
    AddVarVF(output(),matched_sfgnode_edepo,"matched_sfgnode_edepo",nsfgnodes_matched);
    AddVarVF(output(),matched_sfgnode_edepo_smooth,"matched_sfgnode_edepo_smooth",nsfgnodes_matched);
  }

}

//********************************************************************
void sfgCrossingControlSamples::DefineTruthTree(){
//********************************************************************

  // Basic information by default
  baseUpgradeAnalysis::DefineTruthTree();

  // ---- Define variables to be saved in truth tree ----
  AddVarI(output(),true_ntracks,"true_ntracks");
  AddVarVI(output(),truetrk_crossing_all_detenums,"truetrk_crossing_all_detenums",truetrk_ndetcross);
  //AddVarVI(output(),truetrk_crossing_all_tofenums,"truetrk_crossing_all_tofenums",truetrk_ntof);

    AddVarI(output(),truetrk_pdg,"truetrk_pdg");
  AddVarF(output(),truetrk_inip,"truetrk_inip");
  AddVar3VF(output(),truetrk_inipos,"truetrk_inipos");
  AddVar3VF(output(),truetrk_inidir,"truetrk_inidir");
  AddVar3VF(output(),truetrk_finpos,"truetrk_finpos");
  AddVarF(output(),truetrk_hatp,"truetrk_hatp");
  AddVarF(output(),truetrk_sfgp,"truetrk_sfgp");

  AddVar3VF(output(),truetrk_sfg_inipos,"truetrk_sfg_inipos");
  AddVar3VF(output(),truetrk_sfg_finpos,"truetrk_sfg_finpos");
  AddVar3VF(output(),truetrk_sfginidir,"truetrk_sfginidir");
  AddVarI(output(),truetrk_sfgstop,"truetrk_sfgstop");

  AddVarI(output(),truetrk_crossing_sum,"truetrk_crossing_sum");
  AddVarI(output(),truetrk_crossing_det1,"truetrk_crossing_det1");
  AddVarF(output(),truetrk_crossing_det1_inip,"truetrk_crossing_det1_inip");
  AddVarF(output(),truetrk_crossing_det1_exip,"truetrk_crossing_det1_exip");
  AddVar3VF(output(),truetrk_crossing_det1_inipos,"truetrk_crossing_det1_inipos")
  AddVar3VF(output(),truetrk_crossing_det1_finpos,"truetrk_crossing_det1_finpos")
  AddVarF(output(),truetrk_crossing_det1_len,"truetrk_crossing_det1_len");
  AddVarI(output(),truetrk_crossing_det1_detenum,"truetrk_crossing_det1_detenum");
  AddVarI(output(),truetrk_crossing_det2,"truetrk_crossing_det2");
  AddVarF(output(),truetrk_crossing_det2_inip,"truetrk_crossing_det2_inip");
  AddVarF(output(),truetrk_crossing_det2_exip,"truetrk_crossing_det2_exip");
  AddVar3VF(output(),truetrk_crossing_det2_inipos,"truetrk_crossing_det2_inipos")
  AddVar3VF(output(),truetrk_crossing_det2_finpos,"truetrk_crossing_det2_finpos")
  AddVarF(output(),truetrk_crossing_det2_len,"truetrk_crossing_det2_len");
  AddVarI(output(),truetrk_crossing_det2_detenum,"truetrk_crossing_det2_detenum");
  AddVarI(output(),truetrk_crossing_that,"truetrk_crossing_that");
  AddVarI(output(),truetrk_crossing_bhat,"truetrk_crossing_bhat");
  AddVarI(output(),truetrk_crossing_tpc,"truetrk_crossing_tpc");
  AddVarI(output(),truetrk_crossing_p0d,"truetrk_crossing_p0d");
  AddVarI(output(),truetrk_crossing_sfg,"truetrk_crossing_sfg");
  AddVarI(output(),truetrk_crossing_tof,"truetrk_crossing_tof");
  AddVarF(output(),truetrk_crossing_sfg_inip,"truetrk_crossing_sfg_inip");
  AddVarF(output(),truetrk_crossing_sfg_exip,"truetrk_crossing_sfg_exip");
  AddVar3VF(output(),truetrk_crossing_sfg_inipos,"truetrk_crossing_sfg_inipos")
  AddVar3VF(output(),truetrk_crossing_sfg_finpos,"truetrk_crossing_sfg_finpos")
  AddVarF(output(),truetrk_crossing_sfg_len,"truetrk_crossing_sfg_len");



}

//********************************************************************
void sfgCrossingControlSamples::FillMicroTrees(bool addBase){
//********************************************************************

  // Basic information by default
  if(addBase) baseUpgradeAnalysis::FillMicroTreesBase(addBase);

  // Fill reconstruction information in the micro tree
  FillMicroTreeRecon();

  // Fill truth information in the micro tree
  FillMicroTreeTrue();

}

//********************************************************************
void sfgCrossingControlSamples::FillMicroTreeRecon(){
//********************************************************************

  // manually matched segments for events with only stopping tracks
  if (SaveAligned) {
    if(box().MatchCandSFG_Subdet1_Subdet2.size()==0 && box().MatchCandSFG_Subdet1.size() > 0) {

      for (auto match_group : box().MatchCandSFG_Subdet1) {
        float before_mom = 0;
        float det1_inipos[3];
        float det1_finpos[3];
        float sfg_inipos[3];
        float sfg_finpos[3];
        float det1_inidir[3];
        float det1_findir[3];
        float det1_posvec[3];
        float sfg_inidir[3];
        float sfg_findir[3];
        std::shared_ptr<AnaParticleMomB> before_cand = std::get<1>(match_group);
        AnaTrackB *before_trk = dynamic_cast<AnaTrackB*>(before_cand.get());
        if (before_trk->nHATSegments > 0) {
          for (int i=0; i<before_trk->nHATSegments; i++) {
            AnaHATParticle *before_p = dynamic_cast<AnaHATParticle*>(before_trk->HATSegments[i]);
            if (before_p->PositionStart[1] > 0 && before_p->Momentum > 0) {
              before_mom = before_p->Momentum;
              for (int j=0; j<3; j++) {
                det1_inipos[j] = before_p->PositionStart[j];
                det1_finpos[j] = before_p->PositionEnd[j];
                det1_inidir[j] = before_p->DirectionStart[j];
                det1_findir[j] = before_p->DirectionEnd[j];
                det1_posvec[j] = before_p->PositionEnd[j]-before_p->PositionStart[j];
              }
              output().FillMatrixVarFromArray(matched_subdet1_inipos,before_p->PositionStart,3);
              output().FillMatrixVarFromArray(matched_subdet1_finpos,before_p->PositionEnd,3);
            }
          }
        } else if (before_trk->nTPCSegments > 0) {
          // only save TPC1
          AnaTPCParticle *before_p = dynamic_cast<AnaTPCParticle*>(before_trk->TPCSegments[0]);
          if (before_p) {
            before_mom = before_p->Momentum;
            for (int j=0; j<3; j++) {
              det1_inipos[j] = before_p->PositionStart[j];
              det1_finpos[j] = before_p->PositionEnd[j];
              det1_inidir[j] = before_p->DirectionStart[j];
              det1_findir[j] = before_p->DirectionEnd[j];
              det1_posvec[j] = before_p->PositionEnd[j]-before_p->PositionStart[j];
            }
            output().FillMatrixVarFromArray(matched_subdet1_inipos,before_p->PositionStart,3);
            output().FillMatrixVarFromArray(matched_subdet1_finpos,before_p->PositionEnd,3);
          }
        } else if (before_trk->nP0DSegments > 0) {
          AnaP0DParticleB* before_p = dynamic_cast<AnaP0DParticleB*>(before_trk->P0DSegments[0]);
          if (before_p) {
            //before_mom = before_p->Momentum;
            for (int j=0; j<3; j++) {
              det1_inipos[j] = before_p->PositionStart[j];
              det1_finpos[j] = before_p->PositionEnd[j];
              det1_inidir[j] = before_p->DirectionStart[j];
              det1_findir[j] = before_p->DirectionEnd[j];
              det1_posvec[j] = before_p->PositionEnd[j]-before_p->PositionStart[j];
            }
            output().FillMatrixVarFromArray(matched_subdet1_inipos,before_p->PositionStart,3);
            output().FillMatrixVarFromArray(matched_subdet1_finpos,before_p->PositionEnd,3);
          }
        }
        // sfg Edep 
        float edep_sum = 0;
        std::vector<std::shared_ptr<AnaParticleMomB>> sfg_cands = std::get<0>(match_group);
        int count= 0;
        for (auto sfg_cand : sfg_cands) {
          AnaTrackB *sfg_trk = dynamic_cast<AnaTrackB*>(sfg_cand.get());
          if (!sfg_trk) continue;

          AnaSFGParticle *sfg_seg = dynamic_cast<AnaSFGParticle*>(sfg_trk->SFGSegments[0]);
          if (!sfg_seg) continue;
          // use pos and dir of longest segment later for angles
          output().FillMatrixVarFromArray(matched_sfg_inipos,sfg_trk->PositionStart,3);
          output().FillMatrixVarFromArray(matched_sfg_finpos,sfg_trk->PositionEnd,3);
          output().FillMatrixVarFromArray(matched_sfg_inidir,sfg_trk->DirectionStart,3);
          output().FillMatrixVarFromArray(matched_sfg_findir,sfg_trk->DirectionEnd,3);
          output().IncrementCounter(nmatchsfg);
          if (sfg_seg->EDeposit > 0) edep_sum += sfg_seg->EDeposit;
          if (SaveSFGNodes) {
            std::vector<float> node_edepo_smooth_vec = UpgradeSFGdEdXUtils::SmoothNodeEnergy(sfg_seg);
            for(int i = 0; i < (int)sfg_seg->Nodes.size(); i++){

              AnaNode *node = sfg_seg->Nodes[i];
              if (!node) continue;

              output().FillVectorVar(matched_sfgnode_nr,i);

              // Position
              output().FillMatrixVarFromArray(matched_sfgnode_pos,node->Position,3);

              // Energy deposition
              output().FillVectorVar(matched_sfgnode_edepo,node->EDeposit);
              // Smoothed energy deposition
              output().FillVectorVar(matched_sfgnode_edepo_smooth,node_edepo_smooth_vec[i]);
              // Update counter
              output().IncrementCounter(nsfgnodes_matched);

            } // End of SFG node loop
          }
          if (count == 0) {
            for (int j=0; j<3; j++) {
              sfg_inipos[j] = sfg_seg->PositionStart[j];
              sfg_finpos[j] = sfg_seg->PositionEnd[j];
              sfg_inidir[j] = sfg_seg->DirectionStart[j];
              sfg_findir[j] = sfg_seg->DirectionEnd[j];
            }
            count++;
          }
        }
        
        // all angles and offsets calculated wrt longest sfgd segment
        float det1_angle = std::acos(SFGCrossingSelectionUtils::calculateAngle(det1_findir,sfg_inidir))*180/M_PI;
        float det1_d1 = SFGCrossingSelectionUtils::distanceToLine(det1_finpos,det1_posvec,sfg_inipos);
        float det1_d2 = SFGCrossingSelectionUtils::distanceToLine(det1_finpos,det1_posvec,sfg_finpos);
        output().FillVectorVar(matched_sfg_subdet1_seg_angle, (float)det1_angle);
        output().FillVectorVar(matched_sfg_subdet1_seg_d1, (float)det1_d1);
        output().FillVectorVar(matched_sfg_subdet1_seg_d2, (float)det1_d2);

        // Save to output
        output().FillVectorVar(matched_sfg_edep_sum,edep_sum);
        output().IncrementCounter(nmatched);
        output().FillVectorVar(matched_subdet1_inip,before_mom);
        output().IncrementCounter(nmatch_subdet1);
        
      }
    }
    if(box().MatchCandSFG_Subdet1_Subdet2.size()>0) {

      for (auto match_group : box().MatchCandSFG_Subdet1_Subdet2) {

        float before_mom = 0;
        float after_mom = 0;
        float det1_inipos[3];
        float det1_finpos[3];
        float sfg_inipos[3];
        float sfg_finpos[3];
        float det2_inipos[3];
        float det2_finpos[3];
        float det1_inidir[3];
        float det1_findir[3];
        float det1_posvec[3];
        float sfg_inidir[3];
        float sfg_findir[3];
        float det2_inidir[3];
        float det2_findir[3];
        float det2_posvec[3];
        std::shared_ptr<AnaParticleMomB> before_cand = std::get<1>(match_group);
        AnaTrackB *before_trk = dynamic_cast<AnaTrackB*>(before_cand.get());
        if (before_trk->nHATSegments > 0) {
          for (int i=0; i<before_trk->nHATSegments; i++) {
            AnaHATParticle *before_p = dynamic_cast<AnaHATParticle*>(before_trk->HATSegments[i]);
            if (before_p->PositionStart[1] > 0 && before_p->Momentum > 0) {
              before_mom = before_p->Momentum;
              for (int j=0; j<3; j++) {
                det1_inipos[j] = before_p->PositionStart[j];
                det1_finpos[j] = before_p->PositionEnd[j];
                det1_inidir[j] = before_p->DirectionStart[j];
                det1_findir[j] = before_p->DirectionEnd[j];
                det1_posvec[j] = before_p->PositionEnd[j]-before_p->PositionStart[j];
              }
              output().FillMatrixVarFromArray(matched_subdet1_inipos,before_p->PositionStart,3);
              output().FillMatrixVarFromArray(matched_subdet1_finpos,before_p->PositionEnd,3);
            }
          }
        } else if (before_trk->nTPCSegments > 0) {
          // only save TPC1
          AnaTPCParticle *before_p = dynamic_cast<AnaTPCParticle*>(before_trk->TPCSegments[0]);
          if (before_p) {
            before_mom = before_p->Momentum;
            for (int j=0; j<3; j++) {
              det1_inipos[j] = before_p->PositionStart[j];
              det1_finpos[j] = before_p->PositionEnd[j];
              det1_inidir[j] = before_p->DirectionStart[j];
              det1_findir[j] = before_p->DirectionEnd[j];
              det1_posvec[j] = before_p->PositionEnd[j]-before_p->PositionStart[j];
            }
            output().FillMatrixVarFromArray(matched_subdet1_inipos,before_p->PositionStart,3);
            output().FillMatrixVarFromArray(matched_subdet1_finpos,before_p->PositionEnd,3);
          }
        } else if (before_trk->nP0DSegments > 0) {
          AnaP0DParticleB* before_p = dynamic_cast<AnaP0DParticleB*>(before_trk->P0DSegments[0]);
          if (before_p) {
            //before_mom = before_p->Momentum;
            for (int j=0; j<3; j++) {
              det1_inipos[j] = before_p->PositionStart[j];
              det1_finpos[j] = before_p->PositionEnd[j];
              det1_inidir[j] = before_p->DirectionStart[j];
              det1_findir[j] = before_p->DirectionEnd[j];
              det1_posvec[j] = before_p->PositionEnd[j]-before_p->PositionStart[j];
            }
            output().FillMatrixVarFromArray(matched_subdet1_inipos,before_p->PositionStart,3);
            output().FillMatrixVarFromArray(matched_subdet1_finpos,before_p->PositionEnd,3);
          }
        }
        // track after sfg
        std::shared_ptr<AnaParticleMomB> after_cand = std::get<2>(match_group);
        AnaTrackB *after_trk = dynamic_cast<AnaTrackB*>(after_cand.get());
        if (after_trk->nHATSegments > 0) {
          for (int i=0; i<after_trk->nHATSegments; i++) {
            AnaHATParticle *after_p = dynamic_cast<AnaHATParticle*>(after_trk->HATSegments[i]);
            if (after_p->PositionStart[1] < 0 && after_p->Momentum > 0) {
              after_mom = after_p->Momentum;
              for (int j=0; j<3; j++) {
                det2_inipos[j] = after_p->PositionStart[j];
                det2_finpos[j] = after_p->PositionEnd[j];
                det2_inidir[j] = after_p->DirectionStart[j];
                det2_findir[j] = after_p->DirectionEnd[j];
                det2_posvec[j] = after_p->PositionEnd[j]-after_p->PositionStart[j];
              }
              output().FillMatrixVarFromArray(matched_subdet2_inipos,after_p->PositionStart,3);
              output().FillMatrixVarFromArray(matched_subdet2_finpos,after_p->PositionEnd,3);
            }
          }
        } else if (after_trk->nTPCSegments > 0) {
          AnaTPCParticle *after_p = dynamic_cast<AnaTPCParticle*>(after_trk->TPCSegments[0]);
          if (after_p) {
            after_mom = after_p->Momentum;
            for (int j=0; j<3; j++) {
              det2_inipos[j] = after_p->PositionStart[j];
              det2_finpos[j] = after_p->PositionEnd[j];
              det2_inidir[j] = after_p->DirectionStart[j];
              det2_findir[j] = after_p->DirectionEnd[j];
              det2_posvec[j] = after_p->PositionEnd[j]-after_p->PositionStart[j];
            }
            output().FillMatrixVarFromArray(matched_subdet2_inipos,after_p->PositionStart,3);
            output().FillMatrixVarFromArray(matched_subdet2_finpos,after_p->PositionEnd,3);
          }
        } else if (after_trk->nP0DSegments > 0) {
          AnaP0DParticleB* after_p = dynamic_cast<AnaP0DParticleB*>(after_trk->P0DSegments[0]);
          if (after_p) {
            //after_mom = after_p->Momentum;
            for (int j=0; j<3; j++) {
              det2_inipos[j] = after_p->PositionStart[j];
              det2_finpos[j] = after_p->PositionEnd[j];
              det2_inidir[j] = after_p->DirectionStart[j];
              det2_findir[j] = after_p->DirectionEnd[j];
              det2_posvec[j] = after_p->PositionEnd[j]-after_p->PositionStart[j];
            }
            output().FillMatrixVarFromArray(matched_subdet2_inipos,after_p->PositionStart,3);
            output().FillMatrixVarFromArray(matched_subdet2_finpos,after_p->PositionEnd,3);
          }
        }
        // sfg Edep 
        float edep_sum = 0;
        std::vector<std::shared_ptr<AnaParticleMomB>> sfg_cands = std::get<0>(match_group);
        int count= 0;
        for (auto sfg_cand : sfg_cands) {
          AnaTrackB *sfg_trk = dynamic_cast<AnaTrackB*>(sfg_cand.get());
          if (!sfg_trk) continue;

          AnaSFGParticle *sfg_seg = dynamic_cast<AnaSFGParticle*>(sfg_trk->SFGSegments[0]);
          if (!sfg_seg) continue;

          output().FillMatrixVarFromArray(matched_sfg_inipos,sfg_trk->PositionStart,3);
          output().FillMatrixVarFromArray(matched_sfg_finpos,sfg_trk->PositionEnd,3);
          output().FillMatrixVarFromArray(matched_sfg_inidir,sfg_trk->DirectionStart,3);
          output().FillMatrixVarFromArray(matched_sfg_findir,sfg_trk->DirectionEnd,3);
          output().IncrementCounter(nmatchsfg);

          if (sfg_seg->EDeposit > 0) edep_sum += sfg_seg->EDeposit;

          if (SaveSFGNodes) {
            std::vector<float> node_edepo_smooth_vec = UpgradeSFGdEdXUtils::SmoothNodeEnergy(sfg_seg);
            for(int i = 0; i < (int)sfg_seg->Nodes.size(); i++){

              AnaNode *node = sfg_seg->Nodes[i];
              if (!node) continue;

              // Position
              output().FillMatrixVarFromArray(matched_sfgnode_pos,node->Position,3);

              // Energy deposition
              output().FillVectorVar(matched_sfgnode_edepo,node->EDeposit);
              // Smoothed energy deposition
              output().FillVectorVar(matched_sfgnode_edepo_smooth,node_edepo_smooth_vec[i]);
              // Update counter
              output().IncrementCounter(nsfgnodes_matched);

            } // End of SFG node loop
          }

          // use pos and dir of longest segment later for angles
          if (count == 0) {
            for (int j=0; j<3; j++) {
              sfg_inipos[j] = sfg_seg->PositionStart[j];
              sfg_finpos[j] = sfg_seg->PositionEnd[j];
              sfg_inidir[j] = sfg_seg->DirectionStart[j];
              sfg_findir[j] = sfg_seg->DirectionEnd[j];
            }
            count++;
          }
        }
        
        // all angles and offsets calculated wrt longest sfgd segment
        
        float det1_angle = std::acos(SFGCrossingSelectionUtils::calculateAngle(det1_findir,sfg_inidir))*180/M_PI;
        float det2_angle = std::acos(SFGCrossingSelectionUtils::calculateAngle(sfg_findir,det2_inidir))*180/M_PI;
        float det1_d1 = SFGCrossingSelectionUtils::distanceToLine(det1_finpos,det1_posvec,sfg_inipos);
        float det1_d2 = SFGCrossingSelectionUtils::distanceToLine(det1_finpos,det1_posvec,sfg_finpos);
        float det2_d1 = SFGCrossingSelectionUtils::distanceToLine(det2_finpos,det2_posvec,sfg_inipos);
        float det2_d2 = SFGCrossingSelectionUtils::distanceToLine(det2_finpos,det2_posvec,sfg_finpos);
        output().FillVectorVar(matched_sfg_subdet1_seg_angle, (float)det1_angle);
        output().FillVectorVar(matched_sfg_subdet2_seg_angle, (float)det2_angle);
        output().FillVectorVar(matched_sfg_subdet1_seg_d1, (float)det1_d1);
        output().FillVectorVar(matched_sfg_subdet1_seg_d2, (float)det1_d2);
        output().FillVectorVar(matched_sfg_subdet2_seg_d1, (float)det2_d1);
        output().FillVectorVar(matched_sfg_subdet2_seg_d2, (float)det2_d2);

        // Save to output
        output().FillVectorVar(matched_momloss,before_mom - after_mom);
        float eneloss = std::sqrt(std::pow(before_mom,2)+std::pow(105,2)) - std::sqrt(std::pow(after_mom,2)+std::pow(105,2));
        output().FillVectorVar(matched_eneloss,eneloss);
        output().FillVectorVar(matched_sfg_edep_sum,edep_sum);
        output().IncrementCounter(nmatched);
        output().FillVectorVar(matched_subdet1_inip,before_mom);
        output().IncrementCounter(nmatch_subdet1);
        output().FillVectorVar(matched_subdet2_inip,after_mom);
        output().IncrementCounter(nmatch_subdet2);
        
      }
    }
  }

  // Global track reco infomration
  if(box().MainTrack){

    AnaTrack *track = static_cast<AnaTrack*>(box().MainTrack);

    std::cout << track->PositionStart[1] << std::endl;

    if (!box().MainTrack->GetIsFlipped()){
      UpgradeBaseReconUtils::FlipSFGTrack(track)
    }

    std::cout << track->PositionStart[1] << std::endl;


    // Initial position
    output().FillVectorVarFromArray(seletrk_inipos,track->PositionStart,3);

    // Global momentum
    output().FillVar(seletrk_inip,track->Momentum);

    // Initial direction
    output().FillVectorVarFromArray(seletrk_inidir,track->DirectionStart,3);

    // Angle to the y-axis (the bigger, the less vertical)
    float vertangle = std::atan(std::sqrt(std::pow((float)(track->DirectionStart[0]),2)+std::pow((float)(track->DirectionStart[0]),2))/((float)(track->DirectionStart[1])));
    output().FillVar(seletrk_vertangle,vertangle);

    // Final position
    output().FillVectorVarFromArray(seletrk_finpos,track->PositionEnd,3);

    int ntof = track->nTOFSegments;
    output().FillVar(seletrk_ntofseg,(int)ntof);

    if (ntof>0) {
        for (int i=0; i < ntof; i++) {
            AnaTOFParticle *tof_seg = static_cast<AnaTOFParticle*>(track->TOFSegments[i]);
            if (!tof_seg) continue;
           
            float toftime = tof_seg->PositionStart[3];
            int tofenum = tof_seg->Module;
            if (i==0) {
                output().FillVar(seletrk_tof_timeA,toftime);
                output().FillVar(seletrk_tof_detenumA,tofenum);
            }
            if (i==1) {
                output().FillVar(seletrk_tof_timeB,toftime);
                output().FillVar(seletrk_tof_detenumB,tofenum);
            }
        }
    }



    // HAT segment positions
    for(int i = 0; i < track->nHATSegments; i++){

      AnaHATParticle *hat_seg = static_cast<AnaHATParticle*>(track->HATSegments[i]);

      if(hat_seg->PositionStart[1] > 0){ // Top HAT
        float ymin = hat_seg->PositionStart[1] < hat_seg->PositionEnd[1] ?
                     hat_seg->PositionStart[1] : hat_seg->PositionEnd[1];
        output().FillVar(seletrk_that_ymin,ymin);
      }
      else{ // Bottom HAT
        float ymax = hat_seg->PositionStart[1] > hat_seg->PositionEnd[1] ?
                     hat_seg->PositionStart[1] : hat_seg->PositionEnd[1];
        output().FillVar(seletrk_bhat_ymax,ymax);
      }

    } // End of HAT segment loop

    // HAT PID likelihood
    // copied from stoppping cs
    //float hat_pid_llh[4];
    //if((box().StoppingTrack_HATDet == SubDetId::kTopHAT) || (box().StoppingTrack_HATDet == SubDetId::kBottomHAT)){
    //  //UpgradeBaseReconUtils::GetHATPIDLikelihoods(box().MainTrack,hat_pid_llh,box().StoppingTrack_HATDet);
    //}
    //output().FillVectorVarFromArray(seletrk_hat_llh,hat_pid_llh,4);

    // -------------------------------------------------------------

    // SFG segment initial position
    float sfg_inipos[3];
    float sfg_finpos[3];
    UpgradeBaseSelectionUtils::GetSubDetIniPos(box().MainTrack,SubDetId::kSFG,sfg_inipos);
    AnaParticleB *det_seg = anaUtils::GetSegmentInDet(*box().MainTrack,SubDetId::kSFG);

    std::cout << "GetSubDetIniPos:" << "X " << sfg_inipos[0] << " Y " << sfg_inipos[1] << " Z " << sfg_inipos[2] << std::endl;
    std::cout << "SFG pre-init pos:" << "X " << det_seg->PositionStart[0] << " Y " << det_seg->PositionStart[1] << " Z " << det_seg->PositionStart[2] << std::endl;
    std::cout << "SFG pre-fin pos:" << "X " << det_seg->PositionEnd[0] << " Y " << det_seg->PositionEnd[1] << " Z " << det_seg->PositionEnd[2] << std::endl;

    if (!box().MainTrack->GetIsFlipped()){
      std::cout << "Flipping !" << std::endl;
      float temp_pos[3] = { det_seg->PositionEnd[0], det_seg->PositionEnd[1], det_seg->PositionEnd[2] };
      for(int i = 0; i < 3; i++){ det_seg->PositionEnd[i] = det_seg->PositionStart[i];det_seg->PositionStart[i] = temp_pos[i];}
    }

    for(int i = 0; i < 3; i++){ sfg_finpos[i] = det_seg->PositionEnd[i]; sfg_inipos[i] = det_seg->PositionStart[i];}


    std::cout << "SFG init pos:" << "X " << sfg_inipos[0] << " Y " << sfg_inipos[1] << " Z " << sfg_inipos[2] << std::endl;
    std::cout << "SFG fin pos:" << "X " << sfg_finpos[0] << " Y " << sfg_finpos[1] << " Z " << sfg_finpos[2] << std::endl;


    output().FillVectorVarFromArray(seletrk_sfg_inipos,sfg_inipos,3);
    output().FillVectorVarFromArray(seletrk_sfg_finpos,sfg_finpos,3);

    // SFG segment initial direction
    float sfg_inidir[3];
    UpgradeBaseSelectionUtils::GetSubDetIniDir(box().MainTrack,SubDetId::kSFG,sfg_inidir);

    // SFG segment final direction
    float sfg_findir[3];
    UpgradeBaseSelectionUtils::GetSubDetFinDir(box().MainTrack,SubDetId::kSFG,sfg_findir);
    
    if (!box().MainTrack->GetIsFlipped()){
      float temp_dir[3] = { sfg_findir[0], sfg_findir[1], sfg_findir[2] };
      for(int i = 0; i < 3; i++){ sfg_findir[i] = -sfg_inidir[i]; sfg_inidir[i] = -temp_dir[i];}
    }

    
    output().FillVectorVarFromArray(seletrk_sfginidir,sfg_inidir,3);
    output().FillVectorVarFromArray(seletrk_sfgfindir,sfg_findir,3);

    std::cout << "SFG init dir:" << "X " << sfg_inidir[0] << " Y " << sfg_inidir[1] << " Z " << sfg_inidir[2] << std::endl;
    std::cout << "SFG fin dir:" << "X " << sfg_findir[0] << " Y " << sfg_findir[1] << " Z " << sfg_findir[2] << std::endl;


    // copy SFG entrance/exit (these are from the SFG crossing we just detected)
    float sfg_ent[3];
    float sfg_ex[3];
    for (int i=0; i<3; ++i) { sfg_ent[i] = sfg_inipos[i]; sfg_ex[i] = sfg_finpos[i]; }

    // compute SFG X/Z bounds (use min/max of entrance and exit to be safe)
    Float_t sfg_minX = std::min(sfg_ent[0], sfg_ex[0]);
    Float_t sfg_maxX = std::max(sfg_ent[0], sfg_ex[0]);
    Float_t sfg_minZ = std::min(sfg_ent[2], sfg_ex[2]);
    Float_t sfg_maxZ = std::max(sfg_ent[2], sfg_ex[2]);

    // choose Y target = top surface Y. usually top is the larger Y value
    Float_t y_plane = std::max(sfg_ent[1], sfg_ex[1]);

    // make a thin axis-aligned box around the Y plane (0.1 mm thick here)
    Float_t eps = 0.1f; // thickness in mm; adjust if you want finer steps
    Float_t minBox[3] = { sfg_minX, y_plane - eps/2, sfg_minZ };
    Float_t maxBox[3] = { sfg_maxX, y_plane + eps/2,       sfg_maxZ };

    // Construct the small Y-plane box
    intersectionUtils::AnaDetector3DBox_AAB yPlaneBox(minBox, maxBox);

    // --- Now get the previous detector exit (we are inside the branch where idet>0) ---
    // IMPORTANT: the code that sets `det = track->DetCrossings[idet-1];` must happen
    // before we read prevExitPos.  (Your original code already does that; keep that.)

    if(track->nHATSegments>0 && box().TopHATSegments.size() > 0) {
      AnaHATParticle* that_seg = static_cast<AnaHATParticle*> (anaUtils::GetSegmentInDet(*track,SubDetId::kTopHAT));
      if(that_seg) {

        if (!box().MainTrack->GetIsFlipped()) {
          std::cout << "Flipping reco" << std::endl;
          float temp_pos[3] = { that_seg->PositionEnd[0], that_seg->PositionEnd[1], that_seg->PositionEnd[2] };
          float temp_dir[3] = { that_seg->DirectionEnd[0], that_seg->DirectionEnd[1], that_seg->DirectionEnd[2] };
          for (int i = 0; i < 3; ++i) {
            that_seg->PositionEnd[i] = that_seg->PositionStart[i];
            that_seg->PositionStart[i] = that_seg->PositionEnd[i];
            that_seg->DirectionEnd[i] = -that_seg->DirectionStart[i];
            that_seg->DirectionStart[i] = -temp_dir[i];
          }
        }

        // previous-detector exit position & momentum -> starting state
        Float_t prevExitPosArr[3] = { that_seg->PositionEnd[0], that_seg->PositionEnd[1], that_seg->PositionEnd[2] };
        Float_t prevExitMomArr[3] = { that_seg->DirectionStart[0], that_seg->DirectionStart[1], that_seg->DirectionStart[2] };

        // --- Build ParticleState safely ---
        si_syst::ParticleState state_in;
        state_in.Pos.SetXYZ(prevExitPosArr[0], prevExitPosArr[1], prevExitPosArr[2]);

        // Convert momentum vector to unit direction
        TVector3 dirVec(prevExitMomArr[0], prevExitMomArr[1], prevExitMomArr[2]);
        Float_t momentum_out = -999.; // initialize safely

        if (dirVec.Mag() > 1e-12) { // avoid zero-length vector
            state_in.Dir = dirVec.Unit();
            momentum_out = dirVec.Mag();
        } else {
            std::cerr << "### Warning: zero or tiny exit momentum, using default dir=0, momentum=-999 ###\n";
            state_in.Dir.SetXYZ(0., 0., 0.);
            momentum_out = -999.;
        }

        state_in.Momentum = momentum_out;

        // Mass lookup using PDG info safely
        Float_t mass = -999.;
        if (units::GetPDGBase()) {
            auto* pdg = units::GetPDGBase()->GetParticle(-13);
            if (pdg) mass = pdg->Mass() * units::GeV;
        }
        state_in.Mass = mass;

        // Charge from true particle
        state_in.Charge = track->Charge;

        // Momentum scalar: magnitude of exit momentum
        Float_t momentum_out2 = std::sqrt(prevExitMomArr[0]*prevExitMomArr[0]
                                        +prevExitMomArr[1]*prevExitMomArr[1]
                                        +prevExitMomArr[2]*prevExitMomArr[2]);
        state_in.Momentum = momentum_out2;

        // Charge & Mass from true particle
        state_in.Charge = track->Charge;
        // Use PDG mass if the utilities are available (units::GetPDGBase ...)
        state_in.Mass = units::GetPDGBase()->GetParticle(-13)->Mass() * units::GeV;

        // Decide propagation sense: if direction points toward target Y use kForward,
        // otherwise use kBackward so the stepper goes the other way.
        si_syst::SenseType sense = si_syst::kForward;
        Float_t dy = y_plane - state_in.Pos.Y();
        if (dy * state_in.Dir.Y() < 0) {
          // Dir.Y points away from target -> step backward
          sense = si_syst::kBackward;
        }

        // optionally print a debug line (remove for production)

        // Propagate to the small Y-plane box
        si_syst::ParticleState state_out;
        bool reached = propUtils::PropagateToBox(state_in, yPlaneBox, state_out, sense, 0.05 /*step mm*/, 100000);

        std::cout << "tHAT fin pos:" << "X " << prevExitPosArr[0] << " Y " << prevExitPosArr[1] << " Z " << prevExitPosArr[2] << std::endl;
        std::cout << "SFG init pos:" << "X " << sfg_inipos[0] << " Y " << sfg_inipos[1] << " Z " << sfg_inipos[2] << std::endl;
        std::cout << "projected SFG init pos:" << state_out.Pos << std::endl;

        if (reached) {
          Float_t pos[3] = { (Float_t)state_out.Pos.X(), (Float_t)state_out.Pos.Y(), (Float_t)state_out.Pos.Z() };
          Float_t dir[3] = { (Float_t)state_out.Dir.X(), (Float_t)state_out.Dir.Y(), (Float_t)state_out.Dir.Z() };
          std::cout << "Passed !" << std::endl;
          output().FillVectorVarFromArray(seletrk_propagated_that_sfg_pos, pos, 3);
          output().FillVectorVarFromArray(seletrk_propagated_that_sfg_dir, dir, 3);
        } else {
          Float_t posfail[3] = {-999., -999., -999.};
          Float_t dirfail[3] = {-999., -999., -999.};
          std::cout << "Out at reached?" << std::endl;
          output().FillVectorVarFromArray(seletrk_propagated_that_sfg_pos, posfail, 3);
          output().FillVectorVarFromArray(seletrk_propagated_that_sfg_dir, dirfail, 3);
        }
      } else {
        Float_t posfail[3] = {-999., -999., -999.};
        Float_t dirfail[3] = {-999., -999., -999.};
        std::cout << "Out at that_seg?" << std::endl;
        output().FillVectorVarFromArray(seletrk_propagated_that_sfg_pos, posfail, 3);
        output().FillVectorVarFromArray(seletrk_propagated_that_sfg_dir, dirfail, 3);
      }
    }




    // copy SFG entrance/exit (these are from the SFG crossing we just detected)
    float sfg_ent_bhat[3];
    float sfg_ex_bhat[3];
    for (int i=0; i<3; ++i) { sfg_ent_bhat[i] = sfg_inipos[i]; sfg_ex_bhat[i] = sfg_finpos[i]; }

    // compute SFG X/Z bounds (use min/max of entrance and exit to be safe)
    Float_t sfg_minX_bhat = std::min(sfg_ent_bhat[0], sfg_ex_bhat[0]);
    Float_t sfg_maxX_bhat = std::max(sfg_ent_bhat[0], sfg_ex_bhat[0]);
    Float_t sfg_minZ_bhat = std::min(sfg_ent_bhat[2], sfg_ex_bhat[2]);
    Float_t sfg_maxZ_bhat = std::max(sfg_ent_bhat[2], sfg_ex_bhat[2]);

    // choose Y target = bottom surface Y
    Float_t y_plane_bhat = std::min(sfg_ent_bhat[1], sfg_ex_bhat[1]);

    // make a thin axis-aligned box around the Y plane (0.1 mm thick here)
    Float_t eps_bhat = 0.1f; 
    Float_t minBox_bhat[3] = { sfg_minX_bhat, y_plane_bhat - eps_bhat/2, sfg_minZ_bhat };
    Float_t maxBox_bhat[3] = { sfg_maxX_bhat, y_plane_bhat + eps_bhat/2, sfg_maxZ_bhat };

    // Construct the small Y-plane box
    intersectionUtils::AnaDetector3DBox_AAB yPlaneBox_bhat(minBox_bhat, maxBox_bhat);
        
    if(track->nHATSegments>0 && box().BotHATSegments.size() > 0) {
      AnaHATParticle* bhat_seg = static_cast<AnaHATParticle*> (anaUtils::GetSegmentInDet(*track,SubDetId::kBottomHAT));
      if(bhat_seg) {

          if (bhat_seg->PositionEnd[1] > bhat_seg->PositionStart[1]) {
            float temp_pos[3] = { bhat_seg->PositionEnd[0], bhat_seg->PositionEnd[1], bhat_seg->PositionEnd[2] };
            float temp_dir[3] = { bhat_seg->DirectionEnd[0], bhat_seg->DirectionEnd[1], bhat_seg->DirectionEnd[2] };
            for (int i = 0; i < 3; ++i) {
              bhat_seg->PositionEnd[i] = bhat_seg->PositionStart[i];
              bhat_seg->PositionStart[i] = temp_pos[i];
              bhat_seg->DirectionEnd[i] = bhat_seg->DirectionStart[i];
              bhat_seg->DirectionStart[i] = temp_dir[i];
            }
          }

          // next-detector entrance position & momentum -> starting state
          Float_t nextEntrancePos_bhat[3] = { bhat_seg->PositionEnd[0], bhat_seg->PositionEnd[1], bhat_seg->PositionEnd[2] };
          Float_t nextEntranceMom_bhat[3] = { bhat_seg->DirectionStart[0], bhat_seg->DirectionStart[1], bhat_seg->DirectionStart[2] };

          // --- Build ParticleState safely ---
          si_syst::ParticleState state_in_bhat;
          state_in_bhat.Pos.SetXYZ(nextEntrancePos_bhat[0], nextEntrancePos_bhat[1], nextEntrancePos_bhat[2]);

          // Convert momentum vector to unit direction
          TVector3 dirVec_bhat(nextEntranceMom_bhat[0], nextEntranceMom_bhat[1], nextEntranceMom_bhat[2]);
          Float_t momentum_out_bhat = -999.; 

          if (dirVec_bhat.Mag() > 1e-12) { 
              state_in_bhat.Dir = dirVec_bhat.Unit();
              momentum_out_bhat = dirVec_bhat.Mag();
          } else {
              std::cerr << "### Warning: zero or tiny entrance momentum, using default dir=0, momentum=-999 ###\n";
              state_in_bhat.Dir.SetXYZ(0., 0., 0.);
              momentum_out_bhat = -999.;
          }

          state_in_bhat.Momentum = momentum_out_bhat;

          // Mass lookup using PDG info safely
          Float_t mass_bhat = -999.;
          if (units::GetPDGBase()) {
              auto* pdg = units::GetPDGBase()->GetParticle(-13);
              if (pdg) mass_bhat = pdg->Mass() * units::GeV;
          }
          state_in_bhat.Mass = mass_bhat;

          // Charge from true particle
          state_in_bhat.Charge = track->Charge;

          // Momentum scalar: magnitude of entrance momentum
          Float_t momentum_out2_bhat = std::sqrt(nextEntranceMom_bhat[0]*nextEntranceMom_bhat[0]
                                              + nextEntranceMom_bhat[1]*nextEntranceMom_bhat[1]
                                              + nextEntranceMom_bhat[2]*nextEntranceMom_bhat[2]);
          state_in_bhat.Momentum = momentum_out2_bhat;

          // Decide propagation sense
          si_syst::SenseType sense_bhat = si_syst::kForward;
          Float_t dy_bhat = y_plane_bhat - state_in_bhat.Pos.Y();
          if (dy_bhat * state_in_bhat.Dir.Y() < 0) sense_bhat = si_syst::kBackward;

          // Propagate to the small Y-plane box
          si_syst::ParticleState state_out_bhat;
          bool reached_bhat = propUtils::PropagateToBox(state_in_bhat, yPlaneBox_bhat, state_out_bhat, sense_bhat, 0.05, 100000);


          if (reached_bhat) {
              Float_t pos_bhat[3] = { (Float_t)state_out_bhat.Pos.X(), (Float_t)state_out_bhat.Pos.Y(), (Float_t)state_out_bhat.Pos.Z() };
              Float_t dir_bhat[3] = { (Float_t)state_out_bhat.Dir.X(), (Float_t)state_out_bhat.Dir.Y(), (Float_t)state_out_bhat.Dir.Z() };
              output().FillVectorVarFromArray(seletrk_propagated_bhat_sfg_pos, pos_bhat, 3);
              output().FillVectorVarFromArray(seletrk_propagated_bhat_sfg_dir, dir_bhat, 3);
          } else {
              Float_t posfail_bhat[3] = {-999., -999., -999.};
              Float_t dirfail_bhat[3] = {-999., -999., -999.};
              output().FillVectorVarFromArray(seletrk_propagated_bhat_sfg_pos, posfail_bhat, 3);
              output().FillVectorVarFromArray(seletrk_propagated_bhat_sfg_dir, dirfail_bhat, 3);
          }
        }
    }








    // Fill SFG hits and nodes and edep
    FillSFGHitsAndNodes(box().MainTrack);

    // Reco information for HATs
    if(track->nHATSegments>0 && box().TopHATSegments.size() > 0) {
      AnaHATParticle* that_seg = static_cast<AnaHATParticle*> (anaUtils::GetSegmentInDet(*track,SubDetId::kTopHAT));
      if(that_seg) {
        output().FillVar(seletrk_that_inip,(float)that_seg->Momentum);
        output().FillVar(seletrk_that_exip,(float)that_seg->MomentumEnd);
        output().FillVar(seletrk_that_nnode,(int)(that_seg->NClusters));
        output().FillVectorVarFromArray(seletrk_that_inipos,that_seg->PositionStart,3);
        output().FillVectorVarFromArray(seletrk_that_finpos,that_seg->PositionEnd,3);
        output().FillVectorVarFromArray(seletrk_that_inidir,that_seg->DirectionStart,3);
        output().FillVectorVarFromArray(seletrk_that_findir,that_seg->DirectionEnd,3);
        output().FillVar(seletrk_that_pullmu,(float)that_seg->Pullmu);
        output().FillVar(seletrk_that_pullp,(float)that_seg->Pullp);
        output().FillVar(seletrk_that_pullele,(float)that_seg->Pullele);
        output().FillVar(seletrk_that_pullpi,(float)that_seg->Pullpi);
      }
    }
    if(track->nHATSegments>0 && box().BotHATSegments.size() > 0) {
      AnaHATParticle* bhat_seg = static_cast<AnaHATParticle*> (anaUtils::GetSegmentInDet(*track,SubDetId::kBottomHAT));
      if(bhat_seg) {
        output().FillVar(seletrk_bhat_inip,(float)bhat_seg->Momentum);
        output().FillVar(seletrk_bhat_exip,(float)bhat_seg->MomentumEnd);
        output().FillVar(seletrk_bhat_nnode,(int)(bhat_seg->NClusters));
        output().FillVectorVarFromArray(seletrk_bhat_inipos,bhat_seg->PositionStart,3);
        output().FillVectorVarFromArray(seletrk_bhat_finpos,bhat_seg->PositionEnd,3);
        output().FillVectorVarFromArray(seletrk_bhat_inidir,bhat_seg->DirectionStart,3);
        output().FillVectorVarFromArray(seletrk_bhat_findir,bhat_seg->DirectionEnd,3);
        output().FillVar(seletrk_bhat_pullmu,(float)bhat_seg->Pullmu);
        output().FillVar(seletrk_bhat_pullp,(float)bhat_seg->Pullp);
        output().FillVar(seletrk_bhat_pullele,(float)bhat_seg->Pullele);
        output().FillVar(seletrk_bhat_pullpi,(float)bhat_seg->Pullpi);      }
   }

    // Reco information for TPC1
    if(track->nTPCSegments>0) {
      AnaTPCParticleB *tpc1_seg = static_cast<AnaTPCParticleB*>(anaUtils::GetSegmentInDet(*track,SubDetId::kTPC1));
      if (tpc1_seg) {
        output().FillVar(seletrk_tpc1_inip,(float)tpc1_seg->Momentum);
        output().FillVar(seletrk_tpc1_nnode,(int)(tpc1_seg->NNodes));
        output().FillVectorVarFromArray(seletrk_tpc1_inipos,tpc1_seg->PositionStart,3);
        output().FillVectorVarFromArray(seletrk_tpc1_finpos,tpc1_seg->PositionEnd,3);
      }
    }

  } // Selected candidate track

  // Reco information for the sfg from track sgements
  if(box().SFGtracks.size() > 0){

    // Initialize counters
    int n_sfgtpc_obj = 0;
    int n_sfghat_obj = 0;
    float edep_tot = 0;

    // Loop over SFG objects
    for(auto *track : box().SFGtracks){

      // Whether it has TPC or HAT segment
      if(track->nTPCSegments >= 1) n_sfgtpc_obj += 1;
      if(track->nHATSegments >= 1) n_sfghat_obj += 1;

      // Get SFG segment
      AnaSFGParticle *sfg_seg = static_cast<AnaSFGParticle*>(track->SFGSegments[0]);

      float sfg_tracklen = std::sqrt(std::pow(sfg_seg->PositionStart[0]-sfg_seg->PositionEnd[0],2)+std::pow(sfg_seg->PositionStart[1]-sfg_seg->PositionEnd[1],2)+std::pow(sfg_seg->PositionStart[2]-sfg_seg->PositionEnd[2],2));

      output().FillVectorVar(seletrk_sfglen,(float)sfg_tracklen);

      output().FillVectorVar(seletrk_sfgedep,(float)sfg_seg->EDeposit);

      output().IncrementCounter(seletrk_nsfgseg);

    } // End of track loop

    // Number of reconstructed SFG tracks with TPC or HAT
    output().FillVar(event_nsfgtpcobj,n_sfgtpc_obj);
    output().FillVar(event_nsfghatobj,n_sfghat_obj);

  }

}

//********************************************************************
void sfgCrossingControlSamples::FillSFGHitsAndNodes(AnaTrackB *track){
//********************************************************************

  if(track->nSFGSegments < 1) return;
  if(track->nSFGSegments > 1) std::cout << "Warning: more than 1 detector sfg segment found." << std::endl;

  // Get SFG segment
  AnaSFGParticle *sfg_seg = static_cast<AnaSFGParticle*>(track->SFGSegments[0]);

  // SFG segment length
  output().FillVar(seletrk_sfglen_from_nodes,UpgradeBaseReconUtils::EstimateSFGSegLenWithNodes(sfg_seg));

  // SFG segment edep
  output().FillVar(seletrk_sfgedep_sum,sfg_seg->EDeposit);


  // Fill SFG hit information
  if (SaveSFGHits) {
    for(auto *hit : sfg_seg->Hits){

      // Position
      output().FillMatrixVarFromArray(seletrk_sfghit_pos,hit->Position,3);

      // Charge
      output().FillVectorVar(seletrk_sfghit_charge,hit->Charge);

      // Update counter
      output().IncrementCounter(seletrk_nsfghit);

    } // End of SFG hit loop
  }

  // Fill SFG node information
  if (SaveSFGNodes) {
    if (sfg_seg) {
      // Get smoothed node energy vector
      std::vector<float> node_edepo_smooth_vec = UpgradeSFGdEdXUtils::SmoothNodeEnergy(sfg_seg);

      for(int i = 0; i < (int)sfg_seg->Nodes.size(); i++){

        AnaNode *node = sfg_seg->Nodes[i];

        if (!node) continue; 

        output().FillVectorVar(seletrk_sfgnode_edepo,node->EDeposit);

        // Position
        output().FillMatrixVarFromArray(seletrk_sfgnode_pos,node->Position,3);

        // Energy deposition
        output().FillVectorVar(seletrk_sfgnode_edepo,node->EDeposit);
        // Smoothed energy deposition
        output().FillVectorVar(seletrk_sfgnode_edepo_smooth,node_edepo_smooth_vec[i]);

        // Update counter
        output().IncrementCounter(seletrk_nsfgnode);

      } // End of SFG node loop
    }
  }
}

//********************************************************************
void sfgCrossingControlSamples::FillMicroTreeTrue(){
//********************************************************************

  // true particle associated w main track
  if (!box().MainTrack) return;
  AnaTrueParticle* track = dynamic_cast<AnaTrueParticle*>(box().MainTrack->GetTrueParticle());

  if (track) {

      // PDG
      output().FillVar(truetrk_pdg,(int)track->PDG);

      // Momentum
      output().FillVar(truetrk_inip,track->Momentum);

      // Direction
      output().FillVectorVarFromArray(truetrk_inidir,track->Direction,3);

      // Position
      output().FillVectorVarFromArray(truetrk_inipos,track->Position,3);
      output().FillVectorVarFromArray(truetrk_finpos,track->PositionEnd,3);

      // Contained in SFG?
      if(anaUtils::InDetVolume(SubDetId::kSFG,track->PositionEnd)){
        output().FillVar(truetrk_sfgstop,(int)1);
      }
      else output().FillVar(truetrk_sfgstop,(int)0);

      // Check which detectors were crossed
      int ndetcross = track->nDetCrossings;

       output().FillVar(truetrk_crossing_sum,(int)ndetcross);

      // count crossings of certain subdets
      int cross_that = 0;
      int cross_bhat = 0;
      int cross_tpc = 0;
      int cross_p0d = 0;
      int cross_tof = 0;
      int cross_sfg = 0;
      int cross_det1 = 0;
      int cross_det2 = 0;

      // Check which detectors were crossed
      for (int idet = 0; idet < ndetcross; idet++) {

         AnaDetCrossingB* det = track->DetCrossings[idet];
         if (!det) continue;
         //if (!(det->InActive)) continue;
         if (NumberOfSetBits(det->Detector-1)>28 || NumberOfSetBits(det->Detector-1)<0) continue;

         output().FillVectorVar(truetrk_crossing_all_detenums,(int) SubDetId::GetSubdetectorEnum(det->Detector));
         output().IncrementCounter(truetrk_ndetcross);

         float inipos[3];
         float finpos[3];
         float inidir[3];
         float findir[3];
         float len = 0;
         for (int i=0;i<3;i++) {
             inipos[i] = det->EntrancePosition[i];
             finpos[i] = det->ExitPosition[i];
             inidir[i] = det->EntranceMomentum[i];
             findir[i] = det->ExitMomentum[i];
             len += std::pow(det->ExitPosition[i]-det->EntrancePosition[i],2);
         }
         len = std::sqrt(len);
         float inip = std::sqrt(
                 std::pow(det->EntranceMomentum[0],2)
                 +std::pow(det->EntranceMomentum[1],2)
                 +std::pow(det->EntranceMomentum[2],2));
         float exip = std::sqrt(std::pow(det->ExitMomentum[0],2)
                 +std::pow(det->ExitMomentum[1],2)
                 +std::pow(det->ExitMomentum[2],2));
         if(SubDetId::GetDetectorUsed((unsigned long)det->Detector, SubDetId::kTopHAT) && len > 200) {
             cross_that++;
         }
         if(SubDetId::GetDetectorUsed((unsigned long)det->Detector, SubDetId::kBottomHAT) && len > 200) {
             cross_bhat++;
         }
         if(SubDetId::GetDetectorUsed((unsigned long)det->Detector, SubDetId::kTPC1) && len > 200) {
             cross_tpc++;
         }
         if(SubDetId::GetDetectorUsed((unsigned long)det->Detector, SubDetId::kP0D) && len > 200) {
             cross_p0d++;
         }
         if(SubDetId::GetDetectorUsed((unsigned long)det->Detector, SubDetId::kTOF)) {
             cross_tof++;
         }

         if(SubDetId::GetDetectorUsed((unsigned long)det->Detector, SubDetId::kSFG)) {
             output().FillVar(truetrk_crossing_sfg_inip, (float)inip);
             output().FillVar(truetrk_crossing_det1_exip, (float)exip);
             output().FillVar(truetrk_crossing_sfg_len,len);
             output().FillVectorVarFromArray(truetrk_crossing_sfg_inipos,inipos,3);
             output().FillVectorVarFromArray(truetrk_crossing_sfg_finpos,finpos,3);
             output().FillVectorVarFromArray(truetrk_crossing_sfg_inidir,inidir,3);
             output().FillVectorVarFromArray(truetrk_crossing_sfg_findir,findir,3);
             cross_sfg++;



             
             // copy SFG entrance/exit (these are from the SFG crossing we just detected)
            float sfg_ent[3];
            float sfg_ex[3];
            for (int i=0; i<3; ++i) { sfg_ent[i] = inipos[i]; sfg_ex[i] = finpos[i]; }

            // compute SFG X/Z bounds (use min/max of entrance and exit to be safe)
            Float_t sfg_minX = std::min(sfg_ent[0], sfg_ex[0]);
            Float_t sfg_maxX = std::max(sfg_ent[0], sfg_ex[0]);
            Float_t sfg_minZ = std::min(sfg_ent[2], sfg_ex[2]);
            Float_t sfg_maxZ = std::max(sfg_ent[2], sfg_ex[2]);

            // choose Y target = top surface Y. usually top is the larger Y value
            Float_t y_plane = std::max(sfg_ent[1], sfg_ex[1]);

            // make a thin axis-aligned box around the Y plane (0.1 mm thick here)
            Float_t eps = 0.1f; // thickness in mm; adjust if you want finer steps
            Float_t minBox[3] = { sfg_minX, y_plane - eps/2, sfg_minZ };
            Float_t maxBox[3] = { sfg_maxX, y_plane + eps/2,       sfg_maxZ };

            // Construct the small Y-plane box
            intersectionUtils::AnaDetector3DBox_AAB yPlaneBox(minBox, maxBox);

            // --- Now get the previous detector exit (we are inside the branch where idet>0) ---
            // IMPORTANT: the code that sets `det = track->DetCrossings[idet-1];` must happen
            // before we read prevExitPos.  (Your original code already does that; keep that.)
            AnaDetCrossingB* prevDet = track->DetCrossings[idet-1];
            if (!prevDet || (uintptr_t(prevDet) < 0x1000)) {
                // invalid pointer, skip propagation safely
                std::cerr << "Warning: prevDet invalid, skipping propagation for this event\n";
                Float_t posfail[3] = {-999.,-999.,-999.};
                Float_t dirfail[3] = {-999.,-999.,-999.};
                output().FillVectorVarFromArray(truetrk_propagated_det1_sfg_pos, posfail, 3);
                output().FillVectorVarFromArray(truetrk_propagated_det1_sfg_dir, dirfail, 3);
            } else {

              // previous-detector exit position & momentum -> starting state
              Float_t prevExitPosArr[3] = { prevDet->ExitPosition[0], prevDet->ExitPosition[1], prevDet->ExitPosition[2] };
              Float_t prevExitMomArr[3] = { prevDet->ExitMomentum[0], prevDet->ExitMomentum[1], prevDet->ExitMomentum[2] };

              // --- Build ParticleState safely ---
              si_syst::ParticleState state_in;
              state_in.Pos.SetXYZ(prevExitPosArr[0], prevExitPosArr[1], prevExitPosArr[2]);

              // Convert momentum vector to unit direction
              TVector3 dirVec(prevExitMomArr[0], prevExitMomArr[1], prevExitMomArr[2]);
              Float_t momentum_out = -999.; // initialize safely

              if (dirVec.Mag() > 1e-12) { // avoid zero-length vector
                  state_in.Dir = dirVec.Unit();
                  momentum_out = dirVec.Mag();
              } else {
                  std::cerr << "### Warning: zero or tiny exit momentum, using default dir=0, momentum=-999 ###\n";
                  state_in.Dir.SetXYZ(0., 0., 0.);
                  momentum_out = -999.;
              }

              state_in.Momentum = momentum_out;

              // Mass lookup using PDG info safely
              Float_t mass = -999.;
              if (units::GetPDGBase()) {
                  auto* pdg = units::GetPDGBase()->GetParticle(track->PDG);
                  if (pdg) mass = pdg->Mass() * units::GeV;
              }
              state_in.Mass = mass;

              // Charge from true particle
              state_in.Charge = track->Charge;

              // Momentum scalar: magnitude of exit momentum
              Float_t momentum_out2 = std::sqrt(prevExitMomArr[0]*prevExitMomArr[0]
                                              +prevExitMomArr[1]*prevExitMomArr[1]
                                              +prevExitMomArr[2]*prevExitMomArr[2]);
              state_in.Momentum = momentum_out2;

              // Charge & Mass from true particle
              state_in.Charge = track->Charge;
              // Use PDG mass if the utilities are available (units::GetPDGBase ...)
              state_in.Mass = units::GetPDGBase()->GetParticle(track->PDG)->Mass() * units::GeV;

              // Decide propagation sense: if direction points toward target Y use kForward,
              // otherwise use kBackward so the stepper goes the other way.
              si_syst::SenseType sense = si_syst::kForward;
              Float_t dy = y_plane - state_in.Pos.Y();
              if (dy * state_in.Dir.Y() < 0) {
                // Dir.Y points away from target -> step backward
                sense = si_syst::kBackward;
              }

              // optionally print a debug line (remove for production)

              // Propagate to the small Y-plane box
              si_syst::ParticleState state_out;
              bool reached = propUtils::PropagateToBox(state_in, yPlaneBox, state_out, sense, 0.05 /*step mm*/, 100000);

              if (reached) {
                Float_t pos[3] = { (Float_t)state_out.Pos.X(), (Float_t)state_out.Pos.Y(), (Float_t)state_out.Pos.Z() };
                Float_t dir[3] = { (Float_t)state_out.Dir.X(), (Float_t)state_out.Dir.Y(), (Float_t)state_out.Dir.Z() };
                output().FillVectorVarFromArray(truetrk_propagated_det1_sfg_pos, pos, 3);
                output().FillVectorVarFromArray(truetrk_propagated_det1_sfg_dir, dir, 3);
              } else {
                Float_t posfail[3] = {-999., -999., -999.};
                Float_t dirfail[3] = {-999., -999., -999.};
                output().FillVectorVarFromArray(truetrk_propagated_det1_sfg_pos, posfail, 3);
                output().FillVectorVarFromArray(truetrk_propagated_det1_sfg_dir, dirfail, 3);
              }
            }




            // copy SFG entrance/exit (these are from the SFG crossing we just detected)
            float sfg_ent_bhat[3];
            float sfg_ex_bhat[3];
            for (int i=0; i<3; ++i) { sfg_ent_bhat[i] = inipos[i]; sfg_ex_bhat[i] = finpos[i]; }

            // compute SFG X/Z bounds (use min/max of entrance and exit to be safe)
            Float_t sfg_minX_bhat = std::min(sfg_ent_bhat[0], sfg_ex_bhat[0]);
            Float_t sfg_maxX_bhat = std::max(sfg_ent_bhat[0], sfg_ex_bhat[0]);
            Float_t sfg_minZ_bhat = std::min(sfg_ent_bhat[2], sfg_ex_bhat[2]);
            Float_t sfg_maxZ_bhat = std::max(sfg_ent_bhat[2], sfg_ex_bhat[2]);

            // choose Y target = bottom surface Y
            Float_t y_plane_bhat = std::min(sfg_ent_bhat[1], sfg_ex_bhat[1]);

            // make a thin axis-aligned box around the Y plane (0.1 mm thick here)
            Float_t eps_bhat = 0.1f; 
            Float_t minBox_bhat[3] = { sfg_minX_bhat, y_plane_bhat - eps_bhat/2, sfg_minZ_bhat };
            Float_t maxBox_bhat[3] = { sfg_maxX_bhat, y_plane_bhat + eps_bhat/2, sfg_maxZ_bhat };

            // Construct the small Y-plane box
            intersectionUtils::AnaDetector3DBox_AAB yPlaneBox_bhat(minBox_bhat, maxBox_bhat);

            // --- Now get the next detector entrance (we are inside the branch where idet>0) ---
            
            if (idet + 1 >= track->nDetCrossings) {
              std::cerr << "Warning: bHAT isn't crossed, skipping propagation for this event\n";
              Float_t posfail_bhat[3] = {-999.,-999.,-999.};
              Float_t dirfail_bhat[3] = {-999.,-999.,-999.};
              output().FillVectorVarFromArray(truetrk_propagated_det2_sfg_pos, posfail_bhat, 3);
              output().FillVectorVarFromArray(truetrk_propagated_det2_sfg_dir, dirfail_bhat, 3);
            } else {


              AnaDetCrossingB* nextDet_bhat = track->DetCrossings[idet+1];


              bool valid = true;
              const float invalidVal = -999.f;
              for (int i = 0; i < 3; ++i) {
                  if (nextDet_bhat->EntrancePosition[i] == invalidVal ||
                      nextDet_bhat->EntranceMomentum[i] == invalidVal) {
                      valid = false;
                      break;
                  }
              }

              if (!nextDet_bhat || (uintptr_t(nextDet_bhat) < 0x1000) || !valid) {
                  // invalid pointer, skip propagation safely
                  std::cerr << "Warning: nextDet_bhat invalid, skipping propagation for this event\n";
                  Float_t posfail_bhat[3] = {-999.,-999.,-999.};
                  Float_t dirfail_bhat[3] = {-999.,-999.,-999.};
                  output().FillVectorVarFromArray(truetrk_propagated_det2_sfg_pos, posfail_bhat, 3);
                  output().FillVectorVarFromArray(truetrk_propagated_det2_sfg_dir, dirfail_bhat, 3);
              } else {

                  // next-detector entrance position & momentum -> starting state
                  Float_t nextEntrancePos_bhat[3] = { nextDet_bhat->EntrancePosition[0], nextDet_bhat->EntrancePosition[1], nextDet_bhat->EntrancePosition[2] };
                  Float_t nextEntranceMom_bhat[3] = { nextDet_bhat->EntranceMomentum[0], nextDet_bhat->EntranceMomentum[1], nextDet_bhat->EntranceMomentum[2] };

                  // --- Build ParticleState safely ---
                  si_syst::ParticleState state_in_bhat;
                  state_in_bhat.Pos.SetXYZ(nextEntrancePos_bhat[0], nextEntrancePos_bhat[1], nextEntrancePos_bhat[2]);

                  // Convert momentum vector to unit direction
                  TVector3 dirVec_bhat(nextEntranceMom_bhat[0], nextEntranceMom_bhat[1], nextEntranceMom_bhat[2]);
                  Float_t momentum_out_bhat = -999.; 

                  if (dirVec_bhat.Mag() > 1e-12) { 
                      state_in_bhat.Dir = dirVec_bhat.Unit();
                      momentum_out_bhat = dirVec_bhat.Mag();
                  } else {
                      std::cerr << "### Warning: zero or tiny entrance momentum, using default dir=0, momentum=-999 ###\n";
                      state_in_bhat.Dir.SetXYZ(0., 0., 0.);
                      momentum_out_bhat = -999.;
                  }

                  state_in_bhat.Momentum = momentum_out_bhat;


                  // Mass lookup using PDG info safely
                  Float_t mass_bhat = -999.;
                  if (units::GetPDGBase()) {
                      auto* pdg = units::GetPDGBase()->GetParticle(track->PDG);
                      if (pdg) mass_bhat = pdg->Mass() * units::GeV;
                  }
                  state_in_bhat.Mass = mass_bhat;

                  // Charge from true particle
                  state_in_bhat.Charge = track->Charge;

                  // Momentum scalar: magnitude of entrance momentum
                  Float_t momentum_out2_bhat = std::sqrt(nextEntranceMom_bhat[0]*nextEntranceMom_bhat[0]
                                                      + nextEntranceMom_bhat[1]*nextEntranceMom_bhat[1]
                                                      + nextEntranceMom_bhat[2]*nextEntranceMom_bhat[2]);
                  state_in_bhat.Momentum = momentum_out2_bhat;

                  // Decide propagation sense
                  si_syst::SenseType sense_bhat = si_syst::kForward;
                  Float_t dy_bhat = y_plane_bhat - state_in_bhat.Pos.Y();
                  if (dy_bhat * state_in_bhat.Dir.Y() < 0) sense_bhat = si_syst::kBackward;

                  // Propagate to the small Y-plane box
                  si_syst::ParticleState state_out_bhat;
                  bool reached_bhat = propUtils::PropagateToBox(state_in_bhat, yPlaneBox_bhat, state_out_bhat, sense_bhat, 0.05, 100000);


                  if (reached_bhat) {
                      Float_t pos_bhat[3] = { (Float_t)state_out_bhat.Pos.X(), (Float_t)state_out_bhat.Pos.Y(), (Float_t)state_out_bhat.Pos.Z() };
                      Float_t dir_bhat[3] = { (Float_t)state_out_bhat.Dir.X(), (Float_t)state_out_bhat.Dir.Y(), (Float_t)state_out_bhat.Dir.Z() };
                      output().FillVectorVarFromArray(truetrk_propagated_det2_sfg_pos, pos_bhat, 3);
                      output().FillVectorVarFromArray(truetrk_propagated_det2_sfg_dir, dir_bhat, 3);
                  } else {
                      Float_t posfail_bhat[3] = {-999., -999., -999.};
                      Float_t dirfail_bhat[3] = {-999., -999., -999.};
                      output().FillVectorVarFromArray(truetrk_propagated_det2_sfg_pos, posfail_bhat, 3);
                      output().FillVectorVarFromArray(truetrk_propagated_det2_sfg_dir, dirfail_bhat, 3);
                  }
                }
            }





             if(idet>0) {
                 // get previous detector crossing (the one before sfgd)
                 det = track->DetCrossings[idet-1];
                 if (!det) continue;
                 if (NumberOfSetBits(det->Detector-1)>28 || NumberOfSetBits(det->Detector-1)<0) continue;
                 inip = std::sqrt(
                         std::pow(det->EntranceMomentum[0],2)
                         +std::pow(det->EntranceMomentum[1],2)
                         +std::pow(det->EntranceMomentum[2],2));
                 exip = std::sqrt(std::pow(det->ExitMomentum[0],2)
                         +std::pow(det->ExitMomentum[1],2)
                         +std::pow(det->ExitMomentum[2],2));
                 output().FillVar(truetrk_crossing_det1_inip, (float)inip);
                 output().FillVar(truetrk_crossing_det1_exip, (float)exip);

                 len = 0;
                 for (int i=0;i<3;i++) {
                     inipos[i] = det->EntrancePosition[i];
                     finpos[i] = det->ExitPosition[i];
                     len += std::pow(det->ExitPosition[i]-det->EntrancePosition[i],2);
                 }
                 len = std::sqrt(len);
                 output().FillVar(truetrk_crossing_det1_len,len);
                 output().FillVar(truetrk_crossing_det1_detenum,(int) SubDetId::GetSubdetectorEnum(det->Detector));
                 output().FillVectorVarFromArray(truetrk_crossing_det1_inipos,inipos,3);
                 output().FillVectorVarFromArray(truetrk_crossing_det1_finpos,finpos,3);
                 output().FillVectorVarFromArray(truetrk_det1_inidir,det->EntranceMomentum,3);
                 output().FillVectorVarFromArray(truetrk_det1_findir,det->ExitMomentum,3);
                 cross_det1++;
             }



             if(idet<ndetcross-1) {
                 // get next detector crossing (the one after sfgd)
                 det = track->DetCrossings[idet+1];
                 if (!det) continue;
                 if (NumberOfSetBits(det->Detector-1)>28 || NumberOfSetBits(det->Detector-1)<0) continue;
                 inip = std::sqrt(
                         std::pow(det->EntranceMomentum[0],2)
                         +std::pow(det->EntranceMomentum[1],2)
                         +std::pow(det->EntranceMomentum[2],2));
                 exip = std::sqrt(
                         std::pow(det->ExitMomentum[0],2)
                         +std::pow(det->ExitMomentum[1],2)
                         +std::pow(det->ExitMomentum[2],2));
                 output().FillVar(truetrk_crossing_det2_inip, (float)inip);
                 output().FillVar(truetrk_crossing_det2_exip, (float)exip);
                 len = 0;
                 for (int i=0;i<3;i++) {
                     inipos[i] = det->EntrancePosition[i];
                     finpos[i] = det->ExitPosition[i];
                     len += std::pow(det->ExitPosition[i]-det->EntrancePosition[i],2);
                 }

                 len = std::sqrt(len);
                 output().FillVar(truetrk_crossing_det2_len,len);
                 output().FillVar(truetrk_crossing_det2_detenum,(int)SubDetId::GetSubdetectorEnum(det->Detector));
                 output().FillVectorVarFromArray(truetrk_crossing_det2_inipos,inipos,3);
                 output().FillVectorVarFromArray(truetrk_crossing_det2_finpos,finpos,3);
                 output().FillVectorVarFromArray(truetrk_det2_inidir,det->EntranceMomentum,3);
                 output().FillVectorVarFromArray(truetrk_det2_findir,det->ExitMomentum,3);

                 cross_det2++;
             }
         }

      }

      output().FillVar(truetrk_crossing_det1,(int)cross_det1);
      output().FillVar(truetrk_crossing_det2,(int)cross_det2);
      output().FillVar(truetrk_crossing_sfg,(int)cross_sfg);
      output().FillVar(truetrk_crossing_that,(int)cross_that);
      output().FillVar(truetrk_crossing_bhat,(int)cross_bhat);
      output().FillVar(truetrk_crossing_tpc,(int)cross_tpc);
      output().FillVar(truetrk_crossing_tof,(int)cross_tof);
      output().FillVar(truetrk_crossing_p0d,(int)cross_p0d);

  }

}

//********************************************************************
void sfgCrossingControlSamples::FillToyVarsInMicroTrees(bool addBase){
//********************************************************************

  // FOR NOW DO NOTHING

}

//********************************************************************
bool sfgCrossingControlSamples::CheckFillTruthTree(const AnaTrueVertex& vtx){
//********************************************************************

  return true;

}

//********************************************************************
void sfgCrossingControlSamples::FillTruthTree(const AnaTrueVertex& vtx){
//********************************************************************

  // Basic information by default
  baseUpgradeAnalysis::FillTruthTreeBase(vtx,SubDetId::kSFG,false);

  if(vtx.nTrueParticles > 0) {

      output().FillVar(true_ntracks,(int)vtx.nTrueParticles);

      // Fill variables for the primary muon := highest momentum muon
      float pmax = 0;
      AnaTrueParticle* track; 

      for(int i = 0; i<vtx.nTrueParticles; i++){

        AnaTrueParticle *thistrack = static_cast<AnaTrueParticle*>(vtx.TrueParticles[i]);
        if (thistrack->ParentID == 0 && thistrack->PDG == 13) {
            track = thistrack;
            pmax = thistrack->Momentum;
        }
      }

      if (!track or pmax <= 0) return;
      
      // PDG
      output().FillVar(truetrk_pdg,(int)track->PDG);

      // Momentum
      output().FillVar(truetrk_inip,(float)track->Momentum);
      output().FillVectorVarFromArray(truetrk_inidir,track->Direction,3);

      if(anaUtils::InDetVolume(SubDetId::kSFG,track->PositionEnd)){
        output().FillVar(truetrk_sfgstop,(int)1);
      }
      else output().FillVar(truetrk_sfgstop,(int)0);

      // Subdetectors
      int ndetcross = track->nDetCrossings;
      output().FillVar(truetrk_crossing_sum,(int)ndetcross);

      int cross_sfg = 0;
      int cross_that = 0;
      int cross_bhat = 0;
      int cross_tpc = 0;
      int cross_tof = 0;
      int cross_p0d = 0;
      int cross_det1 = 0;
      int cross_det2 = 0;

      for (int idet = 0; idet < ndetcross; idet++) {

         AnaDetCrossingB* det = track->DetCrossings[idet];

         if (!det) continue;
         // only allow det enums that correspond to single subdet
         if (NumberOfSetBits(det->Detector-1)>28 || NumberOfSetBits(det->Detector-1)<0) continue;
         //if (!(det->InActive)) continue;

         output().FillVectorVar(truetrk_crossing_all_detenums,(int) SubDetId::GetSubdetectorEnum(det->Detector));
         output().IncrementCounter(truetrk_ndetcross);

         float len = std::sqrt(std::pow(det->EntrancePosition[0]-det->ExitPosition[0],2)+std::pow(det->EntrancePosition[1]-det->ExitPosition[1],2)+std::pow(det->EntrancePosition[2]-det->ExitPosition[2],2));
         float inip = std::sqrt(std::pow(det->EntranceMomentum[0],2)+std::pow(det->EntranceMomentum[1],2)+std::pow(det->EntranceMomentum[2],2));
         float exip = std::sqrt(std::pow(det->ExitMomentum[0],2)+std::pow(det->ExitMomentum[1],2)+std::pow(det->ExitMomentum[2],2));

         if(SubDetId::GetDetectorUsed((unsigned long)det->Detector, SubDetId::kTopHAT) && len > 200) {
            cross_that++;
         }
         if(SubDetId::GetDetectorUsed((unsigned long)det->Detector, SubDetId::kBottomHAT) && len > 200) {
             cross_bhat++;
         }
         if(SubDetId::GetDetectorUsed((unsigned long)det->Detector, SubDetId::kTPC1) && len > 200) {
             cross_tpc++;
         }
         if(SubDetId::GetDetectorUsed((unsigned long)det->Detector, SubDetId::kP0D) && len > 200) {
            cross_p0d++;
         }

         if(SubDetId::GetDetectorUsed((unsigned long)det->Detector, SubDetId::kTOF)) {
            cross_tof++;
         }
        //std::cout << "crossing subdet " << SubDetId::GetString(SubDetId::GetSubdetectorEnum(det->Detector)) << " with number of bits set to " << NumberOfSetBits(det->Detector-1) <<  std::endl;
         
         if(SubDetId::GetDetectorUsed((unsigned long)det->Detector, SubDetId::kSFG)) {
             output().FillVar(truetrk_crossing_sfg_len, (float)len);
             output().FillVar(truetrk_crossing_sfg_inip, (float)inip);
             output().FillVar(truetrk_crossing_sfg_exip, (float)exip);
             cross_sfg++;
             
             if (idet>0) {
                 det = track->DetCrossings[idet-1];
                 if (!det) continue;
                 if (NumberOfSetBits(det->Detector-1)>28 || NumberOfSetBits(det->Detector-1)<0) continue;
                 len = std::sqrt(std::pow(det->EntrancePosition[0]-det->ExitPosition[0],2)+std::pow(det->EntrancePosition[1]-det->ExitPosition[1],2)+std::pow(det->EntrancePosition[2]-det->ExitPosition[2],2));
                 inip = std::sqrt(std::pow(det->EntranceMomentum[0],2)+std::pow(det->EntranceMomentum[1],2)+std::pow(det->EntranceMomentum[2],2));
                 exip = std::sqrt(std::pow(det->ExitMomentum[0],2)+std::pow(det->ExitMomentum[1],2)+std::pow(det->ExitMomentum[2],2));
                 output().FillVar(truetrk_crossing_det1_len, (float)len);
                 output().FillVar(truetrk_crossing_det1_detenum, (int)SubDetId::GetSubdetectorEnum(det->Detector));
                 output().FillVar(truetrk_crossing_det1_inip, (float)inip);
                 output().FillVar(truetrk_crossing_det1_exip, (float)exip);
                 cross_det1++;
             }
             if (idet<ndetcross-1) {
                 det = track->DetCrossings[idet+1];
                 if (!det) continue;
                 if (NumberOfSetBits(det->Detector-1)>28 || NumberOfSetBits(det->Detector-1)<0) continue;
                 len = std::sqrt(std::pow(det->EntrancePosition[0]-det->ExitPosition[0],2)+std::pow(det->EntrancePosition[1]-det->ExitPosition[1],2)+std::pow(det->EntrancePosition[2]-det->ExitPosition[2],2));
                 inip = std::sqrt(std::pow(det->EntranceMomentum[0],2)+std::pow(det->EntranceMomentum[1],2)+std::pow(det->EntranceMomentum[2],2));
                 exip = std::sqrt(std::pow(det->ExitMomentum[0],2)+std::pow(det->ExitMomentum[1],2)+std::pow(det->ExitMomentum[2],2));
                 output().FillVar(truetrk_crossing_det2_len, (float)len);
                 output().FillVar(truetrk_crossing_det2_detenum, (int)SubDetId::GetSubdetectorEnum(det->Detector));
                 //std::cout << SubDetId::GetSubdetectorEnum(det->Detector) << " " << det->EntrancePosition[0] << " " << det->EntrancePosition[1] << " " << det->EntrancePosition[2] << std::endl;
                 //std::cout << SubDetId::GetSubdetectorEnum(det->Detector) << " " << det->Detector << " " << NumberOfSetBits(det->Detector)<< std::endl;
                 output().FillVar(truetrk_crossing_det2_inip, (float)inip);
                 output().FillVar(truetrk_crossing_det2_exip, (float)exip);
                 cross_det2++;
             }

         }
          
      }

      output().FillVar(truetrk_crossing_det1,(int)cross_det1);
      output().FillVar(truetrk_crossing_det2,(int)cross_det2);
      output().FillVar(truetrk_crossing_sfg,(int)cross_sfg);
      output().FillVar(truetrk_crossing_that,(int)cross_that);
      output().FillVar(truetrk_crossing_bhat,(int)cross_bhat);
      output().FillVar(truetrk_crossing_tpc,(int)cross_tpc);
      output().FillVar(truetrk_crossing_tof,(int)cross_tof);
      output().FillVar(truetrk_crossing_p0d,(int)cross_p0d);

   }

}

