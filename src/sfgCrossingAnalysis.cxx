#include "sfgCrossingAnalysis.hxx"
#include "IntersectionUtils.hxx"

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

inline void Swap_along_y(float* inipos, float* finpos,
                         float* inidir, float* findir,
                         float* inip, float* exip) {
    // Swap positions if both exist
    if (inipos && finpos) {
        if (inipos[1] < finpos[1]) {
            for (int i = 0; i < 3; ++i) {
                std::swap(inipos[i], finpos[i]);
                inidir[i] = inidir[i]*-1;
                findir[i] = findir[i]*-1;
            }
        }
    }

    // Swap scalars if both exist
    if (inip && exip) {
        if (!inipos || inipos[1] < finpos[1]) { // match the same condition
            std::swap(*inip, *exip);
        }
    }
}


template<typename Segment>
inline void SwapSegmentAlongY(Segment* seg) {
    if(!seg) return;

    float* inipos = seg->PositionStart;
    float* finpos = seg->PositionEnd;
    float* inidir = seg->DirectionStart; // arrays are never null
    float* findir = seg->DirectionEnd;

    float* inip = nullptr;
    float* exip = nullptr;

    // Only TPC & HAT segments have Momentum
    if(auto* tpcSeg = dynamic_cast<AnaTPCParticleB*>(seg)) {
        inip = &(tpcSeg->Momentum);
        exip = &(tpcSeg->MomentumEnd);
    }

    if(auto* hatSeg = dynamic_cast<AnaHATParticleB*>(seg)) {
        inip = &(hatSeg->Momentum);
        exip = &(hatSeg->MomentumEnd);
    }

    Swap_along_y(inipos, finpos, inidir, findir, inip, exip);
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
  AddVar4VF(output(),truetrk_inipos,"truetrk_inipos");
  AddVar3VF(output(),truetrk_inidir,"truetrk_inidir");
  AddVar4VF(output(),truetrk_finpos,"truetrk_finpos");
  AddVarF(output(),truetrk_hatp,"truetrk_hatp");
  AddVarF(output(),truetrk_sfgp,"truetrk_sfgp");

  AddVar4VF(output(),truetrk_sfg_inipos,"truetrk_sfg_inipos");
  AddVar4VF(output(),truetrk_sfg_finpos,"truetrk_sfg_finpos");
  AddVarI(output(),truetrk_sfgstop,"truetrk_sfgstop");

  //AddVarI(output(),truetrk_ndetcross,"truetrk_ndetcross");
  //AddVarI(output(),truetrk_ntof,"truetrk_ntof");
  AddVarVI(output(),truetrk_crossing_all_detenums,"truetrk_crossing_all_detenums",truetrk_ndetcross);
  //AddVarVI(output(),truetrk_crossing_all_tofenums,"truetrk_crossing_all_tofenums",truetrk_ntof);
  AddVarI(output(),truetrk_crossing_sum,"truetrk_crossing_sum");
  AddVarI(output(),truetrk_crossing_det1,"truetrk_crossing_det1");
  AddVarF(output(),truetrk_crossing_det1_inip,"truetrk_crossing_det1_inip");
  AddVarF(output(),truetrk_crossing_det1_exip,"truetrk_crossing_det1_exip");
  AddVar4VF(output(),truetrk_crossing_det1_inipos,"truetrk_crossing_det1_inipos")
  AddVar4VF(output(),truetrk_crossing_det1_finpos,"truetrk_crossing_det1_finpos")
  AddVarF(output(),truetrk_crossing_det1_len,"truetrk_crossing_det1_len");
  AddVarI(output(),truetrk_crossing_det1_detenum,"truetrk_crossing_det1_detenum");


  AddVarF(output(),truetrk_crossing_that_inip,"truetrk_crossing_that_inip");
  AddVarF(output(),truetrk_crossing_that_exip,"truetrk_crossing_that_exip");
  AddVar4VF(output(),truetrk_crossing_that_inipos,"truetrk_crossing_that_inipos")
  AddVar4VF(output(),truetrk_crossing_that_finpos,"truetrk_crossing_that_finpos")
  AddVar3VF(output(),truetrk_crossing_that_inidir,"truetrk_crossing_that_inidir")
  AddVar3VF(output(),truetrk_crossing_that_findir,"truetrk_crossing_that_findir")

  AddVarF(output(),truetrk_crossing_bhat_inip,"truetrk_crossing_bhat_inip");
  AddVarF(output(),truetrk_crossing_bhat_exip,"truetrk_crossing_bhat_exip");
  AddVar4VF(output(),truetrk_crossing_bhat_inipos,"truetrk_crossing_bhat_inipos")
  AddVar4VF(output(),truetrk_crossing_bhat_finpos,"truetrk_crossing_bhat_finpos")
  AddVar3VF(output(),truetrk_crossing_bhat_inidir,"truetrk_crossing_bhat_inidir")
  AddVar3VF(output(),truetrk_crossing_bhat_findir,"truetrk_crossing_bhat_findir")

  AddVarI(output(),truetrk_crossing_det2,"truetrk_crossing_det2");
  AddVarF(output(),truetrk_crossing_det2_inip,"truetrk_crossing_det2_inip");
  AddVarF(output(),truetrk_crossing_det2_exip,"truetrk_crossing_det2_exip");
  AddVar4VF(output(),truetrk_crossing_det2_inipos,"truetrk_crossing_det2_inipos")
  AddVar4VF(output(),truetrk_crossing_det2_finpos,"truetrk_crossing_det2_finpos")
  AddVarF(output(),truetrk_crossing_det2_len,"truetrk_crossing_det2_len");
  AddVarI(output(),truetrk_crossing_det2_detenum,"truetrk_crossing_det2_detenum");

  AddVar4VF(output(),truetrk_crossing_proj_bhatthat_inipos,"truetrk_crossing_proj_bhatthat_inipos");
  AddVar4VF(output(),truetrk_crossing_proj_bhatthat_finpos,"truetrk_crossing_proj_bhatthat_finpos");
  AddVar4VF(output(),truetrk_crossing_proj_bhatthat_pos,"truetrk_crossing_proj_bhatthat_pos")
  AddVar3VF(output(),truetrk_crossing_proj_bhatthat_dir,"truetrk_crossing_proj_bhatthat_dir")
  AddVar4VF(output(),truetrk_crossing_proj_thatbhat_inipos,"truetrk_crossing_proj_thatbhat_inipos");
  AddVar4VF(output(),truetrk_crossing_proj_thatbhat_finpos,"truetrk_crossing_proj_thatbhat_finpos");
  AddVar4VF(output(),truetrk_crossing_proj_thatbhat_pos,"truetrk_crossing_proj_thatbhat_pos")
  AddVar3VF(output(),truetrk_crossing_proj_thatbhat_dir,"truetrk_crossing_proj_thatbhat_dir")
  

  AddVarI(output(),truetrk_crossing_sfg,"truetrk_crossing_sfg");
  AddVarI(output(),truetrk_crossing_that,"truetrk_crossing_that");
  AddVarI(output(),truetrk_crossing_bhat,"truetrk_crossing_bhat");
  AddVarI(output(),truetrk_crossing_tpc,"truetrk_crossing_tpc");
  AddVarI(output(),truetrk_crossing_p0d,"truetrk_crossing_p0d");
  AddVarI(output(),truetrk_crossing_tof,"truetrk_crossing_tof");

  AddVarF(output(),truetrk_crossing_sfg_inip,"truetrk_crossing_sfg_inip");
  AddVarF(output(),truetrk_crossing_sfg_exip,"truetrk_crossing_sfg_exip");
  AddVar4VF(output(),truetrk_crossing_sfg_inipos,"truetrk_crossing_sfg_inipos")
  AddVar4VF(output(),truetrk_crossing_sfg_finpos,"truetrk_crossing_sfg_finpos")
  AddVar3VF(output(),truetrk_crossing_sfg_inidir,"truetrk_crossing_sfg_inidir");
  AddVar3VF(output(),truetrk_crossing_sfg_findir,"truetrk_crossing_sfg_findir");
  AddVarF(output(),truetrk_crossing_sfg_len,"truetrk_crossing_sfg_len");

  // (Recon information -- event)
  AddVarVF(output(),event_sfgobj_time,"event_sfgobj_time",event_nsfgobj);
  AddVarI(output(),event_nsfgtpcobj,"event_nsfgtpcobj");
  AddVarI(output(),event_nsfghatobj,"event_nsfghatobj");

  // (Recon information -- main track)
  // TODO clear out what is not used
  AddVar4VF(output(),seletrk_inipos,"seletrk_inipos");
  AddVarF(output(),seletrk_inip,"seletrk_inip");
  AddVar3VF(output(),seletrk_inidir,"seletrk_inidir");
  AddVar4VF(output(),seletrk_finpos,"seletrk_finpos");
  AddVarF(output(),seletrk_vertangle,"seletrk_vertangle");

  AddVarF(output(),seletrk_that_ymin,"seletrk_that_ymin");
  AddVarF(output(),seletrk_bhat_ymax,"seletrk_bhat_ymax");
  AddVar4VF(output(),seletrk_hat_llh,"seletrk_hat_llh");

  AddVar4VF(output(),seletrk_sfg_inipos,"seletrk_sfg_inipos");
  AddVar4VF(output(),seletrk_sfg_finpos,"seletrk_sfg_finpos");
  AddVar4VF(output(),seletrk_sfg_inipos_loc,"seletrk_sfg_inipos_loc");
  AddVar4VF(output(),seletrk_sfg_finpos_loc,"seletrk_sfg_finpos_loc");
  AddVar4VF(output(),seletrk_sfg_inidir_loc,"seletrk_sfg_inidir_loc");
  AddVar4VF(output(),seletrk_sfg_findir_loc,"seletrk_sfg_findir_loc");



  AddVar4VF(output(),seletrk_that_inipos,"seletrk_that_inipos");
  AddVar4VF(output(),seletrk_that_finpos,"seletrk_that_finpos");
  AddVar4VF(output(),seletrk_bhat_inipos,"seletrk_bhat_inipos");
  AddVar4VF(output(),seletrk_bhat_finpos,"seletrk_bhat_finpos");
  AddVar4VF(output(),seletrk_tpc1_inipos,"seletrk_tpc1_inipos");
  AddVar4VF(output(),seletrk_tpc1_finpos,"seletrk_tpc1_finpos");

  AddVar4VF(output(),seletrk_proj_bhatthat_inipos,"seletrk_proj_bhatthat_inipos");
  AddVar4VF(output(),seletrk_proj_bhatthat_finpos,"seletrk_proj_bhatthat_finpos");
  AddVar4VF(output(),seletrk_proj_bhatthat_pos,"seletrk_proj_bhatthat_pos");
  AddVar3VF(output(),seletrk_proj_bhatthat_dir,"seletrk_proj_bhatthat_dir");
  AddVarI(output(),seletrk_proj_bhatthat_flag,"seletrk_proj_bhatthat_flag");
  AddVar4VF(output(),seletrk_proj_thatbhat_inipos,"seletrk_proj_thatbhat_inipos");
  AddVar4VF(output(),seletrk_proj_thatbhat_finpos,"seletrk_proj_thatbhat_finpos");
  AddVar4VF(output(),seletrk_proj_thatbhat_pos,"seletrk_proj_thatbhat_pos");
  AddVar3VF(output(),seletrk_proj_thatbhat_dir,"seletrk_proj_thatbhat_dir");
  AddVarI(output(),seletrk_proj_thatbhat_flag,"seletrk_proj_thatbhat_flag");




  AddVar4VF(output(),seletrk_proj_bhatthat_inipos_loc,"seletrk_proj_bhatthat_inipos_loc");
  AddVar4VF(output(),seletrk_proj_bhatthat_finpos_loc,"seletrk_proj_bhatthat_finpos_loc");
  AddVar4VF(output(),seletrk_proj_bhatthat_pos_loc,"seletrk_proj_bhatthat_pos_loc");
  AddVar3VF(output(),seletrk_proj_bhatthat_dir_loc,"seletrk_proj_bhatthat_dir_loc");
  AddVarI(output(),seletrk_proj_bhatthat_loc_flag,"seletrk_proj_bhatthat_loc_flag");
  AddVar4VF(output(),seletrk_proj_thatbhat_inipos_loc,"seletrk_proj_thatbhat_inipos_loc");
  AddVar4VF(output(),seletrk_proj_thatbhat_finpos_loc,"seletrk_proj_thatbhat_finpos_loc");
  AddVar4VF(output(),seletrk_proj_thatbhat_pos_loc,"seletrk_proj_thatbhat_pos_loc");
  AddVar3VF(output(),seletrk_proj_thatbhat_dir_loc,"seletrk_proj_thatbhat_dir_loc");
  AddVarI(output(),seletrk_proj_thatbhat_loc_flag,"seletrk_proj_thatbhat_loc_flag");




  AddVarF(output(),seletrk_that_inip,"seletrk_that_inip");
  AddVarF(output(),seletrk_bhat_inip,"seletrk_bhat_inip");
  AddVarF(output(),seletrk_tpc1_inip,"seletrk_tpc1_inip");
  AddVarI(output(),seletrk_that_nnode,"seletrk_that_nnode");
  AddVarI(output(),seletrk_that_pid,"seletrk_that_pid");
  AddVarF(output(),seletrk_that_pullmu,"seletrk_that_pullmu");
  AddVarF(output(),seletrk_that_pullele,"seletrk_that_pullele");
  AddVarF(output(),seletrk_that_pullp,"seletrk_that_pullp");
  AddVarF(output(),seletrk_that_pullpi,"seletrk_that_pullpi");
  AddVarF(output(),seletrk_that_pullk,"seletrk_that_pullk");
  
  AddVarI(output(),seletrk_bhat_nnode,"seletrk_bhat_nnode");
  AddVarI(output(),seletrk_bhat_pid,"seletrk_bhat_pid");
  AddVarF(output(),seletrk_bhat_pullmu,"seletrk_bhat_pullmu");
  AddVarF(output(),seletrk_bhat_pullele,"seletrk_bhat_pullele");
  AddVarF(output(),seletrk_bhat_pullp,"seletrk_bhat_pullp");
  AddVarF(output(),seletrk_bhat_pullpi,"seletrk_bhat_pullpi");
  AddVarF(output(),seletrk_bhat_pullk,"seletrk_bhat_pullk");

  AddVarI(output(),seletrk_tpc1_nnode,"seletrk_tpc1_nnode");

  AddVar3VF(output(),seletrk_sfginidir,"seletrk_sfginidir");
  AddVar3VF(output(),seletrk_sfgfindir,"seletrk_sfgfindir");
  AddVar3VF(output(),seletrk_that_inidir,"seletrk_that_inidir");
  AddVar3VF(output(),seletrk_that_findir,"seletrk_that_findir");
  AddVar3VF(output(),seletrk_bhat_inidir,"seletrk_bhat_inidir");
  AddVar3VF(output(),seletrk_bhat_findir,"seletrk_bhat_findir");

  // sfg track segments on the global track
  AddVarI(output(),seletrk_nsfgseg,"seletrk_nsfgseg");
  AddVarVF(output(),seletrk_sfgedep,"seletrk_sfgedep",seletrk_nsfgseg);
  AddVarF(output(),seletrk_sfgedep_sum,"seletrk_sfgedep_sum");
  AddVarF(output(),seletrk_sfgtime,"seletrk_sfgtime");
  AddVarVF(output(),seletrk_sfglen,"seletrk_sfglen",seletrk_nsfgseg);
  AddVarF(output(),seletrk_sfglen_from_nodes,"seletrk_sfglen_from_nodes");

  // tof segments on the main track
  AddVarI(output(),seletrk_ntofseg,"seletrk_ntofseg");
  AddVarF(output(),seletrk_tof_timeA,"seletrk_tof_timeA");
  AddVarF(output(),seletrk_tof_timeB,"seletrk_tof_timeB");
  AddVarI(output(),seletrk_tof_detenumA,"seletrk_tof_detenumA");
  AddVarI(output(),seletrk_tof_detenumB,"seletrk_tof_detenumB");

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
  AddVar4VF(output(),truetrk_inipos,"truetrk_inipos");
  AddVar3VF(output(),truetrk_inidir,"truetrk_inidir");
  AddVar4VF(output(),truetrk_finpos,"truetrk_finpos");
  AddVarF(output(),truetrk_hatp,"truetrk_hatp");
  AddVarF(output(),truetrk_sfgp,"truetrk_sfgp");

  AddVar4VF(output(),truetrk_sfg_inipos,"truetrk_sfg_inipos");
  AddVar4VF(output(),truetrk_sfg_finpos,"truetrk_sfg_finpos");
  AddVarI(output(),truetrk_sfgstop,"truetrk_sfgstop");

  AddVarI(output(),truetrk_crossing_sum,"truetrk_crossing_sum");
  AddVarI(output(),truetrk_crossing_det1,"truetrk_crossing_det1");
  AddVarF(output(),truetrk_crossing_det1_inip,"truetrk_crossing_det1_inip");
  AddVarF(output(),truetrk_crossing_det1_exip,"truetrk_crossing_det1_exip");
  AddVar4VF(output(),truetrk_crossing_det1_inipos,"truetrk_crossing_det1_inipos")
  AddVar4VF(output(),truetrk_crossing_det1_finpos,"truetrk_crossing_det1_finpos")
  AddVarF(output(),truetrk_crossing_det1_len,"truetrk_crossing_det1_len");
  AddVarI(output(),truetrk_crossing_det1_detenum,"truetrk_crossing_det1_detenum");
  AddVarI(output(),truetrk_crossing_det2,"truetrk_crossing_det2");
  AddVarF(output(),truetrk_crossing_det2_inip,"truetrk_crossing_det2_inip");
  AddVarF(output(),truetrk_crossing_det2_exip,"truetrk_crossing_det2_exip");
  AddVar4VF(output(),truetrk_crossing_det2_inipos,"truetrk_crossing_det2_inipos")
  AddVar4VF(output(),truetrk_crossing_det2_finpos,"truetrk_crossing_det2_finpos")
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
  AddVar4VF(output(),truetrk_crossing_sfg_inipos,"truetrk_crossing_sfg_inipos")
  AddVar4VF(output(),truetrk_crossing_sfg_finpos,"truetrk_crossing_sfg_finpos")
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
        float det1_inipos[4];
        float det1_finpos[4];
        float sfg_inipos[4];
        float sfg_finpos[4];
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
              for (int j=0; j<4; j++) {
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
            for (int j=0; j<4; j++) {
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
            for (int j=0; j<4; j++) {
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

              //output().FillVectorVar(matched_sfgnode_nr,i,1);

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
            for (int j=0; j<4; j++) {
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
        float det1_inipos[4];
        float det1_finpos[4];
        float sfg_inipos[4];
        float sfg_finpos[4];
        float det2_inipos[4];
        float det2_finpos[4];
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
              for (int j=0; j<4; j++) {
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
            for (int j=0; j<4; j++) {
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
            for (int j=0; j<4; j++) {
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
              for (int j=0; j<4; j++) {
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
            for (int j=0; j<4; j++) {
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
            for (int j=0; j<4; j++) {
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
            for (int j=0; j<4; j++) {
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


    // Collect all segments that need swapping
    std::vector<AnaParticleB*> segments_to_swap;

    if(track->nHATSegments>0) {
        for(auto* hat_seg : box().TopHATSegments) segments_to_swap.push_back(hat_seg);
        for(auto* hat_seg : box().BotHATSegments) segments_to_swap.push_back(hat_seg);
    }
    if(track->nTPCSegments>0) {
        AnaTPCParticleB* tpc1_seg = static_cast<AnaTPCParticleB*>(anaUtils::GetSegmentInDet(*track, SubDetId::kTPC1));
        if(tpc1_seg) segments_to_swap.push_back(tpc1_seg);
    }
    // Add SFG segment
    AnaParticleB* sfg_seg = anaUtils::GetSegmentInDet(*track, SubDetId::kSFG);
    if(sfg_seg) segments_to_swap.push_back(sfg_seg);

    // Swap all segments at once
    for(auto* seg : segments_to_swap) {
        SwapSegmentAlongY(seg);
    }


    // Initial position
    output().FillVectorVarFromArray(seletrk_inipos,track->PositionStart,4);

    // Global momentum
    output().FillVar(seletrk_inip,track->Momentum);

    // Initial direction
    output().FillVectorVarFromArray(seletrk_inidir,track->DirectionStart,3);

    // Angle to the y-axis (the bigger, the less vertical)
    float vertangle = std::atan(std::sqrt(std::pow((float)(track->DirectionStart[0]),2)+std::pow((float)(track->DirectionStart[0]),2))/((float)(track->DirectionStart[1])));
    output().FillVar(seletrk_vertangle,vertangle);

    // Final position
    output().FillVectorVarFromArray(seletrk_finpos,track->PositionEnd,4);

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
    }


      float sfg_inipos_loc[4] = {-999, -999, -999, -999};
      float sfg_finpos_loc[4] = {-999, -999, -999, -999};
      float sfg_inidir_loc[3] = {-999, -999, -999};
      float sfg_findir_loc[3] = {-999, -999, -999};

    
      for (int i = 0; i < track->nSFGSegments; i++){
        AnaSFGParticle *sfg_seg = static_cast<AnaSFGParticle*>(track->SFGSegments[i]);
        if(sfg_seg) {
        //Swap_along_y(that_seg->PositionStart, that_seg->PositionEnd, that_seg->DirectionStart, that_seg->DirectionEnd, that_seg->Momentum that_seg->MomentumEnd)
          if(sfg_seg->DirectionStart[1] > 0 | sfg_seg->PositionStart[1] < sfg_seg->PositionEnd[1]){
            for(int i =0; i < 4; i++){
              sfg_inipos_loc[i] = sfg_seg->PositionEnd[i];
              sfg_finpos_loc[i] = sfg_seg->PositionStart[i];
              sfg_inidir_loc[i] = -sfg_seg->DirectionStart[i];
              sfg_findir_loc[i] = -sfg_seg->DirectionEnd[i];
            }
          }
          else{
            for(int i =0; i < 4; i++){
              sfg_inipos_loc[i] = sfg_seg->PositionStart[i];
              sfg_finpos_loc[i] = sfg_seg->PositionEnd[i];
              sfg_inidir_loc[i] = sfg_seg->DirectionStart[i];
              sfg_findir_loc[i] = sfg_seg->DirectionEnd[i];
            }
          }
          

          output().FillVectorVarFromArray(seletrk_sfg_inipos_loc,sfg_inipos_loc,4);
          output().FillVectorVarFromArray(seletrk_sfg_finpos_loc,sfg_finpos_loc,4);
          output().FillVectorVarFromArray(seletrk_sfg_inidir_loc,sfg_inidir_loc,3);
          output().FillVectorVarFromArray(seletrk_sfg_findir_loc,sfg_findir_loc,3); 
        






        float proj_top[3] = {-999, -999, -999}; 
        float proj_bottom[3] = {-999, -999, -999}; 
        Float_t entry_arr[3] = {-999, -999, -999}; 
        Float_t exit_arr[3] = {-999, -999, -999}; 
        int proj_that_ok = 0;
        int proj_bhat_ok = 0;

        Float_t hatTDriftRmin[3]    = {-980.6000, 402.9600,  -2834.5359};
        Float_t hatTDriftLmax[3]    = {980.6000,  1144.1600, -1053.3359};
        Float_t hatBDriftRmin[3]    = {-980.6000,  -1139.6600,  -2834.5359};
        Float_t hatBDriftLmax[3]    = {980.6000,   -398.4600,   -1053.3359};



        if((sfg_inidir_loc[0] == -999) || (sfg_inidir_loc[1] == -999) || (sfg_inidir_loc[2] == -999) || (sfg_inipos_loc[0] == -999) || (sfg_inipos_loc[1] == -999) || (sfg_inipos_loc[2] == -999)){
          output().FillVectorVarFromArray(seletrk_proj_bhatthat_pos, proj_top, 3); 
          output().FillVectorVarFromArray(seletrk_proj_bhatthat_dir, proj_top, 3); 
          output().FillVectorVarFromArray(seletrk_proj_bhatthat_inipos, proj_top, 3); 
          output().FillVectorVarFromArray(seletrk_proj_bhatthat_finpos, proj_top, 3); 
        }
        else if((sfg_findir_loc[0] == -999) || (sfg_findir_loc[1] == -999) || (sfg_findir_loc[2] == -999) || (sfg_finpos_loc[0] == -999) || (sfg_finpos_loc[1] == -999) || (sfg_finpos_loc[2] == -999)){
          output().FillVectorVarFromArray(seletrk_proj_bhatthat_pos, proj_bottom, 3); 
          output().FillVectorVarFromArray(seletrk_proj_bhatthat_dir, proj_bottom, 3); 
          output().FillVectorVarFromArray(seletrk_proj_bhatthat_inipos, proj_bottom, 3); 
          output().FillVectorVarFromArray(seletrk_proj_bhatthat_finpos, proj_bottom, 3); 
        }

        else{
          //PROPAGATION 
          float dy = sfg_inidir_loc[1]; 
          float y_det = hatTDriftRmin[1]; // hardcoded DetDef::hatTDriftRmin[1] because something modifies that value in the code before the call here (idk why)
          if ((y_det - sfg_inipos_loc[1]) * dy < 0) { 
            for (int i = 0; i < 3; i++) sfg_inidir_loc[i] *= -1; 
          }

          dy = sfg_findir_loc[1]; 
          y_det = hatBDriftLmax[1]; // hardcoded DetDef::hatBDriftLmax[1] because something modifies that value in the code before the call here (idk why)
          if ((y_det - sfg_finpos_loc[1]) * dy < 0) { 
            for (int i = 0; i < 3; i++) sfg_findir_loc[i] *= -1; 
          }
            

          // Setup for propagations 
          intersectionUtils::AnaDetector3DBox_AAB topHatBox( hatTDriftRmin, hatTDriftLmax ); 
          intersectionUtils::AnaDetector3DBox_AAB bottomHatBox( hatBDriftRmin, hatBDriftLmax ); 
          intersectionUtils::AnaRay sfg_thatRay(sfg_inipos_loc, sfg_inidir_loc); 
          intersectionUtils::AnaRay sfg_bhatRay(sfg_finpos_loc, sfg_findir_loc); 

          // ---------- Top HAT ---------- 
          if(track->nHATSegments>0 && box().TopHATSegments.size() > 0) { 
            AnaHATParticle* that_seg = static_cast<AnaHATParticle*> (anaUtils::GetSegmentInDet(*track,SubDetId::kTopHAT)); 
            if(that_seg) { 
              float y_target = that_seg->PositionEnd[1]; 
              float dy = sfg_inidir_loc[1]; 
              if (std::abs(dy) >= 1e-6) {
                
                float t = (y_target - sfg_inipos_loc[1]) / dy; 
                
                for (int i = 0; i < 3; i++) { 
                  proj_top[i] = sfg_inipos_loc[i] + t * sfg_inidir_loc[i]; 
                
                  } 
                }
            
              }
            } 

          output().FillVectorVarFromArray(seletrk_proj_bhatthat_pos_loc, proj_top, 3); 
          output().FillVectorVarFromArray(seletrk_proj_bhatthat_dir_loc, sfg_inidir_loc, 3); 
          
          // ---------- Bottom HAT ---------- 
          if(track->nHATSegments>0 && box().BotHATSegments.size() > 0) { 
            AnaHATParticle* bhat_seg = static_cast<AnaHATParticle*> (anaUtils::GetSegmentInDet(*track,SubDetId::kBottomHAT)); 
            if(bhat_seg) { 
              float y_target = bhat_seg->PositionStart[1]; 
              float dy = sfg_findir_loc[1]; 
              if (std::abs(dy) >= 1e-6) {

                float t = (y_target - sfg_finpos_loc[1]) / dy;

                for (int i = 0; i < 3; i++) { 
                  proj_bottom[i] = sfg_finpos_loc[i] + t * sfg_findir_loc[i]; 
                  }
                } 
          
              }
            } 
          
          output().FillVectorVarFromArray(seletrk_proj_thatbhat_pos_loc, proj_bottom, 3); 
          output().FillVectorVarFromArray(seletrk_proj_thatbhat_dir_loc, sfg_findir_loc, 3); 

          

          Float_t t_entry = 0.f; 
          Float_t t_exit = 0.f; 
          
          bool intersects_top = topHatBox.Intersect(sfg_thatRay, t_entry, t_exit); 
          if (intersects_top && t_exit >=0){ 
            proj_that_ok = 1;
            TVector3 entry = sfg_thatRay.Propagate(t_entry); 
            TVector3 exit = sfg_thatRay.Propagate(t_exit); 
            
            entry_arr[0] = entry.X(); 
            entry_arr[1] = entry.Y(); 
            entry_arr[2] = entry.Z(); 
            
            exit_arr[0] = exit.X(); 
            exit_arr[1] = exit.Y(); 
            exit_arr[2] = exit.Z(); 
            
            }
          
          output().FillVectorVarFromArray(seletrk_proj_bhatthat_inipos_loc, entry_arr, 3); 
          output().FillVectorVarFromArray(seletrk_proj_bhatthat_finpos_loc, exit_arr, 3); 
          output().FillVar(seletrk_proj_bhatthat_loc_flag, proj_that_ok); 
          
            
          
          
          entry_arr[0] = -999;
          entry_arr[1] = -999;
          entry_arr[2] = -999;
          
          exit_arr[0] = -999;
          exit_arr[1] = -999;
          exit_arr[2] = -999;


          t_entry = 0.f; 
          t_exit = 0.f; 
          
          bool intersects_bottom = bottomHatBox.Intersect(sfg_bhatRay, t_entry, t_exit); 
          if (intersects_bottom && t_exit >=0){ 
            proj_bhat_ok = 1;
            TVector3 entry = sfg_bhatRay.Propagate(t_entry); 
            TVector3 exit = sfg_bhatRay.Propagate(t_exit); 
            entry_arr[0] = entry.X(); 
            entry_arr[1] = entry.Y(); 
            entry_arr[2] = entry.Z(); 
            
            exit_arr[0] = exit.X(); 
            exit_arr[1] = exit.Y(); 
            exit_arr[2] = exit.Z(); 
          
            }

          output().FillVectorVarFromArray(seletrk_proj_thatbhat_inipos_loc, entry_arr, 3); 
          output().FillVectorVarFromArray(seletrk_proj_thatbhat_finpos_loc, exit_arr, 3); 
          output().FillVar(seletrk_proj_thatbhat_loc_flag, proj_bhat_ok); 

        
          }
        }












      }
     // End of HAT segment loop

    // HAT PID likelihood
    // copied from stoppping cs
    //float hat_pid_llh[4];
    //if((box().StoppingTrack_HATDet == SubDetId::kTopHAT) || (box().StoppingTrack_HATDet == SubDetId::kBottomHAT)){
    //  //UpgradeBaseReconUtils::GetHATPIDLikelihoods(box().MainTrack,hat_pid_llh,box().StoppingTrack_HATDet);
    //}
    //output().FillVectorVarFromArray(seletrk_hat_llh,hat_pid_llh,4);

    // -------------------------------------------------------------

    // SFG segment initial position
    float sfg_inipos[4];
    float sfg_finpos[4];


    UpgradeBaseSelectionUtils::GetSubDetIniPos(box().MainTrack,SubDetId::kSFG,sfg_inipos);
    output().FillVectorVarFromArray(seletrk_sfg_inipos,sfg_inipos,4);
    AnaParticleB *det_seg = anaUtils::GetSegmentInDet(*box().MainTrack,SubDetId::kSFG);

    if(box().MainTrack->GetIsFlipped()){
      for(int i = 0; i < 3; i++) sfg_finpos[i] = det_seg->PositionStart[i];
    }
    else{
      for(int i = 0; i < 3; i++) sfg_finpos[i] = det_seg->PositionEnd[i];
    }
    
    output().FillVectorVarFromArray(seletrk_sfg_finpos,sfg_finpos,4);
    
    

    // SFG segment initial direction
    float sfg_inidir[3];
    float sfg_findir[3];
    
    UpgradeBaseSelectionUtils::GetSubDetIniDir(box().MainTrack,SubDetId::kSFG,sfg_inidir);
    UpgradeBaseSelectionUtils::GetSubDetFinDir(box().MainTrack,SubDetId::kSFG,sfg_findir);
    output().FillVectorVarFromArray(seletrk_sfginidir,sfg_inidir,3);
    output().FillVectorVarFromArray(seletrk_sfgfindir,sfg_findir,3);

    float proj_top[3] = {-999, -999, -999}; 
    float proj_bottom[3] = {-999, -999, -999}; 
    Float_t entry_arr[3] = {-999, -999, -999}; 
    Float_t exit_arr[3] = {-999, -999, -999}; 
    Float_t t_entry = 0.f; 
    Float_t t_exit = 0.f; 
    int proj_that_ok = 0;
    int proj_bhat_ok = 0;

    Float_t hatTDriftRmin[3]    = {-980.6000, 402.9600,  -2834.5359};
    Float_t hatTDriftLmax[3]    = {980.6000,  1144.1600, -1053.3359};
    Float_t hatBDriftRmin[3]    = {-980.6000,  -1139.6600,  -2834.5359};
    Float_t hatBDriftLmax[3]    = {980.6000,   -398.4600,   -1053.3359};



    

    // ---------- Top HAT ---------- 
    if(track->nHATSegments>0 && box().TopHATSegments.size() > 0) { 
      AnaHATParticle* that_seg = static_cast<AnaHATParticle*> (anaUtils::GetSegmentInDet(*track,SubDetId::kTopHAT)); 
      AnaHATParticle* bhat_seg = static_cast<AnaHATParticle*> (anaUtils::GetSegmentInDet(*track,SubDetId::kBottomHAT)); 
      if(that_seg && bhat_seg) { 


        if((bhat_seg->PositionStart[0] == -999) || (bhat_seg->DirectionStart[0] == -999) || (bhat_seg->PositionStart[1] == -999) || (bhat_seg->DirectionStart[1] == -999) || (bhat_seg->PositionStart[2] == -999) || (bhat_seg->DirectionStart[2] == -999)){
          output().FillVectorVarFromArray(seletrk_proj_bhatthat_pos, proj_top, 3); 
          output().FillVectorVarFromArray(seletrk_proj_bhatthat_dir, proj_top, 3); 
          output().FillVectorVarFromArray(seletrk_proj_bhatthat_inipos, proj_top, 3); 
          output().FillVectorVarFromArray(seletrk_proj_bhatthat_finpos, proj_top, 3); 
        }
        else if((that_seg->PositionEnd[0] == -999) || (that_seg->DirectionEnd[0] == -999) || (that_seg->PositionEnd[1] == -999) || (that_seg->DirectionEnd[1] == -999) || (that_seg->PositionEnd[1] == -999) || (that_seg->DirectionEnd[2] == -999)){
          output().FillVectorVarFromArray(seletrk_proj_thatbhat_pos, proj_bottom, 3); 
          output().FillVectorVarFromArray(seletrk_proj_thatbhat_dir, proj_bottom, 3); 
          output().FillVectorVarFromArray(seletrk_proj_thatbhat_inipos, proj_bottom, 3); 
          output().FillVectorVarFromArray(seletrk_proj_thatbhat_finpos, proj_bottom, 3); 
        }

        else{

          float y_target_that = that_seg->PositionEnd[1]; 
          float y_target_bhat = bhat_seg->PositionStart[1]; 
          float dy_that = that_seg->DirectionEnd[1]; 
          float dy_bhat = bhat_seg->DirectionStart[1]; 

          float dir_that[3];
          float that_finpos[3];
          for (int i = 0; i < 3; i++) {dir_that[i] = that_seg->DirectionEnd[i]; that_finpos[i] = that_seg->PositionEnd[i]; }
          float dir_bhat[3];
          float bhat_inipos[3];
          for (int i = 0; i < 3; i++) {dir_bhat[i] = bhat_seg->DirectionStart[i]; bhat_inipos[i] = bhat_seg->PositionStart[i];} 
          
          float y_det_that = hatTDriftRmin[1]; // hardcoded DetDef::hatTDriftLmin[1] because something modifies that value in the code before the call here (idk why)
          if ((y_det_that - y_target_bhat) * dy_bhat < 0) { 
            for (int i = 0; i < 3; i++) dir_bhat[i] *= -1; 
          }

          float y_det_bhat = hatBDriftLmax[1]; // hardcoded DetDef::hatBDriftLmax[1] because something modifies that value in the code before the call here (idk why)
          if ((y_det_bhat - y_target_that) * dy_that < 0) { 
            for (int i = 0; i < 3; i++) dir_that[i] *= -1; 
          }
            

          // Setup for propagations 
          intersectionUtils::AnaDetector3DBox_AAB topHatBox( hatTDriftRmin, hatTDriftLmax ); 
          intersectionUtils::AnaDetector3DBox_AAB bottomHatBox( hatBDriftRmin, hatBDriftLmax ); 
          intersectionUtils::AnaRay bhat_thatRay(bhat_inipos, dir_bhat); 
          intersectionUtils::AnaRay that_bhatRay(that_finpos, dir_that); 

          // Projection top->bottom
          if (std::abs(dy_that) >= 1e-6) {
            
            float t = (y_target_bhat - y_target_that) / dir_that[1]; 
            
            for (int i = 0; i < 3; i++) { 
              proj_top[i] = that_finpos[i] + t * dir_that[i]; 
            
              } 
            }
        
          
        

          output().FillVectorVarFromArray(seletrk_proj_thatbhat_pos, proj_top, 3); 
          output().FillVectorVarFromArray(seletrk_proj_thatbhat_dir, dir_that, 3); 
          
          // Projection top->bottom
          if (std::abs(dy_bhat) >= 1e-6) {
              
            float t = (y_target_that - y_target_bhat) / dir_bhat[1]; 
            
            for (int i = 0; i < 3; i++) { 
              proj_bottom[i] = bhat_inipos[i] + t * dir_bhat[i]; 
            
            } 
          }
        
          
          output().FillVectorVarFromArray(seletrk_proj_bhatthat_pos, proj_bottom, 3); 
          output().FillVectorVarFromArray(seletrk_proj_bhatthat_dir, dir_bhat, 3); 

          

          entry_arr[0] = -999;
          entry_arr[1] = -999;
          entry_arr[2] = -999;
          
          exit_arr[0] = -999;
          exit_arr[1] = -999;
          exit_arr[2] = -999;
          Float_t t_entry = 0.f; 
          Float_t t_exit = 0.f; 
          
          bool intersects_top = topHatBox.Intersect(bhat_thatRay, t_entry, t_exit); 
          if (intersects_top && t_exit >=0){ 
            proj_that_ok = 1;
            TVector3 entry = bhat_thatRay.Propagate(t_entry); 
            TVector3 exit = bhat_thatRay.Propagate(t_exit); 
            
            entry_arr[0] = entry.X(); 
            entry_arr[1] = entry.Y(); 
            entry_arr[2] = entry.Z(); 
            
            exit_arr[0] = exit.X(); 
            exit_arr[1] = exit.Y(); 
            exit_arr[2] = exit.Z(); 
            
            }
          
          output().FillVectorVarFromArray(seletrk_proj_bhatthat_inipos, entry_arr, 3); 
          output().FillVectorVarFromArray(seletrk_proj_bhatthat_finpos, exit_arr, 3); 
          output().FillVar(seletrk_proj_bhatthat_flag, proj_that_ok); 
          
          
          
          entry_arr[0] = -999;
          entry_arr[1] = -999;
          entry_arr[2] = -999;
          
          exit_arr[0] = -999;
          exit_arr[1] = -999;
          exit_arr[2] = -999;
          t_entry = 0.f; 
          t_exit = 0.f; 
          
          bool intersects_bottom = bottomHatBox.Intersect(that_bhatRay, t_entry, t_exit); 
          if (intersects_bottom && t_exit >=0){ 
            proj_bhat_ok = 1;
            TVector3 entry = that_bhatRay.Propagate(t_entry); 
            TVector3 exit = that_bhatRay.Propagate(t_exit); 
            entry_arr[0] = entry.X(); 
            entry_arr[1] = entry.Y(); 
            entry_arr[2] = entry.Z(); 
            
            exit_arr[0] = exit.X(); 
            exit_arr[1] = exit.Y(); 
            exit_arr[2] = exit.Z(); 
          
            }

          output().FillVectorVarFromArray(seletrk_proj_thatbhat_inipos, entry_arr, 3); 
          output().FillVectorVarFromArray(seletrk_proj_thatbhat_finpos, exit_arr, 3); 
          output().FillVar(seletrk_proj_thatbhat_flag, proj_bhat_ok); 
        }

      }
    }
  

    





    // Fill SFG hits and nodes and edep
    FillSFGHitsAndNodes(box().MainTrack);

    // Reco information for HATs
    if(track->nHATSegments>0 && box().TopHATSegments.size() > 0) {
      AnaHATParticle* that_seg = static_cast<AnaHATParticle*> (anaUtils::GetSegmentInDet(*track,SubDetId::kTopHAT));
      if(that_seg) {
        //Swap_along_y(that_seg->PositionStart, that_seg->PositionEnd, that_seg->DirectionStart, that_seg->DirectionEnd, that_seg->Momentum that_seg->MomentumEnd)
        output().FillVar(seletrk_that_inip,(float)that_seg->Momentum);
        output().FillVar(seletrk_that_nnode,(int)(that_seg->NClusters));
        float minimal_pull = std::min({fabs(that_seg->Pullmu),fabs(that_seg->Pullele),fabs(that_seg->Pullp),fabs(that_seg->Pullpi),fabs(that_seg->Pullk)});
        output().FillVar(seletrk_that_pullmu,that_seg->Pullmu);
        output().FillVar(seletrk_that_pullele,that_seg->Pullele);
        output().FillVar(seletrk_that_pullp,that_seg->Pullp);
        output().FillVar(seletrk_that_pullpi,that_seg->Pullpi);
        output().FillVar(seletrk_that_pullk,that_seg->Pullk);
        int pid = 0;
        if(minimal_pull == fabs(that_seg->Pullmu)){
          pid = 13;
        }
        if(minimal_pull == fabs(that_seg->Pullele)){
          pid = 11;
        }
        if(minimal_pull == fabs(that_seg->Pullp)){
          pid = 2212;
        }
        if(minimal_pull == fabs(that_seg->Pullpi)){
          pid = 211;
        }
        if(minimal_pull == fabs(that_seg->Pullk)){
          pid = 321;
        }

        output().FillVar(seletrk_that_pid,pid);
        output().FillVectorVarFromArray(seletrk_that_inipos,that_seg->PositionStart,4);
        output().FillVectorVarFromArray(seletrk_that_finpos,that_seg->PositionEnd,4);
        output().FillVectorVarFromArray(seletrk_that_inidir,that_seg->DirectionStart,3);
        output().FillVectorVarFromArray(seletrk_that_findir,that_seg->DirectionEnd,3);      }
    }
    if(track->nHATSegments>0 && box().BotHATSegments.size() > 0) {
      AnaHATParticle* bhat_seg = static_cast<AnaHATParticle*> (anaUtils::GetSegmentInDet(*track,SubDetId::kBottomHAT));
      if(bhat_seg) {
        //Swap_along_y(bhat_seg->PositionStart, bhat_seg->PositionEnd, bhat_seg->DirectionStart, bhat_seg->DirectionEnd, bhat_seg->Momentum bhat_seg->MomentumEnd)
        output().FillVar(seletrk_bhat_inip,(float)bhat_seg->Momentum);
        output().FillVar(seletrk_bhat_nnode,(int)(bhat_seg->NClusters));

        float minimal_pull = std::min({fabs(bhat_seg->Pullmu),fabs(bhat_seg->Pullele),fabs(bhat_seg->Pullp),fabs(bhat_seg->Pullpi),fabs(bhat_seg->Pullk)});
        output().FillVar(seletrk_bhat_pullmu,bhat_seg->Pullmu);
        output().FillVar(seletrk_bhat_pullele,bhat_seg->Pullele);
        output().FillVar(seletrk_bhat_pullp,bhat_seg->Pullp);
        output().FillVar(seletrk_bhat_pullpi,bhat_seg->Pullpi);
        output().FillVar(seletrk_bhat_pullk,bhat_seg->Pullk);
        int pid = 0;
        if(minimal_pull == fabs(bhat_seg->Pullmu)){
          pid = 13;
        }
        if(minimal_pull == fabs(bhat_seg->Pullele)){
          pid = 11;
        }
        if(minimal_pull == fabs(bhat_seg->Pullp)){
          pid = 2212;
        }
        if(minimal_pull == fabs(bhat_seg->Pullpi)){
          pid = 211;
        }
        if(minimal_pull == fabs(bhat_seg->Pullk)){
          pid = 321;
        }


        output().FillVar(seletrk_bhat_pid,pid);
        output().FillVectorVarFromArray(seletrk_bhat_inipos,bhat_seg->PositionStart,4);
        output().FillVectorVarFromArray(seletrk_bhat_finpos,bhat_seg->PositionEnd,4);
        output().FillVectorVarFromArray(seletrk_bhat_inidir,bhat_seg->DirectionStart,3);
        output().FillVectorVarFromArray(seletrk_bhat_findir,bhat_seg->DirectionEnd,3);

      }
   }

    // Reco information for TPC1
    if(track->nTPCSegments>0) {
      AnaTPCParticleB *tpc1_seg = static_cast<AnaTPCParticleB*>(anaUtils::GetSegmentInDet(*track,SubDetId::kTPC1));
      if (tpc1_seg) {
        output().FillVar(seletrk_tpc1_inip,(float)tpc1_seg->Momentum);
        output().FillVar(seletrk_tpc1_nnode,(int)(tpc1_seg->NNodes));
        output().FillVectorVarFromArray(seletrk_tpc1_inipos,tpc1_seg->PositionStart,4);
        output().FillVectorVarFromArray(seletrk_tpc1_finpos,tpc1_seg->PositionEnd,4);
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


      /*
      SWAPPING TRUE
      // Collect all segments that need swapping
      std::vector<AnaTrueParticleB*> segments_to_swap;

      if(track->nHATSegments>0) {
          for(auto* hat_seg : box().TopHATSegments) segments_to_swap.push_back(hat_seg);
          for(auto* hat_seg : box().BotHATSegments) segments_to_swap.push_back(hat_seg);
      }
      if(track->nTPCSegments>0) {
          AnaTrueTPCParticleB* tpc1_seg = static_cast<AnaTrueTPCParticleB*>(anaUtils::GetSegmentInDet(*track, SubDetId::kTPC1));
          if(tpc1_seg) segments_to_swap.push_back(tpc1_seg);
      }
      // Add SFG segment
      AnaTrueParticleB* sfg_seg = anaUtils::GetSegmentInDet(*track, SubDetId::kSFG);
      if(sfg_seg) segments_to_swap.push_back(sfg_seg);

      // Swap all segments at once
      for(auto* seg : segments_to_swap) {
          SwapSegmentAlongY(seg);
      }
      */



      // PDG
      output().FillVar(truetrk_pdg,(int)track->PDG);

      // Momentum
      output().FillVar(truetrk_inip,track->Momentum);

      // Direction
      output().FillVectorVarFromArray(truetrk_inidir,track->Direction,3);

      // Position
      output().FillVectorVarFromArray(truetrk_inipos,track->Position,4);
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

         float inipos[4];
         float finpos[4];
         float inidir[3];
         float findir[3];
         float len = 0;
         len = std::sqrt(len);
         float inip = std::sqrt(
                 std::pow(det->EntranceMomentum[0],2)
                 +std::pow(det->EntranceMomentum[1],2)
                 +std::pow(det->EntranceMomentum[2],2));
         float exip = std::sqrt(std::pow(det->ExitMomentum[0],2)
                 +std::pow(det->ExitMomentum[1],2)
                 +std::pow(det->ExitMomentum[2],2));
         
          for (int i=0;i<4;i++) {
                 inipos[i] = det->EntrancePosition[i];
                 finpos[i] = det->ExitPosition[i];
                 inidir[i] = det->EntranceMomentum[i] / inip;
                 findir[i] = det->ExitMomentum[i] / exip;
                 len += std::pow(det->ExitPosition[i]-det->EntrancePosition[i],2);
         }

         if(SubDetId::GetDetectorUsed((unsigned long)det->Detector, SubDetId::kTopHAT) && len > 200) {
             cross_that++;
             output().FillVar(truetrk_crossing_that_inip, (float)inip);
             output().FillVar(truetrk_crossing_that_exip, (float)exip);
             output().FillVectorVarFromArray(truetrk_crossing_that_inipos,inipos,4);
             output().FillVectorVarFromArray(truetrk_crossing_that_finpos,finpos,4);
             output().FillVectorVarFromArray(truetrk_crossing_that_inidir,inidir,3);
             output().FillVectorVarFromArray(truetrk_crossing_that_findir,findir,3);
         }
         if(SubDetId::GetDetectorUsed((unsigned long)det->Detector, SubDetId::kBottomHAT) && len > 200) {
             cross_bhat++;
             output().FillVar(truetrk_crossing_bhat_inip, (float)inip);
             output().FillVar(truetrk_crossing_bhat_exip, (float)exip);
             output().FillVectorVarFromArray(truetrk_crossing_bhat_inipos,inipos,4);
             output().FillVectorVarFromArray(truetrk_crossing_bhat_finpos,finpos,4);
             output().FillVectorVarFromArray(truetrk_crossing_bhat_inidir,inidir,3);
             output().FillVectorVarFromArray(truetrk_crossing_bhat_findir,findir,3);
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
             output().FillVectorVarFromArray(truetrk_crossing_sfg_inipos,inipos,4);
             output().FillVectorVarFromArray(truetrk_crossing_sfg_finpos,finpos,4);
             output().FillVectorVarFromArray(truetrk_crossing_sfg_inidir,inidir,3);
             output().FillVectorVarFromArray(truetrk_crossing_sfg_findir,findir,3);
             cross_sfg++;
            

            Float_t hatTDriftRmin[3]    = { -980.6000, 418.8000, -2815.3501 };
            Float_t hatTDriftLmax[3]    = { 980.6000, 1160.0000, -1034.1500 };
            Float_t hatBDriftRmin[3]    = { -980.6000, -1158.7000, -2815.3501 };
            Float_t hatBDriftLmax[3]    = { 980.6000, -417.5000, -1034.1500 };
            
            
              

            // Setup for propagations 
            intersectionUtils::AnaDetector3DBox_AAB topHatBox( hatTDriftRmin, hatTDriftLmax ); 
            intersectionUtils::AnaDetector3DBox_AAB bottomHatBox( hatBDriftRmin, hatBDriftLmax ); 
            

            AnaDetCrossingB* prevDet = nullptr;
            AnaDetCrossingB* nextDet = nullptr;

            if ((idet > 0) && (idet < ndetcross - 1)){
              prevDet = track->DetCrossings[idet-1];
              nextDet = track->DetCrossings[idet+1];
            }
            else{
              continue;
            }
              
            if ((prevDet && SubDetId::GetDetectorUsed((unsigned long)prevDet->Detector, SubDetId::kTopHAT)) && (nextDet && SubDetId::GetDetectorUsed((unsigned long)nextDet->Detector, SubDetId::kBottomHAT))) {
              // previous-detector exit position & momentum -> starting state
              Float_t that_finpos[4] = { prevDet->ExitPosition[0], prevDet->ExitPosition[1], prevDet->ExitPosition[2] };
              Float_t that_inipos[4] = { prevDet->EntrancePosition[0], prevDet->EntrancePosition[1], prevDet->EntrancePosition[2] };
              float that_finp =  std::sqrt(
                         std::pow(prevDet->ExitMomentum[0],2)
                         +std::pow(prevDet->ExitMomentum[1],2)
                         +std::pow(prevDet->ExitMomentum[2],2));
              float that_inip =  std::sqrt(
                         std::pow(prevDet->EntranceMomentum[0],2)
                         +std::pow(prevDet->EntranceMomentum[1],2)
                         +std::pow(prevDet->EntranceMomentum[2],2));
              Float_t that_findir[3] = { prevDet->ExitMomentum[0]/that_finp, prevDet->ExitMomentum[1]/that_finp, prevDet->ExitMomentum[2]/that_finp };
              Float_t that_inidir[3] = { prevDet->EntranceMomentum[0]/that_inip, prevDet->EntranceMomentum[1]/that_inip, prevDet->EntranceMomentum[2]/that_inip };


              Float_t bhat_finpos[4] = { nextDet->ExitPosition[0], nextDet->ExitPosition[1], nextDet->ExitPosition[2] };
              Float_t bhat_inipos[4] = { nextDet->EntrancePosition[0], nextDet->EntrancePosition[1], nextDet->EntrancePosition[2] };
              float bhat_finp =  std::sqrt(
                         std::pow(nextDet->ExitMomentum[0],2)
                         +std::pow(nextDet->ExitMomentum[1],2)
                         +std::pow(nextDet->ExitMomentum[2],2));
              float bhat_inip =  std::sqrt(
                         std::pow(nextDet->EntranceMomentum[0],2)
                         +std::pow(nextDet->EntranceMomentum[1],2)
                         +std::pow(nextDet->EntranceMomentum[2],2));
              Float_t bhat_findir[3] = { nextDet->ExitMomentum[0]/bhat_finp, nextDet->ExitMomentum[1]/bhat_finp, nextDet->ExitMomentum[2]/bhat_finp };
              Float_t bhat_inidir[3] = { nextDet->EntranceMomentum[0]/bhat_inip, nextDet->EntranceMomentum[1]/bhat_inip, nextDet->EntranceMomentum[2]/bhat_inip };
              

              float y_target_bhat = bhat_inipos[1]; 
              float dy_that = that_findir[1]; 
              if (std::abs(dy_that) < 1e-6) return; // avoid near-horizontal tracks 

              float y_det_that = hatTDriftRmin[1];
              if ((y_det_that - bhat_inipos[1]) * bhat_inidir[1] < 0) { 
                for (int i = 0; i < 3; i++) bhat_inidir[i] *= -1; 
              }

              float y_det_bhat = hatBDriftLmax[1];
              if ((y_det_bhat - that_finpos[1]) * that_findir[1] < 0) { 
                for (int i = 0; i < 3; i++) that_findir[i] *= -1; 
              }


              intersectionUtils::AnaRay that_bhatRay(that_finpos, that_findir); 
              intersectionUtils::AnaRay bhat_thatRay(bhat_inipos, bhat_inidir); 
              
              float t_that = (y_target_bhat - that_finpos[1]) / that_findir[1]; 
              float proj_top[3] = { -999, -999, -999}; 
              if (y_target_bhat!=-999){              
                for (int i = 0; i < 3; i++) { 
                  proj_top[i] = that_finpos[i] + t_that * that_findir[i]; 
                } 
              }
              output().FillVectorVarFromArray(truetrk_crossing_proj_thatbhat_pos, proj_top, 3); 
              output().FillVectorVarFromArray(truetrk_crossing_proj_thatbhat_dir, that_findir, 3); 

              {Float_t entry_arr[3] = {-999, -999, -999};
              Float_t exit_arr[3] = {-999, -999, -999};
                
              Float_t t_entry = 0.f; 
              Float_t t_exit = 0.f; 
              bool intersects = bottomHatBox.Intersect(that_bhatRay, t_entry, t_exit); 
              if (intersects && t_exit >=0){ 
                TVector3 entry = that_bhatRay.Propagate(t_entry); 
                TVector3 exit = that_bhatRay.Propagate(t_exit);  
                entry_arr[0] = entry.X(); 
                entry_arr[1] = entry.Y(); 
                entry_arr[2] = entry.Z(); 
                
                exit_arr[0] = exit.X(); 
                exit_arr[1] = exit.Y(); 
                exit_arr[2] = exit.Z(); 
                
                output().FillVectorVarFromArray(truetrk_crossing_proj_thatbhat_inipos, entry_arr, 3); 
                output().FillVectorVarFromArray(truetrk_crossing_proj_thatbhat_finpos, exit_arr, 3); 
              }
              }  
            
              float y_target_that = that_finpos[1]; 
              float dy_bhat = bhat_inidir[1]; 
              if (std::abs(dy_bhat) < 1e-6) return; // avoid near-horizontal tracks 
              
              float t_bhat = (y_target_that - bhat_inipos[1]) / bhat_inidir[1]; 
              float proj_bottom[3] = {-999, -999, -999}; 
              if (y_target_that!=-999){
                for (int i = 0; i < 3; i++) { 
                  proj_bottom[i] = bhat_inipos[i] + t_bhat * bhat_inidir[i];
                } 
              }
              output().FillVectorVarFromArray(truetrk_crossing_proj_bhatthat_pos, proj_bottom, 3); 
              output().FillVectorVarFromArray(truetrk_crossing_proj_bhatthat_dir, bhat_inidir, 3); 
            
              
            
              {Float_t entry_arr[3] = {-999, -999, -999};
              Float_t exit_arr[3] = {-999, -999, -999};
              Float_t t_entry = 0.f; 
              Float_t t_exit = 0.f; 
              bool intersects = topHatBox.Intersect(bhat_thatRay, t_entry, t_exit); 
              if (intersects && t_exit >=0){ 
                TVector3 entry = bhat_thatRay.Propagate(t_entry); 
                TVector3 exit = bhat_thatRay.Propagate(t_exit); 
                entry_arr[0] = entry.X(); 
                entry_arr[1] = entry.Y(); 
                entry_arr[2] = entry.Z(); 
                
                exit_arr[0] = exit.X(); 
                exit_arr[1] = exit.Y(); 
                exit_arr[2] = exit.Z(); 
                
                output().FillVectorVarFromArray(truetrk_crossing_proj_bhatthat_inipos, entry_arr, 3); 
                output().FillVectorVarFromArray(truetrk_crossing_proj_bhatthat_finpos, exit_arr, 3); 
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
                 for (int i=0;i<4;i++) {
                     inipos[i] = det->EntrancePosition[i];
                     finpos[i] = det->ExitPosition[i];
                     len += std::pow(det->ExitPosition[i]-det->EntrancePosition[i],2);
                 }
                 len = std::sqrt(len);
                 output().FillVar(truetrk_crossing_det1_len,len);
                 output().FillVar(truetrk_crossing_det1_detenum,(int) SubDetId::GetSubdetectorEnum(det->Detector));
                 output().FillVectorVarFromArray(truetrk_crossing_det1_inipos,inipos,4);
                 output().FillVectorVarFromArray(truetrk_crossing_det1_finpos,finpos,4);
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
                 for (int i=0;i<4;i++) {
                     inipos[i] = det->EntrancePosition[i];
                     finpos[i] = det->ExitPosition[i];
                     len += std::pow(det->ExitPosition[i]-det->EntrancePosition[i],2);
                 }

                 len = std::sqrt(len);
                 output().FillVar(truetrk_crossing_det2_len,len);
                 output().FillVar(truetrk_crossing_det2_detenum,(int)SubDetId::GetSubdetectorEnum(det->Detector));
                 output().FillVectorVarFromArray(truetrk_crossing_det2_inipos,inipos,4);
                 output().FillVectorVarFromArray(truetrk_crossing_det2_finpos,finpos,4);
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

  if(vtx.nTrueParticles > 0) {

      AnaTrueParticle* track; 

      for(int i = 0; i<vtx.nTrueParticles; i++){

        track = static_cast<AnaTrueParticle*>(vtx.TrueParticles[i]);
        if (anaUtils::TrueParticleCrossesSFG(track)) return true;

      }

  } 

  return false;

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
