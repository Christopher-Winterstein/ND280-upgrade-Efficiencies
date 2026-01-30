#ifndef sfgCrossingControlSamples_h
#define sfgCrossingControlSamples_h

#include <Parameters.hxx>
#include <CategoriesUtils.hxx>
#include <BasicUtils.hxx>
#include <baseUpgradeAnalysis.hxx>

#include "UpgradeReconUtils/UpgradeBaseReconUtils.hxx"
#include "UpgradeReconUtils/UpgradeSFGdEdXUtils.hxx"
#include <UpgradeUtils/UpgradeBaseSelectionUtils.hxx>

#include "ToyBoxSFGCrossing.hxx"
#include "sfgCrossingSelection.hxx"
#include "sfgCrossingUtils.hxx"

class sfgCrossingControlSamples: public baseUpgradeAnalysis{

public:

  sfgCrossingControlSamples(AnalysisAlgorithm *ana = NULL);
  virtual ~sfgCrossingControlSamples(){};

  // --------------------------------------------------
  // Mandatory functions

  // General initialization
  bool Initialize();

  // Define selection
  void DefineSelections();

  // Define corrections and systematics
  void DefineCorrections();
  void DefineSystematics();

  // Define configurations
  void DefineConfigurations();
  void FillConfigTree();
  void FillCategories();

  // Define and fill micro tree
  void DefineMicroTrees(bool addBase = true);
  void FillMicroTrees(bool addBase = true);
  void FillToyVarsInMicroTrees(bool addBase = true);

  // Define and fill truth tree
  void DefineTruthTree();
  bool CheckFillTruthTree(const AnaTrueVertex& vtx);
  void FillTruthTree(const AnaTrueVertex& vtx);

  const ToyBoxSFGCrossing& box() const {return static_cast<const ToyBoxSFGCrossing&>(boxB());}

  // --------------------------------------------------

  // Variables to be saved in the micro tree and truth tree
  // overall: matched* is from manual matching, seletrk* is from global recon
  //          ana tree has true info in truetrk based on selected track truth 
  //          (backtraced from reco). for completeness: in contrast the
  //          truth tree has true info in truetrk_* taking the true primary
  //          particle (assuming cosmic muon for the name)

  enum enumStandardMicroTrees_sfgCrossingControlSamples{

    truetrk_pdg = baseUpgradeAnalysis::enumStandardMicroTreesLast_baseUpgradeAnalysis + 1,
    truetrk_inip,
    truetrk_inipos,
    truetrk_inidir,
    truetrk_finpos,

    true_ntracks,
    truetrk_hatp,
    truetrk_sfgp,

    truetrk_sfg_inipos,
    truetrk_sfg_finpos,
    truetrk_crossing_sfg_inidir,
    truetrk_crossing_sfg_findir,
    truetrk_sfgstop,

    truetrk_ndetcross,
    truetrk_ntof,
    truetrk_crossing_sum,
    truetrk_crossing_that,
    truetrk_crossing_bhat,
    truetrk_crossing_tpc,
    truetrk_crossing_p0d,
    truetrk_crossing_tof,
    truetrk_crossing_det1,
    truetrk_crossing_det1_inip,
    truetrk_crossing_det1_exip,
    truetrk_crossing_det1_inipos,
    truetrk_crossing_det1_finpos,
    truetrk_crossing_det1_len,
    truetrk_crossing_det1_detenum,

    truetrk_crossing_that_inip,
    truetrk_crossing_that_exip,
    truetrk_crossing_that_inipos,
    truetrk_crossing_that_finpos,
    truetrk_crossing_that_inidir,
    truetrk_crossing_that_findir,
    truetrk_crossing_bhat_inip,
    truetrk_crossing_bhat_exip,
    truetrk_crossing_bhat_inipos,
    truetrk_crossing_bhat_finpos,
    truetrk_crossing_bhat_inidir,
    truetrk_crossing_bhat_findir,

    truetrk_crossing_proj_bhatthat_inipos,
    truetrk_crossing_proj_bhatthat_finpos,
    truetrk_crossing_proj_bhatthat_pos,
    truetrk_crossing_proj_bhatthat_dir,
    truetrk_crossing_proj_thatbhat_inipos,
    truetrk_crossing_proj_thatbhat_finpos,
    truetrk_crossing_proj_thatbhat_pos,
    truetrk_crossing_proj_thatbhat_dir,

    truetrk_crossing_det2,
    truetrk_crossing_det2_inip,
    truetrk_crossing_det2_exip,
    truetrk_crossing_det2_inipos,
    truetrk_crossing_det2_finpos,
    truetrk_crossing_det2_len,
    truetrk_crossing_det2_detenum,
    truetrk_crossing_sfg,
    truetrk_crossing_sfg_inip,
    truetrk_crossing_sfg_exip,
    truetrk_crossing_sfg_inipos,
    truetrk_crossing_sfg_finpos,
    truetrk_crossing_sfg_len,
    truetrk_crossing_all_detenums,
    truetrk_crossing_all_tofenums,

    // Reco in ana tree - event
    event_nsfgobj,
    event_sfgobj_time,
    event_nsfgtpcobj,
    event_nsfghatobj,

    // Reco information in main track
    // TODO clear out what is not used
    seletrk_inipos,
    seletrk_inip,
    seletrk_inidir,
    seletrk_vertangle,
    seletrk_finpos,

    seletrk_that_ymin,
    seletrk_bhat_ymax,
    seletrk_that_inipos,
    seletrk_that_finpos,
    seletrk_that_inidir,
    seletrk_that_findir,
    seletrk_that_inip,
    seletrk_bhat_inipos,
    seletrk_bhat_finpos,
    seletrk_bhat_inidir,
    seletrk_bhat_findir,
    seletrk_bhat_inip,
    seletrk_tpc1_inip,
    seletrk_tpc1_inipos,
    seletrk_tpc1_finpos,
    seletrk_that_nnode,
    seletrk_that_pid,
    seletrk_that_pullmu,
    seletrk_that_pullele,
    seletrk_that_pullp,
    seletrk_that_pullpi,
    seletrk_that_pullk,
    seletrk_bhat_nnode,
    seletrk_bhat_pid,
    seletrk_bhat_pullmu,
    seletrk_bhat_pullele,
    seletrk_bhat_pullp,
    seletrk_bhat_pullpi,
    seletrk_bhat_pullk,
    seletrk_tpc1_nnode,
    seletrk_hat_llh,

    seletrk_proj_bhatthat_inipos,
    seletrk_proj_bhatthat_finpos,
    seletrk_proj_bhatthat_pos,
    seletrk_proj_bhatthat_dir,
    seletrk_proj_bhatthat_flag,

    seletrk_proj_thatbhat_inipos,
    seletrk_proj_thatbhat_finpos,
    seletrk_proj_thatbhat_pos,
    seletrk_proj_thatbhat_dir,
    seletrk_proj_thatbhat_flag,



    seletrk_proj_bhatthat_inipos_loc,
    seletrk_proj_bhatthat_finpos_loc,
    seletrk_proj_bhatthat_pos_loc,
    seletrk_proj_bhatthat_dir_loc,
    seletrk_proj_bhatthat_loc_flag,

    seletrk_proj_thatbhat_inipos_loc,
    seletrk_proj_thatbhat_finpos_loc,
    seletrk_proj_thatbhat_pos_loc,
    seletrk_proj_thatbhat_dir_loc,
    seletrk_proj_thatbhat_loc_flag,


    seletrk_ntofseg, // nr tof segments on the main track
    seletrk_tof_timeA,
    seletrk_tof_timeB,
    seletrk_tof_detenumA,
    seletrk_tof_detenumB,

    seletrk_nsfgseg,
    seletrk_sfg_inipos,
    seletrk_sfg_finpos,
    seletrk_sfg_inipos_loc,
    seletrk_sfg_finpos_loc,
    seletrk_sfg_inidir_loc,
    seletrk_sfg_findir_loc,
    seletrk_sfginidir,
    seletrk_sfgfindir,
    seletrk_sfglen,
    seletrk_sfglen_from_nodes,
    seletrk_sfgedep,
    seletrk_sfgedep_sum,
    seletrk_sfgtime,

    seletrk_nsfghit,
    seletrk_sfghit_pos,
    seletrk_sfghit_charge,

    seletrk_nsfgnode,
    seletrk_sfgnode_nr,
    seletrk_sfgnode_pos,
    seletrk_sfgnode_edepo,
    seletrk_sfgnode_edepo_smooth,

    // manually matched segments
    matched_sfg_edep_sum,
    matched_momloss, // momentum loss in the sfg calc from (ha)tpc
    matched_eneloss, // corresponding energy loss assuming muon

    matched_sfgnode_nr,
    matched_sfgnode_pos,
    matched_sfgnode_edepo,
    matched_sfgnode_edepo_smooth,
    matched_sfg_inip,
    matched_sfg_inipos,
    matched_sfg_finpos,
    matched_sfg_inidir,
    matched_sfg_findir,

    matched_subdet1_inip,
    matched_subdet2_inip,
    matched_subdet1_inipos,
    matched_subdet2_inipos,
    matched_subdet1_finpos,
    matched_subdet2_finpos,

    // and corresponding vector lengths
    nmatched, nmatchsfg,
    nsfgnodes_matched,
    nmatch_subdet1, nmatch_subdet2,

    matched_sfg_subdet1_seg_d1,
    matched_sfg_subdet1_seg_d2,
    matched_sfg_subdet1_seg_angle,
    matched_sfg_subdet2_seg_d1,
    matched_sfg_subdet2_seg_d2,
    matched_sfg_subdet2_seg_angle,

    // Truth in truth tree
    // now have the same name as in truth part of micro tree
    enumStandardMicroTreesLast_sfgCrossingControlSamples

  };

private:

  // Fill micro tree, reconstruction information
  void FillMicroTreeRecon();
  // Fill micro tree, truth information
  void FillMicroTreeTrue();

  // Fill SFG hits and nodes
  void FillSFGHitsAndNodes(AnaTrackB *track);
  bool SaveSFGHits;
  bool SaveSFGNodes;
  bool SaveAligned;

};

#endif

