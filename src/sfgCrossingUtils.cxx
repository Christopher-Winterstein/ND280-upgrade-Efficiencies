#include "sfgCrossingUtils.hxx"

#ifndef M_PI
#define M_PI 3.141593
#endif

// --------------------------------
// ---- Selection utils ----
// --------------------------------

// Helper: compute the Euclidean norm of a 3D vector.
float magnitude(float vec[3]) {
    return std::sqrt(vec[0]*vec[0] + vec[1]*vec[1] + vec[2]*vec[2]);
}

// Helper: compute the dot product of two 3D vectors.
float dotProduct(float vec1[3], float vec2[3]) {
    return vec1[0]*vec2[0] + vec1[1]*vec2[1] + vec1[2]*vec2[2];
}

// Calculate angle between two vectors
//**************************************************
float SFGCrossingSelectionUtils::calculateAngle(float vec1[3], float vec2[3]) {
//**************************************************

    float mag1 = magnitude(vec1);
    float mag2 = magnitude(vec2);
    if (mag1 == 0.0f || mag2 == 0.0f)
        return 0.0f;
    
    float cosTheta = dotProduct(vec1, vec2) / (mag1 * mag2);
    // Clamp due to numerical precision issues.
    if (cosTheta > 1.0f) cosTheta = 1.0f;
    if (cosTheta < -1.0f) cosTheta = -1.0f;
    return cosTheta;
}


// Check if two vectors are aligned within a given threshold (in degrees).
//**************************************************
bool SFGCrossingSelectionUtils::checkDirectionAlignment(float vec1[3], float vec2[3], float angle_max) {
//**************************************************
  
    // check directions are valid
    if (vec1[0] == -999.0 && vec1[1] == -999.0 && vec1[2] == -999.0)
        return false;
    if (vec2[0] == -999.0 && vec2[1] == -999.0 && vec2[2] == -999.0)
        return false;


    // calculate angles
    float cosTheta = calculateAngle(vec1,vec2);
    float angle = std::acos(cosTheta);
    bool matched =  angle < angle_max*180/M_PI;
    
    // allow the direction to be off by 180deg
    // ie start and end point mistaken by reconstruction
    angle = std::acos(-cosTheta);
    matched = matched || angle < angle_max*180/M_PI;
    return matched;
}

// Helper function to compute the length of a particle track from its positions.
//**************************************************
float SFGCrossingSelectionUtils::getLength(std::shared_ptr<AnaParticleMomB> p) {
//**************************************************
    float dx = p->PositionEnd[0] - p->PositionStart[0];
    float dy = p->PositionEnd[1] - p->PositionStart[1];
    float dz = p->PositionEnd[2] - p->PositionStart[2];
    return std::sqrt(dx*dx + dy*dy + dz*dz);
}

// Function to sort a vector of AnaParticleB objects by their length.
//**************************************************
void SFGCrossingSelectionUtils::sortByLength(std::vector<std::shared_ptr<AnaParticleMomB>> particles) {
//**************************************************
    std::sort(particles.begin(), particles.end(),
        [](const std::shared_ptr<AnaParticleMomB> a, const std::shared_ptr<AnaParticleMomB> b) {
            return getLength(a) < getLength(b);
        });
}

// Compute the perpendicular distance from point Q to the infinite line defined
// by a point P and direction vector d.
//**************************************************
float SFGCrossingSelectionUtils::distanceToLine(float P[3], float d[3], float Q[3]) {
//**************************************************

    // Normalize the direction vector.
    float dMag = magnitude(d);
    float dNorm[3] = { d[0] / dMag, d[1] / dMag, d[2] / dMag };

    // Distance from P to Q:  end point of first seg (P) to start point of second seg (Q)
    float v[3] = { Q[0] - P[0], Q[1] - P[1], Q[2] - P[2] };

    // dot product with the normalised direction of the first seg 
    float projLength = dotProduct(v, dNorm);

    // calculate the component of v that is orthogonal to d
    // for that, first calculate the parallel component (projection on d) and then subtract
    float proj[3] = { projLength * dNorm[0], projLength * dNorm[1], projLength * dNorm[2] };
    float diff[3] = { v[0] - proj[0], v[1] - proj[1], v[2] - proj[2] };
    return magnitude(diff);
}

// Check whether the positional lines (from start to end positions)
// of two particles are collinear. This function verifies two things:
// 1. The lines defined by each particle's start and end points are parallel,
//    using the same angular threshold as for the directional check.
// 2. Both of particle2's endpoints lie within the specified positional tolerance
//    of particle1's line.
//**************************************************
bool SFGCrossingSelectionUtils::checkPositionAlignment(float pos1Start[3], float pos1End[3], float pos2Start[3], float pos2End[3], float positionTolerance) {
//**************************************************

    // check positions are valid
    if (pos1Start[0] == -999.0 && pos1Start[1] == -999.0 && pos1Start[2] == -999.0)
        return false;
    if (pos1End[0] == -999.0 && pos1End[1] == -999.0 && pos1End[2] == -999.0)
        return false;
    if (pos2Start[0] == -999.0 && pos2Start[1] == -999.0 && pos2Start[2] == -999.0)
        return false;
    if (pos2End[0] == -999.0 && pos2End[1] == -999.0 && pos2End[2] == -999.0)
        return false;


    // Compute direction vectors for the position lines.
    float line1[3] = { pos1End[0] - pos1Start[0],
                       pos1End[1] - pos1Start[1],
                       pos1End[2] - pos1Start[2] };
    
    float line2[3] = { pos2End[0] - pos2Start[0],
                       pos2End[1] - pos2Start[1],
                       pos2End[2] - pos2Start[2] };

    // Check that both of particle2's position points lie close to particle1's line. 
    float distStart = distanceToLine(pos1Start, line1, pos2Start);
    float distEnd   = distanceToLine(pos1Start, line1, pos2End);
    
    // Require the start OR the end point to be close enough 
    bool check_start =  (distStart <= positionTolerance || distEnd <= positionTolerance);

    // if the first segment is not correctly oriented, test end point instead
    distStart = distanceToLine(pos1End, line1, pos2Start);
    distEnd   = distanceToLine(pos1End, line1, pos2End);

    bool check_end =  (distStart <= positionTolerance || distEnd <= positionTolerance);

    return check_start || check_end;
}

//**************************************************
bool SFGCrossingSelectionUtils::SubdetSegmentsAligned(AnaParticleB* p1, AnaParticleB* p2, float angle_max, float dist_max) {
//**************************************************

    // check if the second particle has start or end direction within a 
    // certain angle alpha_max (degrees)  from the first segment direction (start or end)
    // and if the start or end position have a maximal orthogonal offset of dist_max (mm)

    // no kink > alpha at possible connection points
    bool directionAligned =
         checkDirectionAlignment(p1->DirectionStart, p2->DirectionStart, angle_max) ||
         checkDirectionAlignment(p1->DirectionStart, p2->DirectionEnd,   angle_max) ||
         checkDirectionAlignment(p1->DirectionEnd,   p2->DirectionStart, angle_max) ||
         checkDirectionAlignment(p1->DirectionEnd,   p2->DirectionEnd,   angle_max);

    // both are roughly on a line
    bool positionAligned = checkPositionAlignment(p1->PositionStart, p1->PositionEnd,
                                                  p2->PositionStart, p2->PositionEnd,
                                                  dist_max);

    return positionAligned && directionAligned;

}

// --------------------------------
// ---- Selection steps ----
// --------------------------------

//********************************************************************
bool SFGCrossingSelectionSteps::FindMainTrkCut::Apply(AnaEventC& eventC, ToyBoxB& boxB) const{
//********************************************************************

  // Cast the event into AnaEventB
  AnaEventB *eventB = static_cast<AnaEventB*>(&eventC);

  // Cast the box into ToyBoxSFGCrossing
  ToyBoxSFGCrossing *box = static_cast<ToyBoxSFGCrossing*>(&boxB);

  // Initialize variables
  box->MainTrack = NULL;

  // Find the track that uses the sfgd and has highest mom of all
  // this assums good global reconstruction and matching for this to 
  // actually represent the main track := global track with highest mom,
  // but the cut returns true as long as something was found in the sfgd
  EventBoxB* event_box = eventB->EventBoxes[EventBoxId::kEventBoxTracker];
  EventBoxTracker::RecObjectGroupEnum group_id = EventBoxTracker::kTracksWithSFG;
  AnaRecObjectC** tracks = event_box->RecObjectsInGroup[group_id];
  int ntracks = event_box->nRecObjectsInGroup[group_id];

  if (ntracks<1) return false;
  float max_momentum = {-999};
  float max_seg_length = {-999};

  int count_sfg =0;

  for(int itrk = 0; itrk < ntracks; itrk++){

      AnaTrackB *track = static_cast<AnaTrackB*>(tracks[itrk]);

      if(!track) continue;

      //if (anaUtils::TrackUsesOnlyDet(*track,SubDetId::kSFG)) continue;

      if (anaUtils::TrackUsesDet(*track,SubDetId::kSFG)) {
          count_sfg++;
          float sfg_inipos[3];
          float sfg_finpos[3];
          UpgradeBaseSelectionUtils::GetSubDetIniPos(track,SubDetId::kSFG,sfg_inipos);
          AnaParticleB *det_seg = anaUtils::GetSegmentInDet(*track,SubDetId::kSFG);

          if(track->GetIsFlipped()){
            for(int i = 0; i < 3; i++) sfg_finpos[i] = det_seg->PositionStart[i];
          }
          else{
            for(int i = 0; i < 3; i++) sfg_finpos[i] = det_seg->PositionEnd[i];
          }
        
          // define main track as the one with highest mom
          // TODO test again incldue muon PID
          if (track->Momentum > max_momentum) {
             max_momentum = track->Momentum;
             box->MainTrack = track;
          }

          /*
          // alternative method based on longest track segment used by Haowei
          // maybe add parameter to chose whcih method without recompiling
          float seg_length = (sfg_finpos[0] - sfg_inipos[0])*(sfg_finpos[0] - sfg_inipos[0])+(sfg_finpos[1] - sfg_inipos[1])*(sfg_finpos[1] - sfg_inipos[1])+(sfg_finpos[2] - sfg_inipos[2])*(sfg_finpos[2] - sfg_inipos[2]);

         if (seg_length >  max_seg_length) {
             max_seg_length = seg_length;

             box->MainTrack = track;
         }
         */
      }
  }
  // temporary complexity cut to include only events with less than 50 tracks
  if (count_sfg>50) return false;

  if(box->MainTrack) return true;

  return false;

}

//**************************************************
bool SFGCrossingSelectionSteps::GlobalTrackSegInSubdetCut::Apply(AnaEventC& eventC, ToyBoxB& boxB) const {
//**************************************************

  // Cast the box into ToyBoxSFGCrossing
  ToyBoxSFGCrossing *box = static_cast<ToyBoxSFGCrossing*>(&boxB);

  if (!box->MainTrack) return false;

  // Check if main track uses the required detector 
  return anaUtils::TrackUsesDet(*(box->MainTrack),_det);

}


//**************************************************
bool SFGCrossingSelectionSteps::TrackSegInSubdetCut::Apply(AnaEventC& eventC, ToyBoxB& boxB) const {
//**************************************************

  // Cast the event into AnaEventB
  AnaEventB *eventB = static_cast<AnaEventB*>(&eventC);

  AnaParticleB* selParticles[MAXNPARTICLES]; 

  return anaUtils::GetAllParticlesUsingDet(*eventB, _det, selParticles) > 0;

}

//**************************************************
bool SFGCrossingSelectionSteps::NoSubDetSegInLineWithSFGSegCut::Apply(AnaEventC& eventC, ToyBoxB& boxB) const {
//**************************************************

  // Cast the event into AnaEventB
  AnaEventB *eventB = static_cast<AnaEventB*>(&eventC);

  bool no_matched_found = true;
  AnaParticleB* sfgParticles[MAXNPARTICLES]; 
  int nsfg =  anaUtils::GetAllParticlesUsingDet(*eventB, SubDetId::kSFG, sfgParticles);

  // check matching of all particles of a given subdet w all sfg segments
  for (int it = 0; it < eventB->nParticles; it++) {

      AnaParticleB* particle = eventB->Particles[it];
      if (!particle) continue;

      // only look at particles of interest - want to check matching with _det
      if (!anaUtils::ParticleUsesDet(*particle,_det)) continue;

      if (SubDetId::GetDetectorUsed(particle->Detector, _det)) {

          AnaParticleMomB* mom_particle = dynamic_cast<AnaParticleMomB*>(particle);
          if (!mom_particle) continue;
          
          // push back all matched sfg segments to a vector
          for (int n=0; n<nsfg; n++) {
              if (SFGCrossingSelectionUtils::SubdetSegmentsAligned(sfgParticles[n], particle,20,200)) {
                  no_matched_found = false;
                  AnaParticleMomB* sfg_mom_particle = dynamic_cast<AnaParticleMomB*>(sfgParticles[n]);
              }
          }

      }
  }

  return no_matched_found;

}

//**************************************************
bool SFGCrossingSelectionSteps::FindSubDetSegInLineWithSFGSegCut::Apply(AnaEventC& eventC, ToyBoxB& boxB) const {
//**************************************************

  // Cast the event into AnaEventB
  AnaEventB *eventB = static_cast<AnaEventB*>(&eventC);

  // Cast the box into ToyBoxSFGCrossing
  ToyBoxSFGCrossing* box;
  if (_savetobox)
    box = static_cast<ToyBoxSFGCrossing*>(&boxB);

  bool matched = false;
  AnaParticleB* sfgParticles[MAXNPARTICLES]; 
  int nsfg =  anaUtils::GetAllParticlesUsingDet(*eventB, SubDetId::kSFG, sfgParticles);

  // check matching of all particles of a given subdet w all sfg segments
  for (int it = 0; it < eventB->nParticles; it++) {

      AnaParticleB* particle = eventB->Particles[it];
      if (!particle) continue;

      // only look at particles of interest - want to check matching with _det
      if (!anaUtils::ParticleUsesDet(*particle,_det)) continue;

      if (SubDetId::GetDetectorUsed(particle->Detector, _det)) {

          AnaParticleMomB* mom_particle = dynamic_cast<AnaParticleMomB*>(particle);
          if (!mom_particle) continue;
          
          // a vector for all sfg segments aligned with _det segment
          std::vector<std::shared_ptr<AnaParticleMomB>> sfg_cands = {};

          // push back all matched sfg segments to a vector
          for (int n=0; n<nsfg; n++) {
              if (SFGCrossingSelectionUtils::SubdetSegmentsAligned(sfgParticles[n], particle,20,200)) {
                  matched = true;
                  if (!_savetobox)
                      break;
                  AnaParticleMomB* sfg_mom_particle = dynamic_cast<AnaParticleMomB*>(sfgParticles[n]);
                  // push back tuple with sfg seg, matched seg
                  sfg_cands.emplace_back(std::shared_ptr<AnaParticleMomB>(sfg_mom_particle->Clone()));
              }
          }

          if (!_savetobox)
              continue;
          // order sfg cands by length to have the most reliable 
          // direction in the first entry
          SFGCrossingSelectionUtils::sortByLength(sfg_cands);

          // if size of matched sfg seg vector > 0 push back the segment match as tuple
          if (sfg_cands.size() > 0) { 
            std::tuple<std::vector<std::shared_ptr<AnaParticleMomB>>,std::shared_ptr<AnaParticleMomB>> tuple =  std::make_tuple(
                              sfg_cands,
                              std::shared_ptr<AnaParticleMomB>(mom_particle->Clone())
                            );
            box->MatchCandSFG_Subdet1.emplace_back(tuple);

          }
      }
  }

  return matched;

}

//**************************************************
bool SFGCrossingSelectionSteps::FindDoubleAlignedSFGSegCut::Apply(AnaEventC& eventC, ToyBoxB& boxB) const {
//**************************************************

  AnaEventB *eventB = static_cast<AnaEventB*>(&eventC);
  ToyBoxSFGCrossing *box = static_cast<ToyBoxSFGCrossing*>(&boxB);

  bool double_matched = false;

  std::vector<std::tuple<std::vector<std::shared_ptr<AnaParticleMomB>>,std::shared_ptr<AnaParticleMomB>>> candidates;
  candidates = box->MatchCandSFG_Subdet1;

  // check if an sfg-detA matched segment also matches with detB
  for (int it = 0; it < eventB->nParticles; it++) {

      AnaParticleB* particle = eventB->Particles[it];
      if (!particle) continue;

      if (SubDetId::GetDetectorUsed(particle->Detector, _detB)) {
          for (int n=0; n<candidates.size(); n++) {

              std::vector<std::shared_ptr<AnaParticleMomB>> sfg_cands = std::get<0>(candidates[n]);
              // sfg list ordered by length - first should have best dir prec
              std::shared_ptr<AnaParticleMomB> sfg_cand = sfg_cands[0]; 
              std::shared_ptr<AnaParticleMomB> other_cand = std::get<1>(candidates[n]);
              if (SFGCrossingSelectionUtils::SubdetSegmentsAligned(other_cand.get(), particle,20,200) || SFGCrossingSelectionUtils::SubdetSegmentsAligned(sfg_cand.get(), particle,20,200)) {
                  double_matched = true;
                  AnaParticleMomB* mom_particle = dynamic_cast<AnaParticleMomB*>(particle);
                  if (!mom_particle) continue;
                  std::tuple<std::vector<std::shared_ptr<AnaParticleMomB>>,std::shared_ptr<AnaParticleMomB>,std::shared_ptr<AnaParticleMomB>> tuple = std::make_tuple(sfg_cands, other_cand,std::shared_ptr<AnaParticleMomB>(mom_particle->Clone()));
                  box->MatchCandSFG_Subdet1_Subdet2.emplace_back(tuple);
              }
          }
      }
  }

  return double_matched;

}


//**************************************************
bool SFGCrossingSelectionSteps::TwoTOFModulesActive::Apply(AnaEventC& eventC, ToyBoxB& boxB) const {
//**************************************************

  // Cast the event into AnaEventB and the box into upgrade
  AnaEventB *eventB = static_cast<AnaEventB*>(&eventC);
  ToyBoxUpgrade*box = static_cast<ToyBoxUpgrade*>(&boxB);

  // loop over all tracks with TOF
  if (box->TOFtracks.size() < 0) return false;

  for (auto toftrack : box->TOFtracks) {
    AnaTrackB *track = static_cast<AnaTrackB*>(toftrack);
    int ntof = track->nTOFSegments;

    if (ntof>1) return true;

  }

  return false;

}

//**************************************************
bool SFGCrossingSelectionSteps::GlobalTrackHasTwoTOFSegments::Apply(AnaEventC& eventC, ToyBoxB& boxB) const {
//**************************************************

  // Cast the box into ToyBoxUpgrade to ensure TOF exists
  ToyBoxUpgrade *box = static_cast<ToyBoxUpgrade*>(&boxB);

  // Require a main track
  AnaTrack *track = static_cast<AnaTrack*>(box->MainTrack);
  if (!track) return false;
    
  // Check if more than one TOF segment (no more than two should be possible on a single track)
  int ntof = track->nTOFSegments;
  return ntof > 1;

}

//**************************************************
bool SFGCrossingSelectionSteps::TrackDirectionFromTOFAlongPosX::Apply(AnaEventC& eventC, ToyBoxB& boxB) const {
//**************************************************

  AnaEventB *eventB = static_cast<AnaEventB*>(&eventC);
  ToyBoxSFGCrossing *box = static_cast<ToyBoxSFGCrossing*>(&boxB);

  // If there are no 2 TOF objects to compare, return false
  if(box->MainTrack){

    AnaTrack *track = static_cast<AnaTrack*>(box->MainTrack);

    int ntof = track->nTOFSegments;

    if (ntof<2) return false;
    
    AnaTOFParticle *tof_segA = static_cast<AnaTOFParticle*>(track->TOFSegments[0]);
    AnaTOFParticle *tof_segB = static_cast<AnaTOFParticle*>(track->TOFSegments[1]);
            
    if (!tof_segA || !tof_segB) return false;

    float posA = tof_segA->PositionStart[0];
    float posB = tof_segB->PositionStart[0];
    float timeA = tof_segA->PositionStart[3];
    float timeB = tof_segB->PositionStart[3];

    // default behaviour if they are identical: return false
    if (posA == posB) return false;
    if (timeA == timeB) return false;

    // Determine which hit has lower x
    if (posA < posB) {
        // if pos of A before B, then track is along pos if also the time of A is before B
        return timeA < timeB;  
    } else {
        // reverse case
        return timeB > timeA;
    }

  }

  return false;

}

//**************************************************
bool SFGCrossingSelectionSteps::TrackDirectionFromTOFAlongPosY::Apply(AnaEventC& eventC, ToyBoxB& boxB) const {
//**************************************************

  AnaEventB *eventB = static_cast<AnaEventB*>(&eventC);
  ToyBoxSFGCrossing *box = static_cast<ToyBoxSFGCrossing*>(&boxB);

  bool timeAbeforeB = false;
  float timeA = -999;
  float timeB = -999;

  // If there are no 2 TOF objects to compare, return false
  if(box->MainTrack){

    AnaTrack *track = static_cast<AnaTrack*>(box->MainTrack);

    int ntof = track->nTOFSegments;

    if (ntof<2) return false;
    
    AnaTOFParticle *tof_segA = static_cast<AnaTOFParticle*>(track->TOFSegments[0]);
    AnaTOFParticle *tof_segB = static_cast<AnaTOFParticle*>(track->TOFSegments[1]);
            
    if (!tof_segA || !tof_segB) return false;

    float posA = tof_segA->PositionStart[1];
    float posB = tof_segB->PositionStart[1];
    float timeA = tof_segA->PositionStart[3];
    float timeB = tof_segB->PositionStart[3];

    // default behaviour if they are identical: return false
    if (posA == posB) return false;
    if (timeA == timeB) return false;

    // Determine which hit has lower y
    if (posA < posB) {
        // if pos of A before B, then track is along pos if also the time of A is before B
        return timeA < timeB;  
    } else {
        // reverse case
        return timeB > timeA;
    }

  }

  return false;

}

//**************************************************
bool SFGCrossingSelectionSteps::TrackDirectionFromTOFAlongPosZ::Apply(AnaEventC& eventC, ToyBoxB& boxB) const {
//**************************************************

  AnaEventB *eventB = static_cast<AnaEventB*>(&eventC);
  ToyBoxSFGCrossing *box = static_cast<ToyBoxSFGCrossing*>(&boxB);

  bool timeAbeforeB = false;
  float timeA = -999;
  float timeB = -999;

  // If there are no 2 TOF objects to compare, return false
  if(box->MainTrack){

    AnaTrack *track = static_cast<AnaTrack*>(box->MainTrack);

    int ntof = track->nTOFSegments;

    if (ntof<2) return false;
    
    AnaTOFParticle *tof_segA = static_cast<AnaTOFParticle*>(track->TOFSegments[0]);
    AnaTOFParticle *tof_segB = static_cast<AnaTOFParticle*>(track->TOFSegments[1]);
            
    if (!tof_segA || !tof_segB) return false;

    float posA = tof_segA->PositionStart[2];
    float posB = tof_segB->PositionStart[2];
    float timeA = tof_segA->PositionStart[3];
    float timeB = tof_segB->PositionStart[3];

    // default behaviour if they are identical: return false
    if (posA == posB) return false;
    if (timeA == timeB) return false;

    // Determine which hit has lower z
    if (posA < posB) {
        // if pos of A before B, then track is along pos if also the time of A is before B
        return timeA < timeB;  
    } else {
        // reverse case
        return timeB > timeA;
    }

  }

  return false;

}


//********************************************************************
bool SFGCrossingSelectionSteps::GetRecoStopOrThroughTrackAction::Apply(AnaEventC& eventC, ToyBoxB& boxB) const{
//********************************************************************

  // Cast the event into AnaEventB
  AnaEventB *eventB = static_cast<AnaEventB*>(&eventC);

  // Cast the box into ToyBoxUpgradeStopping
  ToyBoxSFGCrossing *box = static_cast<ToyBoxSFGCrossing*>(&boxB);

  // Check if main track is stopping, if so, fill box->StoppingTrack, else fill box->ThroughGoingTrack
  // Get all tracks with SFGD info
  EventBoxB* event_box = eventB->EventBoxes[EventBoxId::kEventBoxTracker];
  if (!box->MainTrack) return false;

  bool ini_tag = anaUtils::InFiducialVolume(SubDetId::kSFG,box->MainTrack->PositionStart);
  bool fin_tag = anaUtils::InFiducialVolume(SubDetId::kSFG,box->MainTrack->PositionEnd);

  // track is through going if neither start nor eend pos are in sfgd
  if (!ini_tag && !fin_tag)
      box->ThroughGoingTrack = box->MainTrack;

  // save as stopping if one of them true and the other not
  if (!ini_tag && fin_tag)
      box->StoppingTrack = box->MainTrack;
  // if the start is in sfgd and end not, the track direction is wrong
  // Flip the track here to ensure track is coming from outside -> SFG
  if(ini_tag && !fin_tag){
    box->StoppingTrack = box->MainTrack;
    box->StoppingTrack->Flip();

    // SFG hit and node vectors need to be flipped as well
    AnaSFGParticle *sfg_seg = static_cast<AnaSFGParticle*>(box->StoppingTrack->SFGSegments[0]);
    std::reverse(sfg_seg->Hits.begin(),sfg_seg->Hits.end());
    std::reverse(sfg_seg->Nodes.begin(),sfg_seg->Nodes.end());
  }

  return true;
}

//********************************************************************
bool SFGCrossingSelectionSteps::TrackStoppingInSFGFVCut::Apply(AnaEventC& eventC, ToyBoxB& boxB) const{
//********************************************************************

  // Cast the event into AnaEventB
  AnaEventB *eventB = static_cast<AnaEventB*>(&eventC);

  // Cast the box into ToyBoxUpgradeStopping
  ToyBoxSFGCrossing *box = static_cast<ToyBoxSFGCrossing*>(&boxB);

  if (!box->StoppingTrack || !box->MainTrack) return false;

  bool ini_tag = anaUtils::InFiducialVolume(SubDetId::kSFG,box->MainTrack->PositionStart);
  bool fin_tag = anaUtils::InFiducialVolume(SubDetId::kSFG,box->MainTrack->PositionEnd);

  return (ini_tag || fin_tag);

}

//**************************************************
bool SFGCrossingSelectionSteps::HATorTPCSegQualityCut::Apply(AnaEventC& eventC, ToyBoxB& boxB) const {
//**************************************************
 
  // Cast the box into ToyBoxUpgradeStopping
  ToyBoxSFGCrossing *box = static_cast<ToyBoxSFGCrossing*>(&boxB);

  if (!box) return false;

  // tracks are filled to the toy box if they pass UpgradeBaseSelectionUtils::HATTrackQualityCheck
  // (same for TPC)
  // so the existence of objects implies at least one passed the quality check
  if (_det == SubDetId::kTopHAT)
     return box->TopHATSegments.size()>0;
  else if (_det == SubDetId::kBottomHAT)
     return box->BotHATSegments.size()>0;
  else if (_det == SubDetId::kTPC1)
     return box->TPCSegments.size()>0;
  else {
      std::cout << "WARNING: HATorTPCSegQualityCut not implemented for subdet id " << SubDetId::GetString(_det) << std::endl;
  }

  return false;

}
