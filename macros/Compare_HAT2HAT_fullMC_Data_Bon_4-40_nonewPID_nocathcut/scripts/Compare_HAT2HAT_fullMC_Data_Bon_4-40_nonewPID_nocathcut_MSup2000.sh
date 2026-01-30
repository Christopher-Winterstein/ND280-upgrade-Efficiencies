#!/bin/bash

#SBATCH --mail-type=FAIL
#SBATCH --partition=htc
#SBATCH --job-name=Compare_HAT2HAT_fullMC_Data_Bon_4-40_nonewPID_nocathcut_MSup2000
#SBATCH --nodes=1
#SBATCH --time=02:00:00
#SBATCH --mem-per-cpu=4G
#SBATCH -o /feynman/home/dphp/cw275278/work/nd280-soft/highland2-4.40_prod8v17/sfgCrossingControlSamples_HAT2HAT/macros/Compare_HAT2HAT_fullMC_Data_Bon_4-40_nonewPID_nocathcut/logs/Compare_HAT2HAT_fullMC_Data_Bon_4-40_nonewPID_nocathcut_MSup2000.out
#SBATCH -e /feynman/home/dphp/cw275278/work/nd280-soft/highland2-4.40_prod8v17/sfgCrossingControlSamples_HAT2HAT/macros/Compare_HAT2HAT_fullMC_Data_Bon_4-40_nonewPID_nocathcut/logs/Compare_HAT2HAT_fullMC_Data_Bon_4-40_nonewPID_nocathcut_MSup2000.err

export PATH=$HOME/opt/python3.11/bin:$PATH
export LD_LIBRARY_PATH=$HOME/opt/libffi/lib:$HOME/opt/python3.11/lib:$LD_LIBRARY_PATH

OUTDIR=/feynman/home/dphp/cw275278/work/nd280-soft/highland2-4.40_prod8v17/sfgCrossingControlSamples_HAT2HAT/macros/Compare_HAT2HAT_fullMC_Data_Bon_4-40_nonewPID_nocathcut/output/Compare_HAT2HAT_fullMC_Data_Bon_4-40_nonewPID_nocathcut_MSup2000
mkdir -p $OUTDIR

python3 hatTrackingAndMatchingEffPlots_Boff.py \
  -M 2000 \
  -o $OUTDIR/Compare_HAT2HAT_fullMC_Data_Bon_4-40_nonewPID_nocathcut_MSup2000 \
   MC_HL4-40_full:/feynman/home/dphp/cw275278/scratch/analysis/HL4-40-hatTrackingMatching_HAT2HAT_withTruth_withPID_prod_14-39_cosmic-upgrade_muminus_Bon_P0200-6000_LARGER_lowstat_allPID_dettime_projloc_full/HL4-40-hatTrackingMatching_HAT2HAT_withTruth_withPID_prod_14-39_cosmic-upgrade_muminus_Bon_P0200-6000_LARGER_lowstat_allPID_dettime_projloc_full.root \
   Data_18009_HL4-40:/feynman/home/dphp/cw275278/scratch/analysis/Cosmic_Data/sfgCrossing_HAT2HAT_HL4-40_p8v17/HL4-40-hatTrackingMatching_HAT2HAT_Data_18009_analyzed_allPID_dettime_projloc/HL4-40-hatTrackingMatching_HAT2HAT_Data_18009_analyzed_allPID_dettime_projloc.root \
   Data_18094_HL4-40:/feynman/home/dphp/cw275278/scratch/analysis/Cosmic_Data/sfgCrossing_HAT2HAT_HL4-40_p8v17/HL4-40-hatTrackingMatching_HAT2HAT_Data_18094_analyzed_allPID_dettime_projloc/HL4-40-hatTrackingMatching_HAT2HAT_Data_18094_analyzed_allPID_dettime_projloc.root \
