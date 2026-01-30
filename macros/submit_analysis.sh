#!/bin/bash
# Script to run hatTrackingAndMatchingEffPlots3.py in parallel (4 jobs)
#

currdir=$(pwd)

analysisName="Compare_HAT2HAT_fullMC_Data_Bon_4-40_nonewPID_nocathcut"


pathOfOutput="${currdir}/${analysisName}"

mkdir -p ${pathOfOutput}/logs
dirlog="${pathOfOutput}/logs"

mkdir -p ${pathOfOutput}/scripts
dirscript="${pathOfOutput}/scripts"

mkdir -p ${pathOfOutput}/output
scratchdirout="${pathOfOutput}/output"

# Values of M to process
M_VALUES=(0 500 1000 1500 2000)
#M_VALUES=(0)

jobid=0

for M in "${M_VALUES[@]}"; do

    jobname=${analysisName}_MSup${M}
    outfile=${analysisName}_MSup${M}

    scriptfile=${dirscript}/${jobname}.sh

    echo "#!/bin/bash"                         >  ${scriptfile}
    echo ""                                    >> ${scriptfile}
    echo "#SBATCH --mail-type=FAIL"            >> ${scriptfile}
    echo "#SBATCH --partition=htc"             >> ${scriptfile}
    echo "#SBATCH --job-name=${jobname}"       >> ${scriptfile}
    echo "#SBATCH --nodes=1"                   >> ${scriptfile}
    echo "#SBATCH --time=02:00:00"             >> ${scriptfile}
    echo "#SBATCH --mem-per-cpu=4G"             >> ${scriptfile}
    echo "#SBATCH -o ${dirlog}/${jobname}.out" >> ${scriptfile}
    echo "#SBATCH -e ${dirlog}/${jobname}.err" >> ${scriptfile}
    echo ""                                    >> ${scriptfile}

    echo "export PATH=\$HOME/opt/python3.11/bin:\$PATH" >> ${scriptfile}
    echo "export LD_LIBRARY_PATH=\$HOME/opt/libffi/lib:\$HOME/opt/python3.11/lib:\$LD_LIBRARY_PATH" >> ${scriptfile}
    echo "" >> ${scriptfile}

    echo "OUTDIR=${scratchdirout}/${jobname}" >> ${scriptfile}
    echo "mkdir -p \$OUTDIR"                  >> ${scriptfile}
    echo ""                                   >> ${scriptfile}

    #echo "python3 hatTrackingAndMatchingEffPlots_Boff_true.py \\" >> ${scriptfile}
    echo "python3 hatTrackingAndMatchingEffPlots_Boff.py \\" >> ${scriptfile}
    #echo "python3 hatTrackingAndMatchingEffPlots_Bon.py \\" >> ${scriptfile}
    echo "  -M ${M} \\"                                  >> ${scriptfile}
    echo "  -o \$OUTDIR/${outfile} \\"                   >> ${scriptfile}
    #echo "  MC_Boff:/feynman/home/dphp/cw275278/scratch/analysis/newhatTrackingMatching_withTruth_withPID_prod_cosmic-upgrade_muminus_Boff_P0200-6000_LARGER_morestat/newhatTrackingMatching_withTruth_withPID_prod_cosmic-upgrade_muminus_Boff_P0200-6000_LARGER_morestat.root \\" >> ${scriptfile}
    #echo "  MC:/feynman/home/dphp/cw275278/scratch/analysis/hatTrackingMatching_cosmic_upgrade_20degAngle-largerCovering-Boff-muminus/hatTrackingMatching_cosmic_upgrade_20degAngle-largerCovering-Boff-muminus.root \\" >> ${scriptfile}
    #echo "  MC_Bon:/feynman/home/dphp/cw275278/scratch/analysis/hatTrackingMatching_cosmic_upgrade_20degAngle-largerCovering-Bon-0p2_3p0GeV-muminus/hatTrackingMatching_cosmic_upgrade_20degAngle-largerCovering-Bon-0p2_3p0GeV-muminus.root \\" >> ${scriptfile}
    #echo "  Data_18009:/feynman/home/dphp/cw275278/scratch/analysis/Cosmic_Data/sfg_p8v15_Claudia/newhatTrackingMatching_Data_18009_analyzed_PID/output/newhatTrackingMatching_Data_18009_analyzed_PID_0.root \\" >> ${scriptfile}
    #echo "  Data_18094:/feynman/home/dphp/cw275278/scratch/analysis/Cosmic_Data/sfg_p8v15_Claudia/newhatTrackingMatching_Data_18094_analyzed_PID/output/newhatTrackingMatching_Data_18094_analyzed_PID_0.root \\" >> ${scriptfile}
    #echo "  MC_Boff_OneBunch:/feynman/home/dphp/cw275278/scratch/analysis/hatTrackingMatching_withTruth_withPID_prod_cosmic-upgrade_muminus_Boff_P0200-6000_LARGER_morestat_OneBunch/hatTrackingMatching_withTruth_withPID_prod_cosmic-upgrade_muminus_Boff_P0200-6000_LARGER_morestat_OneBunch.root \\" >> ${scriptfile}
    #echo "  Data_18009_OneBunch:/feynman/home/dphp/cw275278/scratch/analysis/Cosmic_Data/sfg_p8v15_Claudia/hatTrackingMatching_Data_18009_analyzed_PID_OneBunch/output/hatTrackingMatching_Data_18009_analyzed_PID_OneBunch_0.root \\" >> ${scriptfile}
    #echo "  Data_18094_OneBunch:/feynman/home/dphp/cw275278/scratch/analysis/Cosmic_Data/sfg_p8v15_Claudia/hatTrackingMatching_Data_18094_analyzed_PID_OneBunch/output/hatTrackingMatching_Data_18094_analyzed_PID_OneBunch_0.root" >> ${scriptfile}
    #echo "  Data_B-off:/feynman/home/dphp/cw275278/scratch/analysis/Cosmic_Data/sfg_p8v15_Claudia/newhatTrackingMatching_Data_Boff_18166_analyzed_PID/output/newhatTrackingMatching_Data_Boff_18166_analyzed_PID_0.root" >> ${scriptfile}
    echo "   MC_HL4-40_full:/feynman/home/dphp/cw275278/scratch/analysis/HL4-40-hatTrackingMatching_HAT2HAT_withTruth_withPID_prod_14-39_cosmic-upgrade_muminus_Bon_P0200-6000_LARGER_lowstat_allPID_dettime_projloc_full/HL4-40-hatTrackingMatching_HAT2HAT_withTruth_withPID_prod_14-39_cosmic-upgrade_muminus_Bon_P0200-6000_LARGER_lowstat_allPID_dettime_projloc_full.root \\" >> ${scriptfile}
    echo "   Data_18009_HL4-40:/feynman/home/dphp/cw275278/scratch/analysis/Cosmic_Data/sfgCrossing_HAT2HAT_HL4-40_p8v17/HL4-40-hatTrackingMatching_HAT2HAT_Data_18009_analyzed_allPID_dettime_projloc/HL4-40-hatTrackingMatching_HAT2HAT_Data_18009_analyzed_allPID_dettime_projloc.root \\" >> ${scriptfile}
    echo "   Data_18094_HL4-40:/feynman/home/dphp/cw275278/scratch/analysis/Cosmic_Data/sfgCrossing_HAT2HAT_HL4-40_p8v17/HL4-40-hatTrackingMatching_HAT2HAT_Data_18094_analyzed_allPID_dettime_projloc/HL4-40-hatTrackingMatching_HAT2HAT_Data_18094_analyzed_allPID_dettime_projloc.root \\" >> ${scriptfile}


    chmod +x ${scriptfile}
    sbatch ${scriptfile}

    let jobid++
done

cd $currdir

