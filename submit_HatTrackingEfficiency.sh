#!/bin/bash
# Script to run Highland2 analysis over Global reco outputs
# 

# /feynman/scratch/dphp/cw275278/analysis

# possible analyses:
# 	- upgradeNumuCC0piAnalysis (Xingyu)
# 	- upgradeNumuCCAnalysis (Daria)

currdir=${pwd}

analysisName="HL4-40-hatTrackingMatching_HAT2HAT_Data_18009_analyzed_allPID_dettime_projloc" # THINK TO CHANGE BELOW AS WELL !
pathOfFiles="/feynman/scratch/dphp/dh269107/data/nd280/cosmic/V17-1439/"
pathOfOutput="/feynman/home/dphp/cw275278/scratch/analysis/Cosmic_Data/sfgCrossing_HAT2HAT_HL4-40_p8v17/${analysisName}"



#analysisName="HL4-40-hatTrackingMatching_HAT2HAT_withTruth_withPID_prod_14-39_cosmic-upgrade_muminus_Bon_P0200-6000_LARGER_lowstat_allPID_dettime_projloc_full" # THINK TO CHANGE BELOW AS WELL !
#pathOfFiles="/feynman/scratch/dphp/cw275278/analysis/Cosmics_MC/prod_14-39_cosmic-upgrade_muminus_Bon_P0200-6000_LARGER_lowstat/output/"
#pathOfOutput="/feynman/scratch/dphp/cw275278/analysis/${analysisName}"

mkdir -p ${pathOfOutput}/logs
dirlog="${pathOfOutput}/logs"
mkdir -p ${pathOfOutput}/scripts
dirscript="${pathOfOutput}/scripts"
mkdir -p ${pathOfOutput}/output
scratchdirout="${pathOfOutput}/output"

#ln -s ${pathOfOutput}${outdirname}/output ${pathOfOutput}${outdirname}/output

# go to files directory
cd $pathOfFiles

let count=0
let jobid=0

find -name "*18009*.root" | while read fname; do
#find -name "*eventAnalysis*.root" | while read fname; do
#find -name "*anal*.root" | while read fname; do
    #echo $fname
    basename="${fname##*/}"
	#echo $basename
	jobname=${analysisName}_${jobid}
	#echo $jobname
	ofile=$(basename "${fname%.*}").root
	#echo $ofile
	outfile=${analysisName}_${jobid}.root
	
	if [ $count -eq 0 ]; then
		echo "#!/bin/bash" >> ${dirscript}/${jobname}.sh
		echo ""		   >> ${dirscript}/${jobname}.sh
		echo "#SBATCH --mail-type=fail" >> ${dirscript}/${jobname}.sh
		echo "#SBATCH --partition=htc" >> ${dirscript}/${jobname}.sh
		echo "#SBATCH --job-name=\"${analysisName}-${jobname}\"" >> ${dirscript}/${jobname}.sh
		echo "#SBATCH --nodes=1" >> ${dirscript}/${jobname}.sh
		echo "#SBATCH --time=02:30:00"  >> ${dirscript}/${jobname}.sh
		echo "#SBATCH --mem-per-cpu=4G" >> ${dirscript}/${jobname}.sh
		echo "#SBATCH -o ${dirlog}/${jobname}.out" >> ${dirscript}/${jobname}.sh
		echo "#SBATCH -e ${dirlog}/${jobname}.err" >> ${dirscript}/${jobname}.sh
		echo ""		  >> ${dirscript}/${jobname}.sh
	fi
 	echo "${pathOfFiles}${ofile}" >> ${dirscript}/${jobname}.txt
	let count++
#	if [ $count -eq 5 ]; then
	if [ $count -eq 1 ]; then
		#echo "POUET"
		echo ""		  >> ${dirscript}/${jobname}.sh
		echo "source /feynman/home/dphp/cw275278/work/nd280-soft/highland2-4.40_prod8v17/setup.sh" >> ${dirscript}/${jobname}.sh
		echo "source /feynman/home/dphp/cw275278/work/nd280-soft/highland2-4.40_prod8v17/sfgCrossingControlSamples_HAT2HAT/bin/setup.sh" >> ${dirscript}/${jobname}.sh
		echo "cd /feynman/home/dphp/cw275278/work/nd280-soft/highland2-4.40_prod8v17/sfgCrossingControlSamples_HAT2HAT/Linux-Rocky_8.5-gcc_12-x86_64/bin" >> ${dirscript}/${jobname}.sh
		echo "" >> ${dirscript}/${jobname}.sh
		echo "./RunSFGCrossingControlSamples.exe -v -o ${scratchdirout}/${outfile} ${dirscript}/${jobname}.txt" >> ${dirscript}/${jobname}.sh
		sbatch ${dirscript}/${jobname}.sh
		let count=0
		let jobid++

	fi

done


cd $currdir

