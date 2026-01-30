export PATH=$HOME/opt/python3.11/bin:$PATH
export LD_LIBRARY_PATH=$HOME/opt/libffi/lib:$HOME/opt/python3.11/lib:$LD_LIBRARY_PATH

for ((i = 0; i<=3000; i+=1000)); 
do   
	OUTDIR=Compare_Data_MC_David_Bon_P1_P2_MSup$i;   
	mkdir -p $OUTDIR;    
	python3 hatTrackingAndMatchingEffPlots3.py     -M $i     -o $OUTDIR/Compare_Data_MC_Boff_P1_P2_MSup$i     MC:hatTrackingMatching_cosmic_upgrade_20degAngle-largerCovering-Bon-0p2_3p0GeV-muminus/hatTrackingMatching_cosmic_upgrade_20degAngle-largerCovering-Bon-0p2_3p0GeV-muminus.root     Data_P1:~/scratch/analysis/Cosmic_Data/sfg_p8v15_Claudia/Data_P1_analyzed_CLAUDIA_NEWNEWGEOM/output/Data_P1_analyzed_CLAUDIA_NEWNEWGEOM_0.root     Data_P2:~/scratch/analysis/Cosmic_Data/sfg_p8v15_Claudia/Data_P2_analyzed_CLAUDIA_NEWNEWGEOM/output/Data_P2_analyzed_CLAUDIA_NEWNEWGEOM_0.root; 

#	OUTDIR=MC_MSup$i;   
#	mkdir -p $OUTDIR;   
#    python3 hatTrackingAndMatchingEffPlots3.py     -M $i     -o $OUTDIR/MC_MSup$i MC:~/scratch/analysis/cosmic-MC_muminus_Bon_P0200-6000_LARGER_CLAUDIA_morestat_NEWNEWGEOM/cosmic-MC_muminus_Bon_P0200-6000_LARGER_CLAUDIA_morestat_NEWNEWGEOM.root
done
