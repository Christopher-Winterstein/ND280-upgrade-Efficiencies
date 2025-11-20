import matplotlib.pyplot as plt
import os
import geometry
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from mpl_toolkits.mplot3d import Axes3D
from matplotlib.collections import LineCollection
from mpl_toolkits.mplot3d.art3d import Line3DCollection
import numpy as np
import awkward as ak
from scipy.optimize import curve_fit
from scipy.stats import norm
import trajectories


def nb_segments_SFG(dg,mode,cuts="",display=True, B=0):
    
    # Create the directory if it doesn't exist
    if B == 0:
        type = 'linear'
    else:
        type = 'helix'
    
    os.makedirs(f'/local/home/cw275278/PhD/Codes/Efficacities_momentum/cosmics/mu-/Plots/{type}/{mode}/{cuts}', exist_ok=True)    
    if mode == 'true':
        category = f'truetrk_crossing_sfg'
    if mode == 'reco':
        category = 'seletrk_nsfgseg'
        
    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    Data = dg[category]

    plt.hist(Data,100,histtype='step')
    plt.xlabel(f'Number of {mode} tracks crossing SFGD')
    plt.ylabel('Counts')
    plt.xticks(range(5))
    plt.yscale('log')
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_sfgd_flag_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()    


def pos_study_1D(dg,mode,cuts="",display=True, B=0):

    # Create the directory if it doesn't exist
    if B == 0:
        type = 'linear'
    else:
        type = 'helix'
    
    os.makedirs(f'/local/home/cw275278/PhD/Codes/Efficacities_momentum/cosmics/mu-/Plots/{type}/{mode}/{cuts}', exist_ok=True)
    if mode == 'true':
        category = ['truetrk_crossing_det1', 'truetrk_crossing_sfg', 'truetrk_crossing_det2']
    if mode == 'reco':
        category = [f'seletrk_that', 'seletrk_sfg', 'seletrk_bhat']

    
    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    Data = dg[f'{category[0]}_inipos']
    
    plt.hist(Data,100,histtype='step',label=['X (mm)','Y (mm)','Z (mm)'])
    plt.ylabel('Counts')
    plt.title(f'{category[0]}_inipos')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_{category[0][-4:]}_init_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()


    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    Data = dg[f'{category[0]}_finpos']
    
    plt.hist(Data,100,histtype='step',label=['X (mm)','Y (mm)','Z (mm)'])
    plt.ylabel('Counts')
    plt.title(f'{category[0]}_finpos')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_{category[0][-4:]}_fin_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()

    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    Data = dg[f'{category[1]}_inipos']
    
    plt.hist(Data,100,histtype='step',label=['X (mm)','Y (mm)','Z (mm)'])
    plt.ylabel('Counts')
    plt.title(f'{category[1]}_inipos')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_{category[1][-4:]}_init_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()

    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    Data = dg[f'{category[1]}_finpos']

    plt.hist(Data,100,histtype='step',label=['X (mm)','Y (mm)','Z (mm)'])
    plt.ylabel('Counts')
    plt.title(f'{category[1]}_finpos')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_{category[1][-4:]}_fin_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()

    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    Data = dg[f'{category[2]}_inipos']
    
    plt.hist(Data,100,histtype='step',label=['X (mm)','Y (mm)','Z (mm)'])
    plt.ylabel('Counts')
    plt.title(f'{category[2]}_inipos')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_{category[2][-4:]}_init_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()


    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    Data = dg[f'{category[2]}_finpos']
    
    plt.hist(Data,100,histtype='step',label=['X (mm)','Y (mm)','Z (mm)'])
    plt.ylabel('Counts')
    plt.title(f'{category[2]}_finpos')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_{category[2][-4:]}_fin_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()
    
    
    ################################################################################################################################################################################
    
    
    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    Data = dg[f'{category[0]}_inipos'][:,0]

    plt.axvline(x=geometry.TOPHAT_XC-geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2,label='Detector limits')
    plt.axvline(x=geometry.TOPHAT_XC+geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    plt.hist(Data,100,histtype='step',color='pink')
    plt.xlabel('X (mm)')
    plt.ylabel('Counts')
    plt.title(f'{category[0]}_inipos')
    plt.legend()
    plt.tight_layout()
    
    plt.annotate(f"Mean: {np.mean(Data):.2f}\nStd: {np.std(Data):.2f}",
             xy=(0.05, 0.95), xycoords='axes fraction')
    
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_{category[0][-4:]}_initX_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()

    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    Data = dg[f'{category[0]}_inipos'][:,1]
    
    plt.hist(Data,100,histtype='step',color='pink')
    plt.axvline(x=geometry.TOPHAT_YC-geometry.HAT_HEIGHT/2, color='grey', linestyle='--', linewidth=2,label='Detector limits')
    plt.axvline(x=geometry.TOPHAT_YC+geometry.HAT_HEIGHT/2, color='grey', linestyle='--', linewidth=2)
    plt.xlabel('Y (mm)')
    plt.ylabel('Counts')
    plt.title(f'{category[0]}_inipos')
    plt.legend()
    plt.tight_layout()
    
    plt.annotate(f"Mean: {np.mean(Data):.2f}\nStd: {np.std(Data):.2f}",
             xy=(0.05, 0.95), xycoords='axes fraction')
    
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_{category[0][-4:]}_initY_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()

    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    Data = dg[f'{category[0]}_inipos'][:,2]

    plt.hist(Data,100,histtype='step',color='pink')
    plt.axvline(x=geometry.TOPHAT_ZC-geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2,label='Detector limits')
    plt.axvline(x=geometry.TOPHAT_ZC+geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    plt.xlabel('Z (mm)')
    plt.ylabel('Counts')
    plt.title(f'{category[0]}_inipos')
    plt.legend()
    plt.tight_layout()

    plt.annotate(f"Mean: {np.mean(Data):.2f}\nStd: {np.std(Data):.2f}",
             xy=(0.05, 0.95), xycoords='axes fraction')
        
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_{category[0][-4:]}_initZ_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()



    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    Data = dg[f'{category[0]}_finpos'][:,0]
    
    plt.hist(Data,100,histtype='step',color='red')
    plt.axvline(x=geometry.TOPHAT_XC-geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2,label='Detector limits')
    plt.axvline(x=geometry.TOPHAT_XC+geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    plt.xlabel('X (mm)')
    plt.ylabel('Counts')
    plt.title(f'{category[0]}_finpos')
    plt.legend()
    plt.tight_layout()

    plt.annotate(f"Mean: {np.mean(Data):.2f}\nStd: {np.std(Data):.2f}",
             xy=(0.05, 0.95), xycoords='axes fraction')

    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_{category[0][-4:]}_finX_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()



    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    Data = dg[f'{category[0]}_finpos'][:,1]

    plt.hist(Data,100,histtype='step',color='red')
    plt.axvline(x=geometry.TOPHAT_YC-geometry.HAT_HEIGHT/2, color='grey', linestyle='--', linewidth=2,label='Detector limits')
    plt.axvline(x=geometry.TOPHAT_YC+geometry.HAT_HEIGHT/2, color='grey', linestyle='--', linewidth=2)
    plt.xlabel('Y (mm)')
    plt.ylabel('Counts')
    plt.title(f'{category[0]}_finpos')
    plt.legend()
    plt.tight_layout()

    plt.annotate(f"Mean: {np.mean(Data):.2f}\nStd: {np.std(Data):.2f}",
             xy=(0.05, 0.95), xycoords='axes fraction')

    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_{category[0][-4:]}_finY_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()

    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    Data = dg[f'{category[0]}_finpos'][:,2]
    plt.hist(Data,100,histtype='step',color='red')
    plt.axvline(x=geometry.TOPHAT_ZC-geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2,label='Detector limits')
    plt.axvline(x=geometry.TOPHAT_ZC+geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    plt.xlabel('Z (mm)')
    plt.ylabel('Counts')
    plt.title(f'{category[0]}_finpos')
    plt.legend()
    plt.tight_layout()

    plt.annotate(f"Mean: {np.mean(Data):.2f}\nStd: {np.std(Data):.2f}",
             xy=(0.05, 0.95), xycoords='axes fraction')

    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_{category[0][-4:]}_finZ_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()








    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    Data = dg[f'{category[1]}_inipos'][:,0]
    
    plt.hist(Data,100,histtype='step',color='lightgreen')
    plt.axvline(x=geometry.SFG_XC-geometry.SFG_WIDTH/2, color='grey', linestyle='--', linewidth=2,label='Detector limits')
    plt.axvline(x=geometry.SFG_XC+geometry.SFG_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    plt.xlabel('X (mm)')
    plt.ylabel('Counts')
    plt.title(f'{category[1]}_inipos')
    plt.legend()
    plt.tight_layout()

    plt.annotate(f"Mean: {np.mean(Data):.2f}\nStd: {np.std(Data):.2f}",
             xy=(0.05, 0.95), xycoords='axes fraction')

    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_{category[1][-4:]}_initX_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()

    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    Data = dg[f'{category[1]}_inipos'][:,1]
    
    plt.hist(Data,100,histtype='step',color='lightgreen')
    plt.axvline(x=geometry.SFG_YC-geometry.SFG_HEIGHT/2, color='grey', linestyle='--', linewidth=2,label='Detector limits')
    plt.axvline(x=geometry.SFG_YC+geometry.SFG_HEIGHT/2, color='grey', linestyle='--', linewidth=2)
    plt.xlabel('Y (mm)')
    plt.ylabel('Counts')
    plt.title(f'{category[1]}_inipos')
    plt.legend()
    plt.tight_layout()

    plt.annotate(f"Mean: {np.mean(Data):.2f}\nStd: {np.std(Data):.2f}",
             xy=(0.05, 0.95), xycoords='axes fraction')
    
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_{category[1][-4:]}_initY_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()

    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    Data = dg[f'{category[1]}_inipos'][:,2]
    
    plt.hist(Data,100,histtype='step',color='lightgreen')
    plt.axvline(x=geometry.SFG_ZC-geometry.SFG_LENGTH/2, color='grey', linestyle='--', linewidth=2,label='Detector limits')
    plt.axvline(x=geometry.SFG_ZC+geometry.SFG_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    plt.xlabel('Z (mm)')
    plt.ylabel('Counts')
    plt.title(f'{category[1]}_inipos')
    plt.legend()
    plt.tight_layout()
    
    plt.annotate(f"Mean: {np.mean(Data):.2f}\nStd: {np.std(Data):.2f}",
             xy=(0.05, 0.95), xycoords='axes fraction')
    
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_{category[1][-4:]}_initZ_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()



    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    Data = dg[f'{category[1]}_finpos'][:,0]
    
    plt.hist(Data,100,histtype='step',color='green')
    plt.axvline(x=geometry.SFG_XC-geometry.SFG_WIDTH/2, color='grey', linestyle='--', linewidth=2,label='Detector limits')
    plt.axvline(x=geometry.SFG_XC+geometry.SFG_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    plt.xlabel('X (mm)')
    plt.ylabel('Counts')
    plt.title(f'{category[1]}_finpos')
    plt.legend()
    plt.tight_layout()

    plt.annotate(f"Mean: {np.mean(Data):.2f}\nStd: {np.std(Data):.2f}",
             xy=(0.05, 0.95), xycoords='axes fraction')

    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_{category[1][-4:]}_finX_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()

    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    Data = dg[f'{category[1]}_finpos'][:,1]
    
    plt.hist(Data,100,histtype='step',color='green')
    plt.axvline(x=geometry.SFG_YC-geometry.SFG_HEIGHT/2, color='grey', linestyle='--', linewidth=2,label='Detector limits')
    plt.axvline(x=geometry.SFG_YC+geometry.SFG_HEIGHT/2, color='grey', linestyle='--', linewidth=2)
    plt.xlabel('Y (mm)')
    plt.ylabel('Counts')
    plt.title(f'{category[1]}_finpos')
    plt.legend()
    plt.tight_layout()

    plt.annotate(f"Mean: {np.mean(Data):.2f}\nStd: {np.std(Data):.2f}",
             xy=(0.05, 0.95), xycoords='axes fraction')

    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_{category[1][-4:]}_finY_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()

    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    Data = dg[f'{category[1]}_finpos'][:,2]
    
    plt.hist(Data,100,histtype='step',color='green')
    plt.axvline(x=geometry.SFG_ZC-geometry.SFG_LENGTH/2, color='grey', linestyle='--', linewidth=2,label='Detector limits')
    plt.axvline(x=geometry.SFG_ZC+geometry.SFG_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    plt.xlabel('Z (mm)')
    plt.ylabel('Counts')
    plt.title(f'{category[1]}_finpos')
    plt.legend()
    plt.tight_layout()

    plt.annotate(f"Mean: {np.mean(Data):.2f}\nStd: {np.std(Data):.2f}",
             xy=(0.05, 0.95), xycoords='axes fraction')
    
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_{category[1][-4:]}_finZ_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()



    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    Data = dg[f'{category[2]}_inipos'][:,0]
    
    plt.hist(Data,100,histtype='step',color='cyan')
    plt.axvline(x=geometry.BOTTOMHAT_XC-geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2,label='Detector limits')
    plt.axvline(x=geometry.BOTTOMHAT_XC+geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    plt.xlabel('X (mm)')
    plt.ylabel('Counts')
    plt.title(f'{category[2]}_inipos')
    plt.legend()
    plt.tight_layout()

    plt.annotate(f"Mean: {np.mean(Data):.2f}\nStd: {np.std(Data):.2f}",
             xy=(0.05, 0.95), xycoords='axes fraction')
    
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_{category[2][-4:]}_initX_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()

    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    Data = dg[f'{category[2]}_inipos'][:,1]
    
    plt.hist(Data,100,histtype='step',color='cyan')
    plt.axvline(x=geometry.BOTTOMHAT_YC-geometry.HAT_HEIGHT/2, color='grey', linestyle='--', linewidth=2,label='Detector limits')
    plt.axvline(x=geometry.BOTTOMHAT_YC+geometry.HAT_HEIGHT/2, color='grey', linestyle='--', linewidth=2)
    plt.xlabel('Y (mm)')
    plt.ylabel('Counts')
    plt.title(f'{category[2]}_inipos')
    plt.legend()
    plt.tight_layout()

    plt.annotate(f"Mean: {np.mean(Data):.2f}\nStd: {np.std(Data):.2f}",
             xy=(0.05, 0.95), xycoords='axes fraction')
    
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_{category[2][-4:]}_initY_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()

    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    Data = dg[f'{category[2]}_inipos'][:,2]
    
    plt.hist(Data,100,histtype='step',color='cyan')
    plt.axvline(x=geometry.BOTTOMHAT_ZC-geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2,label='Detector limits')
    plt.axvline(x=geometry.BOTTOMHAT_ZC+geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    plt.xlabel('Z (mm)')
    plt.ylabel('Counts')
    plt.title(f'{category[2]}_inipos')
    plt.legend()
    plt.tight_layout()
    
    plt.annotate(f"Mean: {np.mean(Data):.2f}\nStd: {np.std(Data):.2f}",
             xy=(0.05, 0.95), xycoords='axes fraction')
    
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_{category[2][-4:]}_initZ_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()



    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    Data = dg[f'{category[2]}_finpos'][:,0]
    
    plt.hist(Data,100,histtype='step',color='blue')
    plt.axvline(x=geometry.BOTTOMHAT_XC-geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2,label='Detector limits')
    plt.axvline(x=geometry.BOTTOMHAT_XC+geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    plt.xlabel('X (mm)')
    plt.ylabel('Counts')
    plt.title(f'{category[2]}_finpos')
    plt.legend()
    plt.tight_layout()

    plt.annotate(f"Mean: {np.mean(Data):.2f}\nStd: {np.std(Data):.2f}",
             xy=(0.05, 0.95), xycoords='axes fraction')
    
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_{category[2][-4:]}_finX_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()

    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    Data = dg[f'{category[2]}_finpos'][:,1]

    plt.hist(Data,100,histtype='step',color='blue')
    plt.axvline(x=geometry.BOTTOMHAT_YC-geometry.HAT_HEIGHT/2, color='grey', linestyle='--', linewidth=2,label='Detector limits')
    plt.axvline(x=geometry.BOTTOMHAT_YC+geometry.HAT_HEIGHT/2, color='grey', linestyle='--', linewidth=2)
    plt.xlabel('Y (mm)')
    plt.ylabel('Counts')
    plt.title(f'{category[2]}_finpos')
    plt.legend()
    plt.tight_layout()

    plt.annotate(f"Mean: {np.mean(Data):.2f}\nStd: {np.std(Data):.2f}",
             xy=(0.05, 0.95), xycoords='axes fraction')

    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_{category[2][-4:]}_finY_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()

    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    Data = dg[f'{category[2]}_finpos'][:,2]
    
    plt.hist(Data,100,histtype='step',color='blue')
    plt.axvline(x=geometry.BOTTOMHAT_ZC-geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2,label='Detector limits')
    plt.axvline(x=geometry.BOTTOMHAT_ZC+geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    plt.xlabel('Z (mm)')
    plt.ylabel('Counts')
    plt.title(f'{category[2]}_finpos')
    plt.legend()
    plt.tight_layout()

    plt.annotate(f"Mean: {np.mean(Data):.2f}\nStd: {np.std(Data):.2f}",
             xy=(0.05, 0.95), xycoords='axes fraction')
    
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_{category[2][-4:]}_finZ_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()
        
        
    x_minimal = min(np.concatenate((np.concatenate(([dg[f'{category[k]}_inipos'][:,0] for k in range(len(category))],[dg[f'{category[k]}_finpos'][:,0] for k in range(len(category))])))))
    y_minimal = min(np.concatenate((np.concatenate(([dg[f'{category[k]}_inipos'][:,1] for k in range(len(category))],[dg[f'{category[k]}_finpos'][:,1] for k in range(len(category))])))))
    z_minimal = min(np.concatenate((np.concatenate(([dg[f'{category[k]}_inipos'][:,2] for k in range(len(category))],[dg[f'{category[k]}_finpos'][:,2] for k in range(len(category))])))))
    x_maximal = max(np.concatenate((np.concatenate(([dg[f'{category[k]}_inipos'][:,0] for k in range(len(category))],[dg[f'{category[k]}_finpos'][:,0] for k in range(len(category))])))))
    y_maximal = max(np.concatenate((np.concatenate(([dg[f'{category[k]}_inipos'][:,1] for k in range(len(category))],[dg[f'{category[k]}_finpos'][:,1] for k in range(len(category))])))))
    z_maximal = max(np.concatenate((np.concatenate(([dg[f'{category[k]}_inipos'][:,2] for k in range(len(category))],[dg[f'{category[k]}_finpos'][:,2] for k in range(len(category))])))))
        
        
    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    plt.hist(dg[f'{category[0]}_inipos'][:,0],100,range=(x_minimal,x_maximal),histtype='step',color='pink')
    plt.axvline(x=geometry.TOPHAT_XC-geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2,label='Detector limits')
    plt.axvline(x=geometry.TOPHAT_XC+geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    
    plt.hist(dg[f'{category[0]}_finpos'][:,0],100,range=(x_minimal,x_maximal),histtype='step',color='red')
    plt.axvline(x=geometry.TOPHAT_XC-geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axvline(x=geometry.TOPHAT_XC+geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    
    plt.hist(dg[f'{category[1]}_inipos'][:,0],100,range=(x_minimal,x_maximal),histtype='step',color='lightgreen')
    plt.axvline(x=geometry.SFG_XC-geometry.SFG_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axvline(x=geometry.SFG_XC+geometry.SFG_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    
    plt.hist(dg[f'{category[1]}_finpos'][:,0],100,range=(x_minimal,x_maximal),histtype='step',color='green')
    plt.axvline(x=geometry.SFG_XC-geometry.SFG_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axvline(x=geometry.SFG_XC+geometry.SFG_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    
    plt.hist(dg[f'{category[2]}_inipos'][:,0],100,range=(x_minimal,x_maximal),histtype='step',color='cyan')
    plt.axvline(x=geometry.BOTTOMHAT_XC-geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axvline(x=geometry.BOTTOMHAT_XC+geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    
    plt.hist(dg[f'{category[2]}_finpos'][:,0],100,range=(x_minimal,x_maximal),histtype='step',color='blue')
    plt.axvline(x=geometry.BOTTOMHAT_XC-geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axvline(x=geometry.BOTTOMHAT_XC+geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    
    plt.xlabel('X (mm)')
    plt.ylabel('Counts')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_allX_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()        
        
        
    
    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    plt.hist(dg[f'{category[0]}_inipos'][:,1],100,range=(y_minimal,y_maximal),histtype='step',color='pink')
    plt.axvline(x=geometry.TOPHAT_YC-geometry.HAT_HEIGHT/2, color='grey', linestyle='--', linewidth=2,label='Detector limits')
    plt.axvline(x=geometry.TOPHAT_YC+geometry.HAT_HEIGHT/2, color='grey', linestyle='--', linewidth=2)
    
    plt.hist(dg[f'{category[0]}_finpos'][:,1],100,range=(y_minimal,y_maximal),histtype='step',color='red')
    plt.axvline(x=geometry.TOPHAT_YC-geometry.HAT_HEIGHT/2, color='grey', linestyle='--', linewidth=2)
    plt.axvline(x=geometry.TOPHAT_YC+geometry.HAT_HEIGHT/2, color='grey', linestyle='--', linewidth=2)
    
    plt.hist(dg[f'{category[1]}_inipos'][:,1],100,range=(y_minimal,y_maximal),histtype='step',color='lightgreen')
    plt.axvline(x=geometry.SFG_YC-geometry.SFG_HEIGHT/2, color='grey', linestyle='--', linewidth=2)
    plt.axvline(x=geometry.SFG_YC+geometry.SFG_HEIGHT/2, color='grey', linestyle='--', linewidth=2)
    
    plt.hist(dg[f'{category[1]}_finpos'][:,1],100,range=(y_minimal,y_maximal),histtype='step',color='green')
    plt.axvline(x=geometry.SFG_YC-geometry.SFG_HEIGHT/2, color='grey', linestyle='--', linewidth=2)
    plt.axvline(x=geometry.SFG_YC+geometry.SFG_HEIGHT/2, color='grey', linestyle='--', linewidth=2)
    
    plt.hist(dg[f'{category[2]}_inipos'][:,1],100,range=(y_minimal,y_maximal),histtype='step',color='cyan')
    plt.axvline(x=geometry.BOTTOMHAT_YC-geometry.HAT_HEIGHT/2, color='grey', linestyle='--', linewidth=2)
    plt.axvline(x=geometry.BOTTOMHAT_YC+geometry.HAT_HEIGHT/2, color='grey', linestyle='--', linewidth=2)
    
    plt.hist(dg[f'{category[2]}_finpos'][:,1],100,range=(y_minimal,y_maximal),histtype='step',color='blue')
    plt.axvline(x=geometry.BOTTOMHAT_YC-geometry.HAT_HEIGHT/2, color='grey', linestyle='--', linewidth=2)
    plt.axvline(x=geometry.BOTTOMHAT_YC+geometry.HAT_HEIGHT/2, color='grey', linestyle='--', linewidth=2)
    
    plt.xlabel('Y (mm)')
    plt.ylabel('Counts')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_allY_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()        




    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    plt.hist(dg[f'{category[0]}_inipos'][:,2],100,range=(z_minimal,z_maximal),histtype='step',color='pink')
    plt.axvline(x=geometry.TOPHAT_ZC-geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2,label='Detector limits')
    plt.axvline(x=geometry.TOPHAT_ZC+geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    
    plt.hist(dg[f'{category[0]}_finpos'][:,2],100,range=(z_minimal,z_maximal),histtype='step',color='red')
    plt.axvline(x=geometry.TOPHAT_ZC-geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axvline(x=geometry.TOPHAT_ZC+geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    
    plt.hist(dg[f'{category[1]}_inipos'][:,2],100,range=(z_minimal,z_maximal),histtype='step',color='lightgreen')
    plt.axvline(x=geometry.SFG_ZC-geometry.SFG_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axvline(x=geometry.SFG_ZC+geometry.SFG_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    
    plt.hist(dg[f'{category[1]}_finpos'][:,2],100,range=(z_minimal,z_maximal),histtype='step',color='green')
    plt.axvline(x=geometry.SFG_ZC-geometry.SFG_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axvline(x=geometry.SFG_ZC+geometry.SFG_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    
    plt.hist(dg[f'{category[2]}_inipos'][:,2],100,range=(z_minimal,z_maximal),histtype='step',color='cyan')
    plt.axvline(x=geometry.BOTTOMHAT_ZC-geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axvline(x=geometry.BOTTOMHAT_ZC+geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    
    plt.hist(dg[f'{category[2]}_finpos'][:,2],100,range=(z_minimal,z_maximal),histtype='step',color='blue')
    plt.axvline(x=geometry.BOTTOMHAT_ZC-geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axvline(x=geometry.BOTTOMHAT_ZC+geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    
    plt.xlabel('Z (mm)')
    plt.ylabel('Counts')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_allZ_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()
        





def pos_study_2D(dg,mode,cuts,display,B=0):
    
    # Create the directory if it doesn't exist
    if B == 0:
        type = 'linear'
    else:
        type = 'helix'
    
    os.makedirs(f'/local/home/cw275278/PhD/Codes/Efficacities_momentum/cosmics/mu-/Plots/{type}/{mode}/{cuts}', exist_ok=True)
    if mode == 'true':
        category = ['truetrk_crossing_det1', 'truetrk_crossing_sfg', 'truetrk_crossing_det2']
    if mode == 'reco':
        category = [f'seletrk_that', 'seletrk_sfg', 'seletrk_bhat']


    # Create figure
    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution

    plt.axvline(x=geometry.TOPHAT_XC-geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2,label='Detector limits')
    plt.axvline(x=geometry.TOPHAT_XC+geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axhline(y=geometry.TOPHAT_YC-geometry.HAT_HEIGHT/2, color='grey', linestyle='--', linewidth=2)
    plt.axhline(y=geometry.TOPHAT_YC+geometry.HAT_HEIGHT/2, color='grey', linestyle='--', linewidth=2)
    
    plt.axvline(x=geometry.SFG_XC-geometry.SFG_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axvline(x=geometry.SFG_XC+geometry.SFG_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axhline(y=geometry.SFG_YC-geometry.SFG_HEIGHT/2, color='grey', linestyle='--', linewidth=2)
    plt.axhline(y=geometry.SFG_YC+geometry.SFG_HEIGHT/2, color='grey', linestyle='--', linewidth=2)
    
    plt.axvline(x=geometry.BOTTOMHAT_XC-geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axvline(x=geometry.BOTTOMHAT_XC+geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axhline(y=geometry.BOTTOMHAT_YC-geometry.HAT_HEIGHT/2, color='grey', linestyle='--', linewidth=2)
    plt.axhline(y=geometry.BOTTOMHAT_YC+geometry.HAT_HEIGHT/2, color='grey', linestyle='--', linewidth=2)

    plt.scatter(dg[f'{category[0]}_finpos'][:,0],dg[f'{category[0]}_finpos'][:,1],s=1,c='red',label='det1 final')
    plt.scatter(dg[f'{category[0]}_inipos'][:,0],dg[f'{category[0]}_inipos'][:,1],s=1,c='pink',label='det1 initial')
    plt.scatter(dg[f'{category[1]}_finpos'][:,0],dg[f'{category[1]}_finpos'][:,1],s=1,c='green',label='SFG final')
    plt.scatter(dg[f'{category[1]}_inipos'][:,0],dg[f'{category[1]}_inipos'][:,1],s=1,c='lightgreen',label='SFG initial')
    plt.scatter(dg[f'{category[2]}_finpos'][:,0],dg[f'{category[2]}_finpos'][:,1],s=1,c='blue',label='det2 final')
    plt.scatter(dg[f'{category[2]}_inipos'][:,0],dg[f'{category[2]}_inipos'][:,1],s=1,c='cyan',label='det2 initial')


    # Set axis limits and labels
    plt.xlabel('X (mm)')
    plt.ylabel('Y (mm)')

    plt.legend()
    plt.title('Initial and final segment positions')
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_initfin_XY_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()



    # Create figure
    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution

    plt.axvline(x=geometry.TOPHAT_XC-geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2,label='Detector limits')
    plt.axvline(x=geometry.TOPHAT_XC+geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axhline(y=geometry.TOPHAT_ZC-geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axhline(y=geometry.TOPHAT_ZC+geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    
    plt.axvline(x=geometry.SFG_XC-geometry.SFG_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axvline(x=geometry.SFG_XC+geometry.SFG_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axhline(y=geometry.SFG_ZC-geometry.SFG_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axhline(y=geometry.SFG_ZC+geometry.SFG_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    
    plt.axvline(x=geometry.BOTTOMHAT_XC-geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axvline(x=geometry.BOTTOMHAT_XC+geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axhline(y=geometry.BOTTOMHAT_ZC-geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axhline(y=geometry.BOTTOMHAT_ZC+geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    
    plt.scatter(dg[f'{category[0]}_inipos'][:,0],dg[f'{category[0]}_inipos'][:,2],s=1,c='pink',label='det1 initial')
    plt.scatter(dg[f'{category[0]}_finpos'][:,0],dg[f'{category[0]}_finpos'][:,2],s=1,c='red',label='det1 final')
    plt.scatter(dg[f'{category[1]}_inipos'][:,0],dg[f'{category[1]}_inipos'][:,2],s=1,c='lightgreen',label='SFG initial')
    plt.scatter(dg[f'{category[1]}_finpos'][:,0],dg[f'{category[1]}_finpos'][:,2],s=1,c='green',label='SFG final')
    plt.scatter(dg[f'{category[2]}_inipos'][:,0],dg[f'{category[2]}_inipos'][:,2],s=1,c='cyan',label='det2 initial')
    plt.scatter(dg[f'{category[2]}_finpos'][:,0],dg[f'{category[2]}_finpos'][:,2],s=1,c='blue',label='det2 final')

    # Set axis limits and labels
    plt.xlabel('X (mm)')
    plt.ylabel('Z (mm)')

    plt.legend()
    plt.title('Initial and final segment positions')
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_initfin_XZ_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()



    # Create figure
    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution

    plt.axvline(x=geometry.TOPHAT_XC-geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2,label='Detector limits')
    plt.axvline(x=geometry.TOPHAT_XC+geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axhline(y=geometry.TOPHAT_ZC-geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axhline(y=geometry.TOPHAT_ZC+geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2)

    plt.scatter(dg[f'{category[0]}_finpos'][:,0],dg[f'{category[0]}_finpos'][:,2],s=1,c='red',label='det1 final')
    plt.scatter(dg[f'{category[0]}_inipos'][:,0],dg[f'{category[0]}_inipos'][:,2],s=1,c='pink',label='det1 initial')


    # Set axis limits and labels
    plt.xlabel('X (mm)')
    plt.ylabel('Z (mm)')
    plt.legend()
    plt.title(f'{category[0][-4:]} Initial and final segment positions')
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_initfin_{category[0][-4:]}_XZ_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()

    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution

    plt.axvline(x=geometry.SFG_XC-geometry.SFG_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axvline(x=geometry.SFG_XC+geometry.SFG_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axhline(y=geometry.SFG_ZC-geometry.SFG_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axhline(y=geometry.SFG_ZC+geometry.SFG_WIDTH/2, color='grey', linestyle='--', linewidth=2)


    plt.scatter(dg[f'{category[1]}_finpos'][:,0],dg[f'{category[1]}_finpos'][:,2],s=1,c='green',label='SFG final')
    plt.scatter(dg[f'{category[1]}_inipos'][:,0],dg[f'{category[1]}_inipos'][:,2],s=1,c='lightgreen',label='SFG initial')
        
    # Set axis limits and labels
    plt.xlabel('X (mm)')
    plt.ylabel('Z (mm)')
    plt.legend()
    plt.title(f'{category[1][-4:]} Initial and final segment positions')
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_initfin_{category[1][-4:]}_XZ_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()


    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution

    plt.axvline(x=geometry.BOTTOMHAT_XC-geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axvline(x=geometry.BOTTOMHAT_XC+geometry.HAT_LENGTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axhline(y=geometry.BOTTOMHAT_ZC-geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axhline(y=geometry.BOTTOMHAT_ZC+geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2)

    plt.scatter(dg[f'{category[2]}_finpos'][:,0],dg[f'{category[2]}_finpos'][:,2],s=1,c='blue',label='det2 final')
    plt.scatter(dg[f'{category[2]}_inipos'][:,0],dg[f'{category[2]}_inipos'][:,2],s=1,c='cyan',label='det2 initial')

    # Set axis limits and labels
    plt.xlabel('X (mm)')
    plt.ylabel('Z (mm)')
    plt.legend()
    plt.title(f'{category[2][-4:]} Initial and final segment positions')
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_initfin_{category[2][-4:]}_XZ_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()



    # Create figure
    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution

    plt.axvline(x=geometry.TOPHAT_ZC-geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2,label='Detector limits')
    plt.axvline(x=geometry.TOPHAT_ZC+geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axhline(y=geometry.TOPHAT_YC-geometry.HAT_HEIGHT/2, color='grey', linestyle='--', linewidth=2)
    plt.axhline(y=geometry.TOPHAT_YC+geometry.HAT_HEIGHT/2, color='grey', linestyle='--', linewidth=2)
    
    plt.axvline(x=geometry.SFG_ZC-geometry.SFG_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axvline(x=geometry.SFG_ZC+geometry.SFG_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axhline(y=geometry.SFG_YC-geometry.SFG_HEIGHT/2, color='grey', linestyle='--', linewidth=2)
    plt.axhline(y=geometry.SFG_YC+geometry.SFG_HEIGHT/2, color='grey', linestyle='--', linewidth=2)
    
    plt.axvline(x=geometry.BOTTOMHAT_ZC-geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axvline(x=geometry.BOTTOMHAT_ZC+geometry.HAT_WIDTH/2, color='grey', linestyle='--', linewidth=2)
    plt.axhline(y=geometry.BOTTOMHAT_YC-geometry.HAT_HEIGHT/2, color='grey', linestyle='--', linewidth=2)
    plt.axhline(y=geometry.BOTTOMHAT_YC+geometry.HAT_HEIGHT/2, color='grey', linestyle='--', linewidth=2)

    plt.scatter(dg[f'{category[0]}_finpos'][:,2],dg[f'{category[0]}_finpos'][:,1],s=1,c='red',label='det1 final')
    plt.scatter(dg[f'{category[0]}_inipos'][:,2],dg[f'{category[0]}_inipos'][:,1],s=1,c='pink',label='det1 initial')
    plt.scatter(dg[f'{category[1]}_finpos'][:,2],dg[f'{category[1]}_finpos'][:,1],s=1,c='green',label='SFG final')
    plt.scatter(dg[f'{category[1]}_inipos'][:,2],dg[f'{category[1]}_inipos'][:,1],s=1,c='lightgreen',label='SFG initial')
    plt.scatter(dg[f'{category[2]}_finpos'][:,2],dg[f'{category[2]}_finpos'][:,1],s=1,c='blue',label='det2 final')
    plt.scatter(dg[f'{category[2]}_inipos'][:,2],dg[f'{category[2]}_inipos'][:,1],s=1,c='cyan',label='det2 initial')

    # Set axis limits and labels
    plt.xlabel('Z (mm)')
    plt.ylabel('Y (mm)')

    plt.legend()
    plt.title('Initial and final segment positions')
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_initfin_ZY_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()
        
        
def pos_study_3D(dg,mode,cuts,display,B=0):

    # Create the directory if it doesn't exist
    if B == 0:
        type = 'linear'
    else:
        type = 'helix'
    
    os.makedirs(f'/local/home/cw275278/PhD/Codes/Efficacities_momentum/cosmics/mu-/Plots/{type}/{mode}/{cuts}', exist_ok=True)
    if mode == 'true':
        category = ['truetrk_crossing_det1', 'truetrk_crossing_sfg', 'truetrk_crossing_det2']
    if mode == 'reco':
        category = [f'seletrk_that', 'seletrk_sfg', 'seletrk_bhat']

        
    # Create figure
    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    ax = fig.add_subplot(111, projection='3d')


    ax.scatter(dg[f'{category[0]}_inipos'][:,0],dg[f'{category[0]}_inipos'][:,1],dg[f'{category[0]}_inipos'][:,2],s=1,c='pink',label='det1 initial')
    ax.scatter(dg[f'{category[0]}_finpos'][:,0],dg[f'{category[0]}_finpos'][:,1],dg[f'{category[0]}_finpos'][:,2],s=1,c='red',label='det1 final')
    ax.scatter(dg[f'{category[1]}_inipos'][:,0],dg[f'{category[1]}_inipos'][:,1],dg[f'{category[1]}_inipos'][:,2],s=1,c='lightgreen',label='SFG initial')
    ax.scatter(dg[f'{category[1]}_finpos'][:,0],dg[f'{category[1]}_finpos'][:,1],dg[f'{category[1]}_finpos'][:,2],s=1,c='green',label='SFG final')
    ax.scatter(dg[f'{category[2]}_inipos'][:,0],dg[f'{category[2]}_inipos'][:,1],dg[f'{category[2]}_inipos'][:,2],s=1,c='cyan',label='det2 initial')
    ax.scatter(dg[f'{category[2]}_finpos'][:,0],dg[f'{category[2]}_finpos'][:,1],dg[f'{category[2]}_finpos'][:,2],s=1,c='blue',label='det2 final')

    # Define the 3D box corners (xmin, xmax, ymin, ymax, zmin, zmax)
    xmin, xmax = geometry.BOTTOMHAT_XC - geometry.HAT_WIDTH/2, geometry.BOTTOMHAT_XC + geometry.HAT_WIDTH/2
    ymin, ymax = geometry.BOTTOMHAT_YC - geometry.HAT_HEIGHT/2, geometry.BOTTOMHAT_YC + geometry.HAT_HEIGHT/2
    zmin, zmax = geometry.BOTTOMHAT_ZC - geometry.HAT_LENGTH/2, geometry.BOTTOMHAT_ZC + geometry.HAT_LENGTH/2

    # Create the 8 vertices of the box
    vertices = [
        [xmin, ymin, zmin],
        [xmax, ymin, zmin],
        [xmax, ymax, zmin],
        [xmin, ymax, zmin],
        [xmin, ymin, zmax],
        [xmax, ymin, zmax],
        [xmax, ymax, zmax],
        [xmin, ymax, zmax]
    ]

    # Define the 6 faces of the box (each face = list of 4 vertices)
    faces_bHAT = [
        [vertices[0], vertices[1], vertices[2], vertices[3]],  # bottom
        [vertices[4], vertices[5], vertices[6], vertices[7]],  # top
        [vertices[0], vertices[1], vertices[5], vertices[4]],  # front
        [vertices[2], vertices[3], vertices[7], vertices[6]],  # back
        [vertices[1], vertices[2], vertices[6], vertices[5]],  # right
        [vertices[0], vertices[3], vertices[7], vertices[4]]   # left
    ]


    box_bHAT = Poly3DCollection(faces_bHAT, alpha=0.3, facecolor='white', edgecolor='k')
    ax.add_collection3d(box_bHAT)


    # Define the 3D box corners (xmin, xmax, ymin, ymax, zmin, zmax)
    xmin, xmax = geometry.SFG_XC - geometry.SFG_WIDTH/2, geometry.SFG_XC + geometry.SFG_WIDTH/2
    ymin, ymax = geometry.SFG_YC - geometry.SFG_HEIGHT/2, geometry.SFG_YC + geometry.SFG_HEIGHT/2
    zmin, zmax = geometry.SFG_ZC - geometry.SFG_LENGTH/2, geometry.SFG_ZC + geometry.SFG_LENGTH/2


    # Create the 8 vertices of the box
    vertices = [
        [xmin, ymin, zmin],
        [xmax, ymin, zmin],
        [xmax, ymax, zmin],
        [xmin, ymax, zmin],
        [xmin, ymin, zmax],
        [xmax, ymin, zmax],
        [xmax, ymax, zmax],
        [xmin, ymax, zmax]
    ]

    # Define the 6 faces of the box (each face = list of 4 vertices)
    faces_SFGD = [
        [vertices[0], vertices[1], vertices[2], vertices[3]],  # bottom
        [vertices[4], vertices[5], vertices[6], vertices[7]],  # top
        [vertices[0], vertices[1], vertices[5], vertices[4]],  # front
        [vertices[2], vertices[3], vertices[7], vertices[6]],  # back
        [vertices[1], vertices[2], vertices[6], vertices[5]],  # right
        [vertices[0], vertices[3], vertices[7], vertices[4]]   # left
    ]



    box_SFGD = Poly3DCollection(faces_SFGD, alpha=0.3, facecolor='white', edgecolor='k')
    ax.add_collection3d(box_SFGD)



    # Define the 3D box corners (xmin, xmax, ymin, ymax, zmin, zmax)
    xmin, xmax = geometry.TOPHAT_XC - geometry.HAT_WIDTH/2, geometry.TOPHAT_XC + geometry.HAT_WIDTH/2
    ymin, ymax = geometry.TOPHAT_YC - geometry.HAT_HEIGHT/2, geometry.TOPHAT_YC + geometry.HAT_HEIGHT/2
    zmin, zmax = geometry.TOPHAT_ZC - geometry.HAT_LENGTH/2, geometry.TOPHAT_ZC + geometry.HAT_LENGTH/2



    # Create the 8 vertices of the box
    vertices = [
        [xmin, ymin, zmin],
        [xmax, ymin, zmin],
        [xmax, ymax, zmin],
        [xmin, ymax, zmin],
        [xmin, ymin, zmax],
        [xmax, ymin, zmax],
        [xmax, ymax, zmax],
        [xmin, ymax, zmax]
    ]

    # Define the 6 faces of the box (each face = list of 4 vertices)
    faces_tHAT = [
        [vertices[0], vertices[1], vertices[2], vertices[3]],  # bottom
        [vertices[4], vertices[5], vertices[6], vertices[7]],  # top
        [vertices[0], vertices[1], vertices[5], vertices[4]],  # front
        [vertices[2], vertices[3], vertices[7], vertices[6]],  # back
        [vertices[1], vertices[2], vertices[6], vertices[5]],  # right
        [vertices[0], vertices[3], vertices[7], vertices[4]]   # left
    ]



    # Add the 3D box
    box_tHAT = Poly3DCollection(faces_tHAT, alpha=0.3, facecolor='white', edgecolor='k')
    ax.add_collection3d(box_tHAT)

    # Set axis limits and labels
    ax.set_xlabel('X')
    ax.set_ylabel('Y')
    ax.set_zlabel('Z')

    plt.legend()
    plt.title(f'init/fin positions of {mode} segments')
    plt.tight_layout()
    ax.view_init(elev=-90, azim=90)
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_initfin_3D_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()
        


def incid_angle(dg,mode,cuts="",display=True, B=0):

    # Create the directory if it doesn't exist
    if B == 0:
        type = 'linear'
    else:
        type = 'helix'
    
    os.makedirs(f'/local/home/cw275278/PhD/Codes/Efficacities_momentum/cosmics/mu-/Plots/{type}/{mode}/{cuts}', exist_ok=True)
    if mode == 'true':
        category = 'truetrk_inidir'
    if mode == 'reco':
        category = 'seletrk_inidir'

        

    # Create figure
    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    Data = np.degrees(np.arctan(ak.to_numpy(dg[category][:,0])/ak.to_numpy(dg[category][:,1])))


    plt.hist(Data,100,range=(-30,30),histtype='step',label='First incident angle (tHAT for downgoing / bHAT for upcoming tracks)')
    # Set axis limits and labels
    plt.xlabel('Incident angle (°)')
    plt.ylabel('Counts')

    plt.legend()
    plt.title('Inicident Angle on y=cst plane (detector entrance surface)')
    plt.tight_layout()
    
    plt.annotate(f"Mean: {np.mean(Data[np.abs(Data)<30]):.2f}\nStd: {np.std(Data[np.abs(Data)<30]):.2f}",
             xy=(0.05, 0.95), xycoords='axes fraction')
    
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_incid_angles_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()



def momentum_energy(dg,mode,cuts="",display=True, B=0):

    # Create the directory if it doesn't exist
    if B == 0:
        type = 'linear'
    else:
        type = 'helix'
    
    os.makedirs(f'/local/home/cw275278/PhD/Codes/Efficacities_momentum/cosmics/mu-/Plots/{type}/{mode}/{cuts}', exist_ok=True)
    if mode == 'true':
        category = ['truetrk_crossing_det1_inip','truetrk_crossing_det1_exip','truetrk_crossing_sfg_inip', 'truetrk_crossing_det2_inip','truetrk_crossing_det2_exip']
    if mode == 'reco':
        category = [f'seletrk_that_inip', 'seletrk_bhat_inip']


    P = [ak.to_numpy(dg[f'{category[i]}']) for i in range(len(category))]


    m = 105.66 #MeV

    # Create figure
    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution

    for i in range(len(P)):
        Mom = P[i]
        plt.hist(Mom[Mom<=2000],100,range=(0,2000),histtype='step',label=f'{category[i]} (Mean = {np.mean(Mom[Mom<=2000]):.2f}, Std = {np.std(Mom[Mom<=2000]):.2f})')
    plt.xlabel('Momentum (MeV)')
    plt.ylabel('Counts')
    plt.title(f'Initial/final available muon momenta entering subdetectors')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_momentum_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()


    # Create figure
    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution

    for i in range(len(P)):
        E = np.sqrt(P[i]**2+m**2)
        plt.hist(E,100,range=(0,2000),histtype='step',label=f'{category[i]} (Mean = {np.mean(E[E<=2000]):.2f}, Std = {np.std(E[E<=2000]):.2f})')
    plt.xlabel('Energy (MeV)')
    plt.ylabel('Counts')
    plt.title('Initial/final available muon energies entering subdetectors')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_energy_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()
        
        
    plt.hist2d(ak.to_numpy(dg['truetrk_crossing_det1_inip']),ak.to_numpy(dg['seletrk_that_inip']),100,range=((0,2000),(0,2000)),cmap='viridis')
    plt.xlabel('TRUE entrance Momentum (MeV)')
    plt.ylabel('RECO entrance Momentum (MeV)')
    plt.title('Entrance momentum TRUE vs RECO entrering first subdetector')
    cbar = plt.colorbar()
    cbar.set_label('Counts')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_TRUE_vs_RECO_inip_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()   
 


        
def pos_study(dg,mode,cuts="",display=True, B=0):
    pos_study_1D(dg,mode,cuts,display,B)
    pos_study_2D(dg,mode,cuts,display,B)
    pos_study_3D(dg,mode,cuts,display,B)




def alignment_study(dg,mode,cuts="",display=True, B=0):

    # Create the directory if it doesn't exist
    if B == 0:
        type = 'linear'
    else:
        type = 'helix'
    
    os.makedirs(f'/local/home/cw275278/PhD/Codes/Efficacities_momentum/cosmics/mu-/Plots/{type}/{mode}/{cuts}', exist_ok=True)
    if mode == 'true':
        category = ['truetrk_crossing_det1', 'truetrk_crossing_sfg', 'truetrk_crossing_det2']
    if mode == 'reco':
        category = [f'seletrk_that', 'seletrk_sfg', 'seletrk_bhat']
    
    dist_that_sfg_helix, dist_x_that_sfg_helix, dist_z_that_sfg_helix, delta_incid_hat_sfg = trajectories.compute_projection(dg,mode,B)
    
    dist_x_that_sfg_helix = dist_x_that_sfg_helix[(dist_that_sfg_helix != -999)]
    dist_z_that_sfg_helix = dist_z_that_sfg_helix[(dist_that_sfg_helix != -999)]
    delta_incid_hat_sfg = delta_incid_hat_sfg[(dist_that_sfg_helix != -999)]
    dg = dg[(dist_that_sfg_helix != -999)]
    dist_that_sfg_helix = dist_that_sfg_helix[(dist_that_sfg_helix != -999)]

    
    print(np.mean(dist_that_sfg_helix),np.std(dist_that_sfg_helix))
    print(np.mean(dist_that_sfg_helix[(0 <= dist_that_sfg_helix) & (dist_that_sfg_helix <= 100)]),np.std(dist_that_sfg_helix[(0 <= dist_that_sfg_helix) & (dist_that_sfg_helix <= 100)]))
        
    def gaussian(x, A, mu, sigma):
        return A * np.exp(-(x - mu)**2 / (2 * sigma**2))
        
    def sqrt_sum_gaussian_squared(x,A1,mu1,sigma1,A2,mu2,sigma2):
        return(np.sqrt(gaussian(x,A1,mu1,sigma1)**2+gaussian(x,A2,mu2,sigma2)**2))
    # ===============================================================
    # 2. Build histogram from your data
    # ===============================================================
    bins = 100
    fit_range = (0, 100)

    # Build histogram based on data filtered by dist_that_sfg_helix <= 100
    counts, bin_edges = np.histogram(dist_that_sfg_helix[(0 <= dist_that_sfg_helix) & (dist_that_sfg_helix <= 100)], bins=bins, range=fit_range)
    bin_centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])

    # ===============================================================
    # 3. Initial parameter guesses
    # ===============================================================
    A1_guess = counts.max() / 2
    mu1_guess = np.mean(dist_that_sfg_helix[(0 <= dist_that_sfg_helix) & (dist_that_sfg_helix <= 100)]) / 2
    sigma1_guess = np.std(dist_that_sfg_helix[(0 <= dist_that_sfg_helix) & (dist_that_sfg_helix <= 100)]) / np.sqrt(2)
    A2_guess = 3 * counts.max() / 2
    mu2_guess = 3 * np.mean(dist_that_sfg_helix[(0 <= dist_that_sfg_helix) & (dist_that_sfg_helix <= 100)]) / 2
    sigma2_guess = np.std(dist_that_sfg_helix[(0 <= dist_that_sfg_helix) & (dist_that_sfg_helix <= 100)]) * np.sqrt(3 / 2)
    p0 = [A1_guess, mu1_guess, sigma1_guess, A2_guess, mu2_guess, sigma2_guess]

    # ===============================================================
    # 6. Plot
    # ===============================================================
    plt.figure(figsize=(8, 5))

    # Plot histogram using data filtered by (0 <= dist_that_sfg_helix) & (dist_that_sfg_helix <= 100)
    plt.hist(dist_that_sfg_helix[(0 <= dist_that_sfg_helix) & (dist_that_sfg_helix <= 100)], bins=bins, range=fit_range, histtype='step',
            color='black', label=f'Data (Mean = {np.mean(dist_that_sfg_helix[(0 <= dist_that_sfg_helix) & (dist_that_sfg_helix <= 100)]):.2f}, '
                                f'Std = {np.std(dist_that_sfg_helix[(0 <= dist_that_sfg_helix) & (dist_that_sfg_helix <= 100)]):.2f})', density=False)

    # ===============================================================
    # 4. Fit histogram with Gaussian
    # ===============================================================
    try:
        popt, pcov = curve_fit(sqrt_sum_gaussian_squared, bin_centers, counts, p0=p0)
        A1_fit, mu1_fit, sigma1_fit, A2_fit, mu2_fit, sigma2_fit = popt
        # Fit (histogram-based)
        x_fit = np.linspace(fit_range[0], fit_range[1], 1000)
        plt.plot(x_fit, sqrt_sum_gaussian_squared(x_fit, *popt), 'r-', lw=2,
                label=f'Root of Squared Gaussian Sum fit: μ1={mu1_fit:.2f} mm, σ1={sigma1_fit:.2f} mm\n'
                    f'μ2={mu2_fit:.2f} mm, σ2={sigma2_fit:.2f} mm')
    except RuntimeError or UnboundLocalError:
        print("⚠️ sqrt(Gaussian squared sum) fit did not converge.")
        A1_fit, mu1_fit, sigma1_fit, A2_fit, mu2_fit, sigma2_fit = np.nan, np.nan, np.nan, np.nan, np.nan, np.nan

    # Finalizing the plot
    plt.xlabel('Geometrical distance at tHAT interface SFG–tHAT (mm)')
    plt.ylabel('Counts')
    plt.legend()
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_distance_{mode}_Katarina.jpeg')
    if display:
        plt.show()
    else:
        plt.close()


    plt.figure(figsize=(8,5))
    # Plot histogram using data filtered by (0 <= dist_that_sfg_helix) & (dist_that_sfg_helix <= 100)
    plt.hist(dist_that_sfg_helix[(0 <= dist_that_sfg_helix) & (dist_that_sfg_helix <= 100)], bins=bins, range=fit_range, histtype='step',
            color='black', label=f'Data (Mean = {np.mean(dist_that_sfg_helix[(0 <= dist_that_sfg_helix) & (dist_that_sfg_helix <= 100)]):.2f}, '
                                f'Std = {np.std(dist_that_sfg_helix[(0 <= dist_that_sfg_helix) & (dist_that_sfg_helix <= 100)]):.2f})', density=False)

    # Finalizing the plot
    plt.xlabel('Geometrical distance at tHAT interface SFG–tHAT (mm)')
    plt.ylabel('Counts')
    plt.legend()
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.yscale('log')
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_distance_log_{mode}_Katarina.jpeg')
    if display:
        plt.show()
    else:
        plt.close()

    # ===============================================================
    # 1. Define your Gaussian model
    # ===============================================================
    def gaussian(x, A, mu, sigma):
        return A * np.exp(-(x - mu)**2 / (2 * sigma**2))

    # ===============================================================
    # 2. Build histogram from your data
    # ===============================================================
    bins = 100
    fit_range = (-100, 100)

    counts, bin_edges = np.histogram(dist_x_that_sfg_helix[np.abs(dist_x_that_sfg_helix)<100], bins=bins, range=fit_range)
    bin_centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])

    # ===============================================================
    # 3. Initial parameter guesses
    # ===============================================================
    A_guess = counts.max()
    mu_guess = np.mean(dist_x_that_sfg_helix[np.abs(dist_x_that_sfg_helix)<100])
    sigma_guess = np.std(dist_x_that_sfg_helix[np.abs(dist_x_that_sfg_helix)<100])
    p0 = [A_guess, mu_guess, sigma_guess]

    # ===============================================================
    # 6. Plot
    # ===============================================================
    plt.figure(figsize=(8,5))

    # Histogram (normalized)
    plt.hist(dist_x_that_sfg_helix[np.abs(dist_x_that_sfg_helix)<100], bins=bins, range=fit_range, histtype='step',
            color='black', label=f'Data (Mean = {np.mean(dist_x_that_sfg_helix[np.abs(dist_x_that_sfg_helix)<100]):.2f}, Std = {np.std(dist_x_that_sfg_helix[np.abs(dist_x_that_sfg_helix)<100]):.2f})', density=False)

    # ===============================================================
    # 4. Fit histogram with Gaussian
    # ===============================================================
    try:
        popt, pcov = curve_fit(gaussian, bin_centers, counts, p0=p0)
        A_fit, mu_fit, sigma_fit = popt
        # Fit (histogram-based)
        x_fit = np.linspace(fit_range[0], fit_range[1], 1000)
        plt.plot(x_fit, gaussian(x_fit, *popt), 'r-', lw=2,
                label=f'Gaussian fit: μ={mu_fit:.2f}mm, σ={sigma_fit:.2f}mm')
    except RuntimeError or UnboundLocalError:
        print("⚠️ Gaussian fit did not converge.")
        A_fit, mu_fit, sigma_fit = np.nan, np.nan, np.nan


    plt.xlabel('Algebraic position difference along x at tHAT interface SFG–tHAT (mm)')
    plt.ylabel('Counts')
    plt.legend()
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_x_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()





    # ===============================================================
    # 2. Build histogram from your data
    # ===============================================================
    bins = 100
    fit_range = (-100, 100)

    counts, bin_edges = np.histogram(dist_z_that_sfg_helix[np.abs(dist_z_that_sfg_helix)<100], bins=bins, range=fit_range)
    bin_centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])

    # ===============================================================
    # 3. Initial parameter guesses
    # ===============================================================
    A_guess = counts.max()
    mu_guess = np.mean(dist_z_that_sfg_helix[np.abs(dist_z_that_sfg_helix)<100])
    sigma_guess = np.std(dist_z_that_sfg_helix[np.abs(dist_z_that_sfg_helix)<100])
    p0 = [A_guess, mu_guess, sigma_guess]

    # ===============================================================
    # 6. Plot
    # ===============================================================
    plt.figure(figsize=(8,5))

    # Histogram (normalized)
    plt.hist(dist_z_that_sfg_helix[np.abs(dist_z_that_sfg_helix)<100], bins=bins, range=fit_range, histtype='step',
            color='black', label=f'Data (Mean = {np.mean(dist_z_that_sfg_helix[np.abs(dist_z_that_sfg_helix)<100]):.2f}, Std = {np.std(dist_z_that_sfg_helix[np.abs(dist_z_that_sfg_helix)<100]):.2f})', density=False)

    # ===============================================================
    # 4. Fit histogram with Gaussian
    # ===============================================================
    try:
        popt, pcov = curve_fit(gaussian, bin_centers, counts, p0=p0)
        A_fit, mu_fit, sigma_fit = popt
        # Fit (histogram-based)
        x_fit = np.linspace(fit_range[0], fit_range[1], 1000)
        plt.plot(x_fit, gaussian(x_fit, *popt), 'r-', lw=2,
                label=f'Gaussian fit: μ={mu_fit:.2f}mm, σ={sigma_fit:.2f}mm')
    except RuntimeError or UnboundLocalError:
        print("⚠️ Gaussian fit did not converge.")
        A_fit, mu_fit, sigma_fit = np.nan, np.nan, np.nan

    plt.xlabel('Algebraic position difference along z at tHAT interface SFG–tHAT (mm)')
    plt.ylabel('Counts')
    plt.legend()
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_z_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()


    plt.figure(figsize=(8,5))
    # Plot histogram using data filtered by (0 <= dist_that_sfg_helix) & (dist_that_sfg_helix <= 100)
    plt.hist(dist_z_that_sfg_helix[dist_z_that_sfg_helix<= 100], bins=bins, range=fit_range, histtype='step',
            color='black', label=f'Data (Mean = {np.mean(dist_z_that_sfg_helix[dist_z_that_sfg_helix<= 100]):.2f}, '
                                f'Std = {np.std(dist_z_that_sfg_helix[dist_z_that_sfg_helix<= 100]):.2f})', density=False)

    # Finalizing the plot
    plt.xlabel('Algebraic position difference along z at tHAT interface SFG–tHAT (mm)')
    plt.ylabel('Counts')
    plt.legend()
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.yscale('log')
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_z_log_{mode}_Katarina.jpeg')
    if display:
        plt.show()
    else:
        plt.close()


    # ===============================================================
    # 2. Build histogram from your data
    # ===============================================================
    bins = 100
    fit_range = (-1, 1)

    counts, bin_edges = np.histogram(delta_incid_hat_sfg[np.abs(delta_incid_hat_sfg)<1], bins=bins, range=fit_range)
    bin_centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])

    # ===============================================================
    # 3. Initial parameter guesses
    # ===============================================================
    A_guess = counts.max()
    mu_guess = np.mean(delta_incid_hat_sfg[np.abs(delta_incid_hat_sfg)<1])
    sigma_guess = np.std(delta_incid_hat_sfg[np.abs(delta_incid_hat_sfg)<1])
    p0 = [A_guess, mu_guess, sigma_guess]
    
    
    plt.figure(figsize=(8,5))


    # ===============================================================
    # 6. Plot
    # ===============================================================

    # Histogram (normalized)
    plt.hist(delta_incid_hat_sfg[np.abs(delta_incid_hat_sfg)<1], bins=bins, range=fit_range, histtype='step',
            color='black', label=f'Data (Mean = {np.mean(delta_incid_hat_sfg[np.abs(delta_incid_hat_sfg)<1]):.2f}, Std = {np.std(delta_incid_hat_sfg[np.abs(delta_incid_hat_sfg)<1]):.2f})', density=False)

    # ===============================================================
    # 4. Fit histogram with Gaussian
    # ===============================================================
    try:
        popt, pcov = curve_fit(gaussian, bin_centers, counts, p0=p0)
        A_fit, mu_fit, sigma_fit = popt
        # Fit (histogram-based)
        x_fit = np.linspace(fit_range[0], fit_range[1], 1000)
        plt.plot(x_fit, gaussian(x_fit, *popt), 'r-', lw=2,
                label=f'Gaussian fit: μ={mu_fit:.2f}°, σ={sigma_fit:.2f}°')
    except RuntimeError or UnboundLocalError:
        print("⚠️ Gaussian fit did not converge.")
        A_fit, mu_fit, sigma_fit = np.nan, np.nan, np.nan




    plt.xlabel('Algebraic incident angle difference at tHAT interface SFG–tHAT (°)')
    plt.ylabel('Counts')
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.legend()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_angle_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()
        
        
        
        
    plt.figure(figsize=(8,5))
    plt.hist2d(delta_incid_hat_sfg,ak.to_numpy(dg[f'{category[0]}_inip']),100,cmap='viridis',range=((-1,1),(0,2000)))
    plt.xlabel('Algebraic incident angle difference at tHAT interface SFG–tHAT (°)')
    plt.ylabel(f'Initial momentum entering in {category[0][-4:]}')
    cbar = plt.colorbar()
    cbar.set_label('Counts')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_angle_difference_vs_{category[0][-4:]}_inip_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()   
        
        

    plt.figure(figsize=(8,5))
    plt.hist2d(delta_incid_hat_sfg,np.degrees(np.arctan(ak.to_numpy(dg[f'{category[0][:7]}_inidir'][:,0])/ak.to_numpy(dg[f'{category[0][:7]}_inidir'][:,1]))),bins=(100,300),cmap='viridis',range=((-1,1),(-30,30)))
    plt.xlabel('Algebraic incident angle difference at tHAT interface SFG–tHAT (°)')
    plt.ylabel(f'Incident angle entering in {category[0][-4:]}')
    cbar = plt.colorbar()
    cbar.set_label('Counts')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_angle_difference_vs_{category[0][-4:]}_incid_angle_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()   
        
    
    plt.figure(figsize=(8,5))
    plt.hist2d(delta_incid_hat_sfg,ak.to_numpy(dg[f'{category[0]}_inipos'][:,0]),100,cmap='viridis',range=((-1,1),(-1200,1200)))
    plt.xlabel('Algebraic incident angle difference at tHAT interface SFG–tHAT (°)')
    plt.ylabel(f'Initial X position entering in {category[0][-4:]}')
    cbar = plt.colorbar()
    cbar.set_label('Counts')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_angle_difference_vs_X_init_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()   
        
        
    plt.figure(figsize=(8,5))
    plt.hist2d(delta_incid_hat_sfg,ak.to_numpy(dg[f'{category[0]}_inipos'][:,1]),100,cmap='viridis',range=((-1,1),(-1200,1200)))
    plt.xlabel('Algebraic incident angle difference at tHAT interface SFG–tHAT (°)')
    plt.ylabel(f'Initial Y position entering in {category[0][-4:]}')
    cbar = plt.colorbar()
    cbar.set_label('Counts')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_angle_difference_vs_Y_init_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()   
        
    
    plt.figure(figsize=(8,5))
    plt.hist2d(delta_incid_hat_sfg,ak.to_numpy(dg[f'{category[0]}_inipos'][:,2]),100,cmap='viridis',range=((-1,1),(-3000,-800)))
    plt.xlabel('Algebraic incident angle difference at tHAT interface SFG–tHAT (mm)')
    plt.ylabel(f'Initial Z position entering in {category[0][-4:]}')
    cbar = plt.colorbar()
    cbar.set_label('Counts')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_angle_difference_vs_Z_init_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()   

    
    plt.figure(figsize=(8,5))
    plt.hist2d(ak.to_numpy(dg[f'{category[0]}_inip']),np.degrees(np.arctan(ak.to_numpy(dg[f'{category[0][:7]}_inidir'][:,0])/ak.to_numpy(dg[f'{category[0][:7]}_inidir'][:,1]))),bins=(100,300),cmap='viridis',range=((0,2000),(-30,30)))
    plt.xlabel(f'Initial momentum entering in {category[0][-4:]}')
    plt.ylabel(f'Incident angle entering in {category[0][-4:]}')
    cbar = plt.colorbar()
    cbar.set_label('Counts')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_{category[0][-4:]}_inip_vs_{category[0][-4:]}_incid_angle_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()   
        
        
        
    plt.figure(figsize=(8,5))
    plt.hist2d(dist_that_sfg_helix,ak.to_numpy(dg[f'{category[0]}_inipos'][:,0]),100,cmap='viridis',range=((0,100),(-1200,1200)))
    plt.xlabel('Geometrical distance at tHAT interface SFG–tHAT (mm)')
    plt.ylabel(f'Initial X position entering in {category[0][-4:]}')
    cbar = plt.colorbar()
    cbar.set_label('Counts')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_distance_vs_X_init_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()   
        
        
    plt.figure(figsize=(8,5))
    plt.hist2d(dist_that_sfg_helix,ak.to_numpy(dg[f'{category[0]}_inipos'][:,1]),100,cmap='viridis',range=((0,100),(-1200,1200)))
    plt.xlabel('Geometrical distance at tHAT interface SFG–tHAT (mm)')
    plt.ylabel(f'Initial Y position entering in {category[0][-4:]}')
    cbar = plt.colorbar()
    cbar.set_label('Counts')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_distance_vs_Y_init_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()   
        
    
    plt.figure(figsize=(8,5))
    plt.hist2d(dist_that_sfg_helix,ak.to_numpy(dg[f'{category[0]}_inipos'][:,2]),100,cmap='viridis',range=((0,100),(-3000,-800)))
    plt.xlabel('Geometrical distance at tHAT interface SFG–tHAT (mm)')
    plt.ylabel(f'Initial Z position entering in {category[0][-4:]}')
    cbar = plt.colorbar()
    cbar.set_label('Counts')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_distance_vs_Z_init_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()   

    plt.figure(figsize=(8,5))
    plt.hist2d(dist_that_sfg_helix,delta_incid_hat_sfg,100,cmap='viridis',range=((0,100),(-1,1)))
    plt.xlabel('Geometrical distance at tHAT interface SFG–tHAT (mm)')
    plt.ylabel('Algebraic incident angle difference at tHAT interface SFG–tHAT (mm)')
    plt.legend()
    cbar = plt.colorbar()
    cbar.set_label('Counts')
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_distance_vs_angle_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()  
        
        
        
    plt.figure(figsize=(8,5))
    plt.hist2d(dist_that_sfg_helix,ak.to_numpy(dg[f'{category[0]}_inip']),100,cmap='viridis',range=((0,100),(0,2000)))
    plt.xlabel('Geometrical distance at tHAT interface SFG–tHAT (mm)')
    plt.ylabel(f'Initial momentum entering in {category[0][-4:]}')
    cbar = plt.colorbar()
    cbar.set_label('Counts')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_distance_vs_{category[0][-4:]}_inip_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()   

    plt.figure(figsize=(8,5))
    plt.hist2d(dist_that_sfg_helix,np.degrees(np.arctan(ak.to_numpy(dg[f'{category[0][:7]}_inidir'][:,0])/
                                                         ak.to_numpy(dg[f'{category[0][:7]}_inidir'][:,1]))),bins=(100,300),cmap='viridis',range=((0,100),(-30,30)))
    plt.xlabel('Geometrical distance at tHAT interface SFG–tHAT (mm)')
    plt.ylabel(f'Incident angle entering in {category[0][-4:]}')
    cbar = plt.colorbar()
    cbar.set_label('Counts')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_distance_vs_{category[0][-4:]}_incid_angle_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()   




    plt.figure(figsize=(8,5))
    plt.hist2d(dist_z_that_sfg_helix,ak.to_numpy(dg[f'{category[0]}_inipos'][:,0]),100,cmap='viridis',range=((0,100),(-1200,1200)))
    plt.xlabel('Algebraic position difference along z at tHAT interface SFG–tHAT (mm)')
    plt.ylabel(f'Initial X position entering in {category[0][-4:]}')
    cbar = plt.colorbar()
    cbar.set_label('Counts')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_z_vs_X_init_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()   
        
        
    plt.figure(figsize=(8,5))
    plt.hist2d(dist_x_that_sfg_helix,ak.to_numpy(dg[f'{category[0]}_inipos'][:,1]),100,cmap='viridis',range=((0,100),(-1200,1200)))
    plt.xlabel('Algebraic position difference along x at tHAT interface SFG–tHAT (mm)')
    plt.ylabel(f'Initial Y position entering in {category[0][-4:]}')
    cbar = plt.colorbar()
    cbar.set_label('Counts')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_x_vs_Y_init_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()   
        
    
    plt.figure(figsize=(8,5))
    plt.hist2d(dist_x_that_sfg_helix,ak.to_numpy(dg[f'{category[0]}_inipos'][:,2]),100,cmap='viridis',range=((0,100),(-3000,-800)))
    plt.xlabel('Algebraic position difference along x at tHAT interface SFG–tHAT (mm)')
    plt.ylabel(f'Initial Z position entering in {category[0][-4:]}')
    cbar = plt.colorbar()
    cbar.set_label('Counts')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_x_vs_Z_init_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()   

    plt.figure(figsize=(8,5))
    plt.hist2d(dist_x_that_sfg_helix,delta_incid_hat_sfg,100,cmap='viridis',range=((0,100),(-1,1)))
    plt.xlabel('Algebraic position difference along x at tHAT interface SFG–tHAT (mm)')
    plt.ylabel('Algebraic incident angle difference at tHAT interface SFG–tHAT (mm)')
    plt.legend()
    cbar = plt.colorbar()
    cbar.set_label('Counts')
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_x_vs_angle_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()  
        
        
        
    plt.figure(figsize=(8,5))
    plt.hist2d(dist_x_that_sfg_helix,ak.to_numpy(dg[f'{category[0]}_inip']),100,cmap='viridis',range=((0,100),(0,2000)))
    plt.xlabel('Algebraic position difference along x at tHAT interface SFG–tHAT (mm)')
    plt.ylabel(f'Initial momentum entering in {category[0][-4:]}')
    cbar = plt.colorbar()
    cbar.set_label('Counts')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_x_vs_{category[0][-4:]}_inip_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()   

    plt.figure(figsize=(8,5))
    plt.hist2d(dist_x_that_sfg_helix,np.degrees(np.arctan(ak.to_numpy(dg[f'{category[0][:7]}_inidir'][:,0])/
                                                         ak.to_numpy(dg[f'{category[0][:7]}_inidir'][:,1]))),bins=(100,300),cmap='viridis',range=((0,100),(-30,30)))
    plt.xlabel('Algebraic position difference along x at tHAT interface SFG–tHAT (mm)')
    plt.ylabel(f'Incident angle entering in {category[0][-4:]}')
    cbar = plt.colorbar()
    cbar.set_label('Counts')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_x_vs_{category[0][-4:]}_incid_angle_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()   






    plt.figure(figsize=(8,5))
    plt.hist2d(dist_z_that_sfg_helix,ak.to_numpy(dg[f'{category[0]}_inipos'][:,0]),100,cmap='viridis',range=((0,100),(-1200,1200)))
    plt.xlabel('Algebraic position difference along z at tHAT interface SFG–tHAT (mm)')
    plt.ylabel(f'Initial X position entering in {category[0][-4:]}')
    cbar = plt.colorbar()
    cbar.set_label('Counts')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_z_vs_X_init_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()   
        
        
    plt.figure(figsize=(8,5))
    plt.hist2d(dist_z_that_sfg_helix,ak.to_numpy(dg[f'{category[0]}_inipos'][:,1]),100,cmap='viridis',range=((0,100),(-1200,1200)))
    plt.xlabel('Algebraic position difference along z at tHAT interface SFG–tHAT (mm)')
    plt.ylabel(f'Initial Y position entering in {category[0][-4:]}')
    cbar = plt.colorbar()
    cbar.set_label('Counts')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_z_vs_Y_init_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()   
        
    
    plt.figure(figsize=(8,5))
    plt.hist2d(dist_z_that_sfg_helix,ak.to_numpy(dg[f'{category[0]}_inipos'][:,2]),100,cmap='viridis',range=((0,100),(-3000,-800)))
    plt.xlabel('Algebraic position difference along z at tHAT interface SFG–tHAT (mm)')
    plt.ylabel(f'Initial Z position entering in {category[0][-4:]}')
    cbar = plt.colorbar()
    cbar.set_label('Counts')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_z_vs_Z_init_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()   

    plt.figure(figsize=(8,5))
    plt.hist2d(dist_z_that_sfg_helix,delta_incid_hat_sfg,100,cmap='viridis',range=((0,100),(-1,1)))
    plt.xlabel('Algebraic position difference along z at tHAT interface SFG–tHAT (mm)')
    plt.ylabel('Algebraic incident angle difference at tHAT interface SFG–tHAT (mm)')
    plt.legend()
    cbar = plt.colorbar()
    cbar.set_label('Counts')
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_z_vs_angle_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()  
        
        
        
    plt.figure(figsize=(8,5))
    plt.hist2d(dist_z_that_sfg_helix,ak.to_numpy(dg[f'{category[0]}_inip']),100,cmap='viridis',range=((0,100),(0,2000)))
    plt.xlabel('Algebraic position difference along z at tHAT interface SFG–tHAT (mm)')
    plt.ylabel(f'Initial momentum entering in {category[0][-4:]}')
    cbar = plt.colorbar()
    cbar.set_label('Counts')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_z_vs_{category[0][-4:]}_inip_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()   

    plt.figure(figsize=(8,5))
    plt.hist2d(dist_z_that_sfg_helix,np.degrees(np.arctan(ak.to_numpy(dg[f'{category[0][:7]}_inidir'][:,0])/
                                                         ak.to_numpy(dg[f'{category[0][:7]}_inidir'][:,1]))),bins=(100,300),cmap='viridis',range=((0,100),(-30,30)))
    plt.xlabel('Algebraic position difference along z at tHAT interface SFG–tHAT (mm)')
    plt.ylabel(f'Incident angle entering in {category[0][-4:]}')
    cbar = plt.colorbar()
    cbar.set_label('Counts')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'Plots/{type}/{mode}/{cuts}/all_cosmics_alignment_z_vs_{category[0][-4:]}_incid_angle_{mode}_Katarina.jpeg')
    if display:
        plt.show()    
    else:
        plt.close()   




    
def complete_study(dg,mode,cuts="",display=True, B=0):
    print(f'Studying {mode} data.')
    print('Computing SFG segment distribution.')
    nb_segments_SFG(dg,mode,cuts,display,B)
    print('Computing position study.')
    pos_study(dg,mode,cuts,display,B)
    print('Computing incident angle study.')
    incid_angle(dg,mode,cuts,display,B)
    print('Computing momentum study.')
    momentum_energy(dg,mode,cuts,display,B)
    print('Computing alignment study.')
    alignment_study(dg,mode,cuts,display,B)
