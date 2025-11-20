import numpy as np
import awkward as ak


def selection_complete(dg,mode):

    passed = ""
    
    dg_selected,passed = select_one_sfgseg(dg,mode,passed)
    dg_selected,passed = select_all_through(dg_selected,mode,passed)
    dg_selected,passed = select_downward(dg_selected,mode,passed)
    dg_selected,passed = select_HAT_reco_muon_PID(dg_selected,mode,passed)
    #dg_selected,passed = select_low_momentum(dg_selected,mode,passed)

    return dg_selected,passed

def select_one_sfgseg(dg,mode,passed):
    
    print('Number of events :',len(dg))
    
 
    # Selection: only the events with ONE SFG segment (Katarina's code already forced each segment to be at least 10-hit long)
    dg_sel = []  
    
    if mode == 'true':
        mask = dg["truetrk_crossing_sfg"] == 1
        dg_sel = dg[mask]
    elif mode =='reco':
        mask = dg["seletrk_nsfgseg"] == 1
        dg_sel = dg[mask]
    else:
        raise ValueError(f"No part of the data reporting to {mode}.")


    print("Number of segments after filter (1 segment only in SFG) :",len(dg_sel),'('+str(len(dg_sel)/len(dg)*100)+'%)')
    passed+=f"1_SFG_seg_{mode}__"
    return(dg_sel,passed)


def select_all_through(dg,mode,passed):
    
    print('Number of events :',len(dg))
 
 
    # Selection: only the events with full track crossing totally tHAT, SFG and bHAT
    dg_sel = []  
    
    if mode == 'true':
        mask = ak.all(dg["truetrk_crossing_det1_inipos"] != -999, axis=-1) & ak.all(dg["truetrk_crossing_det1_finpos"] != -999, axis=-1) & ak.all(dg["truetrk_crossing_sfg_inipos"] != -999, axis=-1) & ak.all(dg["truetrk_crossing_sfg_finpos"] != -999, axis=-1) & ak.all(dg["truetrk_crossing_det2_inipos"] != -999, axis=-1) & ak.all(dg["truetrk_crossing_det2_finpos"] != -999, axis=-1)
        dg_sel = dg[mask]
    elif mode =='reco':
        mask = ak.all(dg["seletrk_that_inipos"] != -999, axis=-1) & ak.all(dg["seletrk_that_finpos"] != -999, axis=-1) & ak.all(dg["seletrk_sfg_inipos"] != -999, axis=-1) & ak.all(dg["seletrk_sfg_finpos"] != -999, axis=-1) & ak.all(dg["seletrk_bhat_inipos"] != -999, axis=-1) & ak.all(dg["seletrk_bhat_finpos"] != -999, axis=-1)
        dg_sel = dg[mask]
    else:
        raise ValueError(f"No part of the data reporting to {mode}.")


    print("Number of segments after filter (Tracks entering and leaving all tHAT, SFG and bHAT) :",len(dg_sel),'('+str(len(dg_sel)/len(dg)*100)+'%)')
    passed+=f"all_through_{mode}__"
    return(dg_sel,passed)



def select_downward(dg,mode,passed):
    
    print('Number of events :',len(dg))
 
 
    # Selection: only the events with downgoing tracks
    dg_sel = []  
    
    if mode == 'true':
        mask = dg['truetrk_inidir'][:,1]<0
        dg_sel = dg[mask]
    elif mode =='reco':
        mask = dg["seletrk_that_inipos"][:, 1] > dg["seletrk_that_finpos"][:, 1]
        dg_sel = dg[mask]
    else:
        raise ValueError(f"No part of the data reporting to {mode}.")


    print("Number of segments after filter (Tracks going downward) :",len(dg_sel),'('+str(len(dg_sel)/len(dg)*100)+'%)')
    passed+=f"downward_{mode}__"
    return(dg_sel,passed)


def select_low_momentum(dg,mode,passed):
    
    print('Number of events :',len(dg))
 
 
    # Selection: only the events with downgoing tracks
    dg_sel = []  
    
    if mode == 'true':
        mask = dg['truetrk_crossing_det1_inip']<=250
        dg_sel = dg[mask]
    elif mode =='reco':
        mask = dg['seletrk_that_inip']<=250
        dg_sel = dg[mask]
    else:
        raise ValueError(f"No part of the data reporting to {mode}.")


    print("Number of segments after filter (Tracks entering under 250MeV) :",len(dg_sel),'('+str(len(dg_sel)/len(dg)*100)+'%)')
    passed+=f"low_momentum_{mode}__"
    return(dg_sel,passed)



def select_HAT_reco_muon_PID(dg,mode,passed):
    
    print('Number of events :',len(dg))
 
 
    # Stack pulls into an extra dimension
    pulls_that = ak.zip({
        "mu": dg["seletrk_that_pullmu"],
        "p": dg["seletrk_that_pullp"],
        "e": dg["seletrk_that_pullele"],
        "pi": dg["seletrk_that_pullpi"],
    })
    pulls_bhat = ak.zip({
        "mu": dg["seletrk_bhat_pullmu"],
        "p": dg["seletrk_bhat_pullp"],
        "e": dg["seletrk_bhat_pullele"],
        "pi": dg["seletrk_bhat_pullpi"],
    })

    # Compute absolute values
    abs_that = ak.Array([np.abs(pulls_that[pid]) for pid in pulls_that.fields]).to_numpy().T
    abs_bhat = ak.Array([np.abs(pulls_bhat[pid]) for pid in pulls_bhat.fields]).to_numpy().T

    # Argmin row-by-row
    argmin_that = np.argmin(abs_that, axis=1)
    argmin_bhat = np.argmin(abs_bhat, axis=1)

    mask = (argmin_that == 0) & (argmin_bhat == 0)
    dg_sel = dg[mask]


    print("Number of segments after filter (Tracks reco correctly as muon by both HATs) :",len(dg_sel),'('+str(len(dg_sel)/len(dg)*100)+'%)')
    passed+=f"HAT_muon_reco__"
    return(dg_sel,passed)



def select_downgoing_tHAT_SFG_bHAT(dg,passed):
    mask = dg['accum_level'][:,0]>=13
    dg_sel = dg[mask]
    passed+=f"tHAT_SFG_bHAT_downgoing"
    return(dg_sel,passed)