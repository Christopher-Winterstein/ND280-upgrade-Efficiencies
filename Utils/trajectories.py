import matplotlib.pyplot as plt
import os
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from mpl_toolkits.mplot3d import Axes3D
from matplotlib.collections import LineCollection
from mpl_toolkits.mplot3d.art3d import Line3DCollection
import numpy as np
from scipy.optimize import brentq  # robust root-finding
import awkward as ak
import geometry



def helix_trajectory(x0, y0, z0, px, py, pz, m, q, B, t):
    """
    Compute trajectory for a relativistic charged particle in uniform B along +x.
    Returns:
        traj : (N, 3) positions
        dirs : (N, 3) unit velocity vectors
    """
    c = 299792458.0

    p = np.sqrt(px**2 + py**2 + pz**2)
    if p == 0:
        return np.stack([np.full_like(t, x0),
                        np.full_like(t, y0),
                        np.full_like(t, z0)], axis=-1)

    # Relativistic velocity components
    E = np.sqrt((p * c)**2 + (m * c**2)**2)
    v_mag = p * c**2 / E
    vx0, vy0, vz0 = (px/p)*v_mag, (py/p)*v_mag, (pz/p)*v_mag

    # Gyrofrequency
    omega = q * B * c**2 / E  # signed

    # If purely along B (no perpendicular motion)
    v_perp = np.sqrt(vy0**2 + vz0**2)
    if v_perp == 0:
        x = x0 + vx0 * t
        y = np.full_like(t, y0)
        z = np.full_like(t, z0)
        return np.stack([x, y, z], axis=-1), np.stack([[1, 0, 0]] * len(t))

    # Position evolution
    y = y0 + (vy0/omega)*np.sin(omega*t) + (vz0/omega)*(1 - np.cos(omega*t))
    z = z0 + (vz0/omega)*np.sin(omega*t) - (vy0/omega)*(1 - np.cos(omega*t))
    x = x0 + vx0 * t

    # Velocity evolution (correct form)
    vy = vy0 * np.cos(omega*t) + vz0 * np.sin(omega*t)
    vz = vz0 * np.cos(omega*t) - vy0 * np.sin(omega*t)
    vx = np.full_like(t, vx0)

    # Normalize to unit vectors
    v_norm = np.sqrt(vx**2 + vy**2 + vz**2)
    dirs = np.stack([vx/v_norm, vy/v_norm, vz/v_norm], axis=-1)

    traj = np.stack([x, y, z], axis=-1)
    return traj, dirs


def linear_trajectory(x0, y0, z0, px, py, pz, t):
    
    p = np.sqrt(px**2 + py**2 + pz**2)
    if p == 0:
        print('No momentum !')
        return np.stack([np.full_like(t, x0),
                        np.full_like(t, y0),
                        np.full_like(t, z0)], axis=-1), np.stack([px, 
                                                                  py, 
                                                                  pz], axis=-1)
    px, py, pz = px/np.linalg.norm([px,py,pz]),py/np.linalg.norm([px,py,pz]),pz/np.linalg.norm([px,py,pz])
               
    x = x0 + t * px
    y = y0 + t * py
    z = z0 + t * pz
    vx, vy, vz = px * np.ones_like(t), py * np.ones_like(t), pz * np.ones_like(t)

    
    traj = np.stack([x, y, z], axis=-1)
    dirs = np.stack([vx, vy, vz], axis=-1)

    return traj, dirs


def compute_trajectory(x0, y0, z0, px, py, pz, m, q, B, t):

    t = np.asarray(t)

    if B == 0:
        traj, dirs = linear_trajectory(x0, y0, z0, px, py, pz, t)
    
    else: 
        traj, dirs = helix_trajectory(x0, y0, z0, px, py, pz, m, q, B, t)
    return traj, dirs




def find_point_at_y(xf, yf, zf, pxf, pyf, pzf, m, q, B, x0, y0, z0, t):
    """
    Backtrack a charged particle in uniform B along +x and find (x, y, z, t_hit)
    where y == y0, using the precomputed trajectory for efficiency.
    """
    # Backtrack trajectory once
    traj_back, dir_back = compute_trajectory(
        xf, yf, zf, -pxf, -pyf, -pzf, m, q, -B, t
    )

    y_vals = traj_back[:, 1]

    # Check if target_y is within range
    if not (np.min(y_vals) <= y0 <= np.max(y_vals)):
        raise ValueError(f"Target y={y0} not crossed within time interval")

    # Find indices where y crosses target_y
    idx = []
    for k in range(len(y_vals)-1):
        if (((y_vals[k]<y0) and (y_vals[k+1]>y0)) or ((y_vals[k]>y0) and (y_vals[k+1]<y0))):
            idx.append(k)
    if len(idx) == 0:
        raise ValueError("No crossing found")
    
    # Choose crossing closest to original position
    dist = np.sqrt((traj_back[idx, 0]-x0)**2 +
                   (traj_back[idx, 1]-y0)**2 +
                   (traj_back[idx, 2]-z0)**2)
    i = idx[np.argmin(dist)]

    # Linear interpolation between points i and i+1
    y1, y2 = y_vals[i], y_vals[i+1]
    alpha = (y0 - y1) / (y2 - y1)
    pos_hit = traj_back[i] + alpha * (traj_back[i+1] - traj_back[i])
    dir_hit = dir_back[i] + alpha * (dir_back[i+1] - dir_back[i])
    dir_hit /= np.linalg.norm(dir_hit)  # normalize

    t_hit = t[i] + alpha * (t[i+1] - t[i])

    return pos_hit, dir_hit, t_hit



def find_point_at_y_all(x0, y0, z0, px0, py0, pz0, m, q, B, xf, yf, zf, t):   # TO DEBUG
    """
    projects a charged particle in uniform B along +x and find (x, y, z, t_hit)
    where y == yf, using the precomputed trajectory for efficiency.
    """
    # Backtrack trajectory once
    traj, dir = compute_trajectory(
        x0, y0, z0, px0, py0, pz0, m, q, B, t
    )

    y_vals = traj[:, 1]

    # Check if target_y is within range
    if not (np.min(y_vals) <= yf <= np.max(y_vals)):
        raise ValueError(f"Target y={yf} not crossed within time interval")

    # Find indices where y crosses target_y
    idx = []
    for k in range(len(y_vals)-1):
        if (((y_vals[k]<yf) and (y_vals[k+1]>yf)) or ((y_vals[k]>yf) and (y_vals[k+1]<yf))):
            idx.append(k)
    if len(idx) == 0:
        raise ValueError("No crossing found")
    
    # Choose crossing closest to original position
    dist = np.sqrt((traj[idx, 0]-xf)**2 +
                   (traj[idx, 1]-yf)**2 +
                   (traj[idx, 2]-zf)**2)
    i = idx[np.argmin(dist)]

    # Linear interpolation between points i and i+1
    y1, y2 = y_vals[i], y_vals[i+1]
    alpha = (y0 - y1) / (y2 - y1)
    pos_hit = traj[i] + alpha * (traj[i+1] - traj[i])
    dir_hit = dir[i] + alpha * (dir[i+1] - dir[i])
    dir_hit /= np.linalg.norm(dir_hit)  # normalize

    t_hit = t[i] + alpha * (t[i+1] - t[i])

    return pos_hit, dir_hit, t_hit



def compute_projection_all(dg,mode,B,det1,det2):
    
    # constants
    c = 299792458.0  # m/s
    MeV_to_J = 1.602176634e-13        # 1 MeV = 1.602e-13 J
    MeV_over_c_to_kgms = MeV_to_J / c # = 5.344e-22 kg·m/s
    MeV_over_c2_to_kg = MeV_to_J / c**2 # = 1.783e-30 kg
    mm_to_m = 1e-3

    m = 105.66*MeV_over_c2_to_kg # MeV


    if mode == 'true':
        category = ['truetrk_crossing_det1', 'truetrk_crossing_sfg', 'truetrk_crossing_det2']
        category2 = ['truetrk_det1_','truetrk_','truetrk_det2_']   # no detector inidir that work
    if mode == 'reco':
        category = [f'seletrk_that', 'seletrk_sfg', 'seletrk_bhat']
        category2 = [f'seletrk_that_', 'seletrk_sfg', 'seletrk_bhat_']


    crash = 0

    dist_that_sfg_helix = []
    dist_x_that_sfg_helix = []
    dist_y_that_sfg_helix = []
    dist_z_that_sfg_helix = []
    delta_incid_hat_sfg = []


    #for i in range(len(dg[f'{category[0]}_inipos'])):
    for i in range(len(dg[f'{category[0]}_inipos'])):
        
        
        if dg['truetrk_pdg'][i]>0:
            q=-1.602176634e-19 #C
        else:
            q = 1.602176634e-19 #C


        t = np.linspace(0, 3e-7, 100)


        if det1 == 'that' and det2 == 'sfg':
            x10, y10, z10 = dg[f'{category[0]}_inipos'][i]*mm_to_m # mm
            x11, y11, z11 = dg[f'{category[0]}_finpos'][i]*mm_to_m # mm
            px1, py1, pz1 = dg[f'{category2[0]}inidir'][i] * MeV_over_c_to_kgms
            P0 = np.linalg.norm(dg[f'{category2[0]}inidir'][i])

            x2, y2, z2 = dg[f'{category[1]}_inipos'][i]*mm_to_m # mm
        
        if det1 == 'bhat' and det2 == 'sfg':
            x10, y10, z10 = dg[f'{category[2]}_finpos'][i]*mm_to_m # mm
            x11, y11, z11 = dg[f'{category[2]}_inipos'][i]*mm_to_m # mm
            px1, py1, pz1 = -dg[f'{category2[2]}inidir'][i] * MeV_over_c_to_kgms
            P0 = np.linalg.norm(dg[f'{category2[2]}inidir'][i])
            #t =- t

            x2, y2, z2 = dg[f'{category[1]}_finpos'][i]*mm_to_m # mm

        if (det1 == 'sfg') & (det2 == 'bhat') : 
            x10, y10, z10 = dg[f'{category[1]}_inipos'][i]*mm_to_m # mm
            x11, y11, z11 = dg[f'{category[1]}_finpos'][i]*mm_to_m # mm
            px1, py1, pz1 = (dg[f'{category[1]}_finpos'][i]-dg[f'{category[1]}_inipos'][i])/np.linalg.norm(dg[f'{category[1]}_finpos'][i]-dg[f'{category[1]}_inipos'][i]) * MeV_over_c_to_kgms # SFG cannot describe momentum, so use direction between init and fin positions as directional vector
            P0 = 1 # Don't care about momentum in SFG
            x2, y2, z2 = dg[f'{category[2]}_inipos'][i]*mm_to_m # mm    
            
        if (det1 == 'sfg') & (det2 == 'that') :
            x10, y10, z10 = dg[f'{category[1]}_finpos'][i]*mm_to_m # mm
            x11, y11, z11 = dg[f'{category[1]}_inipos'][i]*mm_to_m # mm
            px1, py1, pz1 = (dg[f'{category[1]}_finpos'][i]-dg[f'{category[1]}_inipos'][i])/np.linalg.norm(dg[f'{category[1]}_finpos'][i]-dg[f'{category[1]}_inipos'][i]) * MeV_over_c_to_kgms # SFG cannot describe momentum, so use direction between init and fin positions as directional vector
            P0 = 1 # Don't care about momentum in SFG
            x2, y2, z2 = dg[f'{category[0]}_finpos'][i]*mm_to_m # mm    
            #t = -t





        # HAT-to-HAT cannot be handled without taking into account multiple-scattering effects


        
    
        try:
            _, dir_hit_0, _ = find_point_at_y(x10, y10, z10, -px1, -py1, -pz1, m, q, -B, x11, y11, z11, t)
        except:
            crash += 1
            dist_that_sfg_helix.append(-999)
            dist_x_that_sfg_helix.append(-999)
            dist_z_that_sfg_helix.append(-999)
            delta_incid_hat_sfg.append(-999)
            continue
        
        
        px2, py2, pz2 = dir_hit_0[0]*P0, dir_hit_0[1]*P0, dir_hit_0[2]*P0  # final momentum (same magnitude)
    
        try:
            pos_hit, dir_hit, _ = find_point_at_y(x11, y11, z11, -px2, -py2, -pz2, m, q, -B, x2, y2, z2, t)
        except:
            crash += 1
            dist_that_sfg_helix.append(-999)
            dist_x_that_sfg_helix.append(-999)
            dist_z_that_sfg_helix.append(-999)
            delta_incid_hat_sfg.append(-999)
            continue
    
        xff, yff, zff = pos_hit

        try:
            _, dir_hit_i, _ = find_point_at_y(x10, y10, z10, -px1, -py1, -pz1, m, q, -B, x2, y2, z2, t)
        except:
            crash += 1
            dist_that_sfg_helix.append(-999)
            dist_x_that_sfg_helix.append(-999)
            dist_z_that_sfg_helix.append(-999)
            delta_incid_hat_sfg.append(-999)
            continue
        
        
        dist_that_sfg_helix.append(np.linalg.norm(pos_hit*1000 - np.array([x2, y2, z2])*1000))
        
        dist_x_that_sfg_helix.append((xff-x2)*1000)
        dist_y_that_sfg_helix.append((yff-y2)*1000)        
        dist_z_that_sfg_helix.append((zff-z2)*1000)
        
        

        angle_incid_that = np.degrees(np.arctan(dir_hit_i[0]/dir_hit_i[1]))
        angle_backw_sfg = np.degrees(np.arctan(dir_hit[0]/dir_hit[1]))
        delta_incid_hat_sfg.append(angle_backw_sfg-angle_incid_that)


    print(f'There have been {(crash/len(dg)*100):.3f}% of crashes.')
    
    return(np.array(dist_that_sfg_helix), np.array(dist_x_that_sfg_helix), np.array(dist_z_that_sfg_helix), np.array(delta_incid_hat_sfg))




def compute_projection(dg,mode,B,debug=False):
    
    # constants
    c = 299792458.0  # m/s
    MeV_to_J = 1.602176634e-13        # 1 MeV = 1.602e-13 J
    MeV_over_c_to_kgms = MeV_to_J / c # = 5.344e-22 kg·m/s
    MeV_over_c2_to_kg = MeV_to_J / c**2 # = 1.783e-30 kg
    mm_to_m = 1e-3

    m = 105.66*MeV_over_c2_to_kg # MeV


    if mode == 'true':
        category = ['truetrk_crossing_det1', 'truetrk_crossing_sfg', 'truetrk_crossing_det2']
        category2 = ['truetrk_det1_','truetrk_','truetrk_det2_']   # no detector inidir that work
    if mode == 'reco':
        category = [f'seletrk_that', 'seletrk_sfg', 'seletrk_bhat']
        category2 = [f'seletrk_that_', 'seletrk_sfg', 'seletrk_bhat_']


    crash = 0

    dist_that_sfg_helix = []
    dist_x_that_sfg_helix = []
    dist_z_that_sfg_helix = []
    delta_incid_hat_sfg = []


    #for i in range(len(dg[f'{category[0]}_inipos'])):
    for i in range(len(dg[f'{category[0]}_inipos'])):
        
        
        if dg['truetrk_pdg'][i]>0:
            q = - 1.602176634e-19 #C
        else:
            q = 1.602176634e-19 #C

        


        P_that = np.linalg.norm(dg[f'{category2[0]}inidir'][i])
        P_bhat = np.linalg.norm(dg[f'{category2[2]}inidir'][i])



        if dg[f'{category[0]}_inipos'][i][1]<dg[f'{category[0]}_finpos'][i][1]:
            x00_that, y00_that, z00_that = dg[f'{category[0]}_finpos'][i]*mm_to_m # mm
            x0_that, y0_that, z0_that = dg[f'{category[0]}_inipos'][i]*mm_to_m # mm
            px_that, py_that, pz_that = -dg[f'{category2[0]}inidir'][i] * MeV_over_c_to_kgms

        else:
            x00_that, y00_that, z00_that = dg[f'{category[0]}_inipos'][i]*mm_to_m # mm
            x0_that, y0_that, z0_that = dg[f'{category[0]}_finpos'][i]*mm_to_m # mm
            px_that, py_that, pz_that = dg[f'{category2[0]}inidir'][i] * MeV_over_c_to_kgms

        
        if dg[f'{category[1]}_inipos'][i][1]>dg[f'{category[1]}_finpos'][i][1]:
            x0_sfg, y0_sfg, z0_sfg = dg[f'{category[1]}_inipos'][i]*mm_to_m # mm
    
        else:
            x0_sfg, y0_sfg, z0_sfg = dg[f'{category[1]}_finpos'][i]*mm_to_m # mm
        
        if dg[f'{category[2]}_inipos'][i][1]>dg[f'{category[2]}_finpos'][i][1]:
            x0_bhat, y0_bhat, z0_bhat = dg[f'{category[2]}_inipos'][i]*mm_to_m # mm
            px_bhat, py_bhat, pz_bhat = -dg[f'{category2[2]}inidir'][i] * MeV_over_c_to_kgms 
    
        else:
            x0_bhat, y0_bhat, z0_bhat = dg[f'{category[2]}_finpos'][i]*mm_to_m # mm
            px_bhat, py_bhat, pz_bhat = dg[f'{category2[2]}inidir'][i] * MeV_over_c_to_kgms 
    
        
        t = np.linspace(0, 3e-7, 100)
        
    
        try:
            _, dir_hit_0, _ = find_point_at_y(x00_that, y00_that, z00_that, -px_that, -py_that, -pz_that, m, q, -B, x0_that, y0_that, z0_that, t)
        except:
            crash += 1
            dist_that_sfg_helix.append(-999)
            dist_x_that_sfg_helix.append(-999)
            dist_z_that_sfg_helix.append(-999)
            delta_incid_hat_sfg.append(-999)
            continue

        try:
            _, dir_hit_i, _ = find_point_at_y(x00_that, y00_that, z00_that, -px_that, -py_that, -pz_that, m, q, -B, x0_sfg, y0_sfg, z0_sfg, t)
        except:
            crash += 1
            dist_that_sfg_helix.append(-999)
            dist_x_that_sfg_helix.append(-999)
            dist_z_that_sfg_helix.append(-999)
            delta_incid_hat_sfg.append(-999)
            continue
        
        
        pxf, pyf, pzf = dir_hit_0[0]*P_that, dir_hit_0[1]*P_that, dir_hit_0[2]*P_that  # final momentum (same magnitude)
    
        try:
            pos_hit, dir_hit, _ = find_point_at_y(x0_that, y0_that, z0_that, -pxf, -pyf, -pzf, m, q, -B, x0_sfg, y0_sfg, z0_sfg, t)
        except:
            crash += 1
            dist_that_sfg_helix.append(-999)
            dist_x_that_sfg_helix.append(-999)
            dist_z_that_sfg_helix.append(-999)
            delta_incid_hat_sfg.append(-999)
            continue
    
        xff, _, zff = pos_hit

        
        dist_that_sfg_helix.append(np.linalg.norm(pos_hit*1000 - np.array([x0_sfg, y0_sfg, z0_sfg])*1000))
        
        dist_x_that_sfg_helix.append((xff-x0_sfg)*1000)
        dist_z_that_sfg_helix.append((zff-z0_sfg)*1000)
        
        

        angle_incid_that = np.degrees(np.arctan(dir_hit_i[0]/dir_hit_i[1]))
        angle_backw_sfg = np.degrees(np.arctan(dir_hit[0]/dir_hit[1]))
        delta_incid_hat_sfg.append(angle_backw_sfg-angle_incid_that)
        
        
        # optional debug prints for first event(s)
        if debug and i < 3:
            print("dir1_vec (kg·m/s):", dir1_vec, "P1:", P1)
            print("dir2_vec (kg·m/s):", dir2_vec, "P2:", P2)
            print("x00,y00,z00   :", x00, y00, z00)
            print("x0,y0,z0      :", x0, y0, z0)
            print("x0_2,y0_2,z0_2:", x0_2, y0_2, z0_2)
            print("dir_hit_0     :", dir_hit_0)
            print("dir_hit_i     :", dir_hit_i)
            print("pxf,pyf,pzf   :", pxf, pyf, pzf)
            print("pos_hit (m)   :", pos_hit)
            print("dir_hit       :", dir_hit)
            print("dist (mm)     :", dist_helix[-1], dist_x[-1], dist_z[-1], "delta_ang:", delta_angle[-1])


    print(f'There have been {(crash/len(dg)*100):.3f}% of crashes.')
    
    return(np.array(dist_that_sfg_helix), np.array(dist_x_that_sfg_helix), np.array(dist_z_that_sfg_helix), np.array(delta_incid_hat_sfg))


def compute_projection2(dg,mode,B):
    
    # constants
    c = 299792458.0  # m/s
    MeV_to_J = 1.602176634e-13        # 1 MeV = 1.602e-13 J
    MeV_over_c_to_kgms = MeV_to_J / c # = 5.344e-22 kg·m/s
    MeV_over_c2_to_kg = MeV_to_J / c**2 # = 1.783e-30 kg
    mm_to_m = 1e-3

    m = 105.66*MeV_over_c2_to_kg # MeV


    if mode == 'true':
        category = ['truetrk_crossing_det1', 'truetrk_crossing_sfg', 'truetrk_crossing_det2']
        category2 = ['truetrk_det1_','truetrk_','truetrk_det2_']   # no detector inidir that work
    if mode == 'reco':
        category = [f'seletrk_that', 'seletrk_sfg', 'seletrk_bhat']
        category2 = [f'seletrk_that_', 'seletrk_sfg', 'seletrk_bhat_']


    crash = 0

    dist_that_sfg_helix = []
    dist_x_that_sfg_helix = []
    dist_z_that_sfg_helix = []
    delta_incid_that_sfg = []

    dist_bhat_sfg_helix = []
    dist_x_bhat_sfg_helix = []
    dist_z_bhat_sfg_helix = []
    delta_incid_bhat_sfg = []


    #for i in range(len(dg[f'{category[0]}_inipos'])):
    for i in range(len(dg[f'{category[0]}_inipos'])):
        
        
        if dg['truetrk_pdg'][i]>0:
            q=-1.602176634e-19 #C
        else:
            q = 1.602176634e-19 #C

        


        P_that = np.linalg.norm(dg[f'{category2[0]}inidir'][i]) * MeV_over_c_to_kgms
        P_bhat = np.linalg.norm(dg[f'{category2[2]}inidir'][i]) * MeV_over_c_to_kgms



        if dg[f'{category[0]}_inipos'][i][1]<dg[f'{category[0]}_finpos'][i][1]:
            x00_that, y00_that, z00_that = dg[f'{category[0]}_finpos'][i]*mm_to_m # mm
            x0_that, y0_that, z0_that = dg[f'{category[0]}_inipos'][i]*mm_to_m # mm
            px_that, py_that, pz_that = -dg[f'{category2[0]}inidir'][i] * MeV_over_c_to_kgms

        else:
            x00_that, y00_that, z00_that = dg[f'{category[0]}_inipos'][i]*mm_to_m # mm
            x0_that, y0_that, z0_that = dg[f'{category[0]}_finpos'][i]*mm_to_m # mm
            px_that, py_that, pz_that = dg[f'{category2[0]}inidir'][i] * MeV_over_c_to_kgms

        
        if dg[f'{category[1]}_inipos'][i][1]>dg[f'{category[1]}_finpos'][i][1]:
            x0_sfg, y0_sfg, z0_sfg = dg[f'{category[1]}_inipos'][i]*mm_to_m # mm
            x1_sfg, y1_sfg, z1_sfg = dg[f'{category[1]}_finpos'][i]*mm_to_m # mm
    
        else:
            x0_sfg, y0_sfg, z0_sfg = dg[f'{category[1]}_finpos'][i]*mm_to_m # mm
            x1_sfg, y1_sfg, z1_sfg = dg[f'{category[1]}_inipos'][i]*mm_to_m # mm
        
        if dg[f'{category[2]}_inipos'][i][1]>dg[f'{category[2]}_finpos'][i][1]:
            x00_bhat, y00_bhat, z00_bhat = dg[f'{category[2]}_finpos'][i]*mm_to_m # mm
            x0_bhat, y0_bhat, z0_bhat = dg[f'{category[2]}_inipos'][i]*mm_to_m # mm
            px_bhat, py_bhat, pz_bhat = -dg[f'{category2[2]}inidir'][i] * MeV_over_c_to_kgms 
    
        else:
            x00_bhat, y00_bhat, z00_bhat = dg[f'{category[2]}_inipos'][i]*mm_to_m # mm
            x0_bhat, y0_bhat, z0_bhat = dg[f'{category[2]}_finpos'][i]*mm_to_m # mm
            px_bhat, py_bhat, pz_bhat = dg[f'{category2[2]}inidir'][i] * MeV_over_c_to_kgms 
    
        
        t = np.linspace(0, 3e-7, 100)
        
    
        try:
            _, dir_hit_0, _ = find_point_at_y(x00_that, y00_that, z00_that, -px_that, -py_that, -pz_that, m, q, -B, x0_that, y0_that, z0_that, t)
        except:
            crash += 1
            dist_that_sfg_helix.append(-999)
            dist_x_that_sfg_helix.append(-999)
            dist_z_that_sfg_helix.append(-999)
            delta_incid_that_sfg.append(-999)
            continue

        try:
            _, dir_hit_i, _ = find_point_at_y(x00_that, y00_that, z00_that, -px_that, -py_that, -pz_that, m, q, -B, x0_sfg, y0_sfg, z0_sfg, t)
        except:
            crash += 1
            dist_that_sfg_helix.append(-999)
            dist_x_that_sfg_helix.append(-999)
            dist_z_that_sfg_helix.append(-999)
            delta_incid_that_sfg.append(-999)
            continue
        
        
        pxf, pyf, pzf = dir_hit_0[0]*P_that, dir_hit_0[1]*P_that, dir_hit_0[2]*P_that  # final momentum (same magnitude)
    
        try:
            pos_hit, dir_hit, _ = find_point_at_y(x0_that, y0_that, z0_that, -pxf, -pyf, -pzf, m, q, -B, x0_sfg, y0_sfg, z0_sfg, t)
        except:
            crash += 1
            dist_that_sfg_helix.append(-999)
            dist_x_that_sfg_helix.append(-999)
            dist_z_that_sfg_helix.append(-999)
            delta_incid_that_sfg.append(-999)
            continue
    
        xff, _, zff = pos_hit

        
        dist_that_sfg_helix.append(np.linalg.norm(pos_hit*1000 - np.array([x0_sfg, y0_sfg, z0_sfg])*1000))
        
        dist_x_that_sfg_helix.append((xff-x0_sfg)*1000)
        dist_z_that_sfg_helix.append((zff-z0_sfg)*1000)
        
        

        angle_incid_that = np.degrees(np.arctan(dir_hit_i[0]/dir_hit_i[1]))
        angle_backw_sfg = np.degrees(np.arctan(dir_hit[0]/dir_hit[1]))
        delta_incid_that_sfg.append(angle_backw_sfg-angle_incid_that)
        
        

        ########################################################################################################################################
        
        t = np.linspace(0, 3e-7, 100)

        
        try:
            _, dir_hit_0, _ = find_point_at_y(x00_bhat, y00_bhat, z00_bhat, px_bhat, py_bhat, pz_bhat, m, q, B, x0_bhat, y0_bhat, z0_bhat, t)
        except:
            crash += 1
            dist_bhat_sfg_helix.append(-999)
            dist_x_bhat_sfg_helix.append(-999)
            dist_z_bhat_sfg_helix.append(-999)
            delta_incid_bhat_sfg.append(-999)
            continue

        try:
            _, dir_hit_i, _ = find_point_at_y(x00_bhat, y00_bhat, z00_bhat, px_bhat, py_bhat, pz_bhat, m, q, B, x1_sfg, y1_sfg, z1_sfg, t)
        except:
            crash += 1
            dist_bhat_sfg_helix.append(-999)
            dist_x_bhat_sfg_helix.append(-999)
            dist_z_bhat_sfg_helix.append(-999)
            delta_incid_bhat_sfg.append(-999)
            continue
        
        
        pxf, pyf, pzf = dir_hit_0[0]*P_bhat, dir_hit_0[1]*P_bhat, dir_hit_0[2]*P_bhat  # final momentum (same magnitude)
    
        try:
            pos_hit, dir_hit, _ = find_point_at_y(x0_bhat, y0_bhat, z0_bhat, pxf, pyf, pzf, m, q, B, x1_sfg, y1_sfg, z1_sfg, t)
        except:
            crash += 1
            dist_bhat_sfg_helix.append(-999)
            dist_x_bhat_sfg_helix.append(-999)
            dist_z_bhat_sfg_helix.append(-999)
            delta_incid_bhat_sfg.append(-999)
            continue
    
        xff, _, zff = pos_hit

        
        dist_bhat_sfg_helix.append(np.linalg.norm(pos_hit*1000 - np.array([x1_sfg, y1_sfg, z1_sfg])*1000))

        dist_x_bhat_sfg_helix.append((xff-x1_sfg)*1000)
        dist_z_bhat_sfg_helix.append((zff-z1_sfg)*1000)
        
        

        angle_incid_hat = np.degrees(np.arctan(dir_hit_i[0]/dir_hit_i[1]))
        angle_backw_sfg = np.degrees(np.arctan(dir_hit[0]/dir_hit[1]))
        delta_incid_bhat_sfg.append(angle_backw_sfg-angle_incid_hat)


    print(f'There have been {(crash/len(dg)*100):.3f}% of crashes.')
    
    return(np.array(dist_that_sfg_helix), np.array(dist_x_that_sfg_helix), np.array(dist_z_that_sfg_helix), np.array(delta_incid_that_sfg), 
           np.array(dist_bhat_sfg_helix), np.array(dist_x_bhat_sfg_helix), np.array(dist_z_bhat_sfg_helix), np.array(delta_incid_bhat_sfg))



def compute_projection_new(dg, mode, B, det1, det2, debug=False):
    import numpy as np

    c = 299792458.0  # m/s
    MeV_to_J = 1.602176634e-13
    MeV_over_c_to_kgms = MeV_to_J / c
    MeV_over_c2_to_kg = MeV_to_J / c**2
    mm_to_m = 1e-3

    m = 105.66*MeV_over_c2_to_kg  # muon mass

    dist_helix = []
    dist_x = []
    dist_z = []
    delta_incid = []

    crash = 0

    for i in range(len(dg['truetrk_pdg'])):

        # charge
        q = -1.602176634e-19 if dg['truetrk_pdg'][i] > 0 else 1.602176634e-19

        # ---------------- positions and directions ----------------
        if mode == 'true':
            # det1
            if det1 == 'that':
                P1 = np.array(dg['truetrk_crossing_det1_inip'][i])
                pos_in_1 = np.array(dg['truetrk_crossing_det1_inipos'][i])*mm_to_m
                pos_fin_1 = np.array(dg['truetrk_crossing_det1_finpos'][i])*mm_to_m
                dir_in_1 = np.array(dg['truetrk_det1_inidir'][i])*P1*MeV_over_c_to_kgms
            elif det1 == 'bhat':
                P1 = np.array(dg['truetrk_crossing_det2_exip'][i])
                pos_in_1 = np.array(dg['truetrk_crossing_det2_inipos'][i])*mm_to_m
                pos_fin_1 = np.array(dg['truetrk_crossing_det2_finpos'][i])*mm_to_m
                dir_in_1 = -np.array(dg['truetrk_det2_inidir'][i])*P1*MeV_over_c_to_kgms
            elif det1 == 'sfg':
                pos_in_1 = np.array(dg['truetrk_crossing_sfg_inipos'][i])*mm_to_m
                pos_fin_1 = np.array(dg['truetrk_crossing_sfg_finpos'][i])*mm_to_m
                dir_in_1 = np.array(dg['truetrk_sfginidir'][i])*MeV_over_c_to_kgms
            # det2
            if det2 == 'that':
                pos_in_2 = np.array(dg['truetrk_crossing_det1_finpos'][i])*mm_to_m
            elif det2 == 'bhat':
                pos_in_2 = np.array(dg['truetrk_crossing_det2_inipos'][i])*mm_to_m
            elif det2 == 'sfg' and det1 == 'that':
                pos_in_2 = np.array(dg['truetrk_crossing_sfg_inipos'][i])*mm_to_m
            elif det2 == 'sfg' and det1 == 'bhat':
                pos_in_2 = np.array(dg['truetrk_crossing_sfg_finpos'][i])*mm_to_m

        else:  # reco
            if det1 == 'that':
                P1 = np.array(dg['seletrk_that_inip'][i])
                pos_in_1 = np.array(dg['seletrk_that_inipos'][i])*mm_to_m
                pos_fin_1 = np.array(dg['seletrk_that_finpos'][i])*mm_to_m
                dir_in_1 = np.array(dg['seletrk_that_inidir'][i])*P1*MeV_over_c_to_kgms
            elif det1 == 'bhat':
                P1 = np.array(dg['seletrk_bhat_inip'][i])
                pos_in_1 = np.array(dg['seletrk_bhat_inipos'][i])*mm_to_m
                pos_fin_1 = np.array(dg['seletrk_bhat_finpos'][i])*mm_to_m
                dir_in_1 = -np.array(dg['seletrk_bhat_inidir'][i])*P1*MeV_over_c_to_kgms
            elif det1 == 'sfg':
                pos_in_1 = np.array(dg['seletrk_sfg_inipos'][i])*mm_to_m
                pos_fin_1 = np.array(dg['seletrk_sfg_finpos'][i])*mm_to_m
                dir_in_1 = np.array(dg['seletrk_sfginidir'][i])*MeV_over_c_to_kgms
            if det2 == 'that':
                pos_in_2 = np.array(dg['seletrk_that_inipos'][i])*mm_to_m
            elif det2 == 'bhat':
                pos_in_2 = np.array(dg['seletrk_bhat_inipos'][i])*mm_to_m
            elif det2 == 'sfg' and det1 == 'that':
                pos_in_2 = np.array(dg['seletrk_sfg_inipos'][i])*mm_to_m
            elif det2 == 'sfg' and det1 == 'bhat':
                pos_in_2 = np.array(dg['seletrk_sfg_finpos'][i])*mm_to_m

        # ---------------- flip direction & B if det1 below det2 ----------------
        if pos_in_1[1] < pos_fin_1[1]:
            dir_in_1 = -dir_in_1
            B = -B
        else:
            dir_in_1 = dir_in_1
            B = B

        if debug and i < 3:
            print(f"Event {i}: det1={det1}, det2={det2}")
            print(f"P1={P1}")
            print(f"pos_det1={pos_in_1}, dir_det1={dir_in_1}")
            print(f"pos_det2={pos_in_2}")
            
            fig, ax=geometry.plot_3d_detectors(on=False)
            ax.view_init(elev=-0, azim=90,roll=0)
#           ax.scatter([pos_in_1[0]*1000,pos_fin_1[0]*1000,pos_in_2[0]*1000],[pos_in_1[1]*1000,pos_fin_1[1]*1000,pos_in_2[1]*1000],[pos_in_1[2]*1000,pos_fin_1[2]*1000,pos_in_2[2]*1000],c='blue')
            ax.scatter([pos_in_2[0]*1000],[pos_in_2[1]*1000],[pos_in_2[2]*1000],c='blue')


        # time array
        t = np.linspace(0, 6e-7, 100)

        # ---------------- propagation ----------------
        try:
            # 1) propagate from det1 start to det1 finish to get "final momentum"
            _, dir_hit_det1, _ = find_point_at_y(
                pos_in_1[0], pos_in_1[1], pos_in_1[2],
                -dir_in_1[0], -dir_in_1[1], -dir_in_1[2],
                m, q, -B,
                pos_fin_1[0], pos_fin_1[1], pos_fin_1[2],
                t
            )

            # 2) propagate same way to det2 for incidence angles
            _, dir_hit_det2_angle, _ = find_point_at_y(
                pos_in_1[0], pos_in_1[1], pos_in_1[2],
                -dir_in_1[0], -dir_in_1[1], -dir_in_1[2],
                m, q, -B,
                pos_in_2[0], pos_in_2[1], pos_in_2[2],
                t
            )

            # 3) propagate from det1 start using final momentum at det1 to det2
            pxf, pyf, pzf = dir_hit_det1[0]*P1, dir_hit_det1[1]*P1, dir_hit_det1[2]*P1
            pos_hit, dir_hit_final, _ = find_point_at_y(
                pos_fin_1[0], pos_fin_1[1], pos_fin_1[2],
                -pxf, -pyf, -pzf,
                m, q, -B,
                pos_in_2[0], pos_in_2[1], pos_in_2[2],
                t
            )

        except:
            crash += 1
            dist_helix.append(-999)
            dist_x.append(-999)
            dist_z.append(-999)
            delta_incid.append(-999)
            if debug and i < 3:
                print('Crash !')
                plt.show()
            continue

        # distances
        dist_helix.append(np.linalg.norm(pos_hit*1000 - pos_in_2*1000))
        dist_x.append((pos_hit[0]-pos_in_2[0])*1000)
        dist_z.append((pos_hit[2]-pos_in_2[2])*1000)

        # incidence angle
        angle_incid_det1 = np.degrees(np.arctan2(dir_hit_det2_angle[0], dir_hit_det2_angle[1]))
        angle_backw_det2 = np.degrees(np.arctan2(dir_hit_final[0], dir_hit_final[1]))
        delta_incid.append(angle_backw_det2 - angle_incid_det1)

        if debug and i < 3:
            print(f"pos_hit={pos_hit}")
            print(f"dist_helix={dist_helix[-1]}, delta_incid={delta_incid[-1]}")
            ax.scatter(pos_hit[0]*1000,pos_hit[1]*1000,pos_hit[2]*1000,marker='x',s=100,c='red')
            plt.show()

            

    print(f'There have been {(crash/len(dg)*100):.3f}% of crashes.')
    return np.array(dist_helix), np.array(dist_x), np.array(dist_z), np.array(delta_incid)




def compute_projection_new2(dg, mode, B, det1, det2, debug=False):
    import numpy as np

    c = 299792458.0  # m/s
    MeV_to_J = 1.602176634e-13
    MeV_over_c_to_kgms = MeV_to_J / c
    MeV_over_c2_to_kg = MeV_to_J / c**2
    mm_to_m = 1e-3

    m = 105.66*MeV_over_c2_to_kg  # muon mass

    dist_helix = []
    dist_x = []
    dist_z = []
    delta_incid = []

    crash = 0

    for i in range(len(dg['truetrk_pdg'])):

        # charge
        q = -1.602176634e-19 if dg['truetrk_pdg'][i] > 0 else 1.602176634e-19

        # ---------------- positions and directions ----------------
        if mode == 'true':
            # det1
            if det1 == 'that':
                P1 = np.array(dg['truetrk_crossing_det1_exip'][i])
                pos_in_1 = np.array(dg['truetrk_crossing_det1_inipos'][i])*mm_to_m
                pos_fin_1 = np.array(dg['truetrk_crossing_det1_finpos'][i])*mm_to_m
                pos_1 = pos_fin_1
                dir_in_1 = np.array(dg['truetrk_det1_findir'][i])*P1*MeV_over_c_to_kgms
            elif det1 == 'bhat':
                P1 = np.array(dg['truetrk_crossing_det2_inip'][i])
                pos_in_1 = np.array(dg['truetrk_crossing_det2_inipos'][i])*mm_to_m
                pos_fin_1 = np.array(dg['truetrk_crossing_det2_finpos'][i])*mm_to_m
                pos_1 = pos_in_1
                dir_in_1 = -np.array(dg['truetrk_det2_inidir'][i])*P1*MeV_over_c_to_kgms
            elif det1 == 'sfg':
                pos_in_1 = np.array(dg['truetrk_crossing_sfg_inipos'][i])*mm_to_m
                pos_fin_1 = np.array(dg['truetrk_crossing_sfg_finpos'][i])*mm_to_m
                dir_in_1 = np.array(dg['truetrk_sfginidir'][i])*P1*MeV_over_c_to_kgms
            # det2
            if det2 == 'that':
                P2 = np.array(dg['truetrk_crossing_det1_exip'][i])
                pos_in_2 = np.array(dg['truetrk_crossing_det1_finpos'][i])*mm_to_m
                dir_in_2 = np.array(dg['truetrk_det1_findir'][i])*P2*MeV_over_c_to_kgms
            elif det2 == 'bhat':
                P2 = np.array(dg['truetrk_crossing_det2_inip'][i])
                pos_in_2 = np.array(dg['truetrk_crossing_det2_inipos'][i])*mm_to_m
                dir_in_2 = np.array(dg['truetrk_det2_inidir'][i])*P2*MeV_over_c_to_kgms
            elif det2 == 'sfg' and det1 == 'that':
                pos_in_2 = np.array(dg['truetrk_crossing_sfg_inipos'][i])*mm_to_m
            elif det2 == 'sfg' and det1 == 'bhat':
                pos_in_2 = np.array(dg['truetrk_crossing_sfg_finpos'][i])*mm_to_m

        else:  # reco
            if det1 == 'that':
                P1 = np.array(dg['seletrk_that_exip'][i])
                pos_in_1 = np.array(dg['seletrk_that_inipos'][i])*mm_to_m
                pos_fin_1 = np.array(dg['seletrk_that_finpos'][i])*mm_to_m
                pos_1 = pos_fin_1
                dir_in_1 = np.array(dg['seletrk_that_findir'][i])*P1*MeV_over_c_to_kgms
            elif det1 == 'bhat':
                P1 = np.array(dg['seletrk_bhat_inip'][i])
                pos_in_1 = np.array(dg['seletrk_bhat_inipos'][i])*mm_to_m
                pos_fin_1 = np.array(dg['seletrk_bhat_finpos'][i])*mm_to_m
                pos_1 = pos_in_1
                dir_in_1 = -np.array(dg['seletrk_bhat_inidir'][i])*P1*MeV_over_c_to_kgms
            elif det1 == 'sfg':
                pos_in_1 = np.array(dg['seletrk_sfg_inipos'][i])*mm_to_m
                pos_fin_1 = np.array(dg['seletrk_sfg_finpos'][i])*mm_to_m
                dir_in_1 = np.array(dg['seletrk_sfginidir'][i])*P1*MeV_over_c_to_kgms
            if det2 == 'that':
                pos_in_2 = np.array(dg['seletrk_that_inipos'][i])*mm_to_m
            elif det2 == 'bhat':
                pos_in_2 = np.array(dg['seletrk_bhat_inipos'][i])*mm_to_m
            elif det2 == 'sfg' and det1 == 'that':
                pos_in_2 = np.array(dg['seletrk_sfg_inipos'][i])*mm_to_m
            elif det2 == 'sfg' and det1 == 'bhat':
                pos_in_2 = np.array(dg['seletrk_sfg_finpos'][i])*mm_to_m

        # ---------------- flip direction & B if det1 below det2 ----------------
        if pos_in_1[1] < pos_fin_1[1]:
            dir_in_1 = -dir_in_1
            B = -B
        else:
            dir_in_1 = dir_in_1
            B = B

        if debug and i < 3:
            print(f"Event {i}: det1={det1}, det2={det2}")
            print(f"P1={P1}")
            print(f"pos_det1={pos_1}, dir_det1={dir_in_1}")
            print(f"pos_det2={pos_in_2}")
            
            fig, ax=geometry.plot_3d_detectors(on=False)
            ax.view_init(elev=-0, azim=90,roll=0)
#           ax.scatter([pos_in_1[0]*1000,pos_fin_1[0]*1000,pos_in_2[0]*1000],[pos_in_1[1]*1000,pos_fin_1[1]*1000,pos_in_2[1]*1000],[pos_in_1[2]*1000,pos_fin_1[2]*1000,pos_in_2[2]*1000],c='blue')
            ax.scatter([pos_in_2[0]*1000],[pos_in_2[1]*1000],[pos_in_2[2]*1000],c='blue')


        # time array
        t = np.linspace(0, 6e-7, 100)

        # ---------------- propagation ----------------
        try:

            # propagate from det1 limit using final momentum at det1 to det2
            pxf, pyf, pzf = dir_in_1[0]*P1, dir_in_1[1]*P1, dir_in_1[2]*P1
            pos_hit, dir_hit_final, _ = find_point_at_y(
                pos_1[0], pos_1[1], pos_1[2],
                -pxf, -pyf, -pzf,
                m, q, -B,
                pos_in_2[0], pos_in_2[1], pos_in_2[2],
                t
            )

        except:
            crash += 1
            dist_helix.append(-999)
            dist_x.append(-999)
            dist_z.append(-999)
            delta_incid.append(-999)
            if debug and i < 3:
                print('Crash !')
                plt.show()
            continue

        # distances
        dist_helix.append(np.linalg.norm(pos_hit*1000 - pos_in_2*1000))
        dist_x.append((pos_hit[0]-pos_in_2[0])*1000)
        dist_z.append((pos_hit[2]-pos_in_2[2])*1000)

        # incidence angle
        angle_incid_det1 = np.degrees(np.arctan2(dir_in_2[0], dir_in_2[1]))
        angle_backw_det2 = np.degrees(np.arctan2(dir_hit_final[0], dir_hit_final[1]))
        delta_incid.append(angle_backw_det2 - angle_incid_det1)

        if debug and i < 3:
            print(f"pos_hit={pos_hit}")
            print(f"dist_helix={dist_helix[-1]}, delta_incid={delta_incid[-1]}")
            ax.scatter(pos_hit[0]*1000,pos_hit[1]*1000,pos_hit[2]*1000,marker='x',s=100,c='red')
            plt.show()

            

    print(f'There have been {(crash/len(dg)*100):.3f}% of crashes.')
    return np.array(dist_helix), np.array(dist_x), np.array(dist_z), np.array(delta_incid)
