import matplotlib.pyplot as plt
import os
import geometry
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from mpl_toolkits.mplot3d import Axes3D
from matplotlib.collections import LineCollection
from mpl_toolkits.mplot3d.art3d import Line3DCollection
import numpy as np
from scipy.optimize import brentq  # robust root-finding
import awkward as ak

# This module gives you the lengths, central positions and vertex positions of the upgraded ND280 modules
# You can also define other constants if needed
# LENGTH --> z
# HEIGHT --> y
# WIDTH --> x


UNIT = "millimeters"

P0D_WIDTH =  2290.8
P0D_HEIGHT =  2438.8
P0D_LENGTH =  310.628
P0D_Zc = -3153.19
P0D_XC =  -5.6
P0D_YC =  45.3

BTOF_LENGTH =  46
BTOF_WIDTH =  2262
BTOF_HEIGHT =  2495
BTOF_HEIGHT =  2194
BTOF_XC =  -44.325
BTOF_YC =  -1325
BTOF_ZC =  -1985.95

DTOF_LENGTH =  46
DTOF_WIDTH =  2262
DTOF_HEIGHT =  2495
DTOF_HEIGHT =  2438
DTOF_XC =  -6.35
DTOF_YC =  43
DTOF_ZC =  -928

NTOF_LENGTH =  46
NTOF_WIDTH =  2262
NTOF_HEIGHT =  2495
NTOF_XC =  -1374
NTOF_YC =  18.5
NTOF_ZC =  -1972

STOF_LENGTH =  46
STOF_WIDTH =  2262
STOF_HEIGHT =  2495
STOF_XC =  1375
STOF_YC =  18
STOF_ZC =  -1977

TTOF_LENGTH =  46
TTOF_WIDTH =  2262
TTOF_HEIGHT =  2495
TTOF_XC =  42.5
TTOF_YC =  1344
TTOF_ZC =  -1981.5

UTOF_LENGTH =  46
UTOF_WIDTH =  2262
UTOF_HEIGHT =  2495
UTOF_XC =  4.5
UTOF_YC =  51
UTOF_ZC =  -2950.12

SFG_LENGTH =  1941.2
SFG_WIDTH =  2032.2
SFG_HEIGHT =  663.4
SFG_XC =  0.1
SFG_YC =  0.2
SFG_ZC =  -1928.65



HAT_THICKNESS =  39.4
HAT_WIDTH =   1961.2
HAT_HEIGHT =  741.2
HAT_LENGTH =  1781.2


TOPHAT_XC =  0
TOPHAT_YC =  808
TOPHAT_ZC =  -1924.75

BOTTOMHAT_XC =  0
BOTTOMHAT_YC =  -771
BOTTOMHAT_ZC =  -1924.75


def plot_3d_detectors(on=True):
    # Create figure
    fig = plt.figure(figsize=(12, 8), dpi=150)  # Larger canvas + higher resolution
    ax = fig.add_subplot(111, projection='3d')

    if on:
        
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


        box_bHAT = Poly3DCollection(faces_bHAT,facecolors=(1, 1, 1, 0.001),edgecolors='k')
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



        box_SFGD = Poly3DCollection(faces_SFGD,facecolors=(1, 1, 1, 0.001),edgecolors='k')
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
        box_tHAT = Poly3DCollection(faces_tHAT,facecolors=(1, 1, 1, 0.001),edgecolors='k')
        ax.add_collection3d(box_tHAT)

    # Set axis limits and labels
    ax.set_xlabel('X')
    ax.set_ylabel('Y')
    ax.set_zlabel('Z')

    plt.legend(markerscale=5)
    plt.tight_layout()
    return fig,ax