import os
import logging
if not 'I3_BUILD' in os.environ:
    raise Exception('To run this script start an IceTray environment')

from icecube import dataio, dataclasses, icetray, recclasses
from icecube.icetray import I3Units
from icecube import icetray
import argparse
import numpy as np
import matplotlib.pyplot as plt
from corsikaio import CorsikaParticleFile
import pandas as pd
import random
import os
from scipy.interpolate import interp1d
from matplotlib import gridspec
from matplotlib.colors import LogNorm

def R(x,y):
    return np.sqrt(x**2 + y**2)

parser = argparse.ArgumentParser()
parser.add_argument("-p", "--particle", type=str, help="Primary particle type")
parser.add_argument("-e", "--energy", type=str, help="Energy of primary particle ex. lgE_16.0")
parser.add_argument("-z", "--zenith", type=str, help="sin2_zenith ex. 0.0")
args = parser.parse_args() 

primary = args.particle
energy = args.energy
sin2theta = args.zenith

run = 0
file_path = (f'/data/sim/IceCubeUpgrade/CosmicRay/Radio/coreas/data/continuous/star-pattern/{primary}/{energy}/sin2_{sin2theta}/{run:06d}/DAT{run:06d}')
file_input = (f"/data/sim/IceCubeUpgrade/CosmicRay/Radio/coreas/data/continuous/star-pattern/{primary}/{energy}/sin2_{sin2theta}/{run:06d}/SIM{run:06d}.inp")


minR = 0
# constants
mumass = 0.105658 #muon mass in GeV/c^2
emass = 5.11e-4 #electron mass in GeV/c^2
gammamass = .0

thetap, primE = np.nan, np.nan
with open(file_input) as f:
    for line in f:
        parts = line.split()
        if parts[0] == "THETAP":
            thetap = float(parts[1]) # zenith angle (deg)
        if parts[0] == "ERANGE": 
            primE = float(parts[1]) # energy of primary particle (GeV)


with CorsikaParticleFile(file_path, thinning= True) as file:
    # we only have one event per file, we can grab it like this
    event = next(file)

# zenith angle for normalization
theta = np.deg2rad(thetap)


# get the particle info
particle_id = event.particles['particle_description'] // 1000 # corsika particle ID
x = event.particles['x'] # x coordinate in cm
y = event.particles['y'] # y coordinate in cm 
px = event.particles['px'] # momentum component in x direction in GeV/c
py = event.particles['py'] # momentum component in y direction in GeV/c
pz = event.particles['pz'] # momentum component in z direction in GeV/c
weight = event.particles['thinning_weight'] # particle weight 


# get indices of particles
particles = {
    'gamma':  (1, gammamass),
    'e+': (2, emass),
    'e-':   (3, emass),
    'mu+': (5, mumass),
    'mu-': (6, mumass)
}

weight_data, x_data, y_data = {}, {}, {}


for name, (pid, mass) in particles.items():
    idx = particle_id == pid    # index which particle == particle ID
    mask = R(x[idx], y[idx]) >= minR   # minimum R in cm
    x_data[name] = x[idx][mask]
    y_data[name] = y[idx][mask]
    weight_data[name] = weight[idx][mask]


hist = 'step'
for name in particles:
    parx = x_data[name]/100.0  # convert cm to m
    pary = y_data[name]/100.0  # convert cm to m    
    parw = weight_data[name]
    ptype = name

    fig = plt.figure(figsize=(7,7))
    gs = gridspec.GridSpec(2, 2, width_ratios=[2.5,1], height_ratios=[1,2.5],
                           wspace=0.05, hspace=0.05)
    
    ax1 = fig.add_subplot(gs[1, 0])
    h = ax1.hist2d(parx, pary, bins=50, weights = parw, norm=LogNorm(), label = ptype)
    # ax1.set_aspect('equal')
    ax1.set_xlabel('x (m)')
    ax1.set_ylabel('y (m)')
    ax1.set_xlim(-10000, 10000)
    ax1.set_ylim(-10000, 10000)

    ax2 = fig.add_subplot(gs[0, 0], sharex=ax1)
    counts_par, bins_par, _ = ax2.hist(parx, bins=25,  weights = parw, histtype = hist, label = rf'${ptype}^{{\pm}}$')
    ax2.set_ylabel('particle number')
    ax2.set_yscale('log')
    # plt.legend()
    
    ax3 = fig.add_subplot(gs[1, 1], sharey=ax1)
    ax3.hist(pary, bins=25, orientation='horizontal',  weights = parw, histtype = hist, label = rf'${ptype}^{{\pm}}$')
    ax3.set_xlabel('particle number')
    ax3.set_xscale('log')
    # plt.legend()
    
    # Optional: remove ticks on shared axes for cleanliness
    plt.setp(ax2.get_xticklabels(), visible=False)
    plt.setp(ax3.get_yticklabels(), visible=False)
    
    cbar_ax = fig.add_axes([0.12, -0.02, 0.5, 0.02])  # adjust numbers to move/resize
    cbar = fig.colorbar(h[3], cax=cbar_ax, orientation='horizontal')
    cbar.set_label(r'$\mu^{\pm}$ counts')
    
    
    # Text box
    fig.text(
        0.68, 0.79,                   
        rf'{primary}' +'\n' + rf'{energy}' + '\n' + rf'sin²θ = {sin2theta}' + '\n' +  f'Total ${ptype}^{{\pm}}$ = {counts_par.sum():.2e}',
        ha='left',
        va='center'
        # bbox=dict(boxstyle='round', facecolor='white', alpha=0.8)
    )
    
    plt.savefig(f'figures/ParticleDistribution/{ptype}_2Dhist.png')
    plt.show()
# %%
