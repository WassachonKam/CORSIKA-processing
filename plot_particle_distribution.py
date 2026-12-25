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
import os
from matplotlib import gridspec
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D

def R(x,y):
    return np.sqrt(x**2 + y**2)


parser = argparse.ArgumentParser()
parser.add_argument("-p", "--particle", type=str, help="Primary particle type")
parser.add_argument("-e", "--energy", type=str, help="Energy of primary particle ex. lgE_16.0")
parser.add_argument("-z", "--zenith", type=str, help="sin2_zenith ex. 0.0")
parser.add_argument("-hist", "--hist", action="store_true", help="plot 2D-histogram")
parser.add_argument("-density", "--density", action='store_true', help='Plot radial density')
args = parser.parse_args() 

primary = args.particle
energy = args.energy
sin2theta = args.zenith
plot_2Dhist = args.hist
plot_density = args.density

run = 0
minR = 0
# constants
mumass = 0.105658 #muon mass in GeV/c^2
emass = 5.11e-4 #electron mass in GeV/c^2
gammamass = .0


plt.rcParams["font.size"] = 14
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["STIXGeneral"],
    "mathtext.fontset": "stix",
})

def get_x_y_weight(primary, energy, sin2theta, run):

    file_path = (f'/data/sim/IceCubeUpgrade/CosmicRay/Radio/coreas/data/continuous/star-pattern/{primary}/{energy}/sin2_{sin2theta}/{run:06d}/DAT{run:06d}')
    with CorsikaParticleFile(file_path, thinning= True) as file:
        # we only have one event per file, we can grab it like this
        event = next(file)


    # get the particle info
    particle_id = event.particles['particle_description'] // 1000 # corsika particle ID
    x = event.particles['x'] # x coordinate in cm
    y = event.particles['y'] # y coordinate in cm 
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
        x_data[name] = x[idx][mask] /100.0  # convert cm to m
        y_data[name] = y[idx][mask] /100.0  # convert cm to m
        weight_data[name] = weight[idx][mask]



    return x_data, y_data, weight_data

if plot_2Dhist:
    # get indices of particles
    particles = {
        'gamma':  (1, gammamass),
        'e+': (2, emass),
        'e-':   (3, emass),
        'mu+': (5, mumass),
        'mu-': (6, mumass)
    }
    x_data, y_data, weight_data = get_x_y_weight(primary, energy, sin2theta, run)
    
    for name in particles:
        parx = x_data[name]
        pary = y_data[name]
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
        counts_par, bins_par, _ = ax2.hist(parx, bins=25,  weights = parw, histtype = 'step', label = rf'${ptype}^{{\pm}}$')
        ax2.set_ylabel('particle number')
        ax2.set_yscale('log')
        # plt.legend()
        
        ax3 = fig.add_subplot(gs[1, 1], sharey=ax1)
        ax3.hist(pary, bins=25, orientation='horizontal',  weights = parw, histtype = 'step', label = rf'${ptype}^{{\pm}}$')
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

if plot_density:

    x_data, y_data, weight_data = get_x_y_weight(primary, energy, sin2theta, run)
    x_data_fe, y_data_fe, weight_data_fe = get_x_y_weight('iron', energy, sin2theta, run)

    # combine particles and antiparticles
    groups = {
        r'$\gamma$':     (['gamma'],      ':'),
        r'$e^{\pm}$':    (['e+', 'e-'],   '--'),
        r'$\mu^{\pm}$':  (['mu+', 'mu-'], '-'),
    }

    # logarithmic radial bins: 1 m to 10 km
    r_edges = np.logspace(0, 4, 41)
    r_centers = np.sqrt(r_edges[:-1] * r_edges[1:])          # geometric mean
    area = np.pi * (r_edges[1:]**2 - r_edges[:-1]**2)        # annulus area in m^2

    def radial_density(xd, yd, wd, names):
        """Weighted particle density per bin; empty bins become NaN."""
        gx = np.concatenate([xd[n] for n in names]).astype(float)
        gy = np.concatenate([yd[n] for n in names]).astype(float)
        gw = np.concatenate([wd[n] for n in names]).astype(float)
        counts, _ = np.histogram(R(gx, gy), bins=r_edges, weights=gw)
        return np.where(counts > 0, counts / area, np.nan)

    fig = plt.figure(figsize=(7, 5.5))
    gs = gridspec.GridSpec(2, 1, height_ratios=[2.5, 1], hspace=0)
    ax1 = fig.add_subplot(gs[0])
    ax2 = fig.add_subplot(gs[1], sharex=ax1)

    for label, (names, style) in groups.items():
        density = radial_density(x_data, y_data, weight_data, names)
        density_fe = radial_density(x_data_fe, y_data_fe, weight_data_fe, names)

        ax1.plot(r_centers, density, linestyle=style, color='red')
        ax1.plot(r_centers, density_fe, linestyle=style, color='blue')
        ax2.plot(r_centers, density_fe / density, linestyle=style, color='blue')

    ax2.axhline(1, color='red')

    # legends: line style = particle type, color = primary
    style_handles = [Line2D([], [], color='gray', ls=style, label=label)
                     for label, (_, style) in groups.items()]
    color_handles = [Line2D([], [], color='blue', label='Fe'),
                     Line2D([], [], color='red', label=primary)]
    leg1 = ax1.legend(handles=style_handles, loc='upper right',
                      frameon=False, handlelength=3)
    leg2 = ax2.legend(handles=color_handles, loc='upper left',
                      frameon=False, handlelength=3)
    ax1.add_artist(leg1)      # keep the first legend when adding the second
    ax2.add_artist(leg2)
    # ax1.legend(handles=style_handles, loc='lower left')

    ax1.set_xscale('log')     # ax2 follows through sharex
    ax1.set_yscale('log')
    ax1.set_xlim(r_edges[0], r_edges[-1])
    ax1.set_ylabel(r'$\rho$ (m$^{-2}$)')
    ax1.set_title(rf'{energy}, $\sin^2\theta$ = {sin2theta}')
    ax1.tick_params(labelbottom=False)
    ax1.grid(True, which='major', alpha=0.3)

    ax2.set_xlabel('r (m)')
    ax2.set_ylabel(f'Fe / {primary}')
    ax2.grid(True, which='major', alpha=0.3)

    outdir = 'figures/ParticleDistribution/RadialDensity'
    os.makedirs(outdir, exist_ok=True)
    fig.savefig(f'{outdir}/{primary}_Fe_{energy}_sin2_{sin2theta}_density.png',
                dpi=200, bbox_inches='tight')
    plt.show()
    