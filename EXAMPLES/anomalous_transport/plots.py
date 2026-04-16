#!/usr/bin/env python3
"""Plot results from GORILLA anomalous transport scan."""

import numpy as np
import matplotlib.pyplot as plt
import glob
import os

# ── 1. Diffusion coefficient vs grid resolution n3 ──────────────────────────

scan_data = np.loadtxt('diffusion_vs_n3.dat')
n3 = scan_data[:, 0]
D_coeff = scan_data[:, 1]

fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(n3, D_coeff, 'bo-', linewidth=2, markersize=7, markerfacecolor='b')
ax.set_xlabel(r'Grid resolution $n_3$ (theta/Z direction)', fontsize=13)
ax.set_ylabel(r'Diffusion coefficient $D$ (1/s)', fontsize=13)
ax.set_title(r'Diffusion Coefficient vs Grid Resolution $n_3$', fontsize=14)
ax.grid(True, alpha=0.3)
fig.tight_layout()
fig.savefig('diffusion_vs_n3.png', dpi=150)
print('Saved diffusion_vs_n3.png')

# ── 2. Time evolution of displacement and MSD for one scan point ─────────────

# Pick the middle scan point as representative
data_files = sorted(glob.glob('diffusion_coefficient_data_n3_*.dat'))
mid_idx = len(data_files) // 2
mid_file = data_files[mid_idx]
mid_n3 = int(n3[mid_idx])

data = np.loadtxt(mid_file)
time = data[:, 0]
delta_s = data[:, 1]
delta_s2 = data[:, 2]
n_samples = data[:, 3]

# Linear fit for MSD: <(s-s0)^2> = 2*B*t
coeffs = np.polyfit(time, delta_s2, 1)
B_fit = coeffs[0] / 2

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 8))

ax1.plot(time * 1e6, delta_s, 'b-', linewidth=1.5)
ax1.set_xlabel(r'Time ($\mu$s)', fontsize=13)
ax1.set_ylabel(r'$\langle s - s_0 \rangle$', fontsize=13)
ax1.set_title(f'Mean Radial Displacement (n3 = {mid_n3})', fontsize=14)
ax1.grid(True, alpha=0.3)

ax2.plot(time * 1e6, delta_s2, 'r-', linewidth=1.5, label='Data')
ax2.plot(time * 1e6, np.polyval(coeffs, time), 'k--', linewidth=1.5,
         label=f'Linear fit: B = {B_fit:.2e} 1/s')
ax2.set_xlabel(r'Time ($\mu$s)', fontsize=13)
ax2.set_ylabel(r'$\langle (s - s_0)^2 \rangle$', fontsize=13)
ax2.set_title(f'Mean Squared Radial Displacement (n3 = {mid_n3})', fontsize=14)
ax2.legend(fontsize=11)
ax2.grid(True, alpha=0.3)

fig.tight_layout()
fig.savefig('displacement_vs_time.png', dpi=150)
print('Saved displacement_vs_time.png')

print('Done. Run with "python3 plots.py" and call plt.show() interactively to display.')
