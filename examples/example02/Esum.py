#!/usr/bin/env python3
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
plt.style.use('classic')
plt.rcParams['mathtext.fontset'] = 'dejavusans'
plt.rcParams['font.size'] = 10
plt.rcParams['lines.linewidth'] = 1
plt.rcParams['legend.fontsize'] = 8

img = 'Esum.png'
fname = 'Esum.txt'

#########################################
plt.figure(figsize=(4,3))

data = np.loadtxt(fname)
time = data[:,0]
esum = data[:,1]
etot = data[:,2]
ekin = data[:,3]

max_energy = max(max(esum-esum[0]), max(etot-esum[0]), max(ekin))
energy_scale = int(np.log10(max_energy) - 1)
esum = esum / 10**energy_scale
etot = etot / 10**energy_scale
ekin = ekin / 10**energy_scale

plt.plot(time, (esum-esum[0]),c='k', label=r'$E_\mathrm{sum}$')
plt.plot(time, (etot-esum[0]),c='g', label=r'$E_\mathrm{tot}$')
plt.plot(time, (ekin),c='r', label=r'$E_\mathrm{kin}$')

plt.xlabel('Time (fs)')
if energy_scale != 0:
  plt.ylabel(rf'Energy ($10^{{{energy_scale}}}$ eV)')
else:
  plt.ylabel(r'Energy (eV)')
plt.xlim(0, 10)

plt.grid(True)
plt.legend(loc='best', frameon=False)
plt.tight_layout()
plt.savefig(img, bbox_inches='tight', dpi=300)
