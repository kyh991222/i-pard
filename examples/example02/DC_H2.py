#!/usr/bin/env python3
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
plt.style.use('classic')
plt.rcParams['mathtext.fontset'] = 'dejavusans'
plt.rcParams['font.size'] = 10
plt.rcParams['legend.fontsize'] = 8
plt.rcParams['lines.linewidth'] = 2

#########################################

def load_data(path):
    data = np.loadtxt(path)
    time = data[:,0]
    pos = data[:,1:].reshape(-1, 2, 3)
    return time, pos

def avg_pos(pos):
    """
    Average position over the two atoms, to get a single position value.
    This is just for demonstration; in practice, you might want to plot
    the positions of both atoms separately.
    """
    return np.mean(pos, axis=1)[:, 0]  # Average over atoms, take x-component

def plot(path, label=None, c=None):
    time, pos = load_data(path)
    pos = avg_pos(pos)
    pos -= pos[0]  # Shift to start at zero
    print(f"{label}: Final position = {pos[-1]:.3f} Å")
    plt.plot(time, pos, label=label, c=c)

def DC_H2():
    plt.figure(figsize=(4,3))
    plot('DC_H2/pos.txt', label=r'H$_2$')
    plot('DC_H2_1-/pos.txt', label=r'H$_2^-$')
    plot('DC_H2_1+/pos.txt', label=r'H$_2^+$')
    plot('DC_H2_2-/pos.txt', label=r'H$_{2}^{2-}$')
    plot('DC_H2_2+/pos.txt', label=r'H$_2^{2+}$')

    plt.xlabel('Time (fs)')
    plt.ylabel(r'Position ($\AA$)')

    plt.grid(True)
    plt.legend(loc='upper left', ncol=3)
    plt.tight_layout()
    plt.savefig(f'DC_H2.png', dpi=300)

if __name__ == "__main__":
    DC_H2()

