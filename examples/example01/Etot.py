#!/usr/bin/env python3
import os
import re
import glob
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
plt.style.use('classic')
plt.rcParams.update({'mathtext.fontset': 'dejavusans'})

def read_data(filename):
    data = np.loadtxt(filename)
    time = data[:, 0]
    Etot = data[:, 1] - data[0, 1]
    return time, Etot

if __name__ == "__main__":
    dname = os.path.basename(os.getcwd())

    input_file = 'Etot.txt'
    output_file = 'Etot.png'
    globs = sorted(glob.glob('dt*'))

    plt.figure(figsize=(8, 6))

    # Use a colormap for better color distinction
    cycler = plt.cycler(
        color=\
            # plt.cm.Greys
            plt.cm.gist_rainbow
            (np.linspace(0, 1, len(globs)+1))
    )
    plt.rcParams['axes.prop_cycle'] = cycler
    max_diff = 0
    data_list = []
    for idx, dname in enumerate(globs):

        # read data
        if os.path.isfile(os.path.join(dname, input_file)):
            input_file = input_file
        else:
            continue
        fname = os.path.join(dname, input_file)
        time, Etot = read_data(fname)
        if (np.all(Etot == 0)):
            continue
        Etot[Etot==0] = 1e-10

        # legend
        match = re.search(r'dt(\d*)_(\d+)', dname)
        int_part = match.group(1)
        float_part = match.group(2)
        if int_part == '':
            value = int(float_part) / 100
        else:
            value = float(f"{int_part}.{float_part}")
        legend = r'${%.2f}$ as' % (value)

        # if 2 <= idx < len(globs)-3:
        data_list.append((time, Etot, legend))
        max_diff = max(max_diff, np.max(np.abs(Etot)))

    unit = 'eV'
    multiplier = 1

    for time, Etot, legend in data_list:
        Etot = np.log10(Etot)
        plt.plot(time, Etot * multiplier, label=legend)

    plt.legend(
        ncol=2, loc='best',
        frameon = False,
    )

    plt.xlabel('Time (fs)')
    plt.ylabel(rf'$\log_{{10}}(\Delta E_{{tot}}$ ({unit}))')
    plt.xlim(-0.1,int(time[-1]))
    plt.ylim(-10.1, )

    plt.grid(True)
    plt.savefig(output_file, bbox_inches='tight', dpi=300)
