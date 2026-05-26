#!/usr/bin/env python3
import os
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
plt.style.use('classic')
plt.rcParams['mathtext.fontset'] = 'dejavusans'
plt.rcParams['font.size'] = 10

data = np.loadtxt("current.txt")
time = data[:, 0]

units = [r'$\mathrm{\mu A}$', r'$\mathrm{\mu A/\AA^2}$', r'$\mathrm{\mu A/\AA^2}$']
dimension = data.shape[1]-1

def avg_data(data):
  avg = np.zeros(len(data))
  for j, x in enumerate(data):
    avg[j:] += x
  for j in range(len(avg)):
    avg[j] /= (j+1)
  return avg
def plot(time, data, ylabel=None):
  plt.plot(time, data)

  plt.grid(True)
  plt.xlabel('Time (fs)')
  if ylabel:
    plt.ylabel(f'{ylabel} ({units[dimension-1]})')
  plt.tight_layout()

i = 1
fig, ax = plt.subplots(figsize=(4, 3))

avg = avg_data(data[:,i])
plot(time, avg, ylabel=r'$\tilde{J}_z$')
plt.savefig("J_avg.png", dpi=300)
plt.cla()

plot(time, data[:,i], ylabel=r'$J_z$')
plt.savefig("J_inst.png", dpi=300)
plt.cla()
