from hexedpy.utils import *
import matplotlib.pyplot as plt
from matplotlib import colormaps
import numpy as np

axes = [plt.gca()]
plt.figure()
axes.append(plt.gca())
dir_names = [""]
#iters = [f"iter{it:010d}" for it in range(10000, 370000, 10000)]
#iters = ["iter0000230000"]
iters = ["latest1"]
colors = ["blue", "orange", "green", "red"]

for i in range(len(dir_names)):
    for j in range(len(iters)):
        it = iters[j]
        vd = Visualization_data(f"hexed_out{dir_names[i]}/surface_{it}.vtkhdf")
        vd.point_data["angle"] = 180 - np.atan2(vd.point_data["position1"], vd.point_data["position0"])*180/np.pi
        vd.plot("angle", "heat_flux", axes[0], color=f"tab:{colors[i]}")
        vd.plot("angle", "pressure", axes[1], color=f"tab:{colors[i]}")
        #vd.plot("angle", "heat_flux", axes[0], color=colormaps["plasma"](j/len(iters)))
        #vd.plot("angle", "pressure", axes[1], color=colormaps["plasma"](j/len(iters)))
        #vd.plot("angle", "temperature", color=f"tab:{["blue", "orange"][i]}")
axes[0].set_ylabel(r"Heat flux, W/m$^2$")
axes[1].set_ylabel(r"Pressure, Pa")
axes[0].set_ylim(0, 2e5)
#plt.ylabel(r"Temperature, K")
for ax in axes:
    ax.set_xlabel(r"Angle, $\degree$")
    ax.grid(True)
    #plt.ylim(850, 950)

plt.show()
