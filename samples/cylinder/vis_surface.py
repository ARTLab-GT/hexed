from hexedpy.utils import *
import matplotlib.pyplot as plt
import numpy as np

vd = Visualization_data("hexed_out/surface_latest1.vtkhdf")
vd.point_data["angle"] = 180 - np.atan2(vd.point_data["position1"], vd.point_data["position0"])*180/np.pi
vd.plot("angle", "heat_flux", color="k")
plt.grid(True)
plt.xlabel(r"Angle, $\degree$")
plt.ylabel(r"Heat flux, W/m$^2$")
plt.ylim(0, plt.ylim()[1])
plt.show()
