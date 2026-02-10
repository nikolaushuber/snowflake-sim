#!/usr/bin/python

import sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from scipy.ndimage import affine_transform

csv_file = sys.argv[1]

data = np.loadtxt(csv_file)

num_rows, _ = data.shape

sheer_30_deg = np.matrix([[1, 0, 0], [0.5, 1, 0], [0, 0, 1]])
squash = np.matrix([[2/(3**0.5), 0, 0], [0, 1, 0], [0, 0, 1]])
trans1 = np.matrix([[1, 0, num_rows/2], [0, 1, num_rows/2], [0, 0, 1]])
trans2 = np.matrix([[1, 0, -num_rows/2], [0, 1, -num_rows/2], [0, 0, 1]])
conv = trans1 * sheer_30_deg * squash * trans2

trans_data = affine_transform(data, conv, cval=-1)

snowflake_colour_map = LinearSegmentedColormap(
    "",
    {'red':   ((0.0, 0.80, 0.80),
               (0.5, 1.00, 0.80),
               (1.0, 0.05, 0.05)),

     'green': ((0.0, 0.80, 0.80),
               (0.5, 1.00, 1.00),
               (1.0, 0.15, 0.15)),

     'blue':  ((0.0, 0.80, 0.80),
               (0.5, 1.00, 1.00),
               (1.0, 0.55, 0.55))
    }
)

fig, ax = plt.subplots(1, 1, figsize=(10,10))
ax.imshow(trans_data, cmap=snowflake_colour_map)
ax.set_axis_off()

if len(sys.argv) == 3:
    plt.savefig(sys.argv[2])
else:
    plt.show()