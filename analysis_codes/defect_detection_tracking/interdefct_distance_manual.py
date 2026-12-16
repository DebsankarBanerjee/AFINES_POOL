import numpy as np
import matplotlib.pyplot as plt


# ==========================================
# READ PARAMETERS FROM TRACKING OUTPUT
# ==========================================

import glob
import os

PARAM_FILES = sorted(glob.glob("param_kgrow_*_ens*.txt"))

if len(PARAM_FILES) == 0:
    raise FileNotFoundError("No param_kgrow_*_ens*.txt file found.")

if len(PARAM_FILES) > 1:
    raise RuntimeError(
        "More than one parameter file found. Keep only the parameter "
        "file corresponding to the tracking data being analyzed."
    )

PARAM_FILE = PARAM_FILES[0]

params = {}
with open(PARAM_FILE) as f:
    for line in f:
        line = line.strip()
        if line and not line.startswith("#") and "=" in line:
            key, value = line.split("=", 1)
            params[key.strip()] = value.strip()

ID1 = int(params["defect_id_1"])
ID2 = int(params["defect_id_2"])
INPUT_FILE = params["tracked_file"]

KGROW = params["kgrow"]
ENS = params["ensemble"]

TAG = f"kgrow_{KGROW}_{ENS}"

OUTPUT_FILE = f"distance_{TAG}_defects_{ID1}_{ID2}.txt"
DISTANCE_PLOT = f"distance_{TAG}_defects_{ID1}_{ID2}.png"
TRAJECTORY_PLOT = f"trajectory_{TAG}_defects_{ID1}_{ID2}.png"

print("Parameter file:", PARAM_FILE)
print("Input tracking file:", INPUT_FILE)
print("Defect IDs:", ID1, ID2)


# ==========================================
# LOAD TRACKS
# ==========================================

data = np.loadtxt(INPUT_FILE)

track_id = data[:,0].astype(int)
frame    = data[:,1].astype(int)
x        = data[:,2]
y        = data[:,3]
charge   = data[:,4]


# ==========================================
# EXTRACT TWO DEFECTS
# ==========================================

mask1 = (track_id == ID1)
mask2 = (track_id == ID2)

frames1 = frame[mask1]
frames2 = frame[mask2]

x1 = x[mask1]
y1 = y[mask1]

x2 = x[mask2]
y2 = y[mask2]


# ==========================================
# FIND COMMON FRAMES
# ==========================================

common_frames = np.intersect1d(frames1, frames2)

distances = []

for f in common_frames:

    i1 = np.where(frames1 == f)[0][0]
    i2 = np.where(frames2 == f)[0][0]

    dx = x1[i1] - x2[i2]
    dy = y1[i1] - y2[i2]

    d = np.sqrt(dx*dx + dy*dy)

    distances.append([f, d])

distances = np.array(distances)


# ==========================================
# SAVE
# ==========================================

np.savetxt(
    OUTPUT_FILE,
    distances,
    fmt=["%d","%.6f"],
    header="frame distance"
)

print("Saved:", OUTPUT_FILE)


# ==========================================
# PLOT DISTANCE VS TIME
# ==========================================

plt.figure(figsize=(7,4))

plt.plot(
    distances[:,0],
    distances[:,1],
    '-o'
)

plt.xlabel("Frame")
plt.ylabel("Distance")

plt.title(
    f"Distance between defect {ID1} and defect {ID2}"
)

plt.tight_layout()

plt.savefig(
    DISTANCE_PLOT,
    dpi=300
)

plt.show()


# ==========================================
# OPTIONAL: TRAJECTORIES
# ==========================================

plt.figure(figsize=(6,6))

plt.plot(x1, y1, '-o', label=f'ID {ID1}')
plt.plot(x2, y2, '-o', label=f'ID {ID2}')

plt.xlabel("x")
plt.ylabel("y")

plt.axis("equal")
plt.xlim(-10,10)
plt.ylim(-10,10)

plt.legend()

plt.title("Defect trajectories")

plt.tight_layout()

plt.savefig(
    TRAJECTORY_PLOT,
    dpi=300
)

plt.show()
