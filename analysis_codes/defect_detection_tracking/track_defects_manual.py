import numpy as np
import matplotlib.pyplot as plt
import glob
import re
import os
from scipy.optimize import linear_sum_assignment
from scipy.ndimage import gaussian_filter1d


# =====================================================
# USER PARAMETERS
# =====================================================

MAX_JUMP = 3.0          # max displacement between frames
MAX_MISSING = 4         # allow missing detections
MIN_LIFETIME = 10        # minimum track length

SMOOTH_SIGMA = 1.0

# Defect IDs to be used later by the inter-defect distance code
ID1 = 5
ID2 = 6

# =====================================================
# Load defect files
# =====================================================


def extract_time(filename):

    base = os.path.basename(filename)

    m = re.search(r'defect_(\d+)\.txt', base)

    if m is None:
        print("Could not parse:", filename)
        return -1

    return int(m.group(1))

def load_defect_file(fname):

    try:
        data = np.loadtxt(fname)
    except:
        return []

    if data.ndim == 1:
        data = data.reshape(1, -1)

    defects = []

    for row in data:

        if len(row) < 3:
            continue

        defects.append({
            "x": row[0],
            "y": row[1],
            "charge": row[2]
        })

    return defects


# =====================================================
# Track defects
# =====================================================

def track_defects_reference(files, start_frame=30):

    tracks = []

    # ------------------------------------
    # Initialize from reference frame
    # ------------------------------------

    defects0 = load_defect_file(files[start_frame])

    for k, d in enumerate(defects0):

        tracks.append({
            "id": k,
            "charge": d["charge"],
            "frames": [start_frame],
            "x": [d["x"]],
            "y": [d["y"]],
            "missing": 0
        })

    # ------------------------------------
    # Track forward only
    # ------------------------------------

    for frame_idx in range(start_frame + 1, len(files)):

        defects = load_defect_file(files[frame_idx])

        used = np.zeros(len(defects), dtype=bool)

        for tr in tracks:

            best_j = -1
            best_dist = 1e9

            x0 = tr["x"][-1]
            y0 = tr["y"][-1]

            for j, d in enumerate(defects):

                if used[j]:
                    continue

                if abs(d["charge"] - tr["charge"]) > 1e-8:
                    continue

                dx = d["x"] - x0
                dy = d["y"] - y0

                dist = np.sqrt(dx*dx + dy*dy)

                if dist < best_dist:
                    best_dist = dist
                    best_j = j

            if best_j >= 0 and best_dist < MAX_JUMP:

                d = defects[best_j]

                tr["frames"].append(frame_idx)
                tr["x"].append(d["x"])
                tr["y"].append(d["y"])

                tr["missing"] = 0

                used[best_j] = True

            else:

                tr["missing"] += 1

                if tr["missing"] <= MAX_MISSING:

                    tr["frames"].append(frame_idx)

                    tr["x"].append(tr["x"][-1])
                    tr["y"].append(tr["y"][-1])

    return tracks


# =====================================================
# Remove short-lived tracks
# =====================================================

def filter_tracks(tracks):

    return [
        tr for tr in tracks
        if len(tr["frames"]) >= MIN_LIFETIME
    ]


# =====================================================
# Smooth trajectories
# =====================================================

def smooth_tracks(tracks):

    for tr in tracks:

        if len(tr["x"]) > 2:

            tr["x_smooth"] = gaussian_filter1d(
                tr["x"],
                sigma=SMOOTH_SIGMA
            )

            tr["y_smooth"] = gaussian_filter1d(
                tr["y"],
                sigma=SMOOTH_SIGMA
            )

        else:

            tr["x_smooth"] = np.array(tr["x"])
            tr["y_smooth"] = np.array(tr["y"])

    return tracks


# =====================================================
# Save tracks
# =====================================================

def save_tracks(tracks, filename="tracked_defects.txt"):

    with open(filename, "w") as f:

        f.write(
            "# track_id frame_index x y charge\n"
        )

        for tr in tracks:

            for frame, x, y in zip(
                tr["frames"],
                tr["x"],
                tr["y"]
            ):

                f.write(
                    f"{tr['id']} "
                    f"{frame} "
                    f"{x:.6f} "
                    f"{y:.6f} "
                    f"{tr['charge']:.1f}\n"
                )


# =====================================================
# Plot trajectories
# =====================================================

def plot_tracks(tracks):

    plt.figure(figsize=(8,8))

    for tr in tracks:

       if tr["charge"] > 0:
          color = "red"
       else:
          color = "blue"

       plt.plot(tr["x_smooth"], tr["y_smooth"],"-", lw=2, color=color, alpha=0.7)

       # label at track midpoint
       mid = len(tr["x_smooth"]) // 2

       plt.text(tr["x_smooth"][mid], tr["y_smooth"][mid], str(tr["id"]), fontsize=18, color=color)

    plt.xlabel("x")
    plt.ylabel("y")
    
    plt.text(
    tr["x_smooth"][0],
    tr["y_smooth"][0],
    str(tr["frames"][0]),
    fontsize=8
)

    plt.title("Defect trajectories")

    plt.axis("equal")
    plt.xlim(-10,10)
    plt.ylim(-10,10)

    plt.tight_layout()
    plt.show()
    



#======================================================


def plot_frame_with_ids(tracks, frame, director_file=None, savefile=None):

    fig, ax = plt.subplots(figsize=(8, 8))

    # Overlay the nematic director field if its nxy file is available.
    if director_file is not None and os.path.isfile(director_file):
        field = np.loadtxt(director_file)
        if field.ndim == 1:
            field = field.reshape(1, -1)

        if field.shape[1] >= 4:
            x, y = field[:, 0], field[:, 1]
            qxx, qxy = field[:, 2], field[:, 3]
            theta = 0.5 * np.arctan2(qxy, qxx)
            u, v = np.cos(theta), np.sin(theta)

            ax.quiver(
                x, y, u, v,
                angles="xy", scale_units="xy", scale=1.8,
                width=0.0035, pivot="middle", color="0.25",
                headwidth=0, headlength=0, headaxislength=0
            )
        else:
            print(f"Director file has fewer than 4 columns: {director_file}")
    else:
        print(f"Director file not found: {director_file}")

    # Defects and track IDs present in the selected frame.
    for tr in tracks:
        for f, x, y in zip(tr["frames"], tr["x"], tr["y"]):
            if f == frame:
                # Wrap positions into the periodic plotting box [-10, 10).
                xplot = (x + 10.0) % 20.0 - 10.0
                yplot = (y + 10.0) % 20.0 - 10.0
                positive = tr["charge"] > 0
                color = "red" if positive else "blue"
                marker = "o" if positive else "s"
                ax.scatter(xplot, yplot, s=85, c=color, marker=marker,
                          edgecolors="black", linewidths=0.6, zorder=5)
                ax.text(xplot + 0.25, yplot + 0.25, str(tr["id"]),
                        fontsize=9, color=color, weight="bold", zorder=6)

    ax.set_xlim(-10, 10)
    ax.set_ylim(-10, 10)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title(f"Director field and tracked defects (frame {frame})")

    from matplotlib.lines import Line2D
    legend_items = [
        Line2D([0], [0], marker="o", color="w", label="+1/2 defect",
               markerfacecolor="red", markeredgecolor="black", markersize=8),
        Line2D([0], [0], marker="s", color="w", label="-1/2 defect",
               markerfacecolor="blue", markeredgecolor="black", markersize=8),
    ]
    ax.legend(handles=legend_items, loc="upper right")

    plt.tight_layout()
    if savefile is not None:
        plt.savefig(savefile, dpi=300, bbox_inches="tight")
        print(f"Saved director/defect plot: {savefile}")
    plt.show()










# =====================================================
# Save raw detections (all frames)
# =====================================================

def save_all_defects(files, filename="all_defects.txt"):

    with open(filename, "w") as f:

        f.write("# time x y charge\n")

        for file in files:

            time = extract_time(file)

            defects = load_defect_file(file)

            for d in defects:

                f.write(
                    f"{time} "
                    f"{d['x']:.6f} "
                    f"{d['y']:.6f} "
                    f"{d['charge']:.1f}\n"
                )

    print(f"Saved raw detections to {filename}")















# =====================================================
# Main
# =====================================================

if __name__ == "__main__":

    START_FRAME = 7

    INPUT_PATTERN = "kgrow_142.5_boundpair/ens32/data/defect_*.txt"

    files = sorted(
        glob.glob(INPUT_PATTERN),
        key=extract_time
    )

    # Extract kgrow value and ensemble from the input path
    normalized_pattern = INPUT_PATTERN.replace("\\", "/")
    path_match = re.search(
        r"(kgrow_[^/]+)/(ens\d+)",
        normalized_pattern
    )

    if path_match is None:
        raise ValueError(
            "Could not extract kgrow and ensemble from INPUT_PATTERN"
        )

    KGROW = path_match.group(1).replace("kgrow_", "")
    ENS = path_match.group(2)

    TAG = f"kgrow_{KGROW}_{ENS}"

    TRACKED_FILE = f"tracked_defects_{TAG}.txt"
    ALL_DEFECTS_FILE = f"all_defects_{TAG}.txt"
    PARAM_FILE = f"param_{TAG}.txt"

    files = files[START_FRAME:]

    print("Frames:", len(files))

    # Save all detected defects before tracking
    save_all_defects(files, filename=ALL_DEFECTS_FILE)

    tracks = track_defects_reference(files, start_frame=START_FRAME)

    print("Raw tracks:", len(tracks))

    tracks = filter_tracks(tracks)

    print("After lifetime filter:", len(tracks))

    tracks = smooth_tracks(tracks)

    save_tracks(tracks, filename=TRACKED_FILE)

    # Save parameters and filenames for reproducibility and downstream analysis
    with open(PARAM_FILE, "w") as f:
        f.write(f"kgrow={KGROW}\n")
        f.write(f"ensemble={ENS}\n")
        f.write(f"input_pattern={INPUT_PATTERN}\n")
        f.write(f"all_defects_file={ALL_DEFECTS_FILE}\n")
        f.write(f"tracked_file={TRACKED_FILE}\n")
        f.write(f"start_frame={START_FRAME}\n")
        f.write(f"max_jump={MAX_JUMP}\n")
        f.write(f"max_missing={MAX_MISSING}\n")
        f.write(f"min_lifetime={MIN_LIFETIME}\n")
        f.write(f"smooth_sigma={SMOOTH_SIGMA}\n")
        f.write(f"defect_id_1={ID1}\n")
        f.write(f"defect_id_2={ID2}\n")

    print("Saved parameters:", PARAM_FILE)

    plot_tracks(tracks)

    # Plot the director field and tracked defects for the reference frame.
    reference_defect_file = files[START_FRAME]
    reference_time = extract_time(reference_defect_file)
    director_file = os.path.join(
        os.path.dirname(reference_defect_file), f"nxy_{reference_time}.txt"
    )
    director_plot = f"director_defects_{TAG}_frame_{reference_time}.png"
    plot_frame_with_ids(
        tracks, frame=START_FRAME,
        director_file=director_file,
        savefile=director_plot
    )
