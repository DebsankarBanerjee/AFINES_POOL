#!/usr/bin/env python3
"""Average defect-pair distance time series across ensembles for each kgrow."""

from pathlib import Path
import re
import numpy as np
import matplotlib.pyplot as plt

# Settings
INPUT_DIR = Path("data")       # Folder containing distance_*.txt files
OUTPUT_DIR = Path("plots")
LAST_N_FOR_FINAL_MEAN = 10

# Optional per-file truncation: filename -> number of initial points to keep.
# Leave empty for now (use full time series).
# Example: TRUNCATE_POINTS = {"distance_kgrow_114_boundpair_ens13_defects_10_12.txt": 250}
TRUNCATE_POINTS = {"distance_kgrow_57_boundpair_ens30_defects_10_7.txt": 200,
                   "distance_kgrow_57_boundpair_ens31_defects_4_2.txt": 80,
                   "distance_kgrow_57_boundpair_ens32_defects_2_3.txt": 48,
                   "distance_kgrow_85.5_boundpair_ens1_defects_3_6.txt": 30,
                   "distance_kgrow_85.5_boundpair_ens7_defects_7_6.txt": 60,
                   "distance_kgrow_114_boundpair_ens4_defects_1_5.txt":250,
                   "distance_kgrow_114_boundpair_ens4_defects_3_8.txt":50,
                   "distance_kgrow_114_boundpair_ens13_defects_15_16.txt":75,
                   "distance_kgrow_114_boundpair_ens19_defects_7_11.txt":50,
                   "distance_kgrow_114_boundpair_ens4_defects_3_8.txt":50,
                   "distance_kgrow_114_boundpair_ens23_defects_2_4.txt":25,
                   "distance_kgrow_114_boundpair_ens27_defects_1_3.txt":80,
                   "distance_kgrow_114_boundpair_ens29_defects_8_13.txt":150,
                   "distance_kgrow_142.5_boundpair_ens3_defects_2_4.txt":80,
                   "distance_kgrow_142.5_boundpair_ens32_defects_8_6.txt":120
                    }

NAME_RE = re.compile(
    r"distance_kgrow_([0-9]+(?:\.[0-9]+)?)_boundpair_ens(\d+)_defects_(\d+)_(\d+)\.txt$"
)


def read_file(path):
    data = np.genfromtxt(path, comments="#", invalid_raise=False)
    if data.size == 0:
        raise ValueError("No numeric data")
    data = np.atleast_2d(data)
    if data.shape[1] < 2:
        raise ValueError("Expected columns: time distance")
    data = data[:, :2]
    data = data[np.all(np.isfinite(data), axis=1)]
    if not len(data):
        raise ValueError("No valid numeric rows")

    time, distance = data[:, 0], data[:, 1]
    n = TRUNCATE_POINTS.get(path.name)
    if n is not None:
        if n < 1:
            raise ValueError(f"Invalid truncation value: {n}")
        time, distance = time[:n], distance[:n]

    order = np.argsort(time)
    return time[order], distance[order]


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    files = sorted(INPUT_DIR.glob("distance_kgrow_*_boundpair_ens*_defects_*_*.txt"))
    grouped = {}

    for path in files:
        match = NAME_RE.match(path.name)
        if not match:
            continue
        kgrow = float(match.group(1))
        try:
            time, distance = read_file(path)
        except (ValueError, OSError) as exc:
            print(f"Skipping {path.name}: {exc}")
            continue
        if distance[0] == 0:
            print(f"Skipping {path.name}: initial distance is zero")
            continue

        grouped.setdefault(kgrow, []).append({
            "filename": path.name,
            "time": time,
            "distance": distance,
            "normalized": distance / distance[0],
        })

    if not grouped:
        raise RuntimeError(f"No matching distance files found in {INPUT_DIR.resolve()}")

    # Plot mean r(t)/r(0). Each pair file contributes within its time range.
    fig, ax = plt.subplots(figsize=(7.2, 5.2))
    curve_data = []

    for kgrow in sorted(grouped):
        records = grouped[kgrow]
        times = np.unique(np.concatenate([r["time"] for r in records]))
        vals = np.full((len(records), len(times)), np.nan)

        for i, record in enumerate(records):
            t, y = record["time"], record["normalized"]
            valid = (times >= t[0]) & (times <= t[-1])
            vals[i, valid] = np.interp(times[valid], t, y)

        counts = np.sum(np.isfinite(vals), axis=0)
        mean = np.divide(
            np.nansum(vals, axis=0), counts,
            out=np.full(len(times), np.nan), where=counts > 0
        )
        ax.plot(times, mean, label=fr"$k_{{grow}}={kgrow:g}$")
        curve_data.extend((kgrow, t, m, int(c)) for t, m, c in zip(times, mean, counts))

    ax.set_xlabel("Time")
    ax.set_ylabel(r"Mean $r(t)/r(0)$")
    ax.set_title("Mean normalized defect-pair distance")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / "mean_normalized_distance_vs_time.png", dpi=300)
    plt.close(fig)

    # Plot mean final distance vs kgrow. First calculate each file's mean
    # over its last LAST_N_FOR_FINAL_MEAN points, then average across files.
    kgrows, final_means, final_sems = [], [], []
    summary = []
    for kgrow in sorted(grouped):
        per_file = []
        for record in grouped[kgrow]:
            d = record["distance"]
            per_file.append(np.mean(d[-min(LAST_N_FOR_FINAL_MEAN, len(d)):]))
        per_file = np.asarray(per_file)
        mean = float(np.mean(per_file))
        sem = float(np.std(per_file, ddof=1) / np.sqrt(len(per_file))) if len(per_file) > 1 else 0.0
        kgrows.append(kgrow)
        final_means.append(mean)
        final_sems.append(sem)
        summary.append((kgrow, len(per_file), mean, sem))
        
    # weighted fit based on uncertainty (sem)
    # Degree 1 polynomial; returns [slope, intercept] and covariance matrix
    print(np.size(final_sems), np.reciprocal(final_sems))
    coeffs, cov = np.polyfit(kgrows, final_means, deg=1, w=np.reciprocal(final_sems), cov=True)
    slope, intercept = coeffs
    slope_err, intercept_err = np.sqrt(np.diag(cov))
    
    print(f"Slope: {slope:.3f} ± {slope_err:.3f}")    
    print(f"Intercept: {intercept:.3f} ± {intercept_err:.3f}")

    # Save the exact data used in the mean-final-distance plot
    final_data_file = OUTPUT_DIR / "mean_final_distance_vs_kgrow.txt"

    with open(final_data_file, "w") as out:
        out.write("# kgrow  number_of_pair_files  mean_final_distance  SEM\n")
        out.write(
            f"# Final distance averaged over the last "
            f"{LAST_N_FOR_FINAL_MEAN} points of each pair time series.\n"
        )

        for kgrow, n_pairs, mean, sem in summary:
            out.write(f"{kgrow:.8g} {n_pairs:d} {mean:.10g} {sem:.10g}\n")

    fig, ax = plt.subplots(figsize=(6.5, 4.8))
    ax.errorbar(kgrows, final_means, yerr=final_sems, marker="o", capsize=3)
    ax.set_xlabel(r"$k_{grow}$")
    ax.set_ylabel(f"Mean final distance (last {LAST_N_FOR_FINAL_MEAN} points)")
    ax.set_title("Final defect-pair distance vs growth parameter")
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / "mean_final_distance_vs_kgrow.png", dpi=300)
    plt.close(fig)

    with open(OUTPUT_DIR / "mean_distance_summary.txt", "w") as out:
        out.write("# kgrow number_of_pair_files mean_final_distance SEM\n")
        for row in summary:
            out.write(f"{row[0]:g} {row[1]} {row[2]:.8g} {row[3]:.8g}\n")
        out.write("\n# normalized curves: kgrow time mean_r_over_r0 number_contributing\n")
        for row in curve_data:
            out.write(f"{row[0]:g} {row[1]:.8g} {row[2]:.8g} {row[3]}\n")

    print(f"Processed {sum(len(v) for v in grouped.values())} files.")
    print(f"Results saved in {OUTPUT_DIR.resolve()}")


if __name__ == "__main__":
    main()
