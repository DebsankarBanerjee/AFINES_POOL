import numpy as np
import matplotlib.pyplot as plt
import os

# Parameters
er = 1e-4
nm = 370
L0 = 20
binw = 0.2
nmax = 15

dirname = f""

# Load all bead data
nem_file = "data/meannematic_0505_0514.txt"
l1 = np.loadtxt(nem_file).flatten()

pol_file = "data/meanpolsort_0505_0514.txt"
l2 = np.loadtxt(pol_file).flatten()

G_vals = l1[:,1]

pol_vals = l2[:,4]
nem_vals = l1[:,2]





ens_dirs = [f"../OUTPUT/05052023/ens{i}" for i in range(1, 9)]

# Bin setup
binpos = np.arange(0, nmax + binw, binw)
bincen = np.arange(binw / 2, nmax, binw)
nbins = len(bincen)

# Accumulators
ppall_list = []
ppbarb_list = []
polsort_list = []
intpolsort_list = []

# Loop over all ens directories
for dirname in ens_dirs:
    try:
        # Load all bead data
        allbead_file = os.path.join(dirname, "polar/data/allbead_tlarge.txt")
        l = np.loadtxt(allbead_file).flatten()

        counts, _ = np.histogram(l, bins=binpos, density=True)
        ppall = (counts * (L0 * L0)) / (2 * np.pi * bincen * binw)

        # Load barbed bead data
        barbed_file = os.path.join(dirname, "polar/data/barbed_tlarge.txt")
        l = np.loadtxt(barbed_file).flatten()

        counts, _ = np.histogram(l, bins=binpos, density=True)
        ppbarb = (counts * (L0 * L0)) / (2 * np.pi * bincen * binw)

        # Compute polsort
        with np.errstate(divide='ignore', invalid='ignore'):
            polsort = np.where(ppall != 0, ppbarb / ppall, np.nan)

        # Remove NaNs for integration
        valid = ~np.isnan(polsort)
        xi = np.column_stack((bincen[valid], polsort[valid]))
        intpol = np.trapz(xi[:, 1], xi[:, 0])

        # Save per-directory values if needed (optional)
        ppall_list.append(ppall)
        ppbarb_list.append(ppbarb)
        polsort_list.append(polsort)
        intpolsort_list.append(intpol)

        print(f"[✓] {dirname} → intpolsort = {intpol:.4f}")

    except Exception as e:
        print(f"[✗] Failed in {dirname}: {e}")

# Convert to arrays and average
ppall_avg = np.nanmean(ppall_list, axis=0)
ppbarb_avg = np.nanmean(ppbarb_list, axis=0)
polsort_avg = np.nanmean(polsort_list, axis=0)
intpolsort_avg = np.nanmean(intpolsort_list)

# Save averaged distributions
np.savetxt("average_distribution.txt",
           np.column_stack((bincen, ppall_avg, ppbarb_avg)),
           header="binpos\tppall_avg\tppbarb_avg", fmt="%.6f")

# Save integrated polsort value
with open("average_polsort_integral.txt", 'w') as f:
    f.write(f"# Average integrated polsort across all ens folders\n")
    f.write(f"{intpolsort_avg:.6f}\n")

# Plot the averaged polsort
plt.figure(figsize=(8, 6))
plt.plot(bincen, polsort_avg, linewidth=2.5, label="Average $g_{barb}(r)/g(r)$")
plt.xlabel("r (μm)")
plt.ylabel(r"$g_{barb}(r)/g(r)$")
plt.xlim([0, 10])
plt.grid(True)
plt.xticks(fontsize=14)
plt.yticks(fontsize=14)
plt.box(True)
plt.legend()
plt.tight_layout()
plt.savefig("polsort_average_plot.png", dpi=300)
plt.show()

