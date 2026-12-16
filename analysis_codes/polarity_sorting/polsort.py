import numpy as np
import matplotlib.pyplot as plt

# Parameters
er = 1e-4
nm = 370
L0 = 20
binw = 0.2
nmax = 15

dirname = "g20ens4"

# Load all bead data
c = np.loadtxt(f"{dirname}/polar/data/allbead_tlarge.txt")
l = c.flatten()  # Ensure it's a 1D array

# Histogram for P(n)
binpos = np.arange(0, nmax + binw, binw)
bincen = np.arange(binw / 2, nmax, binw)

counts, _ = np.histogram(l, bins=binpos, density=True)
ppall = (counts * (L0 * L0)) / (2 * np.pi * bincen * binw)

psum = np.sum(counts * binw)
print(f"psum for all beads: {psum}")

# Load barbed data
c = np.loadtxt(f"{dirname}/polar/data/barbed_tlarge.txt")
l = c.flatten()  # Ensure it's a 1D array

# Histogram for barbed data
counts, _ = np.histogram(l, bins=binpos, density=True)
ppbarb = (counts * (L0 * L0)) / (2 * np.pi * bincen * binw)

# Save ppbarb data
output_filename = f"{dirname}_gr_barb.txt"
with open(output_filename, 'w') as f:
    for i in range(len(ppbarb)):
        f.write(f"{bincen[i]:.6f} {ppbarb[i]:.6f}\n")

psum = np.sum(counts * binw)
print(f"psum for barbed beads: {psum}")

# Compute polarization sort
polsort = ppbarb / ppall

# Remove NaN values before integration
valid_idx = ~np.isnan(polsort)
xi = np.column_stack((bincen[valid_idx], polsort[valid_idx]))

# Numerical integration using trapezoidal rule
intpolsort = np.trapz(xi[:, 1], xi[:, 0])
print(f"Integrated polsort: {intpolsort}")

# Save bin positions, ppall, and ppbarb in an output file
dist_output_filename = f"{dirname}_distribution.txt"
with open(dist_output_filename, 'w') as f:
    f.write("binpos\tppall\tppbarb\n")  # Header
    for i in range(len(ppall)):
        f.write(f"{bincen[i]:.6f}\t{ppall[i]:.6f}\t{ppbarb[i]:.6f}\n")

print(f"Saved distribution data in {dist_output_filename}")

# Plot the results
plt.figure(figsize=(8, 6))
plt.plot(bincen, polsort, linewidth=2.5)
plt.xlabel("r (μm)")
plt.ylabel(r"$g_{barb}(r)/g(r)$")
plt.xlim([0, 10])
plt.grid(True)
plt.xticks(fontsize=14)
plt.yticks(fontsize=14)
plt.box(True)
plt.show()
