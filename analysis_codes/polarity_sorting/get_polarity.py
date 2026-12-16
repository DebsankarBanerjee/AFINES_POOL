import numpy as np
from datetime import datetime, timedelta
from scipy.interpolate import interp1d
import os

# Parameters
er = 1e-4
nm = 370
L0 = 20
binw = 0.2
nmax = 15

# Bin setup
binpos = np.arange(0, nmax + binw, binw)
bincen = np.arange(binw / 2, nmax, binw)
nbins = len(bincen)

# Parameters
base_path = "../OUTPUT/"
subdirs = [f"ens{i}" for i in range(1, 9)]
file_path_1 = "polar/data/allbead_tlarge.txt"
file_path_2 = "polar/data/barbed_tlarge.txt"
varG_list = [1.0, 2.5, 5.0, 7.5, 10.0, 12.5, 15.0, 17.5, 20.0, 25.0]
block_size = 10

# Generate list of folder dates (excluding 03312025)
start_date = datetime.strptime("05052023", "%m%d%Y")
end_date = datetime.strptime("05182023", "%m%d%Y")
delta = timedelta(days=1)

folder_dates = []
while start_date <= end_date:
    date_str = start_date.strftime("%m%d%Y")
    if date_str != "05092023" or date_str !="05102023" or date_str !="05112023" or date_str !="05122023":
        folder_dates.append(date_str)
    start_date += delta

# Split into blocks of 10 folders
blocks = [folder_dates[i:i + block_size] for i in range(0, len(folder_dates), block_size)]

# Loop through each block
for block_index, block in enumerate(blocks):
    # Ensure block has exactly 10 folders (skip smaller last block if desired)
    if len(block) < 10:
        print(f"[Info] Skipping short block: {block}")
        continue

    # Block name: based on first and last folder MMDD
    block_start = block[0][:4]  # e.g., '0301'
    block_end = block[-1][:4]   # e.g., '0310'
    output_filename = f"data/meanpolsort_{block_start}_{block_end}.txt"

    with open(output_filename, "w") as f_out:
        f_out.write("# Folder VarG MeanBend SEM_Bend\n")

        for i, folder in enumerate(block):
            varG = varG_list[i % 10]
            # Accumulators
            ppall_list = []
            ppbarb_list = []
            polsort_list = []
            intpolsort_list = []
            intbarb_list = []

            for subdir in subdirs:
                fpath1 = os.path.join(base_path, folder, subdir, file_path_1)
                fpath2 = os.path.join(base_path, folder, subdir, file_path_2)

                try:   
                    # Load all bead data
                    l = np.loadtxt(fpath1).flatten()
                    counts, _ = np.histogram(l, bins=binpos, density=True)
                    ppall = (counts * (L0 * L0)) / (2 * np.pi * bincen * binw)
                    
                    # Load barbed bead data
                    l = np.loadtxt(fpath2).flatten()
                    counts, _ = np.histogram(l, bins=binpos, density=True)
                    ppbarb = (counts * (L0 * L0)) / (2 * np.pi * bincen * binw)
                    
                    # Compute polsort
                    with np.errstate(divide='ignore', invalid='ignore'):
                        polsort = np.where(ppall != 0, ppbarb / ppall, np.nan)
                    
                    # Remove NaNs for integration
                    valid = ~np.isnan(polsort)
                    xi = np.column_stack((bincen[valid], polsort[valid]))
                    
                    
                    # Define desired interpolation region (e.g., from 0 to 10)
                    #x_new = np.linspace(0, 10, 100)  # 100 points between 0 and 10

                    # Create interpolating function
                    #f_interp = interp1d(x, y, kind='linear', bounds_error=False, fill_value="extrapolate")

                    # Evaluate at new points
                    #y_new = f_interp(x_new)
                    
                    
                    mask = (xi[:, 0] >= 0) & (xi[:, 0] <= 10)  # you can use any condition here
                    filtered_x = xi[mask, 0]
                    filtered_y = xi[mask, 1]
                    intpol = np.trapz(filtered_y, filtered_x)
                    
                    # integrate over ppbarb
                    xi = np.column_stack((bincen, ppbarb))
                    mask = (xi[:, 0] >= 0) & (xi[:, 0] <= 10)  # you can use any condition here
                    filtered_x = xi[mask, 0]
                    filtered_y = xi[mask, 1]
                    intbarb = np.trapz(filtered_y, filtered_x)
                    
                    
                    
                    # Save per-directory values if needed (optional)
                    ppall_list.append(ppall)
                    ppbarb_list.append(ppbarb)
                    polsort_list.append(polsort)
                    intpolsort_list.append(intpol)
                    intbarb_list.append(intbarb)

                    print(f"[✓] {subdir} → intpolsort = {intpol:.4f}")

                except Exception as e:
                    print(f"[✗] Failed in {subdir}: {e}")

            # Convert to arrays and average
            ppall_avg = np.nanmean(ppall_list, axis=0)
            ppbarb_avg = np.nanmean(ppbarb_list, axis=0)
            polsort_avg = np.nanmean(polsort_list, axis=0)
            intpolsort_avg = np.nanmean(intpolsort_list)
            intpolsort_sem = np.nanstd(intpolsort_list)/ np.sqrt(len(intpolsort_list))
            intbarb_avg = np.nanmean(intbarb_list)
            intbarb_sem = np.nanstd(intbarb_list)/ np.sqrt(len(intbarb_list))

            # Save averaged distributions
            np.savetxt(f"data/average_distribution_{folder}_{varG}.txt", np.column_stack((bincen, ppall_avg, ppbarb_avg)),
           header="bincen\tppall_avg\tppbarb_avg\tpolsort_avg", fmt="%.6f")

            # Save integrated polsort value
            print(folder)
            f_out.write(f"{folder} {float(varG):.1f} {float(intpolsort_avg):.6f} {float(intpolsort_sem):.6f} {float(intbarb_avg):.6f} {float(intbarb_sem):.6f}\n")
            
            
            
            
            
            
            
            
            
            
            
            
            
            

