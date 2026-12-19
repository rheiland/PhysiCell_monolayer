
import sys
import os
import glob
from pyMCDS import pyMCDS
import numpy as np
import matplotlib.pyplot as plt

def fix_hist_step_vertical_line_at_end(ax):
    """
    Helper function to remove the vertical line artifact from a step-type histogram.
    """
    for poly in ax.findobj(plt.Polygon):
        # Retrieve the vertices and remove the last one, which is the final vertical line
        new_vertices = poly.get_xy()[:-1]
        poly.set_xy(new_vertices)

argc=len(sys.argv)
print("argc= ",argc)
if argc < 5:
    print("Missing <num_runs> <cdf_dir> <dir_prefix> <f_i or a_i>")
    print("e.g., 100 cdf_1000cells out_cells1000_  a_i")
    sys.exit()

print('argv[0]=',sys.argv[0])
# cell_scalar_name = sys.argv[1]
print('argv[1]=',sys.argv[1])
max_runs = int(sys.argv[1])
output_dir_base = sys.argv[2]
dir_prefix = sys.argv[3]
cell_scalar_name = sys.argv[4]

fig = plt.figure(figsize=(5, 5))

for idx in range(max_runs):  # for each of the dirs/replicate runs
    xml_file_root = "output%08d.xml" % idx
    output_dir = f'{output_dir_base}/{dir_prefix}{idx}'
    print(idx,")  ------- output_dir= ",output_dir)
    xml_pattern = output_dir + "/" + "output*.xml"
    xml_files = glob.glob(xml_pattern)
    xml_files.sort()
    print("xml_files= ",xml_files)
    last_file = xml_files[-1]
    print("-------- last_file =",last_file )
    xml_file_root = os.path.basename(last_file)
    # print("xml_file_root =",xml_file_root )
    print
    mcds = pyMCDS(xml_file_root, output_dir, microenv=False, graph=False, verbose=False)
    # df_cells = self.get_mcds_cells_df(mcds)
    df_cells = mcds.get_cell_df()
    cell_scalar = df_cells[cell_scalar_name]
    # if cell_scalar.max() < 0.4:
    #     print("max = ",cell_scalar.max())
    if idx == 0:
        all_vals = cell_scalar
    else:
        # all_vals = np.concatenate((all_vals, cell_scalar), axis=0)
        all_vals = np.concatenate((all_vals, cell_scalar), axis=0)
    # print(cell_scalar)
nbins = 30
nbins = 50
density_flag = False
density_flag = True

plt.hist(all_vals, bins=50, color='skyblue', edgecolor='black') 

#   ------  1st plot: histogram ----------------
plt.xlabel(cell_scalar_name )
plt.ylabel(f"counts ({1000} cells x {max_runs} runs)")
title_str = f"PhysiCell: {cell_scalar_name}"
plt.title(title_str)
plt.show()  # if I don't show the plot here, it seems to be smeared across the 2nd plot!

#--------------------------------------------------------
#   ------  2nd plot: CDF ----------------
# plt.hist(all_vals, bins=nbins, cumulative=True, label='CDF', histtype='step', alpha=0.8, color='r')
# use "density=True"  to get normalized [0,1] y-axis
# plt.hist(all_vals, bins=100, density=True, cumulative=True, label='CDF', histtype='step', color='b')

# n, bins = np.histogram(all_vals, bins=30, density=True)
# n, bins = np.histogram(all_vals, bins=100, density=True, cumulative=True)
# plt.step(bins[:-1], n, where='pre') 
# plt.step(bins, n, where='pre') 

# H,X1 = np.histogram(all_vals, bins=50, density=True)   # normed is deprecated
H,X1 = np.histogram(all_vals, bins=100, density=True)   # normed is deprecated
dx = X1[1] - X1[0]
F1 = np.cumsum(H)*dx

plt.plot(X1[1:], F1, 'b')   # smooth plot

# print("all_vals/total_count=",all_vals/total_count)
# plt.hist(all_vals/total_count, bins=nbins, cumulative=True, label='CDF', histtype='step', color='r')

# plt.hist(all_vals, bins=nbins, cumulative=True, label='CDF',  alpha=0.8, color='k')  # fill AUC
# plt.hist(all_vals, bins=nbins, cumulative=False, label='CDF', histtype='step', alpha=0.8, color='k')
# plt.axvline(x=q2, color='b', linestyle='--', label="50th Percentile (Median)")
#plt.axvline(x=p95, color='r', linestyle='--', label="95th Percentile")

# latest:  0, 95, 99, 99.9, 99.95 (same percentiles for beta and gamma)
#          0, 95, 99, 99.9, 99.95
print("all_vals=",all_vals)
print("all_vals.sort()=",all_vals.sort())
actual = []
prange = range(0,101)
print("prange=",prange)
for p in range(0,101):
    # actual.append(np.percentile(all_vals, p))
    actual_val = np.percentile(all_vals, p)
    actual.append(actual_val)
    print(f"{p} --> {actual_val}")

# plt.axvline(x=p95, color='r', linestyle='--', label="95th Percentile")

print("actual=",actual)
title_str = f"PhysiCell: {cell_scalar_name} %s: 0, 95, 99, 99.9 99.95"

plt.title(title_str)
plt.show()