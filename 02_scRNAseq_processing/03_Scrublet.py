import os, sys

import scrublet as scr
import scipy.io
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


input_dir =  sys.argv[1]
sample = sys.argv[2]
print(f"Starting load reads for {sample} ...")

counts_matrix = scipy.io.mmread(input_dir + '/matrix.mtx.gz').T.tocsc() 
out_df = pd.read_csv(input_dir + '/barcodes.tsv.gz', header = None, index_col=None, names=['barcode'])

print(f"Scrubleting {sample} ...")

scrub = scr.Scrublet(counts_matrix, expected_doublet_rate=0.06)

doublet_scores, predicted_doublets = scrub.scrub_doublets(min_counts=2, min_cells=3, min_gene_variability_pctl=85, n_prin_comps=30)
 
# doublets ratio
print (scrub.detected_doublet_rate_)

scrub.set_embedding('UMAP', scr.get_umap(scrub.manifold_obs_, 10, min_dist=0.3))

plt.figure(figsize=(8, 6), dpi=300) 
scrub.plot_embedding('UMAP', order_points=True)
output_filename = os.path.join("doubletsUMAP/",f"{sample}_scrublet.png")
plt.savefig(output_filename, bbox_inches='tight', dpi=300)
plt.close()


out_df['doublet_scores'] = doublet_scores
out_df['predicted_doublets'] = predicted_doublets
out_df['sample'] = sample
out_df.to_csv(f"{sample}_doublet.csv", index=False,header=True)
# out_df.head()
