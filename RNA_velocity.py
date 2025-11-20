import scvelo as scv
import scanpy as sc
import numpy as np
import pandas as pd
import anndata as ad
import os
import loompy
import sys

#merge
ldata=scv.read("/dfs3b/ruic20_lab/jianms1/TG/Jahan/0_Raw/1_Velocyto/dryeye_immune_atlas_combined.loom")
adata=scv.read("/dfs3b/ruic20_lab/jianms1/TG/Jahan/5_Integration_nTop_10K_immuneOnly/Subclustering/1_Integration/dryeye_immune_atlas_MonoMacro.h5ad")

barcodes = [x.split(":", 1)[0] + "_" + x.split(":", 1)[1][:-1] + "-1" for x in ldata.obs.index]
ldata.obs.index = barcodes

ladata = scv.utils.merge(adata, ldata)

ladata.write(f'dryeye_immune_atlas_immuneOnly_MonoMacro_loom_merged_raw.h5ad',compression="gzip")

dims=50#sys.argv[1]
reduction='X_pca'#sys.argv[2]
npcs=50#int(sys.argv[3])

scv.settings.set_figure_params('scvelo',  dpi_save=300)

ladata=scv.read(f"dryeye_immune_atlas_immuneOnly_MonoMacro_loom_merged_raw.h5ad")

ladata.obs['Group'] = ladata.obs['Group'].astype('category')

scv.pl.proportions(ladata, groupby='Group',dpi=300,fontsize=6,figsize=(10,8),save=f'Proportion_by_Group_MonoMacro.pdf')

scv.pp.filter_and_normalize(ladata, min_shared_counts=20, n_top_genes=10000) #the following codes doing similar thing to filter_and_normalize
sc.pp.pca(ladata,n_comps=50)
##sc.pp.neighbors(ladata, n_pcs=30, n_neighbors=30,use_rep='X_scVI')
sc.pp.neighbors(ladata, n_pcs=npcs, n_neighbors=30,use_rep=reduction)
##scv.pp.moments(ladata,n_pcs=30,use_rep='X_scVI')
scv.pp.moments(ladata,n_pcs=npcs,use_rep=reduction)

scv.tl.recover_dynamics(ladata,n_jobs=6)

scv.tl.velocity(ladata, mode='dynamical')
scv.tl.velocity_graph(ladata)

ladata.write(f'dryeye_immune_atlas_immuneOnly_MonoMacro_{reduction}_ndims_{dims}_{npcs}_dynamic.h5ad', compression='gzip')

ladata=sc.read(f'dryeye_immune_atlas_immuneOnly_MonoMacro_{reduction}_ndims_{dims}_{npcs}_dynamic.h5ad')
scv.pl.velocity_embedding_stream(ladata, basis='umap', save=f'dryeye_immune_atlas_immuneOnly_MonoMacro_{reduction}_ndims_{dims}_{npcs}_embedding_stream.pdf',color=['subclass_RPE_V3'], legend_loc='right margin', legend_fontsize=6)#

df = ladata.var
df = df[(df['fit_likelihood'] > .1) & df['velocity_genes'] == True]

kwargs = dict(xscale='log', fontsize=16)
with scv.GridSpec(ncols=3) as pl:
    pl.hist(df['fit_alpha'], xlabel='transcription rate', **kwargs)
    pl.hist(df['fit_beta'] * df['fit_scaling'], xlabel='splicing rate', xticks=[.1, .4, 1], **kwargs)
    pl.hist(df['fit_gamma'], xlabel='degradation rate', xticks=[.1, .4, 1], **kwargs)

#plt.tight_layout()
#plt.style.use('default')  # Reset to default style
#plt.gca().set_facecolor('white')  # Set subplot background to white
#plt.savefig('Kinetic_rate_paramters_histograms.png', dpi=300, bbox_inches='tight', transparent=True)

df1=scv.get_df(ladata, 'fit*', dropna=True)

df1.to_csv(f'Kinetic_rate_paramters_{reduction}_ndims_{dims}_{npcs}.csv',index=True)

scv.tl.latent_time(ladata)

ladata.write(f'snRNA_RPE_subclass_V3_{reduction}_ndims_{dims}_{npcs}_latern_time.h5ad', compression='gzip')

top_genes = ladata.var['fit_likelihood'].sort_values(ascending=False).index[:300]
scv.pl.heatmap(ladata, var_names=top_genes, sortby='latent_time', col_color='PCW', n_convolve=100,save=f'latern_time_{reduction}_ndims_{dims}_{npcs}_heatmap.png')

scv.pl.scatter(ladata, color='latent_time', color_map='gnuplot', size=5,save=f'latern_time_{reduction}_ndims_{dims}_{npcs}_umap.png')

