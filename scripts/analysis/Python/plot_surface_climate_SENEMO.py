#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri May 19 15:47:15 2023

@author: jholt
"""

import numpy as np
import matplotlib.pylab as plt
import sys
sys.path.insert(0,'/home/users/jholt/Git/COAsT/')
import coast
import surfacefields as sf
import cartopy.crs as ccrs  # mapping plots
import geopandas as gpd
plt.ion()
cmap1=sf.lightcolormap(32,2)
cmap1.set_bad([0.75,0.75,0.75])
x_min=-28;x_max=12;y_min=40;y_max=69
x_min=-98;x_max=36.5;y_min=-56;y_max=81.5
config='example_nemo_grid_t.json'
#%% for LMEs
shp_path = '/home/users/jholt/Git/lme-large-marine-ecosystems/polygons/shp/lme66.shp'
gdf = gpd.read_file(shp_path)
#%%
names,dpaths,DOMS,_,year_start,year_stop  = coast.experiments(experiments='experiments_FC.json')
netppmean={}
for iexp in [2,3]:
    EXPNAM=names[iexp]
    ystart=year_start[iexp]
    ystop=year_stop[iexp]
    domain_outpath='/home/users/jholt/work/SENEMO/'

    DOMNAM='SENEMO_FC'
    z_max=200
    fn_data='{0}/{1}/{1}_NS_{2}_{3}_{4}_MonClimate.nc'.format(domain_outpath,DOMNAM,ystart,ystop,EXPNAM)
    fn_domain=DOMS[iexp]
    nemo_t=coast.Gridded(fn_data=fn_data,fn_domain=fn_domain,config=config, no_depths=True)

    j,i,_=nemo_t.find_j_i_list(lon=[x_min,x_max,x_max,x_min],lat=[y_min,y_min,y_max,y_max])
    imin=min(i)
    imax=max(i)
    jmin=min(j)
    jmax=max(j) 
    nemo_t.subset(y_dim=range(jmin,jmax),x_dim=range(imin,imax))
    netppmean[iexp]=np.ma.masked_where(nemo_t.dataset.bottom_level.values==0,
                                     np.mean(nemo_t.dataset['Ptot_NPP_result_monthly_clim'].values,axis=0)
                                       *365/1000
                                       ).squeeze()


#%%
X=nemo_t.dataset.longitude.values
Y=nemo_t.dataset.latitude.values
axs=[0,0]
xylims=[x_min,x_max,y_min,y_max]
#%%
iwant_lme=np.array([14,15,16,17,12,5,6,7,8,9,63,18,19,59,20,21,60,24,22,25,26,27,28,29])
xshift=np.zeros(67)
yshift=np.zeros(67)
xshift[20]=-5
xshift[19]=1
xshift[9]=-1
yshift[12]=-2
yshift[26]=1
yshift[7]=1
xshift[7]=1

fig,axs[1]=plt.subplots(nrows=1,ncols=1,subplot_kw={'projection': ccrs.PlateCarree()},figsize=[11.69,8.27])

#im=axs[0].pcolormesh(netppmean[2],vmin=0,vmax=200,cmap=cmap1)
#axs[0].set_xticks([]);axs[0].set_yticks([])
#axs[0].set_title('netPP surface mean 1991-2000 gCm$^{3}$yr$^{-1}$')
#fig.colorbar(im,ax=axs[0],orientation='vertical')
im2=axs[1].pcolormesh(X,Y,netppmean[3]/netppmean[2]-1,vmin=-1,vmax=1,cmap=cmap1,transform=ccrs.PlateCarree())
axs[1].set_extent(xylims, crs=ccrs.PlateCarree())
axs[1].set_xticks([]);axs[1].set_yticks([])
# add LMEs

axs[1].add_geometries(
    gdf.boundary.geometry,
    crs=ccrs.PlateCarree(),
    facecolor="none",
    edgecolor="black",
    linewidth=1
)
gdf["label_point"] = gdf.geometry.representative_point()
for idx, row in gdf.iterrows():
#    x = gdf.centroid[idx].x
#    y = gdf.centroid[idx].y
    nn = int(row['LME_NUMBER'])
    x = row.label_point.x + xshift[nn]
    y = row.label_point.y + yshift[nn]

    if nn in iwant_lme:
        axs[1].text(
            x,
            y,
            str(nn),
            transform=ccrs.PlateCarree(),
            ha="center",
            va="center",
            fontsize=8,
            fontweight="bold"
        )
    ##

fig.colorbar(im2,ax=axs[1],orientation='vertical')

axs[1].set_title('$\Delta$netPP surface mean (2061-2070) - (1991-2000) Fraction ')


plt.savefig(f'../Figures/netPP_{EXPNAM}.png',dpi=300)