import numpy as np
import xarray as xr
from pathlib import Path
import matplotlib.pyplot as plt
from rss_plotting.global_map import plot_global_map
from cdo import Cdo

cdo = Cdo()


path_to_ERA5_land_mask = '/mnt/n/data/model/CMIP7/land_sea_mask_from_ERA5/land_sea_mask.nc'
path_to_telsem_emissivity_climatology = '/mnt/n/data/model/CMIP7/land_emiss_from_telsem/telsem_1deg_emissivity_grids.nc'

ds_land = xr.open_dataset(path_to_ERA5_land_mask,engine="netcdf4")
path_to_ERA5_land_mask = '/mnt/n/data/model/CMIP7/land_sea_mask_from_ERA5/land_sea_mask.nc'
path_to_ERA5_grid =      '/mnt/n/data/model/CMIP7/land_sea_mask_from_ERA5/grid_era5_1440x721.txt'
grid_string = 'r360x181'
ds_land = cdo.remapcon(grid_string, input=path_to_ERA5_land_mask, returnXDataset=True)
ds_emiss = xr.open_dataset(path_to_telsem_emissivity_climatology,engine="netcdf4")

land = ds_land['lsm'].values[0,:,:]
emiss = ds_emiss['emiss'].values[0,:,:]

plot_global_map(land, title='ERA5 Land Mask', cmap='viridis', vmin=0, vmax=1)
plot_global_map(emiss, title='Telsem2 Emissivity Climatology', cmap='viridis', vmin=0.5, vmax=1)

emiss = np.where(land < 0.8, 0.92, emiss)
plot_global_map(emiss, title='Telsem2 Emissivity Climatology', cmap='viridis', vmin=0.5, vmax=1)



print()