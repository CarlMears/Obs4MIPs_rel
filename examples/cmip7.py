"""Read ERA5 daily surface and profile data."""

import logging
from collections.abc import Sequence
from pathlib import Path
import glob
from typing import NamedTuple, Optional, Union

import numpy as np
import xarray as xr
from cdo import Cdo
#from netCDF4 import Dataset
from numpy.typing import NDArray
import matplotlib.pyplot as plt

from rss_plotting.global_map import plot_global_map

def cmip7_monthly_files(model_id : str, experiment : str, run_id : str, path_to_cmip : Path,include_zg = False) -> dict:
    
    variables_prefix = ['huss','hus','ps','siconc','ta','tas']
    if include_zg:
        variables_prefix.append('zg')

    # use ta as the anchor file
    ta_search_path = path_to_cmip/ f'{model_id}' / f'{experiment}' / f'{run_id}' / f'ta_tavg-*.nc'
    ta_file_list = glob.glob(str(ta_search_path))
    if len(ta_file_list) == 0:
        raise Exception(f"No files found for search path: {ta_search_path}")
    
    file_dict = {}
    for ta_file in ta_file_list:

        suffix = ta_file.split('_historical_')[-1]
        date_str = suffix[-16:-3]
        file_dict_this_date = {'ta': ta_file}

        for var_prefix in variables_prefix:
            if var_prefix == 'ta':
                continue
            search_path = path_to_cmip/ f'{model_id}' / f'{experiment}' / f'{run_id}' / f'{var_prefix}_tavg*{suffix}'
            file_list = glob.glob(str(search_path))
            #print(f'Number of files = {len(file_list)}')
            if len(file_list) == 0:
                raise Exception(f"No files found for search path: {search_path}")
            if len(file_list) > 1:
                raise Exception(f"Multiple files found for search path: {search_path}")
            file_dict_this_date[var_prefix] = file_list[0]
        file_dict[date_str] = file_dict_this_date

    
    return file_dict

def read_cmip7_data_monthly(
    input_files: dict,
    path_to_clim_data: Path,
    grid_string = 'None',  #'r144x72'
    log = None
) -> dict:
    
    """
    Read CMIP surface/levels files.
    Regrid the data to the specified grid if grid_string is not None.
    "None" means use the native grid of the ta file.
    note: regridding is slow for the 3d fields, so it is recommended to use the native grid of the ta file.
    """

    cdo = Cdo()
    return_dict = {}

    if grid_string is None:
        # use the the grid for the ta file
        ta_file = input_files['ta']

    for key in input_files.keys():
        file_to_read = input_files[key]
        if log is not None:
            log.info(f"Reading CMIP file: {input_files[key]}")
        if grid_string is None:
            if key in ['ta','hus','clw']:
                ds = xr.open_dataset(file_to_read,engine="netcdf4")
            else:
                ds = cdo.remapcon(ta_file, input=file_to_read, returnXDataset=True)
        else:
            ds = cdo.remapcon(grid_string, input=file_to_read, returnXDataset=True)
        return_dict[key] = ds

    #use the land mask from ERA5
    if log is not None:
        log.info('Using and mask from ERA5')
    path_to_ERA5_land_mask = str(path_to_clim_data / 'land_sea_mask_from_ERA5' / 'land_sea_mask.nc')
    path_to_ERA5_grid =      str(path_to_clim_data / 'land_sea_mask_from_ERA5' / 'grid_era5_1440x721.txt')
    if grid_string is None:
        ds_land = cdo.remapcon(ta_file, input=f"-setgrid,{path_to_ERA5_grid} {path_to_ERA5_land_mask}",returnXDataset=True)
    else:
        ds_land = cdo.remapcon(grid_string, input=path_to_ERA5_land_mask, returnXDataset=True)
    if ds_land['lsm'].shape[0] == 1:
        ds_land = ds_land.squeeze()
    return_dict['lsm'] = ds_land

    #use wind climatology from ERA5
    
    path_to_ERA5_wind_climatology = str(path_to_clim_data / 'wind_clim_from_ERA5' / 'ERA5_wind10_climatologies_1980-2019.nc')
    if log is not None:
        log.info('Using wind climatology from ERA5')
        log.info(path_to_ERA5_wind_climatology)
    path_to_ERA5_grid = str(path_to_clim_data / 'wind_clim_from_ERA5' / 'grid_era5_360x181.txt')
    if grid_string is None:
        ds_wind = cdo.remapcon(ta_file, input=f"-setgrid,{path_to_ERA5_grid} {path_to_ERA5_wind_climatology}",returnXDataset=True)
    else:
        ds_wind = cdo.remapcon(grid_string, input=path_to_ERA5_land_mask, returnXDataset=True)


    clim_wind = ds_wind['wind_10m_climatology']
    num_yrs = int(return_dict['ta']['ta'].shape[0]/12)
    wind = xr.concat([clim_wind]*num_yrs, dim='month')
    wind = wind.to_dataset(name='wind_10m_climatology')
    wind = wind.rename({'wind_10m_climatology':'sfcWind'})

    return_dict['sfcWind'] = wind

    #use the telsem2 emissivity climatology
    path_to_telsem_emissivity_climatology = str(path_to_clim_data / 'land_emiss_from_telsem' / 'telsem2_1deg_emissivity_grids_adjusted.nc')
    path_to_telsem_grid = str(path_to_clim_data / 'land_emiss_from_telsem' / 'grid_telsem_360x181.txt')
    if log is not None:
        log.info('Using telsem2 emissivity climatology')
        log.info(path_to_telsem_emissivity_climatology)

    if grid_string is None:
        ds_emiss = cdo.remapcon(ta_file, input=f"-setgrid,{path_to_telsem_grid} {path_to_telsem_emissivity_climatology}",returnXDataset=True)
    else:
        ds_emiss = cdo.remapcon(grid_string, input=f"-setgrid,{path_to_telsem_grid} {path_to_telsem_emissivity_climatology}", returnXDataset=True)
    
    clim_emiss = ds_emiss['emiss']
    for m in range(12):
        clim_emiss[m,:,:] = np.where(ds_land['lsm'].values < 0.8, 0.92, clim_emiss[m,:,:])
        clim_emiss[m,:,:] = np.where(clim_emiss[m,:,:] > 1.0, 1.0, clim_emiss[m,:,:])
           
    num_yrs = int(return_dict['ta']['ta'].shape[0]/12)
    emiss = xr.concat([clim_emiss]*num_yrs, dim='month')
    emiss = emiss.to_dataset(name='emiss')
    return_dict['emiss'] = emiss

    return return_dict

    # The return dict contains xarray dataarrays, which are not read in yet.
    # The preprocess_cmip_data function will read in the dataarrays for the correct month, 
    #  check for masked values, and convert to regular ndarrays.



    
def preprocess_cmip7_data(data_dict: dict,time_step) -> dict:
    data_month = {}
    for key in data_dict.keys():
        num_dims = len(data_dict[key][key].shape)
        if num_dims == 4:
            data_month[key] = data_dict[key][key][time_step,:,:,:].values.astype(np.float32)
            if key in ['hus','huss']:
                # if there are any negative values in specific humidity, set them to 0
                data_month[key][data_month[key] < 0] = 0.0
        elif num_dims == 3:
            data_month[key] = data_dict[key][key][time_step,:,:].values.astype(np.float32)
        elif num_dims == 2:
            if key in ['lsm']:
                data_month[key] = data_dict[key][key].astype(np.float32) 
            else:
                print(f'Unexpected 2D variable: {key}')
        elif num_dims == 1:
            print(f'Unexpected 1D variable: {key}')
        else:
            print(f"Unexpected number of dimensions for variable {key}: {num_dims}")

    data_month['lats'] = data_dict['ta']['lat'].values.astype(np.float32)
    data_month['lons'] = data_dict['ta']['lon'].values.astype(np.float32)
    data_month['plev'] = data_dict['ta']['plev'].values.astype(np.float32)
    
    #Convert surface pressure from Pa to hPa
    data_month['ps'] *= 1e-2
    data_month['plev'] *= 1e-2  # convert levels from Pa to hPa

    #Convert sea_ice_fraction from percentage to fraction
    data_month['siconc'] *= 1e-2
    data_month['siconc'] = np.clip(data_month['siconc'], 0.0, 1.0)  # clip values to be between 0 and 1
    data_month['siconc'] = np.where(np.isnan(data_month['siconc']), 0.0, data_month['siconc'])  # set NaN values to 0
    
    # The 3d arrays should be reordered from (levels, lat, lon) to (lat, lon, levels)
    data_month['ta'] = np.moveaxis(data_month['ta'], 0, -1)
    data_month['hus'] = np.moveaxis(data_month['hus'], 0, -1)
    #data_month['liquid_content'] = np.moveaxis(data_month['liquid_content'], 0, -1)
    
    if data_month['plev'][0] > data_month['plev'][-1]:
        data_month['plev'] = data_month['plev'][::-1]
        data_month['ta'] = np.flip(data_month['ta'],2)
        data_month['hus'] = np.flip(data_month['hus'],2)
        #data_month['liquid_content'] = np.flip(data_month['liquid_content'],2)

    return data_month




def plot_profiles(model_data_month: dict, lat_index: int, lon_index: int):
    """Plot the temperature and humidity profiles for a given lat/lon index."""
    levels = np.append(model_data_month['plev'], model_data_month['ps'][lat_index,lon_index])  # add the surface as a level, with pressure 0 hPa
    temperature_profile = np.append(model_data_month['ta'][lat_index, lon_index, :], model_data_month['tas'][lat_index, lon_index])  # add the surface temperature to the profile
    specific_humidity_profile = np.append(model_data_month['hus'][lat_index, lon_index, :], model_data_month['huss'][lat_index, lon_index])  # add the surface specific humidity to the profile
    
    ok = np.all([np.isfinite(temperature_profile),np.isfinite(specific_humidity_profile)],axis=0)
    levels = levels[ok]
    temperature_profile = temperature_profile[ok]
    specific_humidity_profile = specific_humidity_profile[ok]
    
    #cloud_liquid_profile = np.append(model_data_month['clw'][lat_index, lon_index, :], 0.0)  # assume no liquid water content at the surface
    for ievel,level in enumerate(levels):
        print(f"Level {ievel}: P {level:.2f} {temperature_profile[ievel]:.2f} {specific_humidity_profile[ievel]:.6f}  kg/kg")
    

    # calculate the integrate cloud water content in the column by integrating the cloud liquid water content profile with respect to pressure, using the trapezoidal rule. The result is in units of kg/m^2.
    # cloud_water_column = np.trapezoid(cloud_liquid_profile, x=levels*100.0)/9.8  # convert levels from hPa to Pa for the integration
    # print(f"Integrated cloud water content in the column: {cloud_water_column:.6f} kg/m^2")

    fig, ax1 = plt.subplots()

    color = 'tab:red'
    ax1.set_xlabel('Temperature (K)')
    ax1.set_ylabel('Pressure (hPa)', color=color)
    ax1.plot(temperature_profile, levels, color=color)
    ax1.invert_yaxis()
    ax1.tick_params(axis='y', labelcolor=color)
    ax1.set_xlim(180,310)
    ax1.legend(['Temperature'], loc='upper right')

    ax2 = ax1.twiny()  # instantiate a second axes that shares the same y-axis

    color = 'tab:blue'
    ax2.set_ylabel('Specific Humidity (kg/kg)', color=color)  # we already handled the x-label with ax1
    ax2.plot(specific_humidity_profile, levels, color=color,label='Specific Humidity')
    #ax2.plot(cloud_liquid_profile*10.0, levels, color='tab:cyan', label='10.0*Cloud Liquid Water Content')
    ax2.tick_params(axis='x', labelcolor=color)
    ax2.set_xlim(0.0,0.025)
    ax2.legend(loc='lower left')
    plt.title(f'Temperature and Specific Humidity Profiles at lat index {lat_index} and lon index {lon_index}')

    print()

def plot_maps(model_data_month: dict):

    """Plot the temperature and humidity maps for a given month."""
    plt.figure(figsize=(12, 12))
    plt.subplot(2, 1, 1)
    plt.imshow(model_data_month['tas'], origin='lower', cmap='coolwarm')
    plt.colorbar(label='Surface Temperature (K)')
    plt.title('Surface Temperature')

    plt.subplot(2, 1, 2)
    plt.imshow(model_data_month['huss'], origin='lower', cmap='viridis')  # plot the specific humidity at the first level
    plt.colorbar(label='Specific Humidity (kg/kg)')
    plt.title('Specific Humidity at Level 0')

    plt.tight_layout()

    #plot the land_mask and the siconc (sea ice fraction) on the same map
    plt.figure(figsize=(12, 12))
    plt.subplot(2, 1, 1)
    plt.imshow(model_data_month['lsm'], origin='lower', cmap='gray')
    plt.colorbar(label='Land Mask (1=land, 0=sea)')
    plt.title('Land Mask')
    plt.subplot(2, 1, 2)
    plt.imshow(model_data_month['siconc'], origin='lower', cmap='viridis')
    plt.colorbar(label='Sea Ice Fraction')
    plt.title('Sea Ice Fraction')

    plt.tight_layout()

    #plt the temperature and specific humidity for second level (level 17)
    plt.figure(figsize=(12, 12))
    plt.subplot(2, 1, 1)
    plt.imshow(model_data_month['ta'][:,:,17], origin='lower', cmap='coolwarm')
    plt.colorbar(label='Temperature (K)')
    plt.title('Temperature at Level 17')
    plt.subplot(2, 1, 2)
    plt.imshow(model_data_month['hus'][:,:,17], origin='lower', cmap='viridis')
    plt.colorbar(label='Specific Humidity (kg/kg)')
    plt.title('Specific Humidity at Level 17')

    plt.tight_layout()

    #plot the surface pressure 
    plt.figure(figsize=(12, 6))

    plt.imshow(model_data_month['ps'], origin='lower', cmap='viridis')
    plt.colorbar(label='Surface Pressure (hPa)')
    plt.title('Surface Pressure')

    plt.show()
    print()


 


