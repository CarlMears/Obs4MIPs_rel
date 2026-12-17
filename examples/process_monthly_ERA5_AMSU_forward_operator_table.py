import argparse

from Obs4MIPS_forward_operator import AMSUForwardOperatorTable
from Obs4MIPS_forward_operator.check_model_data import check_model_data, plot_model_maps

from era5 import era5_monthly_files,read_era5_data_monthly
import numpy as np
import xarray as xr
from pathlib import Path
# for graphical debugging
import matplotlib.pyplot as plt
from rss_plotting.global_map import plot_global_map

# This not strictlyneeded, but a lot problems can arise if the wrong Python environment is being used,
# so this is just a sanity check to print the Python executable being used.
import sys
print()
print('------------------------------------------')
print("Python executable being used: ")
print(sys.executable)
print()
print('------------------------------------------')
print()

if __name__ == "__main__":

    parser = argparse.ArgumentParser(description="Calculate Tbs from monthly ERA5 data.")
    parser.add_argument("--flavor", type=str, help="Flavor of the AMSU forward operator (e.g., 'baseline', 'clim_cloud').")
    
    args = parser.parse_args()
    flavor = args.flavor
    print(f"Using flavor: {flavor}")
    
    OxygenAbs_index = 5
    if flavor == "rosenkranz":
        OxygenAbs_index = 4

    # intialize the AMSU forward operator for choosen channel
    amsu_op = AMSUForwardOperatorTable(AMSU_channel=5,OxygenAbs_index=OxygenAbs_index)
    


    if flavor == "clim_cloud":
        # Load climatology data
        climatology_file = Path('/mnt/flux-write/ERA5/monthly/AMSU_climatologies/ERA5_climatologies_1980-2019.nc')
        climatology_ds = xr.open_dataset(climatology_file)
        cloud_liquid_content_climatology = climatology_ds['liquid_content_climatology'].values
        print(f"Loaded climatology data from {climatology_file}")
        print()

    if flavor == "clim_specific_humidity":
        # Load climatology data
        climatology_file = Path('/mnt/flux-write/ERA5/monthly/AMSU_climatologies/ERA5_climatologies_1980-2019.nc')
        climatology_ds = xr.open_dataset(climatology_file)
        specific_humidity_climatology = climatology_ds['specific_humidity_climatology'].values
        print(f"Loaded climatology data from {climatology_file}")
        print()

    if flavor == "clim_wind":
        # Load climatology data
        climatology_file = Path('/mnt/flux-write/ERA5/monthly/AMSU_climatologies/ERA5_climatologies_1980-2019.nc')
        climatology_ds = xr.open_dataset(climatology_file)
        wind_10m_climatology = climatology_ds['wind_10m_climatology'].values
        print(f"Loaded climatology data from {climatology_file}")
        print()

    if flavor == "clim_seaice":
        # Load climatology data
        climatology_file = Path('/mnt/flux-write/ERA5/monthly/AMSU_climatologies/ERA5_climatologies_1980-2019.nc')
        climatology_ds = xr.open_dataset(climatology_file)
        sea_ice_fraction_climatology = climatology_ds['sea_ice_fraction_climatology'].values
        print(f"Loaded climatology data from {climatology_file}")
        print()

    if flavor == "telsem":
        path_to_telsem = Path('/mnt/m/Obs4MIPs_rel/telsem2_regridded/ERA5_1deg_emissivity_grids.nc')
        telsem_ds = xr.open_dataset(path_to_telsem)
        telsem_emiss = telsem_ds['emiss'].values
        bad = np.where(~np.isfinite(telsem_emiss))
        telsem_emiss[bad] = 0.9
        print(f"Loaded telsem data from {path_to_telsem}")
        print()

    for year in range(1979,2026):
        for month in range(1, 13):
            
            path_to_era5 = Path('/mnt/n/data/model/ERA5/monthly')
            path_to_output = Path(f'/mnt/flux-write/ERA5/monthly/AMSU_forward_operator_output/{flavor}') / f'y{year:04d}'
            path_to_output.mkdir(parents=True, exist_ok=True)

            
            # find a list of the ERA5 files needed
            era5_files = era5_monthly_files(year_to_do=year, month_to_do=month, path_to_era5=path_to_era5)

            # read the ERA5 data for the specified month and year.  Model data is a dictionary a 2D and 3D numpy arrays
            model_data = read_era5_data_monthly(era5_files) 

            if flavor == "no_cloud":
                model_data['liquid_content'] = np.zeros_like(model_data['liquid_content'])
            elif flavor == "clim_cloud":
                # Replace liquid_content with climatology values for the corresponding month
                # The climatology data is assumed to be structured as (month, level, lat, lon)
                model_data['liquid_content'][0,:,:,:] = cloud_liquid_content_climatology[month - 1, :, :, :]

            if flavor == "clim_specific_humidity":
                # Replace specific_humidity with climatology values for the corresponding month
                # The climatology data is assumed to be structured as (month, level, lat, lon)
                model_data['specific_humidity'][0,:,:,:] = specific_humidity_climatology[month - 1, :, :, :]

            if flavor == "clim_wind":
                # Replace wind_10m with climatology values for the corresponding month
                # The climatology data is assumed to be structured as (month, lat, lon)
                model_data['wind_10m'][0,:,:] = wind_10m_climatology[month - 1, :, :]

            if flavor == "clim_seaice":
                # Replace sea_ice_fraction with climatology values for the corresponding month
                # The climatology data is assumed to be structured as (month, lat, lon)
                model_data['sea_ice_fraction'][0,:,:] = sea_ice_fraction_climatology[month - 1, :, :]

            if flavor == "telsem":
                emiss_in = telsem_emiss[month - 1, :, :]
                too_low = np.where(np.all([emiss_in < 0.8,model_data['surface_height'][0,:,:] < 200.0],axis=0))
                emiss_in[too_low] = 0.9

            # some simple checks on the data
            result = check_model_data(model_data, verbose=False)
            # min_max_dict = {
            #     'land_fraction': (0.0,1.0),
            #     'temperature': (150.0,350.0),
            #     'specific_humidity': (0.0,0.03),
            #     'height': (-400.0,1000.0),
            #     'liquid_content': (0,0.0001),
            #     'surface_pressure': (400.0,1100.0),
            #     'surface_temperature': (200.0,350.0),
            #     'surface_dewpoint': (150.0, 350.0),
            #     #'skin_temperature': (200.0, 350.0),
            #     'surface_height': (-500.0, 9000.0),
            #     'sea_ice_fraction': (0.0,1.0),
            #     'wind_10m': (0.0, 20.0),
            # }

            # for key in min_max_dict.keys():

            #     array = model_data[key]
            #     if len(array.shape) == 3:
            #         # 3D variable (level, lat, lon)
            #         plot_global_map(array[0, :, :], title=f"{key} (level 0)", vmin=min_max_dict[key][0], vmax=min_max_dict[key][1], plt_colorbar=True)
            #     elif len(array.shape) == 4:
            #         # 4D variable (time, level, lat, lon)
            #         plot_global_map(arra y[0, :, :, 34], title=f"{key} (time 0, level 0)", vmin=min_max_dict[key][0], vmax=min_max_dict[key][1], plt_colorbar=True)
            
            #compute the brightness temperatures for the specified month and year
            brightness_temperatures_5 = amsu_op.compute_tbs(model_data, land_emiss_in = emiss_in if flavor == "telsem" else None)

            channels_present = list(brightness_temperatures_5.keys())  # For AMSU Channel 5, we compute TLT and TMT. 
                                                                    # For AMSU Channel 7, we compute TTS. 
                                                                    # For AMSU Channel 9, we compute TLS.
            #print(f"Channels present in output: {channels_present}")
            # for channel, tb in brightness_temperatures_5.items():

            #     plt.figure(figsize=(12,6))
            #     plt.imshow(np.flipud(tb), vmin=200.0, vmax=300.0, cmap='viridis')
            #     plt.colorbar(label='Brightness Temperature (K)')
            #     plt.title(f'{channel} TB')
            #     plt.xlabel('Longitude Index')
            #     plt.ylabel('Latitude Index')

            output_ds = xr.Dataset(
                coords={
                    "lat": (("lat",), model_data["lats"]),
                    "lon": (("lon",), model_data["lons"]),}
            )
            for channel, tb in brightness_temperatures_5.items():
                output_ds[channel] = (('lat', 'lon'), tb)

            netcdf_file = path_to_output / f'AMSU_forward_operator_output_ERA5_{year:04d}_{month:02d}.{flavor}.nc'
            output_ds.to_netcdf(netcdf_file)
            print(f"Saved AMSU forward operator output to {netcdf_file}")

