import datetime
import calendar

from Obs4MIPS_forward_operator import AMSUForwardOperatorTable
from Obs4MIPS_forward_operator.check_model_data import check_model_data_dict

from era5 import read_era5_data_xr,read_time_indices
import numpy as np
import xarray as xr
import pandas as pd
from pathlib import Path
# for graphical debugging
import matplotlib.pyplot as plt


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

    OxygenAbs_index = 5
    for year in [2023]:
        for month in range(12,13):
            if year == 2022 and month < 10:
                continue
            # if year == 2026 and month < 6:
            #     continue

            days_in_month = calendar.monthrange(year, month)[1]
            hours_in_month = days_in_month * 24

            tlt_array = np.zeros((hours_in_month, 181, 360), dtype=np.float32)
            tmt_array = np.zeros((hours_in_month, 181, 360), dtype=np.float32)

            # intialize the AMSU forward operator for choosen channel
            amsu_op = AMSUForwardOperatorTable(AMSU_channel=5,OxygenAbs_index=OxygenAbs_index)
            
            path_to_era5_hourly_profiles = Path('/mnt/flux-write/ERA5/1hr/profiles_1deg')
            path_to_era5_hourly_surface = Path('/mnt/flux-write/ERA5/1hr/surface_1deg')
            path_to_era5_hourly_sea_ice_fraction = Path('/mnt/flux-write/ERA5/1hr/siconc_1deg')
            path_to_era5_hourly_surface_wind_10m = Path('/mnt/flux-write/ERA5/1hr/vector_10m_NS_wind_1deg')

            path_to_output = Path('/mnt/flux-write/ERA5/1hr/AMSU_forward_operator_output') / f'y{year:04d}' / f'm{month:02d}'
            path_to_output.mkdir(parents=True, exist_ok=True)
            nc_file_output = path_to_output /f'AMSU_TMT_TLT_{year:04d}-{month:02d}.nc'

            if nc_file_output.exists():
                size_in_bytes = nc_file_output.stat().st_size
                print(size_in_bytes)
                if size_in_bytes > 350000000:
                    print(f"Output file {nc_file_output} already exists and is large enough. Skipping processing for {year:04d}-{month:02d}.")
                    continue

            for day in range(1, days_in_month + 1):
                print(f"Processing {year:04d}-{month:02d}-{day:02d} ...")
                start_time = datetime.datetime.now()

                era5_hourly_profiles_file = path_to_era5_hourly_profiles / f'y{year:04d}'/f'm{month:02d}'/f'era5_levels_{year:04d}-{month:02d}-{day:02d}.nc'
                era5_hourly_surface_file = path_to_era5_hourly_surface / f'y{year:04d}'/f'm{month:02d}'/f'era5_surface_{year:04d}-{month:02d}-{day:02d}.nc'
                era5_hourly_sea_ice_fraction_file = path_to_era5_hourly_sea_ice_fraction / f'y{year:04d}'/f'm{month:02d}'/f'ERA5_sea_ice_area_fraction_{year:04d}_{month:02d}_{day:02d}.full.nc'
                era5_hourly_wind_10m_file = path_to_era5_hourly_surface_wind_10m / f'y{year:04d}'/f'm{month:02d}' / f'ERA5_10m_UV_NS_{year:04d}-{month:02d}-{day:02d}.nc'
                era5_hourly_wind_10m_file_monthly = path_to_era5_hourly_surface_wind_10m / f'y{year:04d}'/f'm{month:02d}' / f'ERA5_10m_UV_NS_{year:04d}_{month:02d}.nc'

                ds_siconc = xr.open_dataset(era5_hourly_sea_ice_fraction_file)
                sea_ice_fraction_all = ds_siconc["siconc"][:].astype(np.float32).values
                ds_siconc.close()

                try:
                    ds_wind = xr.open_dataset(era5_hourly_wind_10m_file)
                    u = ds_wind['u10n'].values.astype(np.float32)
                    v = ds_wind['v10n'].values.astype(np.float32)
                    w_all = np.sqrt(np.square(u)+np.square(v))
                    lats = ds_wind['lat'].values
                    lons = ds_wind['lon'].values
                except FileNotFoundError:
                    #try to read the monthly file and extract the day
                    try:
                        ds_wind_monthly = xr.open_dataset(era5_hourly_wind_10m_file_monthly)
                        first_time_index = (day-1)*24
                        last_time_index = first_time_index + 24
                        u = ds_wind_monthly['u10n'][first_time_index:last_time_index,:,:].astype(np.float32).values
                        v = ds_wind_monthly['v10n'][first_time_index:last_time_index,:,:].astype(np.float32).values
                        w_all = np.sqrt(np.square(u)+np.square(v))
                        lats = ds_wind_monthly['lat'].values
                        lons = ds_wind_monthly['lon'].values
                    except FileNotFoundError:
                        print(f"Wind file not found for {year:04d}-{month:02d}-{day:02d}. Skipping this day.")
                        continue
                if lats[0] > lats[-1]:
                    w_all = np.flip(w_all, 1)
                    lats = np.flip(lats, 0)
                    print('flipping lats for wind_10m')

                era5_land_fraction_file = Path('/mnt/flux-write/ERA5/1hr/fixed/era5_land_frac_2D_360_181_2024_01.nc')
                lf_ds = xr.open_dataset(era5_land_fraction_file) 
                land_fraction = lf_ds["lsm"][:].astype(np.float32).values[0,:,:]
                lats_lf = lf_ds["latitude"][:].values
                if lats_lf[0] > lats_lf[-1]:
                    print('flipping lats for land_fraction')
                    land_fraction = np.flip(land_fraction, 0)
                for hour_index in range(24):
                    print(f"Processing hour {hour_index}...")
                    start_read_time = datetime.datetime.now()
                    model_data = read_era5_data_xr(era5_hourly_surface_file, era5_hourly_profiles_file,time_subset=[hour_index])
                    
                    
                    model_data["land_fraction"] = land_fraction
                    sea_ice_fraction = sea_ice_fraction_all[hour_index, :, :]
                    sea_ice_fraction[~np.isfinite(sea_ice_fraction)] = 0.0  # Replace NaN values with 0.0
                    model_data["sea_ice_fraction"] = sea_ice_fraction  # Assuming sea_ice_fraction has a time dimension, we take the first time index
                    
                    model_data["wind_10m"] = w_all[hour_index,:,:]
                    end_read_time = datetime.datetime.now()
                    read_time = end_read_time - start_read_time
                    #print(f'Read time = {read_time}')

                    result = check_model_data_dict(model_data, verbose=False)

                    
                    #compute the brightness temperatures for the specified month and year
                    start_compute_time = datetime.datetime.now()
                    brightness_temperatures_5 = amsu_op.compute_tbs(model_data)
                    end_compute_time = datetime.datetime.now()
                    compute_time = end_compute_time - start_read_time
                    #print(f'Compute time: {compute_time}')

                    channels_present = list(brightness_temperatures_5.keys())  # For AMSU Channel 5, we compute TLT and TMT. 
                                                                        # For AMSU Channel 7, we compute TTS. 
                                                                        # For AMSU Channel 9, we compute TLS.
                    # print(f"Channels present in output: {channels_present}")
                    # for channel, tb in brightness_temperatures_5.items():

                    #     plt.figure(figsize=(12,6))
                    #     plt.imshow(np.flipud(tb), vmin=200.0, vmax=280.0, cmap='viridis')
                    #     plt.colorbar(label='Brightness Temperature (K)')
                    #     plt.title(f'{channel} TB')
                    #     plt.xlabel('Longitude Index')
                    #     plt.ylabel('Latitude Index')

                    hour_index_in_month = (day - 1) * 24 + hour_index
                    tlt_array[hour_index_in_month, :, :] = np.flipud(brightness_temperatures_5['tbs_TLT'])
                    tmt_array[hour_index_in_month, :, :] = np.flipud(brightness_temperatures_5['tbs_TMT'])
                end_time = datetime.datetime.now()
                elapsed_time = end_time - start_time
                print(f"Finished processing {year:04d}-{month:02d}-{day:02d}. Elapsed time: {elapsed_time}")
            ds_out = xr.Dataset(
                {
                    "TLT": (("time", "lat", "lon"), tlt_array),
                    "TMT": (("time", "lat", "lon"), tmt_array),
                },
                coords={
                    "time": pd.date_range(start=f"{year:04d}-{month:02d}-01", periods=hours_in_month, freq="h"),
                    "lat": np.linspace(90, -90, 181),
                    "lon": np.linspace(0, 360, 360, endpoint=False),
                },
            )

            nc_file_output = path_to_output /f'AMSU_TMT_TLT_{year:04d}-{month:02d}.nc'
            ds_out.to_netcdf(nc_file_output)
            print(f"Output written to {nc_file_output}")
            print()

                