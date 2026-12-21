
from era5 import era5_monthly_files,read_era5_data_monthly
import numpy as np
import xarray as xr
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

    # liquid_content_climatology = np.zeros((12, 181, 360), dtype=np.float32)
    # surface_wind_10m_climatology = np.zeros((12, 181, 360), dtype=np.float32)
    # ice_fraction_climatology = np.zeros((12, 181, 360), dtype=np.float32)
    # num_months = np.zeros((12,), dtype=np.int32)
    num_months = np.zeros((12,))
    start = True
    for year in range(1980,2020):
        print(f"Processing year {year} ...")
        for month in range(1, 13):
            
            path_to_era5 = Path('/mnt/n/data/model/ERA5/monthly')
            path_to_output = Path('/mnt/flux-write/ERA5/monthly/AMSU_climatologies') 
            path_to_output.mkdir(parents=True, exist_ok=True)
            
            # find a list of the ERA5 files needed
            era5_files = era5_monthly_files(year_to_do=year, month_to_do=month, path_to_era5=path_to_era5)

            # read the ERA5 data for the specified month and year.  Model data is a dictionary a 2D and 3D numpy arrays
            model_data = read_era5_data_monthly(era5_files) 

            if start:
                specific_content_shape = model_data['specific_humidity'].shape
                specific_humidity_climatology = np.zeros((12, specific_content_shape[1], specific_content_shape[2], specific_content_shape[3]), dtype=np.float32)

                liquid_content_shape = model_data['liquid_content'].shape
                liquid_content_climatology = np.zeros((12, liquid_content_shape[1], liquid_content_shape[2], liquid_content_shape[3]), dtype=np.float32)

                wind_10m_shape = model_data['wind_10m'].shape
                wind_10m_climatology = np.zeros((12, wind_10m_shape[1], wind_10m_shape[2]),dtype=np.float32)

                sea_ice_fraction_shape = model_data['sea_ice_fraction'].shape
                sea_ice_fraction_climatology = np.zeros((12, sea_ice_fraction_shape[1], sea_ice_fraction_shape[2]),dtype=np.float32)

                start = False

            specific_humidity_climatology[month-1,:,:,:] += model_data['specific_humidity'][0,:,:,:]
            liquid_content_climatology[month-1,:,:,:] += model_data['liquid_content'][0,:,:,:]
            wind_10m_climatology[month-1,:,:] += model_data['wind_10m'][0,:,:]
            sea_ice_fraction_climatology[month-1,:,:] +=  model_data['sea_ice_fraction'][0,:,:]
            num_months[month-1] += 1

    liquid_content_climatology /= num_months[:, np.newaxis, np.newaxis, np.newaxis]
    specific_humidity_climatology /= num_months[:, np.newaxis, np.newaxis, np.newaxis]
    wind_10m_climatology /= num_months[:, np.newaxis, np.newaxis]
    sea_ice_fraction_climatology /= num_months[:, np.newaxis, np.newaxis]

    ds_out = xr.Dataset(
        {
            "liquid_content_climatology": (("month", "latitude", "longitude","levels"), liquid_content_climatology),
            "wind_10m_climatology": (("month", "latitude", "longitude"), wind_10m_climatology),
            "sea_ice_fraction_climatology": (("month", "latitude", "longitude"), sea_ice_fraction_climatology),
            "specific_humidity_climatology": (("month", "latitude", "longitude","levels"), specific_humidity_climatology),
        },
        coords={
            "month": np.arange(1, 13),  
            "lats": model_data['lats'],
            "lons": model_data['lons'],
            "levels": model_data['levels'],
        },
    )

    output_file = path_to_output / f'ERA5_climatologies_1980-2019.nc'
    ds_out.to_netcdf(output_file)
    print(f"Climatology data saved to {output_file}")

    ds_out = xr.Dataset(
        {
            "wind_10m_climatology": (("month", "latitude", "longitude"), wind_10m_climatology),
        },
        coords={
            "month": np.arange(1, 13),  
            "lats": model_data['lats'],
            "lons": model_data['lons'],
        },
    )

    output_file = path_to_output / f'ERA5_wind10_climatologies_1980-2019.nc'
    ds_out.to_netcdf(output_file)
    print(f"Climatology data saved to {output_file}")
    print()
            



            