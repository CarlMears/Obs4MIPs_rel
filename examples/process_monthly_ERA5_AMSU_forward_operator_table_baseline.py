from Obs4MIPS_forward_operator import AMSUForwardOperatorTable
from Obs4MIPS_forward_operator.check_model_data import check_model_data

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

    
    OxygenAbs_index = 5
    flavor = "baseline"
    #flavor = "no_cloud"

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

            # some simple checks on the data
            result = check_model_data(model_data, verbose=False)

            # intialize the AMSU forward operator for choosen channel
            amsu_op = AMSUForwardOperatorTable(AMSU_channel=5,OxygenAbs_index=OxygenAbs_index)

            #compute the brightness temperatures for the specified month and year
            brightness_temperatures_5 = amsu_op.compute_tbs(model_data)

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

