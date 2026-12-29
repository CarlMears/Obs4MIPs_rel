import sys
sys.path.append('/mnt/m/Obs4MIPs_rel/examples')
sys.path.append('/mnt/m/Obs4MIPs_rel/Obs4MIPs_forward_operator')


import Obs4MIPS_forward_operator
#from Obs4MIPS_forward_operator import AMSUForwardOperatorTable
#from Obs4MIPS_forward_operator.check_model_data import check_model_data

import datetime
import numpy as np
import xarray as xr
from pathlib import Path
import logging
# for graphical debugging
import matplotlib.pyplot as plt
from cdo import Cdo
import re


# This not strictlyneeded, but a lot problems can arise if the wrong Python environment is being used,
# so this is just a sanity check to print the Python executable being used.

from cmip7 import cmip7_monthly_files,read_cmip7_data_monthly,preprocess_cmip7_data
from cmip7 import plot_maps,plot_profiles

print()
print('------------------------------------------')
print("Python executable being used: ")
print(sys.executable)
print()
print('------------------------------------------')
print()

if __name__ == "__main__":

    OxygenAbs_index = 5
    AMSU_channel = 5
    make_test_plots = False

    # intialize the AMSU forward operator for choosen channel
    amsu_op = Obs4MIPS_forward_operator.AMSUForwardOperatorTable(AMSU_channel=AMSU_channel,OxygenAbs_index=OxygenAbs_index)

    path_to_cmip7 = Path('/mnt/n/data/model/CMIP7')
    path_to_output = Path('/mnt/flux-write/CMIP7_output/monthly')
    path_to_clim_data = Path(Obs4MIPS_forward_operator.__file__).parent.parent / 'data'
    model = 'ACCESS-ESM1-6'
    experiment = 'historical'
    run_id = 'r1i1p1f1'

    path_to_output = path_to_output / model / experiment / run_id
    path_to_output.mkdir(parents=True, exist_ok=True)

    date_today = datetime.datetime.now()
    log_file = path_to_output / 'logs' / f'calc_tb_{model}_{experiment}_{run_id}_{date_today}.log'
    log_file.parent.mkdir(parents=True, exist_ok=True)
    log = logging.getLogger(__name__)
    log.setLevel(logging.DEBUG)
    term_out = logging.StreamHandler()
    disk_out = logging.FileHandler(log_file)
    log.addHandler(term_out)
    log.addHandler(disk_out)

    cdo = Cdo()

    files = cmip7_monthly_files(model_id=model, experiment=experiment, run_id=run_id, path_to_cmip=path_to_cmip7)

    for date_key in files.keys():
        log.info(f'Reading CMIP file: {model} {experiment} {run_id} {date_key}:')
        try:
            log.info(files[date_key])
            cmip7_dict = read_cmip7_data_monthly(files[date_key],path_to_clim_data,grid_string=None,log=log)
        except Exception as e:
            log.error(f"Error reading CMIP7 data for date {date_key}: {e}")
            continue

        shp = cmip7_dict['ta']['ta'].shape
        tb_array_dict = {}
        if AMSU_channel == 5:
            tb_array_dict['TLT'] = np.zeros((shp[0],shp[2],shp[3]),dtype=np.float32)
            tb_array_dict['TMT'] = np.zeros((shp[0],shp[2],shp[3]),dtype=np.float32)
        elif AMSU_channel == 7:
            tb_array_dict['TTS'] = np.zeros((shp[0],shp[2],shp[3]),dtype=np.float32)
        elif AMSU_channel == 9:
            tb_array_dict['TLS'] = np.zeros((shp[0],shp[2],shp[3]),dtype=np.float32)
        else:
            raise ValueError(f"Unsupported AMSU channel: {AMSU_channel}. Supported channels are 5, 7, and 9.")

        num_months = shp[0]

        for time_step in range(num_months):
            if time_step % 10 == 0:
                log.info(f"Processing time step {time_step+1}/{num_months} for date {date_key}...")
            cmip7_data_month = preprocess_cmip7_data(cmip7_dict, time_step=time_step)
            cmip7_data_month['cld_water'] = np.zeros_like(cmip7_data_month['hus'])  # Set cloud liquid water content to zero for testing

            if make_test_plots:
                if time_step == 0:
                    plot_maps(cmip7_data_month)
                    plot_profiles(cmip7_data_month, lat_index=59, lon_index=66)

            brightness_temperatures = amsu_op.compute_tbs_CMIP7(cmip7_data_month)

            if AMSU_channel == 5:
                tb_array_dict['TLT'][time_step,:,:] = brightness_temperatures['tbs_TLT']
                tb_array_dict['TMT'][time_step,:,:] = brightness_temperatures['tbs_TMT']
            elif AMSU_channel == 7:
                tb_array_dict['TTS'][time_step,:,:] = brightness_temperatures['tbs_TTS']
            elif AMSU_channel == 9:
                tb_array_dict['TLS'][time_step,:,:] = brightness_temperatures['tbs_TLS']
            else:
                raise ValueError(f"Unsupported AMSU channel: {AMSU_channel}. Supported channels are 5, 7, and 9.")

        for tb_key in tb_array_dict.keys():
            log.info(f"Brightness temperature for {tb_key}: shape = {tb_array_dict[tb_key].shape}, min = {np.min(tb_array_dict[tb_key])}, max = {np.max(tb_array_dict[tb_key])}")
            tb_ds = xr.Dataset(
                data_vars={tb_key: (["time","lat", "lon"], tb_array_dict[tb_key])},
                coords={k: cmip7_dict['ta'].coords[k] for k in ["time","lat", "lon"]}
                )

            ta_path = Path(files[date_key]['ta'])
            ta_filename = ta_path.name
            ta_file = str(ta_filename)
            output_file = ta_file.replace('ta_tavg', f'{tb_key}_tavg')
            output_path = path_to_output / output_file 
            log.info(f"Writing output to {output_path}")
            tb_ds.to_netcdf(output_path)

            #regrid tb_sd to a 144x72 grid

            tb_ds_regrid = cdo.remapcon('r144x72', input=str(output_path), returnXDataset=True)
            match = re.search(r"g\d+", ta_file)
            grid_string = match.group(0)
            output_file = output_file.replace(grid_string, 'r144x72')
            output_path = path_to_output / output_file 
            log.info(f"Writing output to {output_path}")
            tb_ds_regrid.to_netcdf(output_path)
        print()
