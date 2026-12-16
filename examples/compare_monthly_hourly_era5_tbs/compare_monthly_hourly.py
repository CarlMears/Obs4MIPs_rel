import numpy as np
import matplotlib.pyplot as plt
import xarray as xr
from pathlib import Path
import os
from rss_plotting.global_map import plot_global_map

if os.name == 'nt':
    from rss_plotting.global_map import plot_global_map


year = 2024
month = 6

if os.name == 'nt':
    path_to_monthly_data = Path(f'//flux/CM/ERA5/monthly/amsu_output')
    path_to_hourly_data = Path(f'//flux/CM/ERA5/1hr/AMSU_forward_operator_output')
    plt_path = Path('/mnt/m/Obs4MIPs_rel/examples/compare_monthly_hourly_era5_tbs/plots')
elif os.name == 'posix':        
    path_to_monthly_data = Path(f'/mnt/flux-write/ERA5/monthly/amsu_output')
    path_to_hourly_data = Path(f'/mnt/flux-write/ERA5/1hr/AMSU_forward_operator_output')
    plt_path = Path('/mnt/m/Obs4MIPs_rel/examples/compare_monthly_hourly_era5_tbs/plots')

plt_path.mkdir(parents=True, exist_ok=True)

monthly_file = path_to_monthly_data / f'y{year:04d}' / f'AMSU_TMT_TLT_{year:04d}-{month:02d}.nc'
hourly_file = path_to_hourly_data / f'y{year:04d}' / f'm{month:02d}' / f'AMSU_TMT_TLT_{year:04d}-{month:02d}.nc'

monthly_ds = xr.open_dataset(monthly_file)
monthly_TLT_tbs = monthly_ds['TLT'].values
monthly_TMT_tbs = monthly_ds['TMT'].values

hourly_ds = xr.open_dataset(hourly_file)
hourly_TLT_tbs = hourly_ds['TLT'].values
hourly_TMT_tbs = hourly_ds['TMT'].values

fig1,ax1 = plot_global_map(monthly_TLT_tbs, 
                          vmin=200.0, vmax=300.0, cmap='viridis',
                          plt_colorbar=True, title=f'ERA5 Monthly TLT Brightness Temperatures {year:04d}-{month:02d}')


fig2,ax2  = plot_global_map(np.flipud(hourly_TLT_tbs[0,:,:]),
                           vmin=200.0, vmax=300.0, cmap='viridis',
                           plt_colorbar=True, title=f'ERA5 Hourly TLT Brightness Temperatures {year:04d}-{month:02d}, step 0')


TLT_monthly_average_from_hourly = np.mean(hourly_TLT_tbs, axis=0)
TLT_monthly_average_from_hourly = np.flipud(TLT_monthly_average_from_hourly)
TMT_monthly_average_from_hourly = np.mean(hourly_TMT_tbs, axis=0)
TMT_monthly_average_from_hourly = np.flipud(TMT_monthly_average_from_hourly)

fig3,ax3 = plot_global_map(TMT_monthly_average_from_hourly, 
                          vmin=200.0, vmax=300.0, cmap='viridis',
                          plt_colorbar=True, title=f'ERA5 Monthly Average from Hourly TLT Brightness Temperatures {year:04d}-{month:02d}')

TLT_diff = monthly_TLT_tbs - TLT_monthly_average_from_hourly
TMT_diff = monthly_TMT_tbs - TMT_monthly_average_from_hourly
fig4,ax4 = plot_global_map(TLT_diff,
                          vmin=-2.0, vmax=2.0, cmap='RdBu_r',
                          plt_colorbar=True, title=f'Difference between Monthly and Hourly Average TLT Brightness Temperatures {year:04d}-{month:02d}')
png_file = plt_path / f'diff_monthly_hourly_TLT_{year:04d}-{month:02d}.png'
fig4.savefig(png_file, dpi=300)

fig5,ax5 = plot_global_map(TLT_diff,
                          vmin=-0.2, vmax=0.2, cmap='RdBu_r',
                          plt_colorbar=True, title=f'Difference between Monthly and Hourly Average TLT Brightness Temperatures {year:04d}-{month:02d}')
fig5.savefig(plt_path / f'diff_monthly_hourly_TLT_{year:04d}-{month:02d}_zoomed.png', dpi=300)

fig6,ax6 = plot_global_map(TMT_diff,
                          vmin=-2.0, vmax=2.0, cmap='RdBu_r',
                          plt_colorbar=True, title=f'Difference between Monthly and Hourly Average TMT Brightness Temperatures {year:04d}-{month:02d}')
fig6.savefig(plt_path / f'diff_monthly_hourly_TMT_{year:04d}-{month:02d}.png', dpi=300)

fig7,ax7 = plot_global_map(TMT_diff,
                          vmin=-0.2, vmax=0.2, cmap='RdBu_r',
                          plt_colorbar=True, title=f'Difference between Monthly and Hourly Average TMT Brightness Temperatures {year:04d}-{month:02d}')
fig7.savefig(plt_path / f'diff_monthly_hourly_TMT_{year:04d}-{month:02d}_zoomed.png', dpi=300)
print()
