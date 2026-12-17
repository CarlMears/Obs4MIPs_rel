import numpy as np
import xarray as xr
import matplotlib.pyplot as plt
from pathlib import Path
from rss_plotting.global_map import plot_global_map
from rss_monthly_maps.monthly_maps import MonthlyMaps


compare_list = ["no_cloud","clim_cloud","clim_wind","clim_seaice","rosenkranz"]
compare_list = ["telsem","clim_specific_humidity"]   

for compare_flavor in compare_list:
    print(f"Comparing baseline vs {compare_flavor}...")
    flavor_list = ["baseline", compare_flavor]
    path_to_era_msu = Path("/mnt/flux-write/ERA5/monthly/AMSU_forward_operator_output")
    path_to_plots = Path(f"/mnt/flux-write/ERA5/monthly/AMSU_forward_operator_output/comparison_plots_{flavor_list[0]}_{flavor_list[1]}")
    path_to_plots.mkdir(parents=True, exist_ok=True)
    #load the data for 1979-2025
    mm = MonthlyMaps(num_lats=181,
                        num_lons=360,
                        start_year=1979,
                        end_year=2025,
                        units = "K",
                        no_data = True)

    for flavor in flavor_list:

        mm.add_variable(name=f"tbs_TLT_{flavor}")
        mm.add_variable(name=f"tbs_TMT_{flavor}")

        for year in range(1979,2026):
            print(f'Reading data for year {year} and flavor {flavor}...')
            for month in range(1, 13):
                path_to_file = path_to_era_msu / flavor / f'y{year:04d}' / f'AMSU_forward_operator_output_ERA5_{year:04d}_{month:02d}.{flavor}.nc'
                if not path_to_file.exists():
                    print(f"File {path_to_file} does not exist. Skipping.")
                    continue

                ds = xr.open_dataset(path_to_file)
                tlt_data = ds['tbs_TLT'].values
                tmt_data = ds['tbs_TMT'].values

                mm.set_map(tlt_data,year=year, month=month, name=f"tbs_TLT_{flavor}")
                mm.set_map(tmt_data,year=year, month=month, name=f"tbs_TMT_{flavor}")  

    global_time_series = {}
    tropical_time_series = {}
    trend_map = {}
    for flavor in flavor_list:
        for channel in ["tbs_TLT", "tbs_TMT"]:
            mm.calc_monthly_climatology(start_clim_year = 1981,
                                    end_clim_year=2020,
                                    name=f"{channel}_{flavor}")
            mm.calc_monthly_anomaly(name=f"{channel}_{flavor}")

            global_time_series[f"{channel}_{flavor}"] = mm.get_area_average_time_series(
                                        lat_range=[-90.0,90.0],
                                        lon_range=[-180.0,180.0],
                                        name=f"{channel}_{flavor}",
                                        use_anomaly=False,
                                        cosine_weight=True,
                                        mask=None)

            global_time_series[f"{channel}_{flavor}_anomaly"] = mm.get_area_average_time_series(
                                        lat_range=[-90.0,90.0],
                                        lon_range=[-180.0,180.0],
                                        name=f"{channel}_{flavor}",
                                        use_anomaly=True,
                                        cosine_weight=True,
                                        mask=None)

            tropical_time_series[f"{channel}_{flavor}"] = mm.get_area_average_time_series(
                                        lat_range=[-20.0,20.0],
                                        lon_range=[-180.0,180.0],
                                        name=f"{channel}_{flavor}",
                                        use_anomaly=False,
                                        cosine_weight=True,
                                        mask=None)

            tropical_time_series[f"{channel}_{flavor}_anomaly"] = mm.get_area_average_time_series(
                                        lat_range=[-20.0,20.0],
                                        lon_range=[-180.0,180.0],
                                        name=f"{channel}_{flavor}",
                                        use_anomaly=True,
                                        cosine_weight=True,
                                        mask=None)

            trend_map[f"{channel}_{flavor}"] = mm.get_linear_trend_map(1979,
                                1,
                                2025,
                                12,
                                max_missing=0,
                                name=mm.anom_name(f"{channel}_{flavor}"))*10.0
            
    for channel in ["tbs_TLT", "tbs_TMT"]:
        if channel == "tbs_TLT":
            vmin = 220.0
            vmax = 285.0
        elif channel == "tbs_TMT":
            vmin = 220.0
            vmax = 265.0
        for month in [1,7]:
            month_name = "January" if month == 1 else "July"
            flavor = flavor_list[0]
            clim_map0 = mm.get_monthly_climatology_map(month=month,name=f"{channel}_{flavor}")
            fig,ax = plot_global_map(clim_map0, title=f"{channel} {flavor} {month_name} Climatology", cmap='viridis',vmin=vmin,vmax=vmax,plt_colorbar=True)
            png_file = path_to_plots / f"{channel}_{flavor}_{month_name}_Climatology.png"
            fig.savefig(png_file)

            flavor = flavor_list[1]
            clim_map1 = mm.get_monthly_climatology_map(month=month,name=f"{channel}_{flavor}")
            fig,ax = plot_global_map(clim_map1, title=f"{channel} {flavor} {month_name} Climatology", cmap='viridis',vmin=vmin,vmax=vmax,plt_colorbar=True)
            png_file = path_to_plots / f"{channel}_{flavor}_{month_name}_Climatology.png"
            fig.savefig(png_file)

            diff_clim_map = clim_map1 - clim_map0
            fig,ax = plot_global_map(diff_clim_map, title=f"{channel} {flavor_list[1]} - {flavor_list[0]} {month_name} Climatology Difference", cmap='bwr',vmin=-1.0,vmax=1.0,plt_colorbar=True)
            png_file = path_to_plots / f"{channel}_{flavor_list[1]}_{flavor_list[0]}_{month_name}_Climatology_Difference.png"
            fig.savefig(png_file)

            fig,ax = plot_global_map(trend_map[f"{channel}_{flavor_list[0]}"], title=f"{channel} {flavor_list[0]} Trend Map (K/decade)", cmap='bwr',vmin=-0.5,vmax=0.5,plt_colorbar=True)
            png_file = path_to_plots / f"{channel}_{flavor_list[0]}_Trend_Map.png"
            fig.savefig(png_file)

            fig,ax = plot_global_map(trend_map[f"{channel}_{flavor_list[1]}"]   , title=f"{channel} {flavor_list[1]} Trend Map (K/decade)", cmap='bwr',vmin=-0.5,vmax=0.5,plt_colorbar=True)
            png_file = path_to_plots / f"{channel}_{flavor_list[1]}_Trend_Map.png"
            fig.savefig(png_file)

            fig,ax = plot_global_map(trend_map[f"{channel}_{flavor_list[1]}"] - trend_map[f"{channel}_{flavor_list[0]}"], title=f"{channel} {flavor_list[1]} - {flavor_list[0]} Trend Map Difference (K/decade)", cmap='bwr',vmin=-0.05,vmax=0.05,plt_colorbar=True)
            png_file = path_to_plots / f"{channel}_{flavor_list[1]}_{flavor_list[0]}_Trend_Map_Difference.png"
            fig.savefig(png_file)

            #get example monthly maps for July 1985
            example_map = mm.get_map(year=1985, month=7, name=f"{channel}_{flavor_list[0]}")
            fig,ax = plot_global_map(example_map, title=f"{channel} {flavor_list[0]} July 1985", cmap='viridis',vmin=vmin,vmax=vmax,plt_colorbar=True)
            png_file = path_to_plots / f"{channel}_{flavor_list[0]}_July_1985.png"
            fig.savefig(png_file)

            example_map = mm.get_map(year=1985, month=7, name=f"{channel}_{flavor_list[1]}")
            fig,ax = plot_global_map(example_map, title=f"{channel} {flavor_list[1]} July 1985", cmap='viridis',vmin=vmin,vmax=vmax,plt_colorbar=True)
            png_file = path_to_plots / f"{channel}_{flavor_list[1]}_July_1985.png"
            fig.savefig(png_file)

            diff_map = mm.get_map(year=1985, month=7, name=f"{channel}_{flavor_list[1]}") - mm.get_map(year=1985, month=7, name=f"{channel}_{flavor_list[0]}")
            fig,ax = plot_global_map(diff_map, title=f"{channel} {flavor_list[1]} - {flavor_list[0]} July 1985 Difference", cmap='bwr',vmin=-1.0,vmax=1.0,plt_colorbar=True)
            png_file = path_to_plots / f"{channel}_{flavor_list[1]}_{flavor_list[0]}_July_1985_Difference.png"
            fig.savefig(png_file)

    for channel in ["tbs_TLT", "tbs_TMT"]:
        yrs = np.arange(1979,2026,1.0/12.0)
        fig,ax = plt.subplots(figsize=(12,6))
        for flavor in flavor_list:
            
            time_series = global_time_series[f"{channel}_{flavor}"]
            ax.plot(yrs, time_series, label=f"{channel} {flavor}")
            if flavor == flavor_list[0]:
                # compute the linear trend for the baseline flavor
                coeffs = np.polyfit(yrs, time_series, 1)
                trend_line = np.polyval(coeffs, yrs)
                ax.plot(yrs, trend_line, label=f"{channel} {flavor} Trend: {coeffs[0]:.5f}*10.0 K/decade", color='red')

        ax.set_title(f"Global Average Time Series of {channel}")
        ax.set_xlabel("Year")
        ax.set_ylabel("Brightness Temperature (K)")
        ax.legend()

        png_file = path_to_plots / f"{channel}_Global_Average_Time_Series.png"
        fig.savefig(png_file)

        fig,ax = plt.subplots(figsize=(12,6))
        diff_ts = global_time_series[f"{channel}_{flavor_list[1]}"] - global_time_series[f"{channel}_{flavor_list[0]}"]
        ax.plot(yrs, diff_ts, label=f"{channel} {flavor_list[1]} - {flavor_list[0]}")
        diff_ts_anomaly = global_time_series[f"{channel}_{flavor_list[1]}_anomaly"] - global_time_series[f"{channel}_{flavor_list[0]}_anomaly"]
        ax.plot(yrs, diff_ts_anomaly, label=f"{channel} {flavor_list[1]} - {flavor_list[0]} Anomaly", color='black')
        # fit a linear trend to the difference time anomaly series
        coeffs = np.polyfit(yrs, diff_ts_anomaly, 1)
        trend_line = np.polyval(coeffs, yrs)
        ax.plot(yrs, trend_line, label=f"Trend: {coeffs[0]*10.0:.4f} K/decade", color='red')
        ax.set_title(f"Global Average Time Series Difference of {channel}")
        ax.set_xlabel("Year")
        ax.set_ylabel("Brightness Temperature (K)")
        ax.set_ylim(-0.1, 0.1)
        ax.legend()

        png_file = path_to_plots / f"{channel}_{flavor_list[1]}-{flavor_list[0]}_Global_Average_Time_Series_Difference.png"
        fig.savefig(png_file)

        fig,ax = plt.subplots(figsize=(12,6))
        diff_ts = tropical_time_series[f"{channel}_{flavor_list[1]}"] - tropical_time_series[f"{channel}_{flavor_list[0]}"]
        ax.plot(yrs, diff_ts, label=f"{channel} {flavor_list[1]} - {flavor_list[0]}")
        diff_ts_anomaly = tropical_time_series[f"{channel}_{flavor_list[1]}_anomaly"] - tropical_time_series[f"{channel}_{flavor_list[0]}_anomaly"]
        ax.plot(yrs, diff_ts_anomaly, label=f"{channel} {flavor_list[1]} - {flavor_list[0]} Anomaly", color='black')
        # fit a linear trend to the difference time anomaly series
        coeffs = np.polyfit(yrs, diff_ts_anomaly, 1)
        trend_line = np.polyval(coeffs, yrs)
        ax.plot(yrs, trend_line, label=f"Trend: {coeffs[0]*10.0:.4f} K/decade", color='red')
        ax.legend()
        ax.set_title(f"Tropical Average Time Series Difference of {channel}")
        ax.set_xlabel("Year")
        ax.set_ylabel("Brightness Temperature (K)")
        ax.set_ylim(-0.2, 0.2)
        ax.legend()

        png_file = path_to_plots / f"{channel}_{flavor_list[1]}-{flavor_list[0]}_Tropical_Average_Time_Series_Difference.png"
        fig.savefig(png_file)

        fig,ax = plt.subplots(figsize=(12,6))
        for flavor in flavor_list:
            
            time_series = global_time_series[f"{channel}_{flavor}_anomaly"]
            ax.plot(yrs, time_series, label=f"{channel} {flavor}")
            if flavor == flavor_list[0]:
                # compute the linear trend for the baseline flavor
                coeffs = np.polyfit(yrs, time_series, 1)
                trend_line = np.polyval(coeffs, yrs)
                ax.plot(yrs, trend_line, label=f"Trend: {coeffs[0]*10.0:.4f} K/decade", color='blue')


        # diff_ts_anomaly = global_time_series[f"{channel}_{flavor_list[1]}_anomaly"] - global_time_series[f"{channel}_{flavor_list[0]}_anomaly"]
        # ax.plot(yrs, diff_ts_anomaly, label=f"{channel} {flavor_list[1]} - {flavor_list[0]} Anomaly", color='black')
        ax.set_title(f"Global Anomaly: {channel}")
        ax.set_xlabel("Year")
        ax.set_ylabel("Brightness Temperature Anomaly (K)")
        ax.legend()

        png_file = path_to_plots / f"{channel}_Global_Average_Anomaly_Time_Series.png"
        fig.savefig(png_file)

        print(f"Plots saved in {path_to_plots}")
        print()



    print()
        