from pathlib import Path
from cdo import Cdo
import glob

cdo = Cdo()

for year in range(2015, 2020):
    for month in range(1, 13):
        # #do surface

        # path_to_era5_surface = Path('/mnt/flux-write/ERA5/1hr/surface/') / f'y{year:04d}' / f'm{month:02d}'
        # path_to_era5_surface_1deg = Path('/mnt/flux-write/ERA5/1hr/surface_1deg/') / f'y{year:04d}' / f'm{month:02d}'
        # path_to_era5_surface_1deg.mkdir(parents=True, exist_ok=True)

        # if path_to_era5_surface.exists():
        #     file_list = glob.glob(str(path_to_era5_surface / 'era5_surface*.nc'))

        #     for file in file_list:
        #         output_file = path_to_era5_surface_1deg / Path(file).name
        #         if not output_file.exists():
        #             print(output_file)
        #             cdo.remapcon('r360x181', input=file, output=str(output_file))

        # # # do siconc

        # path_to_era5_siconc = Path('/mnt/flux-write/ERA5/1hr/siconc/') / f'y{year:04d}' / f'm{month:02d}'
        # path_to_era5_siconc_1deg = Path('/mnt/flux-write/ERA5/1hr/siconc_1deg/') / f'y{year:04d}' / f'm{month:02d}'
        # path_to_era5_siconc_1deg.mkdir(parents=True, exist_ok=True)

        # if path_to_era5_siconc.exists():
        #     file_list = glob.glob(str(path_to_era5_siconc / 'ERA5_sea_ice_area_fraction*.nc'))

        #     for file in file_list:
        #         output_file = path_to_era5_siconc_1deg / Path(file).name
        #         if not output_file.exists():
        #             print(output_file)
        #             cdo.remapcon('r360x181', input=file, output=str(output_file))
        #         else:
        #             print(f"Output file {output_file} already exists. Skipping regridding for {year:04d}-{month:02d}.")
        # # do uv
        path_to_era5_wind_10m = Path('/mnt/flux-write/ERA5/1hr/vector_10m_NS_wind/') / f'y{year:04d}'
        path_to_era5_wind_10m_1deg = Path('/mnt/flux-write/ERA5/1hr/vector_10m_NS_wind_1deg/') / f'y{year:04d}' / f'm{month:02d}'
        path_to_era5_wind_10m_1deg.mkdir(parents=True, exist_ok=True)

        if path_to_era5_wind_10m.exists():
            file_list = glob.glob(str(path_to_era5_wind_10m / f'ERA5_10m_UV_NS*{month:02d}.nc'))

            for file in file_list:
                output_file = path_to_era5_wind_10m_1deg / Path(file).name
                if not output_file.exists():
                    print(output_file)
                    cdo.remapcon('r360x181', input=file, output=str(output_file))

        #do profiles

        # path_to_era5_profiles = Path('/mnt/flux-write/ERA5/1hr/profiles/') / f'y{year:04d}' / f'm{month:02d}'
        # path_to_era5_profiles_1deg = Path('/mnt/flux-write/ERA5/1hr/profiles_1deg/') / f'y{year:04d}' / f'm{month:02d}'
        # path_to_era5_profiles_1deg.mkdir(parents=True, exist_ok=True)

        # if path_to_era5_profiles.exists():
        #     file_list = glob.glob(str(path_to_era5_profiles / 'era5_levels*.nc'))

        #     for file in file_list:
        #         output_file = path_to_era5_profiles_1deg / Path(file).name
        #         if not output_file.exists():
        #             print(output_file)
        #             cdo.remapcon('r360x181', input=file, output=str(output_file))


