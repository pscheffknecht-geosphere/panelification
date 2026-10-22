import os
import datetime as dt
import numpy as np
from netCDF4 import Dataset

import parameter_settings
from read_SAF import detect_lonlat_bounds

import logging
logger = logging.getLogger(__name__)

""" Brightness temperatures observed by the FCI on MTG

The files hold several channels as brightness temperatures in K on the
satellite grid, with lon and lat. The file of hour HH is the scan which
ends at HH, Europe is scanned shortly before HH."""


def check_paths(date):
    date_str = date.strftime("%Y%m%d%H")
    obs_file_templates = [
        f"/ment_arch2/pscheff/obs_short_FCIIR/netcdf_7_fciir_xx_{date_str}",
    ]
    for oft in obs_file_templates:
        logger.debug(f"Check for file {oft}...")
        if os.path.isfile(oft):
            return oft
    for oft in obs_file_templates:
        logger.error(f" {oft} does not exist")
    logger.critical(f"Did not find OBS file in any of the paths")
    raise FileNotFoundError


def read_FCI_obs(data_list, start_date, end_date, args):
    """ read the brightness temperature of the channel selected by the parameter at the
    start of each hour of the verification window, more than one hour is averaged """
    channel = parameter_settings.BRIGHTNESS_TEMPERATURE_CHANNELS[args.parameter]
    fields = []
    read_time = start_date
    while read_time < end_date:
        fci_file_path = check_paths(read_time)
        logger.info(f"reading FCI {channel} at {str(read_time)} from {fci_file_path}")
        with Dataset(fci_file_path, 'r') as nc:
            if not fields:
                # pixels in space have no lon and lat
                lon = np.ma.filled(nc.variables['lon'][:].astype(float), np.nan)
                lat = np.ma.filled(nc.variables['lat'][:].astype(float), np.nan)
            # missing brightness temperatures stay missing
            fields.append(np.ma.filled(nc.variables[channel][:].astype(float), np.nan))
        read_time += dt.timedelta(hours=1)
    bt = np.mean(fields, axis=0)
    # the files cover Europe, keep the region to save time when resampling
    xmin, xmax, ymin, ymax = detect_lonlat_bounds(lon, lat, args.region)
    bt = bt[ymin:ymax, xmin:xmax]
    lon = lon[ymin:ymax, xmin:xmax]
    lat = lat[ymin:ymax, xmin:xmax]
    logger.info(f"  FCI {channel} shape: {bt.shape}, {np.isnan(bt).sum()} missing values")
    data_list.insert(0, {
        'conf': 'FCI',
        'type': 'obs',
        'name': f'FCI {channel}',
        'lat': lat,
        'lon': lon,
        'precip_data': bt
    })
    return data_list
