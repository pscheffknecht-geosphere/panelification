"""Reader for the Italian radar precipitation composite.

The input are hourly GRIB2 files italy_radar_YYYYMMDD_HH.grib, made from the
5-minute radar files with accumulate_hourly.py (in /data/ita_radar). The file
of hour HH covers the precipitation from HH:00 to HH+1:00 and holds the SUM of
the 12 five-minute fields valid at HH:00, HH:05, ..., HH:55. These fields are
precipitation RATES in kg m-2 s-1 (shortName rdpr), so the hourly amount in mm
is that sum times the 300 s each five-minute field stands for.

Grid points outside radar coverage are missing (9999 / bitmap) and stay
missing (NaN). A grid point missing in any hour of the verification window is
missing in the accumulated field, so coverage gaps never count as dry.
"""
import datetime as dt
import os
import sys

import numpy as np
import pygrib

import logging
logger = logging.getLogger(__name__)

ITALIAN_RADAR_DIR = "/data/ita_radar/hourly"
ITALIAN_RADAR_FILE = "italy_radar_{:%Y%m%d_%H}.grib"
# seconds of precipitation each summed five-minute rate field stands for
SECONDS_PER_FIELD = 300.
# values marking missing grid points in the files
MISSING_VALUE = 9999.


def italian_radar_file(tt, directory=ITALIAN_RADAR_DIR):
    """Path of the file with the precipitation from tt to tt + 1 hour."""
    return os.path.join(directory, ITALIAN_RADAR_FILE.format(tt))


def read_hour(file_name):
    """Hourly precipitation (mm) of one file, missing grid points are NaN.

    Returns (precip, lat, lon)."""
    with pygrib.open(file_name) as grbs:
        grb = grbs.message(1)
        units = grb["units"]
        if units != "kg m**-2 s**-1":
            logger.warning(f"Italian radar {file_name} has units {units}, expected kg m**-2 s**-1 "
                           f"(precipitation rate), converting it as a rate anyway")
        values = grb.values
        lat, lon = grb.latlons()
    data = np.ma.getdata(values).astype(np.float64)
    missing = np.ma.getmaskarray(values) | (data >= MISSING_VALUE) | (data < 0.)
    precip = np.where(missing, np.nan, data * SECONDS_PER_FIELD)
    return precip, lat, lon


def read_italian_radar(data_list, start_date, end_date, args, directory=ITALIAN_RADAR_DIR):
    """Accumulate the hourly Italian radar fields from start_date to end_date."""
    logger.info("Accumulating Italian radar from {:s} to {:s}".format(
        start_date.strftime("%Y-%m-%d %H:%M"), end_date.strftime("%Y-%m-%d %H:%M")))
    precip, lat, lon = None, None, None
    tt = start_date
    while tt < end_date:
        file_name = italian_radar_file(tt, directory)
        if not os.path.isfile(file_name):
            logger.critical(f"Italian radar file {file_name} not found!!")
            sys.exit(1)
        logger.info(f"reading Italian radar from {file_name}")
        rr, lat_tt, lon_tt = read_hour(file_name)
        if precip is None:
            precip, lat, lon = rr, lat_tt, lon_tt
        else:
            if rr.shape != precip.shape:
                logger.critical(f"Italian radar grid of {file_name} differs from the first file!!")
                sys.exit(1)
            precip = precip + rr  # NaN in any hour stays NaN
        tt += dt.timedelta(hours=1)
    if precip is None:
        logger.critical("No Italian radar files to read, empty verification window!!")
        sys.exit(1)
    nan_frac = np.mean(np.isnan(precip))
    logger.info("Italian radar accumulated field: NaN fraction {:.1%}, max precip {:.2f} mm".format(
        nan_frac, np.nanmax(precip) if nan_frac < 1. else float('nan')))
    data_list.insert(0, {
        'conf': 'italian_radar',
        'type': 'obs',
        'name': 'italian_radar',
        'lat': np.asarray(lat),
        'lon': np.asarray(lon),
        'precip_data': precip})
    return data_list
