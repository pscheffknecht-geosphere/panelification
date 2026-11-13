"""Tests for the Italian radar reader, on small synthetic GRIB2 files."""

import datetime as dt

import eccodes
import numpy as np
import pytest

import read_italian_radar as ir

NI, NJ = 4, 3


def _write_hour(path, values, units_ok=True):
    """Write one regular_ll GRIB2 field like the hourly radar files (rate sums, 9999 missing)."""
    h = eccodes.codes_grib_new_from_samples("regular_ll_sfc_grib2")
    for key, val in [("Ni", NI), ("Nj", NJ),
                     ("latitudeOfFirstGridPointInDegrees", 45.), ("longitudeOfFirstGridPointInDegrees", 10.),
                     ("latitudeOfLastGridPointInDegrees", 46.), ("longitudeOfLastGridPointInDegrees", 11.5),
                     ("iDirectionIncrementInDegrees", 0.5), ("jDirectionIncrementInDegrees", 0.5),
                     ("jScansPositively", 1)]:
        eccodes.codes_set(h, key, val)
    if units_ok:  # precipitation rate from radar, kg m-2 s-1
        eccodes.codes_set(h, "discipline", 0)
        eccodes.codes_set(h, "parameterCategory", 15)
        eccodes.codes_set(h, "parameterNumber", 17)
    eccodes.codes_set(h, "missingValue", ir.MISSING_VALUE)
    eccodes.codes_set(h, "bitmapPresent", 1)
    eccodes.codes_set_values(h, values.ravel())
    with open(path, "wb") as f:
        eccodes.codes_write(h, f)
    eccodes.codes_release(h)


@pytest.fixture
def radar_dir(tmp_path):
    start = dt.datetime(2026, 11, 12, 0)
    hour0 = np.full((NJ, NI), 0.001)
    hour1 = np.full((NJ, NI), 0.002)
    hour0[0, 0] = ir.MISSING_VALUE  # missing only in the first hour
    hour1[2, 3] = ir.MISSING_VALUE  # missing only in the second hour
    _write_hour(ir.italian_radar_file(start, tmp_path), hour0)
    _write_hour(ir.italian_radar_file(start + dt.timedelta(hours=1), tmp_path), hour1)
    return tmp_path, start


def test_file_name():
    assert ir.italian_radar_file(dt.datetime(2026, 11, 12, 7), "/x") == "/x/italy_radar_20261112_07.grib"


def test_read_hour_converts_rate_sum_to_mm(radar_dir):
    directory, start = radar_dir
    precip, lat, lon = ir.read_hour(ir.italian_radar_file(start, directory))
    assert precip.shape == lat.shape == lon.shape == (NJ, NI)
    assert np.isnan(precip[0, 0])
    np.testing.assert_allclose(precip[1, 1], 0.001 * 300., rtol=1e-4)


def test_accumulation_and_missing(radar_dir):
    directory, start = radar_dir
    data_list = ir.read_italian_radar([], start, start + dt.timedelta(hours=2), None, directory=directory)
    obs = data_list[0]
    assert obs["type"] == "obs" and obs["conf"] == "italian_radar"
    rr = obs["precip_data"]
    # a point missing in any hour is missing in the sum
    assert np.isnan(rr[0, 0]) and np.isnan(rr[2, 3])
    assert np.sum(np.isnan(rr)) == 2
    np.testing.assert_allclose(rr[1, 1], (0.001 + 0.002) * 300., rtol=1e-4)
    assert obs["lat"].min() == pytest.approx(45.) and obs["lon"].max() == pytest.approx(11.5)


def test_missing_file_exits(radar_dir):
    directory, start = radar_dir
    with pytest.raises(SystemExit):
        ir.read_italian_radar([], start, start + dt.timedelta(hours=3), None, directory=directory)
