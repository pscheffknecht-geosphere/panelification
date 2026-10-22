"""Tests for parameter_settings.py — configuration lookups."""

import argparse
import numpy as np
import pytest

import parameter_settings


def _args(**overrides):
    defaults = dict(parameter="precip", d_windows=[], duration=1,
                    mode="normal", cmap="mycolors", colormap='print')
    defaults.update(overrides)
    return argparse.Namespace(**defaults)


# =====================================================================
# get_fss_thresholds
# =====================================================================

class TestGetFssThresholds:

    def test_precip_returns_9_values(self):
        result = parameter_settings.get_fss_thresholds(_args())
        assert len(result) == 9
        assert result[-1] == 100.0

    def test_precip2(self):
        result = parameter_settings.get_fss_thresholds(_args(parameter="precip2"))
        assert len(result) == 9
        assert result[0] == 1.0

    def test_all_parameters_non_empty(self):
        for param in ["precip", "precip2", "precip3", "sunshine",
                      "hail", "gusts", "lightning", "cma",
                      "wv063", "wv073", "ir105"]:
            result = parameter_settings.get_fss_thresholds(_args(parameter=param))
            assert len(result) > 0, f"empty thresholds for {param}"

    def test_cma_depends_on_duration(self):
        r1 = parameter_settings.get_fss_thresholds(_args(parameter="cma", duration=1))
        r3 = parameter_settings.get_fss_thresholds(_args(parameter="cma", duration=3))
        assert len(r3) > len(r1)


# =====================================================================
# get_windows
# =====================================================================

class TestGetWindows:

    def test_default_precip(self):
        result = parameter_settings.get_windows(_args())
        assert len(result) == 12
        assert result[0] == 10

    def test_default_cma(self):
        result = parameter_settings.get_windows(_args(parameter="cma"))
        assert result == parameter_settings.get_windows(_args())

    def test_custom_windows_passthrough(self):
        custom = [5, 15, 25]
        result = parameter_settings.get_windows(_args(d_windows=custom))
        assert result == custom


# =====================================================================
# FSS rank plot labels
# =====================================================================

class TestThresholdLabels:

    def test_cma_no_percentile_rows(self):
        ydict = parameter_settings.get_threshold_ydict(_args(parameter="cma", duration=3))
        assert list(ydict.values()) == ["0.5", "1.5", "2.5"]

    def test_precip_labels(self):
        ydict = parameter_settings.get_threshold_ydict(_args())
        assert list(ydict.values()) == ["0.1", "1", "5", "10", "25", "35", "50", "75", "100", "",
                                        "25%", "50%", "75%", "90%", "95%"]

    def test_one_label_per_fss_row(self):
        """ every parameter gets one label per threshold and, after a separator, per percentile threshold """
        for param in ["precip", "precip2", "precip3", "sunshine",
                      "hail", "gusts", "lightning", "cma",
                      "wv063", "wv073", "ir105"]:
            args = _args(parameter=param, duration=6)
            axes = parameter_settings.get_axes_for_fss_rank_plot(args)
            n_percentiles = len(parameter_settings.get_fss_percentiles(args))
            n_rows = (len(parameter_settings.get_fss_thresholds(args))
                      + (1 + n_percentiles if n_percentiles else 0))
            assert len(axes["ydict"]) == len(axes["yticks"]) == n_rows
            assert len(axes["xdict"]) == len(axes["xticks"]) == len(parameter_settings.get_windows(args))


# =====================================================================
# get_cmap_and_levels
# =====================================================================

class TestGetCmapAndLevels:

    def test_precip_returns_tuple(self):
        result = parameter_settings.get_cmap_and_levels(_args())
        assert len(result) == 3
        levels, cmap, norm = result
        assert len(levels) > 0

    def test_all_parameters(self):
        for param in ["precip", "precip2", "precip3", "sunshine",
                      "hail", "gusts", "lightning", "cma",
                      "wv063", "wv073", "ir105"]:
            result = parameter_settings.get_cmap_and_levels(_args(parameter=param))
            assert len(result) == 3


# =====================================================================
# title_part / colorbar_label
# =====================================================================

class TestLabels:

    def test_title_part_precip(self):
        result = parameter_settings.title_part(_args())
        assert "Precip" in result

    def test_colorbar_label_precip(self):
        result = parameter_settings.colorbar_label(_args())
        assert "precipitation" in result

    def test_all_parameters_have_titles(self):
        for param in ["precip", "precip2", "precip3", "sunshine",
                      "hail", "gusts", "lightning", "cma",
                      "wv063", "wv073", "ir105"]:
            result = parameter_settings.title_part(_args(parameter=param))
            assert isinstance(result, str) and len(result) > 0


# =====================================================================
# colormap selection (--colormap default/new/print)
# =====================================================================

class TestPrecipMycolors:

    def test_default_matches_constant(self):
        out = parameter_settings._precip_mycolors(_args(colormap='default'))
        assert out is parameter_settings._MYCOLORS_DEFAULT

    def test_new_matches_constant(self):
        out = parameter_settings._precip_mycolors(_args(colormap='new'))
        assert out is parameter_settings._MYCOLORS_NEW

    def test_print_matches_constant(self):
        out = parameter_settings._precip_mycolors(_args(colormap='print'))
        assert out is parameter_settings._MYCOLORS_PRINT

    def test_missing_attr_falls_back_to_default(self):
        args = argparse.Namespace(parameter="precip", d_windows=[], duration=1,
                                  mode="normal", cmap="mycolors")
        out = parameter_settings._precip_mycolors(args)
        assert out is parameter_settings._MYCOLORS_DEFAULT

    def test_three_palettes_same_length(self):
        assert len(parameter_settings._MYCOLORS_DEFAULT) == \
               len(parameter_settings._MYCOLORS_NEW) == \
               len(parameter_settings._MYCOLORS_PRINT) == 15

    def test_cmap_differs_between_variants(self):
        lv_d, cmap_d, _ = parameter_settings.get_cmap_and_levels(_args(colormap='default'))
        lv_n, cmap_n, _ = parameter_settings.get_cmap_and_levels(_args(colormap='new'))
        lv_p, cmap_p, _ = parameter_settings.get_cmap_and_levels(_args(colormap='print'))
        assert lv_d == lv_n == lv_p
        # ListedColormap lookups differ between variants
        assert not np.allclose(cmap_d(0.3), cmap_n(0.3))
        assert not np.allclose(cmap_n(0.3), cmap_p(0.3))


# =====================================================================
# dynamic levels of the brightness temperatures
# =====================================================================

class TestDynamicLevels:

    def test_levels_cover_range(self):
        levels = parameter_settings.dynamic_levels(216.3, 238.8)
        assert levels[0] <= 216.3 and levels[-1] >= 238.8

    def test_step_keeps_interval_count(self):
        levels = parameter_settings.dynamic_levels(204.8, 323.6)
        assert len(levels) - 1 <= parameter_settings.BT_MAX_INTERVALS
        assert np.diff(levels)[0] == 10.

    def test_narrow_range_uses_smallest_step(self):
        levels = parameter_settings.dynamic_levels(236.2, 238.8)
        assert list(levels) == [236., 237., 238., 239.]

    def test_constant_field(self):
        levels = parameter_settings.dynamic_levels(240., 240.)
        assert len(levels) == 2

    def test_bt_uses_data_range(self):
        for param in ["wv063", "wv073", "ir105"]:
            levels, _, _ = parameter_settings.get_cmap_and_levels(_args(parameter=param), data_range=(220.1, 241.7))
            assert levels[0] == 220. and levels[-1] == 242.
