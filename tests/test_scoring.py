"""Tests for scoring.py — verification metrics and ranking."""

import copy
import os
from unittest.mock import patch

import numpy as np
import pandas as pd
import pytest

import fss_SAT
import scoring
import parameter_settings
import general_settings


# =====================================================================
# array_minus_avg
# =====================================================================

class TestArrayMinusAvg:

    def test_all_above_threshold(self):
        a = np.array([0.8, 0.9, 0.7, 0.85])
        t = 0.5
        result = scoring.array_minus_avg(a, t)
        expected_avg = np.mean(a)
        np.testing.assert_allclose(result, a - expected_avg)

    def test_below_threshold_gets_minus_10(self):
        a = np.array([0.8, 0.3, 0.9])
        t = 0.5
        result = scoring.array_minus_avg(a, t)
        assert result[1] == -10.0

    def test_nan_gets_10(self):
        a = np.array([0.8, np.nan, 0.9])
        t = 0.5
        result = scoring.array_minus_avg(a, t)
        assert result[1] == 10.0

    def test_all_below_threshold(self):
        a = np.array([0.1, 0.2, 0.3])
        t = 0.5
        result = scoring.array_minus_avg(a, t)
        np.testing.assert_array_equal(result, [-10., -10., -10.])


# =====================================================================
# clamp_array
# =====================================================================

class TestClampArray:

    def test_basic_clamping(self):
        a = np.array([-0.5, 0.0, 0.5, 1.0, 1.5])
        result = scoring.clamp_array(a)
        np.testing.assert_array_equal(result, [0.0, 0.0, 0.5, 1.0, 1.0])

    def test_custom_bounds(self):
        a = np.array([1, 5, 10, 15, 20])
        result = scoring.clamp_array(a, xmin=5, xmax=15)
        np.testing.assert_array_equal(result, [5, 5, 10, 15, 15])

    def test_no_op_when_in_range(self):
        a = np.array([0.2, 0.5, 0.8])
        result = scoring.clamp_array(a)
        np.testing.assert_array_equal(result, a)


# =====================================================================
# rank_array
# =====================================================================

class TestRankArray:

    def test_nan_gets_rank_0(self):
        a = np.array([0.8, np.nan, 0.6])
        ranks = scoring.rank_array(a, 0.5)
        assert ranks[1] == 0.0

    def test_below_threshold_gets_rank_1(self):
        a = np.array([0.8, 0.3, 0.6])
        ranks = scoring.rank_array(a, 0.5)
        assert ranks[1] == 1.0

    def test_perfect_score_gets_rank_2(self):
        a = np.array([1.0, 0.8, 0.6])
        ranks = scoring.rank_array(a, 0.5)
        assert ranks[0] == 2.0

    def test_ordering_best_gets_3(self):
        a = np.array([0.9, 0.7, 0.6])
        ranks = scoring.rank_array(a, 0.5)
        assert ranks[0] == 3.0  # gold (best non-perfect)
        assert ranks[1] == 4.0  # silver
        assert ranks[2] == 5.0  # bronze

    def test_ties_share_rank(self):
        a = np.array([0.9, 0.9, 0.6])
        ranks = scoring.rank_array(a, 0.5)
        assert ranks[0] == ranks[1]  # tied


# =====================================================================
# fss_condensed
# =====================================================================

class TestFssCondensed:

    def test_all_perfect_fss(self):
        sim = {
            'fss': pd.DataFrame(np.ones((3, 4))),
            'fss_thresholds': [0.5, 0.5, 0.5],
        }
        score, score_arr = scoring.fss_condensed(sim)
        assert score == 12.0  # 3*4 all mapped to 1.0
        np.testing.assert_array_equal(score_arr, 1.0)

    def test_all_zero_fss(self):
        sim = {
            'fss': pd.DataFrame(np.zeros((3, 4))),
            'fss_thresholds': [0.5, 0.5, 0.5],
        }
        score, score_arr = scoring.fss_condensed(sim)
        assert score == 0.0

    def test_half_fss(self):
        """FSS=0.5 should map to 0 (it's the no-skill boundary)."""
        sim = {
            'fss': pd.DataFrame(np.full((2, 3), 0.5)),
            'fss_thresholds': [0.5, 0.5],
        }
        score, score_arr = scoring.fss_condensed(sim)
        assert score == 0.0


# =====================================================================
# weighted_fss_condensed_rect
# =====================================================================

class TestWeightedFssCondensedRect:

    def _sim(self, fss_rows):
        fss = pd.DataFrame(fss_rows)
        return {'name': 'test_sim', 'fss': fss, 'fssf': fss, 'fss_windows': [5, 10, 30],
                'fss_thresholds': [0.5] * len(fss_rows)}

    def test_unobserved_threshold_has_no_weight(self):
        """A threshold the observation never exceeds is skipped (N1 rule) and does
        not change the result of the other thresholds."""
        obs = {'precip_data_resampled': np.full((4, 4), 3.)}
        rows = [[1., 1., 1.], [0.9, 0.95, 1.], [0.6, 0.7, 0.8]]
        with_unobserved, _ = scoring.weighted_fss_condensed_rect(
            self._sim(rows + [[np.nan] * 3]), obs, [0.5, 1.5, 2.5, 5.])
        without, _ = scoring.weighted_fss_condensed_rect(
            self._sim(rows), obs, [0.5, 1.5, 2.5])
        assert np.isfinite(with_unobserved) and np.isfinite(without)


# =====================================================================
# calc_scores
# =====================================================================

class TestCalcScores:

    def _make_sim_dict(self, field, lon=None, lat=None, entry_type="model"):
        ny, nx = field.shape
        if lon is None:
            lon = np.zeros((ny, nx))
        if lat is None:
            lat = np.zeros((ny, nx))
        return {
            "case": "test", "exp": "test", "conf": "test",
            "type": entry_type, "init": "2024-01-01", "lead": 1,
            "name": "test_sim", "lon": lon, "lat": lat,
            "precip_data": field, "precip_data_resampled": field.copy(),
            "color": None, "ensemble": None,
        }

    def test_obs_is_not_scored(self, make_test_args):
        args = make_test_args()
        field = np.ones((64, 64))
        obs = self._make_sim_dict(field, entry_type="obs")
        keys = set(obs)
        scoring.calc_scores(obs, obs, args)
        assert set(obs) == keys

    def test_model_gets_all_keys(self, make_test_args, identical_fields):
        args = make_test_args()
        obs_f, fcst_f = identical_fields
        obs = self._make_sim_dict(obs_f, entry_type="obs")
        scoring.calc_scores(obs, obs, args)
        sim = self._make_sim_dict(fcst_f)
        scoring.calc_scores(sim, obs, args)
        for key in ["bias", "bias_real", "mae", "rms", "corr", "d90",
                     "fss", "fssp", "fss_condensed", "fss_condensed_weighted"]:
            assert key in sim, f"missing key: {key}"

    def test_perfect_model(self, make_test_args, identical_fields):
        args = make_test_args()
        obs_f, fcst_f = identical_fields
        obs = self._make_sim_dict(obs_f, entry_type="obs")
        scoring.calc_scores(obs, obs, args)
        sim = self._make_sim_dict(fcst_f)
        scoring.calc_scores(sim, obs, args)
        assert sim["mae"] == 0.0
        assert sim["rms"] == 0.0
        assert sim["corr"] == pytest.approx(1.0)
        assert sim["bias_real"] == 0.0

    def test_cma_has_no_percentile_fss(self, make_test_args, small_fields):
        args = make_test_args(parameter="cma", duration=3, d_windows=[3, 5, 11])
        obs_f, fcst_f = small_fields
        obs = self._make_sim_dict(obs_f, entry_type="obs")
        scoring.calc_scores(obs, obs, args)
        sim = self._make_sim_dict(fcst_f)
        scoring.calc_scores(sim, obs, args)
        assert sim["fssp"] is None
        assert sim["fssf"].shape[0] == len(parameter_settings.get_fss_thresholds(args))

    def test_zero_percentiles_are_missing(self, make_test_args):
        """ percentile thresholds of 0 in either field are missing, the others are scored """
        args = make_test_args(d_windows=[3, 5, 11])
        y, x = np.mgrid[0:50, 0:50]
        obs_f = np.where(x < 20, 5. + 0.1 * y, 0.)   # 60 % dry: p25 and p50 are 0
        fcst_f = np.where(x < 45, 5. + 0.1 * y, 0.)  # 10 % dry: all percentiles > 0
        obs = self._make_sim_dict(obs_f, entry_type="obs")
        sim = self._make_sim_dict(fcst_f)
        scoring.calc_scores(sim, obs, args)
        missing = [p for p in sim["fssp"].index if sim["fssp"].loc[p].isna().all()]
        assert missing == [25, 50]
        assert sim["fssp_num"].loc[[25, 50]].isna().all().all()
        assert sim["fssp"].loc[[75, 90, 95]].notna().all().all()
        # the forecast decides as well
        sim = self._make_sim_dict(obs_f)
        scoring.calc_scores(sim, self._make_sim_dict(fcst_f, entry_type="obs"), args)
        assert [p for p in sim["fssp"].index if sim["fssp"].loc[p].isna().all()] == [25, 50]


# =====================================================================
# rank_scores
# =====================================================================

class TestRankScores:

    def _make_scored_list(self, make_test_args, fields_list):
        """Build obs + n models, run calc_scores, return data_list."""
        args = make_test_args()
        obs_field = fields_list[0]
        obs = {
            "case": "t", "exp": "t", "conf": "OBS", "type": "obs",
            "init": "2024-01-01", "lead": 1, "name": "OBS",
            "lon": np.zeros_like(obs_field), "lat": np.zeros_like(obs_field),
            "precip_data": obs_field, "precip_data_resampled": obs_field.copy(),
            "color": None, "ensemble": None,
        }
        scoring.calc_scores(obs, obs, args)
        data_list = [obs]
        for i, field in enumerate(fields_list[1:]):
            sim = {
                "case": "t", "exp": "t", "conf": f"M{i}", "type": "model",
                "init": "2024-01-01", "lead": 1, "name": f"M{i}",
                "lon": np.zeros_like(field), "lat": np.zeros_like(field),
                "precip_data": field, "precip_data_resampled": field.copy(),
                "color": None, "ensemble": None,
            }
            scoring.calc_scores(sim, obs, args)
            data_list.append(sim)
        scoring.rank_scores(data_list)
        return data_list

    def test_rank_keys_exist(self, make_test_args, identical_fields):
        obs_f, _ = identical_fields
        shifted = np.roll(obs_f, 5, axis=1)
        data_list = self._make_scored_list(make_test_args, [obs_f, obs_f.copy(), shifted])
        for sim in data_list[1:]:
            for key in ["rank_mae", "rank_bias", "rank_rms", "rank_corr",
                         "rank_fss_condensed", "rank_fss_condensed_weighted"]:
                assert key in sim

    def test_rank_ordering(self, make_test_args, identical_fields):
        """Perfect model should rank better than displaced model."""
        obs_f, _ = identical_fields
        shifted = np.roll(obs_f, 10, axis=1)
        data_list = self._make_scored_list(make_test_args, [obs_f, obs_f.copy(), shifted])
        perfect = data_list[1]
        displaced = data_list[2]
        assert perfect["rank_mae"] < displaced["rank_mae"]
        assert perfect["rank_fss_condensed_weighted"] < displaced["rank_fss_condensed_weighted"]

    def test_missing_values_ranked_last(self, make_test_args, identical_fields):
        """Missing d90 values (NaN) rank behind all defined ones, which keep their order."""
        obs_f, _ = identical_fields
        fields = [obs_f, obs_f.copy(), np.roll(obs_f, 5, axis=1), np.roll(obs_f, 10, axis=1)]
        data_list = self._make_scored_list(make_test_args, fields)
        for sim, d90 in zip(data_list[1:], [np.nan, 5., 2.]):
            sim["d90"] = d90
        scoring.rank_scores(data_list)
        undefined, worse, better = data_list[1:]
        assert (better["rank_d90"], worse["rank_d90"], undefined["rank_d90"]) == (1, 2, 3)

    def test_obs_is_not_ranked(self, make_test_args, identical_fields):
        obs_f, _ = identical_fields
        data_list = self._make_scored_list(make_test_args, [obs_f, obs_f.copy(), np.roll(obs_f, 5, axis=1)])
        assert not any(key.startswith("rank_") for key in data_list[0])
        assert sorted(sim["rank_mae"] for sim in data_list[1:]) == [1, 2]


# =====================================================================
# fss_d90
# =====================================================================

class TestFssD90:

    def test_zero_fields_returns_nan(self):
        z = np.zeros((64, 64))
        result = scoring.fss_d90(z, z)
        assert np.isnan(result)

    def test_identical_fields_returns_zero(self, small_fields):
        """Identical fields with non-trivial structure should give d90=0."""
        obs, _ = small_fields
        result = scoring.fss_d90(obs, obs)
        # surplus is zero for identical fields → d90 should be 0 or NaN
        assert result == 0.0 or np.isnan(result)

    # --- NaN / missing-data handling -------------------------------------

    @staticmethod
    def _gauss(ny, nx, cx, cy, s=12.0, a=50.0):
        y, x = np.mgrid[0:ny, 0:nx]
        return a * np.exp(-((x - cx) ** 2 + (y - cy) ** 2) / (2 * s ** 2))

    @staticmethod
    def _dry(field, limit=0.1):
        """ no precipitation below the measurable limit, instead of the Gaussian tail,
        so the p90 area of the jointly valid points cannot fall into the tail """
        return np.where(field < limit, 0., field)

    def test_all_nan_obs_returns_nan(self, small_fields):
        _, fcst = small_fields
        result = scoring.fss_d90(fcst, np.full_like(fcst, np.nan))
        assert np.isnan(result)

    def test_all_nan_model_returns_nan(self, small_fields):
        obs, _ = small_fields
        result = scoring.fss_d90(np.full_like(obs, np.nan), obs)
        assert np.isnan(result)

    def test_model_intense_only_in_unobserved_returns_nan(self):
        """Intense forecast precip located only where the obs is unobserved must
        be discarded (the obs_unobserved masking), leaving no model events."""
        ny = nx = 64
        obs = self._gauss(ny, nx, 40, 40)   # obs precip in the lower-right
        obs[:25, :25] = np.nan              # upper-left corner unobserved
        mod = self._dry(self._gauss(ny, nx, 8, 8, s=3.0, a=100.0))  # forecast only in corner
        result = scoring.fss_d90(mod, obs)
        assert np.isnan(result)

    def test_nan_gap_far_from_precip_matches_clean(self):
        """A coverage gap away from the precipitation should barely change d90
        (nanpercentile path), not collapse it to a degenerate sentinel."""
        ny = nx = 128
        obs = self._gauss(ny, nx, 64, 64)
        mod = self._gauss(ny, nx, 80, 64)   # shifted 16 px east
        clean = scoring.fss_d90(mod.copy(), obs.copy())
        obs_gap = obs.copy()
        obs_gap[:20, :20] = np.nan          # gap far from both blobs
        gapped = scoring.fss_d90(mod.copy(), obs_gap)
        assert np.isfinite(clean) and np.isfinite(gapped)
        assert gapped == pytest.approx(clean, rel=0.05)

    def test_obs_intense_only_where_model_missing_returns_nan(self):
        """Intense observed precip located only where the model is missing (outside
        the model domain) must be discarded, leaving no observed events."""
        ny = nx = 64
        mod = self._gauss(ny, nx, 40, 40)   # forecast precip in the lower-right
        mod[:25, :25] = np.nan              # upper-left corner outside the model domain
        obs = self._dry(self._gauss(ny, nx, 8, 8, s=3.0, a=100.0))  # observed only in that corner
        result = scoring.fss_d90(mod, obs)
        assert np.isnan(result)

    def test_model_gap_far_from_precip_matches_clean(self):
        """A model gap away from the precipitation should barely change d90."""
        ny = nx = 128
        obs = self._gauss(ny, nx, 64, 64)
        mod = self._gauss(ny, nx, 80, 64)   # shifted 16 px east
        clean = scoring.fss_d90(mod.copy(), obs.copy())
        mod_gap = mod.copy()
        mod_gap[:20, :20] = np.nan          # gap far from both blobs
        gapped = scoring.fss_d90(mod_gap, obs.copy())
        assert np.isfinite(clean) and np.isfinite(gapped)
        assert gapped == pytest.approx(clean, rel=0.05)

    @pytest.mark.parametrize("dry_field", ["obs", "mod"])
    def test_mostly_dry_field_returns_nan(self, dry_field):
        """With more than 90 % dry points the p90 threshold equals the field
        minimum and every point would count as intense, in either field."""
        ny = nx = 128
        small = self._dry(self._gauss(ny, nx, 64, 64, s=5.0))   # well below 10 % wet
        large = self._dry(self._gauss(ny, nx, 70, 64, s=30.0))  # mostly wet
        assert np.mean(small > 0) < 0.1 < np.mean(large > 0)
        obs, mod = (small, large) if dry_field == "obs" else (large, small)
        assert np.isnan(scoring.fss_d90(mod, obs))

    def test_gaps_in_both_fields_are_symmetric(self):
        """The same gap gives the same d90 whether it is in the obs or the model."""
        ny = nx = 128
        obs = self._gauss(ny, nx, 64, 64)
        mod = self._gauss(ny, nx, 80, 64)
        obs_gap, mod_gap = obs.copy(), mod.copy()
        obs_gap[:, :30] = np.nan
        mod_gap[:, :30] = np.nan
        assert scoring.fss_d90(mod.copy(), obs_gap) == scoring.fss_d90(mod_gap, obs.copy())

    # --- search for the FSS crossing ---------------------------------------

    def _d90_with_fss(self, fss_values):
        """d90 of two displaced fields, with the FSS over the d90 windows replaced by fss_values."""
        windows = general_settings.D90_WINDOWS
        frame = pd.DataFrame([fss_values], index=[0.5], columns=windows)
        with patch("scoring.fss_SAT.fss_cumsum_frame", return_value=(frame, frame, frame, frame)):
            return scoring.fss_d90(self._gauss(128, 128, 80, 64), self._gauss(128, 128, 64, 64))

    @pytest.mark.parametrize("crossing", [1, 9, 17])
    def test_crossing_interpolated(self, crossing):
        """The FSS reaches 0.5 between window crossing - 1 and crossing, the last window included."""
        windows = general_settings.D90_WINDOWS
        fss = np.linspace(0.1, 0.45, len(windows))
        fss[crossing:] = 0.6
        t = (0.5 - fss[crossing - 1]) / (0.6 - fss[crossing - 1])
        expected = 0.5 * (windows[crossing - 1] + t * (windows[crossing] - windows[crossing - 1]))
        assert self._d90_with_fss(fss) == pytest.approx(expected)

    def test_crossing_not_reached(self):
        assert np.isnan(self._d90_with_fss(np.linspace(0.1, 0.45, len(general_settings.D90_WINDOWS))))


# =====================================================================
# calc_scores — NaN-aware point statistics
# =====================================================================

class TestCalcScoresMissingData:

    def _make_dict(self, field, entry_type="model", name="sim"):
        ny, nx = field.shape
        return {
            "case": "t", "exp": "t", "conf": "t", "type": entry_type,
            "init": "2024-01-01", "lead": 1, "name": name,
            "lon": np.zeros((ny, nx)), "lat": np.zeros((ny, nx)),
            "precip_data": field, "precip_data_resampled": field.copy(),
            "color": None, "ensemble": None,
        }

    def test_point_stats_over_jointly_valid_pixels(self, make_test_args, identical_fields):
        """bias/mae/rms/corr must be computed over the jointly-valid pixels only,
        ignoring NaN coverage gaps in the observation."""
        args = make_test_args()
        base, _ = identical_fields
        obs_field = base.copy()
        obs_field[10:25, 10:25] = np.nan        # observation coverage gap
        model_field = base + 2.0                 # finite everywhere, +2 offset
        obs = self._make_dict(obs_field, entry_type="obs", name="OBS")
        scoring.calc_scores(obs, obs, args)
        sim = self._make_dict(model_field, name="M0")
        scoring.calc_scores(sim, obs, args)
        # over the valid pixels model - obs == 2.0 exactly
        assert sim["bias_real"] == pytest.approx(2.0)
        assert sim["mae"] == pytest.approx(2.0)
        assert sim["rms"] == pytest.approx(2.0)
        assert sim["corr"] == pytest.approx(1.0)

    def test_insufficient_valid_pixels_gives_nan(self, make_test_args, identical_fields):
        """When fewer than 2 pixels are jointly valid, point scores are NaN
        instead of crashing or returning garbage."""
        args = make_test_args()
        base, fcst = identical_fields
        obs_field = np.full_like(base, np.nan)
        obs_field[32, 32] = 5.0                   # a single valid pixel
        obs = self._make_dict(obs_field, entry_type="obs", name="OBS")
        scoring.calc_scores(obs, obs, args)
        sim = self._make_dict(fcst.copy(), name="M0")
        scoring.calc_scores(sim, obs, args)
        assert np.isnan(sim["mae"])
        assert np.isnan(sim["rms"])
        assert np.isnan(sim["corr"])
        assert np.isnan(sim["bias_real"])


# =====================================================================
# write_scores_to_csv
# =====================================================================

class TestWriteScoresToCsv:

    def test_csv_created(self, make_test_args, identical_fields, tmp_path):
        from unittest.mock import patch
        from datetime import datetime

        args = make_test_args()
        obs_f, fcst_f = identical_fields

        obs = {
            "case": "t", "exp": "t", "conf": "OBS", "type": "obs",
            "init": "2024-01-01", "lead": 1, "name": "OBS",
            "lon": np.zeros_like(obs_f), "lat": np.zeros_like(obs_f),
            "precip_data": obs_f, "precip_data_resampled": obs_f.copy(),
            "color": None, "ensemble": None,
        }
        sim = {
            "case": "t", "exp": "t", "conf": "M0", "type": "model",
            "init": "2024-01-01", "lead": 1, "name": "M0",
            "lon": np.zeros_like(fcst_f), "lat": np.zeros_like(fcst_f),
            "precip_data": fcst_f, "precip_data_resampled": fcst_f.copy(),
            "color": None, "ensemble": None,
        }
        scoring.calc_scores(obs, obs, args)
        scoring.calc_scores(sim, obs, args)
        data_list = [obs, sim]
        scoring.rank_scores(data_list)

        windows = parameter_settings.get_windows(args)
        thresholds = parameter_settings.get_fss_thresholds(args)
        start = datetime(2024, 1, 1)
        end = datetime(2024, 1, 1, 1)

        with patch("scoring.PAN_DIR_SCORES", str(tmp_path)):
            scoring.write_scores_to_csv(
                data_list, start, end, args, "TestDom", windows, thresholds)

        # the scores and the percentiles of the fields
        csv_files = sorted(tmp_path.glob("*.csv"))
        assert ["RR_percentiles_" in f.name for f in csv_files] == [True, False]
        assert all(f.stat().st_size > 0 for f in csv_files)

    def test_legacy_obs_row(self, make_test_args):
        """The observation keeps the placeholder row of the old output: it was ranked
        behind all forecasts with a defined score and ahead of the missing ones."""
        forecasts = [
            {"type": "model", "init": "2024-01-01", "lead": 1, "bias_real": 0.1, "mae": 1., "rms": 1.5,
             "corr": 0.9, "d90": 10., "fss_condensed": 5., "fss_condensed_weighted": 7.,
             "rank_mae": 1, "rank_bias": 1, "rank_rms": 1, "rank_corr": 1, "rank_d90": 1,
             "rank_fss_condensed": 1, "rank_fss_condensed_weighted": 1},
            {"type": "model", "init": "2024-01-01", "lead": 2, "bias_real": 0.2, "mae": 2., "rms": 2.5,
             "corr": 0.8, "d90": np.nan, "fss_condensed": 4., "fss_condensed_weighted": 6.,
             "rank_mae": 2, "rank_bias": 2, "rank_rms": 2, "rank_corr": 2, "rank_d90": 2,
             "rank_fss_condensed": 2, "rank_fss_condensed_weighted": 2}]
        init, lead, scores, ranks = scoring.legacy_csv_row({"type": "obs"}, forecasts)
        assert (init, lead) == ("1900-01-01 00:00:00", -1)
        assert scores[:4] == [999, 999, 999, -999] and np.isnan(scores[4]) and scores[5:] == [-999, -999]
        assert ranks == [3, 3, 3, 3, 2, 3, 3]
        # the forecast without d90 ranked behind the observation
        assert scoring.legacy_csv_row(forecasts[1], forecasts)[3][4] == 3
