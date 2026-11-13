# make map plots and panel them nicely to compare multiple simulations

#
import pyresample
from datetime import datetime
from datetime import timedelta as dt
from misc import loop_datetime, str2bool
import argparse
import logging
import numbers
from joblib import Parallel, delayed
import numpy as np
import os
import sys

from model_parameters import *
import scoring
import inca_functions as inca
import read_SAF
import read_fci
import read_opera as opera
import obs_from_db as obs
import read_antilope as antilope
import read_esp as esp
import read_italian_radar
import panel_plotter
import ens_plotter
import io_main as io
import io_fields
import io_scores
import scan_obs
import regions
import prepare_for_web
import parameter_settings
import ensembles
import ranking_check
import austria_mask

# try avoiding hanging during parallelized portions of the program
os.environ['MKL_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
os.environ['MKL_DYNAMIC'] = 'FALSE'

global args, start_date, end_date
start_date = datetime(2019,8,12,15,0,0)
end_date = datetime(2019,8,12,18,0,0)


def supports_color(stream):
    return hasattr(stream, "isatty") and stream.isatty()

class CustomLoggingFormatter(logging.Formatter):
    if not supports_color(sys.stdout):
        grey, yellow, red, bold_red, reset = [""] * 5
    else:
        grey = "\x1b[38;20m"
        yellow = "\x1b[93;20m"
        red = "\x1b[91;20m"
        bold_red = "\x1b[31;1m"
        reset = "\x1b[0m"

    base_format = (
        "%(asctime)s - %(name)s - %(levelname)s - "
        "%(message)s (%(filename)s:%(lineno)d)"
    )

    FORMATS = {
        logging.DEBUG: grey + base_format + reset,
        logging.INFO: grey + base_format + reset,
        logging.WARNING: yellow + base_format + reset,
        logging.ERROR: red + base_format + reset,
        logging.CRITICAL: bold_red + base_format + reset,
    }

    def format(self, record):
        log_fmt = self.FORMATS.get(record.levelno, self.base_format)
        return logging.Formatter(log_fmt).format(record)
    

def init_logging(args):
    root = logging.getLogger()
    root.setLevel(translate_logging_levels(args.loglevel))

    # Remove any pre-existing handlers (important!)
    root.handlers.clear()

    # Console handler (colored)
    console = logging.StreamHandler(sys.stdout)
    console.setLevel(root.level)
    console.setFormatter(CustomLoggingFormatter())
    root.addHandler(console)

    # Optional file handler (no colors!)
    if args.logfile:
        file_handler = logging.FileHandler(args.logfile)
        file_handler.setLevel(root.level)
        file_handler.setFormatter(
            logging.Formatter(
                "%(asctime)s - %(name)s - %(levelname)s - %(message)s"
            )
        )
        root.addHandler(file_handler)
    logging.info("Logging initialized.\n")


def translate_logging_levels(lvlstr):
    lvlstr = lvlstr.lower()
    level = logging.INFO #default
    if lvlstr == 'debug': level = logging.DEBUG
    if lvlstr == 'warning': level = logging.WARNING
    if lvlstr == 'error': level = logging.ERROR
    return level


def parse_arguments():
    global args
    parser = argparse.ArgumentParser(conflict_handler="resolve")
    parser.add_argument('--parameter', '-p', type=str, default='precip',
        help = 'parameter to verify/plot')
    parser.add_argument('--verif_dataset', type=str, default = 'INCAPlus',
        help = """select precip data set:
            INCA ........... INCA analysis over Austria
            INCA_Slovenia .. 5-minute INCA analysis over Slovenia (in ../OBS/INCA_Slovenia)
            OPERA .......... OPERA analysis over Europ (MUST be in ../OBS!!)
            italian_radar .. hourly Italian radar composite (see read_italian_radar.py)""")
    parser.add_argument('--region', type=str, default='Austria',
        help = 'select region for plot')
    parser.add_argument('--name', '-n', type=str, default='',
        help = 'name of the panels, if desired, will be used as prefix in the names of the saved files')
    parser.add_argument('--start', '-s', type=str, default=None,
        help = 'starting date as YYYYMMDDHH')
    parser.add_argument('--duration', '-d', type=int, default=1,
        help = 'accumulation duration in hours')
    parser.add_argument('--lead', '-l', type=int, default=[12], nargs='+',
        help = 'maximum lead time up to starting time in hours')
    parser.add_argument('--subdomains', '-u', type=str, default=["Default"],
        nargs='+',
        help = """ Select verification subdomains
            Subdomains are defined in regions.py for each region""")
    parser.add_argument('--sorting', type=str, default='model',
        help = """Sorting of the panels
            default ........ sort by model as given in the arguments
            model .......... sort by model name
            init ........... sort by init time
            <metric> ....... sort by a verification metric, i.e. any numeric
                             key present in the data_list entries (e.g. mae,
                             rms, bias, corr, d90, fss_condensed_weighted_rect).
                             Append ':desc' to reverse the order, e.g.
                             'corr:desc' or 'fss_condensed_weighted_rect:desc'.
                             Sorting happens after scores are calculated; the
                             observation panel always stays first.""")
    parser.add_argument('--draw_subdomain', nargs='?', default=True, const=True, type=str2bool,
        help = "Draw a rectangle to show the verification subdomain")
    parser.add_argument('--custom_experiment_file', type=str, 
        default = "custom_experiments.py",
        help = """file which contains information on model experiments""")
    parser.add_argument('--custom_experiments', type=str, nargs='+',
        default = None,
        help = """select from experiments listed in the custom_experiments_file""")
    # parser.add_argument('--output_format', type=str, default='png',
    #     help = "Desired output format (png, jpg, pdf, eps, ...)")
    parser.add_argument('--lonlat_limits', type=float, nargs='+',
        default = None,
        help = """Select custom corner points of verification subdomain:
            LonMin, LonMax, LatMin, LatMax)""")
    parser.add_argument('--draw', nargs='?', default=False, const=True, type=str2bool,
        help = 'draw panels if average rain is above 5 mm or maximum rain is above 100 mm')
    parser.add_argument('--forcedraw', nargs='?', default=False, const=True, type=str2bool,
        help = 'draw panels for all subdomains, no matter how much rain was observed')
    parser.add_argument('--cmap', type=str, default="mycolors",
        help = 'color map selection')
    parser.add_argument('--forcescore', nargs='?', default=False, const=True, type=str2bool,
        help = 'draw panels for all subdomains, no matter how much rain was observed')
    parser.add_argument('--draw_p90', nargs='?', default=False, const=True, type=str2bool,
        help = 'draw panels for all subdomains, no matter how much rain was observed')
    parser.add_argument('--clean', nargs='?', default=False, const=True, type=str2bool,
        help = 'do not draw/write verification metrics on the panels')
    parser.add_argument('--mask_plot_to_obs', nargs='?', default=False, const=True, type=str2bool,
        help = 'when plotting, mask model fields with NaN wherever the observation '
               'is NaN, so panels show only the area used for scoring')
    parser.add_argument('--mode', default='normal', type=str,
        help = """ Drawing mode:
            'normal' (default) ... Draw model data as-is
            'resampled' .......... Draw model data interpolated to INCA grid for verification""")
    #         'diff' ............. Draw interpolated rain field difference to INCA analysis\n
    parser.add_argument('--fix_nans', nargs='?', default=False, const=True, type=str2bool,
        help = 'Fix NaNs in OBS and Model fields by setting them to 0.')
    parser.add_argument('--save', nargs='?', default=False, const=True, type=str2bool,
        help = 'save the fields resampled to the verification subdomain to a NetCDF file in DATA')
    parser.add_argument('--save_native', nargs='?', default=False, const=True, type=str2bool,
        help = 'with --save, also store the fields on their native grids')
    parser.add_argument('--fss_mode', type=str, default='ranks')
    parser.add_argument('--fss_threshold_mode', type=str, default='over',
        choices=['over', 'under', 'between', 'tolerance'],
        help = 'Threshold mode for FSS binarisation (default: over)')
    parser.add_argument('--fss_tolerance', type=float, default=0.1,
        help = 'Tolerance fraction for FSS tolerance mode (default: 0.1)')
    parser.add_argument('--rank_by_fss_metric',type=str, default='fss_condensed_weighted',
        help = """Select score used when ranking simulation by their FSS performance:
        fss_total_abs_score .................. use the old FSS Rank Score
        fss_condensed ........................ condensed FSS value, uniform weight
        fss_condensed_weighted (default) ..... condensed FSS value, higher weight smaller windows and higher precipitation""")
    parser.add_argument('--save_full_fss', nargs='?', default=True, const=True, type=str2bool,
        help = 'include the full FSS arrays (score, numerator, denominator) in the NetCDF score file')
    parser.add_argument('--legacy_output', nargs='?', default=False, const=True, type=str2bool,
        help = 'also write the old CSV score file, FSS pickle and with --save the data pickle (deprecated)')
    parser.add_argument('--hidden', nargs='?', default=False, const=True, type=str2bool,
        help = 'clean panels, with names hidden and numbers used instead')
    parser.add_argument('--panel_rows_columns', nargs='+', default=None, type=int,
        help = """Manually select rows and columns of the panel plot
        If rows x columns is too small, lines will be added to accomodate all panels
        if rows x columns is larger than needed, fewer lines will be filled""")
    # parser.add_argument('--fast', nargs='?', default=False, const=True, type=str2bool,
    #     help = 'faster drawing using pcolormesh')

    parser.add_argument('--d_windows', nargs='+', default=[], type=int, help='define your all window levels, overwriting the ones depending on parameter')
    parser.add_argument('--logfile', type=str, default=None, help='Name of logfile')
    parser.add_argument('--loglevel', type=str, default='info',
        help = """Logging level:
          debug, info, warning, error""")
    parser.add_argument('--rank_score_time_series', nargs='*', default=[], type=str,
        help = """Draw line plots of model performance, init on x axis, score on y axis""")
    parser.add_argument('--check_ranking', nargs='?', default=False, const=True, type=str2bool,
        help = 'Use random sampling and bootstrapping to test the robustness of the suggested ranking')
    parser.add_argument('--highlight_threshold', type=int, default=[], nargs='+',
        help = """Highlight specific precipitation contour line""")
    parser.add_argument('--time_series_panel_width', default=0.66, type=float,
        help = """Move the default width of the score time series panel, can be sued
        if config names are too long to fit onto the panel.""")
    parser.add_argument('--tile', nargs=2, default=[None, None], type=int,
        help = "select N and M for the NxM panel, needs to fit the number of plots!")
    parser.add_argument('--check_ecfs', nargs='?', default=False, const=True, type=str2bool,
        help = 'check ecfs for experiments if no files are present on scratch')
    parser.add_argument('--zoom_to_subdomain', nargs='?', default=False, const=True, type=str2bool,
        help = 'zoom in to subdomain regardless of region extent')
    parser.add_argument('--intranet_update', nargs='?', default=False, const=True, type=str2bool,
        help = 'update panels on the intranet website')
    parser.add_argument('--greens', nargs='?', default=True, const=True, type=str2bool,
        help = 'test green instead of white')
    parser.add_argument('--dpi', nargs='?', default=150, const=True, type=int,
        help = 'set DPI of output')
    parser.add_argument('--ensemble_scores', nargs='?', default=False, const=True, type=str2bool,
        help = 'calculate ensemble scores (pFSS, emFSS, dFSS, CRPS) and plots, includes --ensemble_pseudo_members')
    parser.add_argument('--ensemble_pseudo_members', nargs='?', default=False, const=True, type=str2bool,
        help = 'add ensemble mean and median of the members as pseudo-models, scored like regular models, '
               'without the expensive ensemble scores of --ensemble_scores')
    parser.add_argument('--merge_ens_init_times', nargs='?', default=False, const=True, type=str2bool,
        help = 'Treat multiple init times of the same ensemble as one ensemble')
    parser.add_argument('--colormap', type=str, default='new',
        choices=['default', 'new', 'print'],
        help = 'Precip colormap variant: default (original screen), new (L*-stretched for screen), print (print-optimised pastel)')
    parser.add_argument('--threads', type=int, default=8,
        help = 'Number of threads used for parallel processing (joblib)')
    parser.add_argument('--opera_qi_threshold', type=float, default=0.8,
        help = 'Minimum OPERA quality index (0..1) to keep a pixel; lower-QI '
               'pixels are masked as NaN. Set to 0.0 to mask only QI==0 cells.')
    parser.add_argument('--weather_regime_file', type=str, default=None,
        help = 'Daily weather regime classification (WLK) stored with the scores, default '
               '/modelle/prod/mgruppe/ZAMG/ECMWF/WLK/WLK.txt if it exists, else DATA/WLK.txt')

    args = parser.parse_args()
    init_logging(args)
    if not args.intranet_update:  # ignore these conditions if only updating intranet
        # replace the string object with a proper instance of Region
        ce = __import__(args.custom_experiment_file)
        args.custom_experiment_data = ce.experiment_configurations
        if args.region != "Dynamic":
            args.region = regions.Region(args.region, args.subdomains)
        if args.subdomains == "Custom" and args.lonlat_limits is None:
            logging.critical("""The subdomain is set to "Custom", then its limits need to be set!
                Use the command line argument:
                  --lonlat_limits LonMin LonMax LatMin LatMax

                exiting...""")
            exit(1)
        if len(args.lead) > 2 and len(args.lead) != 2*len(args.custom_experiments):
            logging.critical("""--lead must have one of the following:
               1 value 
                 maximum lead time before accumulation start period
               2 values
                 minimum and maximum lead time before accumulation start period
               2*len(--config) values
                 minimum and maximum lead time for each config

               exiting...""")
            exit(1)
        if len(args.name) > 0:
            if args.name[-1] != '_':
                args.name += '_' 
        # hidden forces clean too:
        args.clean = True if args.hidden else args.clean
        if args.duration >= 24 and args.parameter == "precip":
            logging.info("Switching from paramter 'precip' to 'precip2' due to long accumulation window")
            args.parameter = "precip2"
        for ii, entry in enumerate(args.custom_experiments):
            if entry == "claef1k-all-members":
                logging.info(f"Found cleaf1k-all-members at position {ii}, replacing...")
                args.custom_experiments[ii] = "claef1k-m16"
                for jj in range(15, 1, -1):
                    args.custom_experiments.insert(ii, f"claef1k-m{jj:02d}")
                args.custom_experiments.insert(ii, f"claef1k-control")
        # if the robust score is requested, make sure to also calculate it
        if "cwfss_robust" in args.rank_score_time_series:
            logging.info("Turning on the ranking check, because cwfss_robust time series was requested!")
            args.check_ranking = True

def get_lead_limits(args):
    lead_limits = args.lead
    if len(lead_limits) == 2:
        min_lead = lead_limits[0]
        max_lead = lead_limits[1]
    elif len(lead_limits) == 1:
        min_lead = 0
        max_lead = lead_limits[0]
    elif len(lead_limits) > 2:
        min_lead = lead_limits[::2]
        max_lead = lead_limits[1::2]
    return min_lead, max_lead


def print_some_basics(models, start_date, end_date, min_lead, max_lead):
    start_date_str = start_date.strftime("%Y-%m-%d %H UTC")
    end_date_str = end_date.strftime("%Y-%m-%d %H UTC")
    verif_window_len = int((end_date - start_date).total_seconds()/3600)
    logging.info(f"Checking precipitation for the {verif_window_len} hours from {start_date_str} to {end_date_str}.")
    if type(max_lead) == int:
        logging.info("Limiting models to lead times between {min_lead} and {max_lead} hours before {start_date_str}.")
    else:
        for mod, mil, mal in zip(models, min_lead, max_lead):
            logging.info(f"Limiting {mod} to lead times between {mil} and {mal} hours before {start_date_str}.")


def sort_data_list_by_metric(data_list, sorting):
    """Sort the simulation panels by a verification metric.

    `sorting` refers to a key present in the data_list entries (e.g. 'mae',
    'rms', 'corr', 'd90', 'fss_condensed_weighted_rect'). An optional ':desc'
    suffix reverses the order. The observation (data_list[0]) always stays
    first. Entries missing the requested key or holding a non-numeric value are
    kept at the end in their original order. The list is sorted in place.
    """
    key, _, direction = sorting.partition(':')
    reverse = direction.lower() == 'desc'
    sims = data_list[1::]
    missing = [s for s in sims if not isinstance(s.get(key), numbers.Number)]
    if missing:
        names = ", ".join(s.get('name', '?') for s in missing)
        logging.warning(f"Cannot sort by '{key}': missing/non-numeric value for {names}. "
                        "These panels are placed last.")
    sortable = [s for s in sims if isinstance(s.get(key), numbers.Number)]
    sortable.sort(key=lambda d: d[key], reverse=reverse)
    data_list[1::] = sortable + missing
    return data_list


def main():
    parse_arguments()
    if args.intranet_update:
        logging.info("Updating intranet...")
        prepare_for_web.complete_blank_html()
        prepare_for_web.send_panels_to_mgruppe()
        prepare_for_web.send_html_to_mgruppe()
        prepare_for_web.clean_old_panels()
        sys.exit(0)
    region = args.region
    min_lead, max_lead = get_lead_limits(args)
    start_date = datetime.strptime(args.start, "%Y%m%d%H")
    end_date = start_date + dt(hours=args.duration)
    print_some_basics(args.custom_experiments, start_date, end_date, min_lead, max_lead)
    # generate a list of available simulations and add data, observations and scores
    data_list = []
    if args.custom_experiments:
        io.get_sims_and_file_list(data_list, args)
    if len(data_list) == 0:
        logging.critical("No valid models found, exiting...")
        exit()
    
    data_list = read_obs(start_date, end_date, data_list, args)
    
    if args.region == "Dynamic":
        region_data = regions.regions
        region_data = regions.dynamic_region(data_list, region_data)
        # args.region = regions.Region(args.region, args.subdomains)
        args.region = regions.Region(args.region, args.subdomains, region_data=region_data) 
    if args.sorting == 'init':
        newlist = sorted(data_list[1::], key=lambda d: d['init']) 
        newlist.insert(0, data_list[0])
        data_list = newlist
    if args.ensemble_scores or args.ensemble_pseudo_members:
        ens_dict = ensembles.detect_ensembles(data_list)
        ensembles.add_ensemble_pseudo_members(data_list, ens_dict)
    df_subdomain_details = scan_obs.get_interesting_subdomains(data_list[0], args)
    thresholds = parameter_settings.get_fss_thresholds(args)
    windows = parameter_settings.get_windows(args)

    for _, dom in df_subdomain_details.iterrows():
        subdomain_name = dom['name']
        if dom['score'] or dom['draw'] or args.save:
            for sim in data_list:
                _data, _lon, _lat = args.region.resample_to_subdomain(sim["precip_data"], sim["lon"], sim["lat"], subdomain_name, fix_nans=args.fix_nans)
                sim["lon_resampled"] = _lon
                sim["lat_resampled"] = _lat
                sim["precip_data_resampled"] = _data
            # austria_mask.mask_data_list_to_austria(data_list)
            Parallel(n_jobs=args.threads,backend='threading')(delayed(scoring.calc_scores)(sim, data_list[0], args) for sim in data_list[1:])
            scoring.rank_scores(data_list)
            if args.sorting not in ('model', 'default', 'init'):
                # sort panels by a verification metric (a key in data_list
                # entries); only possible now that scores have been calculated
                sort_data_list_by_metric(data_list, args.sorting)
            if args.check_ranking:
                ranking_check.add_rank_robustness_info(data_list, args)
                ranking_check.draw_ranking_confidence_plot(data_list, start_date, end_date, subdomain_name, args)
            # scoring.total_fss_rankings(data_list, windows, thresholds)
            if args.ensemble_scores:
                ens_data = ensembles.detect_ensembles(data_list)
                ensemble_data = [ensembles.Ensemble(data_list, ens, nam, args) for nam, ens in ens_data.items()]
        else:
            logging.info("Skipping "+dom['name']+", nothing is requested.")
        if dom['score']:
            io_scores.save_scores(data_list, start_date, end_date, subdomain_name, args)
            if args.save:
                io_fields.save_fields(data_list, start_date, end_date, subdomain_name, args)
            if args.legacy_output:
                scoring.write_scores_to_csv(data_list, start_date, end_date, args, subdomain_name, windows, thresholds)
        if dom['draw']:
            if args.mask_plot_to_obs:
                # display only the scored area: blank out model pixels where the
                # observation has no data. Applied after scoring/CSV so it only
                # affects the plots, not the metrics.
                obs_nan = np.isnan(data_list[0]['precip_data_resampled'])
                for sim in data_list[1:]:
                    sim['precip_data_resampled'] = np.where(
                        obs_nan, np.nan, sim['precip_data_resampled'])
                logging.info("Masked %d obs-NaN pixels in %d model fields for plotting",
                             int(obs_nan.sum()), len(data_list) - 1)
            if args.ensemble_scores:
                logging.info("Plotting pFSS for ensembles")
                levels = parameter_settings.get_fss_thresholds(args)
                windows= parameter_settings.get_windows(args)
                ens_plotter.ens_fss_plot(ensemble_data, windows, levels, subdomain_name, args)
                ens_plotter.ens_map_panel(ensemble_data, subdomain_name, args)
                ens_plotter.ens_score_boxplot(ensemble_data, subdomain_name, args)
            plot_start = datetime.now()
            outfilename = panel_plotter.draw_panels(data_list, start_date, end_date, subdomain_name, args) #, mode=args.mode)
            plot_duration = datetime.now() - plot_start
            logging.info("Plotting "+str(len(data_list))+" panels took "+str(plot_duration))
            logging.info("File saved to: " + os.path.abspath(outfilename))
        if dom['score']:
            if args.save and args.legacy_output:
                io.save_data(data_list, subdomain_name, start_date, end_date, args)
            if args.save_full_fss and args.legacy_output:
                io.save_fss(data_list, subdomain_name, start_date, end_date, args)

def read_obs(start_date, end_date, data_list, args):
    if "precip" in args.parameter:
        if args.verif_dataset == "INCA":
            data_list = inca.read_INCA(data_list, start_date, end_date, args)
        elif args.verif_dataset == "INCAPlus":
            data_list = inca.read_INCAPlus_ANA(data_list, start_date, end_date, args)
        elif args.verif_dataset == "INCA_archive":
            data_list = inca.read_inca_netcdf_archive(data_list, start_date, end_date, args)
        elif args.verif_dataset == "INCA_Slovenia":
            data_list = inca.read_INCA_Slovenia(data_list, start_date, end_date, args)
        elif args.verif_dataset == "OPERA":
                data_list = opera.read_OPERA(data_list, start_date, end_date, args)
        elif args.verif_dataset == "ANTILOPE":
            data_list = antilope.read_ANTILOPE(data_list, start_date, end_date, args)
        elif args.verif_dataset == "ESP":
            data_list = esp.read_esp(data_list, start_date, end_date, args)
        elif args.verif_dataset == "italian_radar":
            data_list = read_italian_radar.read_italian_radar(data_list, start_date, end_date, args)
    elif args.parameter == "cma":
        # clouds are always verified against the SAF cloud mask, --verif_dataset only selects precip data sets
        args.verif_dataset = "SAF"
        data_list = read_SAF.read_SAF_obs(data_list, start_date, end_date, args)

        #data_list = io.cloud_fraction_to_cma(data_list) # new function is written in io_main to have preprocessing steps to forecast data
    elif args.parameter in parameter_settings.BRIGHTNESS_TEMPERATURE_CHANNELS:
        # brightness temperatures are always verified against the FCI observations
        args.verif_dataset = "FCI"
        data_list = read_fci.read_FCI_obs(data_list, start_date, end_date, args)
    elif args.parameter =="ct":
        data_list =read_SAF.read_CT_SAF_obs(data_list, start_date, end_date, args)





    elif args.parameter == 'lightning':
        data_list = obs.read_lightning(data_list, start_date, end_date)
    elif args.parameter == 'hail':
        data_list = obs.read_hail(data_list, start_date, end_date)
        data_list = io.scale_hail(data_list) # scale all fields to 0...4
    else:
        logging.critical("Unknown verification dataset {args.precip_verif_dataset} for parameter {args.parameter}! Exiting...")
        exit(1)            
    return data_list


if __name__ == '__main__':
    main()
