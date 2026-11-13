# define custom experiments using a set of variables which allow
# Panelification to contruct paths to files and read precipitation
# fields for the selected experiments. This is meant for models
# not stored in DCMDB and can theoretically also be used on othe
# machines.
from grib_handles import grib_handles_arome, grib_handles_ifs, grib_handles_fci

import logging
logger = logging.getLogger(__name__)


# entries can be dict with entries for specific parameters or str/float with entries valid for
# all parameters. Dict entry 'else' can be used as fallback, i.e. define specific file for
# one parameter and another path for all other parameters.
experiment_configurations = {
    "arome": {
        "web_form_entry"   : True,
        "init_interval"    : 3,
        "output_interval"  : 1,
        "max_leadtime"     : 60, 
        "accumulated"      : {'gusts': False,
                              'hail': False,
                              'cma': False,
                              'else': True},
        "path_template"    : {'precip': ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/arome_%H+%LLLL.grb",
                                         "/mnt/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/arome_%H+%LLLL.grb"],
                              'else': "/arome_arch/aladin/ARCHIVE/AROMEaut/%Y%m%d/%H/AROMEaut+%LLLL.grb"},
        "unit_factor"      : {'sunshine': 1./3600.,
                              'hail': 1000.,
                              'else': 1.},
        "color"            : 'blue',
        "grib_handles"     : {'precip': [{"indicatorOfParameter": 197}, {"indicatorOfParameter": 198}, {"indicatorOfParameter": 199}],
                              'cma'   : [{"indicatorOfParameter": 171}]},
        "lagged_ensemble"  : True
        },
    "gehma": {
        "web_form_entry"   : True,
        "init_interval"    : 3,
        "output_interval"  : 3,
        "max_leadtime"     : 72, 
        "accumulated"      : False,
        #path_template"    : ["/scratch/anamod/aiwp/Production/gsa_tl_multidataset_v2_TL_stageD_3h_sg_core_longer_RO10/pred_sg_core_2026-04-07T00.nc",
        "path_template"    : ["/scratch/anamod/aiwp/Production/gsa_tl_multidataset_v2_TL_stageD_3h_sg_core_longer_RO10/pred_sg_core_%Y-%m-%dT%H.nc",
                              "/mapp_arch3/pgfaeller/AIWP/metno_boris/case-studies_det/md-gated-ARA-Bernd_%Y-%m-%dT%H.nc",
                              "/ment_arch2/pscheff/DEV_PAN/panelification/MODEL/pred_sg_core_%Y-%m-%dT%H.nc"],
        "unit_factor"      : 1.,
        "color"            : 'purple',
        "netcdf_variable"  : "precipitation_amount",
        "use_datetime_for_netcdf" : True,
        "netcdf_onefile" : True
        },
    "aromeruc": {
        "web_form_entry"   : True,
        "base_experiment"  : "arome",
        "init_interval"    : 1,
        "output_interval"  : 1,
        "max_leadtime"     : 12, 
        "accumulated"      : True,
        "path_template"    : {'cma' : ["/data/cloud_arch_trial/CLOUD_ARCH/%Y%m%d/aromeruc_%H+%LLLL.00.grb"],
                              'else': "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/aromeruc_%H+%LLLL.00.grb"},
        "grib_handles"     : {'precip': None,
                              'cma'   : [{"indicatorOfParameter": 171}]},
        "color"            : "navy"
        },
    "deode500": {
        "base_experiment"  : "arome",
        "init_interval"    : 24,
        "output_interval"  : 1,
        "max_leadtime"     : 48, 
        "accumulated"      : True,
        "path_template"    : ["/ment_arch2/pscheff/WEB_PAN/panelification/MODEL/DEODE/%Y/%m/%d/GRIBPFDEOD+%LLLLh00m00s.grb",
                              "/ment_arch2/pscheff/de_rr/%Y%m%d/%H/de500+%LL.grb2"],
        "color"            : "darkmagenta"
        },
    "inca-opt-grib": {
        "init_interval"    : 6,
        "output_interval"  : 1,
        "max_leadtime"     : 48,
        "accumulated"      : True, # technically not, but does not matter
        "unit_factor"      : 1.,
        # "path_template"    : "/incaplus_arch1/iplus/out/INCA_15m/2024/09/13/INCA_15m_RR_FC_202409130000.grb2"
        "path_template"    : "/mapp_arch3/jhadzi/DATA_FOR_VERIFICATION/INCA_15m/%Y/%m/%d/INCA_15m_RR_FC_%Y%m%d%H00.grb2",
        "color"            : "red"
    },
    "inca-opt": {
        "web_form_entry"   : True,
        "init_interval"    : 1,
        "output_interval"  : 1,
        "max_leadtime"     : 48,
        "accumulated"      : False, # technically not, but does not matter
        "unit_factor"      : 1.,
        # "path_template"    : "/incaplus_arch1/iplus/out/INCA_15m/2024/09/13/INCA_15m_RR_FC_202409130000.grb2"
        # "path_template"    : ["/incaplus_arch1/iplus/out/INCAPlus_1h/inca/%Y/%m/%d/INCAPlus_1h_RR_15m_FC_%Y%m%d%H00.nc",
        #                       "/incaplus_arch1/iplus/out/INCAPlus_15m/inca/%Y/%m/%d/INCAPlus_15m_RR_FC_%Y%m%d%H00.nc"],
        # new INCA path       /perm/anamod/iplus/output/incaplus_arch1/INCAPlus_1h/inca/2026/08/31/INCAPlus_1h_RR_FC_202608311200.nc

        "path_template"    : "/perm/anamod/iplus/output/incaplus_arch1/INCAPlus_1h/inca/%Y/%m/%d/INCAPlus_1h_RR_FC_%Y%m%d%H00.nc",
        "netcdf_variable"  : "RR",
        "netcdf_one_file"  : "True",
        "color"            : "firebrick"
    },
    "inca-not-lagged": {
        "web_form_entry"   : True,
        "init_interval"    : 3,
        "output_interval"  : 1,
        "max_leadtime"     : 48,
        "accumulated"      : False, # technically not, but does not matter
        "unit_factor"      : 1.,
        # "path_template"    : "/incaplus_arch1/iplus/out/INCA_15m/2024/09/13/INCA_15m_RR_FC_202409130000.grb2"
        # "path_template"    : ["/incaplus_arch1/iplus/out/INCAPlus_1h/inca/%Y/%m/%d/INCAPlus_1h_RR_15m_FC_%Y%m%d%H00.nc",
        #                       "/incaplus_arch1/iplus/out/INCAPlus_15m/inca/%Y/%m/%d/INCAPlus_15m_RR_FC_%Y%m%d%H00.nc"],
        # new INCA path       /perm/anamod/iplus/output/incaplus_arch1/INCAPlus_1h/inca/2026/08/31/INCAPlus_1h_RR_FC_202608311200.nc

        "path_template"    : "/perm/anamod/iplus/output/incaplus_arch1/INCAPlus_1h_notimelagged/inca/%Y/%m/%d/INCAPlus_1h_RR_FC_%Y%m%d%H00.nc",
        "netcdf_variable"  : "RR",
        "netcdf_one_file"  : "True",
        "color"            : "tomato"
    },
    "samos": {
        "web_form_entry"   : True,
        "init_interval"    : 3,
        "output_interval"  : 1,
        "max_leadtime"     : 96,
        "accumulated"      : False,
        "unit_factor"      : 1,
        "path_template"    : "/samos_arch/FCruc/prec/%Y/%m/%d/FC_samosRUC_prec_%Y%m%d%H_lt%LLLh.PERS.RUC.CLAEF.AROME.DET.ENS.GFS.ICON.MU.grd",
        "color"            : "teal"
        },
    "samos-RegAust": {
        "web_form_entry"   : True,
        "init_interval"    : 3,
        "output_interval"  : 1,
        "max_leadtime"     : 96,
        "accumulated"      : False,
        "unit_factor"      : 1,
        # "path_template"  : "/samos_arch/FC/prec/2026/05/26/FC_prec_2026052606_lt084h.PERS.CLAEF.DET.ENS.GFS.ICON.MU.grd",
        "path_template"    : "/samos_arch/FC/prec/%Y/%m/%d/FC_prec_%Y%m%d%H_lt%LLLh.PERS.CLAEF.DET.ENS.GFS.ICON.MU.grd",
        "color"            : "darkslategray"
        },
    "aromeesuite": {
        "web_form_entry"   : True,
        "base_experiment"  : "arome",
        "path_template"    : "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/aromeesuite_%H+%LLLL.grb"
        },
    "ecmwf": {
        "web_form_entry"   : True,
        "init_interval"    : 6,
        "output_interval"  : 1, # 3 for some lead times, but panelification can sort that out
        "max_leadtime"     : 120,
        "path_template"    : ["/ment_arch2/pscheff/event_archive/ECMWF/ecmwf_%Y%m%d_%H+%LLLL.grb",
                              # "/ment_arch2/pscheff/WEB_PAN/panelification/MODEL/ecmwf/ecmwf_precip_%Y%m%d_%H+%LLLL.grb"],
                              "/mnt/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/ecmwf_%H+%LLLL.grb",
                              "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/ecmwf_%H+%LLLL.grb"],
        "grib_handles"     : {'precip': [{'shortName': 'tp'}]},
        "accumulated"      : True,
        "unit_factor"      : 1000.,
        "color"            : "black",
        "lagged_ensemble"  : True
    },
    "ifs": {
        "init_interval"    : 6,
        "output_interval"  : 1, # 3 for some lead times, but panelification can sort that out
        "max_leadtime"     : 120,
        "path_template"    : ["/ment_arch2/pscheff/event_archive/ECMWF/ecmwf_%Y%m%d_%H+%LLLL.grb",
                              # "/ment_arch2/pscheff/WEB_PAN/panelification/MODEL/ecmwf/ecmwf_precip_%Y%m%d_%H+%LLLL.grb"],
                              "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/ecmwf_%H+%LLLL.grb"],
        "accumulated"      : True,
        "unit_factor"      : 1000.,
        "color"            : "black"
    },
    "ifs-dt": {
        "init_interval"    : 6,
        "output_interval"  : 1, # 3 for some lead times, but panelification can sort that out
        "max_leadtime"     : 120,
        "path_template"    : "/ment_arch2/pscheff/de_rr/%Y%m%d/%H/dt+%LL.grb2",
        "accumulated"      : True,
        "unit_factor"      : 1000.,
        "color"            : "black"
    },
    "gfs": {
        "web_form_entry"   : True,
        "init_interval"    : 6,
        "output_interval"  : 3, # 6 for some lead times, but panelification can sort that out
        "max_leadtime"     : 192,
        # "url_template"     : "https://data.rda.ucar.edu/d084001/%Y/%Y%m%d/gfs.0p25.%Y%m%d%H.f%LLL.grib2",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/gfs_%H+%LLLL.grb2",
                              "/ment_arch2/pscheff/event_archive/GFS/%Y/%m/%d/%H/GFS+%LLLL_rr.grb2",
                              "/ment_arch2/pscheff/event_archive/GFS/%Y/%m/%d/%H/GFS+%LLLL.grb2"],
        "accumulated"      : True,
        "unit_factor"      : 1.,
        "color"            : "gray"
    },
    "icon_global_long": {
        "init_interval"    : 6,
        "output_interval"  : 1, # 6 for some lead times, but panelification can sort that out
        "max_leadtime"     : 120,
        # "url_template"     : "https://data.rda.ucar.edu/d084001/%Y/%Y%m%d/gfs.0p25.%Y%m%d%H.f%LLL.grib2",
        "path_template"    : "/ment_arch2/pscheff/event_archive/ICON/%Y/%m/%d/%H/ICON+%LLLL_rr.grb",
        # "path_template"    : "../MODEL/gfs/%Y/%m/%d/gfs.0p25.%Y%m%d%H.f%LLL.grib2",
        "accumulated"      : True,
        "unit_factor"      : 1.,
        "color"            : "darkgoldenrod"
    },
    "graphcast": {
        "init_interval"    : 24,
        "output_interval"  : 6, # 3 for some lead times, but panelification can sort that out
        "max_leadtime"     : 120,
        "path_template"    : "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/dmgc_%H+%LLLL.grb",
        "accumulated"      : True,
        "unit_factor"      : 1000.,
        "color"            : "purple"
    },
    "aifs": {
        "web_form_entry"   : True,
        "init_interval"    : 6,
        "output_interval"  : 3, # 3 for some lead times, but panelification can sort that out
        "max_leadtime"     : 120,
        "path_template"    : "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/aifs_%H+%LLLL.grb",
        "grib_handles"     : {'precip': [{'shortName': 'tp', 'forecastTime': 0}]},
        "accumulated"      : True,
        "unit_factor"      : 1.,
        "color"            : "fuchsia"
    },
    "claef-control": {
        "web_form_entry"   : True,
        "init_interval"    : 12,
        "base_experiment"  : "arome",
        # "path_template"    : "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef-control_%H+%LLLL.grb",
        "path_template"    : {'hail': "/ment_arch2/pscheff/WEB_PAN/panelification/MODEL/CLAEF_CONTROL/%Y%m%d%H/CLAEF_00_%Y%m%d%H+%LL.grb",
                              'else': "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef-control_%H+%LLLL.grb"},
        "grib_handles"     : {'precip': [{"shortName": "tp"}]},
        "color"            : "skyblue"
    },
    "claef-mean": {
        "web_form_entry"   : True,
        "base_experiment"  : "claef-control",
        "path_template"    : "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef-mean_%H+%LLLL.grb",
        "grib_handles"     : {'precip': [{"shortName": "tp"}]},
    },
    "claef-median": {
        "web_form_entry"   : True,
        "base_experiment"  : "claef-control",
        "path_template"    : "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef-median_%H+%LLLL.grb",
        "grib_handles"     : {'precip': [{"shortName": "tp"}]},
    },
    "icon": {
        "web_form_entry"   : True,
        "max_leadtime"     : 120,
        "base_experiment"  : "arome",
        "path_template"    : "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/icon_%H+%LLLL.grb",
        "color"            : "darkgoldenrod"
    },
    "icond2": {
        "web_form_entry"   : True,
        "base_experiment"  : "arome",
        "init_interval"    : 3,
        "path_template"    : {'cma' : ["/data/cloud_arch_trial/CLOUD_ARCH/%Y%m%d/icond2_%H+%LLLL.grb"],
                              'else': ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/icond2_%H+%LLLL.grb",
                                       "/mnt/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/icond2_%H+%LLLL.grb"]},
        "unit_factor"      : {'cma': 0.01, # cloud cover in %
                              'else': 1.},
        "grib_handles"     : {'precip': [{'shortName': 'tp', 'forecastTime': 0}],
                              'cma'   : [{'discipline': 0, 'parameterCategory': 6, 'parameterNumber': 1}]},
        "color"            : "orange",
    "lagged_ensemble"  : True
    },
    "icon1e": {
        "web_form_entry"   : True,
        "base_experiment"  : "arome",
        "init_interval"    : 3,
        "path_template"    : {'cma' : ["/data/cloud_arch_trial/CLOUD_ARCH/%Y%m%d/icon1e_%H+%LLLL.grb2"],
                              'else': ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/icon1e_%H+%LLLL.grb2",
                                       "/ment_arch2/pscheff/arch_precip_test/%Y%m%d/icon1e_%H+%LLLL.grb2"]}, # archive testing path
        "unit_factor"      : {'cma': 0.01, # cloud cover in %
                              'else': 1.},
        "grib_handles"     : {'precip': [{'parameterNumber': 52}],
                              'cma'   : [{'discipline': 0, 'parameterCategory': 6, 'parameterNumber': 1}]},
        "accumulated"      : False,
        "color"            : "khaki"
    },
    "icon-eu": {
        "web_form_entry"   : True,
        "base_experiment"  : "arome",
        "path_template"    : "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/icon-eu_%H+%LLLL.grb",
        "grib_handles"     : {'precip': [{'shortName': 'tp', 'forecastTime': 0}]},
        "color"            : "darkorange"
    },
    "arpege": {
        "web_form_entry"   : True,
        "max_leadtime"     : 120,
        "base_experiment"  : "arome",
        "path_template"    : "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/arpege_%H+%LLLL.grb",
        "color"            : "darkgreen"
    },
    "cosmo1e": {
        "web_form_entry"   : True,
        "init_interval"    : 3,
        "output_interval"  : 1, 
        "max_leadtime"     : 33,
        "accumulated"      : False,
        "unit_factor"      : 1.,
        "color"            : "brown",
        "path_template"    : "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/cosmo1e_%H+%LLLL.grb2",
    },
    "claef1k-control": {
        "web_form_entry"   : True,
        "output_interval"  : 1,
        "init_interval"    : 3,
        "unit_factor"      : {'cma': 0.01, # cloud cover in %
                              'else': 1.},
        "max_leadtime"     : 60,
        "accumulated"      : True,
        "base_experiment"  : "arome",
        "path_template"    : {
            "cma":  ["/data/cloud_arch_trial/CLOUD_ARCH/%Y%m%d/claef_1k_%H+%LLLL.grb2"],
            "else": ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_%H+%LLLL.grb",
                     "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_00_%H+%LLLL.grb2",
                     "/mnt/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_00_%H+%LLLL.grb2",
                     "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_%H+%LLLL.grb2"]},
        "grib_handles"     : {'precip': None,
                              'cma': [{'discipline':0, "parameterCategory": 6, 'parameterNumber': 1}]},
        "ensemble"         : "claef1k",
        "color"            : "dodgerblue"
    },
    "claef1k-esuite": {
        "web_form_entry"   : True,
        "base_experiment"  : "claef1k-control",
        "path_template"    : ["/ment_arch2/pscheff/arch_precip_test/%Y%m%d/claef_1k_esuite_%H+%LLLL.grb2",
                              "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_esuite_%H+%LLLL.grb2"],
        "color"            : "royalblue"
    },
    "arome-emu-1k": {
        "web_form_entry"   : True,
        "base_experiment"  : "claef1k-control",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/arome-emu-1k_%H+%LLLL.grb"],
        "color"            : "slateblue"
    },
    "claef1k-backup": {
        "web_form_entry"   : True,
        "init_interval"    : 3,
        "base_experiment"  : "claef1k-control",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_backup_%H+%LLLL.grb2"],
        "color"            : "royalblue"
    },
    "claef1k-slhd-slhdepsh": {
        "web_form_entry"   : True,
        "init_interval"    : 24,
        "base_experiment"  : "claef1k-control",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_slhd_%H+%LLLL:00.grb2"],
        "color"            : "crimson"
    },
    "claef1k-slhd-fhnolqm": {
        "web_form_entry"   : True,
        "init_interval"    : 24,
        "base_experiment"  : "claef1k-control",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_slhd_fhnoqlm_%H+%LLLL:00.grb2"],
        "color"            : "mediumvioletred"
    },
    "claef1k-slhd-fallhydro": {
        "web_form_entry"   : True,
        "init_interval"    : 24,
        "base_experiment"  : "claef1k-control",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_slhd_nofhqlm_%H+%LLLL:00.grb2"],
        "color"            : "hotpink"
    },
    "claef_1k_slhd_nolqm": {
        "web_form_entry"   : True,
        "init_interval"    : 24,
        "base_experiment"  : "claef1k-control",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_slhd_%H+%LLLL:00.grb2"],
        "color"            : "crimson"
    },
    "claef_1k_slhd_nolqm_slhdd": {
        "web_form_entry"   : True,
        "init_interval"    : 24,
        "base_experiment"  : "claef1k-control",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_slhd_fhnoqlm_%H+%LLLL:00.grb2"],
        "color"            : "mediumvioletred"
    },
    "claef_1k_preop_lshdd": {
        "web_form_entry"   : True,
        "init_interval"    : 24,
        "base_experiment"  : "claef1k-control",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_slhd_nofhqlm_%H+%LLLL:00.grb2"],
        "color"            : "hotpink"
    },
    "claef-1k-slhd-tstep30": {
        "web_form_entry"   : True,
        "init_interval"    : 24,
        "base_experiment"  : "claef1k-control",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_slhd_tstep30_%H+%LLLL:00.grb2"],
        "color"            : "crimson"
    },
    "claef-1k-slhd-kappa-75-A0": {
        "web_form_entry"   : True,
        "init_interval"    : 24,
        "base_experiment"  : "claef1k-control",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_slhd_kappa_75_A0_%H+%LLLL:00.grb2"],
        "color"            : "mediumvioletred"
    },
    "claef-1k-slhd-kappa-90-A0": {
        "web_form_entry"   : True,
        "init_interval"    : 24,
        "base_experiment"  : "claef1k-control",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_slhd_kappa_90_A0_%H+%LLLL:00.grb2"],
        "color"            : "hotpink"
    },
    "claef1k-mean": {
        "web_form_entry"   : True,
        "base_experiment"  : "claef1k-control",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef1k-mean_%H+%LLLL.grb",
                              "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_mean_%H+%LLLL.grb2"],
    },
    "claef1k-median": {
        "web_form_entry"   : True,
        "base_experiment"  : "claef1k-control",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef1k-median_%H+%LLLL.grb",
                              "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_median_%H+%LLLL.grb2"],
    },
    "claef1k-all-members": {
        "web_form_entry"   : True,
        "dummy_val"        : "all claef members, this is replaced in main.py"
    },
    "claef1k-m01": {
        "base_experiment"  : "claef1k-control",
        "init_interval"    : 6,
        "ensemble"         : "claef1k",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_01_%H+%LLLL.grb",
                              "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_01_%H+%LLLL.grb2",
                              "/ment_arch2/aneduncheran/%Y%m%d_%H/MEM_01/CLAEF01+%LLLL.grb"]
    },
    "claef1k-m02": {
        "base_experiment"  : "claef1k-control",
        "init_interval"    : 6,
        "ensemble"         : "claef1k",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_02_%H+%LLLL.grb",
                              "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_02_%H+%LLLL.grb2",
                              "/mnt/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_02_%H+%LLLL.grb2",
                              "/ment_arch2/aneduncheran/%Y%m%d_%H/MEM_02/CLAEF02+%LLLL.grb"]
    },
    "claef1k-m03": {
        "base_experiment"  : "claef1k-control",
        "init_interval"    : 6,
        "ensemble"         : "claef1k",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_03_%H+%LLLL.grb",
                              "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_03_%H+%LLLL.grb2",
                              "/mnt/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_03_%H+%LLLL.grb2",
                              "/ment_arch2/aneduncheran/%Y%m%d_%H/MEM_03/CLAEF03+%LLLL.grb"]
    },
    "claef1k-m04": {
        "base_experiment"  : "claef1k-control",
        "init_interval"    : 6,
        "ensemble"         : "claef1k",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_04_%H+%LLLL.grb",
                              "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_04_%H+%LLLL.grb2",
                              "/mnt/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_04_%H+%LLLL.grb2",
                              "/ment_arch2/aneduncheran/%Y%m%d_%H/MEM_04/CLAEF04+%LLLL.grb"]
    },
    "claef1k-m05": {
        "base_experiment"  : "claef1k-control",
        "init_interval"    : 6,
        "ensemble"         : "claef1k",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_05_%H+%LLLL.grb",
                              "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_05_%H+%LLLL.grb2",
                              "/mnt/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_05_%H+%LLLL.grb2",
                              "/ment_arch2/aneduncheran/%Y%m%d_%H/MEM_05/CLAEF05+%LLLL.grb"]
    },
    "claef1k-m06": {
        "base_experiment"  : "claef1k-control",
        "init_interval"    : 6,
        "ensemble"         : "claef1k",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_06_%H+%LLLL.grb",
                              "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_06_%H+%LLLL.grb2",
                              "/mnt/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_06_%H+%LLLL.grb2",
                              "/ment_arch2/aneduncheran/%Y%m%d_%H/MEM_06/CLAEF06+%LLLL.grb"]
    },
    "claef1k-m07": {
        "base_experiment"  : "claef1k-control",
        "init_interval"    : 6,
        "ensemble"         : "claef1k",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_07_%H+%LLLL.grb",
                              "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_07_%H+%LLLL.grb2",
                              "/mnt/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_07_%H+%LLLL.grb2",
                              "/ment_arch2/aneduncheran/%Y%m%d_%H/MEM_07/CLAEF07+%LLLL.grb"]
    },
    "claef1k-m08": {
        "base_experiment"  : "claef1k-control",
        "init_interval"    : 6,
        "ensemble"         : "claef1k",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_08_%H+%LLLL.grb",
                              "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_08_%H+%LLLL.grb2",
                              "/mnt/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_08_%H+%LLLL.grb2",
                              "/ment_arch2/aneduncheran/%Y%m%d_%H/MEM_08/CLAEF08+%LLLL.grb"]
    },
    "claef1k-m09": {
        "base_experiment"  : "claef1k-control",
        "init_interval"    : 6,
        "ensemble"         : "claef1k",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_09_%H+%LLLL.grb",
                              "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_09_%H+%LLLL.grb2",
                              "/mnt/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_09_%H+%LLLL.grb2",
                              "/ment_arch2/aneduncheran/%Y%m%d_%H/MEM_09/CLAEF09+%LLLL.grb"]
    },
    "claef1k-m10": {
        "base_experiment"  : "claef1k-control",
        "init_interval"    : 6,
        "ensemble"         : "claef1k",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_10_%H+%LLLL.grb",
                              "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_10_%H+%LLLL.grb2",
                              "/mnt/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_10_%H+%LLLL.grb2",
                              "/ment_arch2/aneduncheran/%Y%m%d_%H/MEM_10/CLAEF10+%LLLL.grb"]
    },
    "claef1k-m11": {
        "base_experiment"  : "claef1k-control",
        "init_interval"    : 6,
        "ensemble"         : "claef1k",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_11_%H+%LLLL.grb",
                              "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_11_%H+%LLLL.grb2",
                              "/mnt/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_11_%H+%LLLL.grb2",
                              "/ment_arch2/aneduncheran/%Y%m%d_%H/MEM_11/CLAEF11+%LLLL.grb"]
    },
    "claef1k-m12": {
        "base_experiment"  : "claef1k-control",
        "init_interval"    : 6,
        "ensemble"         : "claef1k",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_12_%H+%LLLL.grb",
                              "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_12_%H+%LLLL.grb2",
                              "/mnt/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_12_%H+%LLLL.grb2",
                              "/ment_arch2/aneduncheran/%Y%m%d_%H/MEM_12/CLAEF12+%LLLL.grb"]
    },
    "claef1k-m13": {
        "base_experiment"  : "claef1k-control",
        "init_interval"    : 6,
        "ensemble"         : "claef1k",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_13_%H+%LLLL.grb",
                              "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_13_%H+%LLLL.grb2",
                              "/mnt/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_13_%H+%LLLL.grb2",
                              "/ment_arch2/aneduncheran/%Y%m%d_%H/MEM_13/CLAEF13+%LLLL.grb"]
    },
    "claef1k-m14": {
        "base_experiment"  : "claef1k-control",
        "init_interval"    : 6,
        "ensemble"         : "claef1k",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_14_%H+%LLLL.grb",
                              "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_14_%H+%LLLL.grb2",
                              "/mnt/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_14_%H+%LLLL.grb2",
                              "/ment_arch2/aneduncheran/%Y%m%d_%H/MEM_14/CLAEF14+%LLLL.grb"]
    },
    "claef1k-m15": {
        "base_experiment"  : "claef1k-control",
        "init_interval"    : 6,
        "ensemble"         : "claef1k",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_15_%H+%LLLL.grb",
                              "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_15_%H+%LLLL.grb2",
                              "/mnt/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_15_%H+%LLLL.grb2",
                              "/ment_arch2/aneduncheran/%Y%m%d_%H/MEM_15/CLAEF15+%LLLL.grb"]
    },
    "claef1k-m16": {
        "init_interval"    : 6,
        "base_experiment"  : "claef1k-control",
        "ensemble"         : "claef1k",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_16_%H+%LLLL.grb",
                              "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_16_%H+%LLLL.grb2",
                              "/mnt/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_16_%H+%LLLL.grb2",
                              "/ment_arch2/aneduncheran/%Y%m%d_%H/MEM_16/CLAEF16+%LLLL.grb"]
    },
    "same-at-ref": {
        "base_experiment"  : "arome",
        "path_template"    : "/ment_arch2/pscheff/SAMEAT/REF/%Y%m%d%H/AROMEaut+%LLLL.00.grb",
    },
    "same-at-exp": {
        "base_experiment"  : "arome",
        "path_template"    : "/ment_arch2/pscheff/SAMEAT/EXP/%Y%m%d%H/AROMEaut+%LLLL.00.grb",
    },
    "AllSky_SEVIRI": {
        "base_experiment"  : "arome",
        "path_template"    : "/ment_arch2/aneduncheran/%Y%m%d_%H/AllSky_SEVIRI/CLAEF00+%LLLL:00.grb2",
        "color"            : "red"
    },
    "AllSky_SEVIRI_II": {
        "base_experiment"  : "arome",
        "path_template"    : "/ment_arch2/aneduncheran/ectransallskyseivri/%Y%m%d%H/CLAEF00+%LLLL:00.grb2",
        "color"            : "red"
    },
    "AllSky": {
        "base_experiment"  : "arome",
        "path_template"    : "/ment_arch2/aneduncheran/summer2026_fci_allsky00/%Y%m%d/%H/CLAEF00+%LLLL:00.grb2",
        "grib_handles"     : {"lightning": [{'discipline': 0, 'parameterCategory': 17, 'parameterNumber': 4}],
                              **grib_handles_fci},
        "color"            : "red"
    },
    "ClearSky": {
        "base_experiment"  : "arome",
        "path_template"    : "/ment_arch2/aneduncheran/summer2026_fci_clrsky00/%Y%m%d/%H/CLAEF00+%LLLL:00.grb2",
        "grib_handles"     : {"lightning": [{'discipline': 0, 'parameterCategory': 17, 'parameterNumber': 4}],
                              **grib_handles_fci},
        "color"            : "red"
    },
    "claef1k-enVar": {
        "web_form_entry"   : True,
        "base_experiment"  : "claef1k-control",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_01_%H+%LLLL.grb2",
                              "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_01_%H+%LLLL:00.grb2",
                              "/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_envar_%H+%LLLL.grb2",
                              "/ment_arch2/pscheff/arch_precip_test/%Y%m%d/claef_1k_envar_%H+%LLLL:00.grb2"],
        "color"            : "steelblue"
    },
    "alpha-fci-allsky": {
        "base_experiment"  : "claef1k-control",
        "init_interval"    : 6,
        "unit_factor"      : {'cma': 0.01, # cloud cover in %
                              'else': 1.},
        "path_template"    : "/ment_arch2/aneduncheran/alpha_summer2026_fci_allsky00/%Y%m%d/%H/CLAEF00+%LLLL:00.grb2",
        "grib_handles"     : {'precip': [{'discipline': 0, 'parameterCategory': 1, 'parameterNumber': 52}],
                              'cma': [{'discipline': 0, 'parameterCategory': 6, 'parameterNumber': 1}],
                              **grib_handles_fci},
        "color"            : "firebrick"
    },
    "alpha-fci-clrsky": {
        "base_experiment"  : "claef1k-control",
        "init_interval"    : 6,
        "unit_factor"      : {'cma': 0.01, # cloud cover in %
                              'else': 1.},
        "path_template"    : "/ment_arch2/aneduncheran/alpha_summer2026_fci_clrsky00/%Y%m%d/%H/CLAEF00+%LLLL:00.grb2",
        "grib_handles"     : {'precip': [{'discipline': 0, 'parameterCategory': 1, 'parameterNumber': 52}],
                              'cma': [{'discipline': 0, 'parameterCategory': 6, 'parameterNumber': 1}],
                              **grib_handles_fci},
        "color"            : "seagreen"
    },
    "claef1k-enVar_old17": {
        "base_experiment"  : "claef1k-control",
        "path_template"    : ["/ment_arch3/aladin/PRECIP_ARCH/%Y%m%d/claef_1k_17_%H+%LLLL.grb",
                              "/ment_arch2/aneduncheran/%Y%m%d_%H/MEM_17/CLAEF17+%LLLL.grb"]
    },
    "dt_45": {
        "base_experiment"  : "claef1k-control",
        "path_template"    : "/ment_arch2/pscheff/WEB_PAN/panelification/MODEL/ADDGRIB_45/%Y%m%d/%H/CLAEF00+%LLLL:00.grb2",
        "color"            : "mediumvioletred"
    },
    "dt_45_comad": {
        "base_experiment"  : "claef1k-control",
        "path_template"    : "/ment_arch2/pscheff/WEB_PAN/panelification/MODEL/ADDGRIB_45_COMAD/%Y%m%d/%H/CLAEF00+%LLLL:00.grb2",
        "color"            : "hotpink"
    },
    "Multi-domain_(det)": {
        "base_experiment"  : "claif",
        "path_template"    : "/mapp_arch3/pgfaeller/AIWP/metno_boris/case-studies_det/md-gated-ARA-Bernd_%Y-%m-%dT%H.nc",
        "color"            : 'purple',
        "netcdf_variable"  : "precipitation_amount",
        "use_datetime_for_netcdf" : True,
        "netcdf_onefile" : True
    },
    "Multi-domain_(ens-mean)": {
        "base_experiment"  : "claif",
        "path_template"    : "/mapp_arch3/pgfaeller/AIWP/metno_boris/case-studies_ensmean/md-gated-ARA-Bernd_%Y-%m-%dT%H.nc",
        "color"            : 'mediumvioletred',
        "netcdf_variable"  : "precipitation_amount",
        "use_datetime_for_netcdf" : True,
        "netcdf_onefile" : True
    },
    "ARA-single-domain_(det)": {
        "base_experiment"  : "claif",
        "path_template"    : "/mapp_arch3/pgfaeller/AIWP/sg_core_bernd/pred_sg_core_%Y-%m-%dT%H.nc",
        "color"            : 'orchid',
        "use_datetime_for_netcdf" : True,
        "netcdf_variable"  : "precipitation_amount",
        "netcdf_onefile" : True
    },
    "sg_core_sf": {
        "base_experiment"  : "claif",
        "path_template"    : "/mapp_arch3/pgfaeller/AIWP/sg_core_sf/pred_sg_core_%Y-%m-%dT%H.nc",
        "color"            : 'lightpink',
        "netcdf_variable"  : "precipitation_amount",
        "use_datetime_for_netcdf" : True,
        "netcdf_onefile" : True
    },
}


