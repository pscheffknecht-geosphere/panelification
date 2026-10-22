# GRIB Handle for precipitation
grib_handles_arome = [
    {
        "indicatorOfParameter": 197,
        "indicatorOfTypeOfLevel": 1,
        "level": 0
    },
    {
        "indicatorOfParameter": 198,
        "indicatorOfTypeOfLevel": 1,
        "level": 0
    },
    {
        "indicatorOfParameter": 199,
        "indicatorOfTypeOfLevel": 1,
        "level": 0
    }
]

grib_handles_ifs = [{
        "shortName": "tp"
}]

# GRIB Handles for the simulated FCI brightness temperatures in K, the level selects the channel
grib_handles_fci = {
    "wv063": [{"discipline": 0, "parameterCategory": 61, "parameterNumber": 71, "level": 222}],
    "wv073": [{"discipline": 0, "parameterCategory": 61, "parameterNumber": 71, "level": 333}],
    "ir105": [{"discipline": 0, "parameterCategory": 61, "parameterNumber": 71, "level": 666}]
}

