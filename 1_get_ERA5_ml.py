#!/usr/bin/env python3

import cdsapi
from datetime import datetime
import os

# =====================================================
# USER INPUT
# =====================================================

date_start = "2021-02-08"
date_end   = "2021-02-12"

area = [-70, -78, -45, -52]
save_dir = "/home/lacrio/DATA/term_cal/era5_ml"

# =====================================================
# CREATE DIRECTORY
# =====================================================

os.makedirs(save_dir, exist_ok=True)

# =====================================================
# OUTPUT NAME
# =====================================================

start_str = datetime.strptime(date_start,"%Y-%m-%d").strftime("%Y%m%d")
end_str   = datetime.strptime(date_end,"%Y-%m-%d").strftime("%Y%m%d")

outfile = os.path.join(
    save_dir,
    f"era5_ml_{start_str}_{end_str}_tuvw.nc"
)

outfile1 = os.path.join(
    save_dir,
    f"era5_ml_{start_str}_{end_str}_lnsp.nc"
)

# =====================================================
# CDS API
# =====================================================

c = cdsapi.Client()

# =====================================================
# ERA5 MODEL LEVELS
# =====================================================

c.retrieve(
    "reanalysis-era5-complete",
    {
        "class": "ea",
        "date": f"{date_start}/to/{date_end}",
        "expver": "1",

        "levtype": "ml",

        "levelist": "120/121/122/123/124/125/126/127/128/129/130/131/132/133/134/135/136/137",

        "param": "130/131/132/135",

        "stream": "oper",

        "time": "00/to/23/by/3",

        "type": "an",

        "area": area,

        "grid": "0.5/0.5",

        "format": "netcdf"
    },
    outfile
)

print(f"Saved: {outfile}")

c.retrieve('reanalysis-era5-complete', { # Requests follow MARS syntax
                                         # Keywords 'expver' and 'class' can be dropped. They are obsolete
                                         # since their values are imposed by 'reanalysis-era5-complete'
    "date": f"{date_start}/to/{date_end}",
    "levelist": "1",                     # 1 is top level, 137 the lowest model level in ERA5. Use '/' to separate values.
    "levtype" : "ml",
    "param"   : "152",                   # Full information at https://apps.ecmwf.int/codes/grib/param-db/
                                         # The native representation for temperature is spherical harmonics
    "stream"  : "oper",                  # Denotes ERA5. Ensemble members are selected by 'enda'
    "time"    : "00/to/23/by/3",         # You can drop :00:00 and use MARS short-hand notation, instead of '00/06/12/18'
    "type"    : "an",
    "area"    : area,          # North, West, South, East. Default: global
    "grid"    : "0.5/0.5",               # Latitude/longitude. Default: spherical harmonics or reduced Gaussian grid
    "format"  : "netcdf",                # Output needs to be regular lat-lon, so only works in combination with 'grid'!
},     outfile1)            # Output file. Adapt as you wish.

print(f"Saved: {outfile1}")