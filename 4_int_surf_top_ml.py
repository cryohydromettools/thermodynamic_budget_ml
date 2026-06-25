# %%

import numpy as np
import xarray as xr


# %%
#!/usr/bin/env python3

def integrate_ml(
    X,
    p,
    lev_bottom=None,
    lev_top=None,
    g=9.80665,
):

    # -------------------------------------------------
    # Optional vertical selection
    # -------------------------------------------------
    if lev_bottom is not None and lev_top is not None:

        levels = X.model_level.values

        if levels[0] > levels[-1]:
            mask = (levels <= lev_bottom) & (levels >= lev_top)
        else:
            mask = (levels >= lev_top) & (levels <= lev_bottom)

        selected = levels[mask]

        if selected.size == 0:
            raise ValueError("Empty model_level selection")

        X = X.sel(model_level=selected)
        p = p.sel(model_level=selected)

    # -------------------------------------------------
    # Compute dp FIRST (interface space)
    # -------------------------------------------------
    dp = -p.diff("model_level")

    # -------------------------------------------------
    # Build X on SAME interface space
    # (this is the key fix)
    # -------------------------------------------------
    X_i = 0.5 * (X.isel(model_level=slice(0, -1)) +
                 X.isel(model_level=slice(1, None)))

    # -------------------------------------------------
    # Integration
    # -------------------------------------------------
    integral = (X_i * dp).sum("model_level") / g

    return integral.values

# %%
# ======================================================
# USER SETTINGS
# ======================================================

budget_file = "/home/lacrio/DATA/term_cal/budget_ml/budget_era5_ml_20210208_20210212.nc"

pressure_file = "/home/lacrio/DATA/term_cal/era5_ml_recon_p/era5_ml_tuvwp_20210208_20210212.nc"


# Full available layer
#LEV_BOTTOM = None
#LEV_TOP = None

# Example:
LEV_BOTTOM = 137
LEV_TOP    = 121


# ======================================================
# READ DATA
# ======================================================

ds_budget = xr.open_dataset(budget_file)

ds_ml = xr.open_dataset(pressure_file)

p = ds_ml["p"]

# %%
# ======================================================
# COORDINATES
# ======================================================

coords = {
    "valid_time": ds_ml["valid_time"].values,
    "latitude": ds_ml["latitude"].values,
    "longitude": ds_ml["longitude"].values,
}

# ======================================================
# INTEGRATIONS
# ======================================================

data_vars = {}

for var in ["dT_dt", "t_adv_h", "t_adv_v", "Q"]:

    print(f"Integrating {var}")

    data = integrate_ml(
        ds_budget[var],
        p,
        lev_bottom=LEV_BOTTOM,
        lev_top=LEV_TOP,
    )

    data_vars[var] = (
        ("valid_time", "latitude", "longitude"),
        data,
    )

# ======================================================
# CREATE CLEAN DATASET
# ======================================================

ds_out = xr.Dataset(
    data_vars=data_vars,
    coords=coords,
)

# %%
# ======================================================
# SAVE
# ======================================================

output_file = "/home/lacrio/DATA/term_cal/budget_ml/budget_era5_ml_20210208_20210212_integrated.nc"

print(f"Saving: {output_file}")

ds_out.to_netcdf(output_file)

print("Done.")