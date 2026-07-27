import numpy as np
import pandas as pd
import xarray as xr


def reconstruct_pressure_era5_ml(
    ds_ml,
    ds_sfc,
    ab_coef,
    lnsp_var="lnsp",
    pressure_name="p",
    sort_model_levels=True,
    convert_longitude=True,
    drop_expver=True,
):
    """
    Reconstruct pressure on ERA5 model levels from lnsp and A/B coefficients.

    Parameters
    ----------
    ds_ml : xarray.Dataset
        Dataset containing model levels.
    ds_sfc : xarray.Dataset
        Dataset containing lnsp.
    ab_coef : pandas.DataFrame
        DataFrame with columns 'a(pa)' and 'b', indexed by model level.
    lnsp_var : str
        Name of lnsp variable.
    pressure_name : str
        Output pressure variable name.
    sort_model_levels : bool
        Sort model levels descending (137 -> 1).
    convert_longitude : bool
        Convert longitude from [0,360] to [-180,180].
    drop_expver : bool
        Remove expver coordinate if present.

    Returns
    -------
    xarray.Dataset
        Dataset with pressure field added.
    """

    ds = ds_ml.copy()

    # Surface pressure
    sp = np.exp(ds_sfc[lnsp_var])

    # A and B coefficients
    a = xr.DataArray(
        ab_coef["a(pa)"].values,
        dims=["half_level"],
        coords={"half_level": ab_coef.index.values},
    )

    b = xr.DataArray(
        ab_coef["b"].values,
        dims=["half_level"],
        coords={"half_level": ab_coef.index.values},
    )

    # Half-level pressure
    p_half = a + b * sp

    # Full model-level pressure
    p_ml = (
        p_half.isel(half_level=slice(0, -1)).values
        + p_half.isel(half_level=slice(1, None)).values
    ) / 2

    # Create DataArray
    p_ml = xr.DataArray(
        p_ml,
        dims=("model_level", "valid_time", "latitude", "longitude"),
        coords={
            "valid_time": ds.valid_time,
            "model_level": ds.model_level.values[1:],
            "latitude": ds.latitude,
            "longitude": ds.longitude,
        },
        name=pressure_name,
    )

    # Add pressure to dataset
    ds[pressure_name] = p_ml.transpose(
        "valid_time",
        "model_level",
        "latitude",
        "longitude",
    )

    ds[pressure_name].attrs = {
        "long_name": "Pressure on model levels",
        "standard_name": "air_pressure",
        "units": "Pa",
    }

    # Keep only levels for which pressure was reconstructed
    ds = ds.sel(
        model_level=slice(
            ds.model_level.values[1],
            ds.model_level.values[-1]
        )
    )

    # Longitude: 0-360 -> -180-180
    if convert_longitude:
        ds = ds.assign_coords(
            longitude=((ds.longitude + 180) % 360) - 180
        )
        ds = ds.sortby("longitude")

    # Model levels descending (137 -> 1)
    if sort_model_levels:
        ds = ds.sortby("model_level", ascending=False)

    # Remove expver
    if drop_expver and "expver" in ds.coords:
        ds = ds.drop_vars("expver")

    return ds


ds_ml = xr.open_dataset(
    "/home/lacrio/DATA/term_cal/era5_ml/era5_ml_20190131_20190208_tuvw.nc"
)

ds_sfc = xr.open_dataset(
    "/home/lacrio/DATA/term_cal/era5_ml/era5_ml_20190131_20190208_lnsp.nc"
).squeeze()

ab_coef = pd.read_csv(
    "/home/lacrio/DATA/term_cal/table_a_b_era5.dat",
    sep="\t",
    index_col="N",
).loc[ds_ml.model_level.values]

ds_ml = reconstruct_pressure_era5_ml(
    ds_ml,
    ds_sfc,
    ab_coef
)

ds_ml.to_netcdf("/home/lacrio/DATA/term_cal/era5_ml_recon_p/era5_ml_tuvwp_20190131_20190208.nc")