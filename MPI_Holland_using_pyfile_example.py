## here we didn't use _wrapper.py, directly function using in pyfile "pi_2for_PT.py"
## be careful about the input data units and vertical pressure level order
import time
t0 = time.time()
import sys
sys.path.append('/g/data/ng72/xw6141/PhD') ## change all the dirs in this pyfile to your own dirs
import HollandMPI_py
from HollandMPI_py.tcphHPI_functions import *
from HollandMPI_py.pi_2for_PT import *

from pathlib import Path

import argparse
import os, xarray as xr, xesmf as xe
import xarray as xr, numpy as np, xesmf as xe

# Parse command-line arguments
def parser_args():
    p = argparse.ArgumentParser(description="Process MPI calculations")
    # p.add_argument("--yr", type=int, help="start_year", required=True)
    p.add_argument("--basin", type=str, required=True)  
    p.add_argument("--year-start", type=int)
    p.add_argument("--year-end", type=int)
    return p.parse_args()

def sel_year_range(ds, y0, y1, time_name="time"):
    # safer than sel(time=str(year)) for monthly data
    return ds.sel({time_name: slice(f"{y0}-01-01", f"{y1}-12-31")})


dir_input = '/g/data/ng72/xw6141/PhD/year1/data_raw/ERA5_allvars_MDR_1980_2023'
out_root  = Path("/g/data/ng72/xw6141/PhD/year1/data_processed/new_holland_etc")  # adjust if you want

args = parser_args()
basin = args.basin
y0, y1 = args.year_start, args.year_end
print(f"Processing basin={basin}, years {y0}–{y1}")

def open_var(folder: Path, varname, basin:str):
    ds = xr.open_dataset(f'{dir_input}/{varname}_1980_2023_{basin}.nc')
    return ds
def _maybe_time_slice(ds, y0, y1):
    if y0 is None or y1 is None:
        return ds
    if "time" in ds.coords:
        return ds.sel(time=slice(str(y0), str(y1)))
    return ds
def to_celsius_if_K(da):
    u = str(da.attrs.get("units", "")).lower()
    # Heuristic fallback if units missing
    if u in ("k", "kelvin") or (u == "" and float(da.max().load()) > 200):
        out = da - 273.15
        out.attrs["units"] = "degC"
        return out
    return da
def to_hpa_if_Pa(da):
    u = str(da.attrs.get("units", "")).lower()
    if u in ("pa", "pascal", "pascals") or (u == "" and float(da.max().load()) > 5000):
        out = da / 100.0
        out.attrs["units"] = "hPa"
        return out
    return da

def prep_plev(ds, lev_name="level", pmin=50, pmax=1000,order = "ascending"):
    """
    Ensure pressure coordinate:
      - in hPa
      - sorted ascending or descending
      - sliced between [pmin, pmax]

    Parameters
    ----------
    ds : xr.Dataset or xr.DataArray
    lev_name : str
        Name of pressure coordinate
    pmin, pmax : float
        Pressure bounds in hPa
    order : {"ascending", "descending"}
        Pressure ordering
        ascending  : low → high (50 → 1000)
        descending : high → low (1000 → 50)
    """
    if lev_name not in ds.coords:
        raise ValueError(f"Pressure coord '{lev_name}' not found in {list(ds.coords)}")

    lev = ds[lev_name]

    # --- Convert Pa → hPa if needed ---
    if float(lev.max()) > 2000:
        ds = ds.assign_coords({lev_name: lev / 100.0})
        ds[lev_name].attrs["units"] = "hPa"
    # --- Sort ---
    if order == "ascending":
        ds = ds.sortby(lev_name, ascending=True)
        ds = ds.sel({lev_name: slice(pmin, pmax)})
    elif order == "descending":
        ds = ds.sortby(lev_name, ascending=False)
        ds = ds.sel({lev_name: slice(pmax, pmin)})
    else:
        raise ValueError("order must be 'ascending' or 'descending'")

    return ds

# open + slice once (chunk)
SST_nc = sel_year_range(xr.open_dataset(f"{dir_input}/sst_1980_2023_{basin}.nc"), y0, y1)
MSL_nc = sel_year_range(xr.open_dataset(f"{dir_input}/msl_1980_2023_{basin}.nc"), y0, y1)
T_nc   = sel_year_range(xr.open_dataset(f"{dir_input}/t_1980_2023_{basin}.nc"),   y0, y1)
Q_nc   = sel_year_range(xr.open_dataset(f"{dir_input}/q_1980_2023_{basin}.nc"),   y0, y1)


p_dim = 'level'
input_holland=xr.Dataset({
    'sst': SST_nc.sst,
    't': prep_plev(T_nc.t,order='ascending'),
    'msl': to_hpa_if_Pa(MSL_nc.msl),

    })

Hollland_ = xr.apply_ufunc(calculate_MPI_inver, 
                      input_holland['sst'],input_holland['t'], input_holland['msl'], input_holland[p_dim],
                     input_core_dims=[
                         [],
                         [p_dim],
                         [],
                         [p_dim]],       
                      output_core_dims=[
                          [],[],[],[]],
                      vectorize=True,
                           output_dtypes=[float, np.int32, float, float]
)

MPI, IFL,P0,PT = Hollland_

hmpi = xr.Dataset(dict(PMIN = MPI, IFL = IFL , P0 = P0,PT=PT),
                 coords = input_holland.coords)

hmpi_dir    = out_root / "hmpi";     hmpi_dir.mkdir(parents=True, exist_ok=True)

save_holland_dir = out_root / "HMPI"
save_holland_dir.mkdir(parents=True, exist_ok=True)

hmpi.to_netcdf(save_holland_dir / f"{basin}_{y0}_{y1}.nc")

t1 = time.time()
dt = t1 - t0
print(f"Total runtime: {dt:.1f} s ({dt/60:.2f} min, {dt/3600:.2f} hr)")