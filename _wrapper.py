import numpy as np

from .pi_2for_PT import calculate_MPI_inver


def _to_kelvin(temp, units="auto"):
    """Convert temperature input to Kelvin."""
    temp = np.asarray(temp, dtype=float)

    if units == "K":
        return temp
    if units in ["C", "degC", "celsius"]:
        return temp + 273.15
    if units == "auto":
        # Most atmospheric temperatures in Kelvin are > 150.
        # Celsius SST/profile values are usually between about -100 and 60.
        if np.nanmean(temp) > 150:
            return temp
        return temp + 273.15

    raise ValueError("temperature_units must be 'auto', 'K', or 'C'.")


def compute_holland_mpi(
    sst,
    temperature,
    p_env_hpa,
    pressure_hpa,
    temperature_units="auto",
    **kwargs
):
    """
    Compute Holland (1997) MPI.

    Parameters
    ----------
    sst : float
        Sea surface temperature, in Celsius or Kelvin.
    temperature : array_like
        Environmental temperature profile, in Celsius or Kelvin.
    p_env_hpa : float
        Environmental sea-level pressure in hPa.
    pressure_hpa : array_like
        Pressure levels in hPa. Must correspond to `temperature`.
        Pressure order does not matter.
    temperature_units : {"auto", "C", "K"}, optional
        Temperature unit. If "auto", Celsius/Kelvin is inferred from values.
    """

    pressure_hpa = np.asarray(pressure_hpa, dtype=float)
    temperature_k = _to_kelvin(temperature, temperature_units)
    sst_k = float(_to_kelvin(sst, temperature_units))
    p_env_hpa = float(p_env_hpa)

    if pressure_hpa.shape != temperature_k.shape:
        raise ValueError(
            "`pressure_hpa` and `temperature` must have the same shape, "
            "because each pressure level must correspond to one temperature value."
        )

    # Sort pressure and temperature together to preserve their vertical pairing
    sort_idx = np.argsort(pressure_hpa)
    pressure_sorted = pressure_hpa[sort_idx]
    temperature_sorted = temperature_k[sort_idx]

    return calculate_MPI_inver(
        sst_k,
        temperature_sorted,
        p_env_hpa,
        pressure_sorted,
        **kwargs
    )