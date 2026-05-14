"""
HollandMPI

A lightweight implementation of the Holland (1997) tropical cyclone
maximum potential intensity framework.
"""

__author__ = "Xinhui Wang"
__version__ = "0.1.0"

from .pi_2for_PT import calculate_MPI_inver
from ._wrapper import compute_holland_mpi

__all__ = [
    "calculate_MPI_inver",
    "compute_holland_mpi",
]