# HollandMPI_py

A lightweight Python implementation of the Holland (1997) tropical cyclone maximum potential intensity (MPI) framework.

This repository contains the Holland (1997) MPI implementation developed for a manuscript comparing tropical cyclone MPI frameworks. In this study, MPI is represented by minimum central pressure (MCP).

## Code attribution

This repository contains the Python implementation used for the manuscript analysis.

The Python implementation was developed by Xinhui Wang based on the Holland (1997) framework. An early MATLAB implementation of the Holland MPI calculation, provided by Neil J. Holbrook, informed the development of this Python version.

If using this repository, please cite the archived Zenodo version and the associated manuscript.

## Installation

Clone the repository:

```bash
git clone https://github.com/Taleofpigs/HollandMPI_py.git
cd HollandMPI_py
pip install -e .
```

Then import in Python:

```python
import HollandMPI_py
```

## Alternative use by adding the path

If `pip install -e .` is not recognised by your Python or Jupyter environment, add the parent folder of `HollandMPI_py` manually.

For example, on NCI/Gadi, if the repository is located at:

```text
/g/data/ng72/xw6141/PhD/HollandMPI_py
```

then use:

```python
import sys
sys.path.insert(0, "/g/data/ng72/xw6141/PhD")

import HollandMPI_py
```

For another computer, replace the path with the folder that contains `HollandMPI_py`:

```python
import sys
sys.path.insert(0, "/path/to/parent/folder")

import HollandMPI_py
```

## Example scripts

This repository includes two ways to use the Holland MPI code.

The wrapper function provides a simpler interface:

```python
from HollandMPI_py import compute_holland_mpi
```

The example script `MPI_Holland_using_pyfile_example.py` shows the direct-function workflow used in the paper analysis. It does not use the wrapper function. Instead, it imports the functions used in the analysis directly from `tcphHPI_functions_inver.py` and `pi_2for_PT.py`:

```python
import time
from pathlib import Path
import sys

t0 = time.time()

# Change this path to the parent folder containing HollandMPI_py
sys.path.insert(0, "/g/data/ng72/xw6141/PhD")

import HollandMPI_py
from HollandMPI_py.tcphHPI_functions_inver import *
from HollandMPI_py.pi_2for_PT import *
```

Please update all file paths in the example script to match your own directory structure before running it.

## Notes

Be careful that input data units and pressure-level order are consistent. Temperature and pressure profiles must correspond to each other.

The wrapper function is provided for easier use, while the paper analysis was run using the direct-function workflow shown in the example script.

## Citation

If you use this code, please cite the archived Zenodo release:

```text
Wang, X. (2026). HollandMPI_py: Python implementation of the Holland (1997) MPI framework. Zenodo. [Zenodo DOI]
```

Please also cite the original Holland (1997) study.

## Acknowledgments

I thank Neil J. Holbrook for providing an early MATLAB implementation of the Holland MPI calculation, which informed the development of this Python package.

## Reference

Holland, G.J., 1997. The maximum potential intensity of tropical cyclones. Journal of the atmospheric sciences, 54(21), pp.2519-2541.

## License

This project is released under the license specified in the `LICENSE` file.
