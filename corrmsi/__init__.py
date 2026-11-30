"""corrMSI - spatial statistics for DESI-MSI with histology ROIs, cells and genes.

Modules
-------
desi_spatial_helpers   spatial algorithms: ROI/cell/gene mapping, weights, Moran's I, correlations
run_desi_from_config   pipeline: one YAML in, CSV outputs out
publication_utils      safeguards: tissue masks, permutations, seeds, provenance
biological_summary     donor/animal-level treatment contrasts
run_corrmsi            launcher used by corrmsi.bat (check / processing / stats_report / tests)

The modules import each other by plain module name (``from publication_utils import ...``)
so they also run as stand-alone scripts and from notebooks. Importing the package puts
this folder on ``sys.path`` so the same imports resolve under ``python -m corrmsi``.
"""
import os as _os
import sys as _sys

__version__ = "2026.11.24"

_HERE = _os.path.dirname(_os.path.abspath(__file__))
if _HERE not in _sys.path:
    _sys.path.insert(0, _HERE)
