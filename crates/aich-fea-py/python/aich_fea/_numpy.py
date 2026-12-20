"""Load NumPy only for adapters that need it.
Preserve errors from broken NumPy installations.
"""
try:
    import numpy as np
except ModuleNotFoundError as error:
    if error.name != "numpy":
        raise
    raise ImportError("This adapter requires NumPy. Install with pip install 'aich-fea[numpy]'.") from error
