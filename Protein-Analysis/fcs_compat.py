"""Let older fcsparser releases open big-endian FCS files under NumPy 2.

fcsparser before 0.2.8 calls ndarray.newbyteorder(), which NumPy 2 removed.
0.2.8 is fixed but declares numpy<2, so an installer that settles on NumPy 2
(Python 3.13 and newer) picks an older fcsparser that cannot read our files.
Import this module before parsing. It changes nothing under NumPy 1.
"""
import fcsparser.api
import numpy as np


class _ByteOrderArray(np.ndarray):
    def newbyteorder(self, new_order="S"):
        return self.view(np.ndarray).view(self.dtype.newbyteorder(new_order))


if not hasattr(np.ndarray, "newbyteorder"):
    _fromfile = fcsparser.api.fromfile

    def _fromfile_with_newbyteorder(*args, **kwargs):
        return _fromfile(*args, **kwargs).view(_ByteOrderArray)

    fcsparser.api.fromfile = _fromfile_with_newbyteorder
