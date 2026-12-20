# leafgen-py: an unofficial Python port of LeafGen's QSM direct method.
# LeafGen: Mönkkönen, Van den Broeck, Ali-Löytty, Calders and Raumonen (2025),
# https://github.com/InverseTampere/leafgen (GPL-3.0-or-later).
# This port is also GPL-3.0-or-later; see LICENSE and NOTICE.

"""Unofficial Python port of LeafGen's QSM direct foliage method."""

from .direct import generate_foliage_qsm_direct
from .io import export_leaves_obj, leaves_to_arrays
from .leaves import LeafModelTriangle
from .qsm import QSMBCylindrical

__version__ = "0.1.0.dev0"
PORTED_FROM = {
    "repository": "https://github.com/InverseTampere/leafgen",
    "release": "v1.0.0",
    "commit": "186efb82efe69fef190fa14625f0110ee4d857ba",
}

__all__ = ["generate_foliage_qsm_direct", "QSMBCylindrical", "LeafModelTriangle",
           "export_leaves_obj", "leaves_to_arrays", "PORTED_FROM", "__version__"]
