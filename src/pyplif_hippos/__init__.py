"""PyPLIF-HIPPOS direct interaction fingerprinting tools.

Keep package initialization free of chemistry-backend imports. In particular,
importing an RDKit direct-IFP module must not import the legacy Open Babel
workflow as a side effect.
"""

import os
import sys

# Existing command-line modules use package-local absolute imports.
sys.path.append(os.path.dirname(os.path.realpath(__file__)))

from ._version import get_versions
from .initialize.parse_conf import ParseConfig
from . import similarity
from .SIMILARITY_FORMULA import sim_dict

versions = get_versions()
__version__ = versions["version"]
__git_revision__ = versions["full-revisionid"]
del get_versions, versions
