from importlib.metadata import version as _version

import cantera as ct
from .gases import *
from .reactors import *
from .configurations import *

# this makes cantera available directly through pt namespace
# (dubious...)
from cantera import *



#################################
# Add the mechanisms directory to Cantera's search path
# so we don't have to copy mechanism files everywhere
from importlib.resources import files as _files
ct.add_directory(str(_files('pantera').joinpath('mechanisms')))

# Mechanisms converted with pt.import_chemkin() load by name in every session
from .mechanism_tools import list_mechanisms, import_chemkin, subset_mechanism, USER_MECHANISM_DIR
from . import graphs
from . import rates
if USER_MECHANISM_DIR.is_dir():
    ct.add_directory(str(USER_MECHANISM_DIR))


#################################
# Monkey patch Cantera 

from .cantera_monkey_patches import *

__version__ = _version('pantera')
