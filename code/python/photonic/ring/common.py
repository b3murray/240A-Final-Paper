"""Shared settings for the ring / interface / OAM study. Imports the solver from the
parent folder (python/photonic/)."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
PARENT = os.environ.get("PHC_DIR", os.path.dirname(HERE))
sys.path.insert(0, PARENT)
from phc import *          # noqa
from crystals import *     # noqa
from ringtools import *    # noqa
RES = 16                   # px per lattice constant for everything in ring/
OUT = os.environ.get("RING_OUT", os.path.join(HERE, "out"))
os.makedirs(os.path.join(OUT, "figs"), exist_ok=True); os.makedirs(os.path.join(OUT, "data"), exist_ok=True)
