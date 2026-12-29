"""Reproduce the 4 samples/degree atlas from PDS4 MOLA MEG032 (numpy)."""
from pathlib import Path
import sys
import numpy as np

def build(source, target):
    raster = np.memmap(source, mode="r", dtype=">i2", shape=(5760, 11520))
    # Average 8 x 8 measured grid cells into each new cell, north to south.
    tiles = raster.reshape(720, 8, 1440, 8)
    height = np.rint(tiles.mean(axis=(1, 3))).astype("<i2")
    height.tofile(target)

if __name__ == "__main__":
    build(sys.argv[1], Path(__file__).with_name("mola.bin"))
