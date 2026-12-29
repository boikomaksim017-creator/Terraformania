"""Digitise the published thickness plates. Run from repo root with NumPy, Pillow and SciPy."""
import hashlib
from pathlib import Path
import numpy as np
from PIL import Image
from scipy import ndimage as nd
from scipy.spatial import cKDTree
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve

R = 3396.0  # km
ROOT = Path(__file__).resolve().parent


def plate(name, digest):
    path = ROOT / (name + ".jpg")
    assert hashlib.sha256(path.read_bytes()).hexdigest() == digest
    return Image.open(path)


def component(mask):
    labels, _ = nd.label(nd.binary_closing(mask, iterations=2))
    return labels == 1 + np.argmax(np.bincount(labels.ravel())[1:])


def repair(h, good, outline, size):
    good = good & outline
    nearest = nd.distance_transform_edt(~good, return_distances=False, return_indices=True)
    return nd.median_filter(h[tuple(nearest)], size=size) * outline


def north():
    # Plate e. Calibrated against the MOLA surface in c, translated by 660 px.
    image = plate("PIA12200", "1eb2daf336edc01a52082ddbe558a3b150f0e724787848a3263f6ee95e65dbfa")
    rgb = np.asarray(image, dtype=float)
    scale = rgb[459:547, 975:982].mean(axis=1)
    c = rgb[250:550, 667:969]
    outline = nd.binary_fill_holes(component((np.ptp(c, axis=2) > 40) & (c.max(2) > 65)))
    error, index = cKDTree(scale).query(c)
    h = 2000 * (1 - index / 87)
    # The pale summit saturates at the top of the printed key.
    white = c.min(2) > 218
    h[white] = 2000
    # The ochre cartographic outline was antialiased against grey. Its
    # blended hue maps to the *thickest* part of the ice colour key.
    # Mask this line and dark contours, then interpolate from valid pixels.
    edge = nd.distance_transform_edt(outline) <= 6
    clean = ((error < 60) | white) & ~(edge & (h > 1350))
    clean &= (h > 185) | (c[:, :, 2] > c[:, :, 1] * 1.7)
    z = repair(h, clean, outline, 3)
    return z, 160.72 + 660 - 667, 364.10 - 250, .23838, 1.59


def south():
    image = plate("PIA09224", "83169f5612486a80c8971f9678d59430e8d1fd371e0d7a8ecc74e800971983ba")
    cx, cy = 428., 325.
    y, x = np.indices((image.height, image.width))
    hole = np.hypot(x - cx, y - cy) < 116
    hue, sat, value = np.asarray(image.convert("HSV"), dtype=float).T.swapaxes(1, 2)
    mask = (value > 85) & (sat > 85)
    outline = component(mask | hole)
    # Read the hue ramp in Fig. 4 (Plaut et al.). Reject outlines and the
    # shaded central disc even though some colours remain visible through it.
    angle = hue * 360 / 255
    h = np.interp(np.where(angle > 340, 0, angle), [0, 60, 120, 180, 240, 300],
                  [3700, 2960, 2220, 1480, 740, 0])
    z = repair(h, mask & ~hole & (value > 158), outline, 5)
    # Dirichlet interpolation only in the polar gap. No radar constraint inside.
    stride = z.shape[1]
    ids = np.flatnonzero(hole)
    lap = diags([4, -1, -1, -1, -1], [0, -1, 1, -stride, stride],
                shape=(z.size, z.size), format="csr", dtype=float)[ids]
    z[hole] = 0
    z[hole] = spsolve(lap[:, ids], -(lap @ z.ravel()))
    return z, cx, cy, .556, 0.


def resample(survey, sign):
    z, cx, cy, scale, angle = survey
    z = nd.gaussian_filter(z, 5 * scale)
    # Uniform angular cells ordered from each pole outward. 4x4 box samples
    # with spherical area weights. The outermost row is outside both deposits.
    y, x = np.indices((84 * 4, 360 * 4))
    theta = np.deg2rad((y + .5) / 16)
    lon = np.deg2rad((x + .5) / 4 - angle)
    r = 2 * R * scale * np.tan(theta / 2)
    h = nd.map_coordinates(z, [cy + sign*r*np.cos(lon), cx + r*np.sin(lon)], order=1)
    def mean(a):
        return a.reshape(84, 4, 360, 4).mean(axis=(1, 3))
    out = mean(h * np.sin(theta)) / mean(np.sin(theta))
    out[0] = out[0].mean()
    out = np.rint(out).astype("<u2")
    area = R**2 * np.deg2rad(1) * -np.diff(np.cos(np.deg2rad(np.arange(85) / 4)))
    print("N" if sign > 0 else "S", out.max(), "m,", round((area @ out).sum()/1000), "km³")
    assert not out[-1].any()
    return out


if __name__ == "__main__":
    np.stack([resample(north(), 1), resample(south(), -1)]).tofile(ROOT.parent/"src/polar.bin")
