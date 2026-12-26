"""Compare the urban area of each decomposition with a high-resolution basemap.

The basemap and the models are cut into segments (SLIC) and the segments are
grouped with k-means. See README.md in this folder for the inputs.

    python segmentation_validation.py --mbtiles basemap.mbtiles --gtiff maps --sensors RS2: TSX:_corrected
"""
import argparse
import io
import os
import sqlite3

import numpy as np
import rasterio
from rasterio.windows import Window
from PIL import Image
from scipy.ndimage import uniform_filter, distance_transform_edt
from skimage.segmentation import slic
from sklearn.cluster import KMeans
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.patches import Patch

MODELS = ('FRE3', 'Y4O', 'BF4', 'i6SD', 'Hybrid')
CELL = 10.0    # grid cell in metres


def read_basemap(path, zoom):
    """Put the tiles of one zoom level together. Returns RGB, lat, lon and bounds."""
    db = sqlite3.connect(path)
    meta = dict(db.execute('select name, value from metadata').fetchall())
    rows = db.execute('select tile_column, tile_row, tile_data from tiles '
                      'where zoom_level=?', (zoom,)).fetchall()
    db.close()
    if not rows:
        raise SystemExit('no tiles at zoom %d in %s' % (zoom, path))

    # MBTiles counts the rows from the south
    xs = [r[0] for r in rows]
    ys = [2**zoom - 1 - r[1] for r in rows]
    x0, y0 = min(xs), min(ys)
    img = np.zeros(((max(ys) - y0 + 1) * 256, (max(xs) - x0 + 1) * 256, 3), np.uint8)
    for x, y, row in zip(xs, ys, rows):
        r, c = (y - y0) * 256, (x - x0) * 256
        img[r:r + 256, c:c + 256] = np.array(Image.open(io.BytesIO(row[2])).convert('RGB'))

    # pixel centres, from web mercator to degrees
    n = 2**zoom * 256
    px = x0 * 256 + np.arange(img.shape[1]) + 0.5
    py = y0 * 256 + np.arange(img.shape[0]) + 0.5
    lon = px / n * 360 - 180
    lat = np.degrees(np.arctan(np.sinh(np.pi * (1 - 2 * py / n))))
    bounds = [float(v) for v in meta['bounds'].split(',')]
    return img, lat, lon, bounds


class Grid:
    """10 m latitude/longitude grid over the basemap."""

    def __init__(self, bounds, lat0=None):
        self.west, self.south, self.east, self.north = bounds
        if lat0 is None:
            lat0 = (self.south + self.north) / 2
        self.lat0 = np.radians(lat0)
        m = 111200.0    # metres in one degree
        self.dlat = CELL / m
        self.dlon = CELL / (m * np.cos(self.lat0))
        self.nx = int((self.east - self.west) / self.dlon)
        self.ny = int((self.north - self.south) / self.dlat)

    def average(self, lat, lon, values):
        """Mean of the values in each cell, and how many there were."""
        row = np.floor((self.north - lat) / self.dlat).astype(np.int64)
        col = np.floor((lon - self.west) / self.dlon).astype(np.int64)
        in_r = (row >= 0) & (row < self.ny)
        in_c = (col >= 0) & (col < self.nx)
        v = values[np.ix_(in_r, in_c)]
        cell = row[in_r][:, None] * self.nx + col[in_c][None, :]
        ok = np.isfinite(v)
        size = self.ny * self.nx
        total = np.bincount(cell[ok], weights=v[ok], minlength=size)
        count = np.bincount(cell[ok], minlength=size)
        mean = total / np.maximum(count, 1)
        return mean.reshape(self.ny, self.nx), count.reshape(self.ny, self.nx)


def fill_empty(mean, count):
    """Fill cells without data from the nearest cell."""
    if (count > 0).all():
        return mean
    i, j = distance_transform_edt(count == 0, return_distances=False, return_indices=True)
    return mean[i, j]


def segment_means(labels, bands):
    n = labels.max() + 1
    count = np.maximum(np.bincount(labels.ravel(), minlength=n), 1)
    return np.stack([np.bincount(labels.ravel(), weights=b.ravel(), minlength=n) / count
                     for b in bands], axis=1)


def group(features, k):
    """k-means group of each segment."""
    return KMeans(k, n_init=10, random_state=0).fit(features).labels_


def group_means(features, labels, k):
    return np.array([features[labels == i].mean(axis=0) for i in range(k)])


def basemap_urban(img, lat, lon, grid, seg, pixel):
    """Urban cells of the basemap: the group of segments with the most texture."""
    rgb = img.astype(float)
    r, g, b = rgb[..., 0], rgb[..., 1], rgb[..., 2]
    green = (2 * g - r - b) / (r + g + b + 1e-6)
    bright = rgb.mean(axis=2)
    var = uniform_filter(bright**2, 5) - uniform_filter(bright, 5)**2
    texture = np.sqrt(np.maximum(var, 0))

    n = int(bright.size * pixel**2 / seg**2)
    labels = slic(rgb / 255, n_segments=n, compactness=10, start_label=0, channel_axis=-1)
    f = segment_means(labels, (green, texture, bright))
    lab = group((f - f.mean(axis=0)) / f.std(axis=0), 4)
    urban = lab == np.argmax(group_means(f, lab, 4)[:, 1])
    share, _ = grid.average(lat, lon, urban[labels].astype(float))
    return share >= 0.5


def model_shares(path, grid):
    """Pd, Pv and Ps as shares of the total power on the grid."""
    pad = 0.001
    power = {}
    with rasterio.open(path) as src:
        t = src.transform
        lat = t.f + (np.arange(src.height) + 0.5) * t.e
        lon = t.c + (np.arange(src.width) + 0.5) * t.a
        r0, r1 = np.searchsorted(-lat, (-grid.north - pad, -grid.south + pad))
        c0, c1 = np.searchsorted(lon, (grid.west - pad, grid.east + pad))
        for i, name in enumerate(src.descriptions, 1):
            band = src.read(i, window=Window(c0, r0, c1 - c0, r1 - r0)).astype(float)
            power[name.split(' ')[0]] = fill_empty(*grid.average(lat[r0:r1], lon[c0:c1], band))
    total = np.maximum(sum(power.values()), 1e-12)
    return np.dstack([power[p] / total for p in ('Pd', 'Pv', 'Ps')])


def model_urban(shares, grid, seg, k):
    """Urban cells of a model: the group of segments with the lowest Pv share."""
    n = int(grid.nx * grid.ny * CELL**2 / seg**2)
    labels = slic(shares, n_segments=n, compactness=0.3, start_label=0,
                  channel_axis=-1, convert2lab=False)
    f = segment_means(labels, np.moveaxis(shares, 2, 0))
    lab = group(f, k)
    return (lab == np.argmin(group_means(f, lab, k)[:, 1]))[labels]


def scores(urban, ref):
    tp = np.sum(urban & ref)
    fp = np.sum(urban & ~ref)
    fn = np.sum(~urban & ref)
    tn = np.sum(~urban & ~ref)
    n = ref.size
    agree = (tp + tn) / n
    chance = ((tp + fp) * (tp + fn) + (fn + tn) * (fp + tn)) / n**2
    n_ref = max(tp + fn, 1)
    return {'km2': (tp + fp) * CELL**2 / 1e6,
            'error': 100 * (fp - fn) / n_ref,
            'iou': 100 * tp / max(tp + fp + fn, 1),
            'found': 100 * tp / n_ref,
            'wrong': 100 * fp / n_ref,
            'f1': 2 * tp / max(2 * tp + fp + fn, 1),
            'kappa': (agree - chance) / (1 - chance)}


def tiles(grid):
    """Four 2 km tiles in the middle of the area, A in the north, 1 in the west."""
    t = int(2000 / CELL)
    r0, c0 = (grid.ny - 2 * t) // 2, (grid.nx - 2 * t) // 2
    for i, row in enumerate('AB'):
        for j in range(2):
            yield row + str(j + 1), np.s_[r0 + i * t:r0 + (i + 1) * t, c0 + j * t:c0 + (j + 1) * t]


def tables(sensor, maps, ref, grid):
    s = {m: scores(maps[m], ref) for m in MODELS}
    out = ['## ' + sensor, '',
           '| Model | Urban km2 | Area error | IoU | Found | Wrongly marked | F1 | kappa |',
           '|---|---|---|---|---|---|---|---|']
    for m in sorted(MODELS, key=lambda m: -s[m]['iou']):
        out.append('| ' + m + ' | %(km2).2f | %(error)+.1f%% | %(iou).1f%% | %(found).1f%% '
                   '| %(wrong).1f%% | %(f1).3f | %(kappa).3f |' % s[m])
    out += ['', 'IoU (area error) in each 2 km tile:', '',
            '| Tile | Reference urban | ' + ' | '.join(MODELS) + ' |',
            '|---|---|' + '---|' * len(MODELS)]
    for name, w in tiles(grid):
        cells = ['%(iou).0f%% (%(error)+.0f%%)' % scores(maps[m][w], ref[w]) for m in MODELS]
        out.append('| %s | %.1f%% | ' % (name, 100 * ref[w].mean()) + ' | '.join(cells) + ' |')
    return out + ['']


def figure(path, maps, ref):
    colours = {'urban in both': '#0072B2', 'missed': '#E69F00', 'wrongly marked': '#CC79A7'}
    fig, axes = plt.subplots(1, len(MODELS), figsize=(15, 3.4))
    for ax, m in zip(axes, MODELS):
        img = np.full(ref.shape + (3,), 0.93)
        for part, c in zip((maps[m] & ref, ~maps[m] & ref, maps[m] & ~ref), colours.values()):
            img[part] = to_rgb(c)
        ax.imshow(img)
        ax.set_title('%s: IoU %.0f%%' % (m, scores(maps[m], ref)['iou']))
        ax.set_xticks([])
        ax.set_yticks([])
    fig.legend(handles=[Patch(color=c, label=n) for n, c in colours.items()],
               loc='lower center', ncol=3, frameon=False)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--mbtiles', required=True, help='basemap')
    parser.add_argument('--gtiff', required=True, help='folder with SENSOR_MODEL.tif files')
    parser.add_argument('--sensors', nargs='+', default=['TSX:', 'RS2:', 'ALOS:'],
                        help='sensor:suffix, where the suffix is added to the file name')
    parser.add_argument('--out', default='results')
    parser.add_argument('--zoom', type=int, default=16)
    parser.add_argument('--seg', type=float, default=50, help='segment size in metres')
    parser.add_argument('--k', type=int, default=2, help='number of groups for the models')
    parser.add_argument('--lat', type=float,
                        help='latitude for the size of a degree (default: middle of the basemap)')
    parser.add_argument('--pixel', type=float,
                        help='basemap pixel in metres (default: from the zoom and latitude)')
    args = parser.parse_args()
    os.makedirs(args.out, exist_ok=True)

    img, lat, lon, bounds = read_basemap(args.mbtiles, args.zoom)
    grid = Grid(bounds, args.lat)
    pixel = args.pixel or 156543.03 * np.cos(grid.lat0) / 2**args.zoom
    ref = basemap_urban(img, lat, lon, grid, args.seg, pixel)
    lines = ['# Urban area against the basemap (%g m segments, k = %d)' % (args.seg, args.k), '',
             'Urban in the basemap: %.1f%% (%.2f km2)' % (100 * ref.mean(), ref.sum() * CELL**2 / 1e6), '']

    for item in args.sensors:
        sensor, _, suffix = item.partition(':')
        maps = {}
        for m in MODELS:
            tif = os.path.join(args.gtiff, '%s_%s%s.tif' % (sensor, m, suffix))
            maps[m] = model_urban(model_shares(tif, grid), grid, args.seg, args.k)
        lines += tables(sensor, maps, ref, grid)
        figure(os.path.join(args.out, sensor + '.png'), maps, ref)

    text = '\n'.join(lines)
    with open(os.path.join(args.out, 'scores.md'), 'w') as f:
        f.write(text)
    print(text)


if __name__ == '__main__':
    main()
