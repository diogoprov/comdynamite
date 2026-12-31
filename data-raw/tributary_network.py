# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy", "scipy", "rasterio", "pyproj", "openpyxl"]
# ///
"""River network of the paired tributaries of Milesi & Melo (2026), from the files of the authors.

Input: a folder with coordenadasQGIS.csv and coordenadas.xlsx (the 18 sites) and
Tributarios-v2.kmz (the official drainage lines of two municipalities), both sent by A. S. Melo on
2026-12-31. Output, in a second folder: nodes.csv (each point of the channels, the next one
downstream, SIRGAS 2000 / UTM 22S, EPSG:31982) and sites.csv (the sites on the network and the
streams that receive them). The direction of the flow comes from a priority flood on the
Copernicus DEM GLO-30, read from its public bucket. None of these files goes to the repository.

    uv run data-raw/tributary_network.py <input folder> <output folder>
"""
import csv
import heapq
import re
import sys
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import openpyxl
import rasterio
from pyproj import Transformer
from rasterio.windows import from_bounds
from scipy.ndimage import minimum_filter
from scipy.sparse import coo_array
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

# ==== Settings ====
source, out = Path(sys.argv[1]), Path(sys.argv[2])
SNAP = 1.0           # metres: vertices closer than this are the same point
STEP = 50.0          # metres: longest distance between neighbouring points
SMALL = 8            # largest magnitude (number of springs) of a stream that can be a site
NEAR = 60.0          # metres: how far from the coordinates such a stream may be
BOX = (-50.80, -28.95, -49.65, -28.20)               # west, south, east, north; WGS 84
DEM = ("/vsicurl/https://copernicus-dem-30m.s3.amazonaws.com/Copernicus_DSM_COG_10_S29_00_W0{0}"
       "_00_DEM/Copernicus_DSM_COG_10_S29_00_W0{0}_00_DEM.tif")           # EPSG:4326
# Two sites whose geographic coordinates disagree with the UTM ones of coordenadas.xlsx, and are
# farther from any stream (386 and 91 m, against 39 and 17 m); the first is also in the wrong
# basin, and the UTM agrees with the map of the paper
FIX = ("Lajeadinho1", "Manuel1")
utm = Transformer.from_crs(4674, 31982, always_xy=True)

# ==== Lines of the drainage ====
t = zipfile.ZipFile(source / "Tributarios-v2.kmz").read("doc.kml").decode("utf8")
t = re.sub(r"<(/?)(?!kml:)[A-Za-z0-9]+:", r"<\1", t)            # prefixes that are not declared
t = re.sub(r"\s(?!xmlns)[A-Za-z0-9]+:([A-Za-z]+)=", r" \1=", t)
K = "{http://www.opengis.net/kml/2.2}"
lines = []
for folder in ET.fromstring(t.encode()).iter(K + "Document"):
    if not (folder.findtext(K + "name") or "").startswith("Trecho_drenagem"):
        continue
    for g in folder.iter(K + "LineString"):
        ll = np.array([[float(v) for v in p.split(",")[:2]]
                       for p in g.findtext(K + "coordinates").split()])
        lines.append(np.column_stack(utm.transform(ll[:, 0], ll[:, 1])))
print(len(lines), "lines")
xy, a, b = [], [], []
for p in lines:
    for i in range(len(p)):
        if i:
            n = int(np.ceil(np.hypot(*(p[i] - p[i - 1])) / STEP))
            for f in range(1, n):
                xy.append(p[i - 1] + (p[i] - p[i - 1]) * f / n)
                a.append(len(xy) - 2), b.append(len(xy) - 1)
            xy.append(p[i])
            a.append(len(xy) - 2), b.append(len(xy) - 1)
        else:
            xy.append(p[i])
xy = np.array(xy)
# points in common between lines
pairs = cKDTree(xy).query_pairs(SNAP, output_type="ndarray")
_, lab = connected_components(coo_array((np.ones(len(pairs)), pairs.T), shape=(len(xy),) * 2),
                              directed=False)
n = lab.max() + 1
xy = np.column_stack([np.bincount(lab, xy[:, k]) for k in (0, 1)]) / np.bincount(lab)[:, None]
a, b = lab[a], lab[b]
keep = a != b
e = np.unique(np.sort(np.column_stack([a[keep], b[keep]]), axis=1), axis=0)
w = np.hypot(*(xy[e[:, 0]] - xy[e[:, 1]]).T)
adj = [[] for _ in range(n)]
for (i, j), d in zip(e.tolist(), w.tolist()):
    adj[i].append((j, d)), adj[j].append((i, d))
_, comp = connected_components(coo_array((w, e.T), shape=(n, n)), directed=False)
size = np.bincount(comp)
print(n, "points,", len(size), "separate pieces; the largest have", np.sort(size)[::-1][:6])

# ==== Elevation: the lowest cell nearby, because the channel lies in it ====
lon, lat = utm.transform(xy[:, 0], xy[:, 1], direction="INVERSE")
z = np.full(n, np.nan)
out.mkdir(exist_ok=True)
for tile, west in (("51", -51.0), ("50", -50.0)):
    cache = out / f"dem_{tile}.tif"
    if not cache.exists():
        with rasterio.open(DEM.format(tile)) as r:
            win = from_bounds(max(BOX[0], west), BOX[1], min(BOX[2], west + 1), BOX[3],
                              r.transform).round_offsets().round_lengths()
            meta = dict(driver="GTiff", dtype=r.dtypes[0], count=1, crs=r.crs, width=win.width,
                        height=win.height, transform=r.window_transform(win), compress="deflate")
            with rasterio.open(cache, "w", **meta) as f:
                f.write(r.read(1, window=win), 1)
    with rasterio.open(cache) as r:
        assert r.crs.to_epsg() == 4326
        grid, tr = minimum_filter(r.read(1), 3), r.transform
    k = (lon >= west) & (lon < west + 1)
    col = np.clip(((lon[k] - tr.c) / tr.a).astype(int), 0, grid.shape[1] - 1)
    row = np.clip(((lat[k] - tr.f) / tr.e).astype(int), 0, grid.shape[0] - 1)
    z[k] = grid[row, col]
assert np.isfinite(z).all()

# ==== Direction of the flow: priority flood from the lowest point of each piece ====
order = np.lexsort((z, comp))
roots = order[np.r_[True, np.diff(comp[order]) > 0]]
down = np.full(n, -1)
dist = np.full(n, np.nan)
heap = [(z[i] // 5, 0.0, int(i), -1) for i in roots]         # classes of 5 m; then the shortest
heapq.heapify(heap)
seen = []
while heap:
    spill, d, i, j = heapq.heappop(heap)
    if not np.isnan(dist[i]):
        continue
    down[i], dist[i] = j, d
    seen.append(i)
    for k, s in adj[i]:
        if np.isnan(dist[k]):
            heapq.heappush(heap, (max(spill, z[k] // 5), d + s, k, i))
kids = np.bincount(down[down >= 0], minlength=n)
magnitude = (kids == 0).astype(int)
for i in sorted(seen, key=lambda i: -dist[i]):
    if down[i] >= 0:
        magnitude[down[i]] += magnitude[i]

# ==== Sites, and the stream that receives each one ====
# A site is on the nearest small stream. Where the only channel nearby is a large river, the
# tributary is not in the base: the site becomes a spring that flows straight into that river.
# The receiving stream starts at the first confluence with a branch at least half as large.
sites = list(csv.DictReader(open(source / "coordenadasQGIS.csv", encoding="utf-8-sig")))
sheet = openpyxl.load_workbook(source / "coordenadas.xlsx", data_only=True).worksheets[0]
number = re.compile(r"\d+(\.\d+)?$")
fixed = [(float(u), float(v)) for _, u, v in sheet.iter_rows(max_col=3, values_only=True)
         if number.match(str(u).strip()) and number.match(str(v).strip())]      # in the same order
assert len(fixed) == len(sites)
tree = cKDTree(xy)
rows, added = [], []
for i, s in enumerate(sites):
    p = utm.transform(float(s["Longitude"]), float(s["Latitude"]))
    p = fixed[i] if s["Local"] in FIX else p
    snap, k = tree.query(p)
    close = [j for j in tree.query_ball_point(p, NEAR) if magnitude[j] <= SMALL]
    if close:
        k = min(close, key=lambda j: np.hypot(*(xy[j] - p)))
        snap = np.hypot(*(xy[k] - p))
    elif magnitude[k] > SMALL:
        added.append((k, p, max(snap, 1.0)))
        rows.append([f"{'HT' if i % 2 == 0 else 'MT'}{i // 2 + 1}", s["Local"], 0, n + len(added) - 1,
                     round(float(s["Longitude"]), 6), round(float(s["Latitude"]), 6), 1,
                     round(float(z[k])), k, round(snap), magnitude[k],
                     round((dist[k] + snap) / 1000, 1), comp[k]])
        continue
    g, q = magnitude[k], int(k)
    while down[q] >= 0:
        own, q = magnitude[q], int(down[q])
        if magnitude[q] - own >= own / 2 and kids[q] > 1:
            break
    rows.append([f"{'HT' if i % 2 == 0 else 'MT'}{i // 2 + 1}", s["Local"], round(snap, 1), k,
                 round(lon[k], 6), round(lat[k], 6), g, round(float(z[k])), q,
                 round(dist[k] - dist[q]), magnitude[q], round(dist[k] / 1000, 1), comp[k]])
with open(out / "sites.csv", "w", newline="") as f:
    csv.writer(f).writerows([["site", "name", "snap_m", "node", "lon", "lat", "magnitude", "z",
                              "receiver", "receiver_m", "receiver_magnitude", "outlet_km",
                              "piece"]] + rows)
for r in rows:
    print(*r)

for k, p, d in added:
    xy = np.vstack([xy, p])
    x, y = utm.transform(*p, direction="INVERSE")
    lon, lat = np.append(lon, x), np.append(lat, y)
    down, dist = np.append(down, k), np.append(dist, dist[k] + d)
    magnitude, z, comp = np.append(magnitude, 1), np.append(z, z[k]), np.append(comp, comp[k])

# only the pieces with sites, as far as 16 km from one, and all that lies downstream
own = np.array([r[3] for r in rows])
near = cKDTree(xy[own]).query(xy)[0]
use = (near < 16000) & np.isin(comp, comp[own])
for i in np.flatnonzero(use):
    while down[i] >= 0 and not use[down[i]]:
        i = down[i]
        use[i] = True
with open(out / "nodes.csv", "w", newline="") as f:
    o = csv.writer(f)
    o.writerow(["node", "down", "lon", "lat", "utm_e", "utm_n", "to_outlet_m", "length_m",
                "magnitude", "z"])
    for i in np.flatnonzero(use):
        o.writerow([i, down[i] if down[i] >= 0 else "", round(lon[i], 6), round(lat[i], 6),
                    round(xy[i, 0], 1), round(xy[i, 1], 1), round(dist[i], 1),
                    round(dist[i] - dist[down[i]], 1) if down[i] >= 0 else 0, magnitude[i],
                    round(float(z[i]), 1)])
print(use.sum(), "points written")
