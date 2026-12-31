# /// script
# requires-python = ">=3.10"
# dependencies = ["scikit-image", "numpy", "scipy", "networkx", "pyproj", "rasterio"]
# ///
"""Package A, question 16: site coordinates and stream network from Figure S1 of Milesi and
Melo (2026, doi:10.1002/oik.12160). Criteria: dev/criterios-riachos-pergunta-16.md, amendment 3.

  uv run data-raw/tributary_map.py <map.png> <output folder>

map.png is the image of the figure as stored in the supplement (pdfimages -png). The
coordinates come from the tick marks (0.1 degree = 236 pixels in both axes, so one pixel is
41 m by 47 m). The lines are thinned, small gaps are closed, and each point drains along the
channel with the lowest highest point to the edge of the map where the rivers leave (priority
flood; wide lines settle the ties), with the elevations of the Copernicus DEM GLO-30 (read from its
public bucket), so that streams that touch across a divide are not a route. Writes sites.csv, nodes.csv
and overlay.png; none is versioned.
"""
import heapq
import sys
import numpy as np
import networkx as nx
import rasterio
from pyproj import Transformer
from scipy import ndimage
from scipy.spatial import cKDTree
from skimage import io, measure, morphology

png, out = sys.argv[1], sys.argv[2]
MAX_GAP = 9          # pixels: labels, arrows and breaks of the drawing hide parts of streams
DX, DY = 0.1 / 236 * 111320 * np.cos(np.radians(28.6)), 0.1 / 236 * 110800   # metres

im = io.imread(png)[:, :, :3].astype(int)
r, g, b = im[..., 0], im[..., 1], im[..., 2]
lon = lambda x: -50.3 + (x - 110) / 2360
lat = lambda y: -28.5 - (y - 222) / 2360

# Tips of the arrows: read by eye at 4x and refined to the farthest coloured pixel nearby
SEED = {  # site: (x, y) of the tip
    "HT1": (1279, 497), "HT2": (1034, 381), "HT3": (859, 698), "HT4": (1170, 395),
    "HT5": (1316, 456), "HT6": (544, 661), "HT7": (467, 519), "HT8": (799, 739),
    "HT9": (813, 620), "MT1": (989, 494), "MT2": (987, 432), "MT3": (890, 559),
    "MT4": (1147, 320), "MT5": (1284, 416), "MT6": (140, 570), "MT7": (407, 327),
    "MT8": (674, 527), "MT9": (632, 410)}
colour = np.where((g > r + 40) & (g > b + 40), 1, np.where((r > g + 50) & (r > b + 70), 2, 0))
tips = {}
for s, (x, y) in SEED.items():
    yy, xx = np.where(colour == (1 if s[0] == "H" else 2))
    d = np.hypot(xx - x, yy - y)
    k = d.argmin()
    assert d[k] < 4, (s, d[k])
    tips[s] = (x, y)

# Lines, without the frame, the north arrow and the scale ----
dark = (im.sum(2) < 384) & (im.max(2) - im.min(2) < 40)      # grey only: no arrows or labels
dark[:, :41] = dark[:, 1546:] = False
dark[:44] = dark[826:] = False
dark[525:760, 1185:1510] = False
width = ndimage.distance_transform_edt(dark) * 2
skel = morphology.skeletonize(dark)
pts = np.argwhere(skel)
idx = {tuple(p): i for i, p in enumerate(pts)}
G = nx.Graph()
G.add_nodes_from(range(len(pts)))
for (y, x), i in idx.items():
    for dy, dx in ((0, 1), (1, 0), (1, 1), (1, -1)):
        j = idx.get((y + dy, x + dx))
        if j is not None:
            G.add_edge(i, j, w=float(np.hypot(dy * DY, dx * DX)))

# Close the gaps: join each piece to another by its shortest distance, nearest first ----
comp = np.empty(len(pts), int)
for c, m in enumerate(nx.connected_components(G)):
    comp[list(m)] = c
n_before = comp.max() + 1
pairs = cKDTree(pts).query_pairs(MAX_GAP, output_type="ndarray")
pairs = pairs[comp[pairs[:, 0]] != comp[pairs[:, 1]]]
gap = np.hypot(*(pts[pairs[:, 0]] - pts[pairs[:, 1]]).T)
uf = nx.utils.UnionFind(range(n_before))
joined = 0
for k in np.argsort(gap, kind="stable"):
    i, j = pairs[k]
    if uf[comp[i]] != uf[comp[j]]:
        uf.union(comp[i], comp[j])
        a = pts[i] - pts[j]
        G.add_edge(int(i), int(j), w=float(np.hypot(a[0] * DY, a[1] * DX)))
        joined += 1

# Outlets: rivers at least 4 pixels wide that leave through the western edge, and streams of the
# neighbouring drainage that leave through the southern edge, west of the study basins ----
roots = []
for side in (0, 1):
    edge = [i for i, (y, x) in enumerate(pts) if (x <= 44 and width[y, x] >= 4 if side == 0 else
                                                  y >= 822 and x < 600)]
    last = -99
    for i in sorted(edge, key=lambda i: pts[i][side]):
        if pts[i][side] - last > 8:
            roots.append(i)
        last = pts[i][side]
DEM = ("/vsicurl/https://copernicus-dem-30m.s3.amazonaws.com/Copernicus_DSM_COG_10_S29_00_W0{0}"
       "_00_DEM/Copernicus_DSM_COG_10_S29_00_W0{0}_00_DEM.tif")           # EPSG:4326
z = np.full(len(pts), np.nan)
for tile, inside in (("51", lon(pts[:, 1]) < -50), ("50", lon(pts[:, 1]) >= -50)):
    with rasterio.open(DEM.format(tile)) as src:
        row, col = rasterio.transform.rowcol(src.transform, lon(pts[inside, 1]), lat(pts[inside, 0]))
        row, col = np.array(row), np.clip(np.array(col), 0, src.width - 1)
        r0, c0 = max(row.min() - 3, 0), max(col.min() - 3, 0)
        a = src.read(1, window=((r0, row.max() + 4), (c0, col.max() + 4)))
    z[inside] = ndimage.minimum_filter(a, 3)[row - r0, col - c0]      # the channel is the lowest
assert not np.isnan(z).any()
# Priority flood from the outlets: each point drains by the route with the lowest highest point,
# in classes of 10 m, and wide channels settle the ties ----
for i, j, d in G.edges(data=True):
    wide = (width[tuple(pts[i])] + width[tuple(pts[j])]) / 2
    d["cost"] = d["w"] * (8 / min(max(wide, 2), 8)) ** 3
down = np.full(len(pts), -1)
cost, dist = {}, {}
heap = [(z[i] // 10, 0.0, i, -1, 0.0) for i in roots]
heapq.heapify(heap)
while heap:
    spill, c, i, j, d = heapq.heappop(heap)
    if i in cost:
        continue
    down[i], cost[i], dist[i] = j, (spill, c), d
    for k, e in G.adj[i].items():
        if k not in cost:
            heapq.heappush(heap, (max(spill, z[k] // 10), c + e["cost"], k, i, d + e["w"]))
reached = np.zeros(len(pts), bool)
reached[list(dist)] = True
print("skeleton pixels", len(pts), "; drained", reached.mean().round(3),
      "; channel length", round(sum(d["w"] for _, _, d in G.edges(data=True)) / 1000), "km")

# Shreve magnitude, from the pixels with nothing upstream, short spurs of the thinning removed
order_ = list(cost)[::-1]                    # upstream first
up_len = np.zeros(len(pts))
magnitude = np.zeros(len(pts), int)
for i in order_:
    if magnitude[i] == 0:
        magnitude[i] = 1
    j = down[i]
    if j >= 0:
        step = dist[i] - dist[j]
        if up_len[i] + step > 200:
            magnitude[j] += magnitude[i]
        up_len[j] = max(up_len[j], up_len[i] + step)

w_at = width[pts[:, 0], pts[:, 1]]
tree = cKDTree(pts[reached] * [DY, DX])
where = np.flatnonzero(reached)
rows = []
for s, (x, y) in tips.items():
    d, k = tree.query([y * DY, x * DX])
    i = where[k]
    # downstream to the confluence with a larger stream
    j, m0 = i, magnitude[i]
    while down[j] >= 0 and magnitude[j] < 2 * max(m0, 1) and not (
            magnitude[j] > m0 and w_at[j] > w_at[i] + 1.2):
        j = down[j]
    rows.append((s, lon(x), lat(y), d, i, lon(pts[i][1]), lat(pts[i][0]), magnitude[i], w_at[i],
                 j, dist[i] - dist[j], magnitude[j], w_at[j]))
print("site tip->stream(m) magnitude width | receiver: distance(m) magnitude width")
for q in rows:
    print(q[0], round(q[3]), q[7], round(q[8], 1), "|", round(q[10]), q[11], round(q[12], 1))
to_utm = Transformer.from_crs(4674, 31982, always_xy=True)          # SIRGAS 2000, UTM 22S
with open(f"{out}/sites.csv", "w") as f:
    f.write("site,lon_tip,lat_tip,snap_m,node,lon,lat,magnitude,width_px,receiver,receiver_m,"
            "receiver_magnitude,receiver_width_px\n")
    f.writelines(",".join(map(str, q)) + "\n" for q in rows)
with open(f"{out}/nodes.csv", "w") as f:
    f.write("node,down,x,y,lon,lat,utm_e,utm_n,to_outlet_m,magnitude,width_px,z\n")
    e, n = to_utm.transform(lon(pts[:, 1]), lat(pts[:, 0]))
    for i in where:
        f.write(f"{i},{down[i]},{pts[i][1]},{pts[i][0]},{lon(pts[i][1]):.5f},{lat(pts[i][0]):.5f},{e[i]:.0f},{n[i]:.0f},"
                f"{dist[i]:.0f},{magnitude[i]},{w_at[i]:.1f},{z[i]:.0f}\n")

# Overlay to check by eye: skeleton in blue, sites in red, receivers in orange ----
big = np.kron(np.where(dark[..., None], 200, 255).repeat(3, 2), np.ones((3, 3, 1))).astype(np.uint8)
c = np.full((len(pts), 3), [30, 60, 200])
c[~reached] = [255, 0, 255]
for (y, x), k in zip(pts, c):
    big[3 * y + 1, 3 * x + 1] = k
def dot(i, col, r):
    y, x = pts[i] * 3 + 1
    big[y - r:y + r + 1, x - r:x + r + 1] = col
for q in rows:
    dot(q[9], [255, 150, 0], 4)
    dot(q[4], [220, 0, 0], 4)
io.imsave(f"{out}/overlay.png", big, check_contrast=False)
