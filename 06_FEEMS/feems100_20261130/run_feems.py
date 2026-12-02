# Fit FEEMS (v2.0) to set1 (79 individuals, 3,238 SNPs) and export the results for plot_feems.R
import numpy as np
import pandas as pd
import statsmodels.api as sm
from importlib import resources
from sklearn.impute import SimpleImputer
import pandas_plink._read

# -------------------------------------------------------------
# 1. Make pandas-plink work with recent pandas versions
# -------------------------------------------------------------
_orig_read_csv = pandas_plink._read.read_csv

def _patched_read_csv(*args, **kwargs):
    if "delim_whitespace" in kwargs:
        if kwargs.pop("delim_whitespace"):
            kwargs["sep"] = r"\s+"
    return _orig_read_csv(*args, **kwargs)

pandas_plink._read.read_csv = _patched_read_csv

from pandas_plink import read_plink
import matplotlib.pyplot as plt

try:
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature
except ImportError:
    print("Warning: cartopy is not installed. Geographic basemaps will be disabled.")

# -------------------------------------------------------------
# Restore np.row_stack (removed in NumPy 2.x)
# -------------------------------------------------------------
if not hasattr(np, "row_stack"):
    np.row_stack = np.vstack

from feems.utils import prepare_graph_inputs, cov_to_dist
from feems.spatial_graph import SpatialGraph
from feems.cross_validation import run_cv
from feems.objective import Objective
from feems.viz import Viz

# Matplotlib settings
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans", "Helvetica"]

# 2. File paths
coord_path = "thraupis.coords"
outer_path = "thraupis_clean.outer"
grid_path = "grid_100.shp"
bed_prefix = "plink_files/thraupis_feems"

# 3. Load sample coordinates and boundary polygon
coord = np.loadtxt(coord_path)
outer = np.loadtxt(outer_path)

# 4. Load PLINK genotypes; replace missing genotypes by the SNP mean
bim, fam, G = read_plink(bed_prefix)
imp = SimpleImputer(missing_values=np.nan, strategy="mean")
genotypes = imp.fit_transform(np.array(G).T)
print(f"Genotypes loaded: n_samples={genotypes.shape[0]}, n_snps={genotypes.shape[1]}")

# 5. Build the spatial graph. outer=None: FEEMS uses the convex hull of the samples
# plus a 1-degree buffer (the polygon loaded above is not used)
outer, edges, grid, idx_nodes = prepare_graph_inputs(
    coord=coord,
    outer=None,
    ggrid=grid_path,
    translated=False,
    buffer=1
)

# 6. Create the SpatialGraph object
sp_graph = SpatialGraph(genotypes, coord, grid, edges, scale_snps=True)
print(f"SpatialGraph initialized with {sp_graph.n_observed_nodes} observed demes, {genotypes.shape[1]} SNPs.")

# 7. Select lambda by leave-one-out cross-validation (20 values, 10^-3 to 10^2)
lambdas = np.logspace(-3, 2, 20)
cv_err = run_cv(sp_graph, lambdas)
mean_cv_err = np.mean(cv_err, axis=0)
best_lambda = lambdas[np.argmin(mean_cv_err)]
print(f"Optimal Lambda (Min CV Error): {best_lambda:.5f}")

# 8. Fit the migration surface with the selected lambda
sp_graph.fit(lamb=best_lambda, lamb_q=best_lambda)

# 9. Export nodes, edges and weights for plot_feems.R
node_ids = list(sp_graph.nodes())
node_pos = np.array([sp_graph.nodes[n]['pos'] for n in node_ids])
pd.DataFrame({
    "node_id": node_ids,
    "x": node_pos[:, 0],
    "y": node_pos[:, 1],
}).to_csv("node_coords.csv", index=False)

edge_list = list(sp_graph.edges())
edge_rows = []
for (u, v), w in zip(edge_list, sp_graph.w):
    pu = sp_graph.nodes[u]['pos']
    pv = sp_graph.nodes[v]['pos']
    edge_rows.append([u, v, pu[0], pu[1], pv[0], pv[1], w])
pd.DataFrame(
    edge_rows,
    columns=["source", "target", "x1", "y1", "x2", "y2", "weight"]
).to_csv("edge_coords.csv", index=False)
print("Exported node_coords.csv and edge_coords.csv")

# 10. Plot
central_lon, central_lat = coord[:, 0].mean(), coord[:, 1].mean()
projection = ccrs.EquidistantConic(central_longitude=central_lon, central_latitude=central_lat)

fig = plt.figure(figsize=(10, 8), dpi=300)
ax = fig.add_subplot(1, 1, 1, projection=projection)

v = Viz(
    ax, sp_graph,
    projection=projection,
    edge_width=0.5,
    edge_alpha=1,
    edge_zorder=100,
    sample_pt_size=20,
    obs_node_size=7.5,
    sample_pt_color="black",
    cbar_font_size=10,
)
v.draw_map()
v.draw_samples()
v.draw_edges(use_weights=True)
v.draw_obs_nodes(use_ids=False)
v.draw_edge_colorbar()

plt.title(f"Thraupis Migration Surface (lambda = {best_lambda:.4f})")
plt.savefig("thraupis_feems_surface.png", dpi=300, bbox_inches="tight")
print("Python plot saved to 'thraupis_feems_surface.png'")

