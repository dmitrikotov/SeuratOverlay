# SeuratOverlay
R package to overlay cluster metadata on top of the Seurat FeaturePlot function.

`FeaturePlotOverlay` draws a Seurat FeaturePlot with a boundary line and label around each cluster, so gene expression and cluster annotations can be read from a single plot. Boundaries follow the actual shape of each population, never cross into neighboring clusters, and can be exported as editable vector paths for Adobe Illustrator. Populations that are not in your metadata can be drawn by hand with `SelectOverlayRegions` and outlined alongside the annotated clusters.

# Installing SeuratOverlay
To install SeuratOverlay and the required dependencies from GitHub run the following code:

```R
if (!requireNamespace("devtools", quietly = TRUE)) {
  install.packages("devtools")
}

devtools::install_github("dmitrikotov/SeuratOverlay")
```

SeuratOverlay requires Seurat (v5) along with RANN, ggrepel, ggplot2, patchwork and mgcv, which are installed automatically. Optional packages:

```R
install.packages(c("ggrastr", "ragg"))   # rasterized points that look identical to vector points
install.packages(c("shiny", "miniUI"))   # interactive region selector
```

# Quick start

```R
library(Seurat)
library(SeuratOverlay)

# Outline and label every cluster in a metadata column
FeaturePlotOverlay(seurat_obj, features = "IL1R1", group_column = "cell_type")

# Several genes, split by condition, with rasterized points
FeaturePlotOverlay(seurat_obj,
                        features = c("IL1R1", "MKI67"),
                        group_column = "cell_type",
                        split.by = "condition",
                        raster = TRUE)

# Only outline selected clusters
FeaturePlotOverlay(seurat_obj, features = "IL1R1", group_column = "cell_type",
                        idents_to_plot = c("AM", "B", "Endothelial"))
```

Any other `Seurat::FeaturePlot` argument (`pt.size`, `cols`, `min.cutoff`, `max.cutoff`, `keep.scale`, `alpha`, ...) can be passed directly to `FeaturePlotOverlay`. If `cells` or `dims` are given, the overlays use them too.

# Functions

| Function | Purpose |
|---|---|
| `FeaturePlotOverlay` | FeaturePlot with cluster boundaries and labels (and optional custom regions). |
| `SelectOverlayRegions` | Interactive window for drawing and labeling custom regions on the embedding. |
| `AddRegionsToMetadata` | Writes custom regions into a metadata column for use in DimPlot, FindMarkers, etc. |

`FeaturePlotOverlay` was previously named `FeaturePlotWithOverlays`. The old name still works but is deprecated.

# FeaturePlotOverlay

```R
FeaturePlotOverlay(
  object,
  features,
  reduction = "umap",
  group_column = "seurat_clusters",
  idents_to_plot = NULL,
  split.by = NULL,
  order = TRUE,
  repel_labels = FALSE,
  show_label_lines = FALSE,
  label_size = 4,
  label_border = TRUE,
  label_background = TRUE,
  line_color = "black",
  line_width = 0.6,
  line_type = "dashed",
  min_cells = 50,
  k_neighbors = 10,
  neighbor_homogeneity = 0.85,
  coverage = 0.95,
  contour_threshold = NULL,
  bandwidth = 0.01,
  grid_size = 300,
  merge_threshold = 0.04,
  min_territory_width = 0.05,
  padding = 0.01,
  min_piece_fraction = 0.05,
  largest_boundary_only = TRUE,
  simplify_outlines = 0.003,
  custom_regions = NULL,
  custom_mode = c("overlay", "carve"),
  custom_line_color = NULL,
  custom_line_type = NULL,
  raster = FALSE,
  raster_method = c("ggrastr", "seurat"),
  rast_dpi = 600,
  stroke.size = NULL,
  slot = "data",
  assay = NULL,
  ...
)
```

### Plot inputs

**object**: A Seurat object.

**features**: Gene(s)/feature(s) to visualize.

**reduction**: Dimensional reduction to use (e.g., "umap", "tsne"). Default is "umap".

**group_column**: Metadata column containing cluster labels. If NULL, cluster overlays are skipped (custom regions can still be drawn). Default is "seurat_clusters".

**idents_to_plot**: Specific identities within group_column to outline and label. If NULL, all are plotted. Clusters that are not outlined still stop their neighbors' boundaries from spilling over them. Default is NULL.

**split.by**: Metadata column to split the plot by. Each feature gets its own row with a shared color scale. Default is NULL.

**order**: If TRUE, cells expressing the feature are plotted on top. Default is TRUE.

**raster**: Whether to rasterize the cells (points). Boundaries and labels always stay vector shapes. Default is FALSE.

**raster_method**: How points are rasterized when raster = TRUE. "ggrastr" draws the normal plot and converts only the cells to an image, so point size, outline and draw order look exactly like raster = FALSE, with either `order` setting. "seurat" uses FeaturePlot's own rasterization. Falls back to "seurat" if ggrastr is not installed. Default is "ggrastr".

**rast_dpi**: Resolution (dots per inch) of the rasterized cells with raster_method = "ggrastr". Default is 600 (print quality); lower it, e.g. to 300, for smaller files.

**stroke.size**: Outline width of each cell's point. NULL uses Seurat's default, except with raster_method = "seurat", where it uses 0 to remove the halo around rasterized points. Default is NULL.

**slot**: Expression slot/layer to pull data from (e.g., "data", "counts"). Default is "data".

**assay**: Assay to pull feature data from. Default is NULL (the object's default assay).

**...**: Further arguments passed to `Seurat::FeaturePlot`, such as `pt.size`, `cols`, `min.cutoff`, `max.cutoff`, or `raster.dpi` (only used with raster_method = "seurat").

### Labels and line style

**repel_labels**: Whether to move labels onto the edge of each boundary, away from other clusters. Default is FALSE (labels sit at the center of each cluster).

**show_label_lines**: Whether to draw connector lines from repelled labels. Default is FALSE.

**label_size**: Font size for the cluster labels. Default is 4.

**label_border**: Draw an outline around each label. Default is TRUE.

**label_background**: Draw a white box behind each label's text. With label_border and label_background both FALSE, labels are plain text. Default is TRUE.

**line_color**: Color of the boundary lines (and label connector lines). Any R color name or hex code. Default is "black".

**line_width**: Stroke thickness of the boundaries. Default is 0.6.

**line_type**: Line type for boundaries (e.g., "dashed", "dotted", "solid"). Default is "dashed".

### Boundary shape

**min_cells**: Minimum cell count required to outline/label a cluster. Default is 50.

**k_neighbors**: Number of nearest neighbors used to remove mixed cells at cluster borders. Default is 10.

**neighbor_homogeneity**: Value between 0-1. Fraction of a cell's neighbors that must share its cluster for the cell to be used when drawing boundaries. Default is 0.85.

**coverage**: Value between 0-1. Fraction of each cluster's cells the boundary should enclose. Lower values hug the dense core; higher values wrap sparse edges. Default is 0.95.

**contour_threshold**: Legacy option. If set (0-1), boundaries are drawn at this fraction of each cluster's peak density instead of using coverage. Default is NULL.

**bandwidth**: Amount of smoothing, as a fraction of the plot's size. Smaller values follow cell shapes more tightly. Default is 0.01.

**grid_size**: Number of grid points per axis used to trace boundaries. Default is 300.

**merge_threshold**: Gap size, as a fraction of the plot's size, below which separate pieces of the same cluster are joined into one boundary. Increase to join pieces that are further apart. Default is 0.04.

**min_territory_width**: Another cluster's area narrower than this (as a fraction of the plot's size) is ignored when tracing a boundary, so thin streaks of foreign cells do not cut notches into an outline. Set to 0 to disable. Default is 0.05.

**padding**: Margin added around each boundary, as a fraction of the plot's size, so the line sits just outside the cells. The margin never extends into another cluster's area. Default is 0.01.

**min_piece_fraction**: Value between 0-1. Boundary pieces enclosing fewer than this fraction of a cluster's cells are discarded. Default is 0.05.

**largest_boundary_only**: If TRUE, keeps only the boundary piece containing the most cells for each cluster. Default is TRUE.

**simplify_outlines**: Reduces each boundary to fewer anchor points so it is easy to reshape in Adobe Illustrator. 0 keeps full detail; 0.003 looks unchanged; 0.006-0.01 gives fewer, more widely spaced anchors. Default is 0.003.

### Custom regions

**custom_regions**: Extra populations to outline and label that are not in group_column. Accepts the output of `SelectOverlayRegions()`, a named list of cell names (e.g. `list("Mki67hi AM" = cells)`), or a data frame of polygon corners with columns `Label`, `Dim_1`, `Dim_2`. Default is NULL.

**custom_mode**: "overlay" draws custom outlines on top of the cluster outlines, so a sub-population appears nested inside its parent. "carve" reassigns the selected cells to the custom label first, so the parent's outline goes around the new population. Default is "overlay".

**custom_line_color**: Line and label color for custom regions. NULL uses line_color, so they match the cluster outlines. Default is NULL.

**custom_line_type**: Line type for custom regions. NULL uses line_type. Default is NULL.

# Adding populations that are not in the metadata

`SelectOverlayRegions` opens an interactive window (similar to Seurat's `CellSelector`, but with freehand polygons and multiple labeled regions per session). Cells are colored by cluster and the automatic boundaries are shown as guides. Click to place the corners of a polygon, type a label, press **Save region**, repeat for as many populations as needed, then press **Done**.

```R
# Draw regions
regions <- SelectOverlayRegions(seurat_obj, group_column = "cell_type")

lengths(regions$cells)                       # cells per region
saveRDS(regions, "custom_regions.rds")      # reuse later without redrawing

# Outline them alongside the annotated clusters
FeaturePlotOverlay(seurat_obj, features = "IL1R1",
                        group_column = "cell_type",
                        custom_regions = regions)

# Carve the new populations out of their parent clusters instead of nesting them
FeaturePlotOverlay(seurat_obj, features = "IL1R1",
                        group_column = "cell_type",
                        custom_regions = regions,
                        custom_mode = "carve")

# Reopen saved regions to add, delete or redraw
regions <- SelectOverlayRegions(seurat_obj, group_column = "cell_type",
                                regions = readRDS("custom_regions.rds"))
```

Key inputs of `SelectOverlayRegions`:

**object**, **reduction**, **group_column**, **dims**: Seurat object, reduction, metadata column used to color cells, and the two dimensions to draw.

**regions**: Output of a previous call, to continue editing.

**show_boundaries**: Draw the automatic cluster boundaries as a guide. Default is TRUE.

**max_display_cells**: Cells drawn on screen are thinned to this number to keep the window responsive. Selection always uses every cell. Default is 50000.

**viewer**: Where the window opens. Default is the RStudio Viewer pane (a browser outside RStudio); use `shiny::browserViewer()` to force a browser.

A drawn polygon includes every cell inside it, regardless of cluster. Cell names from Seurat's `CellSelector` also work, wrapped in a named list:

```R
sel <- CellSelector(DimPlot(seurat_obj, group.by = "cell_type"))
FeaturePlotOverlay(seurat_obj, features = "IL1R1", group_column = "cell_type",
                        custom_regions = list("IL1R1hi B" = sel))
```

### Saving regions to metadata

`AddRegionsToMetadata` writes the regions into a metadata column so the new populations can be used in downstream analysis.

```R
# Region labels only, NA for every other cell
seurat_obj <- AddRegionsToMetadata(seurat_obj, regions, column = "custom_regions")

# Refined annotation: keeps cell_type and overwrites only the selected cells
seurat_obj <- AddRegionsToMetadata(seurat_obj, regions,
                                   column = "cell_type_refined",
                                   base_column = "cell_type")

DimPlot(seurat_obj, group.by = "cell_type_refined", label = TRUE)

Idents(seurat_obj) <- "cell_type_refined"
markers <- FindMarkers(seurat_obj, ident.1 = "Mki67hi AM", ident.2 = "AM")
```

Where regions overlap, the region listed later wins.

# Exporting for Adobe Illustrator

Each boundary is exported as a single closed path. With the default `simplify_outlines = 0.003`, each path has a manageable number of anchor points that can be dragged with Illustrator's Direct Selection tool (A).

```R
p <- FeaturePlotOverlay(seurat_obj, features = "IL1R1",
                             group_column = "cell_type", raster = TRUE)
ggsave("IL1R1.pdf", p, width = 8, height = 7, device = grDevices::pdf, useDingbats = FALSE)
```

- `raster = TRUE` keeps the file light so the boundaries and labels are the only vector shapes. Cells are rasterized at 600 dpi by default; lower `rast_dpi` for smaller files.
- The panel's clipping mask wraps the boundaries; edit through it, or use Object > Clipping Mask > Release.
- To get smooth curves with handles, select a boundary's anchors and click "Convert selected anchor points to smooth" in the Control bar.
- Increase `simplify_outlines` (e.g. 0.006-0.01) for fewer anchors, or set it to 0 for full detail.

# Tuning boundaries

Settings to adjust when neighboring boundaries crowd each other, roughly in order of how little they change the rest of the shape:

1. **neighbor_homogeneity** (0.9-0.95) and **k_neighbors** (20-30): pull boundaries back only where clusters meet.
2. **padding** (0.005 or 0): leaves a visible gap between adjacent boundaries.
3. **coverage** (0.90-0.93): tightens every boundary evenly.
4. **min_territory_width** (lower, e.g. 0.02): use if a large cluster's boundary swallows a thin neighbor.
5. **bandwidth** (0.006-0.008): sharper boundaries that bulge less into gaps.

A good starting combination for crowded regions is `neighbor_homogeneity = 0.92, k_neighbors = 20, padding = 0.005`.

Other common adjustments:

- **A cluster is split into several pieces**: increase `merge_threshold`.
- **Boundaries look too tight**: increase `coverage` (e.g. 0.98) or `padding`.
- **A small cluster has no boundary**: lower `min_cells`.

# How boundaries are drawn

1. Cells in mixed neighborhoods at cluster borders are set aside (`k_neighbors`, `neighbor_homogeneity`).
2. Each cluster's cell density is estimated on one shared grid with the same smoothing for every cluster (`grid_size`, `bandwidth`).
3. Each grid point is assigned to the cluster with the highest density there, so boundaries of different clusters cannot overlap.
4. Each boundary is drawn where it encloses `coverage` of the cluster's cells, nearby pieces are joined (`merge_threshold`), and a small margin is added (`padding`).
5. Pieces holding too few of the cluster's cells are dropped (`min_piece_fraction`, `largest_boundary_only`), and labels are placed on a central cell.
6. Axis limits are widened where needed so boundaries at the edges of the plot are never cut off.
