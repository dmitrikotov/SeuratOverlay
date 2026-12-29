#' FeaturePlot with Cluster Overlays
#'
#' Generates a Seurat FeaturePlot with closed-loop boundaries around clusters and
#' custom repelled/static centroid labels. Small clusters are dropped, border cells
#' are pruned with a fast KNN homogeneity filter, and boundaries are traced from
#' per-cluster kernel density estimates computed on one shared grid.
#'
#' How boundaries are built:
#' \enumerate{
#'   \item Every cluster's cells are binned onto the same global grid and smoothed with
#'     the same Gaussian bandwidth, so all clusters are traced at the same resolution.
#'   \item Each grid point is owned by the cluster with the highest local density
#'     (a density "Voronoi" partition). Grid points with essentially no cells nearby are
#'     owned by nobody. Because ownership is a partition decided once for all clusters,
#'     a boundary can never cross into another cluster's territory, and the result does
#'     not depend on the order clusters are processed in.
#'   \item A cluster's region is the set of owned grid points whose density is high enough
#'     to enclose \code{coverage} of the cluster's cells (a highest-density region).
#'   \item Nearby fragments are joined with a morphological closing (dilate, then erode)
#'     clipped back to the owned territory, so merged pieces keep their concave shape.
#'   \item Each resulting polygon is checked against the actual cells: polygons holding
#'     fewer than \code{min_piece_fraction} of the cluster's cells are dropped, and holes
#'     are removed.
#' }
#'
#' @param object A Seurat object.
#' @param features Character vector. Gene(s)/feature(s) to visualize.
#' @param reduction Character. Dimensional reduction to use (e.g., "umap", "tsne"). Default is "umap".
#' @param group_column Character. Metadata column containing cluster labels. If NULL, overlays are skipped. Default is "seurat_clusters".
#' @param idents_to_plot Character vector. Specific identities within the group_column to outline and label. If NULL, all are plotted. Default is NULL.
#' @param split.by Character. Metadata column to split the plot by in FeaturePlot. Default is NULL.
#' @param order Logical. If TRUE, plot cells in order of expression level so that cells expressing the feature are plotted on top. Default is TRUE.
#' @param repel_labels Logical. Whether to repel labels away from centroids. Default is FALSE.
#' @param show_label_lines Logical. Whether to draw connector lines from repelled labels. Default is FALSE.
#' @param label_size Numeric. Font size for the cluster labels. Default is 4.
#' @param label_border Logical. Draw an outline around each label. Default is TRUE.
#' @param label_background Logical. Draw a white box behind each label's text. With both
#'   \code{label_border} and \code{label_background} FALSE, labels are plain text. Default is TRUE.
#' @param line_color Character. Color of the boundary lines (and of label connector lines when
#'   \code{show_label_lines = TRUE}). Any R color name or hex code. Default is "black".
#' @param line_width Numeric. Stroke thickness of the boundaries. Default is 0.6.
#' @param line_type Character. Line type for boundaries (e.g., "dashed", "dotted", "solid"). Default is "dashed".
#' @param min_cells Numeric. Minimum cell count required to outline/label a cluster. Default is 50.
#' @param k_neighbors Numeric. Number of nearest neighbors to evaluate for border pruning. Default is 10.
#' @param neighbor_homogeneity Numeric. Value between 0-1. Required local purity to keep a cell for boundary drawing. Default is 0.85.
#' @param coverage Numeric. Value between 0-1. Fraction of each cluster's (pruned) cells that the
#'   boundary should enclose, measured as a highest-density region. Lower values hug the dense
#'   core; higher values wrap sparse edges. Default is 0.95.
#' @param contour_threshold Numeric or NULL. Legacy option. If set (0-1), the boundary is drawn at
#'   this fraction of each cluster's peak density instead of using \code{coverage}. Default is NULL.
#' @param bandwidth Numeric. Standard deviation of the Gaussian smoothing kernel, as a fraction of the
#'   mean embedding span. Smaller values follow cell shapes more tightly. Default is 0.01.
#' @param grid_size Numeric. Number of grid points per axis for the shared density grid. Default is 300.
#' @param merge_threshold Numeric. Gap size, as a fraction of the mean embedding span, below which
#'   separate fragments of the same cluster are joined. Default is 0.04. Increase it to join
#'   fragments that are further apart.
#' @param min_territory_width Numeric. Another cluster's territory narrower than this (as a fraction of
#'   the mean embedding span) is ignored when tracing a boundary, so thin streaks of foreign cells
#'   running through a cluster do not cut slits into its outline. Default is 0.05. Set to 0 to disable.
#' @param padding Numeric. Outward margin added around each boundary, as a fraction of the mean
#'   embedding span, so the line sits just outside the cells rather than on top of them. The margin
#'   never extends into another cluster's territory. Default is 0.01.
#' @param min_piece_fraction Numeric. Value between 0-1. Boundary polygons enclosing fewer than this
#'   fraction of a cluster's cells are discarded. Default is 0.05.
#' @param largest_boundary_only Logical. If TRUE, keeps only the boundary polygon enclosing the most
#'   cells for each cluster. Default is TRUE.
#' @param simplify_outlines Numeric. Set above 0 to reduce each outline to fewer anchor points, which
#'   makes the lines easy to reshape after exporting to PDF/SVG and opening in Adobe Illustrator
#'   (each outline is one closed path; every anchor can be dragged with the Direct Selection tool).
#'   The value is the largest allowed deviation from the full-detail outline, as a fraction of the
#'   mean embedding span. 0.003 keeps the shape almost unchanged; 0.006-0.01 gives roughly 15-40
#'   anchors per outline. Set to 0 for full detail. Default is 0.003.
#' @param custom_regions Extra regions to outline and label, for populations that are not in
#'   \code{group_column}. Any of: the object returned by \code{SelectOverlayRegions()}; a named list
#'   of cell-name vectors (for example \code{list("Mki67hi AM" = CellSelector(DimPlot(obj)))});
#'   or a data frame of polygon vertices with columns \code{Label}, \code{Dim_1}, \code{Dim_2}
#'   (cells inside each polygon are used). Works with \code{group_column = NULL} too. Default is NULL.
#' @param custom_mode Either "overlay" (default) or "carve". "overlay" draws each custom outline on
#'   top of the existing ones and leaves the cluster outlines unchanged, so a sub-population is shown
#'   nested inside its parent. "carve" reassigns the selected cells to the custom label before the
#'   outlines are computed, so the parent cluster's outline goes around the new population. Carved
#'   regions are exempt from \code{min_cells}.
#' @param custom_line_color Character or NULL. Line and label-text colour for custom regions. NULL
#'   (default) draws them exactly like the cluster outlines.
#' @param custom_line_type Character or NULL. Line type for custom regions. NULL (default) uses
#'   \code{line_type}, so custom and cluster outlines match.
#' @param raster Logical. Whether to rasterize the cells (points). Boundaries and labels always stay
#'   vector shapes. Default is FALSE.
#' @param raster_method How points are rasterized when \code{raster = TRUE}. "ggrastr" (default)
#'   draws the normal vector FeaturePlot and converts only the point layer to an image with
#'   \code{ggrastr::rasterise()}, so point size, stroke and draw order look exactly like
#'   \code{raster = FALSE}, whatever \code{order} is. "seurat" uses FeaturePlot's own rasterization
#'   (scattermore, or ggrastr with oversized points when \code{order = TRUE} in Seurat 5.5+).
#'   Falls back to "seurat" if ggrastr is not installed.
#' @param rast_dpi Numeric. Resolution (dots per inch) of the rasterized points when
#'   \code{raster_method = "ggrastr"}. Default is 600 (print quality); lower it, e.g. to 300, for smaller files.
#' @param stroke.size Numeric or NULL. Outline width of each cell's point. NULL (default) uses
#'   Seurat's default, except with \code{raster = TRUE, raster_method = "seurat"}, where it uses 0
#'   to remove the halo around rasterized points. Passed to FeaturePlot when your Seurat version
#'   supports it, otherwise applied to the point layer directly.
#' @param slot Character. Expression slot/layer to pull data from (e.g., "data", "counts"). Default is "data".
#' @param assay Character. Assay to pull feature data from. If set, it is made the default assay for
#'   the plot only. Default is NULL.
#' @param ... Further arguments passed to \code{Seurat::FeaturePlot}, such as \code{raster.dpi}
#'   (only used with \code{raster_method = "seurat"}),
#'   \code{pt.size}, \code{cols}, \code{min.cutoff}, \code{max.cutoff}, \code{keep.scale} or
#'   \code{alpha}. If \code{cells} or \code{dims} are given, the overlays use them too.
#'
#' @importFrom Seurat Embeddings FeaturePlot DefaultAssay DefaultAssay<-
#' @importFrom RANN nn2
#' @importFrom ggrepel geom_label_repel geom_text_repel
#' @importFrom ggplot2 geom_label geom_text geom_polygon theme_minimal labs aes unit theme guides guide_colorbar element_blank element_line element_text
#' @importFrom patchwork plot_layout plot_annotation wrap_plots
#' @importFrom grDevices contourLines
#' @importFrom stats dnorm quantile median
#' @importFrom mgcv in.out
#' @importFrom utils globalVariables
#'
#' @return A ggplot/patchwork object containing the styled FeaturePlot with overlays.
#' @export
#'
#' @examples
#' \dontrun{
#' library(Seurat)
#' data("pbmc_small")
#' FeaturePlotOverlay(
#'   object = pbmc_small,
#'   features = c("CD8A", "GZMB"),
#'   reduction = "tsne",
#'   group_column = "groups",
#'   min_cells = 30,
#'   raster = TRUE
#' )
#' }
FeaturePlotOverlay <- function(object,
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
                                    ...) {

  # --- Step 0: Validate arguments passed through to FeaturePlot ---
  dots <- list(...)
  reserved <- c("object", "features", "reduction", "split.by", "order", "raster", "slot", "stroke.size")
  clash <- intersect(names(dots), reserved)
  if (length(clash) > 0) {
    stop(paste("These arguments are set directly by FeaturePlotOverlay; pass them as named",
               "arguments instead:", paste(clash, collapse = ", ")))
  }
  fp_formals <- names(formals(Seurat::FeaturePlot))
  if (!"..." %in% fp_formals) {
    unknown <- setdiff(names(dots), fp_formals)
    if (length(unknown) > 0) {
      stop(paste("Unknown argument(s) for Seurat::FeaturePlot:", paste(unknown, collapse = ", ")))
    }
  }

  if (!is.null(split.by) && !split.by %in% colnames(object@meta.data)) {
    stop(paste("split.by column", split.by, "not found in Seurat object metadata."))
  }

  is_split <- !is.null(split.by)

  # Overlays follow the same cells and dims as the FeaturePlot
  plot_dims  <- if (!is.null(dots$dims)) dots$dims else c(1, 2)
  plot_cells <- dots$cells

  polygon_layer        <- NULL
  custom_polygon_layer <- NULL
  label_layer          <- NULL
  overlay_xr           <- NULL
  overlay_yr           <- NULL
  custom_mode          <- match.arg(custom_mode)

  if (!is.null(group_column) || !is.null(custom_regions)) {
    # --- Step 1: Extract Coordinates and Metadata ---
    emb <- Seurat::Embeddings(object, reduction = reduction)
    if (ncol(emb) < max(plot_dims)) {
      stop("Selected dimensional reduction does not have the requested dims.")
    }
    embed_coords <- data.frame(
      Dim_1 = emb[, plot_dims[1]],
      Dim_2 = emb[, plot_dims[2]],
      row.names = rownames(emb)
    )
    if (!is.null(plot_cells)) {
      if (is.numeric(plot_cells)) plot_cells <- colnames(object)[plot_cells]
      embed_coords <- embed_coords[rownames(embed_coords) %in% plot_cells, , drop = FALSE]
    }

    # The full plotted extent is used for the shared grid, so it is taken before filtering
    full_extent <- embed_coords[, c("Dim_1", "Dim_2")]

    # Custom regions: named list of cell names, a polygon data frame, or SelectOverlayRegions() output
    custom_cells <- .resolve_custom_regions(custom_regions, embed_coords)
    custom_labels <- names(custom_cells)

    if (!is.null(group_column)) {
      if (!group_column %in% colnames(object@meta.data)) {
        stop(paste("Metadata column", group_column, "not found in Seurat object."))
      }
      embed_coords$Cluster <- as.character(object@meta.data[rownames(embed_coords), group_column])
    } else {
      embed_coords$Cluster <- NA_character_
    }

    # In "carve" mode, selected cells are relabelled so the parent cluster's outline goes around them
    if (custom_mode == "carve" && length(custom_cells) > 0) {
      clash <- intersect(custom_labels, unique(embed_coords$Cluster))
      if (length(clash) > 0) {
        warning(paste("Custom region label(s) also used in", group_column, "- their cells will be",
                      "merged with that cluster:", paste(clash, collapse = ", ")))
      }
      for (lab in custom_labels) {
        embed_coords$Cluster[rownames(embed_coords) %in% custom_cells[[lab]]] <- lab
      }
    }

    hull_data <- data.frame(Cluster = character(), Dim_1 = numeric(), Dim_2 = numeric(),
                            Piece = character(), Custom = logical())
    centroids <- data.frame(Cluster = character(), Piece = character(),
                            Dim_1 = numeric(), Dim_2 = numeric(), Custom = logical())

    base_coords <- embed_coords[!is.na(embed_coords$Cluster), , drop = FALSE]
    if (nrow(base_coords) > 0) {
      # --- Step 2: Filter for Specific Idents if requested ---
      if (!is.null(idents_to_plot)) {
        idents_to_plot <- as.character(idents_to_plot)
        invalid_idents <- setdiff(idents_to_plot, unique(base_coords$Cluster))
        if (length(invalid_idents) > 0) {
          warning(paste("The following idents were not found in the metadata and will be ignored:",
                        paste(invalid_idents, collapse = ", ")))
        }
      }

      # --- Step 3: Filter out Small Clusters (carved custom regions are exempt) ---
      cluster_counts <- table(base_coords$Cluster)
      big_clusters <- names(cluster_counts)[cluster_counts >= min_cells]
      if (custom_mode == "carve") big_clusters <- union(big_clusters, custom_labels)

      if (length(big_clusters) == 0) {
        stop(paste("No clusters have at least", min_cells, "cells. Try lowering min_cells."))
      }

      # All clusters that pass min_cells take part in the ownership partition, so a cluster you
      # did not ask to outline still stops its neighbours' boundaries from spilling over it.
      base_coords <- base_coords[base_coords$Cluster %in% big_clusters, , drop = FALSE]

      # --- Step 4: Fast KNN Neighborhood Homogeneity Filter ---
      if (nrow(base_coords) > k_neighbors) {
        nn_results <- RANN::nn2(
          data = base_coords[, c("Dim_1", "Dim_2")],
          k = k_neighbors + 1
        )
        neighbor_indices <- nn_results$nn.idx[, 2:(k_neighbors + 1), drop = FALSE]
        neighbor_clusters <- matrix(
          base_coords$Cluster[neighbor_indices],
          nrow = nrow(base_coords),
          ncol = k_neighbors
        )
        homogeneity_scores <- rowSums(neighbor_clusters == base_coords$Cluster) / k_neighbors
        base_coords_clean <- base_coords[homogeneity_scores >= neighbor_homogeneity, , drop = FALSE]
      } else {
        base_coords_clean <- base_coords
      }

      # --- Step 5: Compute boundaries on a shared, ownership-partitioned density grid ---
      outline_clusters <- if (is.null(idents_to_plot)) {
        unique(base_coords$Cluster)
      } else {
        intersect(union(idents_to_plot, if (custom_mode == "carve") custom_labels),
                  unique(base_coords$Cluster))
      }

      boundaries <- .compute_cluster_boundaries(
        clean_coords          = base_coords_clean,
        all_coords            = base_coords,
        extent_coords         = full_extent,
        outline_clusters      = outline_clusters,
        grid_size             = grid_size,
        bandwidth             = bandwidth,
        coverage              = coverage,
        contour_threshold     = contour_threshold,
        merge_threshold       = merge_threshold,
        min_territory_width   = min_territory_width,
        padding               = padding,
        min_piece_fraction    = min_piece_fraction,
        largest_boundary_only = largest_boundary_only
      )
      if (nrow(boundaries$polygons) > 0) {
        is_custom <- custom_mode == "carve" & boundaries$polygons$Cluster %in% custom_labels
        hull_data <- rbind(hull_data, cbind(boundaries$polygons, Custom = is_custom))
        centroids <- rbind(centroids, cbind(boundaries$anchors,
                                            Custom = boundaries$anchors$Cluster %in%
                                              custom_labels & custom_mode == "carve"))
      }
    }

    # --- Step 5b: Overlay-mode custom regions, each outlined on its own ---
    # They are drawn on top of the cluster outlines (nested inside them if that is where they are)
    # and may overlap each other.
    if (custom_mode == "overlay" && length(custom_cells) > 0) {
      for (lab in custom_labels) {
        reg <- embed_coords[rownames(embed_coords) %in% custom_cells[[lab]], c("Dim_1", "Dim_2")]
        if (nrow(reg) < 5) {
          warning(paste0("Custom region '", lab, "' has fewer than 5 plotted cells and was skipped."))
          next
        }
        reg$Cluster <- lab
        b <- .compute_cluster_boundaries(
          clean_coords = reg, all_coords = reg, extent_coords = full_extent,
          outline_clusters = lab, grid_size = grid_size, bandwidth = bandwidth,
          coverage = coverage, contour_threshold = contour_threshold,
          merge_threshold = merge_threshold, min_territory_width = 0, padding = padding,
          min_piece_fraction = min_piece_fraction, largest_boundary_only = largest_boundary_only
        )
        if (nrow(b$polygons) == 0) {
          warning(paste0("No outline could be drawn for custom region '", lab, "'."))
          next
        }
        b$polygons$Piece <- paste0("custom::", b$polygons$Piece)
        b$anchors$Piece  <- paste0("custom::", b$anchors$Piece)
        hull_data <- rbind(hull_data, cbind(b$polygons, Custom = TRUE))
        centroids <- rbind(centroids, cbind(b$anchors, Custom = TRUE))
      }
    }

    # --- Step 5c: Optionally reduce anchor points for editing in vector software ---
    if (simplify_outlines > 0 && nrow(hull_data) > 0) {
      tol <- simplify_outlines * mean(c(diff(range(full_extent$Dim_1)), diff(range(full_extent$Dim_2))))
      hull_data <- do.call(rbind, lapply(split(hull_data, factor(hull_data$Piece, unique(hull_data$Piece))),
                                         function(pc) {
        keep <- .simplify_ring(pc$Dim_1, pc$Dim_2, tol)
        pc[keep, , drop = FALSE]
      }))
      rownames(hull_data) <- NULL
    }

    # --- Step 6: Label anchors (repelled mode moves anchors onto the boundary) ---
    if (nrow(hull_data) > 0) {
      if (repel_labels) {
        global_center <- c(mean(embed_coords$Dim_1), mean(embed_coords$Dim_2))
        centroids <- do.call(rbind, lapply(seq_len(nrow(centroids)), function(r) {
          pc <- centroids[r, ]
          piece <- hull_data[hull_data$Piece == pc$Piece, ]
          other_hulls <- hull_data[hull_data$Cluster != pc$Cluster, ]
          if (nrow(other_hulls) > 0) {
            # Boundary point that is furthest from any other cluster's boundary
            nn_d <- RANN::nn2(data = other_hulls[, c("Dim_1", "Dim_2")],
                              query = piece[, c("Dim_1", "Dim_2")], k = 1)
            best_idx <- which.max(nn_d$nn.dists[, 1])[1]
          } else {
            # Fallback: boundary point pointing away from the global centre
            v <- c(pc$Dim_1, pc$Dim_2) - global_center
            if (sqrt(sum(v^2)) == 0) v <- c(0, 1)
            proj <- (piece$Dim_1 - pc$Dim_1) * v[1] + (piece$Dim_2 - pc$Dim_2) * v[2]
            best_idx <- which.max(proj)[1]
          }
          data.frame(Cluster = pc$Cluster, Piece = pc$Piece,
                     Dim_1 = piece$Dim_1[best_idx], Dim_2 = piece$Dim_2[best_idx],
                     Custom = pc$Custom)
        }))
      }

      overlay_xr <- range(c(hull_data$Dim_1, centroids$Dim_1))
      overlay_yr <- range(c(hull_data$Dim_2, centroids$Dim_2))

      # --- Step 7: Configure Label Layer ---
      label_colors <- if (is.null(custom_line_color)) {
        rep("black", nrow(centroids))
      } else {
        ifelse(centroids$Custom, custom_line_color, "black")
      }
      label_layer <- .make_label_layer(
        data = centroids, colors = label_colors, repel = repel_labels,
        border = label_border, background = label_background, size = label_size,
        segment_color = if (show_label_lines) line_color else NA
      )

      # --- Step 8: Build Polygon Layers ---
      base_hulls <- hull_data[!hull_data$Custom, , drop = FALSE]
      cust_hulls <- hull_data[hull_data$Custom, , drop = FALSE]
      if (nrow(base_hulls) > 0) {
        polygon_layer <- ggplot2::geom_polygon(
          data = base_hulls,
          ggplot2::aes(x = Dim_1, y = Dim_2, group = Piece),
          color = line_color,
          fill = NA,
          linetype = line_type,
          linewidth = line_width,
          inherit.aes = FALSE
        )
      }
      if (nrow(cust_hulls) > 0) {
        custom_polygon_layer <- ggplot2::geom_polygon(
          data = cust_hulls,
          ggplot2::aes(x = Dim_1, y = Dim_2, group = Piece),
          color = if (is.null(custom_line_color)) line_color else custom_line_color,
          fill = NA,
          linetype = if (is.null(custom_line_type)) line_type else custom_line_type,
          linewidth = line_width,
          inherit.aes = FALSE
        )
      }
    }
  }

  # --- Step 9: Generate Base FeaturePlot ---
  if (!is.null(assay)) {
    Seurat::DefaultAssay(object) <- assay
  }
  # Rasterization: by default draw vector points and rasterize the point layer ourselves, so the
  # look matches raster = FALSE exactly (Seurat's own rasterizers use different point-size units)
  raster_method <- match.arg(raster_method)
  if (isTRUE(raster) && raster_method == "ggrastr" &&
      !requireNamespace("ggrastr", quietly = TRUE)) {
    message("ggrastr is not installed; using Seurat's rasterization (raster_method = \"seurat\").")
    raster_method <- "seurat"
  }
  self_rasterize <- isTRUE(raster) && raster_method == "ggrastr"

  fp_args <- c(
    list(
      object = object,
      features = features,
      reduction = reduction,
      split.by = split.by,
      order = order,
      raster = if (self_rasterize) FALSE else raster,
      slot = slot
    ),
    dots
  )
  if (self_rasterize) fp_args$raster.dpi <- NULL
  # Seurat's own rasterizers draw a halo around points unless the stroke is 0; the ggrastr route
  # keeps Seurat's normal stroke so it matches raster = FALSE
  if (is.null(stroke.size) && isTRUE(raster) && !self_rasterize) stroke.size <- 0
  stroke_native <- "stroke.size" %in% fp_formals
  if (!is.null(stroke.size) && stroke_native) fp_args$stroke.size <- stroke.size
  base_plot <- do.call(Seurat::FeaturePlot, fp_args)
  if (!is.null(stroke.size) && !stroke_native) {
    if (inherits(base_plot, "patchwork")) {
      for (i in seq_along(base_plot)) base_plot[[i]] <- .set_point_stroke(base_plot[[i]], stroke.size)
    } else {
      base_plot <- .set_point_stroke(base_plot, stroke.size)
    }
  }
  if (self_rasterize) {
    if (inherits(base_plot, "patchwork")) {
      for (i in seq_along(base_plot)) base_plot[[i]] <- .rasterise_points(base_plot[[i]], rast_dpi)
    } else {
      base_plot <- .rasterise_points(base_plot, rast_dpi)
    }
  }

  null_guides <- ggplot2::guides(
    color = ggplot2::guide_colorbar(title = NULL)
  )

  theme_clean_axes <- ggplot2::theme(
    text              = ggplot2::element_text(family = "Helvetica"),
    axis.text         = ggplot2::element_text(size = 12, color = "black", family = "Helvetica"),
    axis.text.y.right = ggplot2::element_blank(),
    axis.ticks.y.right= ggplot2::element_blank(),
    axis.title.y.right= ggplot2::element_blank(),
    axis.title        = ggplot2::element_text(family = "Helvetica", size = 14),
    plot.title        = ggplot2::element_text(family = "Helvetica"),
    legend.text       = ggplot2::element_text(family = "Helvetica", size = 11),
    legend.title      = ggplot2::element_text(family = "Helvetica", face = "bold.italic", size = 12),
    panel.grid.major  = ggplot2::element_blank(),
    panel.grid.minor  = ggplot2::element_blank(),
    axis.line         = ggplot2::element_line(color = "black", linewidth = 0.5),
    axis.line.y.right = ggplot2::element_blank(),
    axis.ticks        = ggplot2::element_line(color = "black", linewidth = 0.5),
    axis.ticks.length = ggplot2::unit(0.15, "cm")
  )

  # --- Step 10: Assemble and Return Final Plot ---
  if (inherits(base_plot, "patchwork")) {
    if (is_split) {
      num_genes <- length(features)
      num_subplots <- length(base_plot)
      num_splits <- num_subplots / num_genes

      gene_row_plots <- list()

      for (g in seq_len(num_genes)) {
        indices <- ((g - 1) * num_splits + 1):(g * num_splits)

        clean_guides_g <- ggplot2::guides(
          color = ggplot2::guide_colorbar(title = features[g], title.position = "top")
        )

        for (i in indices) {
          base_plot[[i]] <- .widen_panel_limits(base_plot[[i]], overlay_xr, overlay_yr)
          base_plot[[i]] <- base_plot[[i]] +
            polygon_layer +
            custom_polygon_layer +
            label_layer +
            ggplot2::theme_minimal() +
            theme_clean_axes +
            ggplot2::theme(
              legend.position = "right",
              plot.title = ggplot2::element_text(face = "bold", size = 14, family = "Helvetica")
            ) +
            clean_guides_g
        }

        gene_plots_list <- lapply(indices, function(idx) base_plot[[idx]])

        gene_row <- patchwork::wrap_plots(gene_plots_list, ncol = num_splits, guides = "collect") &
          ggplot2::theme(
            legend.position = "right",
            plot.title = ggplot2::element_text(face = "bold", size = 14, family = "Helvetica")
          ) &
          theme_clean_axes &
          clean_guides_g

        gene_row_plots[[g]] <- gene_row +
          patchwork::plot_annotation(
            title = features[g],
            theme = ggplot2::theme(
              plot.title = ggplot2::element_text(face = "bold.italic", size = 16, family = "Helvetica")
            )
          )
      }

      final_plot <- patchwork::wrap_plots(gene_row_plots, ncol = 1)

    } else {
      for (i in seq_along(base_plot)) {
        base_plot[[i]] <- .widen_panel_limits(base_plot[[i]], overlay_xr, overlay_yr)
        base_plot[[i]] <- base_plot[[i]] +
          polygon_layer +
          custom_polygon_layer +
          label_layer +
          ggplot2::theme_minimal() +
          theme_clean_axes +
          ggplot2::theme(
            legend.position = "right",
            plot.title = ggplot2::element_text(face = "bold.italic", size = 14, family = "Helvetica")
          ) +
          null_guides
      }

      final_plot <- base_plot +
        patchwork::plot_layout(guides = "keep") &
        ggplot2::theme(
          legend.position = "right",
          plot.title = ggplot2::element_text(face = "bold.italic", size = 14, family = "Helvetica")
        ) &
        theme_clean_axes &
        null_guides
    }
  } else {
    base_plot <- .widen_panel_limits(base_plot, overlay_xr, overlay_yr)
    final_plot <- base_plot +
      polygon_layer +
      custom_polygon_layer +
      label_layer +
      ggplot2::theme_minimal() +
      theme_clean_axes +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold.italic", size = 16, family = "Helvetica")
      ) +
      null_guides +
      ggplot2::labs(title = features)
  }

  return(final_plot)
}


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

# Seurat::FeaturePlot fixes each panel's axes with scale_*_continuous(limits = ...) set to the rounded
# range of the cells. ggplot2 turns any outline point beyond those limits into NA and geom_polygon then
# joins the points either side of the gap with a straight line across the cluster. Widen the panel's
# existing scales (cloned, so Seurat's other scale settings such as secondary axes are kept) so that
# every outline and label fits.
.widen_panel_limits <- function(p, xr, yr) {
  if (is.null(xr) || is.null(yr)) return(p)
  for (aes_name in c("x", "y")) {
    rng <- if (aes_name == "x") xr else yr
    sc <- p$scales$get_scales(aes_name)
    if (is.null(sc)) next
    lims <- sc$limits
    if (is.null(lims) || is.function(lims) || length(lims) != 2 || any(is.na(lims))) next
    new_lims <- c(min(lims[1], floor(rng[1])), max(lims[2], ceiling(rng[2])))
    if (identical(as.numeric(new_lims), as.numeric(lims))) next
    sc_new <- sc$clone()
    sc_new$limits <- new_lims
    p <- suppressMessages(p + sc_new)
  }
  p
}

# Cluster label layer: boxed (geom_label) or plain text (geom_text), static or repelled.
# The way to switch off a label's border changed in ggplot2 4.0 (border.colour replaced the
# label.size route), so the argument is chosen from what the installed function accepts.
.make_label_layer <- function(data, colors, repel, border, background, size, segment_color) {
  common <- list(
    data = data,
    mapping = ggplot2::aes(x = Dim_1, y = Dim_2, label = Cluster),
    color = colors,
    fontface = "bold",
    family = "Helvetica",
    size = size,
    inherit.aes = FALSE
  )
  repel_args <- list(
    box.padding = 1.2,
    point.padding = 0,
    force = 10,
    segment.color = segment_color,
    segment.size = 0.5,
    min.segment.length = 0,
    arrow = NULL
  )

  if (!border && !background) {
    fun <- if (repel) ggrepel::geom_text_repel else ggplot2::geom_text
    args <- if (repel) c(common, repel_args) else common
    return(do.call(fun, args))
  }

  fun <- if (repel) ggrepel::geom_label_repel else ggplot2::geom_label
  args <- c(common, list(
    fill = if (background) "white" else NA,
    alpha = if (background) 0.85 else NA,
    label.padding = ggplot2::unit(0.2, "lines")
  ))
  if (!border) {
    if ("border.colour" %in% names(formals(fun))) {
      args$border.colour <- NA
    } else {
      args$label.size <- 0
    }
  }
  if (repel) args <- c(args, repel_args)
  do.call(fun, args)
}

# Set the stroke of every point layer in a ggplot (used when FeaturePlot has no stroke.size argument)
.set_point_stroke <- function(p, stroke) {
  for (k in seq_along(p$layers)) {
    if (inherits(p$layers[[k]]$geom, "GeomPoint") || inherits(p$layers[[k]]$geom, "GeomScattermore")) {
      p$layers[[k]]$aes_params$stroke <- stroke
    }
  }
  p
}

# Convert the point layer(s) of a ggplot to a raster image, leaving every other layer as vectors
# Uses the ragg engine when available: ggrastr's default "cairo" engine draws point outlines about a
# third wider than R's PDF device, which makes rasterized cells look bigger than vector ones.
.rasterise_points <- function(p, dpi) {
  dev <- if (requireNamespace("ragg", quietly = TRUE)) "ragg" else "cairo_png"
  for (k in seq_along(p$layers)) {
    if (inherits(p$layers[[k]]$geom, "GeomPoint")) {
      p$layers[[k]] <- ggrastr::rasterise(p$layers[[k]], dpi = dpi, dev = dev)
    }
  }
  p
}

# Ramer-Douglas-Peucker simplification of a closed ring. Returns the row indices to keep (the
# closing duplicate vertex is dropped: geom_polygon closes the path itself, so every kept vertex
# becomes exactly one anchor point in the exported file).
.simplify_ring <- function(x, y, tol) {
  n <- length(x)
  if (n > 1 && x[1] == x[n] && y[1] == y[n]) n <- n - 1
  if (n <= 4) return(seq_len(n))
  x <- x[seq_len(n)]; y <- y[seq_len(n)]
  # Split the ring at vertex 1 and the vertex farthest from it, then simplify each half as a line
  far <- which.max((x - x[1])^2 + (y - y[1])^2)
  keep <- logical(n); keep[c(1, far)] <- TRUE
  rdp <- function(idx) {
    stack <- list(c(1, length(idx)))
    while (length(stack) > 0) {
      se <- stack[[length(stack)]]; stack[[length(stack)]] <- NULL
      a <- se[1]; b <- se[2]
      if (b - a < 2) next
      inner <- (a + 1):(b - 1)
      ia <- idx[a]; ib <- idx[b]; ii <- idx[inner]
      dx <- x[ib] - x[ia]; dy <- y[ib] - y[ia]; len <- sqrt(dx^2 + dy^2)
      d <- if (len == 0) sqrt((x[ii] - x[ia])^2 + (y[ii] - y[ia])^2) else
        abs(dy * x[ii] - dx * y[ii] + x[ib] * y[ia] - y[ib] * x[ia]) / len
      k <- which.max(d)
      if (d[k] > tol) {
        keep[ii[k]] <<- TRUE
        stack[[length(stack) + 1]] <- c(a, inner[k])
        stack[[length(stack) + 1]] <- c(inner[k], b)
      }
    }
  }
  rdp(1:far)
  rdp(c(far:n, 1))
  which(keep)
}

# Gaussian smoothing matrix for one grid axis (rows normalised so edges are not darkened)
.gauss_smoother <- function(n, sd_cells) {
  idx <- seq_len(n)
  K <- outer(idx, idx, function(a, b) stats::dnorm(a - b, sd = sd_cells))
  K / rowSums(K)
}

# Binary dilation / erosion with a disk of radius r grid cells
.morph_disk <- function(M, r, op = c("dilate", "erode")) {
  op <- match.arg(op)
  if (r < 1) return(M)
  nx <- nrow(M); ny <- ncol(M)
  offs <- expand.grid(i = -r:r, j = -r:r)
  offs <- offs[offs$i^2 + offs$j^2 <= r^2, ]
  # Outside the grid counts as empty for dilation and as full for erosion
  P <- matrix(op == "erode", nx + 2 * r, ny + 2 * r)
  P[(r + 1):(r + nx), (r + 1):(r + ny)] <- M
  out <- M
  for (k in seq_len(nrow(offs))) {
    S <- P[(r + 1 + offs$i[k]):(r + nx + offs$i[k]), (r + 1 + offs$j[k]):(r + ny + offs$j[k])]
    out <- if (op == "dilate") (out | S) else (out & S)
  }
  out
}

.compute_cluster_boundaries <- function(clean_coords, all_coords, extent_coords, outline_clusters,
                                        grid_size, bandwidth, coverage, contour_threshold,
                                        merge_threshold, min_territory_width, padding,
                                        min_piece_fraction,
                                        largest_boundary_only) {
  empty_result <- list(
    polygons = data.frame(Cluster = character(), Dim_1 = numeric(), Dim_2 = numeric(),
                          Piece = character()),
    anchors  = data.frame(Cluster = character(), Piece = character(),
                          Dim_1 = numeric(), Dim_2 = numeric())
  )
  if (nrow(clean_coords) == 0 || length(outline_clusters) == 0) return(empty_result)

  # Shared grid over the whole plotted embedding (5% padding so contours close inside it)
  r1 <- range(extent_coords$Dim_1); r2 <- range(extent_coords$Dim_2)
  s1 <- diff(r1); s2 <- diff(r2)
  gx <- seq(r1[1] - 0.05 * s1, r1[2] + 0.05 * s1, length.out = grid_size)
  gy <- seq(r2[1] - 0.05 * s2, r2[2] + 0.05 * s2, length.out = grid_size)
  dx <- gx[2] - gx[1]; dy <- gy[2] - gy[1]
  mean_span <- (s1 + s2) / 2

  # Smoothing kernels (same bandwidth for every cluster)
  sd_data <- bandwidth * mean_span
  Kx <- .gauss_smoother(grid_size, max(sd_data / dx, 0.5))
  Ky <- .gauss_smoother(grid_size, max(sd_data / dy, 0.5))
  Kx1 <- .gauss_smoother(grid_size, 1)

  bin_index <- function(x, y) {
    ix <- pmin(pmax(round((x - gx[1]) / dx) + 1, 1), grid_size)
    iy <- pmin(pmax(round((y - gy[1]) / dy) + 1, 1), grid_size)
    ix + (iy - 1) * grid_size
  }

  # Per-cluster density on the shared grid (binned KDE via separable convolution)
  density_clusters <- sort(unique(clean_coords$Cluster))
  clean_bins <- bin_index(clean_coords$Dim_1, clean_coords$Dim_2)
  dens <- lapply(density_clusters, function(cl) {
    counts <- tabulate(clean_bins[clean_coords$Cluster == cl], nbins = grid_size^2)
    Kx %*% matrix(counts, grid_size, grid_size) %*% t(Ky)
  })
  names(dens) <- density_clusters

  # Ownership partition: each grid point belongs to the densest cluster there
  dens_mat <- vapply(dens, as.vector, numeric(grid_size^2))
  if (is.null(dim(dens_mat))) dens_mat <- matrix(dens_mat, ncol = 1)
  owner <- density_clusters[max.col(dens_mat, ties.method = "first")]
  # Grid points supported by less than ~a quarter of one isolated cell are owned by nobody
  single_cell_peak <- max(Kx) * max(Ky)
  owner[rowSums(dens_mat) < 0.25 * single_cell_peak] <- NA
  owner <- matrix(owner, grid_size, grid_size)

  merge_r <- round(merge_threshold * mean_span / mean(c(dx, dy)))
  pad_r   <- round(padding * mean_span / mean(c(dx, dy)))
  open_r  <- round(0.5 * min_territory_width * mean_span / mean(c(dx, dy)))
  grid_pts <- as.matrix(expand.grid(gx, gy))

  polys <- list()
  anchors <- list()

  for (cl in intersect(outline_clusters, density_clusters)) {
    D <- dens[[cl]]
    owned <- !is.na(owner) & owner == cl
    if (!any(owned)) next

    # Territory this cluster may use: its own grid points plus any foreign strips too thin to
    # be a real neighbouring population (removed with a morphological opening). Without this,
    # a narrow streak of another cluster's cells running into this one cuts a slit into the
    # outline, which looks like a line crossing the cluster and coming back.
    foreign <- !is.na(owner) & owner != cl
    if (open_r >= 1) {
      foreign <- .morph_disk(.morph_disk(foreign, open_r, "erode"), open_r, "dilate")
    }
    territory <- !is.na(owner) & !foreign

    # Density level: highest-density region holding `coverage` of the cluster's cells
    if (!is.null(contour_threshold)) {
      level <- contour_threshold * max(D[owned])
    } else {
      cell_dens <- D[clean_bins[clean_coords$Cluster == cl]]
      level <- stats::quantile(cell_dens, probs = 1 - coverage, names = FALSE)
    }
    if (!is.finite(level) || level <= 0) next

    M <- territory & (D >= level)
    if (!any(M)) next

    # Join nearby fragments, then clip back to this cluster's own territory
    if (merge_r >= 1) {
      M <- .morph_disk(.morph_disk(M, merge_r, "dilate"), merge_r, "erode") & territory
    }
    # Outward margin, again limited to this cluster's own territory
    if (pad_r >= 1) {
      M <- .morph_disk(M, pad_r, "dilate") & territory
    }

    # Light smoothing of the mask so the traced line is not stair-stepped
    Mf <- Kx1 %*% (M * 1) %*% t(Kx1)
    contours <- grDevices::contourLines(gx, gy, Mf, levels = 0.5)
    if (length(contours) == 0) next

    pieces <- lapply(contours, function(cc) {
      x <- cc$x; y <- cc$y
      if (x[1] != x[length(x)] || y[1] != y[length(y)]) { x <- c(x, x[1]); y <- c(y, y[1]) }
      cbind(x, y)
    })

    # Drop holes / nested rings: any ring whose first vertex lies inside another ring
    if (length(pieces) > 1) {
      nested <- vapply(seq_along(pieces), function(i) {
        any(vapply(seq_along(pieces)[-i], function(j) {
          mgcv::in.out(pieces[[j]], pieces[[i]][1, , drop = FALSE])
        }, logical(1)))
      }, logical(1))
      pieces <- pieces[!nested]
    }

    # Validate pieces against the real cells of this cluster
    cl_cells <- as.matrix(all_coords[all_coords$Cluster == cl, c("Dim_1", "Dim_2")])
    inside <- lapply(pieces, function(p) mgcv::in.out(p, cl_cells))
    n_inside <- vapply(inside, sum, numeric(1))
    keep <- which(n_inside >= max(min_piece_fraction * nrow(cl_cells), 3))
    if (length(keep) == 0) next
    if (largest_boundary_only) keep <- keep[which.max(n_inside[keep])]

    for (k in seq_along(keep)) {
      p <- pieces[[keep[k]]]
      piece_id <- paste0(cl, "_G", k)
      polys[[piece_id]] <- data.frame(Cluster = cl, Dim_1 = p[, 1], Dim_2 = p[, 2],
                                      Piece = piece_id)

      # Label anchor: the cell nearest the median of the cells inside this piece
      in_cells <- cl_cells[inside[[keep[k]]], , drop = FALSE]
      med <- c(stats::median(in_cells[, 1]), stats::median(in_cells[, 2]))
      best <- which.min((in_cells[, 1] - med[1])^2 + (in_cells[, 2] - med[2])^2)
      anchors[[piece_id]] <- data.frame(Cluster = cl, Piece = piece_id,
                                        Dim_1 = in_cells[best, 1], Dim_2 = in_cells[best, 2])
    }
  }

  if (length(polys) == 0) return(empty_result)
  polygons <- do.call(rbind, polys); rownames(polygons) <- NULL
  anchors  <- do.call(rbind, anchors); rownames(anchors) <- NULL
  list(polygons = polygons, anchors = anchors)
}


# ---------------------------------------------------------------------------
# Custom regions
# ---------------------------------------------------------------------------

# Turn any supported custom_regions input into a named list of cell names present in `coords`
.resolve_custom_regions <- function(custom_regions, coords) {
  if (is.null(custom_regions)) return(NULL)

  if (inherits(custom_regions, "overlay_regions")) {
    custom_regions <- custom_regions$cells
  }

  if (is.data.frame(custom_regions)) {
    need <- c("Label", "Dim_1", "Dim_2")
    if (!all(need %in% colnames(custom_regions))) {
      stop("A custom_regions data frame needs columns Label, Dim_1 and Dim_2.")
    }
    pts <- as.matrix(coords[, c("Dim_1", "Dim_2")])
    labs <- unique(as.character(custom_regions$Label))
    out <- lapply(labs, function(lab) {
      poly <- as.matrix(custom_regions[custom_regions$Label == lab, c("Dim_1", "Dim_2")])
      if (nrow(poly) < 3) stop(paste0("Custom region '", lab, "' needs at least 3 vertices."))
      rownames(coords)[mgcv::in.out(poly, pts)]
    })
    names(out) <- labs
    custom_regions <- out
  }

  if (is.character(custom_regions)) {
    stop(paste("custom_regions must be named, e.g. list(\"My population\" = cells).",
               "CellSelector() returns an unnamed vector, so wrap it in a named list."))
  }
  if (!is.list(custom_regions) || is.null(names(custom_regions)) || any(names(custom_regions) == "")) {
    stop("custom_regions must be a named list of cell-name vectors, a polygon data frame, or SelectOverlayRegions() output.")
  }

  # Each list entry may be cell names or a polygon (data frame / matrix of Dim_1, Dim_2 vertices)
  pts <- as.matrix(coords[, c("Dim_1", "Dim_2")])
  out <- lapply(custom_regions, function(x) {
    if (is.data.frame(x) || is.matrix(x)) {
      poly <- as.matrix(x[, if (all(c("Dim_1", "Dim_2") %in% colnames(x))) c("Dim_1", "Dim_2") else 1:2])
      return(rownames(coords)[mgcv::in.out(poly, pts)])
    }
    intersect(as.character(x), rownames(coords))
  })
  empty <- names(out)[lengths(out) == 0]
  if (length(empty) > 0) {
    warning(paste("These custom regions contain no plotted cells and will be ignored:",
                  paste(empty, collapse = ", ")))
    out <- out[lengths(out) > 0]
  }
  if (length(out) == 0) return(NULL)
  out
}


#' Draw custom regions on an embedding
#'
#' Opens an interactive window (like Seurat's CellSelector) where you click around groups of cells
#' to draw polygons and give each one a label. Unlike CellSelector, regions are freehand polygons
#' rather than rectangles, and you can save several labelled regions in one session. Pass the
#' result to \code{FeaturePlotOverlay(custom_regions = ...)} or \code{AddRegionsToMetadata()}.
#'
#' Click on the plot to place polygon corners, type a label, then press "Save region". The polygon
#' closes itself automatically. Repeat for as many regions as you like, then press "Done".
#'
#' @param object A Seurat object.
#' @param reduction Character. Dimensional reduction to draw on. Default is "umap".
#' @param group_column Character or NULL. Metadata column used to colour cells (and outline clusters,
#'   if \code{show_boundaries} is TRUE) so you can see where to draw. Default is "seurat_clusters".
#' @param dims Integer vector of length 2. Dimensions of the reduction to use. Default is c(1, 2).
#' @param regions Optional. Output of a previous \code{SelectOverlayRegions()} call to continue editing.
#' @param show_boundaries Logical. Draw the automatic cluster outlines as a guide. Default is TRUE.
#' @param max_display_cells Numeric. Cells drawn on screen are randomly downsampled to this number to
#'   keep the window responsive. Selection always uses every cell. Default is 50000.
#' @param viewer Where to open the window; see \code{shiny::runGadget}. Default opens in the RStudio
#'   Viewer pane, or in a browser outside RStudio.
#' @param ... Boundary settings passed to the guide outlines (e.g. \code{coverage}, \code{bandwidth}).
#'
#' @return An object of class "overlay_regions": a list with \code{cells} (a named list of cell names
#'   per label) and \code{polygons} (a data frame with columns Label, Dim_1, Dim_2). Save it with
#'   \code{saveRDS()} to reproduce the figure later without redrawing.
#' @export
#'
#' @examples
#' \dontrun{
#' # 1. Draw regions interactively. Cells are coloured by DK_annotation and the automatic
#' #    outlines are shown as dashed guides. Click corners, type a label, press "Save region",
#' #    repeat for each population, then press "Done".
#' regions <- SelectOverlayRegions(alasdir,
#'                                 reduction = "umap",
#'                                 group_column = "DK_annotation")
#'
#' # 2. Inspect what was selected
#' lengths(regions$cells)        # cells per region
#' head(regions$polygons)        # polygon corners (Label, Dim_1, Dim_2)
#'
#' # 3. Save the regions so the figure can be rebuilt later without redrawing
#' saveRDS(regions, "alasdir_custom_regions.rds")
#'
#' # 4. Plot them with the automatic outlines
#' FeaturePlotOverlay(alasdir, features = "IL1R1",
#'                         group_column = "DK_annotation", split.by = "TB",
#'                         custom_regions = regions)
#'
#' # 5. Carve the new populations out of their parent clusters instead of nesting them
#' FeaturePlotOverlay(alasdir, features = "IL1R1",
#'                         group_column = "DK_annotation",
#'                         custom_regions = regions, custom_mode = "carve")
#'
#' # 6. Reopen the window later to add, delete or redraw regions
#' regions <- SelectOverlayRegions(alasdir, group_column = "DK_annotation",
#'                                 regions = readRDS("alasdir_custom_regions.rds"))
#'
#' # Large datasets: draw fewer cells on screen and skip the guide outlines for speed
#' regions <- SelectOverlayRegions(alasdir, group_column = "DK_annotation",
#'                                 max_display_cells = 20000, show_boundaries = FALSE)
#'
#' # Open in a browser instead of the RStudio Viewer
#' regions <- SelectOverlayRegions(alasdir, group_column = "DK_annotation",
#'                                 viewer = shiny::browserViewer())
#' }
SelectOverlayRegions <- function(object,
                                 reduction = "umap",
                                 group_column = "seurat_clusters",
                                 dims = c(1, 2),
                                 regions = NULL,
                                 show_boundaries = TRUE,
                                 max_display_cells = 50000,
                                 viewer = shiny::paneViewer(),
                                 ...) {
  for (pkg in c("shiny", "miniUI")) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop(paste("Package", pkg, "is required."))
  }
  if (!interactive()) stop("SelectOverlayRegions() needs an interactive R session.")

  app <- .overlay_region_app(object, reduction, group_column, dims, regions,
                             show_boundaries, max_display_cells, ...)
  shiny::runGadget(app$ui, app$server, viewer = viewer)
}

# Builds the gadget's UI and server (kept separate so the server can be tested without a browser)
.overlay_region_app <- function(object, reduction, group_column, dims, regions,
                                show_boundaries, max_display_cells, ...) {
  emb <- Seurat::Embeddings(object, reduction = reduction)
  coords <- data.frame(Dim_1 = emb[, dims[1]], Dim_2 = emb[, dims[2]], row.names = rownames(emb))
  axis_names <- colnames(emb)[dims]

  if (!is.null(group_column)) {
    if (!group_column %in% colnames(object@meta.data)) {
      stop(paste("Metadata column", group_column, "not found in Seurat object."))
    }
    coords$Cluster <- as.character(object@meta.data[rownames(coords), group_column])
  } else {
    coords$Cluster <- "cells"
  }

  # Display colours and downsampling
  groups <- sort(unique(coords$Cluster[!is.na(coords$Cluster)]))
  pal <- grDevices::hcl.colors(max(length(groups), 2), palette = "Dark 3")[seq_along(groups)]
  names(pal) <- groups
  disp_idx <- seq_len(nrow(coords))
  if (nrow(coords) > max_display_cells) {
    # Evenly spaced subset: deterministic, and does not touch the user's random number stream
    disp_idx <- disp_idx[unique(round(seq(1, length(disp_idx), length.out = max_display_cells)))]
  }
  disp <- coords[disp_idx, ]
  disp_col <- grDevices::adjustcolor(ifelse(is.na(disp$Cluster), "grey70", pal[disp$Cluster]),
                                     alpha.f = 0.35)

  # Optional guide outlines from the automatic method
  guide_polys <- NULL
  if (show_boundaries && !is.null(group_column)) {
    guide_polys <- tryCatch({
      p <- .guide_boundaries(object, reduction, group_column, dims, ...)
      p
    }, error = function(e) NULL)
  }

  # Group-centre text so the user can orient themselves
  centres <- stats::aggregate(cbind(Dim_1, Dim_2) ~ Cluster, data = coords, FUN = stats::median)

  pts <- as.matrix(coords[, c("Dim_1", "Dim_2")])

  ui <- miniUI::miniPage(
    miniUI::gadgetTitleBar(
      "Draw custom regions: click to place corners, then label and save",
      right = miniUI::miniTitleBarButton("done", "Done", primary = TRUE)
    ),
    miniUI::miniContentPanel(
      shiny::fillRow(
        flex = c(4, 1),
        shiny::plotOutput("plot", height = "100%", click = "plot_click"),
        shiny::div(
          style = "padding-left: 12px; overflow-y: auto; height: 100%;",
          shiny::textInput("label", "Region label", placeholder = "e.g. Mki67hi AM"),
          shiny::actionButton("save", "Save region", class = "btn-primary", width = "100%"),
          shiny::br(), shiny::br(),
          shiny::actionButton("undo", "Undo last corner", width = "100%"),
          shiny::br(), shiny::br(),
          shiny::actionButton("clear", "Clear current polygon", width = "100%"),
          shiny::hr(),
          shiny::strong("Saved regions"),
          shiny::tableOutput("regions_table"),
          shiny::selectInput("delete_which", NULL, choices = character()),
          shiny::actionButton("delete", "Delete selected region", width = "100%"),
          shiny::hr(),
          shiny::textOutput("status")
        )
      )
    )
  )

  server <- function(input, output, session) {
    rv <- shiny::reactiveValues(
      current = data.frame(Dim_1 = numeric(), Dim_2 = numeric()),
      polygons = if (!is.null(regions)) regions$polygons else
        data.frame(Label = character(), Dim_1 = numeric(), Dim_2 = numeric()),
      message = "Click on the plot to start a polygon."
    )

    region_cells <- shiny::reactive({
      polys <- rv$polygons
      labs <- unique(polys$Label)
      out <- lapply(labs, function(lab) {
        poly <- as.matrix(polys[polys$Label == lab, c("Dim_1", "Dim_2")])
        rownames(coords)[mgcv::in.out(poly, pts)]
      })
      names(out) <- labs
      out
    })

    shiny::observeEvent(input$plot_click, {
      rv$current <- rbind(rv$current,
                          data.frame(Dim_1 = input$plot_click$x, Dim_2 = input$plot_click$y))
      rv$message <- paste(nrow(rv$current), "corner(s) placed.")
    })

    shiny::observeEvent(input$undo, {
      if (nrow(rv$current) > 0) rv$current <- rv$current[-nrow(rv$current), , drop = FALSE]
    })

    shiny::observeEvent(input$clear, {
      rv$current <- data.frame(Dim_1 = numeric(), Dim_2 = numeric())
    })

    shiny::observeEvent(input$save, {
      lab <- if (is.null(input$label)) "" else trimws(input$label)
      if (nrow(rv$current) < 3) {
        rv$message <- "Place at least 3 corners before saving."
        return()
      }
      if (lab == "") {
        rv$message <- "Type a label before saving."
        return()
      }
      if (lab %in% rv$polygons$Label) {
        rv$message <- paste0("'", lab, "' already exists. Delete it first or use another label.")
        return()
      }
      n_in <- sum(mgcv::in.out(as.matrix(rv$current), pts))
      rv$polygons <- rbind(rv$polygons, data.frame(Label = lab, rv$current))
      rv$current <- data.frame(Dim_1 = numeric(), Dim_2 = numeric())
      rv$message <- paste0("Saved '", lab, "' (", n_in, " cells).")
      shiny::updateTextInput(session, "label", value = "")
    })

    shiny::observeEvent(input$delete, {
      if (!is.null(input$delete_which) && input$delete_which != "") {
        rv$polygons <- rv$polygons[rv$polygons$Label != input$delete_which, , drop = FALSE]
      }
    })

    shiny::observe({
      shiny::updateSelectInput(session, "delete_which", choices = unique(rv$polygons$Label))
    })

    output$regions_table <- shiny::renderTable({
      rc <- region_cells()
      if (length(rc) == 0) return(NULL)
      data.frame(Label = names(rc), Cells = lengths(rc))
    })

    output$status <- shiny::renderText(rv$message)

    output$plot <- shiny::renderPlot({
      graphics::par(mar = c(4, 4, 1, 1))
      graphics::plot(disp$Dim_1, disp$Dim_2, pch = 16, cex = 0.3, col = disp_col,
                     xlab = axis_names[1], ylab = axis_names[2], bty = "l")
      if (!is.null(guide_polys)) {
        for (pc in unique(guide_polys$Piece)) {
          gp <- guide_polys[guide_polys$Piece == pc, ]
          graphics::polygon(gp$Dim_1, gp$Dim_2, border = "grey40", lty = 2)
        }
      }
      graphics::text(centres$Dim_1, centres$Dim_2, centres$Cluster, cex = 0.8, col = "grey20")
      polys <- rv$polygons
      for (lab in unique(polys$Label)) {
        pp <- polys[polys$Label == lab, ]
        graphics::polygon(pp$Dim_1, pp$Dim_2, border = "firebrick", lwd = 2,
                          col = grDevices::adjustcolor("firebrick", 0.08))
        graphics::text(mean(pp$Dim_1), mean(pp$Dim_2), lab, col = "firebrick", font = 2)
      }
      cur <- rv$current
      if (nrow(cur) > 0) {
        graphics::points(cur$Dim_1, cur$Dim_2, pch = 19, col = "black")
        graphics::lines(c(cur$Dim_1, cur$Dim_1[1]), c(cur$Dim_2, cur$Dim_2[1]), lty = 3)
      }
    })

    build_result <- function() {
      structure(list(cells = region_cells(), polygons = rv$polygons,
                     reduction = reduction, dims = dims),
                class = "overlay_regions")
    }

    shiny::observeEvent(input$done, {
      shiny::stopApp(build_result())
    })
    shiny::observeEvent(input$cancel, {
      shiny::stopApp(NULL)
    })
  }

  list(ui = ui, server = server)
}

# Automatic cluster outlines only (used as a drawing guide in the gadget)
.guide_boundaries <- function(object, reduction, group_column, dims,
                                               min_cells = 50, k_neighbors = 10,
                                               neighbor_homogeneity = 0.85, coverage = 0.95,
                                               bandwidth = 0.01, grid_size = 300,
                                               merge_threshold = 0.04, min_territory_width = 0.05,
                                               padding = 0.01, min_piece_fraction = 0.05, ...) {
  emb <- Seurat::Embeddings(object, reduction = reduction)
  co <- data.frame(Dim_1 = emb[, dims[1]], Dim_2 = emb[, dims[2]], row.names = rownames(emb))
  co$Cluster <- as.character(object@meta.data[rownames(co), group_column])
  extent <- co[, 1:2]
  co <- co[!is.na(co$Cluster), ]
  tab <- table(co$Cluster)
  co <- co[co$Cluster %in% names(tab)[tab >= min_cells], ]
  nn <- RANN::nn2(co[, 1:2], k = k_neighbors + 1)$nn.idx[, -1, drop = FALSE]
  h <- rowSums(matrix(co$Cluster[nn], nrow(co)) == co$Cluster) / k_neighbors
  .compute_cluster_boundaries(co[h >= neighbor_homogeneity, ], co, extent, unique(co$Cluster),
                              grid_size, bandwidth, coverage, NULL, merge_threshold,
                              min_territory_width, padding, min_piece_fraction, TRUE)$polygons
}

#' Add custom regions to Seurat metadata
#'
#' Writes the labels from \code{SelectOverlayRegions()} (or a named list of cell names) into a
#' metadata column, so the new populations can be used in DimPlot, FindMarkers, etc. Cells outside
#' every region get \code{base_column}'s label if given, otherwise NA. Where regions overlap, the
#' region listed later wins.
#'
#' @param object A Seurat object.
#' @param regions \code{SelectOverlayRegions()} output, a named list of cell names, or a polygon
#'   data frame (Label, Dim_1, Dim_2; requires \code{reduction}).
#' @param column Character. Name of the new metadata column. Default is "custom_regions".
#' @param base_column Character or NULL. Existing column to copy labels from for cells outside the
#'   regions, e.g. "DK_annotation". Default is NULL.
#' @param reduction Character. Only needed for a polygon data frame. Default is "umap".
#' @return The Seurat object with the new column.
#' @export
#'
#' @examples
#' \dontrun{
#' regions <- readRDS("alasdir_custom_regions.rds")   # from SelectOverlayRegions()
#'
#' # New column: region labels, NA for every other cell
#' alasdir <- AddRegionsToMetadata(alasdir, regions, column = "custom_regions")
#' table(alasdir$custom_regions, useNA = "ifany")
#'
#' # New column that keeps DK_annotation and overwrites only the selected cells,
#' # i.e. an annotation that includes the new minor populations
#' alasdir <- AddRegionsToMetadata(alasdir, regions,
#'                                 column = "DK_annotation_refined",
#'                                 base_column = "DK_annotation")
#' DimPlot(alasdir, group.by = "DK_annotation_refined", label = TRUE)
#'
#' # Use the refined annotation downstream, e.g. markers of a new population vs its parent
#' Idents(alasdir) <- "DK_annotation_refined"
#' markers <- FindMarkers(alasdir, ident.1 = "Mki67hi AM", ident.2 = "AM")
#'
#' # Plot it: the new populations now get automatic outlines like any other cluster
#' FeaturePlotOverlay(alasdir, features = "IL1R1",
#'                         group_column = "DK_annotation_refined", split.by = "TB")
#'
#' # Cell names from Seurat's CellSelector work too (wrap them in a named list)
#' sel <- CellSelector(DimPlot(alasdir, group.by = "DK_annotation"))
#' alasdir <- AddRegionsToMetadata(alasdir, list("Il1r1hi B" = sel),
#'                                 column = "DK_annotation_refined",
#'                                 base_column = "DK_annotation_refined")
#'
#' # Or define a region by polygon corners on the UMAP
#' poly <- data.frame(Label = "B core",
#'                    Dim_1 = c(1.5, 4.5, 4.5, 1.5),
#'                    Dim_2 = c(11, 11, 13, 13))
#' alasdir <- AddRegionsToMetadata(alasdir, poly, column = "b_core", reduction = "umap")
#' }
AddRegionsToMetadata <- function(object, regions, column = "custom_regions",
                                 base_column = NULL, reduction = "umap") {
  emb <- Seurat::Embeddings(object, reduction = reduction)
  dims <- if (inherits(regions, "overlay_regions") && !is.null(regions$dims)) regions$dims else c(1, 2)
  coords <- data.frame(Dim_1 = emb[, dims[1]], Dim_2 = emb[, dims[2]], row.names = rownames(emb))
  cells <- .resolve_custom_regions(regions, coords)
  lab <- if (is.null(base_column)) {
    rep(NA_character_, ncol(object))
  } else {
    as.character(object@meta.data[, base_column])
  }
  names(lab) <- colnames(object)
  for (nm in names(cells)) lab[cells[[nm]]] <- nm
  object[[column]] <- lab
  object
}


# Column names used inside ggplot2::aes(); declared so R CMD check does not flag them
utils::globalVariables(c("Dim_1", "Dim_2", "Cluster", "Piece"))

#' Deprecated: use FeaturePlotOverlay
#'
#' \code{FeaturePlotWithOverlays()} was renamed to \code{FeaturePlotOverlay()}. This alias calls
#' \code{FeaturePlotOverlay()} with the same arguments and will be removed in a future version.
#'
#' @param ... Arguments passed to \code{FeaturePlotOverlay()}.
#' @return See \code{FeaturePlotOverlay()}.
#' @export
#' @keywords internal
FeaturePlotWithOverlays <- function(...) {
  .Deprecated("FeaturePlotOverlay", package = "SeuratOverlay",
              msg = "FeaturePlotWithOverlays() has been renamed to FeaturePlotOverlay(); the old name will be removed in a future version.")
  FeaturePlotOverlay(...)
}
