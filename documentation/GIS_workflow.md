# GIS workflow and result definitions

Spatial analyses used ArcGIS Pro 3.6.2 (Esri) and Python graph-search scripts. The following workflow describes the methods, input specifications and numerical outputs corresponding to manuscript Tables 2–10 and Supplementary Tables S1–S8.

## 1. Baseline inputs and ArcGIS routes

- Terrain: SRTM v4.1, 3 arc-second (~90 m) source DEM. Analysis CRS: WGS 84 / UTM zone 48N (EPSG:32648); projected cell spacing approximately 101.855 m. The exported masked B0 raster used for graph searches has 9,422 columns and 10,285 rows, single-band float32. Actual X and Y spacing is read from the raster (101.854998373346 and 101.85499837334599 m in the R0 QA output). NoData and nonpositive resistance are excluded from the graph.
- Six reclassified relative-cost rasters: river proximity R, slope S, vegetation V, elevation E, aspect A and land-surface curvature L. Original class definitions are in Supplementary Tables S2–S7. The river proximity classes are based on the FAT5000 network (flow-accumulation threshold of 5,000 cells; `StreamFeature_5000.shp`). Use the derived FAT5000 river network as the reference input for RX5 and G1.
- AHP: column-normalise the reciprocal pairwise-comparison matrix (manuscript Table 3), then average each row. The reported CR is 0.0787404334 (RI=1.24). The rounded weights used for the relative resistance surface are those in Eq. (2):

  `B0 = 0.371*R + 0.288*S + 0.154*V + 0.098*E + 0.042*A + 0.047*L`

  Scores are dimensionless relative modelling values, not measured walking-time or energy ratios. Preserve the original projected grid, NoData mask and endpoint features. Do not reproject classified scores with interpolating resampling when preparing an equivalent grid.
- Regional B0: ArcGIS Pro **Optimal Region Connections**, ten site points (`StudySites_10`), original `B0_CostSurface_AHP` cost raster, no additional feature barriers, Geodesic distance method and Generate connections within regions. Outputs: the minimum spanning tree (nine links) and neighbouring least-cost connections.
- Pairwise B0 and RX5: use the original ArcGIS least-cost route workflow (Distance Accumulation with the applicable source and cost surface, and output back-direction raster, followed by Optimal Path As Line using the destination, accumulated-distance raster and matching back-direction raster). Use the original endpoint geometries. The ArcGIS B0 route lengths are the references for RX5 and S−/S+; G1 comparisons use the independently solved E0 control.

Use `B0_CostSurface_AHP` for the ArcGIS analyses and `B0_CostSurface_AHP_Masked.tif` for the Python graph searches. These are distinct raster products; use the corresponding reference raster for each analysis.

### RX5: Absolute river barriers

RX5 uses the FAT5000 river polylines (`StreamFeature_5000`) as the barrier input to Distance Accumulation while retaining the B0 cost surface.

#### Distance Accumulation

| Parameter | Setting |
|---|---|
| Source | Fujiamen or Dalijiaping |
| Cost raster | `B0_CostSurface_AHP` |
| Input barriers | FAT5000 river polylines |
| Surface, vertical and horizontal rasters | None |
| Distance method | GEODESIC |
| Output CRS | EPSG:32648 |
| Cell size | Referenced to `B0_CostSurface_AHP` |
| Processing extent | Esri:102026 (Asia North Equidistant Conic) |
| Extent bounds (xmin, ymin, xmax, ymax; m) | 309342.707437814, -186811.682989476, 1299722.46607356, 947485.522226718 |

The extent and cell-size reference are shared with the slope sensitivity runs (Section 3). Back-direction rasters are generated for both pairs. Extent coordinates are expressed in Esri:102026 rather than the output CRS.

#### Optimal Path As Line

Routes are extracted using the corresponding distance accumulation and back-direction rasters.

| Parameter | Setting |
|---|---|
| Destination | Xishanping or Yingpanshan, respectively |
| Destination field | OBJECTID |
| Path type | EACH_ZONE |
| Create network paths | DESTINATIONS_TO_SOURCES |

## 2. Finite river-crossing model (G1)

For each pair, supply these files to `R_Crossing/<pair>/input/` in the experiment workspace. All are EPSG:32648. Shapefiles require their associated `.shp`, `.shx`, `.dbf` and `.prj` components.

| Input | FJM_XSP | DLJP_YPS |
|---|---|---|
| Cost raster | `B0_CostSurface_AHP_Masked.tif` | same |
| River lines | `StreamFeature_5000.shp` | same |
| Source (one point) | `Fujiamen_UTM48N.shp` | `Dalijiaping_UTM48N.shp` |
| Destination (one point) | `Xishanping_UTM48N.shp` | `Yingpanshan_UTM48N.shp` |

Input points were projected to UTM before running the graph scripts. Each endpoint is mapped to its containing raster cell. The exported path connects cell centres. R0 checks FJM–XSP input spatial references, grid spacing, endpoint costs and window validity, and runs a zero-penalty Dijkstra search. G1 computes E0 independently for both pairs.

G1 uses a locally bounded implicit eight-neighbour graph. The cost of a transition from cell u to v is `0.5*(C0[u]+C0[v])*d(u,v) + kappa*I(u,v)`, where d is the Euclidean step distance in metres computed from actual X/Y spacing; I is a binary flag. Diagonal moves require both orthogonal neighbours to be valid. The graph is symmetric and is solved with Dijkstra's algorithm (heap-based priority queue).

The local drainage polylines are intersected with the search rectangle and rasterised via Polyline To Raster (`MAXIMUM_LENGTH`, RID field, no priority field), at `min(dx,dy)/4` spacing (about 25.464 m). Four undirected edge orientations are precomputed. Nine points at fractional positions 0.05 to 0.95 inclusive are sampled along each cell-centre edge; the flag is 1 if any sampled point falls in a river-occupied fine cell, and 0 otherwise. Multiple occupied samples on one edge still yield a single surcharge. Flagged edges represent raster-based approximations of river intersections, including repeated intersections with the same watercourse and possible near-parallel contacts. Sampling may omit some intersections. The count measures flagged graph transitions rather than distinct opposite-bank crossings.

The penalty is `kappa = 3.10 * equivalent_distance_m`. The reference resistance 3.10 is the rounded B0 mean. Equivalent distances 0, 1,000 and 5,000 m give kappa = 0, 3,100 and 15,500 relative-cost-metres per flagged edge. G1 keeps the river proximity criterion in the background B0 surface.

Local search windows use margins of 30 km for FJM–XSP and 20 km for DLJP–YPS around the endpoint bounding boxes, clipped to the raster. The study windows contained 755 × 1,334 and 2,339 × 1,479 cells, respectively, with all cells valid. The route is flagged if it comes within two cells of an artificial window boundary; none of the six archived G1 paths was flagged. The maximum window sizes are 2,000,000 and 8,500,000 cells, respectively. Route optimisation is performed within the defined search window. R0 starts at 30 km and can expand the window by a factor of 1.7, with at most six search attempts and a maximum of 12,000,000 cells per window.

G1 creates `G1_LCP_<pair>_E0.shp`, `G1_LCP_<pair>_E1000.shp` and `G1_LCP_<pair>_E5000.shp` in `output/` and `G1_<pair>.csv` / `G1_<pair>.json` under `debug/`. `river_temp.gdb` is a temporary workspace. R0 creates `R0_LCP_FJM_XSP.shp` and QA reports in the corresponding workspace. No original input is edited.

## 3. Controlled slope-score sensitivity

Use the baseline slope-score raster S0 employed in the AHP cost surface, not the continuous slope-in-degrees raster. Reclassify its existing score values to S− and S+ using the lookup in manuscript Table 5. The original slope bands and other environmental scores remain fixed.

| Original slope interval (degrees) | S0 | S− | S+ |
|---|---:|---:|---:|
| 0–6 | 1 | 1 | 1 |
| 6–15 | 2 | 2 | 3 |
| 15–25 | 3 | 3 | 4 |
| 25–35 | 4 | 4 | 6 |
| 35–45 | 5 | 4 | 7 |
| 45–55 | 6 | 5 | 8 |
| 55–65 | 7 | 6 | 11 |
| >65 | 10 | 7 | 12 |

Use Reclassify on the original score values (not new class breaks); preserve NoData. Name the two outputs `Sminus_SlopeScore.tif` and `Splus_SlopeScore.tif`. S+ scores 11 and 12 are not capped or rescaled. Using Raster Calculator, construct each surface by the slope-difference method (Eq. 5):

```text
"B0_CostSurface_AHP" + 0.288 * ("Sminus_SlopeScore" - "S0")
"B0_CostSurface_AHP" + 0.288 * ("Splus_SlopeScore"  - "S0")
```

Here `S0` is a placeholder for the original slope-score layer, not a supplied filename. Name the outputs `Sminus_CostSurface_AHP.tif` and `Splus_CostSurface_AHP.tif`. Retain B0 cell alignment, extent and valid domain; check that the adjusted rasters differ only by the weighted slope-score difference. For each adjusted cost surface, calculate the two pairwise routes using Distance Accumulation and Optimal Path As Line in ArcGIS Pro, without additional river barriers or crossing penalties.

### Slope Distance Accumulation settings

The four slope runs used the following Distance Accumulation settings, with the source site and cost raster specified for each pair and scenario.

| Parameter | Setting |
|---|---|
| Source | `B0_Source_Fujiamen` or `B0_Source_Dalijiaping` |
| Cost raster | Sminus or Splus cost surface |
| Distance method | GEODESIC |
| Output CRS | EPSG:32648 |
| Cell size | Referenced to B0_CostSurface_AHP |
| Processing extent | Fixed across all four runs; Esri:102026 (Asia North Equidistant Conic) |
| Extent bounds (xmin, ymin, xmax, ymax; m) | 309342.707437814, -186811.682989476, 1299722.46607356, 947485.522226718 |
| Additional barriers, surface, vertical and horizontal rasters | None |

Back-direction rasters were generated for each run. Extent coordinates are expressed in Esri:102026 rather than the output CRS. For RX5 and slope Distance Accumulation, the recorded environment settings comprise output CRS, extent and cell-size reference; no explicit Snap Raster or Mask setting is documented.

### Optimal Path As Line

Routes are extracted using the scenario-specific distance accumulation and back-direction rasters, with the following settings:

| Parameter | Setting |
|---|---|
| Destination | Xishanping or Yingpanshan, respectively |
| Destination field | OBJECTID |
| Path type | EACH_ZONE |
| Create network paths | DESTINATIONS_TO_SOURCES |

The slope stability script reads the following six single-route polyline feature classes from `case_study.gdb` (or the geodatabase specified by `JAMT_SOURCE_GDB`). Use EPSG:32648. Name the input working copies as shown (use `DLJP_YPS` in place of `DJP_YPS` where the latter occurs in local feature-class names):

| Pair | B0 | S− | S+ |
|---|---|---|---|
| FJM_XSP | `B0_LCP_FJM_XSP` | `Sminus_LCP_FJM_XSP` | `Splus_LCP_FJM_XSP` |
| DLJP_YPS | `B0_LCP_DLJP_YPS` | `Sminus_LCP_DLJP_YPS` | `Splus_LCP_DLJP_YPS` |

## 4. Route similarity and corridor recurrence

Both corridor scripts apply the same method independently to two three-scenario families: G1 (E0, E1000, E5000) and slope (B0, S−, S+). RX5 is not included. Use planar buffers of radius 300, 1,000 and 3,000 m (FULL, ROUND, ALL dissolve). The manuscript maps use the intermediate 1,000 m radius; the other two scales are included in the statistics. The buffer radii define the spatial scales of corridor analysis.

For each pair of routes A and B, Pairwise Clip calculates the length of A inside the buffer of B and vice versa. Divide each clipped length by its full route length (cap numerical excess at 1), then take the arithmetic mean (Eq. 6). The resulting metric measures symmetric length-based spatial agreement within the specified buffer radius; a value of 1 indicates mutual containment within the buffers.

Union overlays the three dissolved buffers (`ALL`, `NO_GAPS`), with the three input FID fields indicating coverage. `N_SCENARIOS` is the count of nonnegative input FIDs; zero-coverage gap polygons are removed. Sum projected polygon areas in km² for coverage counts 1, 2 and 3 (Eq. 7). Triple coverage as a percentage of union area is `100*A3/(A1+A2+A3)` (Eq. 8). Corridor recurrence quantifies spatial agreement across the specified modelling scenarios, rather than a probability of past travel. Geometry products are written to `R_Crossing/Corridor_Stability/G1_Stability.gdb` and `Slope_Stability/S_Stability.gdb`. The corresponding `*_Frequency_1000m` feature classes support Figs. 7–8.

## 5. Archived numerical results

| File | Contents / manuscript correspondence |
|---|---|
| `R0_QA_FJM_XSP.csv` | FJM–XSP zero-penalty input and search diagnostics; cost and length agree with G1 E0. Both G1 models include an E0 control. |
| `G1_FJM_XSP.csv`, `G1_DLJP_YPS.csv` | G1 three-scenario outputs for each pair (Table 7). `length_m` is the exported polyline's projected length; `base_cost`, `total_cost` are relative-cost-metres, with total = base + kappa × crossing_edges. `crossing_edges` counts flagged transitions; `visited_nodes` is the number of settled nodes; `near_window_boundary` is the local-domain diagnostic. The `output` field is a relative workspace identifier, not a distributed geometry file. |
| `G1_Buffer_Overlap.csv`, `S_Corridor_Overlap.csv` | Table 9. Each file has 18 rows (two pairs × three radii × three unordered scenario comparisons). `length_a_m`, `length_b_m` are line lengths; the two `fraction_*` columns and `symmetric_overlap` are fractions, not percentages. |
| `G1_Frequency_Areas.csv`, `S_Corridor_Frequency_Areas.csv` | Table 10. Each has 18 rows (two pairs × three radii × three coverage counts). `area_km2` is the summed area covered by exactly `number_of_scenarios` buffers; the union is their sum. |
| `route_lengths.csv` | ArcGIS B0, RX5, S− and S+ for each pair (Tables 6 and 8). B0 and slope lengths are from the slope overlap CSV; RX5 lengths are transcribed from the original ArcGIS Shape_Length attribute tables. Percentage changes are calculated against ArcGIS B0. G1 lengths remain in their separate result files. |
