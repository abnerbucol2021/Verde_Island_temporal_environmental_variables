# Verde Island historical marine-environmental analysis
Abner Bucol | Single-site workflow | 13.57224° N, 121.08587° E | 80 km

## Purpose and scope
Re-run the final historical analysis from the earlier *Compare Marine Variables Philippines* workflow, but for Verde Island (Isla Verde, Verde Island Passage) only. No other site's results enter the analysis. The previous project remains read-only. The primary historical comparison is **1900–1919 vs 1999–2018**, with annual trajectories from 1900 through 2018 inclusive (119 years), the same windows as the previous workflow. The late period is a contemporary-era baseline, not a measurement in 2026.

The original source scripts and archived inputs are from the author's [public project](https://github.com/abnerbucol2021/temporal_environmental_data), commit ed43b77aabd78bbef275a6b95fce251abd33e4b4. Their original results at the three locations were reproduced to the displayed precision as a regression check before generating the single-site results. No cross-site ranking, cross-site standardization, radar comparison, or composite pressure index is included here.

## Run on Windows
Extract the ZIP contents into `D:\Verde_Island_temporal_environmental_variables` so that the project is at `D:\Verde_Island_temporal_environmental_variables\Verde_Island_80km`. The output directories supplied contain the computed results; no rerun is necessary to view them. You can reproduce the analysis in your existing Conda environment:

```powershell
conda activate temporal_env
Set-Location 'D:\Verde_Island_temporal_environmental_variables\Verde_Island_80km'
python .\scripts\run_verde.py --source 'D:\temporal_environmental_data' --stage historical
python .\scripts\run_verde.py --source 'D:\temporal_environmental_data' --stage bathymetry
python .\scripts\run_verde.py --source 'D:\temporal_environmental_data' --stage atlas
```

Or use `--stage all` to run all three stages. Output defaults to the new project folder (the parent of scripts), so nothing is written in the old project. For a separate run directory, supply `--out 'D:\Verde_Island_temporal_environmental_variables\Verde_Island_80km_rerun'`. Re-running a stage in the **same** output folder overwrites that stage's output files; inspect `07_logs/run_status_<stage>.json` and terminal output before interpreting any outputs. An unsuccessful stage is explicitly reported and the command returns nonzero.

If dependencies are missing or incompatible, create a separate environment instead of altering your old one:
```powershell
conda create -n verde_temporal_env -c conda-forge python=3.12 numpy pandas xarray netcdf4 cftime geopandas shapely pyproj "rasterio>=1.4" requests matplotlib scipy
conda activate verde_temporal_env
```
Then repeat the commands above.

For Atlas, the WFS stage saves successful response tiles to the new project; rerunning uses the saved tiles and retrieves only missing ones. The script aborts on HTTP authorization errors, capped tiles that cannot be subdivided, or incomplete retrieval. It does not substitute zero area on error. The complete WFS merged snapshot is reused on subsequent runs, provided its successful tile coverage log is present. Exact duplicate polygons are removed; the remaining geometry is dissolved separately by class for area calculation and checked against the overall union. Residual numerical cross-class overlap (about 0.54 m² across 193 km²) is reported and accepted only below a strict tolerance; larger overlap aborts the analysis. The raw sums and corrections are recorded in atlas_overlap_QC.csv. If WFS is unavailable, download the official **benthic vector** layer for the whole AOI at [Allen Coral Atlas](https://allencoralatlas.org/), using the provided `00_metadata/Verde_Island_80km_buffer.geojson` polygon (not just Verde Island itself). Unzip the Atlas export and pass the path to its official GeoPackage, GeoJSON or shapefile (must contain class_name; verify coverage and CRS):
```powershell
python .\scripts\run_verde.py --source 'D:\temporal_environmental_data' --stage atlas --atlas-vector 'D:\Verde_Island_temporal_environmental_variables\Verde_Island_80km\01_raw\official_benthic_export.gpkg'
```
Do not reuse the old site-specific 70 km Atlas GeoPackages, which do not cover this location.

## Methods and interpretation
| Old scripts | Reimplemented stage | Method and interpretation |
| --- | --- | --- |
| 01 | historical | [NOAA ERSSTv5](https://psl.noaa.gov/data/gridded/data.noaa.ersst.v5.html), 2° monthly reconstructed SST, nearest complete valid ocean grid cell; annual arithmetic means of 12 monthly values. Nearest grid center 14°N, 122°E, 109.58 km away, hence not a local 80 km mean. Supplementary area-overlap weighted 2° grid-footprint sensitivity is explicitly labelled coarse; it does not create finer-resolution SST. |
| 04–06 | historical | ISIMIP3a histsoc 5-arcmin total-population, Haversine grid-cell-center inclusion within 80 km. Sum estimated persons across selected cells, not density. Annual historical reconstruction, not direct annual census and **not measured fishing effort**. |
| 16–18 | historical | ISIMIP3a histsoc 0.5° historical land-use fraction; each cell's category fraction times UTM grid-cell / circle intersection area, divided by total buffer area (includes land and sea). Cropland, irrigated/rainfed components, pasture, forest/natural, urban and agricultural (cropland + pasture). Percentage-point change for land categories; comparable to the original method. |
| 19–20 | historical | Single-site annual master, early and late means, raw and relative changes, descriptive linear and Sen slopes; baseline z scores relative to 1900–1919. No inferential independence assumption for autocorrelated annual reconstructions. No cross-site ranks, arbitrary index or causal inference. |
| 07–09 | bathymetry | NOAA ETOPO 2022 v1 15″ surface relief. Marine pixels have elevation <0; spherical cell area, Haversine 80 km inclusion, depth classes 0–10, 10–20, 20–30, 0–30, 0–50 m; 8-neighbor 0–30 m shallow patches. Depth and slope are **static geomorphological proxy**, not historical habitat quality. |
| 10–14 | atlas | [Allen Coral Atlas](https://allencoralatlas.org/resources/) WFS benthic polygons, adaptive tiling, feature-ID deduplication, projected clipping (UTM 51N), unique area/class composition (exact polygon deduplication and within-class dissolve), Shannon and Simpson diversity, Sand + Rubble mapped area; raster patch sensitivity at 100/250 m and 1/5/10 ha with eight-neighbor connectivity. Primary 100 m, ≥5 ha. The map is a contemporary snapshot and its coral/algae combined class is not live coral cover. Mapped class proportions are relative to mapped class-union area, not all marine area. The map-area QC correction is a deliberate improvement over the original ID-only deduplication; otherwise the same habitat-class and patch analysis approach is used. |
| 02–03 | not in final comparison | Only an early EN4 test existed in the archived project; the full 1900–2018 subsurface-temperature/salinity workflow was not in the final integrated dataset. No EN4 values are substituted or invented. |

Population and land-use trajectories are indirect proxies for changing human pressure; they cannot identify fishing intensity, catches, fishing mortality, pollution, or actual historical coral cover. ETOPO and ACA are not temporal proxies for 1900s coral cover. Do not interpret a difference in contemporary mapped habitat as observed temporal loss. The 80 km circle is not a political boundary or a marine-only domain. Early-versus-late changes should be presented as descriptive changes from reconstructed datasets.

## Outputs
- `00_metadata`: point and 80 km UTM buffer GeoJSON.
- `03_extracted`: monthly SST, annual SST/population/land use, historical master and 1900–1919 baseline z scores.
- `04_tables`: early–late comparison, SST sensitivity, land weights, bathymetry, and (if successful) ACA habitat composition and patch metrics.
- `05_figures`: PNG/PDF figures.
- `07_logs`: stage status and source manifest with SHA-256; Atlas coverage and provenance when successful.
- `scripts/run_verde.py`: portable single-site script, with three stage entry points. Does not download historic data again if available in original input folders.

Source versions/coverage are preserved from the original archived data. To compare with additional locations or extend to a later end year, use a separate project and re-evaluate all data source coverage.
