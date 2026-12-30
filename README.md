## Methodology

### 1. Study region

The analysis is restricted to the **North Eastern Himalayan region** of India, defined using the biogeographic classification adopted by the National Mission on Himalayan Studies (NMHS; Rodgers & Panwar, 1988; Rodgers et al., 2000, Wildlife Institute of India). Three biogeographic provinces are combined to represent the whole Northeast:

| Zone | Province | % of India's area | Major biome representation |
|---|---|---:|---|
| The Himalaya | 2D: East Himalaya | 2.5 | Alpine, Temperate, Sub-Tropical |
| Northeast India | 9A: Brahmaputra Valley | 2.0 | Tropical Evergreen Forest, Very Moist Sal Forest, Tropical Grasslands |
| Northeast India | 9B: Northeast Hills | 3.2 | Tropical Evergreen, Tropical Moist Deciduous, Subtropical, Montane Temperate, Wetlands |
| | **Combined study region** | **7.7** | |

The three provinces are dissolved into a single boundary polygon (EPSG:4326) that defines the study area for every later step.

### 2. Data source

Forest-loss information comes from the **Hansen et al. Global Forest Change** product (`UMD/hansen/global_forest_change_2025_v1_13`, 30 m resolution), accessed through Google Earth Engine with Python (`ee`, `geemap`). Four bands are used:

- `treecover2000`: percent canopy cover in the year 2000 (baseline)
- `loss`: binary stand-replacement disturbance, 2001 to 2025
- `lossyear`: year of loss, coded 1 to 25 (1 = 2001, 25 = 2025)
- `datamask`: valid-data mask (land pixels only)

### 3. Baseline forest definition

Forest is defined as pixels with `treecover2000 ≥ 10 %` and `datamask == 1`. The 10 % canopy threshold follows the Forest Survey of India definition of forest cover and replaces the stricter 25 % threshold used in some global studies. Loss is counted **only where baseline forest existed**, so grassland, cropland and non-forest pixels never contribute.

Hansen "loss" records stand-replacement disturbance. It includes harvest, shifting cultivation, fire, landslides and infrastructure clearing, and is therefore a measure of forest disturbance, not necessarily permanent deforestation. This matters in the Northeast, where shifting cultivation (jhum) produces loss that is followed by regrowth.

### 4. Spatial unit: 2.5 km analysis grid

A regular square grid is generated over the study region at **2.5 km × 2.5 km** resolution.

- Grid construction uses a custom **Lambert Azimuthal Equal-Area** projection centred on the region, so every cell has the same true area (6.25 km²) regardless of latitude. The grid is then reprojected to WGS84.
- A cell is assigned to the region if its **centroid falls inside** the boundary, so each cell is counted once and border cells are not double-counted.
- Every cell receives a unique `Cell_ID` (format `G25_xxxxxx`).
- The result is **40,559 cells**, covering approximately 253,500 km², consistent with the 7.7 % share of India's area in the table above.

The 2.5 km scale follows the empirical scale-selection approach of Harris et al., who tested multiple bin sizes before adopting 2.5 km. It is fine enough to resolve local clustering in the fragmented hill landscapes of the Northeast and coarse enough to give each cell a meaningful annual loss total.

### 5. Annual forest-loss observations

For each year from 2001 to 2025, the following is computed per cell in Earth Engine:

1. Select pixels where `lossyear == year − 2000`.
2. Keep only pixels inside the baseline forest mask.
3. Convert each pixel to hectares using `ee.Image.pixelArea() / 10,000`.
4. Sum the hectares within each 2.5 km cell at the native 30 m scale (`reduceRegions`, sum reducer, `tileScale = 8`).

To remain within Earth Engine request limits, the grid is processed in **chunks of 3,000 cells, one year at a time**. Each (year, chunk) is exported to Google Drive as a CSV, and chunks are merged locally into one file per year.

### 6. Space-time data structure

The 25 annual files are combined into a **Cell × Year table** with one row per cell and one column per year (`Cell_ID | 2001 | ... | 2025`). The values are forest-loss hectares and are not altered. The table is checked for duplicate `Cell_ID`s and for a complete cell and year set, giving 40,559 cells × 25 years = **1,013,975 cell-year observations**.

### 7. Spatial weights

Spatial relationships between cells are encoded with a **Queen contiguity** weights matrix: two cells are neighbours if they share an edge or a corner, so each interior cell has eight neighbours. Queen contiguity suits a regular grid because it treats all adjacent cells, including diagonals, as part of the local neighbourhood.

- Cells are included in their own neighbourhood by explicitly setting the diagonal weight to 1, which is required for the **Gi\*** statistic (as opposed to Gi).
- Weights are then **row-standardised** so the weights in each row sum to 1.
- The weights object is built once and cached to disk for reuse.
- Cells with no neighbours (islands) are counted and reported before analysis.

### 8. Getis-Ord Gi\* hot spot statistic

Gi\* is calculated **independently for each of the 25 years** using the same fixed weights matrix:

$$
G_i^* = \frac{\sum_{j} w_{ij} x_j - \bar{X}\sum_{j} w_{ij}}{S\sqrt{\dfrac{n\sum_{j} w_{ij}^2 - \left(\sum_{j} w_{ij}\right)^2}{n-1}}}
$$

where *x<sub>j</sub>* is forest loss (ha) in cell *j*, *w<sub>ij</sub>* the spatial weight between cells *i* and *j* (including *i* itself), *n* the number of cells, X̄ the mean loss across all cells and *S* the standard deviation of loss across all cells.

For every cell and year the analysis stores:

- `Gi_star_z`: the standardised z-score
- `Gi_star_p_sim`: the pseudo p-value from **999 conditional permutations**, which does not assume normality and suits the heavily zero-inflated, right-skewed loss data
- `Gi_star_p_norm`: the analytical normal-approximation p-value

The smallest resolvable simulated p-value with 999 permutations is 0.001.

A cell-year is classified as a **hot spot** only when the z-score and the simulated p-value agree:

| Class | Condition |
|---|---|
| Hot Spot, 99 % confidence | z > 2.58 and p ≤ 0.01 |
| Hot Spot, 95 % confidence | z > 1.96 and p ≤ 0.05 |
| Not significant | otherwise |

For the emerging hot spot analysis, a cell-year is **"hot" when it is a hot spot at 95 % or 99 % confidence**. This produces an annual Hot / Not-Hot sequence of 25 values per cell. 

### 9. Temporal trend: Mann-Kendall test

To test whether the intensity of clustering rises or falls over time, a **Mann-Kendall trend test** is applied to each cell's 25-year sequence of **Gi\* z-scores** (not raw loss hectares), so the trend describes the strength of the spatial cluster rather than the amount of loss in the cell itself.

- The test statistic *S* sums the signs of all pairwise differences between later and earlier years, its variance is corrected for ties, and the standardised statistic *Z* is tested two-sided at α = 0.05.
- For each cell the trend direction (increasing, decreasing or no trend), significance flag, p-value, Z, Kendall's τ, *S*, Var(*S*) and the Sen's slope are recorded.
- A **lag-1 temporal autocorrelation** diagnostic is computed for every cell (|r| > 2/√n ≈ 0.40 flags substantial autocorrelation) and saved for reference. **The ordinary Mann-Kendall test is applied to all cells.**

### 10. Emerging Hot Spot classification

The annual hot-spot history and the Mann-Kendall result are combined into a single category per cell. Five per-cell quantities are derived from the 25-year Hot / Not-Hot sequence:

- **Total hot years** and **hot-year frequency** (total hot years ÷ 25)
- **Final-year status** (hot or not in 2025)
- **Trailing run length**: the number of consecutive hot years ending in 2025
- **Ever cold**: whether the cell was a significant cold spot in any year

Categories are assigned with the following rules, evaluated in priority order (the first rule that matches is used). A frequency of ≥ 90 % corresponds to at least 23 of 25 years.

| Category | Rule |
|---|---|
| **New** | Hot in the final year and hot in exactly one year (the final year) |
| **Consecutive** | An uninterrupted run of ≥ 2 hot years ending in the final year, no earlier hot years, and < 90 % hot overall |
| **Intensifying** | ≥ 90 % hot, hot in the final year, and a significant **increasing** Gi\* trend |
| **Persistent** | ≥ 90 % hot, hot in the final year, and no significant trend |
| **Diminishing** | ≥ 90 % hot, hot in the final year, and a significant **decreasing** Gi\* trend |
| **Historical** | ≥ 90 % hot, but **not** hot in the final year |
| **Sporadic** | < 90 % hot, hot at some point, and never a significant cold spot |
| **Oscillating** | Hot in the final year, a significant cold spot in at least one earlier year, and < 90 % hot |
| **No Pattern Detected** | All remaining cells (including cells never hot) |

### 11. Outputs

For each cell the final table holds the total 2001-2025 loss, the baseline forest area, loss as a percentage of baseline, total hot years, hot-year frequency, final-year status, Mann-Kendall statistics, the EHA category and centroid coordinates. A long-format Cell × Year table (loss, Gi\* z-score, p-values and hot flag) and a GeoPackage that joins every attribute to the cell geometry.

### 12. Software

Python 3.12 with `earthengine-api`, `geemap`, `geopandas`, `pandas`, `numpy`, `shapely`, `pyproj`, `libpysal`, `esda` (Getis-Ord Gi\*), `pymannkendall` and `matplotlib`.

---

## Results

### Study area and data

The North Eastern Himalayan region (provinces 2D, 9A and 9B) was divided into **40,559 cells** of 2.5 km, observed over **25 years (2001–2025)**, giving **1,013,975 cell-year observations**. Gi\* was computed for every cell in every year, and every cell received a Mann-Kendall result and an EHA category.

### Emerging Hot Spot categories

| EHA category | Cells | Share of region |
|---|---:|---:|
| No Pattern Detected | 29,220 | 72.0 % |
| Sporadic Hot Spot | 10,793 | 26.6 % |
| Consecutive Hot Spot | 303 | 0.7 % |
| New Hot Spot | 243 | 0.6 % |
| Intensifying Hot Spot | 0 | 0 % |
| Persistent Hot Spot | 0 | 0 % |
| Diminishing Hot Spot | 0 | 0 % |
| Historical Hot Spot | 0 | 0 % |
| Oscillating Hot Spot | 0 | 0 % |
| **Total** | **40,559** | **100 %** |

![Emerging Hot Spot Analysis of forest loss in North East India, 2001–2025](outputs/northeast/ne_eha_final_map.png)

### Key findings

- **Hot spots are widespread but intermittent.** **11,339 cells (28.0 %)** were a statistically significant forest-loss hot spot (95 % or 99 % confidence) in at least one year between 2001 and 2025. The other 72.0 % never formed a significant cluster.
- **Sporadic hot spots dominate.** They account for 10,793 cells, which is 95 % of all hot-spot cells. Their hot spot status switches on and off across years and never reaches the 90 % frequency threshold, so forest-loss clustering moves across the landscape.
- **Recent and short-run clusters are rare.** 303 cells (Consecutive) are in an uninterrupted run of hot years that extends to 2025, and 243 cells (New) became a hot spot for the first time in the final year. Together these 546 cells (1.3 % of the region) mark where clustering is most recent.
- **No long-term entrenched hot spots.** No cell was hot in 23 or more of the 25 years, with the highest observed frequency at 20 years (80 %). Consequently the Intensifying, Persistent, Diminishing and Historical categories are empty, and no cell showed a significant strengthening or weakening of its Gi\* trend that qualified for these classes.
- **No oscillating cells.** No hot-in-2025 cell with earlier significant cold-spot history was detected, so forest loss in the region shows clusters of high loss but no significant clusters of unusually low loss that later turn into hot spots.

### Output files

| File | Content |
|---|---|
| `outputs/northeast/ne_eha_final_table.csv` | One row per cell: loss totals, baseline forest, hot-year metrics, Mann-Kendall results, EHA category, centroid coordinates |
| `outputs/northeast/ne_cell_year_long.csv` | Cell × Year table: annual loss, Gi\* z-score, p-values, hot flag (1,013,975 rows) |
| `outputs/northeast/ne_eha_classification.gpkg` | GeoPackage (layer `NE_EHA`) for mapping in QGIS |
| `outputs/northeast/ne_eha_final_map.png` | Final categorical EHA map |
