# Multiscale delineation of candidate residual-hill footprints from elevation data in western Kalimantan, Indonesia

**Faisal**  
*Junior Resource Geologist, AKA Geosains Consulting*  
*Correspondence: [Faisal@akgc.team](mailto:Faisal@akgc.team)*

## Abstract

The footprint of an elevated body depends on the spatial scale at which its surroundings are defined. We present a DEM-based method that delineates connected positive-relief regions at Gaussian background scales of 250, 500 and 1,000 m and reconciles alternatives through an overlap graph. Across five DEMNAS domains in western Kalimantan, the method returned 35,111 scale-specific footprints in 13,033 groups, with 8,317 eligible representatives. Supplied exploration and mining records intersected 4,370 footprints, from which a separate case selection yielded 772 representatives. Associated and unassociated alternatives had closely overlapping pooled slope distributions, with scale-specific median upper slopes of 6.1–6.2° and 6.0–6.3°, respectively. Their median areas differed at 8.3 and 4.0 ha. Comparing group representatives within tile, delineation scale and area band reduced relief differences, although differences persisted in Tiles 1 and 3. The terrain descriptors characterize the elevated bodies returned by the delineation and show limited separation of the exploration subset in the pooled distributions. Larger-object capture is consistent with the observed association pattern. Increasing the relief threshold from 5 to 8 m recovered 45.6% and 26.0% of baseline footprints at IoU ≥0.50 in the two sensitivity domains. Simulated 1–2 m elevation perturbations produced 95th-percentile changes of 2.47–4.28° in the middle-minus-upper slope contrast. We retain that contrast as a secondary description with quantified sensitivity. The inventory supports reproducible geomorphic comparison across recorded exploration contexts, while boundary fidelity and a residual-hill interpretation require independent assessment.

**Keywords** · Object-based geomorphometry, local relief, scale, DEMNAS, lateritic bauxite

## 1. Introduction

Lateritic bauxite forms through prolonged weathering and leaching of suitable parent rock. Broad, relatively stable surfaces and their erosional remnants can preserve weathered profiles, although drainage, lithology and landscape history affect the resulting distribution (Patterson, 1986). In Sompak, West Kalimantan, Winarno et al. (2023) documented lateritic bauxite derived from several parent lithologies and related occurrence to both rock characteristics and geomorphology. This motivates measuring local landform geometry in the region. A gently sloping upper surface above steeper middle terrain is a plausible form for a preserved remnant, and similar geometries can also arise on ridges, in mountain ranges or on modified ground.

An operational footprint makes it possible to compare landform extent, upper surfaces and surrounding relief using a consistent spatial unit. Available exploration records address different questions. Drill-hole and test-pit collars locate investigations. Resource outlines demarcate assessed areas, and mine outlines describe mapped disturbance. An intersection therefore establishes spatial association with recorded activity. The position of a geomorphic boundary requires independent evidence about the terrain itself.

Geographic object-based image analysis treats coherent regions and their context as units of analysis (Blaschke et al., 2014). Applications to terrain have shown that landform objects and their boundaries depend on the scale of segmentation and the terrain variables used (Drăguţ and Blaschke, 2006, Drăguţ and Eisank, 2011, Minár and Evans, 2008). Local relief models subtract a broader terrain surface to reveal smaller elevation anomalies (Hesse, 2010). Gaussian scale-space and multiscale topographic-position methods formalize how the neighbourhood used in a measurement changes the terrain that it describes (Lindeberg, 1998, Newman et al., 2022). For a connected elevated body, changing the background scale can move its boundary or connect it to its neighbours. Masked DEM cells and tile edges can also affect the estimated background.

We specify a reproducible combination of validity-weighted detrending, connected delineation and cross-scale reconciliation. The graph carries boundary alternatives forward and distinguishes groups that support one representative from those with incompatible geometry or limited terrain support. We report terrain descriptors for the full inventory and examine how exploration association changes the sampled distributions. Delineation uses elevation and fixed geometric rules before the supplied exploration records are overlaid. This establishes independence of footprint extraction from those records for the stated settings. Similarity between resulting subsets can describe consistency of the extraction, while formal equivalence and boundary fidelity require additional assessment. With no independent footprint reference for the study domains, we evaluate behaviour through parameter perturbation, simulated elevation error, cross-scale correspondence and grid harmonization. The case study uses five domains in western Kalimantan and supplies a reproducible inventory of candidate elevated bodies for geomorphic interpretation.

## 2. Study area and data

The supplied DEMs cover tropical terrain in western Kalimantan (Figure 1). Regional field studies describe bauxite developed on deeply weathered surfaces over more than one lithology. Local forest cover and disturbance can vary, and we did not assign a lithology, vegetation class or mining age to each footprint. DEMNAS integrates elevation data from IFSAR, TerraSAR-X and ALOS PALSAR with stereo-derived mass points. BIG specifies 0.27 arc-second nominal spacing and an EGM2008 vertical datum (Badan Informasi Geospasial, n.d.). The prepared DEM is the study surface. Acquisition dates and tile-specific vertical error were unavailable.

We analysed Tiles 1, 2, 3, merged 5–6 and 8 (Table 1). Tiles 4 and 7 were too narrow to accommodate the full support of the 1,000 m kernel. Footprint area, distance and raster measurements used the projected tile grids. Tile 5–6 used the archived 8 m grid, prepared by bilinear resampling from the approximately 8.326 m DEM. Other baseline grids kept their prepared spacing. Slope in degrees came from the Zevenbergen–Thorne method in SAGA GIS 9.13.0 (Zevenbergen and Thorne, 1987, Conrad et al., 2015), aligned to each DEM. Elevation supplied delineation and relief measurements. Slope supplied the within-footprint gradient measurements.

![Map of DEM domains and selected candidate footprints](figures/study_area.png)

**Figure 1.** Solid outlines denote analysed domains and dashed outlines denote narrow domains excluded from the three-scale inventory. Panels show evidence-selected representatives on hillshade. Orange outlines in merged Tile 5–6 mark the targeted range comparison.

**Table 1.** Terrain grids and supplied records. Full support is the area with complete Gaussian support at 1,000 m. A dash indicates that the layer was unavailable.

| Domain | UTM | Spacing (m) | Full support (km²) | Collars | Resource | Mine |
|---|---|---:|---:|---:|---:|---:|
| Tile 1 | 49N | 8.340 | 770.80 | 69 | 237 | — |
| Tile 2 | 49N | 8.340 | 3.36 | 694 | — | — |
| Tile 3 | 49S | 8.326 | 1,422.63 | 5,806 | 78 | 132 |
| Tile 5–6 | 49S | 8.000 | 2,434.91 | 4,975 | — | — |
| Tile 8 | 49S | 8.326 | 1,126.29 | 25,746 | — | — |

The project records contained 37,290 investigation collars. Supplied resource outlines mark areas assessed as prospective by a competent person, with reported investigation spacing below 200 m. Mine outlines mark mapped open-cast or disturbed areas. We used collar locations without assay or interval data. Evidence and DEM acquisition dates could not be aligned. Mine intersections therefore indicate possible surface modification, with its timing unresolved.

## 3. Methods

### 3.1 Mask-aware delineation

Let $z$ be DEM elevation, $M$ its finite-cell mask and $K_\sigma$ the Gaussian kernel normalized to unit mass and truncated at $3\sigma$ along each axis. We set invalid elevations to zero in $Mz$ and compute the weighted support $W_\sigma$, background $B_\sigma$ and relief $L_\sigma$:

$$
W_\sigma=K_\sigma*M,\qquad B_\sigma=\frac{K_\sigma*(Mz)}{W_\sigma},\qquad L_\sigma=z-B_\sigma. \tag{1}
$$

The Gaussian filter performs separable axis-wise convolution with zero padding. Converting $\sigma$ from metres to cells along each axis preserves the physical neighbourhood on the working grid. Dividing the weighted elevations by $W_\sigma$ estimates the local background from available cells. A support cutoff limits estimates near extensive missing data. We generated alternatives by applying the same criteria at $\sigma=250$, 500 and 1,000 m. These bandwidths span nested local-to-broad terrain contexts and define the support of the background.

We retained valid cells with $W_\sigma\geq0.8$ and $L_\sigma\geq5$ m. We kept the 5 m cutoff from the geometry pilot to carry the same operational definition of local relief across domains and scales. Requiring a 5 m excess filters out weak positive residuals. The pilot held the cutoff fixed without calibration against field boundaries or local DEM error. The 3, 8 and 10 m trials quantify sensitivity to that choice (Section 4.4).

Eight-connected regions smaller than $\lceil 10{,}000/(\Delta x\Delta y)\rceil$ cells were removed, where $\Delta x$ and $\Delta y$ are pixel spacings in metres. Polygonization used four-connected pieces grouped by their common raster-region identifier, allowing multipart footprints where cells were joined diagonally. The 1 ha cutoff sets mapping granularity. The footprints are connected components of the thresholded residual surface after support and area filtering. Their boundaries depend on the cutoff, background scale and DEM grid.

### 3.2 Reconciling alternative footprints

Let $n_i$ and $n_j$ be the sizes of two components on the same tile grid from different delineation scales, and let $n_{ij}$ be their shared cell count. An edge connects the components when $\max(n_{ij}/n_i,n_{ij}/n_j)\geq0.50$. This directional rule links an alternative largely contained within a larger candidate. Connected components of the edge graph form groups. Groups with multiple footprints at the same scale are potential splits or merges. For a group with one member per scale, every pair must overlap by at least 50% in both directions before it is eligible for representative selection. A qualifying singleton may also supply a representative.

Eligible footprints stayed away from the work edge, had full Gaussian support over at least 95% of their own cells and met the metric-specific support criteria. Where several qualified, we ranked them by their mean incident-edge intersection over union, $\mathrm{IoU}_{ij}=n_{ij}/(n_i+n_j-n_{ij})$. Ties favoured the scale closest to 500 m, then the smaller scale and the lower region identifier. The footprint-level stability fields record the number of scales in the group, the mean IoU of direct links, absence of a direct match, and split/merge or nonreciprocal-group flags. A group can span three scales through transitive links while its individual boundaries disagree.

The archived selections in merged Tile 5–6 also excluded an entire group if any member was one of the 13 manually confirmed 500 m range footprints or carried one of five provisional 500 m range flags. Together these 18 footprints belonged to 13 groups. This group exclusion applied to both representative selections and only in merged Tile 5–6. All alternatives in flagged groups remained in the delineated inventory. The 13 confirmed ranges were measured separately for the targeted descriptive comparison (Supplement S3).

### 3.3 Footprint measurements

We sampled finite elevation and aligned slope at cell centres inside each footprint $G$ and finite elevations in its exterior ring $R=\operatorname{buffer}(G,250\ \mathrm{m})\setminus G$. For percentile $Q_p$, we define ring relief $H_{250}$ and scaled elevation $u$ as follows.

$$
H_{250}=Q_{90}(z_G)-Q_{50}(z_R),\qquad u(x)=\frac{z(x)-Q_{05}(z_G)}{Q_{95}(z_G)-Q_{05}(z_G)}. \tag{2}
$$

Ring relief $H_{250}$, upper-zone slope $S_U$ and upper-zone gentleness $F_5$ describe the elevation and gradient of the delineated bodies. We retain $\Delta S$ as a secondary description of differences between elevation zones and interpret its magnitude and sign alongside the simulated perturbation results. $Q_{90}$ reduces dependence on individual summit cells while measuring upper elevation. $Q_{05}$ and $Q_{95}$ define a robust interior elevation range. The cutoffs 0.2 and 0.8 are fractions of that range. With $U=\{u\geq0.8\}$ and $V=\{0.2\leq u<0.8\}$, we compute upper slope $S_U$, middle-minus-upper slope contrast $\Delta S$ and the percentage $F_5$ of valid upper-zone cells with slope at most 5°.

$$
S_U=Q_{50}(s_U),\qquad \Delta S=Q_{50}(s_V)-S_U,\qquad F_5=100\,\frac{\#\{x\in U:s(x)\leq5^\circ\}}{\#\{x\in U:s(x)\ {\rm finite}\}}. \tag{3}
$$

Metrics required 80% jointly finite elevation and slope coverage in the footprint, 80% finite elevation coverage in the ring, unequal anchor elevations and at least 20 valid slope cells in each zone for complete terrain characterization. $H_{250}$ depends on the selected ring and surrounding terrain. $\Delta S$ compares two elevation zones and gives a summary of the slope profile. Plan-view diagnostics were projected area $A$, compactness $4\pi A/P^2$ for full perimeter $P$, elongation as the long-to-short side ratio of the minimum-area enclosing rectangle, and solidity $A/A_{\mathrm{hull}}$ using the convex hull. The plan-view measures characterize the inventory and help diagnose scale and evidence capture. The perimeter follows the cell edges inherited from raster delineation, including internal boundaries. Stair-step edges can inflate perimeter and lower computed compactness relative to a smooth boundary at the same area (McGarigal and Marks, 1995). Area, pixel support and segmentation can also covary with compactness and solidity, so we examine their differences within size bands.

### 3.4 Evidence association and comparison design

For each footprint, we counted collar records it covered, including boundary points, and computed union overlap areas $a_R$ and $a_D$ with resource and disturbance outlines, respectively. Overlap fractions $a_R/A$ and $a_D/A$ account for footprint size, and unioning polygons within each evidence type avoids double-counting. The archived association rule used $C$ collar records and area tolerance $\epsilon=10^{-6}$ m²:

$$
E=\mathbf{1}\{C>0\ \lor\ a_R>\epsilon\ \lor\ a_D>\epsilon\}. \tag{4}
$$

The numerical tolerance counts any resolvable polygon intersection. We recomputed association with minimum polygon overlaps of one grid cell and of $\max(\Delta x\Delta y,0.01A)$. Collars were unchanged in both variants. To assess size-related capture, we report the percentage of valid DEM area in the union of delineated footprints, the percentage of distinct collar coordinates over valid terrain covered by those footprints, and their ratio. We also report collar intersections by tile, scale and footprint area band. Collars are clustered by investigation design, so the ratio describes coverage relative to an area benchmark.

We compare all footprint alternatives by scale and recorded evidence status, with empirical cumulative distributions and medians and quartiles. Alternatives within a group can share terrain. A second comparison uses at most one eligible representative per group, selected before checking whether the chosen footprint intersects evidence. Its two comparison samples are those selected footprints that intersect evidence and those from groups with no associated footprint. Groups in which only a non-selected member intersects evidence are omitted from this comparison. Within each tile, Cliff’s $\delta=\Pr(X>Y)-\Pr(X<Y)$ describes the difference between the two distributions. We computed descriptive 95% bootstrap intervals using 999 resamples within tile and evidence stratum, one observation per group. Shared terrain between nearby groups can still contribute spatial dependence.

We added comparisons within the same tile, delineation scale and area band, using 1–<2, 2–<4, 4–<8, 8–<16, 16–<32, 32–<64, 64–<128 and ≥128 ha. Full-alternative and group-representative summaries are provided for each band. For a size-stratified effect estimate, we retain strata $k$ containing both associated and unassociated group representatives and calculate

$$
\delta_{\mathrm{strat}}=\sum_k w_k\delta_k,\qquad w_k=\frac{n_{A,k}}{\sum_j n_{A,j}},\qquad
\delta_k=\Pr(X_{A,k}>X_{N,k})-\Pr(X_{A,k}<X_{N,k}). \tag{5}
$$

The weights give the associated representatives' distribution across common-support strata. They are fixed in 999 bootstrap replicates, which resample representatives independently within stratum and association class. The resulting descriptive intervals condition on the selected strata and weights. Each group contributes one observation. Common-support counts and exclusions are reported with the tables, and an effect estimate for area itself records remaining within-band imbalance. This adjusts for the stated size categories and scale. Residual size variation within bands, clustered exploration and spatial dependence between nearby groups remain.

The separate case inventory requires direct evidence association for representative eligibility. To assess the effect of the Tile 5–6 range exclusion, we reran both representative selections on the existing groups and measurements with the confirmed and provisional range flags ignored. We compared the selected footprint IDs in the two runs.

### 3.5 Behaviour checks

**Parameter sensitivity.** We changed one factor at a time on Tiles 3 and 8. Using the baseline of 5 m relief, 1 ha, 0.80 support, 0.50 graph overlap and all three scales, we tested relief cutoffs of 3, 8 and 10 m, area cutoffs of 0.5, 2 and 5 ha, support of 0.70 and 0.90, graph overlap of 0.30 and 0.70, and sets omitting either 250 or 1,000 m. The perturbed graph used the variant overlap threshold for both edge creation and reciprocal compatibility. We compare counts, union area, pre-eligibility graph compatibility and the percentage of baseline footprints that have any same-scale variant match with IoU ≥0.50. For scale omission the recovery denominator includes the retained scales.

**Simulated vertical perturbations.** We selected one interior 4 km square in each of Tiles 3 and 8 with a surrounding 2 km processing halo. At the 500 m delineation scale the squares contained 13 and 9 baseline footprints wholly inside the evaluation squares with complete measurements. For each tile and amplitude, we added 20 realizations of spatially correlated Gaussian perturbations. We filtered independent standard normal deviations at 16 m Gaussian bandwidth and scaled the field to 1 or 2 m standard deviation on valid cells. Away from edges this corresponds to a nominal 32 m e-folding distance for covariance. The perturbations provide controlled scenarios (Wechsler and Kroll, 2006). No site-specific vertical error model was available.

For the perturbation and grid checks we recomputed slope as $\arctan[(d_x^2+d_y^2)^{1/2}]$ in degrees using central differences and complete finite cardinal neighbours. At interior cells with complete neighbours on a square grid, these central differences give the first derivatives of the Zevenbergen–Thorne (1987) polynomial at the cell centre. The checks require finite elevations at the centre and all four cardinal neighbours. We distinguished measurement changes for fixed footprints from segmentation effects after rerunning delineation. For redelineation, each baseline footprint was compared with its best same-scale match by IoU. We tabulate descriptor changes for matches with IoU ≥0.50 and complete measurements and report how often $\Delta S$ crossed zero between positive and nonpositive values on fixed footprints.

**Grid harmonization.** We remeasured the same 772 geometries with slope computed consistently on the native projected DEMs and on 8 m bilinearly resampled grids in the same local UTM zones. The former included the approximately 8.326 m source grid for merged Tile 5–6. We reran the three-scale delineation on 8 m grids for all five domains and also on the source grid for merged Tile 5–6. This estimates sensitivity to the spacing and interpolation change while retaining each local coordinate system.

**Implementation.** SciPy 1.16.0 provided Gaussian convolution, connected components and graph operations (Virtanen et al., 2020). Rasterio 1.3.6 handled raster I/O, projection, resampling and feature conversion (Gillies et al., 2023). The reproducibility files specify software and exact parameter settings.

## 4. Results

### 4.1 Inventory and cross-scale correspondence

We mapped 35,111 scale-specific footprints of candidate elevated bodies in 13,033 cross-scale groups. Applying the terrain-support and graph criteria before direct evidence selection yielded 8,317 eligible representatives. The 4,370 with a recorded intersection belonged to 1,346 groups. The representative rules yielded 772 evidence-associated representatives (Table 2). Of these, 607 had alternatives at multiple scales and 165 were single-scale candidates. Of the 574 associated groups without a selected representative, 412 were potential splits or merges, 132 had other boundary disagreements and 30 lacked adequate terrain support. Across the full inventory, 31,363 of 35,111 footprints had at least one direct match. The median of their footprint-level mean IoUs was 0.60. Groups spanning all three scales contained 25,422 footprints, and 2,002 groups showed a potential split or merge. An example of the 500 m delineation and evidence-associated footprints in the Tile 3 pilot area is shown in Supplement S4 (Figure S1).

**Table 2.** Counts by domain. Eligible representatives use the terrain and cross-scale selection rules before direct evidence association is required. Case representatives use the separate selection that requires direct association.

| Domain | Footprints | All groups | Eligible reps | Assoc. footprints | Assoc. groups | Case reps |
| --- | --- | --- | --- | --- | --- | --- |
| Tile 1 | 5,074 | 1,817 | 1,125 | 1,095 | 371 | 235 |
| Tile 2 | 267 | 105 | 40 | 57 | 19 | 5 |
| Tile 3 | 8,891 | 3,318 | 2,107 | 1,525 | 448 | 260 |
| Tile 5–6 | 13,749 | 5,277 | 3,422 | 426 | 151 | 71 |
| Tile 8 | 7,130 | 2,516 | 1,623 | 1,267 | 357 | 201 |
| Total | 35,111 | 13,033 | 8,317 | 4,370 | 1,346 | 772 |

### 4.2 Terrain and shape distributions

We obtained complete measurements for 34,853 of 35,111 footprints and plan-view measurements for all. Of the 30,741 footprints without a recorded intersection, 30,493 had complete measurements. Pooled across scales, associated footprints had a median area of 8.3 ha compared with 4.0 ha for footprints without a recorded intersection. After pooling domains within each scale, the distributions overlap closely for upper slope, slope contrast and upper-zone gentleness (Table 3 and Figure 2). Median upper slopes were 6.1–6.2° for associated alternatives and 6.0–6.3° for those without a recorded intersection. Median $\Delta S$ was 2.0° in the associated alternatives and 2.1–2.2° in the comparison class, while median $F_5$ was 35.1–36.7% and 34.1–36.7%, respectively. Associated alternatives also had moderately greater ring relief. These comparisons describe the outputs of the same delineation recipe under different recorded evidence contexts.

Among measurable scale-specific alternatives, $\Delta S>0$ occurred in 3,618/4,360 associated footprints (83.0%) and 26,086/30,493 footprints without a recorded intersection (85.5%). After evidence-independent representative selection, the corresponding fractions were 669/765 (87.5%) and 6,613/7,545 (87.6%). The evidence-selected case inventory had 674/772 positive contrasts (87.3%). These denominators describe different selections. Positive ring relief occurred in all 772 cases, as expected for elevated bodies extracted through a positive-relief criterion. The contrast frequencies describe the returned objects and are interpreted together with the noise results in Section 4.4.

**Table 3.** Scale-specific distributions of local relief, slopes and upper-zone gentleness. Values are median [25th, 75th percentile]. The class with no recorded intersection refers to the supplied records. Counts give total footprints and those with complete measurements. Small Tile 2 representative and targeted range summaries are in Supplement S3.

| Scale (m) | Association | Total / complete | $H_{250}$ (m) | $S_U$ (°) | $\Delta S$ (°) | $F_5$ (%) |
| --- | --- | --- | --- | --- | --- | --- |
| 250 | Associated | 1,924 / 1,920 | 19.0 [12.9, 29.1] | 6.1 [4.4, 8.5] | 2.0 [0.6, 3.6] | 36.7 [18.6, 59.4] |
| 250 | No intersection | 14,068 / 13,978 | 17.1 [11.7, 26.5] | 6.3 [4.4, 8.7] | 2.2 [0.8, 4.0] | 34.1 [16.7, 59.4] |
| 500 | Associated | 1,375 / 1,372 | 20.6 [14.0, 31.1] | 6.2 [4.5, 8.6] | 2.0 [0.6, 3.7] | 35.1 [17.6, 57.3] |
| 500 | No intersection | 9,688 / 9,604 | 17.7 [11.7, 27.5] | 6.1 [4.3, 8.6] | 2.1 [0.7, 3.8] | 35.2 [17.2, 61.7] |
| 1,000 | Associated | 1,071 / 1,068 | 21.2 [14.8, 31.7] | 6.1 [4.5, 8.6] | 2.0 [0.5, 3.8] | 36.1 [17.6, 58.2] |
| 1,000 | No intersection | 6,985 / 6,911 | 18.7 [12.0, 28.6] | 6.0 [4.2, 8.4] | 2.2 [0.8, 3.9] | 36.7 [18.1, 62.9] |

![Empirical cumulative distributions of terrain metrics](figures/descriptor_distributions.png)

**Figure 2.** Terrain metrics by delineation scale and recorded evidence intersection. The empirical cumulative distributions use all available observations per metric. $H_{250}$ is displayed using a symmetric logarithmic axis beyond ±30 m.

![Empirical cumulative distributions of footprint size and shape](figures/shape_distributions.png)

**Figure 3.** Projected area and plan-view geometry by delineation scale and recorded evidence intersection. The area and elongation axes are logarithmic.

**Table 4.** Plan-view descriptors by delineation scale. Values in each cell are medians for associated / no recorded intersection. Figure 3 shows the complete empirical distributions.

| Scale (m) | Area (ha) | Compactness | Elongation | Solidity |
| --- | --- | --- | --- | --- |
| 250 | 7.6 / 4.0 | 0.26 / 0.31 | 1.67 / 1.68 | 0.73 / 0.77 |
| 500 | 10.3 / 4.1 | 0.26 / 0.31 | 1.66 / 1.66 | 0.73 / 0.77 |
| 1,000 | 8.7 / 3.8 | 0.26 / 0.32 | 1.63 / 1.64 | 0.74 / 0.78 |

Of the 8,317 eligible group representatives, 765 directly intersected evidence, 7,545 belonged to groups without any intersection, and seven came from associated groups whose chosen representative had no direct intersection. The latter seven were omitted from the group-level comparison. Their retention in the inventory preserves the distinction between group association and direct footprint association.

All 13 flagged groups in Tile 5–6 lacked direct evidence intersections. Ignoring both sets of range flags returned exactly the same 3,422 evidence-independent and 71 evidence-selected representatives in that domain. The identical comparison samples produced identical Tile 5–6 effect estimates and bootstrap intervals in Table 5.

Table 5 shows variation that is obscured by pooling alternatives across tiles and scales. For ring relief, unstratified Cliff’s $\delta$ ranged from +0.25 to +0.46 in the four main domains. Conditioning on scale and area band reduced this to −0.04 to +0.25, with positive differences persisting in Tiles 1 and 3. For upper slope and $F_5$, the direction and magnitude of differences varied by domain after stratification. Compactness and solidity differences were also domain-dependent. The adjusted area effects ranged from +0.07 to +0.17, indicating remaining variation in size within bands.

**Table 5.** Evidence-associated versus unassociated group representatives. Positive δ indicates higher values in the associated class. Intervals are descriptive bootstrap 95% intervals. Unstratified associated/comparison sample sizes are 235/890, 259/1,847, 68/3,351 and 198/1,422 for Tiles 1, 3, 5–6 and 8. The size-stratified comparison retains all associated representatives in these four domains and 889, 1,847, 3,186 and 1,401 comparison representatives in shared scale/area strata. Tile 2 is reported separately in the supplementary tables.

| Metric | Domain | Unstratified δ [95%] | Size-stratified δ [95%] |
| --- | --- | --- | --- |
| $H_{250}$ | Tile 1 | +0.28 [+0.19, +0.36] | +0.19 [+0.11, +0.28] |
| $H_{250}$ | Tile 3 | +0.46 [+0.40, +0.52] | +0.25 [+0.18, +0.32] |
| $H_{250}$ | Tile 5–6 | +0.26 [+0.12, +0.39] | -0.04 [-0.16, +0.07] |
| $H_{250}$ | Tile 8 | +0.25 [+0.18, +0.33] | +0.08 [-0.01, +0.16] |
| $S_U$ | Tile 1 | +0.07 [-0.02, +0.15] | -0.02 [-0.11, +0.06] |
| $S_U$ | Tile 3 | +0.26 [+0.20, +0.33] | +0.12 [+0.05, +0.20] |
| $S_U$ | Tile 5–6 | +0.07 [-0.06, +0.21] | -0.19 [-0.30, -0.07] |
| $S_U$ | Tile 8 | +0.09 [+0.01, +0.17] | +0.04 [-0.04, +0.11] |
| $F_5$ | Tile 1 | -0.07 [-0.16, +0.01] | 0.00 [-0.09, +0.09] |
| $F_5$ | Tile 3 | -0.26 [-0.33, -0.20] | -0.12 [-0.20, -0.05] |
| $F_5$ | Tile 5–6 | -0.05 [-0.18, +0.08] | +0.18 [+0.07, +0.29] |
| $F_5$ | Tile 8 | -0.09 [-0.17, -0.02] | -0.03 [-0.10, +0.05] |
| $\Delta S$ | Tile 1 | +0.14 [+0.06, +0.22] | +0.14 [+0.05, +0.22] |
| $\Delta S$ | Tile 3 | +0.09 [+0.02, +0.17] | +0.04 [-0.03, +0.11] |
| $\Delta S$ | Tile 5–6 | -0.02 [-0.16, +0.12] | -0.03 [-0.16, +0.09] |
| $\Delta S$ | Tile 8 | -0.08 [-0.17, 0.00] | -0.04 [-0.12, +0.06] |
| Area | Tile 1 | +0.23 [+0.15, +0.31] | +0.08 [0.00, +0.17] |
| Area | Tile 3 | +0.38 [+0.31, +0.45] | +0.11 [+0.03, +0.18] |
| Area | Tile 5–6 | +0.39 [+0.25, +0.52] | +0.17 [+0.07, +0.28] |
| Area | Tile 8 | +0.28 [+0.20, +0.36] | +0.07 [-0.02, +0.15] |
| Compactness | Tile 1 | +0.04 [-0.05, +0.13] | +0.16 [+0.08, +0.24] |
| Compactness | Tile 3 | +0.05 [-0.02, +0.12] | +0.24 [+0.17, +0.31] |
| Compactness | Tile 5–6 | -0.10 [-0.23, +0.04] | +0.09 [-0.02, +0.23] |
| Compactness | Tile 8 | -0.09 [-0.18, 0.00] | +0.02 [-0.07, +0.11] |
| Solidity | Tile 1 | +0.08 [-0.01, +0.16] | +0.15 [+0.06, +0.23] |
| Solidity | Tile 3 | +0.12 [+0.05, +0.19] | +0.23 [+0.16, +0.29] |
| Solidity | Tile 5–6 | -0.01 [-0.14, +0.13] | +0.14 [0.00, +0.27] |
| Solidity | Tile 8 | -0.03 [-0.12, +0.06] | +0.02 [-0.07, +0.11] |

### 4.3 Evidence coverage and threshold dependence

Applying a one-cell polygon overlap minimum left 4,359 associated alternatives. Applying both the one-cell and 1% of footprint area minima left 4,345 alternatives and preserved the direct association of 766 of the original 772 representatives. The union of all scales covered a larger fraction of distinct collar coordinates than of valid DEM terrain in each tile (ratios 1.74–2.64). Table 6 gives unadjusted area and collar percentages. The supplementary area-band comparison stratifies this result by object size.

**Table 6.** Mapped terrain area and covered collar locations for the union of all delineation scales. The denominator for area is finite DEM coverage. Collars are unique coordinates within valid DEM terrain. Ratios compare the two percentages.

| Domain | Valid collars | Covered | Mapped area (%) | Covered collars (%) | Ratio |
| --- | --- | --- | --- | --- | --- |
| Tile 1 | 69 | 49 | 33.7 | 71.0 | 2.11 |
| Tile 2 | 694 | 426 | 23.3 | 61.4 | 2.64 |
| Tile 3 | 5,461 | 3,511 | 25.6 | 64.3 | 2.52 |
| Tile 5–6 | 4,869 | 2,997 | 35.3 | 61.6 | 1.74 |
| Tile 8 | 25,746 | 14,145 | 23.9 | 54.9 | 2.30 |

### 4.4 Parameter, elevation and grid sensitivity

The sensitivity baseline reproduced the archived membership masks in Tiles 3 and 8 at all three scales. Relief changes affected both counts and boundaries (Table 7). Reducing relief to 3 m increased the mapped union by 31.4% and 39.5% in Tiles 3 and 8, respectively. Under this setting 55.2% and 44.1% of baseline footprints still had a same-scale match at IoU ≥0.50. Raising the relief threshold to 8 m reduced recovery to 45.6% and 26.0%. The 0.5 ha minimum retained all baseline footprints and added smaller ones. Raising it to 2 ha kept 74.1% and 70.9% of baseline footprints. Changing the graph overlap rule affected reconciliation without moving the single-scale boundaries. At a graph threshold of 0.70, the fraction of groups with incompatible boundaries rose from 27.1% to 43.1% and from 26.9% to 42.7%. Full results are provided in Supplement S1.

**Table 7.** Selected one-factor changes. The footprint count and recovery percentage at IoU ≥0.50 are shown for the two test domains.

| Variant | Tile 3 count | Recovery (%) | Tile 8 count | Recovery (%) |
|---|---:|---:|---:|---:|
| Baseline | 8,891 | 100.0 | 7,130 | 100.0 |
| Relief 3 m | 10,117 | 55.2 | 7,530 | 44.1 |
| Relief 8 m | 7,414 | 45.6 | 5,183 | 26.0 |
| Relief 10 m | 6,589 | 26.2 | 3,914 | 9.5 |
| Minimum area 0.5 ha | 11,857 | 100.0 | 9,675 | 100.0 |
| Minimum area 2 ha | 6,591 | 74.1 | 5,057 | 70.9 |
| Minimum area 5 ha | 3,942 | 44.3 | 3,037 | 42.6 |
| Kernel support 0.70 | 9,028 | 99.4 | 7,221 | 99.2 |
| Kernel support 0.90 | 8,701 | 97.0 | 6,983 | 96.9 |

Across the two test windows and amplitudes, 88.5%–98.3% of footprint-realization pairs retained a same-scale match at IoU ≥0.50. On fixed geometries the scenario-specific 95th percentiles of absolute changes ranged from 2.30° to 5.34° for upper slope and from 2.47° to 4.28° for the slope contrast. After redelineation those contrast percentiles were 2.60°–4.32° among measurable matches. Fixed-footprint contrast signs changed in 12.2%–29.0% of comparisons. The 2.0–2.2° medians in Table 3 are smaller than the scenario-specific 95th-percentile changes in individual $\Delta S$ measurements. The reported 83–88% positive-contrast frequencies therefore have a descriptive role. We give $\Delta S$ secondary status because its sign can change under the tested disturbances. Upper slope also changed under noise, and $F_5$ shares the same slope input. Their role remains morphological description. The perturbation percentiles describe changes in individual-footprint measurements in these two windows. Table 3 reports inventory medians, whose uncertainty has a different sampling basis. The perturbations quantify individual sensitivity and supply no calibrated threshold for an inventory median. A calibrated detection limit for each footprint would require observed vertical-error magnitudes and spatial correlation across the study domains.

**Table 8.** Simulated vertical perturbations on the 500 m delineations. The 95th percentile of absolute changes in $\Delta S$ is based on fixed geometries and on redelineated matches with sufficient terrain support, respectively. Replicates share the same baseline footprints.

| Domain | SD (m) | Cases × draws | Recovered (%) | Fixed (°) | Matched (°) | Sign switch (%) |
| --- | --- | --- | --- | --- | --- | --- |
| Tile 3 | 1 | 13 × 20 | 97.3 | 2.84 | 2.93 | 19.2 |
| Tile 3 | 2 | 13 × 20 | 88.5 | 4.28 | 4.28 | 29.0 |
| Tile 8 | 1 | 9 × 20 | 98.3 | 2.47 | 2.60 | 12.2 |
| Tile 8 | 2 | 9 × 20 | 91.7 | 4.08 | 4.32 | 21.1 |

Resampling changed per-tile, per-scale footprint counts by up to 2.25% and mapped area by up to 0.37%. The fixed-footprint comparison had 772 complete native and 8 m pairs. The largest per-tile 95th percentile absolute change in $\Delta S$ was 0.62° (Supplement S1). The rank order of the five tile medians was unchanged for all three metrics.

## 5. Discussion

### 5.1 What the inventory measures

The method makes a candidate footprint reproducible given a DEM, scale, support cutoff, relief threshold and connectivity rule. Low recovery after shifting the 5 m relief cutoff (Table 7) shows that many boundaries are specific to the chosen threshold. The footprint inventory supports comparison of terrain form under these settings. Locating geomorphic boundaries requires independent terrain observations.

Applying the same elevation and connectivity rules across the DEM returned similar pooled slope distributions inside and outside the recorded exploration subset. The measured terrain pattern is therefore shared across the delineated inventory. This is consistent with evidence-independent extraction for the specified settings. Because the same selection rule constrains both subsets, shared descriptor distributions can also occur when their geomorphic interpretation is incomplete. Boundary fidelity, residual origin and universal freedom from exploration bias remain untested. The formal equivalence of distributions would additionally require a justified margin for meaningful differences (Lakens, 2017).

$H_{250}$ measures upper elevation above the surrounding ring, $S_U$ measures upper gradient, and $F_5$ measures the fraction of the upper zone with slope at most 5°. These descriptions are relevant to discussing weathered plateau remnants in their regional setting (Patterson, 1986, Winarno et al., 2023). The smaller, secondary contrast $\Delta S$ summarizes a slope difference between elevation zones. The noise experiments show that its sign can be unstable at individual footprints under the chosen scenarios. The 13 targeted mountain-range cases also included 10 with positive ring relief and positive slope contrast. Their much greater absolute relief and upper slopes provide a descriptive contrast and illustrate the limited specificity of a positive contrast. Establishing landform origin would require evidence about landscape continuity, drainage, lithology and ground conditions.

### 5.2 Interpreting the exploration subset

The clearest pooled difference between the evidence classes is size. Associated footprints had a median area of 8.3 ha, compared with 4.0 ha for those without a recorded intersection. Greater area provides more opportunity to cover a collar or intersect a mapped polygon. For example, under a homogeneous Poisson model with collar intensity $\lambda$, the probability of at least one collar in area $A$ is

$$
\Pr(C\geq1\mid A)=1-\exp(-\lambda A). \tag{6}
$$

This increasing function illustrates the geometric capture mechanism (Baddeley et al., 2015). The supplied collars are clustered by exploration design and the association rule also includes polygon overlaps, so the model supplies an explanatory benchmark. The observed median-area difference is consistent with size-dependent capture, with contributions from exploration targeting, spatial coverage and the size of resource or mine outlines still unresolved.

The within-tile, within-scale area-band comparisons qualify the pooled similarity. Ring-relief differences decreased with size conditioning but persisted in Tiles 1 and 3. Tile 5–6 showed a negative adjusted upper-slope difference and positive adjusted $F_5$ difference, while effects in other domains were weaker or had the opposite direction. Thus the descriptions primarily summarize the delineated population and can also vary with local evidence context. Pooled similarity provides limited separation of the exploration subset, and it cannot be used to infer either geomorphic boundary fidelity or equivalent distributions in every domain.

Compactness and solidity also require attention to size, pixel support and segmentation. Raster-derived perimeter carries stair-step effects even after conversion to a vector polygon. Size stratification reduces one source of confounding while retaining raster-boundary sensitivity. We use these shape measures to describe the mapped objects and to diagnose selection. The area/collar fractions document spatial concentration in the supplied records, while the stratified tables expose variation concealed by pooled summaries.

### 5.3 Limitations

Independent landform boundaries and a probability sample of field observations were unavailable. The analyses quantify sensitivity, correspondence and support. Boundary accuracy, completeness of a regional residual-hill inventory and deposit prediction remain unmeasured. DEM source composition, forest canopy, mining, acquisition age and processing seams may influence apparent relief and slope. The 1 and 2 m vertical perturbations are scenario assumptions, with a specified spatial autocorrelation. Their effects depend on slope differencing, zone membership and footprint redelineation in the two selected windows. Nominal horizontal DEM spacing alone cannot specify a vertical-error model or a slope-contrast detection limit. Systematic artifacts and field elevation accuracy remain unresolved. Reporting the median contrast of a large inventory cannot by itself establish the reliability of individual contrast signs, and the 12–29% scenario sign changes motivate its secondary interpretation. Harmonization evaluates an approximately 8 m spacing range in local projected coordinates. It leaves the contribution of projection choice and larger changes in DEM resolution unresolved.

The ring can contain nearby elevated bodies, and the upper relative-height zone can include multiple ridges or terrace patches. These are descriptive metrics and the chosen cutoffs set their spatial and vertical support. Exploration and disturbance data have incomplete spatial and temporal coverage. The study cannot infer absence of mineralization from gaps in the records or separate undisturbed from modified topography everywhere. Alternative footprints and nearby groups share terrain, so inference from the distributions is limited to the measured inventory. The targeted geologist review adds a range comparison for one domain. As a next validation step, two independent raters would classify a stratified random sample of 150 footprints by landform plausibility and boundary adequacy, with evidence and stability information withheld. Assessing residual origin would still require geological or field observations.

## 6. Conclusions

A validity-weighted, multiscale procedure returned 35,111 candidate elevated-body footprints in 13,033 groups, with 8,317 eligible representatives across five domains. The method extracts geometry from terrain using explicit rules and then relates the results to supplied exploration records. Associated and unassociated alternatives shared closely overlapping pooled slope distributions. Their main pooled differences were greater area and lower compactness in the associated class. Size and scale stratification reduced several differences and revealed persistent local relief differences in Tiles 1 and 3.

These results characterize the delineated population and document how exploration intersection changes the sample. The size difference is consistent with spatial capture effects, with additional exploration and geographic selection unresolved. The simulated changes in $\Delta S$ exceeded its pooled median magnitude under the tested scenarios, so its sign and the proportion of positive contrasts have a secondary descriptive role. The attributed inventory supports subsequent geomorphic interpretation with explicit scale, support and boundary correspondence. Independent landform observations would be needed to assess footprint fidelity and residual-hill origin.

## Data and code availability

The measurement tables, aggregate coverage summaries and analysis code are available at [https://github.com/FaisalAmal/Multiscale-delineation-of-candidate-residual-hill-footprints.git](https://github.com/FaisalAmal/Multiscale-delineation-of-candidate-residual-hill-footprints.git). DEMNAS is distributed by the Indonesian Geospatial Information Agency. Collar coordinates and the original resource and mine outlines are withheld because they are proprietary exploration records. The released measurements describe DEM-derived footprints. Footprint-level associations with the restricted records remain in the internal analysis files.

## References

- Badan Informasi Geospasial. (n.d.). Digital Elevation Model Nasional (DEMNAS). [Product documentation](https://www.big.go.id/en/content/product/demnas).
- Baddeley, A., Rubak, E., and Turner, R. (2015). *Spatial Point Patterns. Methodology and Applications with R*. Chapman and Hall/CRC. [Authors' companion site](https://book.spatstat.org/).
- Blaschke, T., et al. (2014). Geographic object-based image analysis towards a new paradigm. *ISPRS Journal of Photogrammetry and Remote Sensing*, 87, 180–191. [Article](https://doi.org/10.1016/j.isprsjprs.2013.09.014).
- Conrad, O., et al. (2015). System for Automated Geoscientific Analyses (SAGA) v. 2.1.4. *Geoscientific Model Development*, 8, 1991–2007. [Article](https://doi.org/10.5194/gmd-8-1991-2015).
- Drăguţ, L., and Blaschke, T. (2006). Automated classification of landform elements using object-based image analysis. *Geomorphology*, 81, 330–344. [Article](https://doi.org/10.1016/j.geomorph.2006.04.013).
- Drăguţ, L., and Eisank, C. (2011). Object representations at multiple scales from digital elevation models. *Geomorphology*, 129, 183–189. [Article](https://doi.org/10.1016/j.geomorph.2011.03.003).
- Gillies, S., et al. (2023). Rasterio 1.3.6. [Software release](https://pypi.org/project/rasterio/1.3.6/).
- Hesse, R. (2010). LiDAR-derived Local Relief Models — a new tool for archaeological prospection. *Archaeological Prospection*, 17, 67–72. [Article](https://doi.org/10.1002/arp.374).
- Lakens, D. (2017). Equivalence tests. A practical primer for t tests, correlations, and meta-analyses. *Social Psychological and Personality Science*, 8, 355–362. [Article](https://doi.org/10.1177/1948550617697177).
- Lindeberg, T. (1998). Feature detection with automatic scale selection. *International Journal of Computer Vision*, 30. [Article](https://doi.org/10.1023/A:1008045108935).
- McGarigal, K., and Marks, B. J. (1995). *FRAGSTATS. Spatial pattern analysis program for quantifying landscape structure*. USDA Forest Service General Technical Report PNW-GTR-351. [Report](https://research.fs.usda.gov/treesearch/3064).
- Minár, J., and Evans, I. S. (2008). Elementary forms for land surface segmentation. *Geomorphology*, 95, 236–259. [Article](https://doi.org/10.1016/j.geomorph.2007.06.003).
- Newman, D. R., Cockburn, J. M. H., Drăguţ, L., and Lindsay, J. B. (2022). Evaluating scaling frameworks for multiscale geomorphometric analysis. *Geomatics*, 2, 36–51. [Article](https://doi.org/10.3390/geomatics2010003).
- Patterson, S. H. (1986). Descriptive model of laterite type bauxite deposits. In D. P. Cox and D. A. Singer (eds.), *Mineral Deposit Models*. USGS Bulletin 1693. [Model 38b](https://pubs.usgs.gov/bul/b1693/html/bull21ut.htm).
- Virtanen, P., et al. (2020). SciPy 1.0: Fundamental algorithms for scientific computing in Python. *Nature Methods*, 17, 261–272. [Article](https://doi.org/10.1038/s41592-019-0686-2).
- Wechsler, S. P., and Kroll, C. N. (2006). Quantifying DEM uncertainty and its effect on topographic parameters. *Photogrammetric Engineering & Remote Sensing*, 72, 1081–1090. [Article](https://doi.org/10.14358/PERS.72.9.1081).
- Winarno, T., Ali, R. K., Simangunsong, H., and Almiftahurrizqi. (2023). Characteristics and genesis of laterite bauxite in Sompak District and surrounding areas, Landak Regency, West Kalimantan. *Indonesian Journal on Geoscience*, 10, 37–49. [Article](https://doi.org/10.17014/ijog.10.1.37-49).
- Zevenbergen, L. W., and Thorne, C. R. (1987). Quantitative analysis of land surface topography. *Earth Surface Processes and Landforms*, 12, 47–56. [Article](https://doi.org/10.1002/esp.3290120107).

## Supplement

### S1. Full behaviour results

The archived alternatives, `sensitivity.csv`, `grid_counts.csv` and `noise_summary.csv` in the reproducibility package supply the complete parameter grid, per-scale grid counts and aggregate simulated changes. The recovery rule accepts many-to-one matches. It should be interpreted jointly with split/merge and graph summaries.

**Table S1.** Maximum absolute percentage changes in count and mapped area across scales in each domain. The final three columns give the 95th percentile absolute differences for fixed-footprint measurements.

| Domain | Pairs | Count change (%) | Area change (%) | $H_{250}$ (m) | $S_U$ (°) | $\Delta S$ (°) |
| --- | --- | --- | --- | --- | --- | --- |
| Tile 1 | 235/235 | 0.57 | 0.09 | 0.25 | 0.50 | 0.62 |
| Tile 2 | 5/5 | 2.25 | 0.37 | 0.12 | 0.23 | 0.18 |
| Tile 3 | 260/260 | 0.71 | 0.16 | 0.18 | 0.45 | 0.59 |
| Tile 5–6 | 71/71 | 0.39 | 0.11 | 0.17 | 0.44 | 0.45 |
| Tile 8 | 201/201 | 0.48 | 0.12 | 0.19 | 0.51 | 0.54 |

### S2. Additional morphology and association tables

The associated and no-recorded-intersection distributions by individual tile and delineation scale are in `descriptors_by_tile_scale_evidence.csv`, including per-metric quantiles, counts and area and shape diagnostics. The corresponding group-level effect sizes, size-stratified collar coverage, threshold variants and stability counts are included as separate aggregate tables. Reported intervals describe these samples and assume independence between resampled groups.

Additional aggregate tables in the reproducibility package contain group totals, tile-specific
numerators and measured denominators for positive contrasts, median and quartile descriptions within size bands,
all effect estimates, and the numbers inside and outside common support. Table S2 records the support of each comparison.

**Table S2.** Support for the size-stratified group-representative comparison. A denotes direct evidence intersection and N denotes membership in a group without any intersection. Bands are conditioned on delineation scale within each domain.

| Domain | Full A / N | Shared-stratum A / N | Shared strata |
| --- | --- | --- | --- |
| Tile 1 | 235 / 890 | 235 / 889 | 19 |
| Tile 2 | 5 / 35 | 4 / 8 | 2 |
| Tile 3 | 259 / 1,847 | 259 / 1,847 | 20 |
| Tile 5–6 | 68 / 3,351 | 68 / 3,186 | 15 |
| Tile 8 | 198 / 1,422 | 198 / 1,401 | 16 |

### S3. Small-domain representatives and targeted range context

Tile 2 had 3.36 km² of complete support at 1,000 m and yielded five evidence-associated representatives. In merged Tile 5–6, the geologist reviewed 13 flagged 500 m cases and judged all 13 to be portions of mountain ranges. The cases were selected through a terrain-context screen that favoured strong neighbourhood relief and steep slopes. The review covered those 13 flagged cases in that domain and used continuity with surrounding mountainous terrain to judge the setting. Table S3 describes those cases and the evidence-associated subset of the same tile. The samples differ in how they entered review.

**Table S3.** Descriptive morphology of small and targeted subsets. Values are medians.

| Subset | n | Area (ha) | $H_{250}$ (m) | $S_U$ (°) | $\Delta S$ (°) | $F_5$ (%) | Both positive |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Tile 2 candidates | 5 | 8.5 | 24.1 | 9.9 | -0.7 | 19.3 | 2/5 |
| Tile 5–6 candidates | 71 | 6.9 | 25.5 | 7.0 | 3.2 | 27.4 | 65/71 |
| Tile 5–6 ranges | 13 | 455.8 | 326.9 | 23.9 | 4.0 | 1.6 | 10/13 |

### S4. Example delineation output in the Tile 3 pilot

Figure S1 provides a local example of the 500 m delineation output over the Tile 3 pilot area. Thin dark lines trace the 500 m seed outlines extracted from the DEMNAS elevation surface, and teal-filled polygons indicate evidence-associated footprints that intersect supplied exploration or mining records.

![Example delineation output in the Tile 3 pilot](figures/figure_tile_3.png)

**Figure S1.** Example delineation output in the Tile 3 pilot area overlaid on DEMNAS hillshade. Thin dark lines mark 500 m seed outlines and teal-filled polygons mark evidence-associated footprints. The scale bar indicates 2 km and the arrow marks north.
