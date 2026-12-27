# Dataset README: Alps-wide 3D Glacier Reconstruction (Little Ice Age)
Study: Alps-wide high-resolution 3D modelling reconstruction of glacier geometry and climatic conditions for the Little Ice Age
Authors: Andreas Henz, Johannes Reinthaler, Samuel U. Nussbaumer, Tancrède P.M. Leger, Sarah Kamleitner, Guillaume Jouvet, Andreas Vieli
Institution: University of Zurich, University of Lausanne
Contact: Andreas Henz (andreas.henz@geo.uzh.ch)

---

## Overview
This dataset provides a **high-resolution 3D reconstruction** of glacier geometry and climatic conditions during the **Little Ice Age (LIA)** in the European Alps. The reconstruction is based on the **Instructed Glacier Model (IGM)**, which incorporates ice-flow dynamics and mass conservation. The dataset includes glacier attributes such as area, volume, equilibrium line altitude (ELA), and climatic variables (temperature, precipitation, solar radiation).

The data is provided in **CSV** and **shapefile** formats, along with additional files for reproducibility and analysis.

---

## Folder Structure and Provided Files
In the **main folder**, you will find:

- **`ensemble/`**: Contains all model configurations used in the ensemble simulations.
- **`input_data_igm/`**: Includes the input data required for the IGM model runs.
- **`plotting/`**: Contains scripts and files used for generating the figures in the paper.
- **`post-processing/`**: Includes scripts and documentation for post-processing steps applied to the model outputs.

The **results** are provided in the main folder as:
- **Shapefiles**: Spatial data of reconstructed glaciers.
- **CSV files**: Tabular data containing all glacier attributes (as described below).
- **Reconstructed surfaces (TIFF)**: Raster files of the reconstructed glacier surfaces.
- **Reconstructed LIA glacier thicknesses**: Raster files showing the modeled ice thickness during the LIA.

Additionally, the **bedrock file** used for the reconstruction is included in the input-data-igm folder.

---

## Column Descriptions and Units

| Column          | Description                                                                                     | Units          |
|-----------------|-------------------------------------------------------------------------------------------------|----------------|
| Area_LIA        | Glacier area during the Little Ice Age                                                          | km²            |
| LIA_ID          | Unique glacier identifier (Reinthaler 2025)                                                     | —              |
| reg_ID_NEW      | Regional identifier for the glacier                                                            | —              |
| LE_SEGMENT      | Length of the glacier segment (calculated from generated flowlines)                             | km             |
| lia_length      | Length of the glacier during the Little Ice Age (modeled)                                       | km             |
| time            | Model time (in years) when the LIA length is reached (not real-world time)                     | years          |
| ela             | Equilibrium Line Altitude                                                                      | m a.s.l.       |
| area            | Current glacier area (from shapefile)                                                          | km²            |
| volume          | Glacier volume (from IGM, this study)                                                          | km³            |
| THAR            | Toe-to-Headwall Altitude Ratio (0.5 mid-elevation, this study)                                  | —              |
| AAR             | Accumulation Area Ratio (0.67 as value)                                                         | —              |
| AABR_alps       | Area-Altitude Balance Ratio (Alps), from Oien et al. 2022                                      | —              |
| AABR_wrld       | Area-Altitude Balance Ratio (world), from Oien et al. 2022                                     | —              |
| slope           | Slope of the glacier surface                                                                   | degrees        |
| aspect          | Compass direction the slope faces                                                              | degrees        |
| northing        | UTM northing coordinate (UTM Zone 32N)                                                        | degrees        |
| solar_angl      | Solar angle (this study)                                                                       | degrees        |
| solar_rad       | Solar radiation (script from Felix Hebeler, 2008; values are not realistic units)             | —              |
| t               | Glacier surface temperature                                                                    | °C             |
| t_jja           | Summer (JJA) glacier surface temperature                                                      | °C             |
| t_ela           | Temperature at the Equilibrium Line Altitude                                                  | °C             |
| t_ela_jja       | Summer temperature at the Equilibrium Line Altitude                                           | °C             |
| precip          | Annual precipitation                                                                           | mm/yr          |
| precip_win      | Winter precipitation (half-year)                                                               | mm/half-year   |
| precip_acc      | Annual precipitation in the accumulation area                                                 | mm/yr          |

---

## Key Findings
- Total ice volume for the European Alps during the LIA: **283±42 km³**.
- Equilibrium Line Altitudes (ELAs) were derived for each glacier, revealing regional and local patterns influenced by air temperature, precipitation, and shortwave radiation.
- Uncertainty analysis indicates up to **14% uncertainty** in total ice volume, with minimal sensitivity to parameter modifications for ELA.

---

## Notes
- **Coordinate System**: UTM Zone 32N.
- **Solar Radiation**: Values are derived from a script by Felix Hebeler (2008, unpublished) and do not match realistic units.
- **AABR**: Values are sourced from Oien et al. 2022.
- **Model**: The Instructed Glacier Model (IGM) was used for all reconstructions.
