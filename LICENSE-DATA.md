# Licence of the data files

The derived data in `data/` are released under the Creative Commons Attribution 4.0 International licence
(CC BY 4.0, https://creativecommons.org/licenses/by/4.0/), subject to the third-party terms below. Cite the paper and this
repository when the data are used.

The data are derived products. They were computed from the sources listed here and have been modified (selection of
stations and mouths, routing of runoff, daily aggregation, detrending, statistical analysis).

## Required attributions

**Copernicus Climate Change Service (GTSM surge, total water level and tide; ERA5)**
Contains modified Copernicus Climate Change Service information 2026. Neither the European Commission nor ECMWF is
responsible for any use that may be made of the Copernicus information or data it contains.
Datasets: https://doi.org/10.24381/cds.a6d42d60 (water levels) and https://doi.org/10.24381/cds.adbb2d47 (ERA5), CC BY 4.0.

**Copernicus Emergency Management Service (GloFAS v4; array `Q_glofas` in the series file and the GloFAS comparisons)**
Contains modified Copernicus Emergency Management Service information 2026. https://doi.org/10.24381/cds.a4fdd6b9.

**NASA (MERRA-2 land surface diagnostics, M2T1NXLND 5.12.4)**
NASA is acknowledged as the source. https://doi.org/10.5067/RKPHT8KC1Y1T.

**HydroSHEDS (HydroRIVERS, HydroBASINS)**
This product (the derived data of turkiye-river-mouth-compound-drivers) incorporates data from the HydroSHEDS version 1
database which is © World Wildlife Fund, Inc. (2006-2022) and has been used herein under license. WWF has not evaluated
the data as altered and incorporated within turkiye-river-mouth-compound-drivers, and therefore gives no warranty
regarding its accuracy, completeness, currency or suitability for any particular purpose. Portions of the HydroSHEDS v1
database incorporate data which are the intellectual property rights of © USGS (2006-2008), NASA (2000-2005), ESRI
(1992-1998), CIAT (2004-2006), UNEP-WCMC (1993), WWF (2004), Commonwealth of Australia (2007), and Her Royal Majesty and
the British Crown and are used under license. The HydroSHEDS v1 database and more information are available at
https://www.hydrosheds.org.
Citation: Lehner, B., Verdin, K., Jarvis, A. (2008): New global hydrography derived from spaceborne elevation data. Eos,
Transactions, AGU, 89(10): 93-94.

HydroSHEDS geometry and attribute tables are not redistributed here. River reaches are identified by `HYRIV_ID`. The CC BY
4.0 licence does not extend to any HydroSHEDS material; that material stays under the HydroSHEDS licence.

**Global Dam Watch (dam flags and reservoir capacity)**
This product incorporates data from the GDW database © Global Dam Watch (2024). CC BY 4.0.

**Turkey Flood Data Inventory (event identifiers and dates in the consistency-check tables)**
Haltas et al. (2021). The source repository (https://github.com/uihilab/Flood-Event-Data-Specification) is released under
the MIT licence:

> Copyright (c) 2020 UIHILAB
>
> Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated
> documentation files (the "Software"), to deal in the Software without restriction, including without limitation the
> rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit
> persons to whom the Software is furnished to do so, subject to the following conditions:
>
> The above copyright notice and this permission notice shall be included in all copies or substantial portions of the
> Software.
>
> THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE
> WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR
> COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR
> OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

**GESLA tide gauges**
Only skill statistics and gauge metadata are included; no gauge series. This work used GESLA data
(https://gesla787883612.wordpress.com); cite Haigh et al. (2023), Woodworth et al. (2017) and Caldwell et al. (2015).

**DSİ discharge gauges** (General Directorate of State Hydraulic Works, Türkiye)
Only pooled results and results by river mouth are included; no gauge series and no statistics of single gauges. The source
states no terms of use; ask DSİ before using its records.

**FAO/UNESCO Digital Soil Map of the World** (FAO, 2007): only catchment shares derived in this study are included.

**EMODnet Bathymetry and GEBCO** (land mask and lagoon screen; derived flags only). This data product was created by
EMODnet (https://emodnet.ec.europa.eu/en/), and is owned by the EU and licensed under the Creative Commons Attribution 4.0
International (CC BY 4.0) license. The GEBCO_2026 Grid is acknowledged as a source.

**Natural Earth (land border of Türkiye, `data/basemap/`)**
Made with Natural Earth: 1:10 million Admin 0 boundary lines (land), version 3.0.0, https://www.naturalearthdata.com. Natural
Earth data are in the public domain and no attribution is required; the source is named here for transparency. The file holds
the lines that have Türkiye on one side, with unchanged coordinates, and stays in the public domain; CC BY 4.0 is not applied
to it.
