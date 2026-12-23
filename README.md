# Khartoum Robust · interactive map

Which parts of Greater Khartoum stay a rebuilding priority when the damage data disagree? The map shows 1,019 cells of 1 km², every night-time light layer of the study, and the primary care sites that hold up under uncertainty. English and Arabic (`?lang=ar`), dark and light.

**Live map:** https://alkamelgis.github.io/Khartoum_Robust/

Mohamed A. Alkamel, Senior GIS Specialist, University of Khartoum. The design follows the [Sudan exports map](https://github.com/ALKAMELGIS/Sudan_Exports), dark by default.

## What is on the map

| Tab | Content |
|---|---|
| Priorities | Nine areas that stay among the most urgent fifth in at least 80% of simulations, and the eight cells where three damage sources agree |
| Night light | Timeline across the screen, 2019 to 2026, a line for each locality you tick, and 13 layers |
| Layers | Cell analysis, rasters (light, people, services, land, flood), satellite image, vector layers |
| Weights | Choose the damage source and move four weights: the 204 most urgent cells are chosen again at once |

## Night-time light layers

| Layer | Period | Source |
|---|---|---|
| Before the war | median, Jan 2022 – Mar 2023 | VIIRS monthly composites, Google Earth Engine, shown at 300 m |
| Lowest point of the war | median, Mar 2024 – Feb 2025 | same |
| Latest year | median, Oct 2025 – Sep 2026 | same |
| Light lost at the lowest point, light still lost now | % of pre-war light | calculated; cells below 1 nW before the war are left out |
| Light regained since the lowest point, recovery class | points of pre-war light; four classes | calculated |
| Monthly light, 96 months | Jan 2019 – Dec 2026 (nights to 22 December) | NASA daily gap-filled product (VIIRS, NOAA-20), median of about ten nights a month, 500 m |
| Daily light, clouds filled | any night since 5 Jan 2018 | NASA GIBS, live |
| Daily light as the satellite sees it; night image, lights in yellow | any night since 25 Mar 2024 | NASA GIBS, live |
| Black Marble | 2012 and 2016 | NASA GIBS, live |

The monthly frames are decoded from the NASA GIBS colour scale, which stops at 38 nW cm⁻² sr⁻¹. Against the monthly composites their correlation by locality is 0.80 to 0.96, but the values differ.

## Limits

- No layer is a count of damaged buildings, and nothing was checked on the ground. Light also falls when power is cut or people leave.
- Radar change is published by 1 km² cell only. Recorded destruction events appear only as a share of each cell.
- Institutional land takes the class of its surroundings in the land-use layer. Points for new centres are search areas, not plots.

## Sources

OCHA boundaries; Overture Maps and © OpenStreetMap contributors (ODbL); WorldPop and GHS-POP; Copernicus Sentinel-1; Landsat; GLO-30; VIIRS night-time light (EOG and NASA); NASA GIBS; UNHCR and CartONG (2026) with ACLED for recorded events; Esri basemaps.

## Files

`index.html`, `assets/` the map · `data/khartoum.json` cells, areas, monthly light · `data/layers/` rasters and GeoJSON · `data/ntl/` 96 monthly frames · `scripts/` how the NASA frames were fetched and the layers built. The build script reads the project's base data, which are not in this repository.

## Deploy

GitHub Pages through GitHub Actions (`.github/workflows/pages.yml`). In the repository: *Settings → Pages → Source: GitHub Actions*.

## Licence

Code MIT · data, maps and text CC BY 4.0. Input datasets keep their providers' licences.
