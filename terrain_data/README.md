# Terrain data

`code/geo.json` contains the cosine-series coefficients of the real terrains used by the simulations
(`RLC_TERRAIN=geo<i>`) and by the web app. It is produced by

    cd terrain_data && python3 fitgeo.py && cp geo.json ../code/geo.json

`fitgeo.py` takes a window of each digital elevation model, scales it to the 18 m x 14 m track window
keeping the real slopes, and fits a 36 x 28 cosine series (DCT). The simulations use the first 24 x 19 modes.

| index | place | source | file |
|---|---|---|---|
| geo0 | Maunga Whau (Mt Eden), Auckland, New Zealand | R `datasets::volcano` (10 m grid) | `volcano.csv` |
| geo1 | Mount St. Helens crater, Washington, USA (web app only) | USGS DEM, 30 m grid, after the 1980 eruption | `sh_grid.npy` |
| geo2 | Cumberland Mountains, Jacksboro fault, Tennessee, USA | USGS 3 arc-second DEM, Matplotlib sample data `jacksboro_fault_dem.npz` | shipped with Matplotlib |
| geo3 | Coast Mountains near Garibaldi, British Columbia, Canada (web app only) | Matplotlib sample data `topobathy.npz` | shipped with Matplotlib |

USGS data are in the public domain. The `volcano` data set is distributed with R (R Core Team); the
Matplotlib sample data are distributed with Matplotlib under its license. Please refer to the original
sources when reusing the data.
