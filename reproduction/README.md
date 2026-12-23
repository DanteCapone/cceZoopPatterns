# Reproducing the California Current zooplankton figures

This workflow links COI and 18S metabarcoding, ZooScan imaging, surface phytoplankton and environmental observations from CCE-LTER cruise P2107. It regenerates Figures 1–7 and S1–S18 from data and archived model summaries.

## Run from this directory

1. Install R 4.5.1 and the R package `renv`. Change the working directory to `reproduction/` and run `Rscript --vanilla -e "renv::restore(prompt=FALSE)"`.
2. Obtain the 29 inputs listed in the [manifest](data/inputs.csv) and place them in `data/raw/`. Existing authorized project checkouts can instead set `CCE_SOURCE_ROOT` to the directory containing the manifest's historical paths. Some exact snapshots and curated inputs require contacting the study team. See the [data access instructions](data/README.md).
3. Run `Rscript --vanilla -e "renv::load(); source('run_all.R', encoding='UTF-8')"`. The workflow checks each input against its SHA-256 digest, fixes seeds for stochastic analyses and writes the R session information to `documentation/sessionInfo.txt`.

The R scripts identify the rendering choices for each figure, including palettes, size and time-of-day symbols, taxon ordering, interval widths and panel layout. The export uses 600-dpi PNGs on white, with bold axis titles and subtitles. Tables are written as CSV.

| Output directory | Contents |
|---|---|
| `figures/baseline/`, `tables/baseline/` | Reconstruction of the submitted analysis |
| `figures/corrected/`, `tables/corrected/` | Revised sampling units, calculations and weighting |
| `figures/sensitivity/`, `tables/sensitivity/` | Alternative specifications, including Bayesian refits |

The [figure index](figure_index.csv) maps manuscript display numbers to scripts and output paths. The gridded environmental maps depend on archived satellite products. The historical imaging snapshot and exact selection of multivariate taxa could not be recovered for every panel. The workflow preserves the available inputs and distinguishes those reconstructions from the baseline posterior summaries.