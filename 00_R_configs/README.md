# 00_R_configs

Shared configuration and helper code sourced by the R scripts.

| File | Purpose |
|---|---|
| `config.R` | Defines `DATA_PATH`, `FIG_PATH`, `data_here()` and `fig_here()`. Source it first. |
| `00_setup.R` | Loads the R packages (missing packages are reported, never installed), sets conflict preferences, defines `save_ggplots()`. Requires `config.R`. |
| `00_functions.R` | Functions for blocked-model evaluation, SHAP processing and mutation-association statistics. |
| `00_color_palette.R` | Order and colors of the nine environments. |
| `00_figure_helpers.R` | Environment-name mapping and helpers shared by the figure scripts. |
| `00_mutation_panel_helpers.R` | Helpers for the mutation panels (requires `config.R` and `00_figure_helpers.R`). |

## Data and figure locations

Set two environment variables (for example in the `.Renviron` file of your home directory):

- `ENV_ATTRIBUTION_DATA`: directory that contains the folder `00_data/` (required)
- `ENV_ATTRIBUTION_FIGURES`: directory that receives figures (default `<ENV_ATTRIBUTION_DATA>/figures`)

Scripts read inputs with `data_here("00_data", <folder>, <file>)` and write figures with `fig_here(...)`.

## Use

Run R scripts from the repository root, for example:

```r
library(here)
source(here("00_R_configs", "config.R"))
source(here("00_R_configs", "00_setup.R"))
```

Package versions: `environment/ENVIRONMENT.txt`.
