# Série histórica TRONOX, 2002–2025

Reproducible R workflows for descriptive, biodiversity, multivariate, environmental, granulometric and GAM analyses of the TRONOX coastal monitoring series from 2002 to 2025.

## Repository structure

```text
serie_historica_tronox_2002-2025/
├── data/                         # Current analysis inputs
├── documents/                    # Local supporting material; ignored by Git
├── results/                      # Generated tables and figures; ignored by Git
├── scripts/
│   ├── 00_setup.R                # Shared configuration and helper functions
│   ├── 01_descriptive_diversity.R
│   ├── 02_multivariate_environment.R
│   ├── 03_species_patterns.R
│   ├── 04_granulometry.R
│   └── 05_metal_gams.R
└── serie_historica_tronox_2002-2025.Rproj
```

The maintained workflow contains six scripts instead of the eight active scripts in the original project. Repeated package loading, station definitions, path handling, plotting helpers and input/output helpers are centralised in `scripts/00_setup.R`. One-off granulometry correction/comparison scripts and the separate species-list exporter were not carried into the maintained workflow because their final functions are already represented by the current data or species analysis. The original project remains unchanged and therefore retains those historical scripts.

## Data

The current files in `data/` are used as analysis inputs. Directories and files with `old` anywhere in their name are excluded by `.gitignore`, regardless of letter case.

Before making this repository public, confirm that the monitoring data can be redistributed and that no client-confidential information is present. The repository currently has no software or data licence; add one only after ownership and redistribution terms have been confirmed.

## Requirements

Use a current R release and install the required packages once:

```r
install.packages(c(
  "tidyverse", "janitor", "vegan", "ape", "ggdendro", "cowplot",
  "patchwork", "scales", "writexl", "readxl", "openxlsx",
  "ggnewscale", "mgcv", "forcats"
))
```

## Running the analyses

Open `serie_historica_tronox_2002-2025.Rproj` in RStudio. This sets the repository root as the working directory without a machine-specific path. Then source only the workflow required:

```r
source("scripts/01_descriptive_diversity.R")
source("scripts/02_multivariate_environment.R")
source("scripts/03_species_patterns.R")
source("scripts/04_granulometry.R")
source("scripts/05_metal_gams.R")
```

Each workflow is independently executable. It sources `scripts/00_setup.R`, uses a single `set.seed(123)`, reads inputs through relative paths under `data/`, and creates the required subdirectories under `results/`.

Running all workflows can generate many high-resolution figures and may take considerable time. For development, run the relevant workflow first and inspect its diagnostics before running the complete set.

## Analytical scope and cautions

- The scripts distinguish the historical stations (`A6`, `G5`, `L5`) from the current monitoring stations.
- Values reported below detection limits are converted to half the stated detection limit where the existing workflow specifies this rule. This assumption should be reported and assessed in sensitivity analyses when it could influence conclusions.
- The multivariate workflow should be interpreted with its dispersion diagnostics: differences in dispersion are not direct evidence of differences in community composition.
- GAM smooths describe non-linear associations. Visual changes in slope are not formal thresholds unless a separate method estimates and tests those thresholds.
- Seasonal and temporal tests should be interpreted in light of repeated sampling by station and any residual temporal dependence reported by model diagnostics.

## Outputs and version control

`results/` and `documents/` remain available locally but are ignored by Git. This avoids committing large generated files and potentially non-public supporting documents. Any path whose file or directory name contains `old` is also ignored.

To verify the rules before the first commit:

```bash
git status --short
git check-ignore -v results/example.png documents/example.xlsx data/old_example.csv
```
