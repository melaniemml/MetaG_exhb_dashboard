# How pipeline choice shapes metagenomic plant disease diagnosis: An interactive dashboard

An interactive Quarto dashboard (Shiny server) where visitors toggle the decisions
tested in the study (keep or remove potato reads; targeted, standard or comprehensive
database) and compare the results side by side.

## Naming in the data bundle

`prep_dashboard_data.R` displays "Healthy" as "Mock inoculated" (samples KH1-KH3 become KM1-KM3) and renames sample KH4
(treatment: Pectobacterium) to KP6. Both are set in `treatment_names` / `sample_renames`
near the top of the script; edit them there and rebuild if you want different names.

## Files

| File | What it is |
|---|---|
| `dashboard.qmd` | The dashboard (layout, inputs, server logic). |
| `helpers.R` | All plotting and tile functions, so `dashboard.qmd` stays readable. |
| `styles.scss` | Exhibition styling (compiled into the Quarto theme). |
| `images/` | The two Methods figures shown on the About tab (embedded into the page at start-up). |
| `dashboard_data.rds` | Small precomputed bundle (about 85 KB) the app reads at start-up. |
| `prep_dashboard_data.R` | Rebuilds `dashboard_data.rds` from `merged_ps_MetaG_opinion.rds`. |

The app does not need phyloseq or Bioconductor at run time.

## Requirements

* Quarto 1.4 or newer (theme: Bootswatch Sandstone) (tested with 1.11.9)
* R packages: `shiny`, `ggplot2`, `dplyr`, `tidyr`, `scales`, `RColorBrewer`, `rmarkdown`, `knitr`
* Only to rebuild the data bundle: `vegan`, `shapes`, `tibble`

## Rebuild the data bundle

```bash
Rscript prep_dashboard_data.R merged_ps_MetaG_opinion.rds dashboard_data.rds
```

It reads the phyloseq object's raw slots with base R, applies the same genus-name
cleaning and signal-strength rule as the manuscript figure, and recomputes the CLR
ordinations, Procrustes fits, generalized Procrustes (GPA, scale + reflect, all six pipelines) and Mantel tests (999 permutations, fixed seed).

## Pipeline codes

P = potato (host) reads kept, NP = potato reads removed;
T = targeted, S = standard, L = comprehensive database.

