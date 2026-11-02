# Noise-Aware Surveillance (NAS) Epidemic Risk Prediction

> 
> An interactive city-level infectious disease surveillance model based on search data noise separation

---

## Overview

This project implements a Noise-Aware Surveillance (NAS) model for urban-scale epidemic risk prediction, built on official COVID-19 case data, Baidu search index data, and city socioeconomic indicators.
By explicitly separating background noise and epidemic signals in search behavior, and adopting city-specific warning thresholds, the tool effectively reduces false alarms caused by heterogeneous search baselines across cities.

---

## Environment Requirements

- **R** ≥ 4.1.0 (recommended: 4.1.2)
- **R packages**: `shiny`, `shinycssloaders`, `ggplot2`, `dplyr`, `xts`, `fitdistrplus`, `lubridate`, `rstudioapi`
- **Browser**: Chrome / Edge / Firefox (latest version)
- **Recommended IDE**: RStudio (latest version)
