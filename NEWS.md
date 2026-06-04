# CSDownscale 0.0.3 (Release date: 2026-06-04)
- The na.rm option has been removed from Intbc, as in the other CSDownscale functions. Within the scope of the library, it is always treated as TRUE.
- The default value of the wet.day parameter in Intbc has been set to FALSE.
- Errors caused by importing some functions from other packages have been resolved.
- Update README.md
- Add missing reference Ramon et al., 2021 to DESCRIPTION

# CSDownscale 0.0.2 (Release date: 2026-03-04)
- Maintainer change.
- Specify dependency imports in Interpolation.R

# CSDownscale 0.0.1 (Release date: 2025-11-27)
- This package provides tools for statistical downscaling, bias correction and regridding of (sub)seasonal to decadal climate predictions. It is intended to generate high resolution local climate information from coarse scale predictions for a wide range of climate sensitive sectors. The package was developed within the Impetus4Change (101081555), ASPECT (101081460), HARMONIZE (224694/Z/21/Z) and BOREAS (PID2022-140673OA-I00) projects and implements the methods described in Duzenli et al. (2024) <doi:10.5194/egusphere-egu24-19420>.
