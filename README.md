
# photobiology <img src="man/figures/logo.png" align="right" width="120"/>

<!-- badges: start -->

[![CRAN
version](https://www.r-pkg.org/badges/version-last-release/photobiology)](https://cran.r-project.org/package=photobiology)
[![cran
checks](https://badges.cranchecks.info/worst/photobiology.svg)](https://cran.r-project.org/web/checks/check_results_photobiology.html)
[![photobiology status
badge](https://aphalo.r-universe.dev/badges/photobiology)](https://aphalo.r-universe.dev/photobiology)
[![R-CMD-check](https://github.com/aphalo/photobiology/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/aphalo/photobiology/actions/workflows/R-CMD-check.yaml)
[![Documentation](https://img.shields.io/badge/documentation-photobiology-informational.svg)](https://docs.r4photobiology.info/photobiology/)
[![doi](https://img.shields.io/badge/doi-10.32614/CRAN.package.photobiology-blue.svg)](https://doi.org/10.32614/CRAN.package.photobiology)
<!-- badges: end -->

Package ‘**photobiology**’ defines a system of classes for storing
spectral data and accompanying metadata. For each of these classes
specialised summary methods, maths operators and functions are provided.
In addition, classes for storing collections of objects of the classes
for individual spectra are defined as well as ‘apply’ functions.
Extraction and replacement operators are implemented.

Functions for calculation of the position of the sun, times of sunrise
and sunset, day length and night length are also available. Starting
from ‘photobiology’ 0.12.0 they are imported from package
‘SunCalcMeeus’, which is a spin-off of ’photobiology. *If you only use
these functions, you can attach or load ‘SunCalcMeeus’ instead of
‘photobiology’, otherwise, the only visible change is that the on-line
help is at [a separate
site](https://docs.r4photobiology.info/SunCalcMeeus/).*

Functions for the estimation of evapotranspiration and the energy
balance of vegetation have been migrated to package
[‘photobiologyPlants’](https://docs.r4photobiology.info/photobiologyPlants/)
as they are related to vegetation. To use them with this version of
package ‘photobiology’, please, add `library(photobiologyPlants)` to
your code.

The package supports storage and manipulation of data for radiation
quantities and for optical properties of objects and solutes, as well as
response and action spectra for photobiological, photochemical and
photoelectrical responses.

This package is the core of a suite of R packages for photobiological
calculations described at the
[r4photobiology](https://www.r4photobiology.info) web site and in the
vignette [The R for Photobiology
Suite](https://docs.r4photobiology.info/photobiology/articles/userguide-0-r4p-introduction.html).

## Examples

### Individual spectra

The first example shows you how to estimate solar irradiance in W/m2
under a filter. We use a measured solar spectrum and a measured filter
transmission spectrum.

``` r
library(photobiology)
e_irrad(sun.spct * yellow_gel.spct)
#> E_Total 
#> 146.506 
#> attr(,"time.unit")
#> [1] "second"
#> attr(,"radiation.unit")
#> [1] "total energy irradiance"
```

``` r
summary(sun.spct)
#> Summary of source_spct [522 x 3] object: sun.spct
#> Wavelength range 280-800 nm, step 0.9230769-1 nm
#> Label:  sunlight, simulated 
#> Measured on  2010-06-22 09:51:00  UTC
#> Measured at 60.20911 N, 24.96474 E; Kumpula, Helsinki, FI 
#> Variables:
#>  w.length: Wavelength [nm]
#>  s.e.irrad: Spectral energy irradiance [W m-2 nm-1]
#>  s.q.irrad: Spectral photon irradiance [mol s-1 m-2 nm-1] 
#> --
#>     w.length       s.e.irrad        s.q.irrad        
#>  Min.   :280.0   Min.   :0.0000   Min.   :0.000e+00  
#>  1st Qu.:409.2   1st Qu.:0.4115   1st Qu.:1.980e-06  
#>  Median :539.5   Median :0.5799   Median :2.929e-06  
#>  Mean   :539.5   Mean   :0.5160   Mean   :2.407e-06  
#>  3rd Qu.:669.8   3rd Qu.:0.6664   3rd Qu.:3.155e-06  
#>  Max.   :800.0   Max.   :0.8205   Max.   :3.375e-06
```

The third example shows how metadata are stored as attributes.

``` r
str(sun.spct)
#> src_spct [522 × 3] (S3: source_spct/generic_spct/tbl_df/tbl/data.frame)
#>  $ w.length : num [1:522] 280 281 282 283 284 ...
#>  $ s.e.irrad: num [1:522] 0 0 0 0 0 0 0 0 0 0 ...
#>  $ s.q.irrad: num [1:522] 0 0 0 0 0 0 0 0 0 0 ...
#>  - attr(*, "spct.tags")= logi NA
#>  - attr(*, "multiple.wl")= num 1
#>  - attr(*, "spct.version")= num 3
#>  - attr(*, "time.unit")= chr "second"
#>  - attr(*, "bswf.used")= chr "none"
#>  - attr(*, "when.measured")= POSIXct[1:1], format: "2010-06-22 09:51:00"
#>  - attr(*, "where.measured")= tibble [1 × 3] (S3: tbl_df/tbl/data.frame)
#>   ..$ lat    : num 60.2
#>   ..$ lon    : num 25
#>   ..$ address: chr "Kumpula, Helsinki, FI"
#>  - attr(*, "what.measured")= chr "sunlight, simulated"
#>  - attr(*, "how.measured")= chr "Simulated using 'libRadtran'. Average for one hour, centred approximately on local solar noon."
#>  - attr(*, "comment")= chr "Simulated solar spectrum obtained with 'libRadtran' radiation transfer model using satellite-based estimates of"| __truncated__
```

### Collections of spectra

``` r
summary(sun_evening.mspct)
#> Summary of source_mspct [5 x 1] object: sun_evening.mspct
#> # A tibble: 5 × 8
#>   spct.idx class  dim   w.length.min w.length.max colnames multiple.wl time.unit
#>   <chr>    <chr>  <chr>        <dbl>        <dbl> <list>         <dbl> <Duratio>
#> 1 time.01  sourc… [1,5…          290        1000. <chr>              1 1s       
#> 2 time.02  sourc… [1,5…          290        1000. <chr>              1 1s       
#> 3 time.03  sourc… [1,5…          290        1000. <chr>              1 1s       
#> 4 time.04  sourc… [1,5…          290        1000. <chr>              1 1s       
#> 5 time.05  sourc… [1,5…          290        1000. <chr>              1 1s
```

``` r
q_irrad(sun_evening.mspct, scale.factor = 1e6, attr2tb = "when.measured")
#> # A tibble: 5 × 3
#>   spct.idx Q_Total when.measured      
#>   <fct>      <dbl> <dttm>             
#> 1 time.01     132. 2023-06-12 18:38:00
#> 2 time.02     126. 2023-06-12 18:39:00
#> 3 time.03     130. 2023-06-12 18:40:00
#> 4 time.04     134. 2023-06-12 18:41:00
#> 5 time.05     151. 2023-06-12 18:42:00
```

## Installation

Installation of the most recent stable version from CRAN:

``` r
install.packages("photobiology")
```

Installation of the current unstable version from R-Universe CRAN-like
repository:

``` r
install.packages('photobiology', 
                 repos = c('https://aphalo.r-universe.dev', 
                           'https://cloud.r-project.org'))
```

The two approaches above, automatically install dependencies.

Installation of the current unstable version from GitHub:

``` r
# install.packages("remotes")
remotes::install_github("aphalo/photobiology")
```

Installation from GitHub sources does not automatically install
dependencies. Once package ‘photobiology’ is installed, installation of
the remaining or missing packages in the suite from CRAN (or by adding
the repository information as above, also from R-Universe):

``` r
intalled_pkgs <- installed.packages()[ , 1]
missing_pkgs <- setdiff(photobiology::r4p_pkgs, intalled_pkgs)
if (length(missing_pkgs) > 0) {
 install.packages(missing_pkgs)
}
```

## Documentation

HTML documentation is available at
(<https://docs.r4photobiology.info/photobiology/>), including two *User
Guides*.

Two articles introduce the basic ideas behind the design of the suite
and describe its use: Aphalo P. J. (2015)
(<https://doi.org/10.19232/uv4pb.2015.1.14>) and Aphalo P. J. (2016)
(<https://doi.org/10.19232/uv4pb.2016.1.15>).

A book is under preparation, and the draft is currently available at
(<https://leanpub.com/r4photobiology/>).

A handbook written before the suite was developed contains useful
information on the quantification and manipulation of ultraviolet and
visible radiation: Aphalo, P. J., Albert, A., Björn, L. O., McLeod, A.
R., Robson, T. M., & Rosenqvist, E. (Eds.) (2012) Beyond the Visible: A
handbook of best practice in plant UV photobiology (1st ed., p. xxx +
174). Helsinki: University of Helsinki, Department of Biosciences,
Division of Plant Biology. ISBN 978-952-10-8363-1 (PDF),
978-952-10-8362-4 (paperback). PDF file available from
(<https://hdl.handle.net/10138/37558>).

## Contributing

Pull requests, bug reports, and feature requests are welcome at
(<https://github.com/aphalo/photobiology>).

## Citation

If you use this package to produce scientific or commercial
publications, please cite according to:

``` r
citation("photobiology")
#> To cite package ‘photobiology’ in publications use:
#> 
#>   Aphalo, Pedro J. (2015) The r4photobiology suite. UV4Plants Bulletin,
#>   2015:1, 21-29. DOI:10.19232/uv4pb.2015.1.14
#> 
#> A BibTeX entry for LaTeX users is
#> 
#>   @Article{,
#>     author = {Pedro J. Aphalo},
#>     title = {The r4photobiology suite},
#>     journal = {UV4Plants Bulletin},
#>     volume = {2015},
#>     number = {1},
#>     pages = {21-29},
#>     year = {2015},
#>     doi = {10.19232/uv4pb.2015.1.14},
#>   }
```

## License

© 2012-2026 Pedro J. Aphalo (<pedro.aphalo@helsinki.fi>). Released under
the GPL, version 2 or greater. This software carries no warranty of any
kind.
