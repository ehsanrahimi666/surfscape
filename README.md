# surfscape

**Composition and configuration in continuous landscape surfaces**

`surfscape` tests whether a continuous landscape metric, computed in a
window on a surface such as NDVI, canopy cover or habitat
suitability, responds to the values present in the window (composition), to
how those values are arranged in space (configuration), or to both. It applies
a battery of controlled changes to any metric, built-in or implemented in
another package, simulates landscapes with known spatial structure, and splits
the change in a metric between two dates into compositional and
configurational components.

The package is built on `terra`, with a C++ window kernel (via `Rcpp`) for its
22 built-in surface, texture, autocorrelation, entropy and lacunarity metrics.

## Installation

`surfscape` needs R (>= 4.1) and the `terra` package. It contains C++ code, so
installing from source needs a compiler: Rtools on Windows, the Xcode command
line tools on macOS.

```r
# From GitHub, latest version
install.packages("remotes")
remotes::install_github("ehsanrahimi666/surfscape")

# A specific version, by commit (version 0.4.0) or release tag
remotes::install_github("ehsanrahimi666/surfscape@36c9b56")
remotes::install_github("ehsanrahimi666/surfscape@v0.3.0")

# From a downloaded source archive
install.packages("surfscape_0.4.0.tar.gz", repos = NULL, type = "source")
```

Check that it works:

```r
library(surfscape)
packageVersion("surfscape")
```

On Linux, `terra` needs the GDAL, GEOS and PROJ system libraries; see
<https://github.com/rspatial/terra> if its installation fails.

## Quick start (runs as-is, no files needed)

```r
library(terra)
library(surfscape)

# a Gaussian random field with a practical range of 10 cells
z <- ss_simulate(120, 120, range = 10, seed = 1)

# 100 windows of 15 x 15 cells, 39 spatial permutations per window,
# and three composition tests
b <- ss_benchmark(z, metrics = c("sq", "ssk", "sent", "sr1", "gcon", "gcor"),
                  w = 15, n = 100, nperm = 39,
                  tests = c("permute", "shift", "scale", "reshape"), seed = 1)
print(b$summary[, c("metric", "category", "configuration_response",
                    "composition_response", "signif")], digits = 3)
```

```
  metric      category configuration_response composition_response signif
1     sq compositional                   0.00                3.418      0
2    ssk compositional                   0.00                5.857      0
3   sent compositional                   0.00                3.362      0
4    sr1         mixed                   8.80                0.746      1
5   gcon         mixed                  15.33                9.608      1
6   gcor         mixed                   6.62                0.545      1
```

A metric is **compositional** when random rearrangement of the values inside
a window leaves it unchanged, **configurational** when it responds to that
rearrangement but not to any change of the values that keeps their spatial
ordering, and **mixed** when it responds to both. Responses are expressed in
standard deviations of the metric among windows; `signif` is the proportion of
windows in which the observed arrangement differs significantly from random
arrangements (two-sided, alpha = 0.05).

## The tests

| test | values present | arrangement |
|---|---|---|
| `permute` (inside each window) | kept | destroyed |
| `shift` | level changed | kept |
| `scale` | spread changed | kept |
| `reshape` | shape changed, ranks kept | kept |
| `target` | distribution of another surface | kept |
| `rearrange` (whole landscape) | kept for the landscape | changed |

![The tests applied to a simulated landscape](man/figures/README-tests.png)

## Example 1: benchmark a metric from another package

Any function that maps a window to named numbers can be tested on the same
windows. Here Moran's I and Geary's C from `terra`:

```r
moran <- function(r) c(moran = unname(terra::autocor(r, method = "moran", global = TRUE)),
                       geary = unname(terra::autocor(r, method = "geary", global = TRUE)))
bf <- ss_benchmark(z, fun = moran, fun_input = "raster", w = 15, nperm = 39,
                   tests = c("permute", "shift", "scale", "reshape"),
                   cells = b$cells, seed = 1)
print(bf$summary[, c("metric", "category", "configuration_response",
                     "composition_response", "signif")], digits = 3)
```

```
  metric category configuration_response composition_response signif
1  moran    mixed                   6.83                0.649      1
2  geary    mixed                   7.15                0.713      1
```

Both are invariant to the shift and the stretch but respond to a change in the
shape of the value distribution, so they are mixed.

## Example 2: tests of graded strength

A complete permutation is a large change, and a shift of 0.5 standard
deviations a moderate one. To compare the responses to composition and to
configuration, run the tests at several strengths: `perm_fraction` permutes
only a fraction of the cells of each window, and `shift`, `scale`, `skew` and
`target` set the size of the composition tests. The `magnitude` of each test,
the root mean square change of the cell values in standard deviations of the
landscape, puts all tests on the same scale.

```r
for (f in c(0.05, 0.2, 1)) {
  r <- ss_benchmark(z, metrics = c("sr1", "gcon"), w = 15, nperm = 39,
                    tests = "permute", perm_fraction = f, cells = b$cells,
                    seed = 1)$responses
  print(cbind(perm_fraction = f, r[, c("metric", "response", "magnitude")]),
        digits = 3)
}
```

```
  perm_fraction metric response magnitude
1          0.05    sr1    0.775     0.278
2          0.05   gcon    1.345     0.278
  perm_fraction metric response magnitude
1           0.2    sr1     3.12     0.583
2           0.2   gcon     5.42     0.583
  perm_fraction metric response magnitude
1             1    sr1     8.82      1.31
2             1   gcon    15.33      1.31
```

![Responses at graded strengths](man/figures/README-strength.png)

Lag-1 autocorrelation (`sr1`) is invariant to shifts and stretches at every
strength. GLCM contrast with a fixed grey-level range responds to a stretch
more strongly than to a permutation of the same magnitude, and to a shift
weakly and irregularly, as values cross the fixed grey-level boundaries.

## Example 3: all built-in metrics on real NDVI

The package ships a 200 x 200 cell (6 x 6 km) landscape of Landsat 8 NDVI for
2013 and 2023, west of Isfahan, Iran (surface reflectance, 30 m, WGS 84 / UTM
zone 39N). The `target` test gives the 2013 surface the 2023 distribution of
values while keeping its spatial ordering.

```r
z1 <- rast(system.file("extdata", "ndvi_2013.tif", package = "surfscape"))
z2 <- rast(system.file("extdata", "ndvi_2023.tif", package = "surfscape"))
bn <- ss_benchmark(z1, w = 15, n = 100, nperm = 39,
                   tests = c("permute", "shift", "scale", "reshape", "target"),
                   target = z2, skew = 0, seed = 1)
plot(bn)
```

![Responses of the built-in metrics to composition and configuration changes](man/figures/README-benchmark.png)

Metrics computed from the values alone (moments, quantiles, entropy) sit on
the "invariant" line: no rearrangement of a window can change them.

## Example 4: decompose a change between two dates

`ss_decompose()` splits the change in a moving-window metric into a global
compositional component (the landscape-wide distribution of values changed), a
local compositional component (values moved between windows) and a
configurational component (values were rearranged inside windows). The three
add up to the observed change at every cell, up to floating-point rounding.

```r
d <- ss_decompose(z1, z2, metrics = c("sq", "sr1"), w = 15)
v <- values(d[[c("sr1_total", "sr1_global", "sr1_local", "sr1_config")]])
max(abs(v[, 1] - rowSums(v[, 2:4])), na.rm = TRUE)   # additivity
range(values(d[["sq_config"]]), na.rm = TRUE)        # zero for Sq
```

![Decomposition of the 2013-2023 change in lag-1 autocorrelation](man/figures/README-decomposition.png)

At the landscape level the window is the whole surface. Configurational
components of the order of 1e-15 are floating-point rounding: for metrics
computed from the values alone they are zero.

```r
print(ss_decompose_landscape(z1, z2, metrics = c("sq", "ssk", "sent", "sr1", "gcon")),
      digits = 3)
```

```
  metric value1 value2    total composition configuration share_config
1     sq  0.106  0.107  0.00151     0.00151      2.08e-17     1.38e-14
2    ssk  1.550  1.754  0.20379     0.20379     -1.41e-14     6.92e-14
3   sent  2.356  2.372  0.01622     0.01622      0.00e+00     0.00e+00
4    sr1  0.819  0.786 -0.03316    -0.00487     -2.83e-02     8.53e-01
5   gcon  1.612  1.916  0.30433     0.07809      2.26e-01     7.43e-01
```

The same split applies to two different landscapes of the same size, for
example the western and eastern halves of the example landscape. With
`match = "dimensions"` the second surface is compared cell by cell with the
first, whatever its coordinates:

```r
west <- z1[, 1:100, drop = FALSE]
east <- z1[, 101:200, drop = FALSE]
print(ss_decompose_landscape(west, east, metrics = c("sq", "sent", "sr1", "gcon"),
                             match = "dimensions"), digits = 3)
```

```
  metric value1 value2   total composition configuration share_config
1     sq  0.114 0.0874 -0.0264     -0.0264      4.86e-17     1.84e-15
2   sent  2.838 2.3691 -0.4685     -0.4685      0.00e+00     0.00e+00
3    sr1  0.794 0.8209  0.0268     -0.0348      6.15e-02     6.39e-01
4   gcon  3.852 2.0417 -1.8106     -1.0094     -8.01e-01     4.42e-01
```

Tied values are assigned to cells in cell order by default; `ties = "random"`
breaks ties at random, which can be used to check that ties do not affect the
result.

## Example 5: window size

```r
ss_scale_profile(z1, z2, metrics = c("sq", "sr1", "gcon", "slac"),
                 w_seq = c(5, 9, 15, 31))
```

![Share of the change attributed to configuration across window sizes](man/figures/README-scale.png)

## Example 6: decomposed change around field sites

```r
pts <- read.csv(system.file("extdata", "sites.csv", package = "surfscape"))
ss_extract(d, pts, radii = c(150, 300, 600))
```

## Using your own data

```r
# Template: replace the paths with your own
library(terra); library(surfscape)
z1 <- rast("ndvi_date1.tif")      # both dates on the same grid
z2 <- rast("ndvi_date2.tif")

b <- ss_benchmark(z1, w = 15, n = 100, nperm = 39,
                  tests = c("permute", "shift", "scale", "reshape", "target"),
                  target = z2, seed = 1)
write.csv(b$responses, "benchmark_responses.csv", row.names = FALSE)

d <- ss_decompose(z1, z2, metrics = c("sq", "sr1", "gcon"), w = 15)
writeRaster(d, "decomposition_w15.tif", overwrite = TRUE)
```

Large rasters are processed in blocks of rows that overlap by half a window,
which gives the same values as a single in-memory pass. Rasters that terra
writes to disk are stored in single precision by default; call
`terraOptions(datatype = "FLT8S")` first to keep double precision. Metrics that bin values (`sent`, `srao`, `slac` and the GLCM textures)
use the joint value range of both dates by default, so that their values are
comparable between dates.

## Main functions

| Function | Purpose |
|---|---|
| `ss_benchmark()` | responses of any metric to composition and configuration tests of chosen strength, their magnitudes, and the classification |
| `ss_benchmark_combine()` | pool results computed on separate windows or landscapes |
| `ss_perturb()` | the controlled changes |
| `ss_simulate()` | Gaussian random field landscapes with known structure |
| `ss_decompose()` | three-way decomposition of change in moving windows |
| `ss_decompose_landscape()` | compositional and configurational parts of the difference between two dates or two landscapes |
| `ss_scale_profile()` | the decomposition across window sizes |
| `ss_metrics()` | moving-window metric maps |
| `ss_rank_transfer()` | one surface's spatial ordering with another surface's values |
| `ss_extract()` | decomposed change in buffers around points |
| `ss_metric_list()` | catalogue of the built-in metrics |

## Bundled data

- `inst/extdata/ndvi_2013.tif`, `ndvi_2023.tif`: a 200 x 200 cell landscape of
  NDVI computed from Landsat 8 OLI Collection 2 Level-2 surface reflectance
  (scenes LC08_L2SP_164037_20130730_20200912_02_T1 and
  LC08_L2SP_164037_20230811_20230818_02_T1), 30 m, WGS 84 / UTM zone 39N;
  `inst/scripts/make_extdata.R` documents how they were made.
- `inst/extdata/sites.csv`: example site coordinates on the same grid.

## Getting help

- Help for a function: `?ss_benchmark`
- Tutorial: `vignette("surfscape")`, also as `manual/surfscape-tutorial.pdf`
- Reference manual: `manual/surfscape-manual.pdf`
- Questions and bug reports: <https://github.com/ehsanrahimi666/surfscape/issues>

## Citation

Rahimi, E. & Jung, C. (2026) surfscape: composition and configuration in
continuous landscape surfaces. R package version 0.4.0.
<https://github.com/ehsanrahimi666/surfscape>

The methods are described in a manuscript under review in *Landscape Ecology*.

## Licence

GPL-3
