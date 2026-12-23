# Saved figures

Both saved figures, `AccretR_composition_result_plot.png` and `AccretR_body_result_plot.png`, showed only their first histogram. The rest of the page was blank. The error is in v2.0.0 as well.

## Cause

`multiplot()` draws all histograms on one page and copies the page with `grid.grab()`. The histograms use the same names for their parts, so each copied part overwrote an earlier one. R warned about it: "one or more grobs overwritten (grab WILL not be faithful; try 'wrap.grobs = TRUE')".

## Change

`grid.grab(wrap.grobs = TRUE)` keeps the parts of each histogram separate, as the R warning suggests. No equation or number changes.

## Expected results, set before the code was changed

- Every panel of both saved figures has something drawn in it: 6 panels for the body figure, and 14 to 18 for the composition figure, depending on how many of Ni, Cr, Mn and P have values.
- The warning about overwritten parts no longer appears.
- All numerical results are unchanged.

## Measured results

With R 4.3.3, for Enceladus with 30 bodies and seed 1, the share of dark pixels in each panel shows whether a histogram is there.

| Figure | Panels with a histogram, before | Panels with a histogram, after |
|---|---|---|
| Composition | 1 of 18 | 18 of 18 |
| Body properties | 1 of 6 | 6 of 6 |

The warning no longer appears, so the tests no longer hide it. All seven v2.0.0 reference runs match.
