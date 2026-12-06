# Coin and bearing replay made from measured traces

```sh
python3 -B mis_mixture.py /path/to/MIS2019.zip
```

The replay builds 331 hybrid layouts from measured coin, ring-pull, isolated-bearing, and empty sweeps. It registers each sweep along X, subtracts an independent empty trace from each object trace, removes an edge-derived line, and centers the strongest feature near the central part of the scan. The estimated increment is tapered at the edges. The detector sees a new, uniformly traversed path built from these spatial profiles. Simulated object locations are the centers of these injected profiles. They are not surveyed positions from the dataset.

Each layout uses five distinct empty sweeps to supply its background, bearing reference, target reference and an empty-minus-empty sham. Source files recur between layouts. A coin-plus-bearing comparison uses linear addition and fixed separations of 0, 4, 8 and 12 cm. It does not include physical interaction between adjacent objects or reproduce the true motion in any recorded pass. The cross-soil threshold has separate 10% calibration caps for empty, bearing-only and sham layouts. A paired hit must localize near the injected center without a similar call in the corresponding bearing-only replay. At 0 cm the target and bearing centers coincide, so a hit measures a change in the alert, without spatial separation.

## Held-out results

These are localized hits at the stricter threshold. All counts are out of 331 hybrid layouts.

| Separation | Ground-scaled quadrature, paired target hits | Ground-scaled quadrature, paired sham hits | Plain quadrature, paired target hits | Plain quadrature, paired sham hits |
| --- | ---: | ---: | ---: | ---: |
| 0 cm | 100 | 5 | 104 | 0 |
| 4 cm | 78 | 8 | 36 | 0 |
| 8 cm | 69 | 2 | 42 | 0 |
| 12 cm | 17 | 2 | 12 | 0 |

The ground-scaled detector produced more localized calls from measured object increments than from empty-minus-empty increments at 4 and 8 cm. It also produced only 14/331 and 11/331 isolated-object hits at those respective locations, versus 78/331 and 69/331 when a bearing was added. That is evidence that a target can change the location or strength of the composite alert. It does not establish that the detector resolved two objects. The strict scaled detector still falsely called 20/115 Rocky bearing-only controls on holdout. The 12 cm result is sensitive to the short available spatial path and processing near the end of the sweep.

Use this hybrid replay as a stress test made from measured inputs. Keep physically measured mixed sweeps and a check that two objects are separately localized as the criteria for showing actual separation. [Full results by soil and scoring policy](mis-mixture-results.txt)

Source data and limitations are documented in the [measured sweep report](mis2019.md). The [material-score comparison](mis-material.md) uses directly measured isolated sweeps.
