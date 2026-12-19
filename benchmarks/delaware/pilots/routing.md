# Channel travel time and gauge timing

This diagnostic uses the **512-rank PNNL reference year**, April 2013 through March 2014, following a continuous year of spin-up on the [reconstructed Delaware case](../README.md). The [four-day timing pilot](README.md) covers a separate interval. All published gauge scores retain the original times. The lag scan below only helps diagnose timing.

Run [check_routing.py](check_routing.py) with Python 3.11+ and NumPy. Supply `static02.tgz` or an extracted `input/` directory and a [validation report](../validation/README.md) containing `budgets.csv`, `usgs/matched_daily.csv` and `usgs/scores.csv`. The command reads these files and prints the results without writing any data.

```sh
python check_routing.py /data/packages/static02.tgz /data/annual/report --run reference
```

The annual reference used the PNNL product and case hashes in [products.csv](tables/products.csv). The continuous `Budget.csv` SHA-256 was `7f2bf7a480aed90ae19e49403720ce4f5c025c12245b998590ff4bd3c3a4f9e8`.

## What the check measures

[PNNL channel routing](https://github.com/pnnl/DHSVM-PNNL/blob/29da29452ab516bb10eb72a5b7bc7a845c4bcd08/DHSVM/sourcecode/channel.c#L306) treats each reach as a linear reservoir. For reach length `L` in m, slope `S`, bank height `H` in m and Manning coefficient `n`, the model uses

```text
v = sqrt(S) × (0.75 H)^(2/3) / n
K = v / L
τ = 1 / K
X = exp(−K Δt)
storage_end = X × storage_start + (1 − X) × inflow_rate / K
outflow_volume = inflow_rate × Δt − (storage_end − storage_start)
```

The inflow rate includes lateral inputs. The script sums `τ` from each cell's first stream reach through the gauge reach, then averages over contributing cells. It uses the [packaged first-channel links](../terrain/network.py) as a drainage proxy. This assumes uniform inputs per cell and omits hillslope travel. The floor column is the part of that mean contributed by reaches at the imposed minimum slope of 10⁻⁵.

The script independently calculates Pearson `r` from 365 paired Eastern civil days and checks it against the unshifted score. For each integer lag `d` from −20 to +20 it correlates observed flow on day `t` with simulated flow on day `t + d` using the `365 − |d|` overlapping days. Positive lag means a later model response. The maximum correlation uses the same data used to choose the lag. It is descriptive and cannot serve as an independent validation score.

| Gauge | Reach | Area (km²) | Mean τ (days) | Floor (days) | Unshifted r | Best lag (days) | r at lag |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 01463500 Delaware at Trenton | 8883 | 17,563.327 | 5.606 | 2.055 | 0.562 | +3 | 0.727 |
| 01474500 Schuylkill | 8737 | 4,885.175 | 3.945 | 2.437 | 0.450 | +2 | 0.654 |
| 01465798 Poquessing | 7071 | 54.910 | 0.177 | 0.000 | 0.744 | 0 | 0.744 |
| 01467048 Pennypack | 7729 | 129.357 | 0.174 | 0.022 | 0.735 | 0 | 0.735 |
| 01467081 South Branch Pennsauken | 6001 | 22.680 | 0.101 | 0.000 | 0.785 | 0 | 0.785 |
| 01467087 Frankford | 7360 | 77.452 | 0.086 | 0.000 | 0.696 | 0 | 0.696 |
| 01467150 Cooper | 6908 | 46.948 | 0.160 | 0.009 | 0.781 | 0 | 0.781 |
| 01477000 Chester | 7828 | 156.379 | 0.125 | 0.001 | 0.703 | 0 | 0.703 |
| 01481500 Brandywine | 8473 | 824.458 | 0.920 | 0.417 | 0.627 | +1 | 0.774 |

## Interpretation

The three longest estimated channel travel times coincide with positive lags. The slope floor affects 1,204 of 8,943 reaches, or 1,040.74 of 17,732.60 km. It accounts for about 62% of the estimated Schuylkill time. Inspect the elevation profile, flat reaches and provisional bank heights and roughness before attributing a systematic lag to a clock offset. The [effective cut width](https://github.com/pnnl/DHSVM-PNNL/blob/29da29452ab516bb10eb72a5b7bc7a845c4bcd08/DHSVM/sourcecode/DHSVMChannel.c#L320) affects land storage geometry. Width does not enter `K`.

The sum of nominal rectangular bankfull volumes (`width × bank height × length` from the channel classes and reach network) is **345.4 million m³**. Simulated channel storage *increased* by **829.0 million m³** over the evaluation year. This exceeds twice that geometric scale. The linear reservoirs have no bankfull cap or explicit floodplain spill. Their storage should therefore be interpreted cautiously. The increase retained water and reduced annual terminal outflow by about 24.86 mm of basin depth relative to channel inflow.

The calculation cannot isolate the cause of high annual flow at interior gauges. Examine catchment precipitation, evapotranspiration, snow and land storage changes, reservoir operations and diversions separately. Uniform daily precipitation disaggregation, uncertain reach geometry and a single year also limit the timing interpretation.
