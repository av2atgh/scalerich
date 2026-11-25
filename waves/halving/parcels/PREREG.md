# Parcel test, fixed before download (2026-11-25)
Data: parcel polygons only (geometry; no owner names, no addresses requested). Wisconsin (US survey grid); control = metes-and-bounds state.
Counties: rural, drawn with numpy default_rng(20261125) from the alphabetical list of WI counties after removing the 8 most populous
(Milwaukee, Dane, Waukesha, Brown, Racine, Outagamie, Winnebago, Kenosha). One pilot county first (first drawn), then 5 more.
Shape: minimum rotated rectangle, sides w>=h in metres (EPSG:3071 or local projection). Keep rectangular parcels: area/rectangle area >= 0.95, area 1-160 acres.
Coherences in bins of k=log2(640 acres/A): C_side=|mean exp(2 pi i log2 l)| pooling l=w,h ; C_area=|mean exp(2 pi i log2(w h))| , bins two octaves wide, sliding by one
 (two octaves = one period of the side wave in A). Also phase relative to 1 mile = 1609.344 m.
Noise floor: 200 surrogates, each side multiplied by 2^U, U uniform(-1/2,1/2) independent.
Hypotheses:
 H1 (theory): C_side > C_area at small parcels, decay rate of ln C_area with k is 2x that of ln C_side (95% bootstrap interval of ratio contains 2, excludes 1);
    C_area = C_side^2 within 25%.
 H0a (common fate): ratio of decay rates 1. H0b (surveyor aims at acreage): C_area >= C_side. Either counts AGAINST the theory.
Not testable: recursive division itself; legal halving (record). Control expected at the floor for both.
Bootstrap over 1-mile blocks of parcels (spatial blocks), 500 resamples. Pilot results may reveal bugs, not change hypotheses; any change is logged here.

## Log of deviations (2026-11-25, after pilot + 2 counties seen)
- Last window 0.62-2.5 ac extends below the 1-acre cut (mistake in the plan): truncated, area coherence biased up. Report registered result AND result without it (post hoc).
- Post hoc diagnostic: is the phase distribution a broadened peak (diffusive noise, as in the theory) or sharp peak + uniform background (mixture)?
- Post hoc: estimated split noise from adjacent pairs not attempted.
