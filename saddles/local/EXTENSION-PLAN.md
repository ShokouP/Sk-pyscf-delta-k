# Measuring what the last few directions buy

29 December 2026. The [oxygen](README.md) and [rhodium](RHODIUM.md) replays and their full readouts are already known. This extension tests whether a tighter estimate can stop earlier on the same structures. It uses no full spectral endpoints or reference eigenvectors to choose a direction.

1. Compare the existing common-block bound to separate shifted-inverse bounds and a new one-sided determinant comparison. Use the same products, including all six rigid probes. Compare the bounds at fixed observations as well as the counts produced by different stopping decisions.
2. Include shared unstable roots via a scalar fixed-point representation. Check the combined log readout, including the sine correction for oxygen and the separate Bell convention for rhodium. Retain the older independent bounds as a fallback whenever their intersection is narrower. Test the algebra on independent controlled synthetic problems before drawing conclusions from either chemical data set.
3. Target a width of 0.00004 in each structure's per-label log readout. Record any unresolved negative or thermal pole, false enclosure or loss of orthogonality. At minimum geometries also try a second target with an exact rigid kernel imposed explicitly. The original archived matrices and a reprojected model must remain distinct.
4. Compare local Cartesian truncation and the uncorrected difference of compressed traces on the same observations, paying separately for every extra product. A point prediction and an interval with a specified width answer different questions. A compatible pair with separated readouts is a lower bound only in the stated matrix completion model. No speedup in electronic structure follows from a product count alone.

[License](../LICENSE.md)
