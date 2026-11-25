# Index runs, results (third-party R-tree code, 2026-11-25)
T1: Hilbert R-tree, defer 1, even split, 4 seeds, no free parameter in the prediction. k = decay of the relative wave, w = frequency.
cap | k fit (seed sd) | k theory | ratio | w fit | w theory | wave explains
38  | 1.605 (.217) | 1.572 | 1.02 | 9.111 | 9.071 | 95.3%   (kappa>1, outside criterion)
62  |  .983 (.054) |  .963 | 1.02 | 9.138 | 9.108 | 98.4%
126 |  .469 (.021) |  .472 |  .99 | 9.108 | 9.102 | 99.6%
254 |  .235 (.010) |  .234 | 1.00 | 9.083 | 9.087 | 99.7%
510 |  .131 (.004) |  .116 | 1.13 | 9.079 | 9.077 | 99.2%
slope ln k vs ln b (kappa<1): -0.96. Registered verdict PASS. cap 510: +13%, ~3.5 seed sd, inside the 15% margin, explained after the fact by the registered two-harmonic fit: 3 to 6 harmonics give 1.01-1.02 (cap 254 then .97).
T2: uneven random split (URS).
cap m | k fit (seed sd) | k theory | ratio | w fit | w theory
126 .45 | .660 (.026) | .721 | .92 | 9.112 | 9.106
254 .45 | .445 (.015) | .483 | .92 | 9.106 | 9.099
126 .40 | 1.447 (.129) | 1.623 | .89 | 9.160 | 8.982  (kappa>1)
254 .40 | 1.232 (.098) | 1.193 | 1.03 | 8.840 | 9.044  (kappa>1; w off 2.3%)
Uneven random splits raise k (126: .469 -> .660 -> 1.447; 254: .235 -> .445 -> 1.232). Registered verdict PASS. 
T3 (R*-tree orientations, d=2), exponents of Var N and Var D over the last factor 4^2; data [seed bootstrap 95%], model [300 groups].
cap seeds | N data | N model | D data | D model
30  first 60 | 1.00 [.89,1.12] | 1.04 [.91,1.17] | 1.18 [.99,1.38] | 1.02 [.85,1.18]
30  new 240  | 1.01 [.96,1.06] |  .98 [.91,1.04] | 1.19 [1.09,1.29] | .98 [.90,1.06]
94  first 60 | 1.02 [.90,1.15] | 1.08 [.99,1.18] | 1.22 [1.10,1.34] | 1.36 [1.26,1.44]
94  new 240  | 1.01 [.95,1.08] | 1.07 [1.02,1.12] | 1.17 [1.10,1.23] | 1.38 [1.34,1.43]
190 first 60 | 1.29 [1.20,1.37] | 1.38 [1.31,1.45] | 1.42 [1.31,1.53] | 1.59 [1.52,1.67]
Registered verdict (60 seeds): narrow FAIL. Replication: FAIL at both capacities. Counts N follow the model within .1 everywhere. Orientations D do not: super-linear at cap 30 where none is predicted; weaker than predicted at 94, 190; no difference between 30 and 94. Var D/x at the end: cap 30 1.10 (model .54), cap 94 .99 (model 1.83). The capacity threshold for orientations is NOT supported by the R*-tree.

T2 CORRECTION: theory column above used floor(m n) for the lowest rank; the code uses ceil. Corrected theory .652 1.440 .447 1.193; ratios 1.01 1.00 1.00 1.03 (registered-theory ratios .92 .89 .92 1.03).
