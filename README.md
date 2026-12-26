# A floating disk on a saddle

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers (50% each, including supervision and computing resources).

[Research note](proof.pdf) · [Text](proof.md) · [Selected technical checks](trace.jsonl)

Our question concerns the next term of the minimum energy in (1). The proposed 7/4 exponent is measured in inverse square root stiffness. Section 2 states the bounds submitted for review. Neither their proof nor the question assumes that a minimizer is smooth or even exists.

## Reproduce

Tested with Python 3.12, SymPy 1.14.0, SciPy 1.18.1 and NumPy 2.5.5. Run without disabling assertions, from this directory. No external data required.

```sh
python check.py
OPENBLAS_NUM_THREADS=1 python trial.py
OPENBLAS_NUM_THREADS=1 python physical.py
OPENBLAS_NUM_THREADS=1 python stress.py
```

- **check**: Recover 27/128 and 2/3 in units of pi. Derive the radial identities in the variable p = sqrt(Q). Reject the baseline without the exterior contribution, a missing line force, and a doubled radial integral.
- **trial**: Approximate (3) for (7). Outputs epsilon, multiplier of sqrt(epsilon) in the angular regularization, radial and angular sizes, leading decrease divided by epsilon, scaled trial remainder, scaled exterior correction, and the extra scaled cost that penalizing negative hoop strain would introduce. The implicit radial profile is evaluated in log variables; integrate from the inside with a Legendre interpolation matrix. The angular derivative at fixed radius includes the derivative of the moving radial coordinate. The last block changes the multiplier: at epsilon 1e-7, multiplier 1.25 gave about 1.17 for the scaled trial remainder versus 2.18 with multiplier one.
- **physical**: Integrate the profile ODE directly, use radial differences and Simpson quadrature, interpolate neighbors at equal physical radii, then take angular differences. For epsilon 1e-4 this gave leading ratios 2.092669, 2.092138, 2.092033 as both resolutions doubled, compared with 2.0920015 in the first calculation.
- **stress**: Differentiate the potential via the depth and angular scale, sample the hoop stress and radial Schur complement on two grids. For this numerical check only, replace the smooth cutoff in (12) by the C2 polynomial 1-10u^3+15u^4-6u^5, with u the argument doubled minus one and clipped to [0,1]. At epsilon 1e-7 the multiplier 16 gives a negative hoop stress near -0.224, and the sample must reject it. With multiplier 32 the samples pass. The theorem uses an unspecified sufficiently large multiplier, not this numerical value.

The trial calculations truncate the radial coordinate z at 24 and 20 respectively, neglecting exponential tails and the remote interior cutoff. The stress calculation clips the profile argument at 100. These are floating-point probes of prescribed fields, not strict energy enclosures, minimization algorithms or resolution of the limit. Finer grids may be needed as the regularization shrinks. The inequalities in the note are analytical.

## Scope and search, 26 December 2026

We used the flat disk on a prescribed saddle from [Schrecengost et al.](https://arxiv.org/abs/2409.13042), the energy calculation of [Ripp et al.](https://arxiv.org/abs/2612.30446), and the axisymmetric finite-stiffness comparison in [Timounay et al.](https://arxiv.org/abs/2107.09128). [Tobasco](https://arxiv.org/abs/1906.02153) concerns curved shells on a planar bath. [PC-90690](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90690) concerns a disk confined in a ball, not this liquid and tensile energy.

Searches included Crossref, OpenAlex records and citations, DataCite, Physics Commons catalogs and GitHub issues, using identifiers, titles, author names and combinations of floating membrane/shell, curvotaxis, wrinkle patterns and stretching. We found no statement or resolution of this particular next-order question. Coverage is incomplete; some queries were rate limited. The exponential radial tails, free compression and harmonic exterior are specific to the setup in the note; no finite bending result is claimed.

Rebuild with Pandoc and TeX Live:

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, analysis, writing, code and checks. The JSONL is a selection of technical outputs, including a failed narrow cutoff and a corrected interpolation error, not a full transcript.

Text and data: CC BY 4.0. Code: Apache-2.0.
