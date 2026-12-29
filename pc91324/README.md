# PC-91324 · Five beams first beat radial illumination

**Five physical beams suffice to beat every radial power distribution in the high-thrust limit, and four cannot.** The five-beam design uses two reflected pairs of rim spots and one compensating spot near the center.

| Quantity | Certified result |
|---|---|
| Four physical beams | $0.01944<C_4<0.01995$ |
| Five physical beams | $C_5>0.02034$ |
| Thirty-three beams and unrestricted power | $0.02156<C_{33}\le C_\infty<0.02324$ |
| Directional power moment at any unrestricted maximizer | $\left\lVert\int_{s<\infty} e\,d\nu\right\rVert>0.22$ |

The [Zhang–Cui proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/12161) gives $C_{\rm rad}=0.02003053042143\ldots$, a 120-beam example above 0.020030579, and an upper bound of 0.0245. We use their [fixed reduction and radial comparison](https://github.com/DelicateNorman/spherical-sail-barrier/blob/3c9fc8dc2f52b3499641fdaeeb0e3a405383ea17/proof.md), §§2–4 and 6. An independent coarse radial enclosure suffices for the five-beam threshold. See also [Manchester and Loeb §6](https://doi.org/10.3847/2041-8213/aa619b) for the physical motivation.

This is a **partial result** for [Physics Commons PC-91324](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91324). Whether any fixed beam count attains the unrestricted optimum remains open. All bounds concern the leading coefficient as the thrust deficit goes to zero in the stated ray model.

## Proof and replay

Read [proof.md](proof.md) for the derivations and coverage arguments. Opposite rays give a two-point distribution with zero mean. Using both rays retains the depth shared by two perpendicular tests. The upper proof also bounds the angular imbalance of possible optimizers. The lower certificates cover entire polygon edges, so curved escape paths are included.

Run from this directory with Python 3.9 or newer. Only the standard library is used. No network, input downloads or package installation are required.

```sh
python -I -B -O moments.py
python -I -B -O four.py
python -I -B -O radial.py
python -I -B -O lower.py
python -I -B -O audit.py
python -I -B -O negative.py
```

- `moments.py` checks the unrestricted and constrained angular estimates.
- `four.py` bounds all three-rim-atom designs by 166,451 continuous regions and tail cases.
- `radial.py` independently checks $0.01995<C_{\rm rad}<0.02034$.
- `lower.py` reads the three `design*.json` files, checks strict wells and certifies each polygon using tangent minorants.
- `audit.py` independently evaluates the same polygons by rational Clenshaw recurrence and a midpoint convexity bound.
- `negative.py` checks that corrupt constants, missing intervals and broken constructions are rejected.

[check_output.txt](check_output.txt) records the local replay. This is a contributor verification suite for an expert-review problem. The scripts use explicit checks that remain active under Python optimization. The [work log](log.md) distinguishes exploratory searches from the final reproducible certificates. No optimizer or exploratory script is required to establish any bound.
