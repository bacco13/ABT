# Koutný comparison at 200 kPa

Koutný §5.1 reports that air accounts for 92–95% of the deflection energy in a 185SR14 example. This is an energy ratio for a particular tyre. Vertical tangent stiffness differentiates energy twice with respect to approach, so it depends on the shape of the volume-loss curve. Inextensible cords still constrain the deformation and carry pressure-induced tension even when their elastic work is omitted. [Koutný, pp. 52–56](https://wanderlodgegurus.com/database/Theory/TireGeometry.pdf#page=55)

## Controlled comparison

Both F1 calculations use the same inflated geometry from the 30 psi meridians, the same fixed bead and meridional lengths, and the same isothermal cavity work at 200 kPa gauge pressure. The first calculation uses the four prescribed arcs from the air-only audit. The second solves the static §5.2 free belt with road tangency and constant perimeter. It uses pneumatic belt tension and pneumatic radial support obtained from the same axisymmetric sector volume (V_A(R)).

$$
T = \frac{p_g}{2\pi}\frac{dV_A}{dR},\qquad
k_u = -\frac{p_g}{2\pi R}\frac{d^2V_A}{dR^2}.
$$

The §5.2 boundary calculation uses (v''''-(R^2 k_u/T)v''=0), with (R-v') as the free-arc radius. The circumferential support (k_v) is zero for the air-only probe. The radial and hoop-preload coefficients stay at their reference values during the free-arc solve. Both calculations recover (F_z) and (K_z) by differentiating the same full sector volume and gas work. This keeps the comparison focused on the equator shape. Koutný’s published §5.2 results also include circumferential support and use an integrated belt-and-foundation potential. [Koutný, pp. 54–59](https://wanderlodgegurus.com/database/Theory/TireGeometry.pdf#page=57)

| Model | Approach at 5.884 kN [mm] | Tangent [kN/m] | Equatorial chord [mm] |
|---|---:|---:|---:|
| Front, prescribed arcs | 19.26 | 216.8 | 171.7 |
| Front, free arc | 25.61 | 231.3 | 106.8 |
| Rear, prescribed arcs | 12.99 | 286.1 | 141.5 |
| Rear, free arc | 22.54 | 261.2 | 81.6 |
| Koutný 11×17, Table 6.4.2 | 21.40 | 302.8 | 99.0 |

The table value of 302.8 kN/m is the derivative of Koutný’s published force polynomial at 21.4 mm. His example uses a 300 mm equator radius and a 237 mm bead radius. The F1 front has a structural equator radius of about 347 mm and a 228.6 mm bead radius. Its pneumatic tension and radial support in this audit are 16.68 kN and 0.579 MN/m². The book’s 11×17 example has 17.44 kN and 0.436 MN/m², with a circumferential support of 0.291 MN/m². Higher line support by itself does not imply higher vertical point stiffness because the overall response depends on the belt’s curvature, tension and allowed deflection shape. [Koutný, Tables 6.4.1–6.4.2](https://wanderlodgegurus.com/database/Theory/TireGeometry.pdf#page=83)

The prescribed arcs flatten a long segment early and force pronounced changes of curvature into the transitions. The resulting air-only tangent starts high and falls with load. The solved free arc spreads the radial deformation around the tyre and makes the tangent much flatter, with a mild rise near 8 kN. This changes front (K_z) by about 15 kN/m at 5.884 kN and 38 kN/m at 8 kN. The front still misses the 250–350 kN/m target. Rear (K_z) lies in the band at this pressure.

An air-dominated response is compatible with these results. What remains unvalidated is the volume loss in the loaded F1 geometry. Our meridian sectors retain the unloaded crown profile and fixed shoulder attachment. Koutný §5.1 solves the belt-to-sidewall tangency as part of the meridian problem. Neither of these F1 closure tests resolves widthwise contact flattening or meridian compatibility between neighbouring sectors. Those modelling choices enter the derivatives of the volume directly. The loaded-radius submodel still uses its separate spring-damper.

## Reproduction

```sh
OPENBLAS_NUM_THREADS=1 python examples/tyre_koutny_air_comparison.py meridians > air_closure_comparison.csv
python examples/plot_tyre_koutny_air_comparison.py air_closure_comparison.csv koutny_free_arc_comparison.png
```
