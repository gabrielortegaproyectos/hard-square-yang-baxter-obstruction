# Checks by statement

Each finite statement of the paper *Hard hexagons, hard squares and Yang–Baxter
families of face weights* (G. Ortega and E. Peña-Ancavil,
[arXiv:2611.06780](https://arxiv.org/abs/2611.06780)), and the check that covers it.
The first arXiv version was titled *A local Yang–Baxter obstruction for the
hard-square model*.

- **Numbering** follows the J. Phys. A version. `verify_certificates.py` is the
  ancillary file of arXiv v1, kept byte for byte, so some of its messages use the
  numbering of arXiv v1; where that differs, it is given in brackets. Results are
  also named, because numbers may change between versions.
- **Exactness.** Checks are exact (rational or integer arithmetic) unless
  marked *(float)*.
- **Role of the code.** Every proof in the paper can be read without the code,
  which only guards against arithmetic slips. Propositions 4.1 and 4.2 are the
  exception: the paper presents them as computer-assisted, and the modules below
  are their support.

Run `python verify_certificates.py --groebner --classify`. The section
headers below match the headers printed by the script.

## Binary seven-weight faces

| Paper statement | Check |
|---|---|
| (2.4) the seven admissible binary faces | exactly seven admissible binary faces |
| (3.1)–(3.7), equations with a pure hard-square middle face | 18 nonzero boundary equations; displayed equations agree with the enumeration |
| Theorem 3.1 (Binary certificate), identity (3.8) | the combinations giving `E1`–`E4`; division-free certificate |
| Paragraph after Theorem 3.3, companion `r5 p2 r3 = 0` for unstaggered weights | `E5 = eq(0,0,0,0,0,0)` and the identity for `A^2 D r5 p2 r3` |
| Remark 3.2 (Orientations and scalar factors) | scalar-factor identities |
| Theorem D.1 (Near-full support), branches (D.1)–(D.2) [arXiv v1: Theorem 3.7, (3.19)–(3.20)] | both toric branches satisfy all 18 equations; on each support the unique solution is (D.1), respectively (D.2); up to corner factors with product 1 they are (pure face, `delta_{b,c}`) and (`delta_{b,c}`, pure face) |
| Theorem D.1, cross-check | `--groebner`: the only zero sets of size at most 2 are `{p2,p3}` and `{r2,r3}` |

## The hard-hexagon alphabet `A_4`

| Paper statement | Check |
|---|---|
| Example 2.7 (The critical restricted solid-on-solid model) [arXiv v1: Example 2.13] | *(float)* critical RSOS weights satisfy the face YBE in the paper's convention; exact: transported to occupations they do not depend on the type, and at `u = -lambda` they give critical hard hexagons, `z = (11+5 sqrt 5)/2` |
| Lemma 2.6 (Staggered form) [arXiv v1: Lemma 2.12] | exact, from the heights 1–4: for arbitrary `P, Q, R` on `A_4` the equations (2.2) are the equations (2.6); bijection of `A_4` faces of each type with the binary faces; *(float)* staggered form holds for the transported RSOS weights |
| Section 3.2, normalizations `s_0, s_1` | with middle face `(s_0 Q^0, s_1 Q^1)`, each of the 36 nonzero equations (2.2) is `s_alpha` times the equation of (2.6) with `rho_alpha = rho s_{1-alpha}/s_alpha` |
| (3.9)–(3.16), staggered equations | 36 of 128 equations nonzero; displayed equations agree with the enumeration |
| Theorem 3.3 (Certificate on `A_4`), identity (3.17) | `G1`–`G5` are the stated combinations; the certificate identity; symmetry under exchange of types |
| Paragraph after Theorem 3.3, orientations | the eight symmetries of the square map staggered pure hard-square faces to staggered pure hard-square faces, exchanging the types when the top-left corner moves to `b` or `c` |

## Fibres of the occupation map, fibre sums, and transfer matrices on `A_4`

| Paper statement | Check |
|---|---|
| Example 2.3 (2) (the two lifts) [arXiv v1: Example 2.4 (2)] | `T_2`, `T_4`: 7 and 743 hard-square configurations, 14 and 1486 height configurations on `A_4`; every fibre is a `sigma`-orbit of size 2 |
| Proposition B.2 (Fibre sums) [arXiv v1: Proposition 2.10] | weights on `T_6` and `T_8` of the configurations used in the proof |
| Remark 5.3 (Transfer matrices of the lift) [arXiv v1: Remark 2.11 (1)] | `T_1 T_0 G_1 = G_1 (C_M Z_M)^2` for circumference 4 and 6, with symbolic corner factors |

## Blocked alphabet

| Paper statement | Check |
|---|---|
| Appendix C.1 (admissible blocked faces) [arXiv v1: Section 4.1] | 41 faces; blocked admissibility is admissibility of the 2×4 binary pattern |

## Blocked face Yang–Baxter equation

| Paper statement | Check |
|---|---|
| Theorem C.1 (One-equation obstruction) [arXiv v1: Theorem 4.1] | `B C P(L0;00) R(LL;00) = 0` |
| Paragraph after Corollary C.2, weights on `F ∪ F_V` [arXiv v1: after Corollary 4.2] | 35 faces in `F_V`, 49 in the union; the equation of Theorem C.1 is unchanged |

## Binary alphabet with 1~1 (all sixteen faces)

| Paper statement | Check |
|---|---|
| Proposition C.3 (Binary alphabet with `1~1`), the twelve equations of its proof [arXiv v1: Proposition 4.3] | (3.1)–(3.6) unchanged; (3.7) gains `-A rho P(1010) R(1100)`; the other five equations agree with the enumeration |
| Proposition C.3, certificate | division-free identity for `rho A^2 B C D p2 p4 r3 r4 r5` |
| Paragraph after Proposition C.3 | the twelve equations use only the seven hard-square values of `Q-hat` and its zeros on five faces; the alternative zero set (faces with `a = c = 1` and `1100`) kills exactly the configurations with two adjacent occupied sites on `T_2`, `T_3`, `T_4` |

## Classification (illustration)

| Paper statement | Check |
|---|---|
| Theorem 2 (Classification of height encodings) [arXiv v1: Proposition 2.5] | `--classify`: of the 86 828 labelled connected alphabets on 2 to 5 heights, with occupied and empty heights and no two occupied heights adjacent, exactly two isomorphism classes survive; they are compared by isomorphism, occupations included, with the binary alphabet and `A_4`. This illustrates the theorem, which is proved in the text. |

## Transfer matrices commuting with hard squares (not in arXiv v1)

These checks are printed by `uv run python -m project.commuting` (add `--long` for the
rows marked so), not by `verify_certificates.py`. They are the computations behind
Propositions 4.1 and 4.2; see
[`docs/simulations/commuting-small-n.md`](docs/simulations/commuting-small-n.md).

| Statement | Check |
|---|---|
| `T_N(Q) = D_CD C_N D_AB`; only `z` matters; corner gauges; the shift commutes | `N=2..6: T_N(Q) = D_CD C_N D_AB, conjugation to Q0, corner gauges, shift commutes` |
| For `N = 2, 3` the commuting faces form positive-dimensional sets | `N=2`, `N=3`: positive-dimensional solutions on the full support besides Q0 |
| For `N = 4` only multiples of `T_N(Q)`, `S`, `S^{-1}`; `Q` is a double point | `N=4`: solutions only on the supports of Q0, delta_{b,c} and delta_{a,d}; the only point is Q0, not reduced |
| For `N = 5, 6` (and `7`, `--long`) exactly those three, reduced, for every `z != 0` | `N=5`, `N=6`, `N=7`: exactly W ~ Q0, delta_{b,c}, delta_{a,d} |
| Tangent space at `Q` is trivial for every `z != 0` with `N = 5, 6` | invariant factors over Q[z] are `[1, 1, z**2, z**2]` |
| Tangent space at `Q` is trivial for `5 <= N <= 9` (`12` with `--long`) at five activities | `z=...: tangent dimensions ...` |
| Positive control: hard hexagons have a curve of commuting partners on Baxter's surface | the full support carries a curve of commuting partners, on Baxter's surface F = 0; the curve is the same for every N computed |
| Independent cross-check, `python -m project.commuting_crosscheck` | `z=..., N=4,5,6`: only the classes of T_N(Q0), S, S^-1; Q0 double at N=4, reduced from N=5; Jacobian ranks |
| A_4, `python -m project.commuting_a4`: every presentation reduces to `Q0 (+) Q0`; six trivial symmetries | `M=4: the six trivial symmetries multiply T_M by lam^M, ...` |
| A_4: near a presentation, only the trivial directions commute, for `M = 6, 8` (`10` with `--long`) at five activities | `M=...: tangent dimension ... (only the six trivial directions)` |
| A_4: the same for every `z != 0` with `M = 6` | `over Q[z], the gcd of the 8 x 8 minors ... divides z**...` |
| A_4 control: hard hexagons on both types have one more, unstaggered, direction | `hard hexagons ... one more direction, and it is unstaggered` |
| A_4 control, `z = 2`, `M = 6, 8`: modulo the six trivial directions, the extra direction is `(v, v)`, with `v` the tangent at hard hexagons of the binary curve of the positive control | `binary, z=2: the curve of commuting partners of hard hexagons ... passes through H ...`; `M=...: modulo the six trivial directions, the extra direction is (v, v) ...` |

## The inversion group of binary face weights (not in arXiv v1)

These checks are printed by `uv run python -m project.inversion_group`, not by
`verify_certificates.py`. They accompany Remark 4.3, Proposition 4.4 and Remark B.3,
which the paper proves by hand; see
[`docs/simulations/inversion-group.md`](docs/simulations/inversion-group.md). All checks
are identities of rational functions in symbolic weights.

| Statement | Check |
|---|---|
| Remark 4.3, the matrices of a binary face weight along each diagonal | `the matrices in (b,c) are [[w0,w2],[w3,w4]], w1, w5, w6; in (a,d) they are ...` |
| Proposition 4.4, proof: the inverted face weights | `I_1(W) = (w4/om, 1/w1, -w2/om, -w3/om, w0/om, 1/w5, 1/w6) with om = w0 w4 - w2 w3, and I_2 likewise` |
| Remark 4.3: both determinants vanish exactly at `X = Y = 1` | `the determinants are w2 w3 (Y - 1) and w1 w5 (X - 1); both vanish at a pure hard-square face` |
| Proposition 4.4, the action on `(z, xi, eta)` | `I_1: (z, xi, eta) -> (eta^2 (1-eta)^2 / z, (1-eta)/xi, eta), and I_2 with xi and eta exchanged` |
| Proposition 4.4: both maps are involutions | `I_1 and I_2 are involutions, on the weights and on the coordinates` |
| Proposition 4.4, proof: the recurrence of period five | `zeta_{n+1} = (1 - zeta_n)/zeta_{n-1} has period five`; `I_2 I_1 maps (zeta_0, zeta_1) to (zeta_2, zeta_3) and multiplies z by gamma(zeta_2)/gamma(zeta_1)` |
| Proposition 4.4: `(I_2 I_1)^5` is the identity; dihedral group of order 10 | `(I_2 I_1)^5 is the identity on (z, xi, eta), and no smaller power is`; `I_1 and I_2 generate exactly 10 maps`; `(I_2 I_1)^5 W is W times a scalar and corner factors of product 1` |
| Proposition 4.4: both inversions preserve Baxter's surface | `F o I_1 = F/(z X^2 Y) and F o I_2 = F/(z X Y^2)` |
| Remark B.3: on `A_4` the fifth power rescales the two sublattice activities | the one-step rules for `a_p`; `prod zeta_n` over a period and `prod (1 - zeta_n)`; `(I_2 I_1)^5 ... maps (a_0, a_1) to (mu a_0, a_1/mu), mu = (Pi_1/Pi_0)^2` |

## Necessary conditions of Maillard–Garel type (not in arXiv v1)

These checks are printed by `uv run python -m project.necessary_conditions`, not by
`verify_certificates.py`. They ask which part of the binary obstruction is within reach of
the necessary-condition method of Maillard and Garel (J. Phys. A 17 (1984) 1251, 1257) and
of commutation invariants; see
[`docs/simulations/necessary-conditions.md`](docs/simulations/necessary-conditions.md).
The inversion lemma of Maillard–Garel II enters only as a hypothesis. The symmetric gauge
is `(1, s, s, s, s^2 Y, s, s^2 X)` with `q = s^2`.

| Statement | Check |
|---|---|
| `T_N` depends on `s` only through `q`; inversions turn corner gauges into conjugations and absorb conjugations | the three checks under `== Gauges ==` |
| Commutation invariants `Delta_1 = 1/q - qXY` (`N = 2`) and `Delta_2 = 1/q - q(X+Y)` (`N = 3`); no gcd invariant at `N = 4` | `N=2: every nonzero entry ...`, `N=3: ...`, `N=4: the gcd ... is 1` |
| General gauge: `N = 2` and `N = 3` each force equal `rho = w1w2/(w3w5)` | `T_2(W) = ...`, `N=2, W = R(q,X,Y), W' = ...`, `N=3, same faces ...` |
| `I_1`, `I_2` in the symmetric gauge, with the branch of the root | `I_1(W_sym(s,X,Y)) = lam corner_{t,u} W_sym(s',X',Y') ...`, `I_2(...) likewise ...` |
| Stability of `Delta_1`, `Delta_2` under inversion is `F = 0`; `F = Delta_1 (Delta_1 - Delta_2) - 1`; values at hard squares | `Delta_1(I_1 W) - Delta_1(W) = F/(qX(Y-1)) ...`, `F(q^2, X, Y) = ...`, `hard squares: ...` |
| No companion of hard squares with seven nonzero weights in the symmetric gauge satisfies the hypotheses | `symmetric gauge: N = 2, 3 for W' and N = 2 for I_1 W' ...`, the same for `I_2`, `Y' = 1 or X' = 1: ...` |
| General gauge: the branch `eps = -1` survives `N = 2` for `I_1 W'`, only `2z^2 - 5z + 4 = 0` survives `N = 3`, nothing survives `N = 4` for `W'` | the checks starting `general gauge:` and `eps = -1` |
| Inside Baxter's family the lemma's conclusion holds for `N = 2..5`, and depends on the representative | the three checks under `== Inside Baxter's family ==` |
| Where `Delta_1`, `Delta_2` coincide: `N = 4` adds `F = 0` or the mirror image, `N = 5` adds `F = 0` | the three checks under `== N = 4 and 5 ... ==` |
