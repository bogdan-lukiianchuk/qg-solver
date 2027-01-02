# Formulas of the engine

Derived formulas for the couplings C(p²), D(p²) and w, for the flow in k, and for the system with a separate fluctuation graviton. Labels in square brackets: [derived] - analytical result; [argument] - reasoning without a complete proof; [estimate] - order of magnitude. What the engine does not compute yet is listed in [next_steps.md](next_steps.md).

## 0. How to read the numbers

Every number in this document is of one of three kinds.

1. **Exact.** Integers, fractions and powers of π written without a mark follow from a derivation and do not change. Decimals ending in "…" are leading digits of an exact integral that depends only on the regulator strength a; they are collected in the table below.
2. **Reproducible.** A command is given next to the number, and the number is what the current code prints on the shipped solutions.
3. **Approximate, marked ≈.** The number belongs to a particular solution, grid or fit. It can change when the system, the grid or the regulator changes, and must not be used as a constant. Ranges of accuracy, such as "to about 1 %", are of this kind too.

Parameter values (a, s, D(0), c_T, c_S, p) are inputs, not results.

**Exact constants of the regulator** P(z) = z + a·e^(−z²), Ṗ = 2a(1 + 2z²)·e^(−z²), W = Ṗ/P:

    J₀ = ∫₀^∞ W dz = 2∫₀^∞ ln(1 + a·e^(−z²)/z) dz,   J = ∫₀^∞ (1 − z/P) dz,   H = ∫₀^∞ (1 − √(z/P)) dz
    I_b = ∫₀^∞ z(1 − z/P) dz/(16π²),   I_f = ∫₀^∞ z(1 − √(z/P)) dz/(16π²)

| a | J₀ | J | H | I_b | I_f |
|---|---|---|---|---|---|
| 1 | 2.636116367… | 0.706770287… | 0.458188083… | 0.002320908… | 0.001345160… |
| 1.3 | 3.025906800… | 0.779249564… | 0.513262795… | 0.002695014… | 0.001585863… |
| 1.5 | 3.254684510… | 0.819544620… | 0.544545629… | 0.002913719… | 0.001729116… |
| 2 | 3.749799505… | 0.901724751… | 0.609826124… | 0.003383904… | 0.002043147… |
| 2.5 | 4.166592812… | 0.966171489… | 0.662415772… | 0.003775706… | 0.002310875… |

In the code `loops::flow::matter(a)` returns 2J₀ (to 2·10⁻⁶), and `kern::consts::charged` contains J and H (section 2).

**Shipped solutions** used for the approximate numbers:

| File | What it is |
|---|---|
| `rs/higgs/data/line1.st` | a = 1, several s from 0.27 to 1.01, matter without η |
| `rs/higgs/data/line2.st` | a = 2, s from 0 to 0.0122, matter without η |
| `rs/quartic/data/*.st` | s = 0, a = 1; 1.3; 1.5; 2; 2.5, matter with η(p²) |
| `rs/inner/data/own80.txt` | separate fluctuation graviton, a = 1, c_T/c_S = 0.041/−0.08, D(0) = 0.8…2.5 |
| `rs/inner/data/wide72.txt` | the same system with a scalar regulator 1.8 times wider |

Commands are written for Bash and start in the folder of the crate named, because the processor settings are read from there.

## 1. Notation

- z = p², q′ = q ± p, k² = q², k′² = q′²; θ is the angle between q and q′, φ the angle between q and p; c = (1 − s)/2, m = s|u| (u < 0).
- Regulator: P(z) = z + a·e^(−z²), a = 1 or 2.
- Half-actions: K_T(z) = ½(wz + D(z)z²), K_S(z) = −¼(wz + 3C(z)z²).
- Denominators: A_T = m/2 + K_T(P(z)), A_S = m/2 + K_S(P(z)). C and D are also taken at P(z): K_T(P) = ½(wP + D(P)P²). On solutions A_T > 0, while A_S may be negative; what matters is that the sign does not change.
- ρ = K(P(z)) − K(z), Y = 4ρ − 2zρ′ for each branch.
- Gauge tr h = 0, i.e. b → ∞ in the gauge condition. The formulas are written for this limit. Programs that use tables run at b = −999; this changes the factors by relative amounts of order 1/|b|.

## 2. Fixed-point equations

    1152π²·z·C′(z) = S_C(z),   −1920π²·z·D′(z) = S_D(z),   192π²·w = −M_F

- S = gravitons + matter + pole (−2M_F/z in S_C, +10M_F/z in S_D). Matter is known exactly [derived]: for 4 scalars, 12 vectors and 24 Dirac fermions

      S_C = 4 − (2/(7a))·z − (4/315 + 2/(315a²))·z² + …,    S_D = 292 − (386/(7a))·z + (1444/63 + 722/(63a²))·z² + …

  Per scalar, vector, Dirac fermion: in S_C 1; 0; 0 and z/a·(−17/70; 4/35; −1/35), in S_D 1; 12; 6 and z/a·(−1/14; −22/7; −5/7). There are no logarithms. For any z - `kern::consts::matter`.
- **Matter with anomalous dimensions** η = −d ln Z/d ln k [derived]. The regulator of a field is proportional to its Z, so −ηR is added to the rate. With W = Ṙ/P, for bosons W → W − η·r/P, for Weyl fermions W → W − 2η(1 − √(z/P)). For the vector η_A stands only at the transverse modes (Z does not enter the gauge-fixing term). For constant η and N_s scalars, N_v vectors, N_D Dirac fermions, exactly:

      S_C(0) = N_s(1 − η_φ/2) − N_v·η_A/2
      S_D(0) = N_s(1 − η_φ/2) + 6N_D(1 − η_ψ) + 13N_v(1 − η_A/2) − N_v
      M_F    = ½(N_s − 4N_v + 2N_D)·J₀ − ½N_s·J·η_φ − 2N_D·H·η_ψ + (3/2)N_v·J·η_A

  For 4, 12, 24 this is

      S_C(0) = 4 − 2η_φ − 6η_A,    S_D(0) = 4(1 − η_φ/2) + 144(1 − η_ψ) + 156(1 − η_A/2) − 12
      M_F    = 2J₀ − 2J·η_φ − 48H·η_ψ + 18J·η_A

  The coefficients depend only on a. At a = 2 they are −1.803449…, −29.271653… and +16.231045….
  - At any z the same contributions are returned by `kern::consts::charged`, and with η(z) under the integral by `kern::consts::charged_run`.
  - If Z is also put into the gauge-fixing term, M_F receives a further −½N_v·J·η_A and S_C(0), S_D(0) a further −½N_v·η_A each (−6J·η_A and −6η_A for 12 vectors). This is a different choice of the regulator. At a = 2 it moved w by ≈ 7 % and y′/y by ≈ 4 % (approximate: that solution is not shipped and was obtained with constant η).
  - η(p²) of a solution: `cargo run --release -- data/line2.st 2` in `rs/higgs` prints η at p = 0; the function is computed by `higgs::solve_eta`.
- Graviton contribution to S_C and S_D: TT loop + scalar loop + "scalar - TT" exchange + ghosts.

**Condition at zero** [derived]. S_D itself contains D′, therefore

    −1920π²·(z + ε)·D′ = g(z),   ε = −(1/32π²)·∫z²dz·[ (5/3)·Y_T/A_T² + (1/12)·Y_S/A_S² ]

g still contains D′(z) at z ≠ 0, so the equation is singular not at z = −ε but at a nearby point z*, see 2.4. At each s the solutions form a line; the distinguished point is the one that is regular at z*. The second condition is S_C(0) = 0; how to impose it, see 2.2.

In 2.1 and 2.2: κ_T = m + wP + DP², κ_S = m − wP/2 − (3/2)CP² (these are 2A_T and 2A_S), r_i = κ_i(P) − κ_i(z), y_i = 4r_i − 2z·r_i′ (y = 2Y), n_T = 5, n_S = 1, h_T = −5/6, h_S = 5/6. Everything is for b → ∞; the program computes at b = −999.

### 2.1. M_F as a single integral

[derived on S⁴; valid for any C(z), D(z)]

    M_F = 3·Σ_i ∫dz [ h_i·y_i/κ_i − z·n_i·y_i·κ_i^R/κ_i² ] − (7/2)·J₀,     J₀ = 2∫₀^∞ ln(1 + a·e^(−z²)/z) dz
    κ_T^R = 2w/3 + z·[C(0) + D(0)/6 + D(z)/3] − c·w
    κ_S^R = w/6 − z·[3C(z) + C(0)]/2 + z·[D(z) − D(0)]/12 − z²·[C′(z) + D′(z)/6] − c·w

- κ^R is the derivative of the denominator with respect to curvature. C(0) and D(0) enter because they act on the constant curvature.
- J₀ is in section 0. At finite b the factor of J₀ differs from 7/2 by a relative amount of order 1/|b|.

M_F depends strongly on D(0); the explicit derivative is

    dM_F/dD(0) = ∫dz z²·[−(5/4)·Y_T/A_T² + (1/8)·Y_S/A_S²]

On `line2.st` it is ≈ −33 at s = 0, so a 1 % change of D(0) ≈ −0.029 changes M_F by ≈ 0.01.

Check: `rest` (section 8) prints w of the solution and w obtained from M_F; they agree to ≈ 3·10⁻⁴.

### 2.2. S_C and S_D near zero

[derived by expanding the exact formulas of section 3 in p]

    S_C = S_C(0) + 192π²ε·[D′ − D′(0)] + L·δC + L_D·δD + Q·(δC² + δC·δD/3 + δD²/18) + G·z·C′ + E·z·D′ + b_C·z·ln z
          + [B(p) − B(0)]·C(z)² + z·[X₁ + X_C·C + X_G·z·C′ + X_D·D + X_E·z·D′ + X_CC·C² + X_CD·C·D + X_DD·D²] + O(z²·ln z)
    δC = C(z) − C(0),  δD = D(z) − D(0)

- Matter adds 4 − (2/(7a))·z. S_D is in section 2.3.
- Condition at zero: S_C(0) = 4 + S₀ + 192π²ε·D′(0) + L·C(0) + L_D·D(0) − Q·(C(0)² + C(0)·D(0)/3 + D(0)²/18) = 0.
- B(p) is the TT loop with two C(p²) vertices (section 3), taken as a whole; X_CC is the remaining part of the C² term, i.e. the scalar one only.

**Notation.** g = 1/A_T, h = 1/A_S, T = g²·Y_T, Σ = h²·Y_S; a prime is d/dz. Under the integral g, h, T, Σ are taken at z with the regulator, while

    γₙ = zⁿ⁺¹·C⁽ⁿ⁾(z),   dₙ = zⁿ⁺¹·D⁽ⁿ⁾(z),   eₙ = 6γₙ + dₙ   (without the regulator)

**Factors of order z⁰:**

    Q = ½∫dz z³·[90·T·g + (9/2)·Σ·h]
    L = ½∫dz { T·g·z²·[(120 − 180·c)·w + 60·d₀] + 27·z·Σ
               + Σ·h·z²·[(18·c − 3)·w + 27·γ₀ − (3/2)·d₀ + 18·γ₁ + 3·d₁] } + 2·[C(0) + D(0)/6]·Q
    L_D = ½∫dz { −(10/3)·z·T + T·g·z²·[(20 − (80/3)·c)·w + (40/3)·d₀] + (13/3)·z·Σ
               + Σ·h·z²·[((11/3)·c − 1)·w + 2·γ₀ − (1/2)·d₀ + 2·γ₁ + (1/3)·d₁] } + [C(0)/3 + D(0)/9]·Q
    G = ½∫dz z·[90·(1 − c)·T + (9/2)·(1 − 4·c)·Σ]
    E = ½∫dz z·[20·T + 2·Σ]

**Constant** (to the integral add the boundary term −(155/6)·g·Y_T + (209/18)·h·Y_S at z = 0 and −8 from the ghosts):

    S₀ = ½∫dz {
          + T·[[20 − (140/9)·c]·w + (10/3)·γ₀ + (80/3)·d₀ − (80/9)·d₁ − (40/9)·d₂]
          + z·T·g·[[40 − 120·c + (890/9)·c²]·w² + [40 − (380/9)·c]·w·d₀ + (170/9)·d₀²]
          + Σ·[[− 22/3 + 30·c]·w + 64·γ₀ + (218/3)·γ₁ + (40/3)·γ₂ − (13/3)·d₀ + (107/9)·d₁ + (16/9)·d₂]
          + z·Σ·h·[[1 − (22/3)·c + (170/9)·c²]·w² + [− 4 + (142/3)·c]·w·γ₀ + [− 4 + (100/3)·c]·w·γ₁ + [1
              − (11/3)·c]·w·d₀ + [− 2/3 + (50/9)·c]·w·d₁ + 53·γ₀² + 64·γ₀·γ₁ − 2·γ₀·d₀ + (32/3)·γ₀·d₁ + 20·γ₁²
              − 2·γ₁·d₀ + (20/3)·γ₁·d₁ + (1/4)·d₀² − (1/3)·d₀·d₁ + (5/9)·d₁²]
          + z·T·h·[[10/9 − (20/9)·c + (10/9)·c²]·w² + [− 10/3 + (10/3)·c]·w·γ₀ + [− 10/9 + (10/9)·c]·w·d₁
              + (5/2)·γ₀² + (5/3)·γ₀·d₁ + (5/18)·d₁²]
          + z·Σ·g·[[10/9 − (20/9)·c + (10/9)·c²]·w² + [− 10/3 + (10/3)·c]·w·γ₀ + [− 10/9 + (10/9)·c]·w·d₁
              + (5/2)·γ₀² + (5/3)·γ₀·d₁ + (5/18)·d₁²]
    }

**Logarithms and B:**

    b_C = −8·[ −(25/18)·X_T − (85/36)·X_S − w·((5/12 − 5c/4)·Z_T + (7/12 − c)·Z_S) − 1/(2a) ]
    b_D = −120·[ (17/108)·X_T − (31/540)·X_S − w·(((1 − c)/36)·Z_T − (13/360 + c/45)·Z_S) + 1/(60a) ]
    X_i = 2ρ_i′/A_i − 4ρ_i·ρ_i′/A_i²,   Z_i = 4ρ_i/A_i²   (all at z = 0)
    B(0) = 45·∫z³dz Y_T/A_T³
    B(p) = B(0) + p²·36·∫z dz T·[ (5/2)z²g′ + (5/8)z³g″ + (15s/4 − 5/16)·z·g ] + …

**Factors of order z:**

    X_G = −½∫dz [30·T + 15·Σ],      X_E = ½∫dz [(50/3)·T + (4/3)·Σ]
    X_CC = ½∫dz Σ·[(54·c − 63/8)·z²·h + 9·z³·h′ + (9/4)·z⁴·h″]
    X_CD = ½∫dz z²·[(45 − 80·c)·T·g + (3/4 + 11·c)·Σ·h]
    X_DD = ½∫dz { T·[(95/12)·z²·g + 5·z³·g′ + (5/4)·z⁴·g″] + Σ·[(7/12)·z²·h + (1/4)·z³·h′ + (1/16)·z⁴·h″]
                  + (5/4)·z²·(T·h + Σ·g) }
    X_C = ½∫dz { T·[ 5 − (140/3)·c + z·g·[(120 − 600·c + (1780/3)·c²)·w − (10 + (380/3)·c)·d₀ + 70·d₁ + 10·d₂]
                     + z²·g′·[(180 − 300·c)·w + 80·d₀ + 20·d₁] + z³·g″·[(60 − 100·c)·w + 20·d₀] ]
               + Σ·[ 90·c − 55 + z·h·[(9/2 − 56·c + (340/3)·c²)·w − (3/4 + 11·c)·d₀ + (142·c − 45)·γ₀
                     + (5/2 + (50/3)·c)·d₁ + (66 + 100·c)·γ₁ + 5·d₂ + (81/2)·γ₂ + (2/3)·d₃ + 4·γ₃]
                     + z²·h′·[21·c·w + 84·γ₀ + 10·d₁ + 81·γ₁ + 2·d₂ + 12·γ₂] + z³·h″·[7·c·w + 21·γ₀ + 2·d₁ + 12·γ₁] ]
               + (5/3)·(3 − 2·c)·z·(T·h + Σ·g)·[2·(1 − c)·w − 3·γ₀ − d₁] }
    X_D = ½∫dz { T·[ −65/18 + z·g·[(40/3 − (145/9)·c)·w + (85/18)·d₀ + (35/6)·d₁ + (5/6)·d₂]
                     + z²·g′·[5·c·w + (20/3)·d₀ + (5/3)·d₁] + (5/3)·z³·g″·[c·w + d₀] ]
               + Σ·[ 15/2 + z·h·[((26/9)·c − 1)·w − (7/6)·d₀ − (19/3)·γ₀ − (1/72)·d₁ − (31/12)·γ₁ − (13/48)·d₂
                     − (15/8)·γ₂ − (1/36)·d₃ − (1/6)·γ₃]
                     − z²·h′·[(3/4 − c)·w + (1/2)·d₀ + 5·γ₀ + (13/24)·d₁ + (15/4)·γ₁ + (1/12)·d₂ + (1/2)·γ₂]
                     − z³·h″·[(1/4 − (1/3)·c)·w + (1/8)·d₀ + (5/4)·γ₀ + (1/12)·d₁ + (1/2)·γ₁] ]
               + z·Σ·g·[(20/9 − (55/18)·c)·w + (5/12)·γ₀ − (5/2)·d₀ − (10/9)·d₁ − (5/12)·d₂]
               + z·T·h·[((5/18)·c − 10/9)·w + (95/12)·γ₀ − (5/2)·d₀ + (20/9)·d₁ + (5/2)·γ₁ + (5/12)·d₂]
               + z²·(T·h′ − Σ·g′)·[−(5/3)·(1 − c)·w + (5/2)·γ₀ + (5/6)·d₁] }

**X₁** is everything that at z is not multiplied by C, D from outside:

    X₁ = ½⨍dz { −(200/9)·g·Y_T/z² − (340/9)·h·Y_S/z² + 4·W/z²
                + T·[L_T/z + g·Q⁰_T + z·g′·Q¹_T + z²·g″·Q²_T] + Σ·[L_S/z + h·Q⁰_S + z·h′·Q¹_S + z²·h″·Q²_S]
                + Σ·[g·R⁰_S + z·g′·R¹_S + z²·g″·R²] + T·[h·R⁰_T + z·h′·R¹_T + z²·h″·R²] }
         + (4901/1512)·X_T − (1093/3024 + 59c/54)·w·Z_T + (4241/84)·X_S + (210319/15120 − 8743c/270)·w·Z_S + 971/(70a)
    W = 2a(1 + 2z²)·e^(−z²)/(z + a·e^(−z²)),   ⨍dz F = lim_{η→0} [∫_η dz F − F₋₂/η + F₋₁·ln η],   F = F₋₂/z² + F₋₁/z + …

    L_T = [− 160/9 + 20·c]·w + 20·γ₀ + (10/3)·γ₁ + (5/6)·γ₂ − (115/36)·d₀ − (725/18)·d₁ − (1535/72)·d₂ − (55/9)·d₃
          − (25/54)·d₄
    Q⁰_T = [− 20 + (400/9)·c − (235/9)·c²]·w² + [− 440/9 + (455/9)·c]·w·d₀ + [40 − (155/3)·c]·w·d₁
           + [20/3 − (155/18)·c]·w·d₂ − (995/36)·d₀² + (595/18)·d₀·d₁ + (85/18)·d₀·d₂ + (85/36)·d₁²
    Q¹_T = [40 − (400/3)·c + (1045/9)·c²]·w² + [40 − (155/3)·c]·w·d₀ + [40/3 − (155/9)·c]·w·d₁ + (170/9)·d₀²
           + (85/9)·d₀·d₁
    Q²_T = [20 − (200/3)·c + (1045/18)·c²]·w² + [40/3 − (155/9)·c]·w·d₀ + (85/18)·d₀²
    L_S = [1/9 + 16·c]·w + (163/3)·γ₀ + 43·γ₁ + (341/12)·γ₂ − (8/9)·γ₃ + (7/36)·γ₄ − (15/2)·e₀ − (43/6)·e₁ + (41/9)·e₂
          + (11/3)·e₃ + (61/216)·e₄
    Q⁰_S = [− 5/24 + (61/9)·c − (274/9)·c²]·w² + [64/3 − (328/3)·c]·w·γ₀ + [9/2 + 57·c]·w·γ₁ + [1/2 + (47/3)·c]·w·γ₂
           + [1 − (26/9)·c]·w·e₀ + [115/72 − (29/18)·c]·w·e₁ + [11/24 + (101/18)·c]·w·e₂ + [1/18 + (26/27)·c]·w·e₃
           − (31/2)·γ₀² + 248·γ₀·γ₁ + 50·γ₀·γ₂ − (2/3)·γ₀·e₀ + (53/2)·γ₀·e₁ + (293/12)·γ₀·e₂ + (29/9)·γ₀·e₃ + 25·γ₁²
           + (5/2)·γ₁·e₀ + (353/12)·γ₁·e₁ + (29/6)·γ₁·e₂ + (1/4)·γ₂·e₀ + (29/6)·γ₂·e₁ + (7/12)·e₀² + (1/72)·e₀·e₁
           + (13/48)·e₀·e₂ + (1/36)·e₀·e₃ + (283/96)·e₁² + (35/12)·e₁·e₂ + (17/54)·e₁·e₃ + (17/72)·e₂²
    Q¹_S = [1/2 − (4/3)·c + (106/9)·c²]·w² + [3 + 94·c]·w·γ₀ + [1 + (94/3)·c]·w·γ₁ + [3/4 − c]·w·e₀
           + [11/12 + (101/9)·c]·w·e₁ + [1/6 + (26/9)·c]·w·e₂ + 200·γ₀² + 100·γ₀·γ₁ + 2·γ₀·e₀ + (293/6)·γ₀·e₁
           + (29/3)·γ₀·e₂ + (1/2)·γ₁·e₀ + (29/3)·γ₁·e₁ + (1/4)·e₀² + (13/24)·e₀·e₁ + (1/12)·e₀·e₂ + (35/12)·e₁²
           + (17/18)·e₁·e₂
    Q²_S = [1/4 − (2/3)·c + (53/9)·c²]·w² + [1 + (94/3)·c]·w·γ₀ + [1/4 − (1/3)·c]·w·e₀ + [1/6 + (26/9)·c]·w·e₁
           + 50·γ₀² + (1/2)·γ₀·e₀ + (29/3)·γ₀·e₁ + (1/16)·e₀² + (1/12)·e₀·e₁ + (17/36)·e₁²
    R⁰_S = [65/36 − (70/9)·c + (55/9)·c²]·w² + [− 10 + 15·c]·w·γ₀ + [− 20/9 + (55/18)·c]·w·d₀
           + [− 25/36 + (25/9)·c]·w·d₁ + [− 5/6 + (35/36)·c]·w·d₂ + [− 5/54 + (5/54)·c]·w·d₃ + (55/4)·γ₀²
           − (5/12)·γ₀·d₀ + (10/3)·γ₀·d₁ + (5/8)·γ₀·d₂ + (5/36)·γ₀·d₃ + (5/4)·d₀² + (10/9)·d₀·d₁ + (5/12)·d₀·d₂
           − (5/48)·d₁² + (5/12)·d₁·d₂ + (5/108)·d₁·d₃ + (5/144)·d₂²
    R¹_S = [5/3 − (35/9)·c + (20/9)·c²]·w² + [− 5/2 + (10/3)·c]·w·γ₀ + [− 5/3 + (5/3)·c]·w·d₀
           + [− 5/3 + (35/18)·c]·w·d₁ + [− 5/18 + (5/18)·c]·w·d₂ + (5/2)·γ₀·d₀ + (5/4)·γ₀·d₁ + (5/12)·γ₀·d₂
           + (5/6)·d₀·d₁ + (5/12)·d₁² + (5/36)·d₁·d₂
    R⁰_T = [25/36 − 5·c + (40/9)·c²]·w² + [− 10 + (40/3)·c]·w·γ₀ + [− 5/2 + (5/3)·c]·w·γ₁ + [− 5/6 + (5/6)·c]·w·γ₂
           + [10/9 − (5/18)·c]·w·d₀ + [95/36 − (25/18)·c]·w·d₁ + [− 5/18 + (5/36)·c]·w·d₂ + [− 5/54 + (5/54)·c]·w·d₃
           + (85/4)·γ₀² + 10·γ₀·γ₁ + (5/4)·γ₀·γ₂ − (95/12)·γ₀·d₀ + (25/6)·γ₀·d₁ + (35/24)·γ₀·d₂ + (5/36)·γ₀·d₃
           + (5/4)·γ₁² − (5/2)·γ₁·d₀ + (35/12)·γ₁·d₁ + (5/12)·γ₁·d₂ + (5/12)·γ₂·d₁ + (5/4)·d₀² − (20/9)·d₀·d₁
           − (5/12)·d₀·d₂ − (15/16)·d₁² + (5/12)·d₁·d₂ + (5/108)·d₁·d₃ + (5/144)·d₂²
    R¹_T = [− 5/9 + (5/3)·c − (10/9)·c²]·w² + [− 5/2 + (5/3)·c]·w·γ₀ + [− 5/3 + (5/3)·c]·w·γ₁ + [5/3 − (5/3)·c]·w·d₀
           + [− 5/9 + (5/18)·c]·w·d₁ + [− 5/18 + (5/18)·c]·w·d₂ + 5·γ₀² + (5/2)·γ₀·γ₁ − (5/2)·γ₀·d₀ + (35/12)·γ₀·d₁
           + (5/12)·γ₀·d₂ + (5/6)·γ₁·d₁ − (5/6)·d₀·d₁ + (5/12)·d₁² + (5/36)·d₁·d₂
    R² = [5/18 − (5/9)·c + (5/18)·c²]·w² + [− 5/6 + (5/6)·c]·w·γ₀ + [− 5/18 + (5/18)·c]·w·d₁ + (5/8)·γ₀²
         + (5/12)·γ₀·d₁ + (5/72)·d₁²

The first line is the TT, scalar and ghost loops, the second is curvature in the loops, the third is the exchange. The terms outside the integral come from the region k ~ p and from the lower limit.

**Values on shipped solutions.** All approximate: they are the integrals above evaluated on two lines of `rs/higgs/data/line2.st` (regulator a = 2), and change with the solution. The constant S_C(0) and S_D(0) at s = 0 are computed by `loops::zero::full`.

| factor | s = 0 | s = 0.0101 |
|---|---|---|
| b_C (z·ln z) | ≈ −7.1 | ≈ −28.5 |
| L | ≈ −1275 | ≈ −662 |
| L_D | ≈ −252 | ≈ −181 |
| Q | ≈ −8790 | ≈ −5230 |
| G | ≈ 2175 | ≈ 1683 |
| E | ≈ 850 | ≈ 554 |
| C², all together | ≈ −1.48·10⁶ | ≈ −1.80·10⁶ |
| X_C | ≈ −4250 | ≈ −1970 |
| X_G | ≈ −5590 | ≈ −4350 |
| X_D | ≈ −280 | ≈ −920 |
| X_E | ≈ 3320 | ≈ 2770 |
| X_CD | ≈ 5710 | ≈ 310 |
| X_DD | ≈ −45 700 | ≈ −80 400 |
| X₁ | ≈ −127 | ≈ −206 |

Without the z² terms the expansion is usable for p ≲ 0.1; above that the full loops of sections 3 and 4 are needed.

### 2.3. S_D near zero

[derived] The contractions of the matrix elements of the tensor wave are exact fractions (section 4), expanded in p in the same way as for S_C. Notation from 2.2.

    S_D = S_D(0) + 1920π²ε·[D′ − D′(0)] + [ℓ₁ + 2·D(0)·Qᴰ]·δD + Qᴰ·δD² + Gᴰ·z·D′ + b_D·z·ln z
          + z·[Y₁ + Y_D·D + Y_G·z·D′ + Y_DD·D² − 386/(7a)] + O(z²·ln z)
    S_D(0) = 292 + S₀ᴰ + ℓ₁·D(0) + Qᴰ·D(0)² + 1920π²ε·D′(0) = 0

S_D does not depend on the external C(z) at all. To S₀ᴰ add the boundary term −(145/3)·g·Y_T − (511/18)·h·Y_S at z = 0 and +16 from the ghosts.

    S₀ᴰ = ½∫dz {
          + T·[[65 + (1300/9)·c]·w + (100/3)·γ₀ + (935/3)·d₀ − (800/9)·d₁ − (1385/18)·d₂]
          + z·T·g·[[35/2 + (800/9)·c²]·w² + [70 + (1600/9)·c]·w·d₀ + (1430/9)·d₀²]
          + Σ·[−(100/3)·w + 10·γ₀ + (110/3)·γ₁ + (40/3)·γ₂ + (5/3)·d₀ + (35/9)·d₁ − (85/18)·d₂]
          + z·Σ·h·[[5 − (40/3)·c + (80/9)·c²]·w² + [50 − (200/3)·c]·w·γ₀ + [20 − (80/3)·c]·w·γ₁ + [5
              − (20/3)·c]·w·d₀ + [10/3 − (40/9)·c]·w·d₁ + 125·γ₀² + 100·γ₀·γ₁ + 25·γ₀·d₀ + (50/3)·γ₀·d₁ + 20·γ₁²
              + 10·γ₁·d₀ + (20/3)·γ₁·d₁ + (5/4)·d₀² + (5/3)·d₀·d₁ + (5/9)·d₁²]
          + z·T·h·[[100/9 − (200/9)·c + (100/9)·c²]·w² + [− 100/3 + (100/3)·c]·w·γ₀ + [− 100/9 + (100/9)·c]·w·d₁
              + 25·γ₀² + (50/3)·γ₀·d₁ + (95/18)·d₁²]
          + z·Σ·g·[[100/9 − (200/9)·c + (100/9)·c²]·w² + [− 100/3 + (100/3)·c]·w·γ₀ + [− 100/9 + (100/9)·c]·w·d₁
              + 25·γ₀² + (50/3)·γ₀·d₁ + (95/18)·d₁²]
    }

    ℓ₁ = ½∫dz {
          + z·T·[−(100/3)]
          + z²·T·g·[[(100/3)·c]·w + (100/3)·d₀]
          + z·Σ·[−(5/3)]
          + z²·Σ·h·[[− 5 + (20/3)·c]·w − 25·γ₀ − 10·γ₁ − (5/2)·d₀ − (5/3)·d₁]
    }

    Qᴰ = ½∫dz {
          + z³·T·g·[25]
          + z³·Σ·h·[(5/4)]
    }

    Gᴰ = ½∫dz {
          + z·T·[[50 + 150·c]]
          + z·Σ·[[− 5/2 + 30·c]]
    }

    Y_D = ½∫dz {
          + T·[[1405/18 + (1300/9)·c]]
          + z·T·g·[[− 50/3 − (1225/9)·c + (1600/9)·c²]·w + [− 1775/18 + (1600/9)·c]·d₀ + (175/6)·d₁ + (25/6)·d₂]
          + z²·T·g′·[[25·c]·w + (100/3)·d₀ + (25/3)·d₁]
          + z³·T·g″·[[(25/3)·c]·w + (25/3)·d₀]
          + Σ·[(67/6)]
          + z·Σ·h·[[5/2 − (160/9)·c + (160/9)·c²]·w + [− 10/3 − (200/3)·c]·γ₀ + [− 235/12 − (80/3)·c]·γ₁ − (75/8)·γ₂
              − (5/6)·γ₃ + [− 35/12 − (20/3)·c]·d₀ + [− 85/72 − (40/9)·c]·d₁ − (65/48)·d₂ − (5/36)·d₃]
          + z²·Σ·h′·[[− 15/4 + 5·c]·w − 25·γ₀ − (75/4)·γ₁ − (5/2)·γ₂ − (5/2)·d₀ − (65/24)·d₁ − (5/12)·d₂]
          + z³·Σ·h″·[[− 5/4 + (5/3)·c]·w − (25/4)·γ₀ − (5/2)·γ₁ − (5/8)·d₀ − (5/12)·d₁]
          + z·T·h·[[200/9 − (1175/18)·c + (200/9)·c²]·w + [− 325/12 + (100/3)·c]·γ₀ − (25/2)·γ₁ − 25·d₀ + [− 575/18
              + (100/9)·c]·d₁ − (55/12)·d₂]
          + z²·T·h′·[[25/3 − (25/3)·c]·w − (25/2)·γ₀ − (55/6)·d₁]
          + z·Σ·g·[[50/9 − (875/18)·c + (200/9)·c²]·w + [125/12 + (100/3)·c]·γ₀ − 25·d₀ + [85/18 + (100/9)·c]·d₁
              + (55/12)·d₂]
          + z²·Σ·g′·[[− 25/3 + (25/3)·c]·w + (25/2)·γ₀ + (55/6)·d₁]
    }

    Y_G = ½∫dz {
          + T·[(500/3)]
          + Σ·[(85/3)]
    }

    Y_DD = ½∫dz {
          + z²·T·g·[[− 475/12 + (100/3)·c]]
          + z³·T·g′·[25]
          + z⁴·T·g″·[(25/4)]
          + z²·Σ·h·[[35/24 + (20/3)·c]]
          + z³·Σ·h′·[(5/4)]
          + z⁴·Σ·h″·[(5/16)]
          + z²·T·h·[(25/2)]
          + z²·Σ·g·[(25/2)]
    }

To Y₁ add the ghosts and the boundary term (the integral in the sense of ⨍ from 2.2):

    −⨍dz W/z² − (8389/1512)·X_T − (43831/3024 + 1889c/54)·w·Z_T + (13723/1260)·X_S + (4223c/270 − 43097/15120)·w·Z_S − 239/(70a)

    Y₁ = ½∫dz {
          + g·Y_T/z²·[(340/9)]
          + T/z·[[110/9 + (20/3)·c]·w + (100/3)·γ₁ + (125/6)·γ₂ − (5935/36)·d₀ + (805/18)·d₁ − (1295/72)·d₂
              − (505/18)·d₃ − (1525/216)·d₄]
          + T·g·[[10 + (10/9)·c − (25/9)·c²]·w² + [1255/9 + (2375/9)·c]·w·d₀ + [35 + (295/3)·c]·w·d₁ + [35/6
              + (505/18)·c]·w·d₂ + (21535/36)·d₀² + (3745/18)·d₀·d₁ + (715/18)·d₀·d₂ + (715/36)·d₁²]
          + z·T·g′·[[35/2 − (140/3)·c + (925/9)·c²]·w² + [35 + (505/3)·c]·w·d₀ + [35/3 + (505/9)·c]·w·d₁
              + (1430/9)·d₀² + (715/9)·d₀·d₁]
          + z²·T·g″·[[35/4 − (70/3)·c + (925/18)·c²]·w² + [35/3 + (505/9)·c]·w·d₀ + (715/18)·d₀²]
          + h·Y_S/z²·[−(124/9)]
          + Σ/z·[[109/9 + (16/3)·c]·w + (1307/6)·γ₀ + 45·γ₁ + (485/12)·γ₂ + (145/9)·γ₃ + (95/18)·γ₄ − (89/2)·e₀
              − (41/2)·e₁ − (55/9)·e₂ − (25/18)·e₃ − (85/108)·e₄]
          + Σ·h·[[− 245/24 + (265/9)·c − (190/9)·c²]·w² + [− 185/3 + (260/3)·c]·w·γ₀ + [45/2 − 30·c]·w·γ₁ + [5/2
              − (10/3)·c]·w·γ₂ + [− 5/2 + (40/9)·c]·w·e₀ + [− 305/72 + (115/18)·c]·w·e₁ + [55/24 − (55/18)·c]·w·e₂
              + [5/18 − (10/27)·c]·w·e₃ − 80·γ₀² + 50·γ₀·γ₁ + 5·γ₀·γ₂ − (85/6)·γ₀·e₀ − (25/2)·γ₀·e₁ + (65/12)·γ₀·e₂
              + (5/9)·γ₀·e₃ + (5/2)·γ₁² + (25/2)·γ₁·e₀ + (125/12)·γ₁·e₁ + (5/6)·γ₁·e₂ + (5/4)·γ₂·e₀ + (5/6)·γ₂·e₁
              + (35/24)·e₀² + (85/72)·e₀·e₁ + (65/48)·e₀·e₂ + (5/36)·e₀·e₃ + (55/96)·e₁² + (5/4)·e₁·e₂
              + (5/54)·e₁·e₃ + (5/72)·e₂²]
          + z·Σ·h′·[[5/2 − (20/3)·c + (40/9)·c²]·w² + [15 − 20·c]·w·γ₀ + [5 − (20/3)·c]·w·γ₁ + [15/4 − 5·c]·w·e₀
              + [55/12 − (55/9)·c]·w·e₁ + [5/6 − (10/9)·c]·w·e₂ + 20·γ₀² + 10·γ₀·γ₁ + 10·γ₀·e₀ + (65/6)·γ₀·e₁
              + (5/3)·γ₀·e₂ + (5/2)·γ₁·e₀ + (5/3)·γ₁·e₁ + (5/4)·e₀² + (65/24)·e₀·e₁ + (5/12)·e₀·e₂ + (5/4)·e₁²
              + (5/18)·e₁·e₂]
          + z²·Σ·h″·[[5/4 − (10/3)·c + (20/9)·c²]·w² + [5 − (20/3)·c]·w·γ₀ + [5/4 − (5/3)·c]·w·e₀ + [5/6
              − (10/9)·c]·w·e₁ + 5·γ₀² + (5/2)·γ₀·e₀ + (5/3)·γ₀·e₁ + (5/16)·e₀² + (5/12)·e₀·e₁ + (5/36)·e₁²]
          + T·h·[[− 275/36 + (25/3)·c + (100/9)·c²]·w² + [(100/3)·c]·w·γ₀ + [− 125/2 + (275/3)·c]·w·γ₁ + [− 125/6
              + (125/6)·c]·w·γ₂ + [100/9 + (175/18)·c]·w·d₀ + [− 925/36 + (1055/18)·c]·w·d₁ + [− 425/18
              + (1145/36)·c]·w·d₂ + [− 185/54 + (185/54)·c]·w·d₃ + (325/4)·γ₀² + 175·γ₀·γ₁ + (125/4)·γ₀·γ₂
              − (275/12)·γ₀·d₀ + (775/6)·γ₀·d₁ + (1295/24)·γ₀·d₂ + (185/36)·γ₀·d₃ + (125/4)·γ₁² + (25/2)·γ₁·d₀
              + (1295/12)·γ₁·d₁ + (185/12)·γ₁·d₂ + (185/12)·γ₂·d₁ + (25/2)·d₀² + (275/18)·d₀·d₁ + (55/12)·d₀·d₂
              + (905/16)·d₁² + (445/12)·d₁·d₂ + (335/108)·d₁·d₃ + (335/144)·d₂²]
          + z·T·h′·[[25/9 − 25·c + (200/9)·c²]·w² + [− 125/2 + (275/3)·c]·w·γ₀ + [− 125/3 + (125/3)·c]·w·γ₁
              + [− 25/3 + (25/3)·c]·w·d₀ + [− 425/9 + (1145/18)·c]·w·d₁ + [− 185/18 + (185/18)·c]·w·d₂ + (175/2)·γ₀²
              + (125/2)·γ₀·γ₁ + (25/2)·γ₀·d₀ + (1295/12)·γ₀·d₁ + (185/12)·γ₀·d₂ + (185/6)·γ₁·d₁ + (55/6)·d₀·d₁
              + (445/12)·d₁² + (335/36)·d₁·d₂]
          + z²·T·h″·[[125/18 − (125/9)·c + (125/18)·c²]·w² + [− 125/6 + (125/6)·c]·w·γ₀ + [− 185/18
              + (185/18)·c]·w·d₁ + (125/8)·γ₀² + (185/12)·γ₀·d₁ + (335/72)·d₁²]
          + Σ·g·[[125/36 + (50/9)·c + (25/9)·c²]·w² + [− 25·c]·w·γ₀ + [250/9 − (125/18)·c]·w·d₀ + [35/36
              − (155/9)·c]·w·d₁ + [− 35/2 + (335/36)·c]·w·d₂ + [− 185/54 + (185/54)·c]·w·d₃ + (25/4)·γ₀²
              − (725/12)·γ₀·d₀ − (20/3)·γ₀·d₁ + (185/8)·γ₀·d₂ + (185/36)·γ₀·d₃ + (25/2)·d₀² − (385/18)·d₀·d₁
              − (55/12)·d₀·d₂ + (25/16)·d₁² + (75/4)·d₁·d₂ + (335/108)·d₁·d₃ + (335/144)·d₂²]
          + z·Σ·g′·[[25 − (275/9)·c + (50/9)·c²]·w² + [− 125/2 + (100/3)·c]·w·γ₀ + [25/3 − (25/3)·c]·w·d₀ + [− 35
              + (335/18)·c]·w·d₁ + [− 185/18 + (185/18)·c]·w·d₂ + (75/2)·γ₀² − (25/2)·γ₀·d₀ + (185/4)·γ₀·d₁
              + (185/12)·γ₀·d₂ − (55/6)·d₀·d₁ + (75/4)·d₁² + (335/36)·d₁·d₂]
          + z²·Σ·g″·[[125/18 − (125/9)·c + (125/18)·c²]·w² + [− 125/6 + (125/6)·c]·w·γ₀ + [− 185/18
              + (185/18)·c]·w·d₁ + (125/8)·γ₀² + (185/12)·γ₀·d₁ + (335/72)·d₁²]
    }

Approximate values on the same two lines of `line2.st`:

| factor | s = 0 | s = 0.0101 |
|---|---|---|
| 1920π²ε | ≈ −1610 | ≈ −66 |
| S₀ᴰ with the boundary term | ≈ −244 | ≈ −305 |
| ℓ₁ | ≈ −540 | ≈ −771 |
| Qᴰ | ≈ −2440 | ≈ −1450 |
| Gᴰ | ≈ 5310 | ≈ 3440 |
| b_D | ≈ −65 | ≈ −18 |
| Y₁ | ≈ −701 | ≈ −416 |
| Y_D | ≈ 11 000 | ≈ 6000 |
| Y_G | ≈ 32 700 | ≈ 26 900 |
| Y_DD | ≈ −331 000 | ≈ −461 000 |

Two exact relations follow from one and the same M_F: the 1/z pole of S_D is −5 times that of S_C, and the z·D′/z term is 10 times the one in S_C (1920π²ε against 192π²ε).

**Warning.** S_C near zero must not be fitted with the functions 1, z, z·ln z, z², …: on the solutions the fit returns S_C(0) ≈ 0 while the actual value can differ by ≈ 10–20. Use `loops::zero::full`.

### 2.4. The point where the equation for D is singular

[derived] S_D contains D′ at the external momentum at every z, not only at zero:

    S_D(z) = 1920π²·ε(z)·D′(z) + (terms without D′(z)),     −1920π²·[z + ε(z)]·D′ = (terms without D′(z))

    ε(z) = −(z/8π²)·∫k dk·[ κ_T(x)·Y_T/A_T² + κ_S(x)·Y_S/A_S² ],   x = k/z

    κ_T = 5/32 − 5c/16 − 5x/96 + 77x²/576 − x³/96 + r·(x − 4)(6x² − 41x − 12)/576
    κ_S = 1/32 − c/16 + x/192 − x²/1152 + r·(x² + 20x + 12)/1152
    r = √(1 − 4/x) for x > 4 and for x < 0 (z < 0),   r = 0 for 0 < x < 4

- D′(z) enters through the rows D[z,z] and D[K′,z,z] = (D[K′,z] − D′(z))/(K′ − z) of the second-order vertices. The angular integral is exact; the pole at K′ = z is a principal value, because the rest of D[K′,z,z] does not contain D′(z).
- At large x κ_T = 5x/12 − 5/48 − 5c/16 − 25/(72x) − …, κ_S = x/48 + 1/192 − c/16 − 17/(288x) − …. The three orders give 1920π²·ε(z) = 1920π²ε + Gᴰ·z + Y_G·z² + …, with ε of section 2 and Gᴰ, Y_G of 2.3. These were derived separately, so this is a check of both (test `bend` in `rs/loops/src/sum.rs`).
- **The singular point** is the root z* of z + ε(z) = 0, and the condition on D is regularity there. Since ε(z) − ε has the sign of Gᴰ·z, z* ≠ −ε.
- **Why the condition cannot stand at −ε.** On any solution g(z) = S_D − 1920π²ε·D′ equals −1920π²(z + ε)·D′. Hence g(−ε) = 0 wherever D′(−ε) is finite, for every member of the line: it selects nothing. A program that continues a fit of g from z > 0 to −ε still sees the pole at z* between them, and for this reason gave points close to the right ones.

| `line2.st`, s | 0 | 0.0005 | 0.0020 | 0.0041 | 0.0111 |
|---|---|---|---|---|---|
| ε | ≈ −0.085 | ≈ −0.083 | ≈ −0.075 | ≈ −0.063 | ≈ +0.016 |
| z* | ≈ 0.061 | ≈ 0.059 | ≈ 0.055 | ≈ 0.047 | ≈ −0.014 |
| z*/(−ε) | 0.72 | 0.72 | 0.73 | 0.75 | 0.88 |

On `line1.st` z*/(−ε) is from 1.00 to 1.05. Command: `cd rs/loops && cargo run --release --example root -- ../higgs/data/line2.st 2 6`.

**What it changes in the solutions.**

- ε < 0: nothing. C and D are smooth functions by construction, so a solution of the equations on z ≥ 0 is regular at z* too. On the first solution of `line2.st` the remainder of S_D at p = √z* is ≈ 0.7 against 292 of matter, as at the neighbouring momenta.
- ε > 0: the point moves, because z* < 0 is reached by continuation. `loops --exact 1` (default) imposes the condition at z*; `--exact 0` does it at −ε as before. a = 1, |u| and the tail free, 41 external momenta from p = 0.05:

| s | condition, edge of the fit window | w | C(0) | D(0) |
|---|---|---|---|---|
| 0.351 | `line1.st` | ≈ −0.00390 | ≈ 0.1440 | ≈ −0.0034 |
| | −ε, sharp (`--exact 0`) | ≈ −0.00399 | ≈ 0.1456 | ≈ −0.0036 |
| | z*, sharp | ≈ −0.00400 | ≈ 0.1458 | ≈ −0.0036 |
| | −ε, smooth | ≈ −0.00406 | ≈ 0.1469 | ≈ −0.0037 |
| | z*, smooth (`--exact 1`) | ≈ −0.00407 | ≈ 0.1471 | ≈ −0.0038 |
| 0.27 | `line1.st` | ≈ −0.00518 | ≈ 0.1172 | ≈ −0.0021 |
| | −ε, sharp (`--exact 0`) | ≈ −0.00549 | ≈ 0.1205 | ≈ −0.0024 |
| | −ε, smooth | ≈ −0.00551 | ≈ 0.1207 | ≈ −0.0024 |
| | z*, smooth (`--exact 1`) | ≈ −0.00558 | ≈ 0.1214 | ≈ −0.0024 |

- The place of the condition is worth 0.3–1.4 % of w, the edge of the window in the fit of g up to 1.9 %. The whole spread, up to 8 % in w and 13 % in D(0) against the shipped lines, is the accuracy of the continuation to z < 0, not of the equations on z ≥ 0.
- The edge of the window is smooth with `--exact 1`. With a sharp edge the residue jumps when a momentum enters the window together with ε (at ε = 0.06 the momentum 0.6), and Newton does not converge there.

## 3. Contribution to S_C

[derived; valid for any s, w, C(z), D(z)] All three loops are in closed form. Measure d⁴q/π², Σ is the sum over q′ = q + p and q − p, F[a,b] = (F(a) − F(b))/(a − b).

**Why this is possible.** A change of coordinates turns the scalar wave into the conformally flat metric e^{2ω}δ, ω = ½ε·cos px (plus a volume correction −ε²/4). The TT modes on it are exact: h = e^{−2ω}h₀. Therefore the vertices are polynomials in the momenta.

**"Scalar - TT" exchange** (k is the squared momentum of the TT mode, q that of the scalar, z = p²; here φ is the angle between p and the momentum of the TT mode, not of the scalar):

    S_C^(ex) = Σ∫ sin⁴φ·U²·[ Y_T(k)/(A_T(k)²·A_S(q)) + Y_S(q)/(A_S(q)²·A_T(k)) ]
    U = q·C(q) + 3zq·C[z,q] − (z·C(z) + w/3)·[3k − 3q + z + 2c(q − 2k − 2z)]/q − 2w/3
        + (k/6)·{ D[z,k]·(2k − 3q) + D[q,k]·(2k − 3z) + D[z,q]·(3k − 2z − 2q) }

**TT loop.** First-order vertex per unit ω between normalized modes h (momentum² K) and h′ (K′), P = p²; 𝒯 = tr h′h, ℬ = p·h′·h·p, ℋ = (p·h′·p)(p·h·p):

    w:      −2w·{ [(¼ − s)·P + ¼(K + K′)]·𝒯 + s·ℬ }
    C(P):   −6P·C(P)·{ [(¼ − s)·P − ¼(K + K′)]·𝒯 + s·ℬ }
    D:      𝒯·{ ½[P(K + K′) − (K − K′)²]·D(P) − ½(K + K′ + P)·[K·D(K) + K′·D(K′) + K·K′·D[K,K′]] }
            − 2KK′·D[K,K′]·ℬ + 2K′·D[K′,P]·[(K′ − K − P)·ℬ + ℋ] + 2K·D[K,P]·[(K − K′ − P)·ℬ + ℋ]
    −∇²:    −(K + K′ + P)·𝒯 − 4ℬ

Values of (𝒯, ℬ, ℋ) by helicity: 2×(1; 0; 0), 2×(cos θ; ½ππ′; 0), 1×((1 + 2cos²θ)/3; ⅔ππ′cos θ; ⅔π²π′²), where θ is the angle between the momenta of the modes and π, π′ are their projections p. The second-order vertex, the scalar loop and the assembly are tables of exact fractions in [tt.rs](../rs/loops/src/tt.rs) (`loop_c`, `loop_s`).

The part of the TT loop quadratic in C(p²), separately:

    B(p)·C(p²)² = 18·C(p²)²·Σ∫ Y_T(k²)/(A_T(k²)²·A_T(k′²)) · [2B₂² + 2B₁² + B₀²]
    B₂ = α = (¼ − s)p² − (k² + k′²)/4,   B₁ = α·cosθ + ½·s·kk′·sin²θ,   B₀ = α·(1 + 2cos²θ)/3 + ⅔·s·kk′·cosθ·sin²θ

These closed forms are compared with sums whose vertices come directly from the action by the tests `bubble_is_quadratic_part`, `trade_is_exact`, `exchange_full_is_exact` (`rs/loops/src/closed.rs`), `loop_is_exact` and `scalar_is_exact` (`rs/loops/src/tt.rs`): `cargo test --release` in `rs/loops`.

## 4. Contribution to S_D

In this section everything is in units of m and in a different normalization of the denominators: κ_T = 2A_T/m = 1 + wP + DP², κ_S = −2A_S/m = (3/2)CP² + wP/2 − 1.

**TT loop** [derived], without the 1/p² pole; Tr_TT is taken on the wave at order ε²:

    S_D^(2) = (240/p⁴)·½Tr_TT[ Ẏ(Δ)/(1 + κ(P(Δ))) ],   κ(z) = wz + D(z)z²,   Ẏ = 4ρ − 2zρ′,   ρ = κ(P(z)) − κ(z)

Δ is −∇² compressed onto the TT modes. The curvature in the Hessian at second order in w and D is not included here; the full formula is below.

**Scalar loop** [derived]:

    S_D^(0) = (240/p⁴)·½∫d⁴q/π² { Ẏ₂g − Σ_± Ẏ₁A₁·g·g_± + Ẏ₀g²[Σ_± A₁²g_± − A₂] }
    Ẏ₁ = Ẏ[z, z_±]·b₁,   Ẏ₂ = Ẏ′(z)·b₂ + Σ_± Ẏ[z, z_±, z]·b₁²

Here z = q², z_± = (q ± p)², g = 1/A₀; b₁, b₂ and A₁, A₂ are the matrix elements of −∇² and of the regulated Hessian at first and second order in the wave; square brackets after Ẏ are divided differences.

**Both loops in full** [derived]. After averaging over the polarizations of the wave all squares and traces of the matrix elements are rational functions of K = k², K′ = (k + p)², X = k·p and P = p² with exact fractional coefficients (`rs/loops/src/tens.txt`). Assembly (y, ρ, g belong to their own branch, [ , ] are divided differences, Σ over the two neighbours, nb = neighbour):

    S_D = (240/p⁴)·½∫d⁴k/π² { Σ [ Y·g²·g′_nb·⟨a₁²⟩ − Y[K,K′]·g·g′_nb·⟨b₁a₁⟩ ] + g·y₂ − Y·g²·a₂ }
    a₁ = (first order of the action) + ρ[K,K′]·b₁,   a₂ = (second order) + ρ′·b₂ + Σρ[K,K′,K]·⟨b₁²⟩,   y₂ = Y′·b₂ + ΣY[K,K′,K]·⟨b₁²⟩

b₁, b₂ are the matrix elements of −∇².

**Ghosts** [derived]:

    S_D^(gh) = −(240/p⁴)·½{ Tr_⊥W(½K†K) + Tr₀W(−∇²) },   W = Ṗ/P,   K_ab = ∇_a v_b + ∇_b v_a

**"Scalar - TT" exchange, leading term** [derived] (q is the scalar momentum, k = −(p + q), z = q²):

    S_D^(ex) = −60·(2/π)·∫z dz ∫sin²θ dθ · f(cos²)·(3/2)·C(z)²z²·κ̇_S/κ_S² · 1/κ_T(k)
    κ̇_S = (3C(z)P + w/2)·Ṗ + w·(P − z),   Ṗ = 2a(1 + 2z²)e^(−z²),   f(x) = (19 + 22x + 4x²)/45

In this formula θ is the angle between p and q, and x is the squared cosine of the angle between p and k. κ̇_S is written for constant C; if C varies with z there is also a term with C′ (in full κ̇_S = 4ρ − 2zρ′).

**Normalization of this section:** the factor 240/p⁴ corresponds to the wave ε·cos(px)·e with e:e = 2.

**Exact vertex "wave p - scalar q - TT k" for any s** [derived], p + k + q = 0, all C and D at their own p², q², k² without the regulator; w and D in units of the action, ε_w = wp² + D(p²)p⁴:

    𝒱 = [3p²q²·C(q²) + w·p² + ε_w·(2(q·k)/q² − s)]·A + (4s·ε_w/q²)·B
        + 2k²·D[q²,k²]·Φ(q·p, p²) + 2p²·D[q²,p²]·Φ(q·k, k²) − p²k²·D[p²,k²]·[½(p² + k² + q²)·A + 2B]
    Φ(x, y) = 2x·B + (p·h·p)(k·e·k) + x(x + y/2)·A,   A = e:h,   B = k·e·h·p,   D[a,b] = (D(a) − D(b))/(a − b)

    S_D^(ex) = (5/(2π²p⁴))·∫d⁴q · Y_S(q²)/(A_S(q²)²·A_T(k²)) · ⅕Σ𝒱²

- Σ runs over the five polarizations of the wave e and the five modes h of unit norm. The terms with Y at the TT mode are not included here; the full exchange with both terms is `loops::closed::trade`, checked against the direct sum of loops by the test `trade_is_exact`.
- The divided differences of D must not be dropped: without them the vertex is off by several percent at s of order one, by tens of percent at s = 0, and by a factor of several near a zero of the denominator (approximate).
- The action behind the vertex is −wR + Ric·D·Ric − ⅓R·D·R − ½R·C·R. The program `rs/loops/examples/vertex.rs` expands it on three plane waves independently.

**Sum rule.** S_D(0) = 0 requires the gravitons to cancel the matter exactly: −292 for 4, 12, 24 without η. On the solutions of `line1.st` this gives C ≈ 3·s|u| at p ≈ 1.3, to ≈ 6 % at s = 1 and ≈ 20 % at s = 0.27.

## 5. The constant 10J and the A/T term in S_D at large z

In this section J is the integral below, not the constant of section 0.

T = m + wz + Dz²; κ = m − wP/2 − 3CP²/2 (scalar), κ_T = m + wP + DP²; ρ = 4r − 2zr′, r = κ(P) − κ(z).

    S_D ≈ 10J + A/T + O(1/z) + own part of D
    J = ∫dz [ (2r′ − 2zr″)/κ − r′(4r − 2zr′)/κ² ]
    A = 40∫dz z³(9C²/4 + 3CD/4 + D²/8)·ρ/κ² + 50∫dz z³D²·ρ_T/κ_T²

- **10J** [derived] is the trace of a nonlocal regulator. Here κ and r are the scalar ones (κ_S, r_S), z is soft.
  - The scalar mode on the background of the wave: h = (∇∇ − g∇²/4)σ. Its divergence acquires the addition R_ab·∇^aσ, the gauge forbids it, and the vector part removes it. What remains is an admixture of a hard spin-2 mode, ½(∂_c h_ab)·∂_cσ.
  - The weight of the admixture, averaged over directions, is θ² = ε²p²/(12q²). Hence −∇² of the scalar mode grows by ε²p⁴/(12q²).
  - The same shift in ½·y/κ gives S_D = 120·(1/12)·J = 10J. At finite b the factor changes by the fraction 3/b².
  - The correction to 10J is large, ≈ −10³/z on the states examined, so 10J is visible separately only at z ≳ 100. A part of it is the term 10·(M_F − M_F^matter) + 45J₀ of section 6; the rest is not derived.
- **Subtracting 10J** is a choice, not a consequence of the equations. The engine subtracts it with the weight z²/(z² + z₀²), z₀ = 3; this is the option `--tilt 3` of the program `loops`, and `--tilt 0` switches it off. On the solutions tried, the choice of the weight moves w by up to ≈ 0.2 % and C(0) by up to ≈ 1.4 %. It strongly affects the outcome of a descent (section 10).
- Approximate values of 10J on shipped solutions, from `Ready::tilt`: +2.1 (`line2.st`, s = 0); −1.0 to −1.2 (`line1.st`); −1.2, −2.6, −2.9, −1.3, +0.9 (`rs/quartic/data`, a = 1; 1.3; 1.5; 2; 2.5).
- **Short form of J** [derived]. It differs from the expression above by the total derivative (−2z·r′/κ)′, which vanishes at both ends. κ⁰ = m − wz/2 − (3/2)C·z² is without the regulator:

      J = ∫dz r′·(4κ⁰ − 2z·κ⁰′)/κ² = ∫dz r′·(4m − w·z + 3z³·C′)/κ²

  - Without a scale (m = w = 0, C constant) J = 0 for any regulator. So 10J does not enter the universal logarithm: it is created only by m, w and the running of C.
  - The subtraction does not follow from the equations. But 10J depends on the regulator and arises because the regulator is built from −∇² of the whole tensor of the scalar mode. If it is built from −∇² of the function σ itself, there is most likely no such constant [argument, not checked]: σ has no admixture of a hard spin-2 mode. That would be another legitimate regulator.
  - Therefore the subtraction is a change of scheme, and the difference between the two variants measures the dependence on it.
- **Regulator with a factor G(τ)** [derived]. Under R → G·R the rate becomes Y → G·Y − G′·r, G′ = dG/dτ, and

      J = ∫dz [ (G(2r′ − 2zr″) − G′r′)/κ − G r′(G(4r − 2zr′) − G′r)/κ² ]

  - Without the G′ term the subtraction does not remove the drift of D at p ≫ k.
  - The whole 10J must be subtracted, not its increment over the point: with the subtraction 10J − 10J₀ᵖ, where 10J₀ᵖ is the value at the point, D keeps drifting at the rate −10J₀ᵖ/(960π²) per unit τ as k → 0, and D at p ≫ k does not converge [derived].
  - **Consequence.** The sign of D far above the scale M (M² = w·k²) depends on the scheme.
- **The tail without the subtraction.** D′ → −10J/(1920π²·z), i.e. D ~ ln p. For 10J > 0 D goes down and w/z + D changes sign at large p, on the shipped solutions only at p/k of order hundreds [estimate], beyond the grid of the solution. For 10J < 0 the denominator does not close.
- **The literature** has no rule about the subtraction. There is a locality criterion: the flow divided by the function itself must tend to zero at p → ∞ ([1506.07016](https://arxiv.org/abs/1506.07016)). With the constant 10J the ratio falls only as 1/ln p. According to later papers this criterion is not met in every setup.
- **A/T** [derived] is a genuine term and must be kept. It is the leading order at p → ∞ with T → const; corrections are of order 1/z.

## 6. Tail: C and D at z ≫ 1

B = 2(5m₂ + m_s), m_i = (1/16π²)∫z dz G Ṙ G by branches, G = 1/(2A), Ṙ = 2Y; in the notation of section 1 this is B = (1/16π²)∫z dz·[5Y_T/A_T² + Y_S/A_S²]. Δ = D + w/z + m/z². B < 0 on `line1.st` and B > 0 on `line2.st` and at the s = 0 points (values in sections 7 and 8).

    S_C = −576π²·B·[ −(10/9)·s²C²/D + λ_C·C ],     λ_C = c²/27 + 17c/27 − 11/108
    S_D =  960π²·B·[ λ_D·D − (s²/162)·D²/C ],      λ_D = 8c²/27 + c/27 − 13/108

S_D also receives matter, 10J, A/T (section 5) and the term of gravitons and ghosts of order 1/z [derived, section 10]:

    S_D ∋ [10·(M_F − M_F^matter) + 45·J₀]/z,   M_F = −192π²w,   M_F^matter = ½(N_s − 4N_v + 2N_D)·J₀ = 2J₀ for 4, 12, 24

Other terms of the same order 1/z are not derived. S_C also has the pole −2(M_F − M_F^matter)/z; its effect is small.

**With derivatives** the equation is linear in ψ = 1/C; a dot is the derivative with respect to ln z [derived]:

    ψ¨ − Γψ˙ + 24λ_C·ψ = (80/3)·s²/Δ,   Γ = 1 + (2/3)(13c − 5) − 48/|B|

Accuracy on the solutions, approximate: S_C to ≈ 1–2 % at s ≥ 0.5 and ≈ 12 % at small s; S_D to ≈ 0.5 units once 10J is taken into account.

It is 1/C that oscillates, not C; the frequency is ω² = 24λ_C − Γ²/4. A sharp peak of C is the place where 1/C approaches zero.

## 7. A simple formula for C(z) at all z

[derived from the tail law; D is replaced by the constant D∞]

    1/C(z) = e^(−κL)/C(0) + β(1 − e^(−κL))/κ,   β = 5s²|B|/(9D∞),   κ = λ_C|B|/2
    L(z) = ½·ln[(D∞z² + wz + m)/m] − (w/r)·[arctan((2D∞z + w)/r) − arctan(w/r)],   r = √(4D∞m − w²)

At w = κ = 0 this is 1/C = 1/C(0) + (β/2)·ln(1 + z²/z₀²), z₀² = m/D∞.

Approximate comparison with `rs/higgs/data/line1.st` (a = 1). C(0), u, w and D∞ = D(z = 144) are taken from the solution, B is the integral of section 6:

| s | C(0) | D∞ | B | largest error of C, p ≤ 17 |
|---|---|---|---|---|
| 1.009 | ≈ 0.397 | ≈ 0.00469 | ≈ −0.104 | ≈ 7 % |
| 0.556 | ≈ 0.219 | ≈ 0.00296 | ≈ −0.245 | ≈ 7 % |
| 0.351 | ≈ 0.144 | ≈ 0.00196 | ≈ −0.514 | ≈ 15 % |
| 0.27 | ≈ 0.117 | ≈ 0.00148 | ≈ −0.852 | ≈ 24 % |

- C(0), u, w and D∞ are still taken from the solution, so this is a description of the solution, not a prediction.
- **At s < 0.3 the formula is no good.** At s ≈ 0 with a = 2 it is off by a factor of several: there B > 0 and the leading term s²C²/D vanishes.

For D there is no equally simple formula: S_D is the difference of two contributions that cancel by ≈ 80–90 %.

## 8. Solutions of the fixed-point equations

w, C(0), D(0), u and ε solve integral equations and have no closed form, so **all numbers in this section are approximate**. They are read from the shipped files and change with the regulator, the grid and the subtraction of 10J.

**Without the matter η:**

| file, a | s | w | C(0) | D(0) | ε |
|---|---|---|---|---|---|
| `line1.st`, 1 | 1.009 | −0.00208 | 0.397 | −0.0064 | 0.006 |
| | 0.556 | −0.00279 | 0.219 | −0.0048 | 0.015 |
| | 0.351 | −0.00390 | 0.144 | −0.0034 | 0.034 |
| | 0.27 | −0.00518 | 0.117 | −0.0021 | 0.058 |
| `line2.st`, 2 | 0 | 0.0219 | 0.211 | −0.0291 | −0.085 |
| | 0.0010 | 0.0212 | 0.208 | −0.0283 | −0.080 |
| | 0.0041 | 0.0188 | 0.202 | −0.0258 | −0.063 |
| | 0.0101 | 0.0134 | 0.208 | −0.0206 | −0.004 |
| | 0.0122 | 0.0114 | 0.285 | −0.0201 | +0.044 |

The line with a = 2 ends near s ≈ 0.012. At s = 0 without η, w depends weakly on a (by ≈ 6 % for a from 1 to 2.5), while C(0) and D(0) change by a factor of about two; by themselves they are not observables.

**With η(p²), s = 0** (`rs/quartic/data`; η at p = 0):

| a | w | C(0) | D(0) | ε | η_φ; η_ψ; η_A |
|---|---|---|---|---|---|
| 1 | 0.0312 | 0.38 | −0.050 | −0.039 | 0.28; 0.052; −2.5 |
| 1.3 | 0.0356 | 1.3 | −0.060 | +0.002 | 0.23; 0.042; −2.0 |
| 1.5 | 0.0359 | 2.1 | −0.061 | +0.012 | 0.22; 0.038; −2.7 |
| 2 | 0.0317 | 0.24 | −0.045 | −0.022 | 0.16; 0.025; −2.2 |
| 2.5 | 0.0316 | 0.11 | −0.034 | −0.073 | 0.15; 0.023; −2.4 |

- C(0) for a = 1.3–1.5 is the least reliable number of the table.
- The line passes through ε = 0 between a = 1 and 1.3 and again between 1.5 and 2.
- At ε < 0 the condition is smoothness of D at the singular point z* > 0 (2.4). At ε > 0 the solution is smooth on z ≥ 0 for any member of the line, and the condition means smoothness at z* < 0, i.e. at timelike momentum. This continues the same condition, but there is no separate derivation that it is the one needed at ε > 0. The shipped points with ε > 0 were found with the condition at z = −ε.
- The smallest 1 + z·D/w on the first solution of `line2.st` is ≈ 0.061 at p = 2.6k. This is with the subtraction of 10J = +2.1; without it D falls as ln p and the same quantity reaches zero at p/k ≈ 200 [estimate: the law of section 5 continued from p = 17k].

**How to reproduce.** Rates of the Yukawa, quartic and gauge couplings and η at the points:

```bash
cd rs/higgs && cargo run --release -- data/line2.st 2
```

Check of w from M_F, S_C(0) and S_D(0) at the points with η. It uses constant η, so w differs by ≈ 1–2 % and S_D(0) by a few units out of several hundred:

```bash
cd rs/fluct && cargo run --release -- mix --dir ../quartic/data
```

Remainders of the equations at chosen momenta, first solution of `line2.st`:

```bash
cd rs/loops
sed -n 3p ../higgs/data/line2.st > s0.st
REG=2 cargo run --release --example rest -- s0.st "$(sed -n '1s/^PS //p' ../higgs/data/line2.st | tr ' ' ',')" 0.1,1,5.5 1.5
```

## 9. Higher powers of curvature: R³ and the whole f(R)

Term of the action +c R³ (Γ = ∫(−wR − ½C R² + cR³ + …)). On S⁴ at s = 0 the spin-2 Hessian equals f′(R)·(z + R/6) plus terms with D, where f′(R) = w + C(0) R − 3c R². Notation: κ(z) = s|u| + w P + D(P) P², P = z + a·e^(−z²), y is the numerator of the loop; the regulator does not depend on R.

On S⁴, κ is replaced by κ + k₁R + k₂R² + k₃R³:

- k₁ = w(2/3 − (1 − s)/2) + z(C(0) + D/2),
- k₂ = C(0)/6 + D/18 − 3c z,
- k₃ = −c/2.

Orders of the trace (½ y/κ, integrals over z from 0 to ∞, F(z, R) = ½ y/κ(z, R)):

T(R) = 5∫z F dz − (5/6) R ∫F dz − (R²/432) F(0, R) − (311/54432) R³ F′(0, R).

Order R gives the spin-2 contribution to M_F; for momentum-dependent D, the D in k₁ is replaced by (2D(z) + D(0))/3. Order R³ gives the source c₀ = −T₃/(32π²); the response of c to itself is linear.

- **The source is not a universal number.** With a = 1 and s ≥ 0.27 it is ≈ 0.04–0.15, with a = 2 and s ≤ 0.01 ≈ 10–50: near s = 0 it depends strongly on the ordering of D(−∇²) on a curved background and on D.
- **Why the series is bad near s = 0.** κ becomes small there, and z·C(0)·R becomes comparable with it already at R ≪ k². Beyond that the series in R diverges, and truncation at R³ says nothing about the solution. The correct answer comes from the whole f(R).
- The engine does not compute the sources of the cubes on the current solutions; see [next_steps.md](next_steps.md).

### The whole f(R) at s = 0

φ(R) = −F′(R), φ(0) = w, φ′(0) = C(0). The regulators r_T, r_S are the same as on the flat background; z_s = z + 2R/3 is the eigenvalue of the scalar:

    κ_T = φ·(z + R/6) + [D(z)·z + D(0)·R/6]·(z + R/3) + r_T(z)
    κ_S = −½ z_s·[φ + (φ′ + C(z_s) − C(0))·(3z_s − R)] + R·[z(D(z) − D(0))/12 − z²D′(z)/6] + r_S(z)
    16π²·(4F + 2Rφ) = (16π²/V)·½·Σ[y_T/κ_T + y_S/κ_S] + t₀ + t₁R + t₂R²,     V = 384π²/R²

The sums run over the exact spectrum of S⁴ (l ≥ 2), at R < 0 over the Plancherel measure of H⁴. t₀, t₁, t₂ are ghosts and matter; they are given by the orders R⁰, R, R² of the solution itself. Ghosts and matter give t₁ = (μ − 7/2)·J₀/6, with μ = ½(N_s − 4N_v + 2N_D); for μ = 2 this is −J₀/4.

The following statements are numerical; the program that integrates this equation is not part of the engine, and the numbers are approximate.

- At R > 0 the solution continues smoothly up to R of a few k², and φ′ changes by ≈ 10–25 %, i.e. the true correction to C·R² is small.
- At R < 0 it breaks off at |R| ≈ 0.01 k², where κ_T passes through zero.
- **R > 0 selects nothing:** neighbouring w fit as well. So together with f(R) the conditions M_F and S_C(0) = 0 no longer fix w and C(0): they contain φ″(0) and φ‴(0). The solutions of section 8 are those where these vanish.
- The momentum dependence of the R³, R⁴ coefficients is not included.

### Contribution of φ″(0) and φ‴(0) to the conditions of the point

[derived; s = 0, regulator a·e^(−z²)] φ″ and φ‴ are the values at R = 0 (the coefficients of R³ and R⁴). r = κ(P) − κ(z), y = 4r − 2z·r′, κ_S, κ_S′ are at k and k′ = |k⃗ ± p⃗|² with the regulator (κ_S < 0), y_S[k, k′] and r_S[k, k′] are divided differences, ∫ is over k from 0 to ∞, z = p².

    M_F     += (9/2)·φ″·J₃,          J₃ = ∫k³·y_S/κ_S² dk
    S_C(p)  += φ″·L(p) + φ″²·Q(p) + 27·φ‴·J₃          (the pole 2M_F/z is subtracted)
    S_D(p)  += 0
    Q(p) = 81·∫k³·y_S/κ_S²·⟨k′²/κ_S′⟩ dk
    L(p) = −90·∫k²·y_T/κ_T² dk − 9·∫k²·y_S/κ_S² dk
           − (18/z)·∫k²·⟨k′·[4y_S·V/(κ_S²·κ_S′) − 2y_S[k, k′]·b/(κ_S·κ_S′)]⟩ dk
    ⟨F⟩ = (2/π)∫₀^π F·sin²θ dθ

At p = 0 the exchange can be done to the end:

    Q(0) = 81·∫k⁵·y_S/κ_S³ dk
    L(0) = −90·∫k²·y_T/κ_T² dk + 108·∫k²·y_S/κ_S²·(1 − k·κ₁/κ_S) dk
    κ₁ = −w/3 − (k/2)·(3C(k) + C(0)) − k²·C′(k) + k·(D(k) − D(0))/12 − k²·D′(k)/6

"Scalar - scalar" vertex on a wave R with zero trace, with q = k′:

    X = (k′ − k)·[z² − z(k + k′) + 4kk′]/(8zkk′)
    b = B/(3kk′) + X·(k′ − k),     V = U/(3kk′) + X·(κ⁰(k′) − κ⁰(k)) + r_S[k, k′]·b,     κ⁰(k) = −wk/2 − (3/2)C(k)k²
    B = −(1/8)·[6z³ − 14z²(k + q) + 7z(k² + q²) + 8zkq + k³ + 5k²q + 5kq² + q³]

U is the sum of the products from the table; λ = z² + k² + q² − 2zk − 2zq − 2kq, m = z² + k² + q² − 2zk − 2zq + kq:

| at | factor |
|---|---|
| w | −(1/16)·[4z³ − 4z²(k + q) − z(k² + q²) + k³ − 7k²q − 7kq² + q³] |
| C(z) | −(3/8)·z·[2z³ − 6z(k² + q²) − 5zkq + 4k³ − k²q − kq² + 4q³] |
| C(k) | (3/16)·k²·[−8z² + 13zk + zq − 5k² + 10kq + 7q²] |
| C[k, z] | (9/8)·z·k²·[−2z² + 4zk + zq − 2k² + kq + q²] |
| C[k, q] | (9/8)·k²q²·(z + k + q) |
| D(z) | (1/8)·[(k − q)² − z(k + q)]·m |
| D(k) | (1/8)·k·(z − k + q)·m |
| D[k, z] | (1/16)·k·[2z² − 4zk + zq + 2k² + kq − 3q²]·λ |
| D[k, q] | (1/16)·kq·(k + q − 3z)·λ |

The factors at C(q), D(q), C[q, z], D[q, z] follow from the exchange k ↔ q.

**Why S_D does not change.** For a spin-2 wave the linear part of R vanishes, and at second order the vertex φ″·R⁽²⁾·(δR)² behaves like the Einstein term and goes entirely into the pole 10M_F/z [derived].

Approximate values on the shipped point a = 2 with η(p²) (`rs/quartic/data/V2_1.st`): M_F ≈ −106·φ″, L(0) ≈ −71, Q(0) ≈ 1.03·10⁴, S_C ≈ −637·φ‴. The response at p > 0 is printed by the example `six` of `rs/loops` (feature `cubes`), which gives the coefficients of S_C and S_D linear and quadratic in each cube, including the M_F pole; for the action +c·R³, φ″ = −6c:

```bash
cd rs/loops
cargo run --release --features cubes --example six -- ../quartic/data/V2_1.st "$(grep -oE '[0-9.]+' ../quartic/data/nodes58.txt | paste -sd,)" 0.1,1 1 2 4
```

The φ‴ contribution does not depend on p. At constant φ‴, C(p²) therefore grows or falls as ln p.

### Contribution of all cubes to M_F

[derived; constant coefficients, L ∋ c·(cube), s = 0]

    M_F(R³)  = −27·J_S·c
    M_F(RS²) = −(15·J_T + ¾·J_S)·c
    M_F(RC²) = −30·J_T·c
    M_F(S³) = M_F(CSS) = M_F(C³) = 0
    J_i = ∫₀^∞ z³·y_i/κ_i² dz

κ_T = wP + D(P)P², κ_S = −wP/2 − (3/2)C(P)P². Integration by parts removes the regulator rate (F = D, b = w for T; F = −(3/2)C, b = −w/2 for S):

    J = lim_{L→∞} { 2L⁴/κ(L) − ∫₀^L [4z³/κ + 2z⁴·(b − z²F′(z))/κ²] dz }

Approximate values on the shipped points with η(p²) (`rs/quartic/data`):

| a | J_T | J_S | M_F(R³)/c | M_F(RS²)/c | M_F(RC²)/c |
|---|---|---|---|---|---|
| 1 | ≈ 3.56 | ≈ −16.1 | ≈ 435 | ≈ −41.3 | ≈ −107 |
| 1.3 | ≈ 4.02 | ≈ −16.7 | ≈ 452 | ≈ −47.7 | ≈ −121 |
| 1.5 | ≈ 4.50 | ≈ −18.1 | ≈ 488 | ≈ −54.0 | ≈ −135 |
| 2 | ≈ 6.25 | ≈ −23.6 | ≈ 637 | ≈ −76.0 | ≈ −187 |
| 2.5 | ≈ 8.99 | ≈ −26.8 | ≈ 724 | ≈ −115 | ≈ −270 |

- J_T and J_S cannot be expressed in elementary functions: C(z) and D(z) are known numerically.
- κ_T is small, so the integrals have to be taken at least up to z ≈ 4.

## 10. Flow in k and the descent

τ = −ln k, derivatives at constant physical p [derived]:

    dw/dτ = 2w + M_F/(96π²),   dC/dτ = S_C/(576π²),   dD/dτ = −S_D/(960π²)

At constant z = p²/k², −2z·C′ and −2z·D′ are added for C and D. The right-hand sides vanish on the solution of section 2.

**Regulator.** If r and y are built from the current w, C, D, then y contains their rates and the system must be solved for them; where its determinant vanishes, the descent stops. If r and y are built once and for all from the solution (w_*, C_*, D_*), and in κ = κ_cur(z) + r_*(z) only the kinetic parts are current, the flow is explicit and there are no such places. The fixed point is the same. The idea is the "pure" regulators of Narain and Percacci, [arXiv:0910.5390](https://arxiv.org/abs/0910.5390).

**Programs.** The descent is `cargo run --release --example spusk` in `rs/loops`; its variables are described at the top of the file. No descent paths are shipped, so the numbers about paths below are approximate and were obtained on particular paths.

- Growth exponents at s = 0 without η: one fast complex pair, ≈ 7 ± 5i, and slower real ones, ≈ 1–2. With η at a = 2: a real one ≈ 3–4 and a pair ≈ 1 ± 5i. They depend on the set of functions; `rs/descent/examples/modes.rs` computes them from a Jacobian.
- With the C and D of the fixed point and w ≳ 0.1 the flow goes to w ≫ 1 by itself. There w grows as 1/k² and w·k² is constant: this is ordinary gravity.
- Successful starting directions form a band. On one side it is bounded by C(0) running off upwards, on the other by the spin-2 denominator approaching zero. The edges are not determined precisely: the grid decides the outcome when the margin of the denominator is ≈ 10⁻³ or less.
- C* and D* above the last node of the point must be continued by the equation of the point itself (`loops::direct::mend`). Any other continuation leaves a false constant source in the descent, and the margin decreases at a constant rate at any w.

**Descent from the point with the matter η.** η are recomputed from the current state of the gravitons, and the difference of the matter contributions at the current η and at the η of the point is added to the rates.

- **η at large w** [derived]. The graviton regulator is fixed, so at w ≫ 1 the terms with a single propagator 2/(wz) and −4/(wz) remain:

      η_A → −2J/(16π²w),   η_φ → +(3/2)J/(16π²w),   η_ψ → −(9/16)H/(16π²w)

  with J and H of section 0. The limits depend only on a:

  | a | η_A·w | η_φ·w | η_ψ·w |
  |---|---|---|---|
  | 1 | −0.0089514… | +0.0067135… | −0.0016321… |
  | 2 | −0.0114205… | +0.0085654… | −0.0021722… |

  At finite w the deviation is approximate: ≈ 1 % at w = 1000, ≈ 5 % at 100, ≈ 23 % at 10 (η_A, a = 2).
- As w grows, η go to zero as 1/w and matter becomes ordinary. η must run: with η frozen at the values of the point the same start can close the spin-2 denominator.

**Margin of the spin-2 denominator.** Let m be the smallest value of 2A_T/(wk²) without its regulator, reached at |k| = k₀.

- **Equation** [derived]: dm/dτ = −A + B/√m at the bottom of the dip. If A falls as 1/w, without the barrier the margin loses a further A/2. It stays finite when m is larger than A/2; where m is smaller, it settles on the barrier m* = (B/A)².
- **B** [derived]:

      B = 3I/(8π²w²√b),   I = ∫ q⁶ g²·2|Y_S|/(2A_S)² dq,   g = C(q²) + D(q²)/3 − w/(18k₀²)

  b is the curvature of the dip in k, b·w ≈ 0.034 on the paths examined. At large w, B falls approximately as w^(−3.5), so m* falls approximately as w⁻⁵. The program `rs/loops/examples/lastdip.rs` compares this with the difference of rates.
- **The limit of A·w is exact** [derived]:

      A·w → (9/2)·J₀(a)/(96π²) = 3J₀/(64π²),   independent of the matter content

  This is 0.0125201… at a = 1 and 0.0178094… at a = 2. Derivation: take S_D at large p. The graviton loops drop out as 1/w, the matter loops decay faster than 1/z, and two terms remain:

      z·S_D → 10·M_F + 45·J₀,   M_F = (μ − 7/2)·J₀,   J₀ = ∫₀^∞ W dz,   W = Ṗ/P

  - 10·M_F/z is the subtracted pole. Ghosts: −3 from the transverse vector and −½ from the scalar. Matter: μ = ½ per scalar, −2 per vector, +1 per Dirac fermion; for 4, 12, 24 μ = 2.
  - 45·J₀ is the shift of soft ghosts on a hard wave, from S_D^(gh) of section 4. For constant v the wave gives K = v·∂h. This is a TT tensor, the response ∂u does not cancel it, and the level ½K†K grows by ½(v̂·p)²⟨h²⟩. The sum over the three transverse v after averaging over q is (3/8)·p²⟨h²⟩, and ∫z·W′dz = −J₀. Hence 120·(3/8)·J₀ = 45·J₀. The scalar ghost gives no such shift: a constant is its zero mode.
  - A·w contains −M_F/J₀ + z·S_D/(10·J₀) = (7/2 − μ) + (μ + 1) = 9/2.
  - The limit holds **only with the subtraction of 10J** (section 5). At the dip z = k₀² ≈ 25·w, and the constant of section 5 falls as 1/w, so without the subtraction it contributes to A·w the amount k₀²·10J/(960π²) of the same order as the limit itself. Whether the margin stays finite can therefore depend on the choice of the subtraction. The example `tenj` of `rs/loops` prints this contribution along a path.
- **Two outcomes** [derived from these laws]. If the margin is larger than A/2, it stops at m∞ ≈ m − A/2. If it is smaller, the barrier keeps the denominator from changing sign, but m → 0 at k → 0: the spin-2 denominator touches zero at p² ≈ 25·w·k², and the full propagator has a double pole there at spacelike momentum. Such paths are physically unacceptable, although the computation does not break off on them.

**No-tachyon condition** [derived]: the spin-2 denominator without the regulator is w·p² + D(p²)·p⁴, so at all p one needs

    −p²·D(p²) < w

On the successful paths examined the smallest 1 + p²·D/w is ≈ 0.001–0.015 near p² ≈ 20–25·w·k². There is no pole, but graviton propagation there is strongly enhanced.

**Barrier at the zero of the denominator** [derived; s = 0]. Let 2A_T/(wk²) = m + b(k − k₀)² near the narrowest place. At m → 0 the "scalar - TT" exchange hits the sphere |k| = k₀:

    S_D(p) = −G(p)/√m + …,   G(p) = (20k₀/(w√b·p⁴))·∫₀^π sin²χ dχ · (−Y_S(q²))/A_S(q²)² · ⅕Σ𝒱²,   q² = p² + k₀² + 2pk₀cosχ

- Σ𝒱² ≥ 0, and Y_S < 0 wherever the regulator acts for the regulators used, therefore G > 0: the exchange raises D and opens the denominator. The closer the zero, the stronger.
- Not proved: that the weaker contribution of the TT loop of opposite sign never outweighs it, and that the same holds at s > 0.
- The loop grid must resolve the sphere of width √(m/b). `rs/loops/examples/barrier.rs` compares the formula with direct sums.

**Condition at zero for the flow** [derived]: at constant z D is transported with velocity 2(z + ε). At ε < 0 no data are needed at the edge z = 0, at ε > 0 they are, and the equation does not supply them.

### Slopes of C(0) and D(0) at w → ∞

[derived from formulas 2.2 and 2.3 at s = 0]

    S_C(0) → 4 − 30 = −26,        dC(0)/d ln w → −26/(1152π²) = −0.002287
    S_D(0) → 292 + 648 = 940,     dD(0)/d ln w → −940/(1920π²) = −0.049605

The numbers do not depend on a, on the functions of the point or on the trajectory. The −8 and +16 in them are ghosts, the rest (−22 and +632) gravitons.

**Derivation.** On the descent the regulator is frozen at the point: R = k⁴ρ*(z). At w ≫ 1 gravitons are cut off at z ~ ρ*/w ≪ 1, where ρ* = ρ*(0), i.e. these are masses: A_T = w(z + m)/2, Y_T = 2wm, A_S = −w(z + M)/4, Y_S = −wM; C and D drop out as ln w/w. The integrals that remain are

    w∫T dz = 8,   w²∫z·T·g dz = 8,   w∫Σ dz = −16,   w²∫z·Σ·h dz = 32,   w²∫z(T·h + Σ·g) dz = −32,   Y_T/A_T = Y_S/A_S = 4

(T = Y_T/A_T², Σ = Y_S/A_S², g = 1/A_T, h = 1/A_S). The last but one equals −32·(−(m∂_m + M∂_M))∫z dz/((z + m)(z + M)) and does not depend on the ratio M/m: the integral diverges logarithmically, so its scale derivative is −1. Hence

    S_D: ½(1097.78 + 317.78 + 533.33 + 17.78 − 88.89) − 193.33 − 113.56 + 16 = 648
    S_C: ½(97.78 + 37.78 − 122.67 + 65.78 − 8.89) − 103.33 + 46.44 − 8 = −30

(The decimals in the last two lines are rounded fractions; the sums 648 and −30 are exact.) The limits are printed by

```bash
cd rs/loops && cargo run --release --example limit
```

for C = D = 0 and w up to 1000, without the matter part 4 and 292. At finite w the slopes differ from the limit by a few percent at w ≈ 10.

**Logarithm in p.** For gravitons the threshold p² ~ k²ρ*/w ∝ k⁴ falls twice as fast in k as the usual one, so they count as one half per ln p: at k → 0 and p ≪ M

    dD/d ln p² → +(292 + 16 + 316)/(1920π²) = +624/(1920π²) = +0.0329
    dC/d ln p² → −(4 − 8 − 11)/(1152π²) = +15/(1152π²)

The same program gives the limits 332 and −19 for the regulator that runs together with w, i.e. 16 + 316 and −8 − 11.

**On completed descents** this logarithm describes D(p²) approximately:

    D(p²) ≈ β·ln(p²/(y₀M²)),   β = 624/(1920π²) = 0.0329289…,   1 ≤ p²/M² ≤ 30

y₀ is not universal: ≈ 65–95 on the paths examined, depending on a and on the start. Hence the smallest 1 + p²D/M² ≈ 1 − βy₀/e at p² ≈ y₀M²/e. The graviton part, 332 of 624, depends on the gauge and on the metric parametrization: for the fluctuation with g = 1 + h it is 42 in the literature (A_h = 7/(20π), [arXiv:2102.02217](https://arxiv.org/abs/2102.02217)). Therefore the physical meaning of a zero of 1 + p²D/M² is not established.

**Graviton part at C = D = 0 in a general gauge** (the integer coefficients were identified from numerical values, not derived). Gauge fixing ½y₀w·χ², χ = div h − (1 + b)/4·∇tr h; α = 1/y₀ (here y₀ is the gauge parameter), x = 1/(3 − b); instead of 332 in 624 = 292 + 332 stands

    g = ḡeʰ:    332 − 100α + 30α² − (320 − 160α)x + (240 − 560α + 160α²)x² − (960 − 320α)x³ + (1440 − 960α + 160α²)x⁴
    g = ḡ + h:  112 − 40α + 30α² − 240x + (800 − 80α)x² − (1920 − 640α)x³ + (1440 − 960α + 160α²)x⁴

The gauge used here (tr h = 0, x = α = 0): 332 and 112. De Donder (b = 1): 202 (α = 0) and 102 (α = 1) for eʰ; 42 at both α for 1 + h, as in ’t Hooft - Veltman. The coefficient of C² at Ric = 0 is 53/45 everywhere.

The sign is opposite to the slope in ln w: D(p) freezes when k drops to the threshold, and the smaller p, the longer D decreases.

**Sign of V, the condition for a stable start of the descent** [derived]. V = (1/8π²)∫z dz [(5/12)·y_T/K_T² + (1/12)·y_S/K_S²] at η_h = 0 is the growth rate of ⟨h_nn²⟩, so for pure powers it does not depend on the strength and shape of the regulator:

    κ_T = Dz², κ_S = −(3/2)Cz²:   V = (1/8π²)·[5/(6D) − 1/(9C)],   V > 0 ⇔ C/D > 2/15   (f₀² < (5/2)·f₂²; f₂² = 1/D, f₀² = 1/(3C))
    κ_T = wz,  κ_S = −wz/2 (GR):   V = (1/8π²)·I/(4w) > 0,  I = ∫dz·ŷ/(z·(1 + r)²) > 0,  R_T = w·z·r = −2R_S,  y_T = w·ŷ

In the general case the propagator near the cutoff decides: V > 0 if 5/κ_T > 1/|κ_S| [estimate]. A mass m > 0 works against this: it enters κ_S with the opposite sign and reduces |κ_S| at small z.

**Relation between y′/y, V and the top mass** [derived for one-graviton exchange, without the matter η and couplings to curvature; up to corrections of a few percent]. At κ_S < 0, R_T > 0, R_S < 0, η_h < 4:

    y′/y ≥ (9/8)·V

Consequences:

- y′/y < 0 is possible only at V < 0: nonzero Yukawa couplings and a stable start of the descent are incompatible in this approximation.
- Top: the nonzero point y_t² = (2/9)·16π²·|y′/y| is also the upper bound. For y_t(M_Pl) ≈ 0.38 one needs y′/y ≲ −0.004, i.e. V ≲ −0.004 [estimate: one loop, without gauge couplings; the input 0.38 is itself approximate].

**Condition for the absence of a zero of 1 + p²D/M²** at D = β·ln(p²/(y₀M²)) [derived; β depends on the gauge]:

    y₀ < e/β   ⇔   D(p² = M²) > β·(ln β − 1)

For β = 624/(1920π²) the bounds are 82.55… and −0.14533….

## 11. Which coefficients are exact and which are not

| What | Status |
|---|---|
| J₀, J, H, I_b, I_f, η·w and A·w at w → ∞, slopes of C(0) and D(0) at w → ∞ | exact, depend only on a or on nothing |
| M_F, condition at zero, ε, b_C, b_D | exact integrals of the solution |
| All factors of S_C and S_D near zero up to and including order z (2.2, 2.3), matter | exact integrals of the solution |
| Exchange, TT loop, scalar loop, ghosts in S_C and S_D at any p | exact formulas; a double integral remains |
| 10J, A/T, λ_C, λ_D, B, barrier G | derived; A/T and the tail are leading order, the 1/z term in the tail of S_D is not derived completely |
| The z²·ln z and z² terms near zero | not derived; because of them the expansion is usable at p ≲ 0.1, beyond that the full loops are taken |
| First correction to 10J | numerical only |
| w, C(0), D(0), u, growth exponents, y₀, margins | numerical, approximate, depend on the solution |
| y′/y | numerical, approximate; its sign is not established |

## 12. Second variation of the fluctuation action on S⁴

**Second variation, all orders in R** [derived; the first order in R agreed with the `psicurv` code]. The `fluct` action: −wR + Ric·D(□)·Ric − R·(C/2 + D/3)(□)·R, g = ḡe^h, tr h = 0. Written through S_ab = Ric − gR/4 it equals −wR + S·D·S − ½R·(C + D/6)·R. On the sphere δS = ½(−∇² + R/6)h for spin 2 and −¼zH for the scalar mode, δR = ¾z(z − R/3)σ, and □ acting on the constant curvature of the background gives C(0) and D(0). With the norm ½hAh, z is −∇² of the mode (for the scalar one, on σ), z′ = z − 2R/3 is −∇² on the tensor H:

    A_T = ½(z + R/6)·[w + C(0)R + D(z)(z + R/6) + D(0)R/6]
    A_S = −¼z·[w + C(0)R + C(z)(3z − R)] + ⅛z·[z(D(z′) − D(z)) + (R/3)(D(z) − D(0))]

The shift ξ is not free here. Only m, (w_T − w)z, (w_S − w)z and the regulator are not taken from the action.

## 13. Full rate of the graviton propagator in loops

The graviton propagator is 1/(κ + R), z = q²/k². The derivative ∂̃ in loops acts only on the regulator:

    Ṙ = (4 − η_h)·R − 2z·R′

But κ (m, w, C, D) also changes with k. At the fixed point L = (4 − η_h)·κ − 2z·κ′, where L is the whole right-hand side of the ⟨hh⟩ equation, with loops of both matter and gravitons. The rate of the whole propagator [derived]:

    Ẏ = Ṙ + L = (4 − η_h)·(κ + R) − 2z·(κ + R)′,     k∂_k G = −G·Ẏ·G

**Where it comes from** [argument]. If the self-energy of a field is one-loop with the full propagator, Σ = ∫T·G with constant vertices T, then k∂_kΣ = −∫T·G·Ẏ·G. In the exact flow the addition L comes from vertices with higher powers of the fields. This is a partial summation, not an exact equation: crossed diagrams and the running of vertices are not included.

**Replacement in η and in the Yukawa coupling:** Ṙ → Ẏ in the graviton line, κ is not shifted. On a constant background h̄, κ + R is a 6×6 matrix over the modes, and 2z∂_z is replaced by |q|∂_|q| at a fixed direction of q.

**Relation to the matter loops Δ.** The shift κ → κ + Δ with the rate Ṙ + ∂̃Δ, and the rate Ẏ with the old κ, are two forms of one and the same matter contribution [derived]. If κ runs only because of matter, η_h = 0 and the exchange is one-loop, they agree at all orders. They must not be added.

**Check: η_h from different vertices.** At p → 0 and first order in h̄ the gauge and the metric parametrization e^(h̄+h) change h̄ itself, equally for all fields; the field renormalization can depend only on tr h̄². Therefore η_h from h̄ϕϕ and h̄ψ̄ψ must agree [derived]. At second order the remainder does not have to vanish.

With the rate Ṙ this equality is violated on the solutions by ≈ 0.05, with Ẏ it holds to ≈ 0.003; the vertex h̄AA gives the same value. This is why Ẏ is used. Further exact relations:

- The field renormalization depends only on tr h̄², so the second-order remainders must satisfy B_y = B_ψ + B_ϕ/2 [derived].
- Convergence of the integral with Ẏ relies on C, D ~ z^(−η_h/2) with the same η_h as in Ẏ. If η_h is changed with the old C and D, at large q there remains (η_h of the solution − η_h)·κ, and the integral diverges logarithmically [derived].
- For matter the same form corresponds to the full rate of its propagator, with an addition of order η from the whole kinetic term; its contribution is of order η² [derived].

**Mass from graviton loops: the subtraction** [derived]. On a constant traceless background h̄ the graviton contribution to the right-hand side is F(h̄) = ½∫_q Tr[(κ + R)⁻¹·Ẏ], L(0) = 4·(coefficient of tr h̄²).

- If the whole κ is a function of the covariant momentum e^(−h̄/2)q, then at large q the trace depends only on it, and ∫d⁴q f(|e^(−h̄/2)q|) does not depend on h̄ (det = 1). Such a term χ(z_h)·Tr[κ⁻¹·((4 − η_h)κ − 2zκ′)] is subtracted under the integral exactly; χ is a smooth switch-on at large z_h = |e^(−h̄/2)q|², necessarily above the zero of the scalar κ_cov (z of order 1): κ⁻¹ has a pole there. The remainder dies out together with R.
- A divergence appears only if m and (w_S − w)z are treated as flat at all q: then L(0) grows with the upper limit of the integral. At q ≫ k there must be no violation of covariance, so κ = κ_cov(z_h) + f(z)·κ_flat(z), κ_flat = m + (w_i − w)z, f → 0 at z ≫ 1.

For w (order z¹) the same rule removes the power divergence. What remains is a logarithm ∝ w·∫dq/q·1/D, the usual running of w in C- and D-gravity; with the tail C, D ~ z^(−η_h/2) it turns into the slowly converging power z^(η_h/2) [argument, not computed].

**Where to put the full rate** [derived by counting cuts at two loops]. ½Tr ln(K₀ + Σ) contains ½Tr GΣ = n·Γ₂, n being the number of graviton lines of the diagram.

- Exchange, η_h from the matter vertices, Yukawa coupling: the line with Σ stands inside another diagram, each cut enters once, the rate is Ẏ.
- Graviton loops inside ⟨hh⟩: n = 1 from the matter loop, so at Z = v₁ = v₂ = 1 L_matter(h̄) is added to Ṙ, the exact one on the background h̄, not a function of z_h. The same thing is the cut of the matter line in its own loop with the corrections Z, v₁, v₂; this is how it is computed. For purely graviton diagrams n = 2 or 3, all their cuts are already given by Ṙ with the full κ, Γ₃, Γ₄, and L_grav there would be double counting. Covariant Γ₃, Γ₄ instead of the full ones are a separate error.
- L_matter tends to a constant at large z, there is no term ∝ z. But its vertices with a hard graviton and soft external h do not become covariant, so L_matter(h̄) must not be replaced by a function of z_h: the contribution to w would grow with the upper limit of q.

**Normalization of h** [derived]. There is one h for all fields, so its factor is taken from one vertex, the scalar one at p = 0, as in the condition on η_h.

**Shape at small z** [derived]. At fixed D(0) the equation for D at z → 0 gives −η_h·D(0) = [z²]L_T: the coefficient of z² directly sets η_h. C and D receive the source δL/z², so an error δL shifts them at all z by ΔC ~ ½∫(δL/z²) d ln z. The matter contribution must therefore be given by a function analytic at zero; interpolating a table can produce false branches.

**The constant at tr h²·(field kinetic term) is removed** [derived].

- The addition ½b·tr h²·φKφ is a field normalization that depends on h. The replacement φ → (1 − ½b·tr h²)φ turns b into zero at every k, just as Z is turned into 1. Then b has no equation of its own, and there is no need to divide B by the small η_ϕ + η_h.
- The replacement leaves a term with the regulator, of the same kind as −η·R in the rate: ½B·tr h²·Tr[G·R] is added to F, where B is the rate of b from loops with Ẏ. Its contribution to L(0), with I_b and I_f of section 0, is

      scalar: +2B_ϕ·I_b,      Weyl: −8B_ψ·I_f

- In the exchange at h̄ = 0 the replacement adds nothing: its derivative with respect to h is proportional to h̄. Therefore the constant f(0) of the hh vertices also drops out of the η of the fields. It drops out of y′/y if B_y = B_ψ + B_ϕ/2.
- For the vector the replacement is valid for a free field; with a charge it would change the coupling.
- The subtraction of the constant is closed with the rate Ṙ + L_matter, as for the lines in graviton loops, not with Ẏ [derived].

**What must not be counted twice** [derived].

- **The momentum dependence of the hh vertex is present both in f(z) and in the form factors ζ(q²)** [derived; computed for ϕ, q = 1.25; 2.1; 8: diagrams −0.014; −0.061; −0.087, form factors −0.030; −0.056; −0.128]. Together with f(z) and the one-h vertex the form factors are not used.
- A two-graviton vertex closed by a field loop is a matter loop on the graviton line and is already in Ẏ; without a closed loop it is the two-graviton exchange. The four-field couplings must therefore not be added to Ẏ as a whole.
- The tadpoles of the couplings of order R are already part of f(z) of the hh vertices. Only the exchange through the one-h vertex remains separate.

## 14. Values of y′/y on the shipped solutions

**All numbers here are approximate and the sign of y′/y is not established.** They were printed by the current code on `rs/inner/data/own80.txt`:

```bash
cd rs/joint && cargo run --release --bin joint -- ../inner/data/own80.txt --threads 4
```

The first row is y′/y itself; the other rows are **shifts** of y′/y relative to it, each correction taken separately; the last row is y′/y with all of them.

| D(0) | 1 | 1.25 | 1.5 | 1.8 | 2.1 |
|---|---|---|---|---|---|
| η_h of the solution | −0.287 | −0.231 | −0.199 | −0.177 | −0.163 |
| **y′/y without corrections** | +0.0101 | +0.0084 | +0.0071 | +0.0059 | +0.0051 |
| shift: hh vertices, constant subtracted | −0.0118 | −0.0100 | −0.0082 | −0.0069 | −0.0062 |
| shift: two-graviton exchange | −0.0011 | −0.0009 | −0.0008 | −0.0007 | −0.0006 |
| shift: exchange with the one-h vertex, in full | +0.0014 | +0.0041 | +0.0043 | +0.0040 | +0.0037 |
| **y′/y with all corrections, one-h vertex in full** | −0.0012 | +0.0017 | +0.0024 | +0.0024 | +0.0020 |
| uncertainty from the constant y − ψ − ½ϕ | 0.008 | 0.003 | 0.001 | 0.0002 | 0.0003 |

The last row is the "measure of inaccuracy" printed by the program; it is not the whole error.

**What the first row is made of.** `cd rs/inner && cargo run --release --example share -- data/own80.txt` splits it by mode and by the momentum of the graviton line, and repeats it with the rate Ṙ of the regulator alone:

| D(0) | 1 | 1.25 | 1.5 | 1.8 | 2.1 |
|---|---|---|---|---|---|
| spin 2, \|q\| < k | +0.0152 | +0.0122 | +0.0102 | +0.0085 | +0.0074 |
| spin 2, \|q\| > k | +0.0004 | +0.0002 | +0.0002 | +0.0001 | +0.0001 |
| scalar, \|q\| < k | −0.0313 | −0.0275 | −0.0250 | −0.0230 | −0.0216 |
| scalar, \|q\| > k | +0.0258 | +0.0235 | +0.0217 | +0.0202 | +0.0192 |
| **sum = y′/y without corrections** | +0.0101 | +0.0084 | +0.0071 | +0.0059 | +0.0051 |
| the same with the rate Ṙ instead of Ẏ | −0.0790 | −0.0605 | −0.0499 | −0.0430 | −0.0389 |

- y′/y is the remainder of a cancellation inside the scalar mode: each of its two parts is 2.5–4 times larger than the answer. An error of 10 % in the scalar line below k changes y′/y by 0.002–0.003.
- **The sign depends on the choice of the rate.** With Ṙ, which the flow equation has at fixed vertices, y′/y is negative on all nine solutions. The choice of Ẏ rests on the argument of section 13 and on the agreement of η_h from different vertices, not on a derivation.

More complete closures change the answer by amounts comparable with y′/y itself:

- corrected vertices inside the loops: `cargo run --release --bin woven -- ../inner/data/own80.txt --exact` in `rs/joint` (about a minute per solution). The last pass gives ≈ −0.005 at D(0) = 1 and ≈ +0.0015 at 1.25, and depends on the transition rule by ≈ 0.001–0.003;
- two-h vertices computed directly, and shifted h³ and h⁴ vertices: program `rs/ray`, option `--shifts data/shifts.txt`. Results and open items are in [next_steps.md](next_steps.md).

The background equations on the same solutions are printed by `cargo run --release --bin bgeq -- ../inner/data/own80.txt` in `rs/psicurv`; a complete fixed point requires both sums in its last column to vanish.
