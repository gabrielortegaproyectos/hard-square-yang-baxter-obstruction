# Condiciones necesarias de Maillard–Garel para el patrón de siete pesos

Issue #8. Protocolo: [`config/simulations/necessary-conditions.yaml`](../../config/simulations/necessary-conditions.yaml).
Código: [`src/project/necessary_conditions.py`](../../src/project/necessary_conditions.py) (`uv run python -m project.necessary_conditions`).
Pruebas: [`tests/test_necessary_conditions.py`](../../tests/test_necessary_conditions.py).

No está en el archivo auxiliar de arXiv; `verify_certificates.py` no cambia.

## Pregunta

¿Qué parte de la obstrucción binaria del paper (ninguna familia analítica de soluciones de
Yang–Baxter de caras pasa por hard squares puro, en el patrón de siete pesos) ya se
obtenía con el método de condiciones necesarias de Maillard y Garel (J. Phys. A 17 (1984)
1251 y 1257, «I» y «II») y con los invariantes de conmutación de Jaekel y Maillard
(J. Phys. A 16 (1983) 3105)?

## El método y lo que se toma de las fuentes

Si T_N(W) y T_N(W') conmutan para N pequeño, las entradas del conmutador dan ecuaciones
algebraicas de la forma φ(W) = φ(W'): los invariantes de conmutación. Maillard y Garel II,
Sección 2, agregan la relación de inversión: si W, W' y un tercer peso cumplen la relación
estrella-triángulo y W' tiene inversa I W', entonces también [T_N(W), T_N(I W')] = 0 (su
ecuación (2)) y, por lo tanto, φ(W') = φ(I W') (su ecuación (3)). La inversión es la del
**compañero** W', no la de W. Ese lema se **cita y no se prueba** aquí: entra solo como
hipótesis.

En la Sección 4.1(b), sobre casos degenerados con pesos nulos, Maillard y Garel II
mencionan que para hard hexagons el método da tres invariantes, de N = 2, 3 y 4, que no
son independientes, y que la estabilidad bajo inversión da φ2 = φ3 − φ1. La Sección 6 resume
la clasificación en los casos no degenerados.

Jaekel y Maillard (1983) no se leyó: no hay copia disponible. Las formas Δ_1 y Δ_2 de abajo
se comprueban aquí como invariantes de conmutación; su coincidencia con las del artículo
de 1983 queda pendiente de lectura.

## Convenciones

Las de `src/project/inversion_group.py` y `src/project/commuting.py`. La cara (a b ; c d)
tiene fila superior a b y fila inferior c d; los pesos admisibles son
w0..w6 = 0000, 0001, 0010, 0100, 0110, 1000, 1001, y
T_N(W)(x, y) = ∏_i W[y_i y_{i+1} ; x_i x_{i+1}] sobre filas periódicas de hard squares
(x abajo, y arriba). Con

    z = w1 w2 w3 w5 / w0^4,   X = w0 w6 / (w1 w5),   Y = w0 w4 / (w2 w3),
    F(z, X, Y) = z X Y (X Y − X − Y) − (X − 1)(Y − 1),

hard squares puro es X = Y = 1. I_1 invierte la matriz de W en (b, c) con (a, d) = (0, 0) y
las entradas w1, w5, w6 (existe si Y ≠ 1); I_2 invierte la matriz en (a, d) con
(b, c) = (0, 0) y las entradas w2, w3, w4 (si X ≠ 1).

Gauges. El **gauge de esquina** (o vertical) W → W t^(a−b) u^(c−d) = W f(a,c)/f(b,d), con
f(a,c) = t^a u^c, no cambia T_N. La **conjugación** W → W v^(a−c) cambia T_N por
D^(−1) T_N D, con D = diag(v^|x|). El **gauge simétrico** de Baxter es
W_sym(s, X, Y) = (1, s, s, s, s² Y, s, s² X), con q = s², z = q². Su gauge de esquina con
t = u = 1/s es la cara racional R(q, X, Y) = (1, q, 1, q, qY, 1, qX), con la misma T_N. Se usa
ρ = w1 w2/(w3 w5), que el gauge de esquina conserva y la conjugación divide por v².

## Resultados

La corrida imprime 33 líneas `[PASS]` y tarda unos 30 segundos. Todo es exacto (sympy):
identidades de funciones racionales, bases de Gröbner sobre Q con la no anulación de los
pesos impuesta por saturación, y números algebraicos exactos en puntos racionales.

### 1. Invariantes de N = 2 y N = 3 (gauge simétrico)

Con Δ_1 = 1/q − qXY y Δ_2 = 1/q − q(X + Y), toda entrada no nula de
[T_2(W), T_2(W')] es ± q q' (Δ_1(W') − Δ_1(W)), y toda entrada no nula de [T_3(W), T_3(W')]
es ± q q' (Δ_2(W') − Δ_2(W)). Los cofactores son ±1: la conmutación de N = 2 equivale
exactamente a Δ_1(W) = Δ_1(W'), y la de N = 3 a Δ_2(W) = Δ_2(W'). T_N depende de s solo por
q = s² (N = 2..5).

### 2. La inversa literal en el gauge simétrico

Sea r una raíz de r² = 1 − Y. Entonces

    I_1(W_sym(s, X, Y)) = λ · W_sym(s', X', Y') · t^(a−b) u^(c−d),
    λ = Y/(Y − 1),  t = −r,  u = −1/r,  s' = r/(sY),
    q' = s'² = (1 − Y)/(Y² q),  X' = Y/((Y − 1)X),  Y' = Y,

y T_N(I_1 W) = λ^N T_N(W_sym(s', X', Y')) para N = 2, 3, 4. Para I_2, con r² = 1 − X:
λ = X/(X − 1), t = −1/r, u = −r, s' = r/(sX), q' = (1 − X)/(X² q), X' = X,
Y' = X/((X − 1)Y).

**Rama de la raíz.** Las dos raíces sirven. Cambiar r por −r cambia s' por −s', que es el
gauge de esquina t = u = −1, y T_N no cambia. Se fija r como símbolo con r² = 1 − Y y la
elección t = −r, u = −1/r, que tiene tu = 1.

### 3. Estabilidad bajo inversión

    Δ_1(I_1 W) − Δ_1(W) = F/(qX(Y − 1)),     Δ_2(I_1 W) − Δ_2(W) = F/(qXY(Y − 1)),
    Δ_1(I_2 W) − Δ_1(W) = F/(qY(X − 1)),     Δ_2(I_2 W) − Δ_2(W) = F/(qXY(X − 1)),

con F = F(q², X, Y). Para caras con siete pesos no nulos y la inversión definida, la
estabilidad de cualquiera de los dos invariantes bajo cualquiera de las dos inversiones
equivale a F = 0.

### 4. Los invariantes determinan F

    F(q², X, Y) = Δ_1 (Δ_1 − Δ_2) − 1.

Sobre F = 0 y con Δ_1 ≠ 0 vale entonces Δ_2 = Δ_1 − 1/Δ_1. En hard squares (X = Y = 1),
Δ_2 − Δ_1 + 1/Δ_1 = −q³/((q − 1)(q + 1)) ≠ 0 y F = −z. En z = 1 (q = ±1) se tiene
Δ_1(HS) = 0, la forma Δ_2 = Δ_1 − 1/Δ_1 no tiene sentido, y la forma polinomial da
Δ_1 (Δ_1 − Δ_2) − 1 = −1 ≠ 0.

### 5. Consecuencia para un compañero de hard squares

**Enunciado comprobado.** Sea HS una cara de hard squares de actividad z ≠ 0 y W' una cara
con las siete caras no nulas en el gauge simétrico. Si T_N(W') conmuta con T_N(HS) para
N = 2 y 3, y además T_2(HS) conmuta con T_2(I_1 W') (con Y' ≠ 1), o con T_2(I_2 W') (con
X' ≠ 1), no hay solución. Si Y' = 1 o X' = 1, ya N = 2 y 3 dan q' = q y X' = Y' = 1: W' es
hard squares.

La última hipótesis es la conclusión del lema de Maillard–Garel II (su ecuación (3)) para
el compañero; aquí se cita, no se prueba. El argumento, que las bases de Gröbner confirman:
N = 2 y 3 dan Δ_k(W') = Δ_k(HS), y por 4, F(W') = F(HS) = −z; la conmutación con I_1 W' da
Δ_1(I_1 W') = Δ_1(HS) = Δ_1(W'), y por 3, F(W') = 0. Contradicción. Basta N = 2 para el
compañero invertido.

**El lema dentro de la familia de Baxter.** En puntos racionales de F = 0 con el mismo Δ_1
(familias Δ_1 = 4/15 y Δ_1 = 12/5; cuatro pares W, W', con W' fuera de la órbita de W bajo
el grupo de inversión), T_N(W) conmuta con T_N(W'), con T_N(I_1 W'_sym) y con
T_N(I_2 W'_sym) para N = 2, 3, 4, 5, con la inversa literal de W'_sym = W_sym(√q', X', Y') en
aritmética exacta. Es la conclusión del lema en ese caso.

**La conclusión depende del representante.** En esos mismos pares, la cara racional
R(q', X', Y') tiene la misma T_N que W'_sym, y sin embargo T_2(I_1 R') no conmuta con
T_2(W). La razón es general y está comprobada: T_N(I_1(W t^(a−b) u^(c−d))) =
D T_N(I_1 W) D^(−1) con D = diag((tu)^|x|) (y la inversa para I_2), mientras que las
inversiones absorben la conjugación. El lema habla del W' que aparece en la relación
estrella-triángulo, cuyo gauge fija esa relación.

### 6. Gauge general

- **N = 2.** T_2(W) = [[w0², w3w5, w3w5], [w1w2, 0, w4w6], [w1w2, w4w6, 0]]: el vector
  (0, 1, −1) tiene autovalor −w4w6 y queda el bloque [[w0², 2w3w5], [w1w2, w4w6]].
- **N = 2 y 3 por separado.** Una conjugación común lleva W a ρ = 1, y gauges de esquina
  llevan W a R(q, X, Y) y W' a (1, a, 1, b, bY', 1, aX'). Con eso, la conmutación de N = 2
  equivale a a = b (es decir ρ(W') = ρ(W)) y Δ_1(b, X', Y') = Δ_1(q, X, Y), y la de N = 3 a
  a = b y Δ_2(b, X', Y') = Δ_2(q, X, Y). En forma invariante: ρ y Δ̂_1 = (w0² − w4w6)/(w3w5)
  coinciden; la conjugación divide Δ̂_1 por v en las dos caras. Así, 1 se extiende.
- **3 y 4** son identidades en (q, X, Y) y se extienden por la misma reducción.
- **2 y 5 no se extienden directo.** Por lo dicho en 5, la inversión no respeta el gauge de
  esquina. Una cara de hard squares en cualquier gauge se reduce a R(q, 1, 1) con
  D = diag((q/AB)^|x|), cambiando W' por un gauge de esquina suyo (comprobado para W' y para
  I_k W'). Además ρ(I_1 W) = w2w5/(w1w3) y ρ(I_2 W) = w1w3/(w2w5). Entonces N = 2 para W' y
  para I_1 W' dan ρ(W') = ρ(I_1 W') = 1, de donde w5 = ε w1 y w3 = ε w2 con ε = ±1. Esa W'
  es un gauge de esquina con tu = 1 de (1, s', s', εs', εs'²Y', εs', εs'²X'), con la misma
  T_N(W') y la misma T_N(I_k W').
  - ε = +1 es el gauge simétrico, y vale 5.
  - ε = −1 no queda excluido. Con N = 2 para I_1 W' hay soluciones para todo z, dos valores
    de X' por cada q, raíces de X'² (q² − 2)² − X'(q⁴ − 2q² + 2) − 2(q² − 1)² = 0. En q = 2 se
    comprueba una solución exacta en Q(√97): q' = 8/27 − 2√97/27, X' = 5/4 − √97/4,
    Y' = −4/9 − √97/9. Esa W' conmuta con HS en N = 2 y 3, y su I_1 en N = 2 pero no en
    N = 3. Con N = 2 y 3 para I_1 W' solo hay solución si 2z² − 5z + 4 = 0, es decir
    z = (5 ± i√7)/4, que no son reales; ahí q' = 2q³ − q, X' = (3 − 2q²)/2 e Y' = q²/4. Con I_2
    pasa lo mismo, intercambiando X' e Y'. Agregar N = 4 para W', sin inversión, no deja
    ninguna solución.
  - **Qué falta.** Decidir si un representante con ε = −1 puede ser el W' de una relación
    estrella-triángulo con hard squares, o sea, qué gauge del compañero fija esa relación.
    Aquí no se decide. La matriz diag((−1)^|x|) lleva T_N(R(q, 1, 1)) a T_N(R(−q, 1, 1)), y por
    eso la rama ε = −1 equivale a pedir Δ_k(I_1 W'_sym) = Δ_k(HS_(−q)) = −Δ_k(HS_q).

### 7. N = 4 y N = 5

En el gauge simétrico, el máximo común divisor de las entradas de [T_4(W), T_4(W')] es 1:
no hay un invariante de N = 4 de esa forma.

Sobre el conjunto V donde ya coinciden Δ_1 y Δ_2, parametrizado racionalmente por
(q, X, q', X') con X ≠ X', vale F(W) = F(W'), y q = q' es la imagen especular
W' = W(q, Y, X). Allí:

- **N = 4.** Toda entrada no nula de [T_4] es ± (q − q') · num F, con cofactores ±1. Dados
  Δ_1 y Δ_2, la conmutación de N = 4 agrega exactamente F = 0 o la imagen especular.
- **N = 5.** El máximo común divisor es num F, con cofactores sin cero común (ideal
  saturado igual a 1). Dados Δ_1 y Δ_2, la conmutación de N = 5 equivale a F = 0.

En hard squares F = −z ≠ 0. Por eso, en el gauge simétrico, la conmutación de N = 2, 3 y 5
**sola**, sin el lema de inversión, ya excluye todo compañero distinto de hard squares: si
X' ≠ 1 por V; si X' = 1 por el punto 5. Es la versión en miniatura del cálculo de la
Proposición 5.1 de la versión para J. Phys. A (`docs/simulations/commuting-small-n.md`),
que lo hace en el gauge general para N = 4..7.

### Normalización de Maillard–Garel

No se pudo enlazar sus φ1, φ2, φ3 con Δ_1 y Δ_2. Hay cuatro razones:

- las secciones leídas de II no definen los φ, que vienen del artículo I y de Jaekel–Maillard
  1983 (sin copia);
- su ejemplo (hard hexagons, Sección 4.1(b)) es un caso degenerado de un modelo de dieciséis
  pesos, con w6 = 0 en este patrón, fuera de las caras con siete pesos no nulos;
- en la versión leída del texto, la primera relación de esa frase no se lee completa;
- aquí N = 4 no da un tercer invariante: sobre V da la relación F = 0, equivalente a
  Δ_2 = Δ_1 − 1/Δ_1.

Esa última es la analogía más cercana con su «tres invariantes no independientes», pero no
es una identificación. Queda pendiente con esa razón.

## Qué cubre y qué no

**Cubre** (números de comprobación según el orden de la salida):

- gauges y su relación con las inversiones (1–3);
- invariantes de N = 2 y 3 en el gauge simétrico (4–5) y en el general (7–10);
- ausencia de invariante de N = 4 en forma de máximo común divisor (6);
- forma de las inversas en el gauge simétrico (11–13);
- estabilidad y relación con F (14–16);
- compañeros de hard squares con siete pesos no nulos en el gauge simétrico (17–19);
- la reducción del gauge general y la rama ε = −1 (20–27);
- el lema dentro de la familia de Baxter en seis puntos racionales de dos familias, y la
  dependencia del representante (28–30);
- N = 4 y 5 sobre V (31–33).

**No cubre:**

- compañeros con algún peso nulo, en particular X' = 0 o Y' = 0 (w6 o w4 nulos);
- el lema de Maillard–Garel II fuera de la familia de Baxter, ni su prueba;
- si un compañero con ε = −1 puede salir de una relación estrella-triángulo;
- lo que depende de Jaekel–Maillard 1983, p. 3109: que Δ_1 y Δ_2 sean sus invariantes;
- la normalización de los φ de Maillard–Garel;
- un cruce con otro sistema de álgebra computacional.

Los puntos racionales de F = 0 salen de una búsqueda acotada. La parametrización de V
excluye X = X'. Ese caso, dentro de V, es W = W' o el conjunto X²qq' = 1 − X, de dimensión
menor.

**No afirma novedad.** No se ha hecho una revisión de literatura sobre si estas formas o
esta consecuencia ya están publicadas para este patrón.

## Respuesta a la pregunta

Al alcance del método de 1983–84 queda la parte de la obstrucción binaria que se refiere
a compañeros de hard squares con las siete caras no nulas y con inversión, en el gauge
simétrico. Los invariantes de N = 2 y 3, junto con la estabilidad bajo inversión que da el
lema de Maillard–Garel II (citado, no probado), los excluyen a todos salvo hard squares
mismo; en el gauge general queda sin excluir la rama ε = −1, salvo que se agregue la
conmutación de N = 4. No queda a su alcance la ecuación de Yang–Baxter misma sin
hipótesis sobre el compañero, ni el alfabeto A_4.
