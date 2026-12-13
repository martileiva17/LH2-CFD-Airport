# LEIVA: P37, modelamiento CFD de la carga y descarga de un tanque de LH₂ en un aeropuerto

Proyecto individual IIQ3843. Antes de empezar, termina `../INSTALACION_IIQ3843.md` hasta que
`tutorial_check.py` diga `ALL CHECKS PASSED`.

Branch personal: `iiq3843/leiva`.

---

## 1. La pregunta (propuesta; ajústala con el profesor en la primera reunión)

En un aeropuerto, el tanque de almacenamiento de LH₂:
- **se carga** desde un camión cisterna;
- **se descarga** hacia los aviones o hacia la red de hidrantes.

En ambas operaciones cambian la presión del tanque, la estratificación térmica y las pérdidas por
evaporación (boil-off y venteo).

Pregunta sugerida: *¿Cómo dependen la presión del tanque y la masa perdida por venteo del caudal y
de la temperatura del LH₂ que entra (subenfriado, saturado o más caliente) durante la carga por
el fondo? ¿Qué pasa con la presión al descargar?*

Entregables mínimos:
- p(t);
- la masa venteada, o la presión si el tanque está cerrado;
- perfiles T(z) del líquido y del vapor;
- campos de T y U cerca de la entrada y de la interfase;
- tasa neta de evaporación o condensación.

Todo comparado entre **2–3 condiciones de operación**.

## 2. Caso base recomendado

Usa el tanque industrial del repositorio, `Kang/tank_h2/LF_30_n3_fine_H2`:
- cilindro de R 1.194 m y H 13.96 m;
- 21 mm de acero;
- 30 % lleno, así que queda espacio para cargar;
- malla con núcleo uniforme, mejor que la del caso LF 0.95 cuando la interfase sube.

```bash
cd ~/cryo-foam/OpenFOAM/non_isobaric/multiphase/cvof
python3 build_cvof_from_ee.py ../Kang/tank_h2/LF_30_n3_fine_H2 cases/P37_base --mesh-scale 0.5 --vent 0.1 --vapour pr --end 30 --write 5 --np 4
```

- **Malla:** usa `--mesh-scale 0.5` (~16k celdas) para desarrollar y 1.0 (~65k) para los
  resultados finales. Compara ambas: ese es tu estudio de malla.
- **`--vent 0.1`:** abre un venteo de 0.1 m de radio en el techo, a presión constante. Sin
  `--vent`, el tanque queda cerrado ("no-vent fill") y la presión sube. Ambos casos son
  interesantes; elige uno como principal.
- Corre primero el caso tal cual, 30 s y sin entrada. Revísalo con `../tools/tutorial_check.py`.
  Es tu referencia antes de agregar la carga.

## 3. Agregar la línea de carga o descarga (puerto en el fondo)

El tanque base no tiene entradas. El convertidor ya sabe abrir un venteo en el techo (`--vent`).
La idea es repetir lo mismo en el **fondo**. Un cambio a la vez, cada uno con una corrida corta:

1. **Abrir el puerto en la malla.** En `system/topoSetDict` del caso, el conjunto
   `botwallCellSet` es la pared del fondo:
   `box (0 -0.01 0) (1.215 0.01 0.021)`. Cambia el primer 0 por el radio del puerto, por ejemplo
   `0.05` para una línea de 0.1 m. Las celdas con r < R_p del fondo pasan a ser fluido, y las caras
   del parche `bottom` en esa zona quedan en la región `cryogen`.
2. **Cambiar el tipo del parche.** En `run_local.sh`, después de `splitMeshRegions`, copia la línea
   `sed` que el convertidor usa para el venteo y cambia `top` por `bottom`. Así el parche queda
   como `patch` y deja de ser `wall`.
3. **Condiciones de borde del puerto** en cada archivo de `0.orig/cryogen/`, con una entrada
   `bottom`:

   | campo | carga (entra líquido) | descarga (sale líquido) |
   |---|---|---|
   | U | `flowRateInletVelocity; massFlowRate constant <ṁ_cuña>; rho rho;` | `flowRateOutletVelocity; massFlowRate constant <ṁ_cuña>; rho rho;` |
   | alpha.liquid | `fixedValue; value uniform 1;` | `zeroGradient;` |
   | T | `fixedValue; value uniform <T_entrada>;` | `zeroGradient;` |
   | p_rgh | `fixedFluxPressure; value uniform <p0>;` | `fixedFluxPressure; value uniform <p0>;` |
   | p | `calculated; value uniform <p0>;` | igual |
   | k, omega | `inletOutlet` con un valor de entrada pequeño (como en el venteo) | `zeroGradient;` |
   | nut, alphat | `calculated; value uniform 0;` | igual |

   Verifica los nombres exactos de las condiciones con
   `foamSearch $FOAM_SRC "*.C" typeName | grep -i flowRate`, o pídeselos a Claude, antes de usarlos.
4. **El caudal es el de la cuña, no el del tanque.** La malla es una cuña de **0.41°**: fracción
   0.00115 del tanque completo. Si quieres 1 kg/s de carga, en el parche va
   `massFlowRate 1.15e-3`. Calcula la fracción exacta con
   `python3 -c "import sys; sys.path.insert(0,'../paper'); import foamio as f; print(f.wedge_fraction(f.geometry('cases/P37_base','cryogen')))"`.
5. **Registrar los flujos.** Agrega a `system/controlDict` un `surfaceFieldValue` sobre el parche
   `bottom` con `operation sum; fields (rhoPhi);`. Copia el bloque `ventFlux` que el convertidor
   escribe para el techo y cambia el parche.

## 4. Lo que hay que vigilar (trampas específicas de este proyecto)

- **Balance de masa con flujos abiertos.** `mass_check.py` supone un tanque cerrado. Aquí
  verifica m(t) − m(0) = ∫(ṁ_entrada − ṁ_venteo) dt. Usa el inventario
  (`postProcessing/cryogen/inventory`) y los dos `surfaceFieldValue`. El error debe ser < 0.1 %
  de la masa cargada.
- **El paso de tiempo lo fija el chorro, no la interfase.** Con una velocidad de entrada u y celdas
  de tamaño Δx cerca del puerto, dt ≈ 0.5 Δx/u. Ejemplo: 1 kg/s de LH₂ (~52 kg/m³) por una línea
  de 0.1 m da u ≈ 2.4 m/s, y con celdas de 15 mm resulta dt ≈ 3 ms. Un puerto más ancho (difusor)
  baja u y el tiempo de cálculo. Estima esto **antes** de lanzar corridas largas.
- **La interfase sube durante la carga.** El refinamiento que trae la malla queda en la altura
  inicial (4.2 m). Cuando la interfase sale de esa zona, queda en celdas de ~18–36 mm. Para el
  balance global sirve, pero no esperes resolver capas límite de la interfase.
- **Escala de tiempo.** El tanque tiene 62.5 m³. Cargar de 30 % a 90 % son ~2000 kg, unos 35 min a
  1 kg/s. Simula una **ventana representativa** (por ejemplo 2–5 min) y extrapola tasas. Una
  alternativa es un caudal mayor justificado por números adimensionales (Froude del chorro,
  Jakob del subenfriamiento).
- **Propiedades del H₂.** El caso base está a 882 kPa y 30.5 K, y su vapor es gas ideal. Ese gas
  subestima la densidad del vapor en un 41 % a 882 kPa, en un 19 % a 300 kPa y en un 12 % a
  150 kPa (comparado con CoolProp). Para un proyecto sobre presión y venteo:
  1. Cambia el vapor a **Peng–Robinson** (error < 3 % a 882 kPa y < 0.3 % a 1.5–3 bar) con
     `build_cvof_from_ee.py ... --vapour pr`. El convertidor hace tres cosas:
     - usa el cp de **gas ideal** de CoolProp (Peng–Robinson agrega la desviación; si pones el cp
       real, el calor se cuenta dos veces);
     - mantiene el transporte del caso E-E;
     - corrige `Href` para que el calor latente a (p0, T0) no cambie.

     Hacerlo a mano es delicado: v2506 solo compila Peng–Robinson con `polynomial` +
     `hPolynomial`, no con `const` + `hConst`.
  2. Si quieres operar a 1–3 bar, como un tanque de aeropuerto, regenera las propiedades del
     líquido y la curva de Antoine a esa presión. La función `props()` de
     `../verification/Aydelott_1967/build_aydelott.py` lo hace con CoolProp. Actualiza `T0` y
     `p0` en `setExprFieldsDict`.
  3. Comprueba en el log (`h_fg min/max`) que el calor latente coincide con CoolProp: 279 kJ/kg a
     882 kPa y 413 kJ/kg a 300 kPa. Si no coincide, ajusta `Href` del vapor. Haz una corrida de
     10 s después de cada cambio de propiedades.
- **Calor externo.** El caso base (LF 0.30) usa U_ext de 0.22 (lado y techo) y 2.71 (fondo) W/m²K,
  unos 10 kW hacia el acero: alto para un tanque de LH₂ bien aislado. Decide (y justifica) si lo
  mantienes o lo bajas. Las líneas
  `scalar U_ext = ...` están en `0.orig/solid/T`.

## 5. Plan sugerido

| semana | hito | chequeo |
|---|---|---|
| 1 | instalación y tutorial | `tutorial_check.py` PASS |
| 2 | caso base P37 (×0.5, ventilado, sin entrada), 30 s | tutorial_check PASS; anota el tiempo de reloj |
| 3 | puerto en el fondo + carga corta (30 s) | balance de masa < 0.1 %; el chorro se ve en U |
| 4 | propiedades (Peng–Robinson, presión de operación) | h_fg y ρ_V contra CoolProp |
| 5–6 | corridas de carga: 2–3 condiciones (T_entrada o caudal), ventana de 2–5 min | p(t), masa venteada, T(z) |
| 7 | descarga (opcional): una corrida | p(t) cerrado, o venteo inverso |
| 8 | malla ×1 en la condición principal; figuras y reporte | diferencia entre mallas < 5 % en p(t) |

Tiempo orientativo en un computador de 4 núcleos (horas de reloj ≈ horas-núcleo ÷ 4; son
estimaciones). La referencia es ~0.05 h-núcleo por s simulado sin chorro en ×0.25, es decir
~45 s de reloj por s simulado. Con ×0.5 y chorro puede llegar a 0.5–2 h-núcleo por s simulado:
~8–30 min de reloj por s simulado. Una ventana de 5 min tomaría entonces ~40–150 h (2–6 días)
de cálculo continuo. Si eso no cabe en tu computador, acorta la ventana, usa una malla más gruesa
para las corridas de carga o un puerto más ancho (difusor), y conversa con el profesor.
**Mide el tiempo en la corrida de 30 s antes de planificar.**

## 6. Lecturas sugeridas (búscalas y verifícalas; no cites sin leer)

- Pérdidas por boil-off a lo largo de la cadena del LH₂ (incluye la transferencia camión–tanque):
  G. Petitpas, LLNL, informe técnico de 2018 sobre *boil-off losses along the LH₂ pathway*.
  Verifica el título y el número exacto.
- *No-vent fill* de tanques criogénicos (programas de NASA): carga por el fondo frente a spray
  superior.
- Para el modelo:  `../OpenFOAM/non_isobaric/multiphase/cvof/README.md` y la skill
  `parfit_cryotank` (trampas 24, 35 y 36).

## 7. Bitácora
**2026-11-27** — Instalación
- OpenFOAM v2506 en WSL Ubuntu 22.04
- Hash repo: dff04d0a
- Hash solver: bd9f4a91
- Tutorial: ALL CHECKS PASSED, --np=4, info cost 2.39 core-h for 10.0 s = 0.239 core-h per simulated s (reference ~0.05)

**2026-12-06** - Comprendiendo desde donde lo deje
- Me di cuenta que habia cambiado todo por solo descarga asi que en la terminal: git restore estudiantes/LEIVA_P37.md
git status
- Luego: git --no-pager diff IIQ3843 --estudiantes/LEIVA_P37.,d
- Volvi a escribir lo que estaba originalmente para comenzar a trabajar con claude según INSTALACIÓN_IIQ3842.md

**2026-12-06** — Configuración y verificación del entorno (con Claude)
- Equipo: WSL2 Ubuntu 22.04, i5-1135G7, 4 núcleos físicos, ~8 GB RAM; `--np 4`. Creado `CLAUDE.local.md` (no se commitea).
- `~/.bashrc` cargaba OpenFOAM 14 (no soportado) antes de v2506, y v2506 dos veces: comentadas ambas líneas
  (respaldo `~/.bashrc.bak-2026-12-06`). Verificado: `WM_PROJECT_VERSION` = v2506, sin variables de OF14,
  el solver enlaza solo librerías de v2506.
- Hash del solver sin cambios (bd9f4a91): no se recompiló ni se repitió el tutorial.
- Re-chequeo del tutorial (`cases/tutorial`): 6/6 PASS; `mass_check` con deriva −5.8e-8 (tolerancia 1e-3).
  Orden de magnitud: 3.528 kg en la cuña ÷ 0.0011475 = 3075 kg, es decir ρ media 49.2 kg/m³; a mano
  0.95·51.6 + 0.05·7.0 = 49.4 kg/m³ (0.5 %).
- Costo medido: 2145 s de reloj para 10 s (2116 pasos, ~1 s/paso, dt en el tope de 4.79 ms) = 0.239 h-núcleo
  por s simulado, ~5× la referencia del curso. **Las estimaciones de tiempo de la sección 5 hay que multiplicarlas por ~5.**
- El log del tutorial muestra un segundo arranque vacío a t = 10 s (el caso se relanzó ya terminado; inofensivo).
- Sección 1 de este archivo: quité un trozo de diff pegado por error al restaurarlo.
- Pendiente: instalar CoolProp (falta `pip`: `sudo apt install python3-pip`, luego `python3 -m pip install --user CoolProp`),
  necesario para `--vapour pr`.

**2026-12-07** (0:11) - Plan de trabajo Claude
- Se le indicaron los parametros calculados para mi caso de estudio acotado: descarga con venteo cerrado, tanque cilindrico vertical de 3.508 m³, 90 % lleno, LH₂ para a 20 K y 1,2 bar, pared de Al 2219, salida inferior de 2,31 kg/s por una tubería de 4". 
- Propón un plan: caso base = mi tanque cerrado sin descarga, caso nuevo = con descarga. Elige dimensiones razonables (H/D) y dime qué tiempo simulado es factible en mi computador. Asegurate de explicame todo lo que hagas y lo que planeas hacer y porque. Trata de que el plan logre completar esto el martes hasta las 18.00.

**2026-12-07** — Caso base del tanque de 62.5 m³ y cambio de proyecto a descarga con venteo cerrado (con Claude)

> **⚠ ENTRADA CON ERROR, CORREGIDA MÁS ABAJO (se deja tal cual como evidencia).** Claude leyó el volumen
> "3.508 m³" como 3,508 m³ (notación decimal anglosajona), cuando en Chile el punto separa los miles:
> el tanque es de **3508 m³**. Todo lo que sigue sobre el "tanque nuevo", los hallazgos y el tiempo
> simulado está escalado mil veces más chico: D 1.3 m en vez de 13.1 m, 225 kg en vez de 225 t, cruce
> de p_sat en ~2 s en vez de 30–50 min. Además usó γ = 1.4 en vez de 5/3 para el vapor a 20 K.
> Lo detectó la estudiante. Ver la entrada «2026-12-07 — Corrección».

*Hecho (6–7 dic):*
- CoolProp 8.1.0 instalado y verificado: para-H₂ a 882 kPa da T_sat 30.43 K y h_fg 275 kJ/kg
  (el 279 de la sección 4 corresponde a H₂ normal).
- Construido `cvof/cases/P37_base`: tanque de 62.5 m³ desde LF_30_n3_fine_H2, ×0.5, venteo de 0.1 m,
  `--vapour pr`, 30 s, `--np 4`. Solo se corrió el pre-proceso; el solver no se lanzó por dudas con el alcance de la investigacion.
  - Malla: `checkMesh` OK, 14 981 celdas de fluido + 1 419 de acero. maxDeltaT 0.02 s (dz_min 9.08 mm).
    El venteo queda con solo 3 caras.
  - ρ_V (Peng–Robinson) 12.21 kg/m³ frente a 11.91 de CoolProp (+2.5 %); ρ_L 51.34 frente a 52.6 de para-H₂ (−2.4 %).
  - Estado inicial (`P37_base/analysis/check_initial_state.py` → `initial_state.png`): 0 celdas
    con 0<α<1 (trampa 35). Masa de líquido 962.5 kg frente a 961.0 a mano (+0.16 %). Masa de vapor 534.6
    frente a 534.9 kg. Δp hidrostático 3276.6 Pa frente a 3276.6 Pa. Salto de p_rgh en la interfase 1612 Pa
    frente a (ρ_L−ρ_V) g z_int = 1612 Pa. Todo PASS.
- **Decisión:** el proyecto pasa a ser la **descarga de un tanque cerrado (sin venteo)**. P37_base queda
  sin correr; no se borra. 

*Tanque nuevo (propuesta, pendiente de confirmación del profesor):*
- Cilindro vertical de 3.508 m³, **H/D = 2**: D = 1.307 m, H = 2.614 m (R = 0.654 m).
- 90 % lleno, interfase en z = 2.353 m.
- Para-LH₂: líquido subenfriado a 20 K; vapor saturado a 20.86 K (T_sat a 1.2 bar); ambos a 1.2 bar.
  p_sat(20 K) = 0.934 bar.
- Masas (CoolProp): 224.7 kg de líquido (ρ_L 71.17 kg/m³) y 0.55 kg de vapor (ρ_V 1.56 kg/m³).
  h_fg a 1.2 bar = 443 kJ/kg.
- Pared de Al 2219 de **6 mm**: con 1.2 bar, p R/t ≈ 13 MPa, así que el espesor lo fija la fabricación.
  Propiedades a 20 K por verificar en la base NIST de materiales criogénicos.
- Calor externo ~12 W (aislación al vacío, ≈1 %/día de boil-off), en vez de los ~10 kW del caso Kang.
  En 10 s son ~120 J: despreciables.
- Salida inferior de 4" Sch 40 (diámetro interior 102.3 mm), 2.31 kg/s: u = 3.95 m/s en la línea;
  la interfase baja 24 mm/s. Vaciar el tanque completo tomaría ~97 s.

*Hallazgos (estimaciones a mano, a verificar con el CFD):*
- Expansión del ullage sin evaporación: p cae a p_sat(20 K) = 0.934 bar en **2.1 s** (adiabática)
  o 3.1 s (isotérmica). A los 5/10/15 s llega a 0.71/0.48/0.36 bar (adiabática).
- Para sostener la presión habría que evaporar ~40 g/s (≈18 kW). La interfase solo entrega ~0.1 g/s
  por conducción (q ≈ 38 W/m² a 0.5 bar con celdas de 10 mm): 400× menos. **Un tanque cerrado no sostiene
  esta descarga:** el líquido de la salida queda sobrecalentado frente a la presión del tanque (flashing
  y cavitación en la realidad). Por eso en la práctica se descarga con presurización.
- Límite del modelo: el solver evapora solo en la interfase, sin flashing en el líquido ni niebla en el vapor.
  Es válido hasta poco después de cruzar p_sat(20 K). La T adiabática del vapor baja a 16 K a los 10 s
  y a 13.7 K a los 20 s, bajo el punto triple (13.8 K): las propiedades quedan fuera de rango, así que no
  conviene simular más de ~10–15 s.
- La curva adiabática a mano es la verificación principal de p(t).

*Tiempo simulado factible (estimación, factor ~2 de incertidumbre; se medirá en la primera corrida corta):*
- dt lo fija el Courant en la salida, dt ≈ 0.5 Δx/3.95 m/s. Costo por paso escalado desde el tutorial
  (4.07 núcleo-s por paso con 24.6k celdas). Con 4 núcleos:

  | celda | celdas | dt | reloj por s simulado | 10 s |
  |---|---|---|---|---|
  | 20 mm | ~5k | 2.5 ms | ~1.5 min | ~15 min |
  | 14 mm | ~10k | 1.8 ms | ~4 min | ~40 min |
  | 10 mm | ~19k | 1.3 ms | ~10 min | ~1 h 45 min |

- **Propuesta: 10 s simulados** en las tres mallas (estudio de malla), ~3 h de cómputo en total.

*Próximo paso:* tras la respuesta del profesor, construir el caso cerrado del tanque nuevo (propiedades con
CoolProp y ajuste de Antoine extendido hasta 0.2 bar), chequear el estado inicial y correr el caso base
cerrado 10 s a 20 mm. Después abrir la salida (1 s de prueba, balance de masa) y hacer las corridas de 10 s.
Meta: todo listo el martes 8 a las 18:00 (entrega: miércoles 9 a las 17:30).

**2026-12-07** — Corrección del volumen (3508 m³) y decisiones aprobadas (con Claude)

*Errores de la IA y cómo se detectaron (evidencia para la declaración de uso de IA):*
1. **Volumen leído mil veces más chico.** "3.508 m³" se interpretó como 3,508 m³ en vez de 3508 m³.
   Lo detectó la estudiante al revisar D, H y la masa. Se verificó que **ninguna malla quedó construida**
   con la geometría errada: solo existen `tutorial` y `P37_base`, ambos con la geometría Kang (R 1.215 m,
   H 14 m).
2. **γ = 1.4 para el vapor.** Es el valor del H₂ a temperatura ambiente. A 20 K, CoolProp da para el gas
   ideal γ = 1.667 (c_p⁰ 10 311, R 4124 J/kg/K) y para el vapor saturado real c_p/c_v = 1.894. Lo detectó
   Claude al rehacer el cálculo paso a paso.
3. **Error en un script.** `check_entorno.sh` imprimía un FAIL falso en cada chequeo que pasaba. Se
   corrigió y se probó con un FAIL real (sin OpenFOAM cargado).

*Tanque corregido* (`proyecto_P37/scripts/estimacion_3508.py`):
- 3508 m³, H/D = 2: **D 13.07 m, H 26.14 m** (r 6.536 m), sección de 134.2 m², área mojada de 1342 m².
- 90 % lleno: interfase en z = 23.53 m. **Líquido 224.7 t** (ρ_L 71.17 kg/m³); vapor 547 kg en 350.8 m³.
- Para-H₂: líquido a 20 K (subenfriado 0.86 K) y vapor saturado a 20.86 K, ambos a 1.2 bar;
  p_sat(20 K) = 0.934 bar.
- Salida de 4" a 2.31 kg/s: Q = 0.03246 m³/s; la interfase baja 0.24 mm/s; el vaciado completo tomaría 27 h.

*Hallazgos corregidos* (`proyecto_P37/figuras/presion_ullage_estimacion.png`):
- Cruce de p_sat(20 K): **29 min** (adiabático, γ = 5/3), **39 min** (isentrópico real, CoolProp) y
  **51 min** (isotérmico). A los 600 s: 1.097 / 1.120 / 1.137 bar.
- Sostener 1.2 bar requiere ~51 g/s de evaporación (~22 kW). El calor externo da 1.2–11.5 kW y la interfase
  condensa ~1 kW. **Un tanque cerrado no sostiene la descarga**; habría que presurizarlo.

*Decisiones (aprobadas tras la revisión):*
- **Pared de Al 2219 de 12 mm.** σ_θ = p·r/t con p_fondo = 1.364 bar (vacío afuera): 149 MPa con 6 mm
  y 74 MPa con 12 mm. Justificación en `proyecto_P37/modelo.md` §2.
- **Ventana de 600 s, mallas de 200 y 150 mm** (estimado con 4 núcleos: 2.3 h y 3.7 h por corrida, más
  2.3 h del caso base cerrado sin descarga).
- **Calor externo:** 0.1 %/día como base (1.2 kW, U ≈ 0.0031 W m⁻² K⁻¹) y 1 %/día como segunda
  condición (11.5 kW, U ≈ 0.031).
- **Limitaciones declaradas** (`modelo.md` §5):
  - Capa límite térmica de la pared sin resolver con celdas de 15–20 cm.
  - Salida de una celda de radio con el mismo ṁ: u = 0.26 / 0.46 m/s en vez de 3.95 m/s.
  - Refinar solo la salida es posible (u = 3.96 m/s), pero dt baja a 6.5 ms y la ventana de 600 s sube a
    8.2 h. Opción factible: una corrida corta de 60 s con la salida real (~0.8 h) para la escala de
    velocidades.

*Próximo paso:* construir el caso cerrado sin descarga del tanque de 3508 m³ (malla de 200 mm, propiedades
de para-H₂ con CoolProp y ajuste de Antoine hasta ~0.8 bar, pared de 12 mm, U de 0.1 %/día), verificar el
estado inicial y hacer una corrida corta.

**2026-12-07** (18:44–19:40) — Primera corrida de `P37_base` (venteado): falla de arranque; nuevo caso base sellado (con Claude)

> **⚠ DIAGNÓSTICO CORREGIDO MÁS ABAJO (se deja tal cual como evidencia).** La causa atribuida al venteo
> (desajuste de 1.2 kPa) existe pero no es la principal: el caso **sellado** con `--vapour pr` falla igual
> y el mismo caso con vapor gas ideal corre limpio. Ver la entrada «2026-12-07 (20:29–21:05)».

*Decisión de alcance:* el **caso base sigue siendo el tanque Kang de 62.5 m³** (LF 0.30). Primero se corre
tal cual y después se adapta a la descarga. Esto reemplaza la decisión anterior de dejar `P37_base` sin correr.

*Corrida `P37_base`* (venteo de 0.1 m en el techo a p₀; `--np 4`; endTime 30 s):
- Antes de lanzarla, `writeInterval` se cambió de 5 a 1 s (solo salida) y luego se forzó una escritura a 0.02 s
  para el diagnóstico. Al final se devolvió `system/controlDict` a lo que dejó el conversor (5 s, `endTime`).
- Estimado antes de correr: ~17 min (16.4k celdas × 1.65e-4 núcleo-s por celda y paso, dt en el tope de 0.02 s).
- **Resultado: se cayó sola** en t = 0.050 s, tras 1568 pasos y 1286 s de reloj (0.82 s/paso), con `FOAM FATAL ERROR`
  en la ecuación de estado Peng–Robinson ("Maximum number of iterations exceeded", p = 1.22 MPa).
- Síntomas (log y campos a t = 0.02 s, `proyecto_P37/figuras/campos_P37_base.png`):
  - dt limitado por Courant, de 2.6e-5 s en vez de 0.02 s: los 30 s habrían tomado ~9 días;
  - p subió de 882 a 986 kPa en todo el tanque en 20 ms, y el vapor se calentó 1.8 K (hasta 32.3 K);
  - chorro de vapor de ~120 m/s por el venteo;
  - p_rgh con 10 iteraciones por paso (OK), sin otro error antes del fatal.
- **Causa (verificada en `build_cvof_from_ee.py`, líneas 318–345):**
  - El estado inicial fija p₀ = 882 000 Pa en la interfase (z = 4.2 m), con lo que el techo queda en 880 838 Pa.
  - La condición `prghPressure` del venteo impone en cambio p₀ = 882 000 Pa, es decir 1.2 kPa más que el
    interior. Esa diferencia empuja gas hacia adentro, a ~14 m/s = √(2Δp/ρ_V).
  - dt crecía un 20 % por paso, y en t = 8.6 ms el Courant llegó a 1.46. Siguió un pulso de presión (el trabajo
    de presión llegó a 21 MW en la cuña), la sobrepresión y, finalmente, el fallo.
  - Afecta a todo caso que el conversor arme con `--vent`. **Se informa al profesor**; no se parchó la condición
    de borde.
- Log y campos de 0 y 0.019987 s conservados en `cases/P37_base` como evidencia.

*Nuevo caso base `cases/P37_base_sellado`:*
- `build_cvof_from_ee.py ../Kang/tank_h2/LF_30_n3_fine_H2 cases/P37_base_sellado --mesh-scale 0.5 --vapour pr --np 4 --end 30 --write 1`
- Es idéntico a `P37_base` salvo dos cosas: no tiene venteo (el techo es acero completo, sin parche `top` ni
  funciones `ventFlux`/`ventEnthalpy`) y escribe cada 1 s.
- Hash del solver: bd9f4a91 (sin cambios).
- Pre-proceso hecho a mano, con los mismos pasos de `run_local.sh`, más `checkMesh`: Mesh OK, 14 972 celdas
  de fluido + 1 428 de acero (9 celdas del antiguo venteo pasan a ser pared).
- Estado inicial (`P37_base_sellado/analysis/check_initial_state.py`, copia en
  `proyecto_P37/scripts/check_initial_state_sellado.py`): **ALL INITIAL-STATE CHECKS PASSED**
  - 0 celdas con 0<α<1;
  - volumen 62.515 m³ (0.00 %);
  - líquido 962.48 frente a 960.96 kg (+0.16 %);
  - vapor 534.56 frente a 534.92 kg (−0.07 %);
  - Δp hidrostático 3274 frente a 3274 Pa;
  - LF 0.2999; T uniforme 30.537 K.
- **El solver no se ha lanzado.** Propuesta: 30 s, `--np 4`, ~17 min estimados (rango de 15 a 35); a los 3–5 min
  revisar dt, iteraciones de p_rgh y |u|.

*Otros:* figura de diagnóstico `proyecto_P37/figuras/campos_P37_base.{py,png}`. ParaView 5.10: para ver estos
casos hay que elegir *Decomposed Case* y las regiones `/cryogen/internalMesh` y `/solid/internalMesh`.

*Próximo paso:* correr `P37_base_sellado` 30 s y verificarlo (masa, dt, |u|); enviar al profesor el aviso del
venteo; luego empezar a adaptar el caso a la descarga.

**2026-12-07** (20:29–21:05) — `P37_base_sellado` también falla: la causa es el vapor Peng–Robinson (con Claude)

*Corrida 1: `cases/P37_base_sellado`* (`--vapour pr`, sellado, `--np 4`, endTime 30 s; estimado previo ~17 min):
- Mismo arranque que el caso venteado:
  - trabajo de presión de 8.5 kW en el primer paso (en la cuña), que crece hasta ~390 kW (el tutorial da 7.5 W);
  - el vapor se comprime ~10 %/s y la T del fluido llega a 33.2 K a los 0.135 s;
  - dt limitado por Courant (~5e-4 s), lo que daría ~14 h para 30 s.
- La estudiante decidió detenerla para diagnosticar. Se pidió `writeNow`, pero antes **se cayó sola** en
  t = 0.284 s (732 pasos, 549 s de reloj), con el mismo `FOAM FATAL ERROR` de la inversión T(h) de
  Peng–Robinson (T local entre 19.5 y 39.8 K, p local 173 kPa). `controlDict` vuelto a `endTime`.

*Corrida 2 (diagnóstico, un solo cambio): `cases/P37_base_sellado_gi`*
- Mismo comando **sin `--vapour pr`** (vapor gas ideal, como el tutorial), con `--end 1 --write 0.5`.
- `diff` contra `P37_base_sellado`: solo cambian `thermophysicalProperties.gas`, la ρ_V usada en p_rgh
  (7.0028 en vez de 12.2133 kg/m³) y endTime/escritura.
- `--np 4`, 1 s simulado, 86 pasos, **611 s de reloj** (0.68 h-núcleo).
- **Resultado: limpio.**
  - Sin `FOAM FATAL`; dt en el tope de 0.02 s desde t ≈ 0.1 s; Courant 3e-9.
  - Trabajo de presión de 1.2 kW solo en el primer paso y < 1 W después.
  - T del fluido entre 30.5371 y 30.5375 K; |u|max 5e-9 m/s.
  - `mass_check`: deriva de 2.3e-11, **PASS** (tol 1e-3).
  - p del vapor constante en 881 663 Pa.
  - Calor exterior → acero de 9922 W (costado 6292, fondo 3358, techo 273), coherente con los ≈10 kW esperados.
    Acero → fluido 0.1 W: en 1 s el calor todavía no atraviesa la pared.
  - Script y figura: `proyecto_P37/figuras/resultados_P37_base_sellado.py`, `resultados_P37_base_sellado_gi.png`.
- **Costo:** 72 % de las resoluciones de p_rgh llegan a 200 iteraciones, porque el piso de redondeo (~2.5e-11)
  está sobre la tolerancia de 1e-11 a 8.8 bar. Es la trampa 24 y no se toca. Resultado: ~7–9 s de reloj por paso,
  es decir **30 s ≈ 3–4 h** en este computador, no los 17 min estimados (que suponían el costo por paso del tutorial).

*Conclusión:*
- La falla de arranque la produce el **vapor Peng–Robinson** (`--vapour pr`) en este caso, con o sin venteo.
- El desajuste de 1.2 kPa del venteo es real, pero secundario.
- Gas ideal no es una solución física para Kang a 8.8 bar: subestima ρ_V un 41 % (7.00 frente a 11.91 kg/m³ de CoolProp).
- Hipótesis, sin verificar: el término de trabajo de presión de `TEqn.H` usa Dp/Dt con coeficiente 1, que es
  exacto para gas ideal; para un gas real debería ser βT, que cerca del punto crítico es distinto de 1.
- **Se escala al profesor** con estos números.

*Próximo paso:* correo a Felipe (Peng–Robinson + venteo). Decidir con él qué modelo de vapor usar. Para el
tanque de 3508 m³ a 1.2 bar y 20 K, el gas ideal se aleja ~11 % de CoolProp (1.40 frente a 1.56 kg/m³), mucho
menos que en Kang. Solo después, adaptar el caso a la descarga.

**2026-12-07** (21:10–21:30) — Revisión de los casos Kang y nuevo caso base LF 0.95 (con Claude)

*Decisión de la estudiante:* **no se consulta al profesor.** Se descartan el correo y los "se escala al
profesor" de las entradas anteriores.

*Revisión de este archivo:*
- La §2 da el comando con `--vent 0.1 --vapour pr`.
- Pero la §4 describe el caso base con vapor de **gas ideal**, y la §5 deja Peng–Robinson para la semana 4,
  como cambio posterior.
- Es decir, el caso "tal cual" del plan es con gas ideal. Lo que falló (`P37_base`, `P37_base_sellado`) fue
  agregar `--vapour pr` desde el inicio.

*Revisión de `Kang/tank_h2`:*
- Todos los casos son el mismo tanque: 62.5 m³, acero de 21 mm, 882 kPa, 30.537 K.
- Todos tienen vapor `perfectGas`.
- Llenados: LF 0.30, 0.50 y 0.80 (mallas 82×800); LF 0.80 (35×400); LF 0.95 (462×850, el del tutorial).
- `LF_95_n3_H2_MULES` y `_VoF` son pruebas de otros modelos; `grid_independence` es otro tanque (12 L).

*Decisión:* caso base = **LF 0.95 sellado con gas ideal**. Es el más parecido al tanque real (90 % lleno),
para la descarga solo hay que agregar el caudal de salida, y es el caso del tutorial, que ya corrió limpio.

*Construcción de `cases/P37_base_LF95`:*
- `build_cvof_from_ee.py ../Kang/tank_h2/LF_95_n3_H2 cases/P37_base_LF95 --mesh-scale 0.25 --np 4 --end 30 --write 1`
- `diff` contra `cases/tutorial`: solo cambia `endTime` (30 en vez de 10 s).
- Pre-proceso con los pasos de `run_local.sh` + `checkMesh`: Mesh OK, 23 504 celdas de fluido + 1 088 de acero.
- Estado inicial (`proyecto_P37/scripts/check_initial_state_LF95.py`, figura `figuras/estado_inicial_P37_base_LF95.png`):
  **ALL PASS**
  - 0 celdas con 0<α<1;
  - volumen 62.515 m³;
  - líquido 3053.6 frente a 3053.5 kg;
  - vapor 21.29 frente a 21.30 kg;
  - Δp hidrostático 6731.6 frente a 6731.6 Pa;
  - LF 0.9514; interfase a 13.3 m.
- Solver **no lanzado todavía**. Estimado de 30 s: ~1.8 h con `--np 4` (tutorial: 2145 s de reloj para 10 s
  con el mismo caso, ×3).

*Informe actualizado:* `proyecto_P37/informe_caso_base_2026-12-07.md` §7 (caso LF95) y §8 (próximos pasos,
sin consulta al profesor).

*Próximo paso:* correr `P37_base_LF95` 30 s y verificarlo; después agregar la descarga por el fondo (§3).

**2026-12-07** (22:00–23:10) — Paso 1 de la adaptación: geometría del tanque de 3508 m³ (`P37_base_corregido`) (con Claude)

*Tarea (indicación de la estudiante):*
- Saltarse la corrida completa de `P37_base_LF95`, pero conservar sus verificaciones.
- Verificar y correr el tanque LF95 con las dimensiones del proyecto, como caso de comparación **sin descarga**,
  en `cvof/cases/P37_base_corregido`.
- Hacer un informe que diga qué datos se cambiaron, por cuáles y por qué, para poder volver fácilmente al caso
  normal.
- Explicar cómo visualizarlo y cómo guardar las figuras para compararlas después con la descarga y con las
  condiciones del líquido.
- **No modificar todavía el líquido**: un paso a la vez.

*Lo que se hizo:*
- `proyecto_P37/casos/geometria_3508.py` crea `casos/EE_tanque3508` a partir de Kang `LF_95_n3_H2` (el original
  no se toca) y reescribe solo `blockMeshDict`, `topoSetDict` y `cryogen/setFieldsDict`.
  - Tanque: V = 3508 m³, H/D = 2, R = 6.5356 m, H = 26.1423 m, pared de 12 mm, LF 0.90 (interfase a 23.540 m).
  - Malla de 45 × 178 = 8010 celdas: núcleo de ~200 mm, 10 mm junto a la pared y al piso, banda de 15 × 20 mm
    en la interfase, pared de 2 × 6 mm.
- `build_cvof_from_ee.py .../casos/EE_tanque3508 cases/P37_base_corregido --mesh-scale 1 --np 4 --end 30 --write 1`
  - El conversor recalculó solo `maxDeltaT` = 18.55 ms (dz_min de 6 mm), las sondas y el umbral de la interfase.
  - `diff` contra `cases/tutorial`: numérica, propiedades y `0.orig` **idénticas**. El fluido, la pared y el
    U_ext siguen siendo los de Kang.
- `checkMesh`: OK, con 7 482 celdas de fluido + 528 de acero.
- Estado inicial (`scripts/check_initial_state_corregido.py`): **ALL PASS**
  - 0 celdas con 0<α<1;
  - volumen 3508.0 m³;
  - líquido 162 170 frente a 162 100 kg (+0.04 %);
  - vapor 2 447 frente a 2 457 kg (−0.38 %);
  - Δp hidrostático 12 020 frente a 12 021 Pa;
  - LF 0.9004.

*Corrida `P37_base_corregido`:* `--np 4`, 30 s simulados, **455 s de reloj** (1653 pasos, 0.28 s/paso, 0.51 h-núcleo).
- Sin `FOAM FATAL`. dt en el tope de 18.55 ms desde t = 0.106 s; Courant máximo de 0.006.
- p_rgh: máximo de 21 iteraciones (típico 0–1).
- `mass_check`: deriva de 2.0e-7, **PASS**. |u|máx de 4 mm/s (capa límite de la pared).
- p del vapor: 881 908 → 881 911 Pa (+3 Pa).
- Calor exterior → acero: 180.2 kW, frente a 180.5 kW a mano (U·A·ΔT). Acero → fluido: 0 → 1.65 kW
  (transitorio de la pared, τ = δ²/α ≈ 35 s).
- Balance del acero: 5.2995 frente a 5.2994 MJ (0.00 %).
- Balance del fluido (Δ∫ρh frente a ∫Q + ∫trabajo de presión): 24.0 frente a 22.8 kJ (5 %, sobre el 0.02 % de
  la energía que entra; revisar en una corrida más larga).
- Resultados guardados con `figuras/guardar_resultados.py` en `proyecto_P37/resultados/P37_base_corregido/`
  (CSV de series y perfiles T(z), resumen, figuras). `figuras/comparar_casos.py` superpone casos.

*Observaciones:*
- Con los U_ext de Kang y un área 18× mayor, entran 180 kW, contra 10 kW en Kang. Se corrige en el paso de U_ext.
- En 30 s solo se ve el transitorio de la pared. Una ventana de 600 s costaría ~2.5 h (15 s de reloj por s simulado).
- El costo por paso es ~30× menor que en `P37_base_sellado_gi`: aquí p_rgh converge en 0–1 iteraciones,
  en vez de llegar a 200.

*Informe:* `proyecto_P37/informe_P37_base_corregido.md`, con la tabla de cambios archivo por archivo, cómo volver
al caso Kang, la verificación, la corrida, cómo verlo y cómo guardar y comparar figuras.

*Próximo paso:* pared de Al 2219 (paso 2). Después, para-H₂ a 1.2 bar y 20 K, U_ext de 0.1 %/día y la salida de 4".

**2026-12-07/08** (23:30–11:45) — Caso 1 de comparación: descarga de 2.312 kg/s con venteo cerrado, para-H₂ a 1.2 bar (con Claude)

*Tarea (de la estudiante):*
- Armar el caso 1 con la salida de 4" y las propiedades de H₂ del punto 4.
- Comprobar en el log h_fg, la presión de operación y T_sat.
- Detallar las condiciones de borde y los flujos, y verificar las trampas del §4.
- Explicar cómo verlo en preview.
- Analizar p(t), T(z) del líquido y del vapor, los campos de T y U en el fondo y en la interfase, y la tasa de
  evaporación o condensación, paso a paso.
- Que sea representativo y extrapolable, con 2.312 kg/s (3.95 m/s en 4") y 2 805.49 m³ en 24 h, entre 90 % y 10 %.
- El caso sin descarga sirve de comparación.

*Decisiones de la estudiante:*
- Un par con para-H₂ (sin descarga / con descarga).
- Las dos corridas: 600 s con el puerto del tamaño de la celda, y 30 s con el 4" real.
- U_ext de 0.1 %/día, es decir 1.2 kW.

*Qué se hizo (scripts en `proyecto_P37/casos/`; detalle en `proyecto_P37/informe_caso1.md`):*
- `geometria_3508.py --n-pared 1`: pared de 1 × 12 mm, para un dt de ~19 ms en la salida. `--r-puerto 0.05113`
  agrega una columna de 51 mm en el eje (malla de 4").
- `propiedades_pH2.py` (CoolProp, para-H₂ a 1.2 bar):
  - ρ_L(T) = 94.6406 − 1.17378·T;
  - c_p, μ y k del líquido y del vapor;
  - Antoine ajustado entre 0.7 y 1.6 bar (0.3 mK);
  - p₀ = 1.2 bar;
  - U_ext = 0.003079 W/m²/K en los tres bordes.
- `build_cvof_from_ee.py --vapour pr`: Peng–Robinson; ρ_V −0.14 % frente a CoolProp.
- h_fg en el log: sin ajuste daba 454 325 J/kg (+2.5 %). Se ajustó `Href` del vapor en −11 159 J/kg (punto 4.3), y
  queda en **443 166–443 191 J/kg**, contra 443 166 de CoolProp. T_sat en el log: 20.854 K en el techo, 21.318 K en
  el fondo ✅.
- `estado_inicial_subenfriado.py`: líquido a 20 K, vapor a T_sat; p_rgh con ρ_L(20 K). `check_initial_state`:
  **ALL PASS**.
- `agregar_salida.py` (§3, pasos 1–5):
  - caja de `botwallCellSet` con r_p;
  - `bottom` pasa de wall a patch (sed en `run_local.sh`);
  - condiciones de borde: U `flowRateOutletVelocity` 2.6530e-3 kg/s (cuña de 0.0011475), p_rgh
    `fixedFluxPressure`, el resto `zeroGradient` o `calculated`;
  - función `outletFlux`.

*Corridas (`--np 4`, en cola durante la noche):*
- `P37_c1_sin_descarga`: 600 s en **1 h 59 min**, dt de 20 ms. Sin errores; p_rgh con máximo 16 iteraciones;
  `mass_check` −1.35e-6 **PASS**.
- `P37_c1_descarga` (puerto de r = 198 mm): 600 s en **2 h 48 min**, dt de 18.9 ms (Courant 0.5 en la salida).
  Sin errores; p_rgh con máximo 53 iteraciones. Masa: salieron 1 385.9 kg, con un error del balance de 8.0e-5
  **PASS**.
- `P37_c1_descarga_4in`: **falló a los 47 s de reloj** (SIGFPE en el paso 5).
  - Causa: **error de `agregar_salida.py`**. La celda de la salida (z de 0 a 12 mm) quedaba fuera de la caja de
    líquido de `setFieldsDict`, que empieza en z = 0.012, y partía como vapor.
  - Diagnóstico: `checkMesh` OK, `diff` contra el caso que sí corrió y la copia de 5 pasos `P37_c1_4in_diag`.
  - Corrección: borde inferior de la caja 0.012 → −1, sin tocar la interfase. Es el paso 1b del script. El caso
    nuevo es `P37_c1_descarga_4in_v2`.
  - El mismo defecto afectó a `P37_c1_descarga` solo en los primeros pasos (~2 g de vapor salieron por la salida).
    Esa corrida se mantiene.
  - `cola_c1.sh` registró la falla como «exit 0», porque no busca `Signal:`. Hay que corregirlo en la próxima cola.
- `P37_c1_descarga_4in_v2`: prueba de 0.5 s limpia (3.96 m/s en la salida, dt de 1.26 ms, 243 s de reloj por s
  simulado). Se lanzaron los 30 s a las 09:44, con el visto bueno de la estudiante (≈ 2 h). Terminó a las 12:36
  (2 h 52 min, porque otro proceso compartió los núcleos un rato). Sin errores, 24 171 pasos, p_rgh con máximo
  14 iteraciones. Masa: salieron 68.2 kg, con error del balance de 1.75e-4 **PASS**.
  - **La caída de presión en 30 s es la misma con el puerto de 198 mm (−453.1 Pa) y con el de 4" (−453.3 Pa)**:
    0.04 %. Valida el par de 600 s.
  - Chorro real: 4.09 m/s en la salida, 0.25 m/s a 25 cm y < 0.1 m/s a 0.5 m.
  - La continuación escribió los registros en `*_0.dat`. Se agregó `figuras/lectura_reinicio.py` para leerlos, sin
    modificar `foamio`.

*Resultados (`proyecto_P37/resultados/caso1/`, de `figuras/analisis_caso1.py`):*
- **Presión del vapor:**
  - sin descarga: −120 Pa en 600 s (−0.17 Pa/s);
  - **con descarga: −7 807 Pa (−12.4 Pa/s)**, entre el modelo isentrópico real (−8 057) y el isotérmico (−6 317);
    n_eff = 1.244.
- **Extrapolación:** p = p_sat(20 K) = 93.4 kPa a los **40 min** (entre 29 y 51 según el modelo). Para descargar las
  24 h a 1.2 bar hay que reponer **50.7 g/s de vapor (22.5 kW)**.
- **Interfase:** baja 145.1 mm (a mano 145). Queda en el borde de la banda fina, así que 600 s es el máximo para
  esta malla.
- **Vapor:** se enfría a 20.525 K, por debajo de T_sat(112 kPa) = 20.619 K. Queda sobresaturado: en la realidad
  haría niebla, y el modelo no la representa.
- **Líquido:** isotérmico a 20 K, con una capa tibia de 1–2 celdas bajo la interfase.
- **Fondo:** sumidero en el eje (0.31 m/s), quieto a 0.5 m.
- **Condensación neta:** −0.33 g/s sin descarga y −0.96 g/s con descarga.
  - El diente de sierra de 83 s es un artefacto de la malla: la interfase cruza una fila de 20 mm cada 83 s.
  - La tasa está **sub-resuelta unas 5 veces** (la solución semi-infinita da 1.58 g/s). Su efecto en dp/dt es ≤ 3 %.
- **Energía del fluido:**
  - residuo de 0.775 MJ (6.6 %) con descarga y 0.012 MJ sin ella, en ambos casos el 37 % del trabajo de presión;
  - se explica porque la ecuación de T del solver usa el término de expansión de gas ideal (Tβ = 1), y el vapor
    Peng–Robinson tiene Tβ = 1.33 (CoolProp): el valor esperado es 0.8–0.9 MJ;
  - es una limitación del modelo, y deja la caída de presión ligeramente subestimada.
- Q exterior = 1 152 W (a mano 1 153). Acero → fluido: 205 W y 293 W (la pared sigue en su transitorio).

*Próximo paso:* caso 2, una presurización que reponga ~50.7 g/s. Sensibilidad de la malla en la interfase (10 mm)
para el número de la condensación. Respaldar U_ext y el material de la pared.

**2026-12-08** — Caso 1: figuras del tanque completo (líquido y vapor) y patrón par-impar cerca de la salida (con Claude)
- Sin corridas nuevas: solo post-proceso de `P37_c1_sin_descarga`, `P37_c1_descarga` y `P37_c1_descarga_4in_v2`.
- Preguntas de la estudiante sobre la figura 4: cada columna es un caso y las filas son T (arriba) y |U| (abajo). La
  T del caso de 4" se ve negra porque a los 30 s el líquido sigue a 20.000 K (+0.014 mK en el fondo; el calor penetra
  ~4 mm). La presión del líquido baja 100 Pa más que la del vapor (−7 908 frente a −7 807 Pa), que es justo la columna
  hidrostática que se pierde al bajar el nivel 145 mm (ρ_L g Δh = 101 Pa) ✅.
- Script nuevo `figuras/tanque_completo_caso1.py` → `resultados/caso1/7_tanque_campos.png`, `8_tanque_perfiles.png`
  y `resumen_tanque.txt`. Compara sin descarga a 600 s, con descarga a 600 s y a 30 s, y 4" a 30 s. Se agregó al
  informe como §4.8.
  - El líquido no cambia su T (20.0000–20.0002 K de media). Con descarga, el vapor baja a 20.526 K.
  - Verificación: con descarga, la mediana de |U| en el líquido es 0.242 mm/s = Q/A ✅. A los 30 s, el vapor tiene un
    perfil lineal desde Q/A en la interfase hasta 0 en el techo ✅.
  - La |U| máxima del líquido (~24 mm/s) está en la capa límite de la pared lateral y es igual con y sin descarga.
- **Hallazgo:** con la descarga abierta hay un patrón par-impar en la velocidad (alterna entre columnas vecinas, de
  dr uniforme) en el primer ~1.5 m sobre el fondo. Con 4", U_z cambia de signo de una columna a otra (+2.0, −5.4,
  +0.9, −2.2 mm/s a z = 0.5 m). No aparece sin descarga y no crece en el tiempo. No afecta la presión, la masa ni la
  interfase. Queda como limitación 9 del informe. **Decisión:** no se cambia la numérica; se revisa con el profesor
  antes del caso 2.
