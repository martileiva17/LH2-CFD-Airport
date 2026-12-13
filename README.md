# Proyecto individual CDF Martina Leiva
## IIQ3843-2026
**Proyecto 37**: Modelamiento CFD de la carga y descarga de un tanque de LH2 en un aeropuerto. 

Guia explicativa sobre el contexto e implementación del modelo desarrollado para la investigación. 

Solver utilizado: `chtMultiRegionCompressibleInterFoam`

Branch estudiante: `iiq3843/leiva`

Repositorio de código base: `git@github.com:felipehuerta17/cryo-foam.git`, branch IIQ3843. 
----
Resultado principal:
![alt text](image-1.png)
----

## 1. Contexto
Chile tiene un problema de emisiones asociado al sector de energía. Según el ministerio de medio ambiente, el 2022 el sector de energía fue el mayor contribuyente de gases de efecto invernadero (GEI) tanto en emisiones totales con un 76%, como en el balance de GEI (kt CO2 eq) con un 51%. Esto debido a que en el sector de energía se contabilizan los principales causantes de la tendencia en las emisiones de GEI totales, los cuales son las emisiones de CO2 generadas por la quema de combustibles fósiles para la generación de energía eléctrica y transporte. Dentro del sector de energía se encuentra la contabilización de las emisiones asociadas al transporte nacional aéreo, el cual incluye el transporte de carga y de pasajeros por el país.  
Si nos centramos únicamente en los datos respecto al transporte de pasajeros la Junta de Aeronáutica Civil (JAC) informó que en septiembre de 2026 se logró un alza interanual de 0,2% en el mercado aéreo chileno tras más de un año de contracciones. Esto según informan, se debe al alza del tráfico domestico en particular, el cual movilizo a 1,29 millones de pasajeros en septiembre 2026. Esta alza del tráfico domestico se debe principalmente al crecimiento del flujo con relación a Santiago en donde se encuentra el aeropuerto más grande de Chile, el Aeropuerto Arturo Benitez.
### 1.1 Tecnología e impacto en la transición energética
Si bien en Chile el transporte aéreo, ya sea nacional o internacional, no es el más desarrollado y utilizado de los medios de transporte que utilizan combustibles fósiles, su importancia como medio de transporte en las emisiones GEI cae bajo el hecho de que cada desplazamiento que hacemos tiene un impacto importante en la sostenibilidad del medio ambiente. La huella ambiental de cada medio va a ser diferente, pero si comparamos la aviación con el transporte automotriz se tiene que los vuelos de corto alcance (aprox 1000-1200 km: 1 o 3 horas de vuelo -> domésticos) tiene aproximadamente una contaminación igual a 246 gramos de CO2 por pasajero y kilómetro recorrido, en cambio, un auto a diesel, que es el más contaminante de estos, emite 171 gramos de CO2 por km. Si a esto le sumamos que la aviación utiliza principalmente queroseno como combustible, el cual es un derivado del petróleo por lo que además de ser su combustión una gran fuente de GEI, es un recurso limitado y por lo tanto requiere de la existencia de una alternativa, surge entonces un importante dilema respecto a un medio que va en aumento y un desarrollo de la implementación de combustibles alternativos que no avanza con él. 
Actualmente la aviación presenta pocas alternativas para su fuente de energía.Los requerimientos en este medio de transporte complican el uso de Alternativas: el avión eléctrico sirve para trayectos muy cortos; el SAF reduce emisiones pero no las elimina; y por último el hidrógeno líquido que elimina el CO2 en vuelo, puede cargar más energia por m³ que el gas comprimido y más energía por kilo que el queroseno, pero hay que almacenarlo a -253 grados, en tanques de mayor voluemn y controlar su evaporación, por lo que el mayor conflicto se encuentra en su almacenamiento. 
### 1.2 Estado del Arte y Brecha
| Fuente | Estudio      | Cita|
|---|-----------|---|
|LH2 Airport Requirements study (NASA CR-2700) | Basado en estudios previos de Lockheed para NASA ya saben que el LH2 es un combustible atractivo. Este estudio es el primer análisis de qué haría falta en un aeropuerto real para operar aviones comerciales de largo alcance con LH2. Toma como caso el aeropuerto de San Francisco (SFO) en el año 2000, y realiza un análisis de demanda para estimar requisitos de equipos, instalaciones de carga y sistema de distribución, y asi analizar si es técnicamente factible la implementación de este combustible. |Brewer, G. D. (Ed.). (1976). LH₂ airport requirements study (NASA CR-2700). National Aeronautics and Space Administration.|
|Boil-off losses along the Lh2 pathway|El hidrógeno líquido se pierde por evaporación cada vez que se traspasa o se caliente por contacto térmico con el ambiente. El auto toma un código de MATLAB de NASA,  y lo trabaja para adaptarlo a un caso de estudio desde la planta de licuefacción, camión cisterna, estanque de la estación, y vehículo. Con el fin de analizar las pérdidas a los largo de la cadena. |Petitpas, G. (2018). Boil-off losses along the LH₂ pathway (Technical Report No. LLNL-TR-750685). Lawrence Livermore National Laboratory. https://www.osti.gov/biblio/1466121 |
|Modeling and improving liquid hydrogen transfer processes | Estudio de modelación física dinámica en 0D (MATLAB + REFPROP) que extiende el modelo existente de transferencia de LH2 (Osipov et al., NASA, modificado por Petitpas, LLNL) para simular el traspaso de LH2 entre un estanque de suministro (tanque 1) y uno receptor (tanque 2), comparando 2 método: con bomba y por diferencia de presión.|Gil-Esmendia, A., Flores, R. J., & Brouwer, J. (2025). Modeling and improving liquid hydrogen transfer processes. Applied Energy, 390, Article 125779. https://doi.org/10.1016/j.apenergy.2025.125779 |
|Thermal-fluid-structure coupling simulation of filling process of storage tanks with ultra-low temperature and high-flow-rate | Realiza un estudio CFD para el llenado por el fondo de un tanque cilíndrico con LH2. Se modela con VOF y turbulencia k-e, se presentan las ecuaciones, modelos, y la geometria usada en el tanque. Estudian a partir de la simulación la deformación termoelástica y la eficiencia de la carga.|Zhang Z., Chen T. & Chen J. Thermal-fluid-structure coupling simulation of filling process of storage tanks with ultra-low temperature and high-flow-rate. Sci Rep (2026). https:// doi.org/10.1038/s41598-026-49937-7|
|Repositorio cryo-foam | Respositorio privado de profesor adaptado para la aplicación directa de los estudiantes. Trae solver a utilizar con y caso base. Solver hecho por el profesor que combina 2 solver. Las ecuaciones y modelos que trabaja se presentan de forma explicita en Huerta F., Ponde de León M., Camilo A., Vesovic.(2026) Multiphase CFD modelling of the non-isobaric evaporation of cryogenic liquids in storage tanks under non-uniform wall heat flux. | Huerta,F.(2026).OpenFOAM case creation, pre-processing and post-processing for the evaporation of cryogens in storage tanks. GitHub. https://github.com/felipehuerta17/cryo-foam.git|
|Proyecto HyPRIME|Un proyecto británico liderado por ZeroAvia y financiado en parte por el departamento de transporte, que trabaja ULEMCo, GeoPura y el aeropuerto de Birmingham para diseñar, construir y probar una plataforma móvil de repostaje capz de dar servicio a aernaves eléctricas de hídrogeno dentro de los plazos de respuesta necesarios según la demanda comercial.|Birmingham Airport. (2023). Birmingham Airport joins HyPRIME hydrogen infrastructure project alongside ZeroAvia.https://www.birminghamairport.co.uk/latest-news/birmingham-airport-joins-hyprime-hydrogen-infrastructure-project-alongside-zeroavia/|

------
**Brecha**: Hay pocos estudios del almacenamiento fuera del avión de LH2, no se suele incluir la descarga de combustible a escala real y los tanques analizados de carga suelen ser a escala de laboratorio. Junto a esto se tiene además que para Chile en particular, no existen estudios de LH2 del dimensionamiento o compartamiento térmico para la operación nacional de aviación con LH2 como combustible. 

A partir de la presente investigación se busca entonces analizar como influye la descarga de LH2 en los fenómenos físicos de un tanque de almacenamiento de hidrogeno criogenico. Se espera identificar que parte del tanque afecta la convección forzada y como la descarga influye en la presión del tanque, para estimar posibles mejoras técnicas en un proyecto que busca la implementación de este tanque en el aeropuerto de Santiago. 
## 2. Modificación al Código 

### 2.1 Aspectos modificados

Kang LF_95_n3_H2 ──▶ Caso base corregido (P37_base_corregido) ──▶ Tanque sin descarga (P37_c1_sin_descarga) 
──▶ Tanque con descarga (P37_c1_descarga) ──▶ Tanque con salida de 4'' (P37_c1_descarga_4in_v2).

Se utilizó como punto de partida el modelo de tanque previamente existente en el repositorio de Huerta (2026) Kang LF_95_n3_H2. A este se le cambio el nivel de llenado inicial y las dimensiones del tanque, modificando en primer lugar la malla de trabajo (profundización en cambios en la malla, nivel de llenado y dimensiones se encuentra en modelo.md). Se mantuvo el material del tanque y la condición sin venteo. 
Se realizaron 4 corridas de estudio. 
1. En un inicio se estudiaron los arreglos únicamente a la geometría (P37_base_corregido). En este caso no se corrio la simulación solo se estudio la verificación de los criterios PASS para analizar si la geometría era factible. 
2. Luego para el caso inicial del estudio se incluyeron a este tanque las condiciones respaldadas de la investigación acerca de las propiedades del fluido. Esto para trabajar con un líquido realista sin considerar aún la existencia de una descarga (P37_c1_sin_descarga). 
3. Se incluyo la descarga modificando nuevamente la malla para reemplazar celdas pared por fluido. Se introdujo el caudal másico previamente calculado (detalles sobre este cálculo en modelo.md). En un inicio se no se impuso la salida por un diametro de tubería específico, sino que se corrío con la salida real en el borde la columna según la celda de 200 mm.
4. Por último, se reemplazó la salida de r = 198 mm (tamaño de una celda) por una de 4'' de una salida real por bibliografía (Zhang, Chen & Chen (2026)). Se mantuvo el caudal másico. 

**Paso 1: Kang `LF_95_n3_H2` → `P37_base_corregido` (solo geometría)**

| archivo | Kang `LF_95_n3_H2` | `P37_base_corregido` |
|---|---|---|
| `system/blockMeshDict` (tanque) | R 1.194 m, H 13.958 m, pared de 21 mm, 62.5 m³ | R 6.5356 m, H 26.1423 m (H/D = 2), pared de 12 mm, 3508 m³ (cuña de 0.41°, sin cambios) |
| `system/blockMeshDict` (malla) | 462 × 850 celdas (tutorial ×0.25: 116 × 212), banda de 0.1 mm en la interfase | **45 × 178** celdas: núcleo de ~200 mm, 10 mm junto a la pared y al piso, banda de 15 × 20 mm en la interfase, pared de 2 × 6 mm |
| `system/topoSetDict` | cajas de la pared lateral, el techo y el fondo para R = 1.194 m y 21 mm | las mismas cajas para el nuevo radio, la nueva altura y 12 mm |
| `system/cryogen/setFieldsDict` | líquido hasta z = 13.3 m (LF 0.95) | líquido hasta z = 23.540 m (**LF 0.90**) |
| `system/controlDict` (lo recalcula el conversor) | `maxDeltaT` 4.79 ms | `maxDeltaT` **18.55 ms** (dz_min de 6 mm, trampa 36); sondas en r = R/2; 30 s simulados |
| `system/cryogen/setExprFieldsDict` | umbral de la interfase en 13.300001 m | umbral en 23.540041 m (trampa 35) |
| Sin cambios | `fvSchemes`, `fvSolution` (p_rgh 1e-11 / maxIter 200, 4 correctores); H₂ normal de Kang a 882 kPa y 30.537 K (vapor de gas ideal); pared de acero 304; U_ext de 0.21 / 3.12 W/m²K; tanque sellado | igual |

**Paso 2: `P37_base_corregido` → `P37_c1_sin_descarga` (para-H₂ a 1.2 bar, sin descarga)**

| archivo | `P37_base_corregido` | `P37_c1_sin_descarga` |
|---|---|---|
| `system/blockMeshDict` | pared de 2 × 6 mm; 45 × 178 celdas | pared de 1 × 12 mm, 44 × 176 celdas (el resto de la malla es igual) |
| `system/controlDict` | `endTime` 30 s, `writeInterval` 1 s, `maxDeltaT` 18.55 ms | `endTime` **600 s**, `writeInterval` 10 s, `maxDeltaT` 20 ms (dz_min de 10 mm) |
| `constant/cryogen/thermophysicalProperties.liquid` | H₂ normal de Kang a 30.5 K: ρ_L polinomio de 4to grado (51.34 kg/m³), c_p 32 406, μ 5.84e-6, k 0.0924 | **para-H₂** (CoolProp, 1.2 bar): ρ_L = 94.6406 − 1.17378·T (71.17 kg/m³ a 20 K), c_p 9 816, μ 1.334e-5, k 0.1008; Tref 20.856 K |
| `constant/cryogen/thermophysicalProperties.gas` | **gas ideal** (`perfectGas`, `hConst`): ρ_V 7.003 kg/m³, c_p 40 200, μ 1.84e-6, Href 266 842 J/kg | **Peng–Robinson** (`PengRobinsonGas`, `hPolynomial`): ρ_V 1.558 kg/m³ (−0.14 % frente a CoolProp), c_p ideal 10 311, μ 1.02e-6, k 0.0174; Href 451 442 J/kg (ajustado −11 159 J/kg para que h_fg = 443.2 kJ/kg) |
| `constant/cryogen/phaseChangeProperties` | Antoine de Kang: A 19.67131, B −228.86545, C 7.726 | Antoine ajustado entre 0.7 y 1.6 bar: A 18.72760, B −174.97038, C 4.025 |
| `0.orig/cryogen/p`, `0.orig/cryogen/T` | 882 kPa, 30.537 K | **120 kPa**, 20.856 K (T_sat a 1.2 bar) |
| `system/cryogen/setExprFieldsDict` | isotérmico y saturado a 30.537 K | **líquido subenfriado a 20 K**, vapor a T_sat = 20.856 K; p y p_rgh con ρ_L(20 K) y ρ_V, con un solo umbral (trampa 35) |
| `system/solid/setExprFieldsDict` | pared a 30.537 K | 20 K bajo la interfase y 20.856 K sobre ella |
| `0.orig/solid/T` (U_ext) | 0.21 (costado y techo) / 3.12 (fondo) W/m²K → ~180 kW | **0.003079 W/m²K** en los tres bordes (0.1 %/día, ~1.2 kW) |
| Sin cambios | `fvSchemes`, `fvSolution`, pared de acero 304, tanque sellado sin salida | igual |

**Paso 3: `P37_c1_sin_descarga` → `P37_c1_descarga` (salida inferior de 2.312 kg/s, puerto de r = 198 mm)**

| archivo | `P37_c1_sin_descarga` | `P37_c1_descarga` |
|---|---|---|
| `system/topoSetDict` (`botwallCellSet`) | caja desde r = 0: todo el fondo es acero | caja desde **r = 0.15 m**: la primera columna de celdas (r < 198 mm) pasa de pared a fluido y abre la salida |
| `run_local.sh` | — | sed que cambia el parche `bottom` del fluido de `wall` a **`patch`** (en `constant/cryogen/polyMesh/boundary`) |
| `0.orig/cryogen/U` (`bottom`) | — (sin salida) | **`flowRateOutletVelocity`**, 2.6530e-3 kg/s = 2.312 kg/s × fracción de cuña 0.0011475 |
| `0.orig/cryogen/p_rgh` (`bottom`) | — | `fixedFluxPressure` |
| `0.orig/cryogen/` T, alpha.liquid, k, omega (`bottom`) | — | `zeroGradient` |
| `0.orig/cryogen/` p, nut, alphat (`bottom`) | — | `calculated` |
| `system/controlDict` | sin registro de la salida | función **`outletFlux`**: suma de `rhoPhi` en `bottom` (kg/s en la cuña), para el balance de masa |
| `system/cryogen/setFieldsDict` | caja de líquido desde z = 0.012 | igual. Con la salida abierta, la celda de la salida (z de 0 a 12 mm) partía como vapor: ~2 g de vapor salieron en los primeros pasos (se corrigió en el paso 4) |
| Sin cambios | malla (44 × 176), `fvSchemes`, `fvSolution`, propiedades de para-H₂, estado inicial, U_ext, `endTime` 600 s | igual |

**Paso 4: `P37_c1_descarga` → `P37_c1_descarga_4in_v2` (salida de 4" real, mismo caudal)**

| archivo | `P37_c1_descarga` | `P37_c1_descarga_4in_v2` |
|---|---|---|
| `system/blockMeshDict` (malla radial) | 44 celdas: núcleo de 28 × ~200 mm + graduado hacia la pared + pared de 12 mm | **48 celdas**: **columna del puerto de r = 51.1 mm** en el eje (4" Sch 40, diámetro interior de 102.3 mm) + transición de 8 celdas (puerto → núcleo) + núcleo de 23 celdas + graduado y pared iguales |
| `system/topoSetDict` (`botwallCellSet`) | caja desde r = 0.15 m (salida de r = 198 mm) | caja desde **r = 0.05 m**: solo la columna del puerto queda abierta |
| `system/cryogen/setFieldsDict` | caja de líquido desde z = 0.012 | caja desde **z = −1**: la celda de la salida parte como líquido (en `P37_c1_descarga_4in`, sin esta corrección, la corrida falló con SIGFPE en el paso 5) |
| `system/controlDict` | `endTime` 600 s, `writeInterval` 10 s | `endTime` **30 s**, `writeInterval` 1 s (dt de ~1.3 ms, fijado por el Courant del chorro de ~4 m/s) |
| Sin cambios | condiciones de borde (`flowRateOutletVelocity`, 2.6530e-3 kg/s), sed de `run_local.sh`, `outletFlux`, malla axial, propiedades, estado inicial, U_ext, `fvSchemes`, `fvSolution` | igual |

## 3. Implementación caso base
Inicialmente el archivo `LEIVA_P37.md`indicaba como caso base sugerido para mi investigación el tanque de `LF_30`, sin embargo debido a ajustes en el alcance de la investigación este tanque ya no era un buen punto de partida y se elegío por lo tanto un tanque similar pero con el nivel de llenado más similar a lo que sería nuestro caso de inicio sin descarga: `LF_95`. 

Como ya se menciono el caso base oficial se encuentra en: `estudiantes/proyecto_P37/resultados/P37_base_corregido`. 

Los cambios al caso base con dimensiones iniciales se presentan en secciones anteriores, y como resumen de los archivos importantes para este caso se tiene: 


| archivo | contenido |
|---|---|
| `casos/geometria_3508.py` (+ `.log`) | genera el caso de origen y la tabla de cambios |
| `casos/EE_tanque3508/` | caso de origen del tanque de 3508 m³ |
| `scripts/check_initial_state_corregido.py` | chequeo del estado inicial |
| `figuras/estado_inicial_P37_base_corregido.png` | estado inicial |
| `figuras/guardar_resultados.py`, `figuras/comparar_casos.py` | guardar y comparar resultados |
| `resultados/P37_base_corregido/` | CSV, resumen y figuras de esta corrida |

* `cases/P37_base_corregido` está en `.gitignore`: los campos quedan solo en tu computador. Lo que está en
`resultados/` sí va a git.

(Tabla resumen entregada por claude vscode como resumen de implementación del código). 
## 4. Implementación caso nuevo 
Tabla resumen de las nuevas implentaciones (entregada por claude vscode tras implentación final): 

| caso | qué es | ventana |
|---|---|---|
| `P37_c1_sin_descarga` | tanque cerrado, sin salida: la referencia | 600 s |
| `P37_c1_descarga` | el mismo caso con la salida abierta, 2.312 kg/s (puerto del tamaño de la celda, r = 198 mm) | 600 s |
| `P37_c1_descarga_4in_v2` | con la salida de 4" real (r = 51.1 mm, 3.96 m/s), en una malla con una columna de 51 mm en el eje | 30 s |

(`P37_base_corregido` (fluido de Kang) queda solo como verificación de la geometría.)

Resumen de archivos: 
- **Scripts:**
  - `casos/geometria_3508.py`, `casos/propiedades_pH2.py`, `casos/estado_inicial_subenfriado.py`,
    `casos/agregar_salida.py` (con el paso 1b nuevo), `casos/cola_c1.sh`;
  - `figuras/guardar_resultados.py`, `figuras/analisis_caso1.py`, `figuras/tanque_completo_caso1.py`.
- **Casos de origen:** `casos/EE_c1/`, `casos/EE_c1_4in/` (y sus logs `casos/*.log`).
- **Casos:** `cases/P37_c1_sin_descarga`, `cases/P37_c1_descarga`, `cases/P37_c1_descarga_4in` (falló; se conserva),
  `cases/P37_c1_descarga_4in_v2`, `cases/P37_c1_4in_diag` (diagnóstico de 5 pasos), y las pruebas
  `P37_c1_test_pr` y `P37_c1_test_desc`.
- **Resultados:** `resultados/caso1/`, `resultados/P37_c1_sin_descarga/`, `resultados/P37_c1_descarga/`,
  `resultados/P37_c1_descarga_4in_v2/`.
- `figuras/lectura_reinicio.py`: lee los registros de una corrida continuada. Al continuar desde 0.5 s, OpenFOAM
  escribió la serie completa en `*_0.dat` y dejó el `.dat` original corto; los scripts eligen la variante más
  larga sin tocar los archivos del caso.

(Tabla resumen entregada por claude vscode como resumen de implementación del código).

Cambias a implementar para la reproducción de cada caso nuevo se presentan en la sección 2.1. 
### 4.2 Reproducción de figuras
Desde `estudiantes/proyecto_P37/figuras/`, en la terminal:

**Resultados del caso**: python3 `guardar_resultados.py` <caso>

**Comparar casos**: python3 `comparar_casos.py` <caso1> <><>....

**Análisis caso1**: python3 `analisis_caso1.py` P37_c1_sin_descarga, P37_c1_descarga, P37_c1_descarga_4in_v2. 

## 5. Verificación del código
Se realizó la verificación de la trampas mencionadas en `LEIVA_P37.md`. 

1. **Balance de masa con flujos abiertos** : m(t) − m(0) = −∫ṁ_salida dt, con el inventario (`alphaRhoL + alphaRhoG`) y `outletFlux`. 
- Sin descarga: deriva 1.35×10⁻⁶ de la masa total, con descarga: salieron 1 385.9 kg (a mano 2.312 × 600 = 1 387.2, el registro empieza en t = 0.5 s), residuo m(t) − m(0) + m_salida = 0.11 kg = 8.0×10⁻⁵ de la masa que salió (tol 10⁻³).──▶ `estudiantes/resultados/caso1/1_masa.png` muestra variación de masa en el tiempo y cuantificación del residuo formado en cada caso. 

2. **El dt lo fija el chorro**: estimado dt ≈ 0.5 Δz/u en la celda de la salida. 
- Estimado 0.5 × 0.010/0.264 ≈ 19 ms, medido 18.92 ms(Courant 0.50 en la celda de la salida). Con el 4" real: estimado 1.3 ms, medido 1.26 ms*.

3. **La interfase se mueve**: baja 14.5 cm en 600 s, la banda fina de 20 mm cubre z_int ± 15 cm. 
- Medida con el volumen de líquido: baja 145.1 mm en 600 s. Al final queda justo en el borde inferior de la banda fina: 600 s es el máximo para esta malla, una ventana más larga necesita una banda más ancha.

4. **Escala de tiempo**: ventana de 600 s = 0.7 % de las 24 h de descarga → se extrapola con el modelo del ullage calibrado con el CFD.

5. **Propiedades del H₂** : ρ_V de Peng–Robinson −0.14 %, h_fg 443.17 contra 443.17 kJ/kg, Antoine 0.3 mK, T_sat en el log. 

6. **Comprobación del h_fg en el log** (punto 4.3 de LEIVA_P37): Comprueba en el log (h_fg min/max)coincide con CoolProp… Si no coincide, ajusta `Href` del vapor"*.
- El solver calcula en cada celda h_fg = h_vapor(p, T) − h_líquido(p, T), con sus propias ecuaciones de estado. (`phaseChange/interfacialFourierPhaseChange.C`) El mínimo del log corresponde al vapor a T_sat y p0, que es el valor que vale en la interfase. El máximo corresponde a celdas de líquido a 20 K y 1.36 bar, donde el vapor no existe y el valor no se usa.
- Prueba sin ajuste (`P37_c1_test_pr`): h_fg mínimo = 454 325 J/kg, frente a 443 166 de CoolProp(+2.5 %). La corrección de entalpía de Peng–Robinson del conversor (−19 435 J/kg) no coincide con la que usa OpenFOAM.
- Ajuste: `Href` del vapor pasa de 462 601.2 a 451 442.1 J/kg (−11 159 J/kg), en `constant/cryogen/thermophysicalProperties.gas` de cada caso. 
- Verificación (`P37_c1_test_desc`) y las corridas: h_fg mínimo = 443 166–443 180 J/kg, contra 443 166 de CoolProp (≤ 0.003 %).

## 6. Resultados
(figura principal al inicio)
La figura presentada en el inicio muestra el resultado principal del estudio. 
Esta es una de las figuras resultantes de `estudiantes/resultados/caso1`, que presenta lo ocurrido en el tanque completo (figura 8: `8_tanques_perfiles.png` presenta la cuatificación respecto a la altura). 

En la figura se analizan 3 variables para 4 casos distintos: 
**Primera columna**: Caso sin descarga (P37_sin_descarga), corrida de 600s.
**Segunda columna**: Caso con descarga, r = 198 mm, corrida 600s. 
**Tercera columna**: Caso con descarga, r = 198 mm, corrida 30s. 
**Cuarta columna**: Caso con descarga, 4'', corrida 30s. 

Las últimas dos son más que nada para analizar los cambios en los fenómenos físicos producto del cambio del radio de salida sin la influencia de haber dejado evolucionar más al sistema. 

**Primera fila: Temperatura (K)**
Acá el color representa directamente la temperatura según la escala a la derecha. 
La linea punteada horizontal representa la interfase. Centrandonos en las corridas de 600s, se tiene que en ambos casos se ve que el liquido aparece negro, lo que significa que permanece en aproximadamente 20K. En cambio, el vapor presenta una menor temperatura en el caso con descarga vs sin descarga. 

La diferencia de color en el vapor para el caso con y sin descarga de 600s, muestra que la salida enfría principalmente al vapor, ya que además se aprecía que el líquido mantiene prácticamente constante su temperatura. Este enfriamiento se debe a que al sacar líquido del tanque, aumenta el volumen disponible para el ullage produciendo la expansión del vapor y por lo tanto la reducción de su temperatura. 

**Segunda fila: Cambio de temperatura**
Esta fila mira el cambio de la temperatura respecto al valor inicial, no el valor absoluto. Las **zonas más blancas** es por que casi no cambio la temperatura. Si esta cerca del **rojo**, entonces se calentó, y cerca del **azul**, se enfrió. 

Los valores se presentan en una escala logarítmica simétrica con el fin de presentar más claramente los diminutos cambios existentes en el líquido (de escala en milikelvin) y simultáneamente los cambios en décimas en el vapor. 

Este esquema permite apreciar que en el líquido las únicas diferencias de temperatura se presentan en cerca de la capa límite de la pared, en la interfase, y en muy delgadas capas del fondo, ya que estos son los únicos lugares que presentan una diferencia de color a rojo vs el blanco.

El azul oscuro del vapor en la descarga de 600s significa que vario en aprox ΔT = -0.2 K, lo que demuestra que con la salida de LH2, se produce un enfriamiento concentrado en el ullage. 

**Tercera fila: Magnitud de velocidad |U|**
También se presenta en escala logarítmica, desde 10^-5 hasta 5 m/s aproximadamente. Esto para visualizar tanto movimientos lentos en el tanque como rápidos en por ejemplo el chorro de salida. 

En los tanques con descarga aparece una región en el fondo en donde se aprecía una mayor velocidad, especialmente en el caso donde la salida es de 4''. 
Este cambio de color no sube por el tanque, se encuentra localizada en una de las esquinas del fondo. 
También se presentan cambios de color cerca la pared para las corridas completas, y para el vapor con y sin descarga, aunque se presenta una intesificación en el caso con descarga.  
### 6.1 Interpretación física
**Figura 7** (`estudiantes/resultados/caso1/7_tanque_campos`)
1. La diferencia de color en el vapor para el caso con y sin descarga de 600s, muestra que la salida enfría principalmente al vapor, ya que además se aprecía que el líquido mantiene prácticamente constante su temperatura. Este enfriamiento se debe a que al sacar líquido del tanque, aumenta el volumen disponible para el ullage produciendo la expansión del vapor y por lo tanto la reducción de su temperatura. 
2. Esquemas de la fila 2, permiten apreciar que en el líquido las únicas diferencias de temperatura se presentan en cerca de la capa límite de la pared, en la interfase, y en muy delgadas capas del fondo, ya que estos son los únicos lugares que presentan una diferencia de color a rojo vs el blanco.
3. En los casos de 600s se presentan también una delgada línea de cambio de color en la pared del líquido. Esto se debe a la convección natural cerca de las paredes y coincide tanto para el caso con descarga como para el sin, siendo entonces una velocidad generada por los fenómenos de transferencia de calor por la pared y no por la salida forzada de líquido. El líquido calentado pegado a la pared asciende por flotabilidad. Otro resultado importante se presenta en el cambio en la intesidad de la velocidad (y color claro) en el vapor para estos mismos casos. Se visualiza un notorio aumento de la velocidad en el vapor en caso con descarga, lo que sugiere que al implementar la descarga el vapor aumenta considerablemente su velocidad. Esto tiene 2 fuentes: en primer lugar, el vapor al expandirse producto del nuevo espacio generado por la descarga, genera movimiento, y en segundo lugar, esta misma expansión genera una circulación producto de las diferencias de temperatura con la pared. El vapor se enfría, mientras la pared permanece relativamente más caliente, por lo tanto al aumentar esta diferencia, aumenta la fuerza de flotabilidad que impulsa la convección natural: el vapor pegado a la pared se calienta, disminuye su densidad y asciende dirigiendose al centro tras toparse con el techo, en el centro desciende por enfriamiento y vuelve a las paredes tras pasar por la interfase. 

**Figura 8** (`estudiantes/resultados/caso1/8_tanque_perfiles.png`)
Figura que cuantifica información de figura 7 respecto a z.

**Figura 5** (`estudiantes/resultados/caso1/5_campos_interfase.png`)
En las figuras de los casos de 600s se aprecía de mejor manera parte del fenómeno de recirculación que ocurre en la interfase por el cambio de velocidades del vapor. En estas las flechas blancas representan la direacción del movimiento. Se presenta intesificación de estas en el caso con descarga. 

**Figura 3** (`estudiantes/resultados/caso1/3_perfiles_T.png`)
Perfiles de temperatura muestran el enfriamiento en el vapor y el comportamiento constante para el líquido. 

**Figura 1** (`estudiantes/resultados/caso1/1_presion.png`)
Figura de la izquierda presenta las curvas para los casos con y sin descarga + curvas negras que representan modelos del ullage según lo presentado en la sección 7.1 de modelo.md. 
Resultado, muestra que con la salida abierta, la presión cae casi linealmente. Cuando se descarga líquido, el vapor ocupa más volumen y su presión baja en una recta casi isentrópica, lo que significa que se comporta como si no recibiera calor. Esto significa que el calor entregado por el exterior no influye casi nada en comparación al calor generado por el trabajo de expansión. 

Por otro lado, en el gráfico de la derecha se presenta la presión del líquido. En este se observa que disminuye prácticamente al mismo grado que el vapor. Esto debido a que la presión del líquido esta dada por la presión que ejerce el vapor sobre el y la que ejerce la columna de líquido (presión hidrostática). Cuando se abre la salida, disminuye la presión del ullage por la expansión de este, y al mismo tiempo disminuye la hidostática por la diferencia de altura de líquido que se genera. Este último efecto es bastante leve en comparación al del vapor. Por lo que, la caída de presión en el líquido se encuentra dominada por la caída en el vapor. 

**Figura 4** (`estudiantes/resultados/caso1/4_campos_fondo.png`)
Muestra variación de temperatura y velocidad en el fondo del tanque donde se presenta la descarga. 
En el caso de las figuras de |U| para los casos de descarga, se ve nuevamente la convergencia de las velocidades al punto de salida del líquido vs el caso sin descarga en donde el área más cercana a la interfase (no reflejada en la imagen) presenta mayor velocidad. 
La permanencia de temperatura del líquido en T = 20K se presenta en las 3 figuras de temperatura, confirmando nuevamente la constancia de esta variable (variaciones existentes son de un rango muy leve de milikelvin). 

## 7. Conclusiones 
- Descarga genera expansión en vapor que genera su enfriamiento y una disminución de la presión interna del tanque. 
- Existe un tiempo estimado de 40 minutos para alcanzar una condición termodinámica crítica de referencia.
- Para mantener una descarga de 2.312 kg/s durante las 24 horas requeridas, se estima inicialmente una reposición de vapor de aproximadamente 50.7 g/s. -> Presurización necesaria para mejorar estabilidad de descarga de tanque en aeropuerto de Santiago. 


### 7.1 Limitaciones
- U_ext uniforme 
- Solver utiliza un término de expansión de gas ideal aunque modele con Peng-Robinson. 
- Modelo no representa la condensación del vapor en el seno. 
- Peng-Robinson con constantes de H2 normal en de H2-para.
- Modelo extrapolado utiliza un valor constante de $n_{\text{eff}}$, aunque los resultados CFD muestran que este parámetro evoluciona durante la descarga.


### 7.2 Trabajo futuro
- Incluir el estudio de la carga inicial del tanque en base a una tasa calculada según tiempo que se cuenta para carga un avión. 
- Modelamiento 3D del tanque.
- Cambio de material del tanque por Aluminio 2219 (usado por NASA/Brewer) para analizar cambio en intercambio de calor con el exterior. 
- Implementación de la presurización: 
1. Incorporación de hidrógeno gaseoso desde una fuente externa.
2. Implementación de un circuito de retorno de vapor.


## Bibliografía de README y modelo
1. Ministerio del Medio Ambiente. (s. f.). Principales resultados. Sistema Nacional de Inventarios de Gases de Efecto Invernadero de Chile. https://snichile.mma.gob.cl/resultados-principales/
2. Junta de Aeronáutica Civil. (2026). Informe estadístico de transporte aéreo: septiembre de 2026. https://www.jac.gob.cl/wp-content/uploads/2026/10/202609-Informe.pdf
3. TresB. (2024). Del coche al avión: esto es lo que contamina cada medio de transporte. 20minutos. https://www.20minutos.es/motor/movilidad/coche-avion-esto-es-que-contamina-cada-medio-transporte-5530771/
4. Brewer, G. D. (Ed.). (1976). LH₂ airport requirements study (NASA CR-2700). National Aeronautics and Space Administration.
5. Petitpas, G. (2018). Boil-off losses along the LH₂ pathway (Technical Report No. LLNL-TR-750685). Lawrence Livermore National Laboratory. https://www.osti.gov/biblio/1466121 
6. Gil-Esmendia, A., Flores, R. J., & Brouwer, J. (2025). Modeling and improving liquid hydrogen transfer processes. Applied Energy, 390, Article 125779. https://doi.org/10.1016/j.apenergy.2025.125779 
7.  Huerta,F.(2026).OpenFOAM case creation, pre-processing and post-processing for the evaporation of cryogens in storage tanks. GitHub. https://github.com/felipehuerta17/cryo-foam.git
8. Birmingham Airport. (2023). Birmingham Airport joins HyPRIME hydrogen infrastructure project alongside ZeroAvia.https://www.birminghamairport.co.uk/latest-news/birmingham-airport-joins-hyprime-hydrogen-infrastructure-project-alongside-zeroavia/
9. Al Ghafri, S. Z. S., Swanger, A., Jusko, V., Siahvashi, A., Perez, F., Johns, M. L., & May, E. F. (2022). Modelling of liquid hydrogen boil-off. Energies, 15(3), 1149. https://doi.org/10.3390/en15031149 
10. Junta de Aeronautica Civil. (2025). Resumen mensual de estadísticas de tráfico aéreo: diciembre 2024 [Archivo de Excel: ResumenMensualEstadisticasDiciembre2024.xls]. Ministerio de Transportes y Telecomunicaciones. https://www.jac.gob.cl/estadisticas-2024/
11. Dirección General de Aeronautica civil (2026). Bitácora de vuelos [Conjunto de datos, registros de la Dirección General de Aeronáutica Civil]. Portal de Datos Abiertos del Gobierno de Chile. Recuperado de https://datos.gob.cl/dataset/operaciones-aeronaves
12. LATAM Airlines. (s.f.). Nuestra flota. Recuperado, de https://www.latamairlines.com/cl/es/sobre-latam/flota