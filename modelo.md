# Modelo físico: Descarga de un tanque cilindrico de LH2 en aeropuerto de Santiago

## 1. Sistema 
Condiciones iniciales del sistema: 
| Parámetro | Símbolo | Valor |
|---|---|---:|
| Volumen total del tanque | $V_T$ | 3508 m³ |
| Llenado inicial | — | 90 % (Gil-Esmendia (2025))|
| Nivel de llenado minimo| - | 10% (Gil-Esmendia(2025))|
| Volumen inicial del líquido | $V_{L0}$ | 3157.2 m^3 |
| Volumen inicial del vapor | $V_{g0}$ | 350.8 m^3 |
| Presión inicial | $p0$ | 120000 Pa (Verstraete (2009))|
| Temperatura inicial del líquido | $T_L$ | 20 K |
| Temperatura inicial del vapor | $T_g$ | 20.856 K |
| Caudal másico de descarga | $\dot{m}_L$ | 2.312 kg/s |
| Densidad del LH2| $\rho_L$ | 71.165 kg/m^3 |

* Pared de acero (mantiene original de modelo base en repositorio)
* Cilindro de tapas planas. 

### 1.2 Condiciones de borde
**Condiciones de borde del parche `bottom` en la región `cryogen`** (igual a columna «descarga» de LEIVA_P37)

| campo | condición | por qué |
|---|---|---|
| `U` | `flowRateOutletVelocity; massFlowRate constant 2.65302737e-03; rho rho;` | impone el caudal masico que sale, la velocidad se ajusta para dar exactamente ese caudal |
| `alpha.liquid` | `zeroGradient` | sale lo que haya en la celda (líquido) |
| `T` | `zeroGradient` | ídem: sale a la temperatura del líquido del fondo |
| `p_rgh` | `fixedFluxPressure; value $internalField;` | la presión la determina el tanque: la salida no impone presión |
| `p` | `calculated` | se calcula de p_rgh |
| `k`, `omega` | `zeroGradient` | salida |
| `nut`, `alphat` | `calculated; value uniform 0;` | los calcula el modelo de turbulencia |

Los demás bordes del fluido no cambian: `cryogen_to_solid` (acoplamiento con la pared, `noSlip`), `front`/`back`
(`wedge`) y `axis` (`empty`). En la región `solid`, el parche `bottom` que queda (el resto del fondo) mantiene su
condición de calor externo (`codedMixed`, U_ext = 0.003079).

### 1.3 Dimensionamiento del tanque (Cálculos de Demanda)
Para la investigación especifica en el aeropuerto de Santiago, se busco determinar la cantidad de combustible en masa que debiese descargar el tanque en un día para satisfacer la demanda de vuelos nacionales de este aeropuerto. 

Para esto se buscaron los últimos informes sobre el tráfico áereo en Chile proporcionados por el JAC (Junta aeronáutica civil) del 2025 (documento xlsx) y la bitácora de vuelos y operaciones de  2024 (documento csv). Como referencia para la capacidad de los aviones usualmente utilizados en vuelos domesticos en Chile se consultó la página de LATAM acerca de la flota: A319, A320 y A321.  Archivos usados: [`datos/ResumenMensualEstadisticasDiciembre2024.xls`](datos/ResumenMensualEstadisticasDiciembre2024.xls) (JAC) y [`datos/Demanda_cabotaje_SCL_2024.xlsx`](datos/Demanda_cabotaje_SCL_2024.xlsx) (demanda de cabotaje en SCL, 2024).

Esta información se le proporciono a Claude para el cruce de datos y obtención de métricas como: 

|Métrica |Valor|
|---|---|
|N°vuelos/día| 122,6 vuelos/año|
|N°pasajeros/día| 19214 pax/año|
|N°pasajeros/salida| 156,7 (pax/dia)/(vuelos/dia)|
|Factor de ocupación|80,2%|
|Vuelos/día| 44884| 

A partir de esto Claude cálculo la cantidad de combustible Jet-A1 necesario para cubrir salidas domesticas desde SCL: 

Combustible por slaida es LTO + CCD (distancia), tomado de tablas de EMEP/EEA 2019 (método EUROCONTROL).  Se interpoló a la distancia JAC de cada ruta y se aplico al modelo de cada una de las 44880 salidas observadas en la bitacora. 
LTO cubre rodaje, despegue, ascenso inicial y aproximación.
CCD cubre ascenso, crucero y descenso.

$m_{JetA1/día}$=$N°_{vuelos/dia} m_{JetA1/vuelo}$

Cada salida repone lo que quema su vuelo. 

**Resultado : 530 ton/día de Jet-A1**

Si todos los aviones consumieran como generación anterior (neo): 

**Resultado conservador: 560 ton/dia de Jet-A1** 

A partir de este último se realizó el cálculo de equivalencia a LH2: 

|Dato|valor|Fuente|
|---|---|---|
|$H_{JetA1}$| 42,8 MJ/kg|calculo anterior|
|$E_{vol}$| 34830 MJ/m^3| Claussner et.al, 2025|
|$\rho_LH2$| 71,17 kg/m^3|Verstraeste, 2009|
|$H_{LH2}$|120 MJ/kg|Claussner et. al, 2025|

*Energía necesaria en un día*: 2,396 · 10^7 MJ/dia

|42,8 MJ ──▶ 1kg Jet-A1|
|---|
|x ──▶ 560000 kg Jet-A1|

*Masa de LH2 que equivale a esa energía*: 199667 kg de LH2
|120 MJ ──▶ 1 kg de LH2|
|---|
|2,396 · 10^7 MJ ──▶ x|

$m_{LH2}$ = 199667 kg = 199,667 ton/dia

Se descarga en 24 horas: 

${\dot{m}_{LH2}}$ = 199667 kg/86400s = 2,312 kg/s 

Caudal volumetrico: 
$\dot{Q}$ =$\frac{\dot{m}}{\rho}$

$\dot{Q}$ = 0,0323 m^3/s

Salida por tubería de 4'': sch40, D = 102,3 mm 

$A = \frac{\pi D^2}{4}$

$Q = vA \quad \Rightarrow \quad v = \frac{Q}{A} = \frac{\dot{m}}{\rho A}$

$v = 3,95 m/s$
----
*Volumen de hidrogeno entregado en 24 horas* 

$V_{LH_2} = \frac{m_{LH_2}}{\rho_{LH_2}}
= \frac{199667 \ \text{kg}}{71{,}17 \ \text{kg/m}^3}
= 2805{,}49 \ \text{m}^3$

*Volumen del tanque* 

Limites: 90\%-10\%=80\% del volumen es hidrogeno

$V_{\text{tanque}} = \frac{V_{LH_2}}{0{,}8}
= \frac{2805{,}49}{0{,}8}
= 3506{,}86 \ \text{m}^3$

*Volumen inicial del liquido*

$V_0 = 0{,}9 \cdot V_{\text{tanque}}
= 0{,}9 \cdot 3506{,}86
= 3156{,}18 \ \text{m}^3$

*Volumen final del liquido*

$V_f = 0{,}1 \cdot V_{\text{tanque}}
= 0{,}1 \cdot 3506{,}86
= 350{,}686 \ \text{m}^3$


### 1.4. Calor externo - Convección natural 
U_ext -> parámetro fijado. Representa todo el sistemad de aislación y fija el calor que entra. 

**Supuesto**: 0,1%/día de tasa de BOG. 

- Se adopta U = 0,0031 W/m²K, valor dentro del rango reportado para estanques de LH2 aislados al vacío (0,0027–0,0102 W/m²K, Al Ghafri et al., 2022).

Cálculos para probar consistencia: 
-----
U_ext se calcula a partir de la tasa de BOG (`propiedades_pH2.py`, salida en `casos/propiedades_c1.log`):


**masa de líquido inicial**

 m_L = LF V ρ_L(20 K) = 0.90 · 3508 m³ · 71.165 kg/m³ =  224.7 t 

**masa evaporada por día** 

0.001 · m_L = 224.7 kg/día 

**calor que entra**  

Q_ext= 0.001 · m_L · h_fg / 86 400 s, con h_fg = 443 166 J/kg (1.2 bar) = 1 153 W 

**área exterior (cilindro + 2 tapas, radio exterior R + 12 mm)** 

A_ext = 2π R_o (H + 2 t_w) + 2π R_o² = 1 345.8 m² 

**diferencia de temperatura** 

ΔT = T_aire − T_L = 298.15 − 20 = 278.15 K 

**coeficiente global** 
U_ext = Q / (A_ext · ΔT) = 0.003079 W/m²K
 (igual en costado, fondo y techo) 

- U_ext para el estanque cilíndrico de 3.506 m³ (A ≈ 1.300 m², ΔT ≈ 280 K) esto implica una entrada de calor de ≈ 1,2 kW y un boil-off de ≈ 0,1 %/día, consistente con estanques comerciales de esta escala.

### 1.5 Propiedades de H2
`propiedades_pH2.py`
Se usa CoolProp (`ParaHydrogen`) a p0 = 1.2 bar. Archivos del caso de origen `EE_c1`:

| archivo | dato | Kang (original) | caso 1 | de dónde |
|---|---|---|---|---|
| `constant/cryogen/thermophysicalProperties.liquid` | ρ_L(T) [kg/m³] | polinomio de 4to grado (H2 normal, 8.8 bar) | 94.6406 − 1.17378T (71.165 a 20 K) | ajuste lineal de CoolProp entre 19.5 K y T_sat, error máx 0.012 kg/m^3 |
| ídem | c_p del líquido [J/kg/K] | 32 406 | 9 816 | CoolProp a 20.43 K (media entre 20 K y T_sat) |
| ídem | μ, k del líquido | 5.84e-6 Pa·s, 0.0924 W/m/K | 1.334e-5 Pa·s, 0.1008 W/m/K | ídem |
| ídem | T_ref (h_L = 0) | 30.537 K | 20.856 K (= T_sat a 1.2 bar) | — |
| `constant/cryogen/thermophysicalProperties.gas` | c_p, c_v, μ, Pr del vapor | 40 200, 7 713, 1.84e-6, 1.735 | 12 282, 6 484, 1.023e-6, 0.7226 | CoolProp, vapor saturado a 1.2 bar |
| ídem | Href = h_fg | 266 842 J/kg | 443 166 J/kg | CoolProp: h_V − h_L saturados a 1.2 bar |
| ídem | p_ref, ρ_ref, T_ref | 882 000 Pa, 7.003, 30.537 K | 120 000 Pa, 1.395, 20.856 K | — |
| `constant/cryogen/phaseProperties` | Antoine A, B, C (ln p = A + B/(T+C)) | 19.67131, −228.86545, 7.726 | 18.727601, −174.970383, 4.0250 | ajuste a CoolProp entre 0.7 y 1.6 bar (la presión baja al descargar), error máx 0.3 mK, p_sat(20 K) = 93 410 Pa (CoolProp: 93 414) |
| `0.orig/cryogen/p` | p0| 882 000 Pa | 120 000 Pa | dato del proyecto |
| `0.orig/cryogen/T.liquid`, `T.gas` | T0 (la que lee el conversor) | 30.537 K | 20.856 K (T_sat) | el conversor arranca saturado, el líquido se baja a 20 K |
| `0.orig/solid/T` | U_ext costado + techo / fondo | 0.21 / 3.12 W/m²/K | 0.003079 en los tres | - |

(Tabla formada como resumen de propiedades usadas en la simulación corrida por IA claude vscode)

**Vapor: Peng–Robinson** (`build_cvof_from_ee.py --vapour pr`, punto 4.1 de LEIVA_P37).
- ρ_V a (1.2 bar, T_sat) = 1.5581 kg/m³ ──▶ 1.5603 de CoolProp: −0.14 %. El gas ideal daría 1.395 (−10.6 %).

## 3. Descarga - Convección forzada
Caudal másico de salida es fijado según cálculo de demanda diaria. 
En un caso real esta descarga estaría dada por una bomba criogenica. 
- Cálculo se presenta en sección 1.3

## 4. Esquema 
### 4.1 Figura del Sistema 
![Esquema del tanque de LH₂](tanque_LH2.svg)
### 4.2 Energías en el sistema
![Transferencias de energía en el tanque de LH₂](tanque_LH2_flujos.svg)
### 4.3 Nomenclatura
|simbolo| significado|
|---|---|
|$m_{g}$| masa de vapor|
|$m_{L}$|masa de líquido|
|$T_{g}$|Temperatura del vapor|
|$T_{L}$|Temperatura del líquido|
|$T_{s}$|Temperatura de la interfase|
|$p_{g}$|Presión del gas|
|$p$|Presión del líquido|
|$T_{pared}$|Temperatura de la pared del tanque|
|$Q_{ext}$|Calor externo que entra por la pared del tanque|
|$\dot{m}$|Flujo de masa que se intercambia en la interfase|
|$\dot{m_{L}}$|Flujo de masa del líquido de descarga|
|$\dot{m_{g}}$|Flujo de masa de vapor que sale por venteo|
|$Q_{vs}$| Calor que se transmite del vapor a la interfase|
|$Q_{Ls}$| Calor que se transmite del líquido a la interfase|
|
---
**Otras variables**
|Variable|Significado|Condición|
|---|---|---|
|Subindice 1| el líquido (`alpha.liquid`)| $\alpha_{1}$ + $\alpha_{2} = 1$|
|Subíndice 2| el vapor| $\alpha_1 + \alpha_2 = 1$|
|
## 5. Modelamiento matematico 
El solver en OpenFOAM que resuelve los balances de energía, masa y cambio de fase del sistema fue construido por Felipe Huerta como una adaptación que combina el solver de fluido (cryogen)`compressibleInterFoam` (VOF, no isotérmico) y la ecuación del sólido (solid)`chtMultiRegionFoam` y además se añade una ecuación de cierre de cambio de fase en la interfaz. Esto construye el solver base de esta investigación `chtMultiRegionCompressibleInterFoam` que se encuentra en el repositorio Git cerrado de Huerta (adaptado para la implementación de estudiantes 2026, IIQ3843).

Este solver captura los fenómenos físico a través de una serie de ecuaciones matematicas, dentro de las cuales las principales y más identificables a simple viste (Huerta, F. (2026)): 

### 5.1 Propiedades de mezcla
Como se considera un solo campo o fluido, el modelo supone que en cada celda las dos fases mantienen la misma velocidad y temperatura. Lo anterior se aplica a través de: 

$\rho = \alpha_1 \rho_1 + \alpha_2 \rho_2$

$\rho c_p = \alpha_1 \rho_1 c_{p1} + \alpha_2 \rho_2 c_{p2}$

### 5.2 Ecuaciones de estado
Cada fase tiene su propia $\rho(\rho, T)$, definida en `constant/cryogen/thermophysicalProperties.` -> valores presentados en sección 1.5.
* Líquido(para-H2): `icoPolynomial`
* Vapor: `PengRobinsonGas`

$p_{g} = \frac{RT}{v-b} - \frac{a \cdot \alpha(T)}{v^2+2bv-b^2}$

* Entalpías: `hPolynomial`

$h_{fg} = h_{\text{vapor}}(p,T) - h_{\text{líquido}}(p,T)$
(ajuste presentado en sec.1.5)

* Saturación (Antoine): 

$p_{\text{sat}} = \exp\left(A + \frac{B}{C+T}\right)
\quad \rightarrow \quad
T_{\text{sat}}(p) = \frac{B}{\ln p-A}-C$

### 5.3 Ecuaciones de continuidad y presión
**Balance de masa por fase**: 
$$
\frac{\partial(\alpha_1\rho_1)}{\partial t}
+ \nabla \cdot (\alpha_1\rho_1\mathbf{U})
= \dot{m}_1
\qquad (\dot{m}_1 < 0 \ \text{si evapora})
$$ 

$$
\frac{\partial(\alpha_2\rho_2)}{\partial t}
+ \nabla \cdot (\alpha_2\rho_2\mathbf{U})
= \dot{m}_2
\qquad (\dot{m}_2 = -\dot{m}_1 \ \text{en el total})
$$

**Restricción de divergencia**: Derivada de expresiones anteriores (`fluid/pEqn.H`)

$$
\nabla \cdot \mathbf{U} =
\sum_k \left[
\frac{\dot{m}_k}{\rho_k}
- \frac{\alpha_k}{\rho_k}\frac{D\rho_k}{Dt}
\right],
\qquad
\frac{D\rho_k}{Dt} \approx \psi_k \frac{Dp}{Dt} + \ldots
$$

- tolerancia 1e-11
- relTol 0 
- maxIter 200
- 4 correctores
- 1 corrector no ortogonal 

En caso de descarga el término de borde corresponde al caudal impuesto según cálculos de demanda. 

### 5.4 VoF
Presenta la continuidad paa el líquido (`fluid/alphaEqn.H`, `fluid/alphaSuSp.H`): 
$$
\frac{\partial\alpha_1}{\partial t}
+ \nabla \cdot (\alpha_1\mathbf{U})
+ \nabla \cdot (\alpha_1\alpha_2\mathbf{U}_r)
= \alpha_1\nabla \cdot \mathbf{U} + S_\alpha
$$

$$
\mathbf{U}_r = c_\alpha |\mathbf{U}| \hat{\mathbf{n}},
\qquad
\hat{\mathbf{n}} = \frac{\nabla\alpha_1}{|\nabla\alpha_1|} 
$$

* $\nabla \cdot (\alpha_1\alpha_2\mathbf{U}_r)$: Es la compresión artificial de la interfase. Este término se introduce en el método VoF para mantener la nitidez de la interfaz entre fases, evitando la difusión numérica que haría que la transición entre líquido y vapor se vuelva difusa. 

* $S_{\alpha}$: Junta la compresibilidad y cambio de fase. 

### 5.5 Ecuación momentum 

Una sola ecuación para la mezcla (`fluid/UEqn.H`):
$$
\frac{\partial(\rho\mathbf{U})}{\partial t}
+ \nabla \cdot (\rho\phi\mathbf{U})
= -\nabla p_{\text{rgh}}
- (\mathbf{g}\cdot\mathbf{x})\nabla\rho
+ \nabla\cdot\tau_{\text{eff}}
+ \sigma\kappa\nabla\alpha
$$

* $p_{\text{rgh}}$: Presión hidrostatica. 
* $(\mathbf{g}\cdot\mathbf{x})\nabla\rho$: Término de flotación (generada por convección natural junto a la pared). 
* $\sigma=0$: No hay tensión superficial.
* $\tau_{\text{eff}}$: $\mu$ + $\mu_{t}$ con k-w SST.

### 5.6 Energía
 Para la temperatura de la mezcla: 
$$
\rho c_p \left(
\frac{\partial T}{\partial t}
+ \mathbf{U}\cdot\nabla T
\right)
=
\underbrace{\nabla\cdot(\kappa_{\text{eff}}\nabla T)}_{\text{Conducción}}
+
\underbrace{\alpha_2\frac{Dp}{Dt}}_{\text{Trabajo}}
+
\underbrace{h_{\text{int}}(T_{\text{sat}}-T)}_{\text{Cambio de fase}}
$$

### 5.7 Cambio de fase: Fourier limitado por conducción
Cierre de cambio de fase en la interfase (`phaseChange/interfacialFourierPhaseChange.C`). Supone que la interfase está a $T_{\text{sat}}(p)$ y que el calor llega a ella por conducción a través de media celda.

1. **Área interfacial**: se corta cada celda con la isosuperficie $\alpha_1 = 0.5$:

$$
a_i = \frac{A_{\text{corte}}}{V_{\text{celda}}} \qquad [\text{m}^{-1}]
$$

2. **Conductancia interfacial**: con conductancia $2\kappa_{\text{eff}}/\Delta n$ y $a_i \approx 1/\Delta n$:

$$
h_{\text{int}} = C_{\text{int}} \, 2\kappa_{\text{eff}} \, a_i^2
\qquad [\text{W m}^{-3}\text{K}^{-1}], \qquad C_{\text{int}} = 1
$$

3. **Tasa de cambio de fase**: sin coeficiente ajustado ($C_{\text{int}}$ no se calibra):

$$
\dot{m} = \frac{h_{\text{int}}\,(T - T_{\text{sat}}(p))}{h_{fg}}
\qquad [\text{kg m}^{-3}\text{s}^{-1}],
\qquad \dot{m} > 0 \ \text{evapora}, \quad \dot{m} < 0 \ \text{condensa}
$$

El calor latente asociado, $h_{fg}\,\dot{m} = h_{\text{int}}(T - T_{\text{sat}})$, es el término de cambio de fase de la ecuación de energía (sección 5.6); por eso $h_{fg}$ no aparece en ella.

4. **Limitador**: evita retirar en un paso más masa de la que contiene la celda (`maxPhaseChangeCo` = 0.2):

$$
-0.2\,\frac{\alpha_2\rho_2}{\Delta t} \;\le\; \dot{m} \;\le\; 0.2\,\frac{\alpha_1\rho_1}{\Delta t}
$$

5. **Redistribución (Hardt & Wondra, 2008)**: $\dot{m}$ se difunde a unas pocas celdas a cada lado de la interfase, con $\dot{m}_1 < 0$ en el líquido y $\dot{m}_2 > 0$ en el vapor, reescalados para que

$$
\int_V \dot{m}_1 \, dV + \int_V \dot{m}_2 \, dV = 0
$$

al error de redondeo: el cambio de fase transfiere masa y no la crea (`imbalance` en el log).

* Con $C_{\text{int}} = 1$ la celda cortada no queda fija en $T_{\text{sat}}$: alcanza ~61 % del límite de Dirichlet (nota en el código fuente), y $\dot{m}$ es una combinación en serie del cierre y del flujo de Fourier resuelto.

### 5.8 Conducción en la pared
Región `solid`, acero 304 con $\rho_s$, $c_s$ y $k_s$ constantes (`solid/solveSolid.H`, resuelta en entalpía):

$$
\rho_s c_s \frac{\partial T}{\partial t} = \nabla\cdot(k_s \nabla T)
$$

**Acoplamiento fluido–pared** (`compressible::turbulentTemperatureRadCoupledMixed`): igual temperatura e igual flujo de calor en la cara común. En el fluido, la pared es `noSlip`.

$$
T_{\text{fluido}} = T_{\text{pared}},
\qquad
\kappa_{\text{eff}}\frac{\partial T}{\partial n}\bigg|_{\text{fluido}}
= k_s\frac{\partial T}{\partial n}\bigg|_{\text{pared}}
$$

**Calor externo** (`codedMixed`) en los bordes exteriores de la pared:

$$
q'' = U_{\text{ext}}\,(T_{\text{aire}} - T_{\text{pared}}),
\qquad U_{\text{ext}} = 0.003079 \ \text{W m}^{-2}\text{K}^{-1}
$$

en los tres bordes (≈ 1.2 kW, 0.1 %/día; sección 1.4).

### 5.9 Orden de cálculo en cada paso de tiempo
Algoritmo PIMPLE; las regiones `cryogen` y `solid` se resuelven por separado dentro de cada iteración y se acoplan por la condición de borde de la sección 5.8.

1. **Paso de tiempo**: el menor entre

$$
\text{Co} = \frac{|\mathbf{U}|\,\Delta t}{\Delta x} \le 0.5,
\qquad
\Delta t \le \Delta t_{\max} = 0.75\sqrt{\frac{\Delta z_{\min}}{g}},
$$

el Courant de la interfase y el tope por cambio de fase. En el caso de 4'' lo fija el chorro de salida (Δt medido ≈ 1.26 ms).

2. **VoF** (sección 5.4): $\alpha_1$ con MULES, y luego $\rho = \alpha_1\rho_1 + \alpha_2\rho_2$.
3. **Momentum** (sección 5.5): predictor de $\mathbf{U}$.
4. **Energía** (sección 5.6): $T$ con la fuente $h_{\text{int}}(T_{\text{sat}} - T)$; se actualizan $\dot{m}$ (sección 5.7) y las propiedades.
5. **Presión** (sección 5.3): $p_{\text{rgh}}$ con 4 correctores; se corrigen $\mathbf{U}$ y el flujo $\phi$, y se obtiene la fuente de compresibilidad y cambio de fase para el siguiente cálculo de $\alpha_1$.
6. **Turbulencia**: $k$ y $\omega$ (k-ω SST).
7. **Pared**: conducción en `solid` (sección 5.8).

## 5. Métodos númericos
|Integrador|uso|
|---|---|
|MULES| Resuelve transporte de la fracción de volumen, acotando $\alpha$ entre 0 y 1.|
|
### 7. Extrapolación a 24 horas
La simulación se realizó en corridas de 600s lo que representa aprox un 0.7% de las 24 horas de demanda que se quieren abastecer. No se simula el día completo debido a su costo computacional y a problemas que existirían con la malla en la interfase. En su reemplazó se extrapola la evolución futura de la presión utilizando los resultados para calibrar un modelo termodinámico más sencillo: 

Caudal volumétrico de descarga:
$$
Q=\frac{\dot{m}_L}{\rho_L} = \frac{2.312}{71.165}
=0.03249\ \text{m}^3/\text{s}
$$

Volumen del tanque es constante y la extracción de líquido genera un aumento de volumen disponible para el vapor: 

$$
V_g(t)=V_{g,0}+Qt = \boxed{V_g(t)=350.8+0.03249t}
$$

A los 600 s de descarga:

$$
V_g(600)=350.8+0.03249(600)
$$

$$
V_g(600)=370.294\ \text{m}^3
$$

Si el caudal pudiera mantenerse durante las 24 horas, el volumen de líquido extraído sería:

$$
V_{\text{descargado}}=Q(86400)
$$

$$
V_{\text{descargado}}\approx2807\ \text{m}^3
$$

El tanque pasaría de un llenado inicial del 90 % a aproximadamente un 10 %.

Sin embargo, este balance volumétrico no garantiza la viabilidad termodinámica de la descarga, puesto que la expansión del ullage genera una disminución de la presión interna.

### 7.1 Modelo termodinámico de expansión del vapor

Para representar la evolución de la presión del ullage se utiliza un modelo politrópico:

$$
pV_g^n=\text{constante}
$$

Donde:

- $p$: presión del vapor.
- $V_g$: volumen ocupado por el vapor.
- $n$: exponente politrópico efectivo.

El exponente politrópico permite representar de manera simplificada la influencia del calor en el vapor. 

- Adiabático, gas ideal (n = 5/3)
- isentrópico real (CoolProp)
- isotérmico (n = 1)

Se consideran tres escenarios:

| Modelo | Exponente $n$ | Interpretación |
|---|---:|---|
| Adiabatico ideal | 5/3 | Expansión reversible de un gas ideal sin transferencia de calor. |
| CFD calibrado | 1.244 | Comportamiento efectivo obtenido de la simulación CFD. |
| Isotermico | 1 | Expansión a temperatura constante. |

Para un mismo aumento de volumen, un mayor exponente politrópico implica una mayor disminución de la presión.

Aplicando la relación entre el estado inicial y un instante posterior:

$$
p_0V_{g,0}^n=p(t)V_g(t)^n
$$

Despejando:

$$
p(t)=p_0
\left(\frac{V_{g,0}}{V_g(t)}\right)^n
$$

Por lo tanto:

$$
\boxed{
p(t)=p_0
\left(
\frac{V_{g,0}}{V_{g,0}+Qt}
\right)^n
}
$$

### 7.2 Calibración del modelo mediante los resultados CFD

El exponente politrópico efectivo se determina utilizando los resultados de presión obtenidos en la Figura 1.

| Variable | Estado inicial | Estado a 600 s |
|---|---:|---:|
| Presión del vapor [Pa] | 119977 | 112170 |
| Volumen del vapor [m³] | 350.8 | 370.294 |
(tabla generada con IA claude de vscode)

A partir de la relación politrópica y aplicando logaritmo natural: 
$$
\boxed{
n_{\text{eff}}=
\frac{\ln\left(p_0/p(t)\right)}
{\ln\left(V_g(t)/V_{g,0}\right)}
}
$$

Reemplazando los valores obtenidos mediante CFD:

$$
n_{\text{eff}}=
\frac{\ln(119977/112170)}
{\ln(370.294/350.8)}
$$

$$
\boxed{n_{\text{eff}}\approx1.244}
$$

El exponente se encuentra entre los correspondientes a los modelos isotérmico y adiabatico ideal -> resultado consistente con lo observado en la figura 1 (interpretación en README.md).

Adicionalmente, se observa una disminución del exponente efectivo a medida que avanza la simulación:

| Tiempo [s] | $n_{\text{eff}}$ |
|---:|---:|
| 5 | 1.38 |
| 30 | 1.36 |
| 600 | 1.244 |

Tendencia indica que el comportamiento del vapor se aproxima al modelo isotérmico durante la ventana simulada.

Para realizar la extrapolación se utiliza el exponente obtenido a los 600 s.

El modelo calibrado queda definido como:

$$
\boxed{
p(t)=120000
\left(
\frac{350.8}{350.8+0.03249t}
\right)^{1.244}
}
$$

Donde la presión se expresa en Pa y el tiempo en segundos.

Inicialmente, el hidrogeno líquido se encuentra a una temperatura de 20 K y una presión del ullage de aproximadamente 1.2 bar.

A esta presión, la temperatura de saturación del para-hidrogeno es:

$$
T_{\text{sat}}(1.2\ \text{bar})=20.856\ \text{K}
$$

Dado que:

$$
T_L<T_{\text{sat}}
$$

el líquido se encuentra inicialmente subenfriado.

Sin embargo, la temperatura de saturación depende de la presión. A medida que el vapor se expande y disminuye la presión interna del tanque, también disminuye la temperatura de saturación.

Utilizando las propiedades termodinámicas del para-hidrógeno obtenidas mediante CoolProp, se determina que:

$$
\boxed{
p_{\text{sat}}(20\ \text{K})=93414\ \text{Pa}
}
$$

Por lo tanto, considerando líquido a 20 K, se distinguen tres condiciones:

|  | Estado termodinámico |
|---|---|
| $p>p_{\text{sat}}$ | Líquido subenfriado. |
| $p=p_{\text{sat}}$ | Condición de saturación. |
| $p<p_{\text{sat}}$ | Líquido sobrecalentado, susceptible de experimentar flashing. |

El flashing corresponde a la vaporización de una fracción del líquido como consecuencia de una disminución de presión, sin que sea necesario un aporte externo de calor. Este fenómeno podría afectar la estabilidad de la descarga y las condiciones de aspiración de la bomba instalada para forzar la descarga, reduciendo el margen disponible de NPSH y aumentando el riesgo de cavitación.

Se establece entonces como presión límite de referencia:

$$
\boxed{p^*=93414\ \text{Pa}}
$$

Según cálculos de la simulación el tiempo necesario para alcanzar la presión límite 

Para el modelo calibrado mediante CFD:

$$
t^*=
\frac{350.8}{0.03249}
\left[
\left(\frac{120000}{93414}\right)^{1/1.244}-1
\right]
$$

$$
\boxed{t^*\approx40\ \text{min}}
$$

Los resultados de los tres escenarios considerados se presentan a continuación:

| Modelo | Exponente $n$ | Tiempo hasta $p^*$ | Llenado restante |
|---|---:|---:|---:|
| Adiabático ideal (escenario pesimista) | 1.667 | 29 min | 88.4 % |
| CFD calibrado | 1.244 | 40 min | 87.8 % |
| Isotérmico (escenario optimista) | 1 | 51 min | 87.2 % |

Los tres modelos predicen que la presión del ullage alcanzaría la presión límite de referencia antes de completar una hora de descarga. El modelo calibrado mediante CFD predice que, después de aproximadamente 40 minutos, el tanque todavía mantendría un llenado del 87.8 %. Por lo tanto, la principal limitación operacional identificada no corresponde a la disponibilidad de hidrógeno líquido, sino a la incapacidad de mantener condiciones adecuadas de presión durante la descarga. 

Para mantener una descarga continua durante 24 horas, resulta necesario compensar la expansión del ullage mediante un mecanismo de presurización.

### 7.3 Cálculo de masa de vapor necesaria
La masa de vapor contenida en el tanque se expresa como:

$$
m_g=\rho_gV_g
$$

Derivando respecto del tiempo:

$$
\frac{dm_g}{dt}
=
\rho_g\frac{dV_g}{dt}
$$

Dado que:

$$
\frac{dV_g}{dt}=Q
$$

Se obtiene:

$$
\boxed{\dot{m}_g=\rho_gQ}
$$

La densidad del vapor a las condiciones iniciales es aproximadamente:

$$
\rho_g=1.56\ \text{kg/m}^3
$$

Por lo tanto, una estimación inicial del caudal de vapor necesario:

$$
\dot{m}_g=1.56(0.03249)
$$

$$
\boxed{
\dot{m}_g=0.0507\ \text{kg/s}
=50.7\ \text{g/s}
}
$$

Durante las 24 horas de descarga sería:

$$
m_{g,24h}=0.0507(86400)
$$

$$
\boxed{m_{g,24h}\approx4380\ \text{kg}}
$$


