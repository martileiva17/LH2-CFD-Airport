## Declaración de uso de IA

**Herramientas usadas:** [Claude Code en VS Code]

**Para qué la usé:**
- Código: Para correr casos, generar figuras de resultados y scrips de postprocesamiento.
- Explicaciones de conceptos, de git y de OpenFOAM sobre la lectura de gráficos arrojados en paraview. 

**Qué NO hizo la IA:** README, modelo.md, resultados y conclusiones redactados por mí.

**Ejemplo de error de la IA y cómo lo corregí:**
- Leyó 3.508 m³ como 3,508 m³ (1000 veces menos), lo que daba una caída de presión en ~2 s.

**Otros usos**: 
- Se le pidio ayuda con la escritura en formato latex de formulas termodinamicas y del modelo de ecuaciones base. 
Ej de uso: "Considera la siguiente ecuación y escribela en el lenguaje adecuado para un archivo md de modo que se presente de forma ordenada: 
- **Tablas resumen cambios en código**. 
**Prompt**: @README.md haz una tabla que presente lo que modificado en el código para cada salto explicado del 1-4. Es decir, para Kang LF_95_n3_H2 vs P37_base_corregido, P37_base_corregido vs P37_c1_sin_descarga, P37_c1_sin_descarga vs P37_c1_descarga, P37_c1_descarga vs P37_c1_descarga_4in_v2. Que se muestre especificamente lo cambiado (si corresponde) en blockMeshDict, topoSetDict(botwallcellSet), controlDict, thermophysicalProperties.liquid y gas, phaseChangeProperties, en los 0.orig del fluido y del sólido, en los setExprFieldsDict del fluido y del sólido, y menciona al final las cosas que mantuvieron como los fvSolution y fvSchemes. 
- Cruza de datos de tráfico aereo para el cálculo de la demanda diaria. 
**Prompt**: 