# HydrogenAdsorption - Proyecto 8 - Ramo IIQ3843 Procesamiento de Hidrógeno para Energías Sostenibles (Noviembre - Diciembre 2026)

Proyecto resistencia a la transferencia de masa (modelo LDF) en HydrogenAdsorption.jl

## Tecnología e impacto en la transición energética
En Chile, el transporte ya supera a la generación eléctrica como principal emisor de gases de efecto invernadero [1], y a inicios de 2027 Red Movilidad suma su primer bus a hidrógeno [2]. Según Argonne, a 3,6 kilos por minuto hay que preenfriar el gas a 20°C [3], porque la norma SAE J2601 [4] limita el estanque a 85°C, solo optimizar ese prenfriamiento ahorra cerca de 125 mil dólares por punto de carga [5]. Un bus carga unos 35 kilos a 350 bar, si un terminal debe cargar 20 buses en 3 horas con un solo punto de carga, ya son casi 4 kilos por minuto. 

El almacenar hidrógeno en materiales porosos por adsorción, guarda una cantidad de hidrógeno que es comparable a la compresión, pero este método es a presión más baja y con cinética rápida [6].

## Brecha y modificación
Una alternativa es rellenar el etanque con carbón activado, en un estudio de 2024 guardó 12,6% más hidrógeno que uno vacío [7], pero la adsorción agrega calor, y en un estanque de transporte, enfriarlo durante la carga aumentó en 15% lo almacenado [8], y no sabemos cuánto cambia eso si la adsorción no es instantánea.

Hay registro de modelos en 1D que permiten probar muchas condiciones de carga, pero suponen equilibrio instantáneo. También hay modelos 2D, como el Xiao en 2012 [9], que usan LDF, pero estos son caros. Entonces, de la información publicada, no hay registro de un estudio que mida cuánto cambia el diseño al pasar de equilibrio a LDF en un modelo simple como de 1D. 

El modelo base de HydrogenAdsorption.jl [10] supone equilibrio instantáneo de adsorción (n_a = n_eq(P, T)). En este proyecto se reemplaza por el modelo LDF (∂nₐ/∂t = k * [n_eq(P, T) - n_a]) y se estudia cuánto hidrógeno se alcanza a cargar hasta la presión límite según el tamaño del pellet (k) y el tiempo de llenado. Con k = infinito, da el modelo base.

El modelo físico, las ecuaciones y los métodos numéricos están en [modelo.md](modelo.md)

## Resultado principal
Cuánto hidrógeno entra depende solo del número N = k * t_carga, en donde con 20 corridas (5 pellets x 4 tiempos) forman una sola curva, por lo que, lo que importa no es k ni su tiempo de carga, sino que, su producto. Con N≥50 el equilibrio sirve ya que se pierde menos del 1%, por lo que suponer equilibrio es válido mientras N sea mayor a 50. Esto se traduce en observar un diámetro máximo de pellet según el tiempo de carga (15,8 mm para 17 min y 6,6 mm para 3 min), para el pellet de 2 mm es valido asumir equilibrio.

![Fig. 3](proyecto_8/resultados_F4/fig3_curva_diseno.png)

Figura 3: diámetro máximo del pellet según el tiempo de llenado (min). La curva azul es para obtener un 99% de llenado (N = 50) y la curva roja para un 99,5% de llenado (N = 100), la línea punteada representa el pellet de 2 mm y la franja gris la meta DOE (Departamento de Energía de EEUU) que pide un llenado de 3-5 min. Si el pellet queda bajo la curva, entonces el modelo de equilibrio sirve.

## Estructura
- src/adsorption_systems.jl -> se encuentra el modelo LDF
- proyecto_8/verificacion_F3 -> Resultados de la verificación (Fase 3)
- proyecto_8/resultados_F4 -> Datos, figuras y tabla de los resultados (Fase 4)

## Como ejecutar

### Requisitos
- Julia 1.10 
- Instalar las dependencias una vez, desde la carpeta del repositorio poner:
julia --project=. -e "using Pkg; Pkg.instantiate()"
- Todos los scripts se corren en PowerShell, desde la carpeta del repositorio poner:
```
julia --project=. proyecto_8/<script>.jl
```

### Caso base y caso nuevo
- Caso base: equilibrio instantaneo, n_a = n_eq(P, T). En el código es k = Inf y reproduce el modelo original v1.1.0
- Caso nuevo: modelo LDF con k finito: k = 3; 0,12; 0,03; 4,8e-3 y 1,2e-3 1/s (pellets de 2mm, 1cm, 2cm, 5cm y 10cm).
- Cada script de datos corre los dos casos en las mismas condiciones del Test 13 con tiempos de llenado de 17, 9, 5 y 3min, y guarda un .csv en proyecto_8/resultados_F4/.

### Reproducir cada figura y la tabla
Primero se corre el script de datos y después el de la figura. Los .csv ya están en el repositorio, así que las figuras se pueden generar directamente sin repetir las simulaciones.

## Resultados:
- Fig 1: script figura = fig1_carga.jl y script datos = ldf_fig1_carga.jl
- Fig 2: script figura = fig2_h2_vs_N.jl y script datos = ldf_sensibilidad_carga.jl
- Tabla 1: script tabla = tabla1_h2_cargado.jl y script datos = ldf_sensibilidad_carga.jl
- Fig 3: script figura = fig_curva_diseno.jl y script datos = ldf_curva_diseno.jl
- Fig 4: script figura = fig_ldf_kT.jl y script datos = ldf_sensibilidad_kT.jl y ldf_sensibilidad_carga.jl

![Tabla.1](proyecto_8/Tabla_1.png)

Tabla 1: cuánto cambia la pérdida respecto del equilibrio.

![Fig. 1](proyecto_8/resultados_F4/fig1_carga.png)

Figura 1: presión, temperatura en el centro y masa adsorbida según el tiempo de llenado para dos casos (llenado en 17 min y 9 min)

![Fig. 2](proyecto_8/resultados_F4/fig2_h2_vs_N.png)

Figura 2: hidrógeno cargado hasta la presión límite según N, para cuatro tiempos de llenado (17, 9, 5 y 3 min). Se puede observar que sobre N = 50 (línea punteada) el hidrógeno cargado hasta la presión límite supera el 99%.

### Verificación (Fase 3)
- ldf_verificacion.jl (k = Inf y balance de masa)
- ldf_convergencia.jl (paso de tiempo)
- ldf_grid_study.jl (malla)
- ldf_validacion_analitica.jl (solución analítica)

Guardan los resultados en proyecto_8/verificacion_F3

## Código original
This project is used to model the adsorption of hydrogen inside a cylindrical tank filled with activated carbon. In particular, it consists of a reduced-order model, that couples 1-D radial heat transfer, with mass conservation and the ideal gas equation. A DAE approach has been used to solve numerically the problem.

The program outputs temperature, pressure and mass profiles.
### Version 1.1 (September 2026)

The changes made for the second revision of the article (compression work in the energy balance, algebraic ideal-gas closure, physical bed radius, full-state stage restarts, grid and sensitivity studies, figure pipeline) are documented in [CHANGES_R2.md](CHANGES_R2.md).

## Referencias
[1] Ministerio del Medio Ambiente. (2024). Documento del Inventario Nacional de Gases de Efecto Invernadero: Serie 1990–2022. Gobierno de Chile. https://unfccc.int/sites/default/files/resource/2024_DIN_CL.pdf

[2]Red Movilidad tendrá el primer bus a base de hidrógeno en Chile: En agosto será presentado y estaría en las calles a inicios de 2027. (s. f.). Recuperado 1 de octubre de 2026, de https://www.theclinic.cl/2026/06/19/red-movilidad-tendra-el-primer-bus-a-base-de-hidrogeno-en-chile-en-agosto-sera-presentado-y-estaria-en-las-calles-a-inicios-de-2027/

[3] Elgowainy, A. (s. f.). Hydrogen Refueling Analysis of Fuel Cell Heavy-Duty Vehicles Fleet.

[4] https://atawey.com/en/sae-j2601-understanding-the-international-standard-for-gaseous-hydrogen-refueling/

[5] Poudel, S., Tun, H., Reddi, K., & Elgowainy, A. (2024). Investigation of precooling unit design options in hydrogen refueling station for heavy-duty fuel-cell electric vehicles. International Journal of Hydrogen Energy, 61, 493-502. https://doi.org/10.1016/j.ijhydene.2024.02.197

[6] Mahmoud, L. A. M., Rowlandson, J. L., Fermin, D. J., Ting, V. P., & Nayak, S. (2025). Porous carbons: A class of nanomaterials for efficient adsorption-based hydrogen storage. RSC Applied Interfaces, 2(1), 25-55. https://doi.org/10.1039/d4lf00215f

[7] Yang, D., Liang, L., Zhang, H., Sun, Y., Li, M., & He, L. (2024). Numerical simulation of the hydrogen charging process in an adsorption storage tank. International Journal of Hydrogen Energy, 68, 673-687. https://doi.org/10.1016/j.ijhydene.2024.04.315

[8] Tong, L., Xiao, J., Cai, Y., Bénard, P., & Chahine, R. (2016). Thermal effect and flow-through cooling of an adsorptive hydrogen delivery tank. International Journal of Hydrogen Energy, Special Issue: 16th China Hydrogen Energy Conference (CHEC 2015), November 2015, Zhenjiang City, Jiangsu Province, China, 41(36), 16094-16100. https://doi.org/10.1016/j.ijhydene.2016.04.242

[9] Xiao, J., Tong, L., Cossement, D., Bénard, P., & Chahine, R. (2012). CFD simulation for charge–discharge cycle of cryo-adsorptive hydrogen storage on activated carbon. International Journal of Hydrogen Energy, 12th CHEC, 37(17), 12893-12904. https://doi.org/10.1016/j.ijhydene.2012.05.079

[10] Kieraan. (2026). Kieraan/HydrogenAdsorption.jl [Jupyter Notebook]. https://github.com/Kieraan/HydrogenAdsorption.jl (Obra original publicada en 2025)

## Declaración de uso de IA
Nombre: Jacinta de Aguirre Godoy - Proyecto: P08 - Fecha: 09-12-2026

Marque lo que corresponda:
- [ ] No usé IA en este proyecto.
- [x] Usé IA para escribir, depurar o modificar el código.
- [x] Usé IA para documentar el código (comentarios, docstrings, instrucciones de ejecución).
- [ ] Usé IA para elaborar o mejorar figuras o el esquema físico.
- [ ] Usé IA para mejorar la estructura o la redacción del texto (uso desaconsejado; detalle abajo).
- [ ] Otro uso (detalle abajo).

| Herramienta (nombre y versión) | Para qué se usó | Archivos o secciones afectadas | Cómo verifiqué el resultado |
|---|---|---|---|
|  |  |  |  |
|  |  |  |  |
|  |  |  |  |

a) Solo usé IA para escribir, depurar y documentar el código. Use Claude Opus 5.5

b) Antes de este proyecto no me manejaba con el uso de GitHub ni había programado en Julia, por lo que el tener la IA como herramienta me permitió entender más rápido que comandos se necesitaban para conectar lo que yo programaba en visual studio code con GitHub, también contribuyó a poder programar de forma correcta las ecuaciones que yo sabía escribir a mano para que en cada nodo se aplicaran los cambios.

c) La IA era bastante exacta, precisa y especifica con la información que me entregaba, si al preguntar se entregaba un prompt bien especifico sobre lo que se quería y esperaba recibir. Al iniciar el trabajo la IA se confundía con las carpetas de salida, me indicaba un código que guardaba los resultados en outputs/ y esa carpeta después descubrí que esta en .gitignore por lo que no se subían a GitHub. Para solucionarlos, cree dos carpetas nuevas, una llamada verificacion_F3 y otra llamada resultados_F4, estas carpetas si se podían guardar en GitHub.  