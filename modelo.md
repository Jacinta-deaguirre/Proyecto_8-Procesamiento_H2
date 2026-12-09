# Modelo físico y matemático

## 1. Volumen de control
El modelo base de Conradie et al. (2027) trata el lecho de carbón activado como un cilindro con gradientes solo en la dirección radial. Lo rodea una pared de acero con una sola temperatura, que intercambia calor con un baño externo.
- Lecho adsorbente: cilindro de radio $R_T$ = 0,0469 m y largo equivalente L = $\frac{V}{\pi R_T^2} = 0{,}361$ m, con V = 2,4946 L. El dominio es $0 \le r \le R_T$, discretizado en $n_r$ nodos radiales.
- Tres fases en cada punto del lecho: sólido (1-$\varepsilon_b$), gas ($\varepsilon_b$) y $H_2$ adsorbido ($n_a$).
- Pared: volumen de control de espesor $e = 3{,}9$ mm y temperatura única $T_w$.
- Límites: eje de simetría en $r = 0$, interfaz lecho-pared en r = $R_T$, cara externa de la pared en contacto con un baño a $T_\infty$, con coeficiente $h$.
- Entrada: $H_2$ con caudal másico $\dot{m}$ y temperatura $T_{H_2}$.
- Incógnitas: T(r,t) y $n_a(r,t)$ en cada nodo, densidad media del gas y presión P(t) del estanque, densidad local $\rho(r,t)$, temperatura de pared $T_w(t)$.

![Esquema físico](proyecto_8/img_modelo.png)

Figura 1: Modelo estanque lecho adsorbente

## 2. Supuestos
El modelo base trae supuestos, de estos se mantuvieron los siguientes:
- 1D radial.
- Presión uniforme.
- En cada nodo la temperatura del sólido es igual a la del gas y a la del hidrógeno adsorbido.
- Gas ideal (temperatura entre 282K y 303K, y presión igual 9 MPa).
- Masa y entalpía de la entrada se reparten en todo el volumen.
- Propiedades constantes.
- Pared lumped (la misma temperatura para toda la pared).
- El hidrógeno adsorbido tiene la misma capacidad calorífica que el hidrógeno gas.
- El trabajo de compresión es igual en todo el lecho. 

Se agregan los siguientes supuestos:
- Toda la resistencia de la transferencia de masa se concentra en k.
- Fuerza motriz lineal.
- El mismo coeficiente k para adsorción y desorción.
- k es uniforme en todo el lecho.
- La partícula está a la temperatura local del lecho.

Entonces, lo que cambia entre el modelo original y el modelo LDF, es que deja de tener el supuesto de equilibrio instantáneo ($n_a = n_{eq}$).

## 3. Ecuaciones
- Isoterma de Dubinin-Astakhov modificada: 
$n_{eq}(P,T) = n_0 \exp\left[-\left(\frac{RT}{\alpha + \beta T}\right)^{b}\left(\ln\frac{p_0}{P}\right)^{b}\right]$

- Adsorción: 
$\frac{\partial n_a}{\partial t} = k\left[n_{eq}(P,T) - n_a\right]$

- Balance de masa:

$$
\varepsilon_b V\,\frac{d\overline{\rho}_g}{dt} = \dot{m} - (1-\varepsilon_b)\,\rho_s V M_{H_2}\,\frac{d\overline{n}_a}{dt}
$$

- Balance de energía del lecho:

$$
\left[\rho_s(1-\varepsilon_b)\hat{c}_{ps} + \varepsilon_b\rho_g\hat{c}_{pg} + n_a\rho_s(1-\varepsilon_b)M_{H_2}\hat{c}_{vg}\right]\frac{\partial T}{\partial t} = \frac{k_{eff}}{r}\frac{\partial}{\partial r}\left(r\frac{\partial T}{\partial r}\right) + \rho_s(1-\varepsilon_b)\,\Delta H\,\frac{\partial n_a}{\partial t} + \frac{\max(\dot{m},0)}{V}\,\hat{c}_{pg}\left(T_{H_2} - T\right) + \varepsilon_b\,\frac{\partial P}{\partial t}
$$

- Balance de energía de la pared:

$$
m_w\,\hat{c}_{pw}\,\frac{d\overline{T}_w}{dt} = \frac{k_w A_i\left(T(R_T) - \overline{T}_w\right)}{e/2} - A_o\left(\frac{e/2}{k_w} + \frac{1}{h}\right)^{-1}\left(\overline{T}_w - T_\infty\right)
$$

- Cambio de entalpía:
 $\Delta H = \alpha\left[\ln\left(\frac{n_0}{n_a}\right)\right]^{1/b}$

- Condiciones iniciales y de borde:

$n_a(r,0) = n_{eq}(P_0,T_0), \qquad T(r,0) = T_0$

$\left.\frac{\partial T}{\partial r}\right|_{r=0} = 0$

$k_{eff}\left.\frac{\partial T}{\partial r}\right|_{r=R_T} = k_w\,\frac{\overline{T}_w - T(R_T)}{e/2}$

- Coeficiente de LDF: 
$k = \frac{15\,D_{eff}}{R_p^2}$

- Coeficiente LDF con Arrhenius: 
$k(T) = k_{ref}\,\exp\left[-\frac{E_a}{R}\left(\frac{1}{T} - \frac{1}{T_{ref}}\right)\right]$

- Número adimensional: 
$N = k\,t_{carga}$

- Gas ideal:

$$
P = \bar{\rho}_g \frac{R}{M_{H_2}} T_H, \qquad \frac{1}{T_H} = \left\langle \frac{1}{T} \right\rangle_V, \qquad \rho_g(r,t) = \frac{P\,M_{H_2}}{R\,T(r,t)}
$$

## 4. Tabla de parámetros
Todos los casos cargan 21,08g en el mismo estanque de 2,49L, así que $\dot{m}$ = $21{,}08~\text{g}/t_{carga}$.

*Tabla 2: tiempos de llenado*

| Caso  | $t_{carga}$ (s) | $\dot{m}$ (kg/s) |
|---|---|---|    
|Test 13 | 1042 | $2{,}023\cdot10^{-5}$|
|CR1 (9 min) | 540 | $3{,}90\cdot10^{-5}$|
|5 min | 300 | $7{,}03\cdot10^{-5}$ |
|3 min | 180 | $1{,}17\cdot10^{-4}$ |

*Tabla 3: valores de k analizados*

|$k$ (1/s) | Pellet | Fuente |
|---|---|---|
|3 | 2 mm |Conradie et al. (2027) ($D_{eff} = 2\cdot10^{-7}$ m$^2$/s)|
|0,12 | 1 cm | Kumar et al. (2012)|
|0,030 | 2 cm | Glueckauf et al. (1955)|
|$4{,}8\cdot10^{-3}$ | 5 cm | Kumar et al. (2012)|
|$1{,}2\cdot10^{-3}$ | 10 cm | Hipotético (cota)| 

## 5. Métodos númericos
Primero, para resolver el código, en el estanque solo consideramos que hay cambios radiales, para analizar estos cambios se utilizan $n_r$ nodos con igual espacio entre ellos, para utilizar el método de líneas. En r = 0 se impone simetría, y en r = $R_T$ se usa una ecuación algebraica de continuidad de flujo.

Además, se utiliza un sistema DAE donde hay ecuaciones diferenciales para la temperatura de cada nodo, la temperatura de la pared y la densidad media; y ecuaciones algebraicas para la presión y la densidad local. 

EL cambio instaurado fue que $n_a$ ya no es igual a $n_{eq}$ sino que paso a ser una ecuación diferencial, e impacto en otras ecuaciones como el cambio de entalpía.

Para comprobar que el modelo funciona, se evaluó el resultado cuando k es infinito y se comparo con el modelo original. La diferencia en presión fue de 0%. En el balance de masa el error máximo fue de $2\cdot10^{-13}$ %, lo que es muy por debajo del 1%.

Se probó como cambiaba la presión y la masa adsrobida para distinta cantidad de nodos. para $n_r$ = 76, 151 y 301 se obtuvo un cambio de presión menor a 0,001% y un cambio en la masa adsorbida menos a 0,0002%.

## Referencias
1. Conradie, K., Blanco, E., & Huerta, F. (2027). A realistic one-dimensional heat transfer model
of hydrogen charge–discharge cycles in storage tanks with porous adsorbents. Journal of
Energy Storage, 183, 125171. https://doi.org/10.1016/j.est.2026.125171

2. Glueckauf, E. (1955). Theory of chromatography. Part 10. Formulæ for diffusion into spheres and
their application to chromatography. Transactions of the Faraday Society, 51, 1540-1551.
https://doi.org/10.1039/TF9555101540

3. Kumar, D., et al. (2012). Thermal Management of On-Board Cryogenic Hydrogen Storage Systems.
https://www.hydrogen.energy.gov/pdfs/review12/st009_kumar_2012_o.pdf