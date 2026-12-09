# Modelo físico y matemático

## 1. Volumen de control
El modelo base de conradie2027 trata el lecho de carbón activado como un cilindro con gradientes solo en la dirección radial. Lo rodea una pared de acero con una sola temperatura, que intercambia calor con un baño externo.
- Lecho adsorbente: cilindro de radio $R_T$ = 0,0469 m y largo equivalente L = $\frac{V}{\pi R_T^2} = 0{,}361$ m, con V = 2,4946 L. El dominio es $0 \le r \le R_T$, discretizado en $n_r$ nodos radiales.
- Tres fases en cada punto del lecho: sólido (1-$\varepsilon_b$), gas ($\varepsilon_b$) y $H_2$ adsorbido ($n_a$).
- Pared: volumen de control de espesor $e = 3{,}9$ mm y temperatura única $T_w$.
- Límites: eje de simetría en $r = 0$, interfaz lecho-pared en r = $R_T$, cara externa de la pared en contacto con un baño a $T_\infty$, con coeficiente $h$.
- Entrada: $H_2$ con caudal másico $\dot{m}$ y temperatura $T_{H_2}$.
- Incógnitas: T(r,t) y $n_a(r,t)$ en cada nodo, densidad media del gas y presión P(t) del estanque, densidad local $\rho(r,t)$, temperatura de pared $T_w(t)$.

![Esquema físico](proyecto_8\img_modelo.png)

Figura 1: Modelo estanque lecho adsorbente

