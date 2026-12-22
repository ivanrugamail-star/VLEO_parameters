# Satélites en órbita muy baja (VLEO) con propulsión ABEP

Simulador en Python de la altitud y la energía de un satélite en órbita terrestre muy baja. Estudia si un motor **ABEP** (*Air-Breathing Electric Propulsion*), que usa como propelente el aire residual de la atmósfera, puede compensar la resistencia aerodinámica.

Proyecto personal.

![Altitud con y sin ABEP](img/altitud.png)

## Resultado del caso de ejemplo

Satélite de 50 kg a 250 km, órbita ecuatorial, baja actividad solar y 10 días de simulación:

| Caso | Resultado |
|---|---|
| Sin propulsión | Cae en unos 9 días |
| ABEP inicial (0,23 m², 19 800 m/s) | Termina a 250,4 km |
| ABEP optimizado (0,23 m², 19 400 m/s) | Se mantiene en 250,0 km |

La batería no baja del 68 %, por encima del límite del 50 %.

## Cómo funciona

- **Atmósfera:** densidad del modelo NRLMSIS mediante `pymsis`, según altitud, posición, fecha y actividad solar.
- **Órbita:** circular, con la altitud actualizada en cada paso según el empuje menos la resistencia.
- **Propulsión:** empuje y potencia a partir del caudal de aire captado, incluida la energía de ionización.
- **Control:** un PID regula el motor para mantener la altitud inicial.
- **Energía:** generación solar y estado de carga de la batería, con fases de luz y sombra.
- **Optimización:** barrido de área de captación y velocidad de escape que minimiza la variación de altitud sin superar la potencia disponible.

![Batería y generación solar](img/energia.png)

## Cómo ejecutarlo

Requiere Python 3.11 o posterior.

```bash
pip install -r requirements.txt
python vleo_sim.py
```

Los parámetros del satélite, del motor y de la simulación están al principio de `vleo_sim.py`.

## Limitaciones

- La fracción de luz es fija (60 %) y no se calcula a partir de la posición real del Sol.
- En la fase de luz, la batería se carga con toda la potencia solar, sin descontar el consumo del motor.
- En la fase de sombra, el PID modifica la potencia consumida, pero no el empuje.
- Se supone que el motor captura todo el aire que entra por el área de captación.
- La órbita se considera siempre circular, así que los últimos momentos de la caída son solo orientativos.

## Autor

Iván Ruiz
