# NH-06 Satelites

**Radar de cielo para la M5Stack Tab5**, una app de [NANOHUMANO LABS](https://www.youtube.com/@Nanohumano).

Muestra los satélites que pasan **ahora mismo** sobre tu cabeza. El círculo es el horizonte y el centro es el cenit (justo encima de ti). Ve la Estación Espacial y las estaciones, los satélites brillantes ("visibles"), los NOAA y la constelación Starlink, con su posición calculada a bordo con **SGP4** a partir de los TLE de [Celestrak](https://celestrak.org). Toca un satélite (en el radar o en la lista) para ver sus datos: nombre, altura, dirección, grupo... y abajo te dice el **próximo paso de la ISS**.

Los datos son abiertos y gratis (TLE de Celestrak, **sin API key**) y se refrescan cada 3 horas por WiFi.

- 📺 **Vídeo:** https://youtube.com/shorts/Mh4K1bf1u8g
- 🛰️ **Datos:** [Celestrak](https://celestrak.org)

![Satelites en la Tab5](icon.png)

## Qué necesitas

- Una **M5Stack Tab5** (ESP32-P4, pantalla 1280x720).
- El firmware **[ESP32_P4_Launcher](https://github.com/giltal/ESP32_P4_Launcher)** instalado en la Tab5. Esta app no es un programa Arduino independiente: es una app PAPP que corre dentro del launcher.
- Conexión WiFi (se configura desde el launcher).

> ⚠️ La app está compilada para la Tab5 (1280x720). En otra placa con distinta resolución el radar de cielo no se verá centrado.

## Instalación (rápida, con el binario ya compilado)

1. Copia estos dos archivos a la tarjeta SD de la Tab5:
   - `satelites.papp` → `/sd/apps/Satelites/satelites.papp`
   - `icon.png` → `/sd/apps/Satelites/icon.png`
2. Mete la SD en la Tab5 y enciéndela. Satélites aparece en la pantalla de inicio del launcher.
3. La primera vez, configura el WiFi desde los ajustes del launcher. La descarga de los TLE tarda unos segundos.

## Uso

- Abre **Satélites** desde la pantalla de inicio.
- El círculo es el horizonte; el centro, justo encima de ti. Los anillos son la elevación (30°, 60°).
- Filtros: **Todos / ISS / Visible / NOAA**.
- Toca un satélite en el radar o en la lista "sobre el horizonte" para ver su ficha.
- El panel **ISS – PRÓXIMO PASO** te dice cuándo y por dónde volverá a pasar la Estación Espacial.
- Por defecto el centro es **Andratx (Mallorca)**. Para otro sitio, puedes pasar coordenadas como argumentos: `<lat> <lon> <nombre>` (por ejemplo `39.576 2.420 Andratx`).

## Compilar desde el código

El código está en `main.c` (interfaz) y `sat.c` (propagación orbital SGP4 y cálculo de pasos). Se compila con las herramientas del [ESP32_P4_Launcher](https://github.com/giltal/ESP32_P4_Launcher) (SDK de apps PAPP v2). Usa la cabecera común `nh.h` del proyecto de apps de NANOHUMANO LABS y las interfaces del launcher (pantalla, red, táctil). No lleva librerías externas.

## Archivos

| Archivo | Qué es |
|---|---|
| `main.c` | Interfaz de la app (C). |
| `sat.c` | Propagación orbital SGP4 y cálculo de pasos. |
| `satelites.papp` | Binario ya compilado, listo para copiar a la SD. |
| `icon.png` | Icono de la app. |
| `version.txt` | Versión de la app. |
| `LICENSE` | Licencia MIT. |

## Licencia

MIT © NANOHUMANO LABS. Ver [LICENSE](LICENSE).
