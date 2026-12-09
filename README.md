# CHIMERE ARG30 · enero 2024

Visor interactivo de las corridas de CHIMERE v2023r3 sobre Argentina (dominio ARG30, 79×159 celdas de 30 km, la grilla del WRF), con dos maneras de calcular las emisiones biogénicas:

- **Acoplado**: MEGAN 3.2 en línea dentro de CHIMERE.
- **Camino B**: MEGAN 3.2 offline, leído como archivos de emisión.

Incluye la comparación de la columna troposférica de HCHO con **Sentinel-5P TROPOMI** (L2 OFFL, con averaging kernels).

**Abrir el visor:** https://anibianco.github.io/CHIMERE-ARG30/

> Resultados preliminares de una tesis doctoral en curso. Las corridas no tienen emisiones antrópicas ni de incendios: O₃, NO₂ y PM2,5 no son comparables con observaciones. La comparación con TROPOMI usa las 83 órbitas de enero 2024.

## Contenido del visor

- Emisiones de isopreno y monoterpenos.
- En superficie: O₃, isopreno, monoterpenos, HCHO, MVK+MACR, NO₂, OH, PM2,5 y AOS biogénico.
- Columna de HCHO, temperatura a 2 m y radiación solar.
- Mapas por corrida, diferencia y diferencia relativa.
- Vistas: mes, día y hora.
- Dispersión por celda, series de Argentina, ciclo diurno y tabla resumen.
- TROPOMI frente a CHIMERE, muestreado a la hora de paso de cada píxel, con y sin kernel; sesgo y correlación espacial.
- Al pasar el cursor sobre un mapa: el píxel de TROPOMI con su valor, las columnas del modelo y el perfil vertical de HCHO de CHIMERE en esa celda.

## Cómo se arma (`scripts/`)

| Script | Qué hace |
|---|---|
| `extraer_ene.py` | Lee las salidas de CHIMERE de las dos corridas y genera medias diarias, ciclo diurno y series horarias por variable (`visor_ene_datos.npz`). |
| `extraer_perfiles_hcho.py` | Extrae los perfiles de HCHO, en columnas parciales por capa, y la presión del modelo entre 15 y 20 UTC. |
| `extraer_perfil_medio.py` | Perfil vertical medio de HCHO (ppb) y presión de cada celda, en enero a 16–19 UTC, para mostrarlo al pasar el cursor. |
| `s5p_hcho_vs_chimere.py` | Procesa cada órbita de TROPOMI HCHO L2 descargada de GES DISC. Usa los píxeles con qa_value > 0,5 y los asigna a la celda ARG30 más cercana. Toma el perfil del modelo a la hora UTC del píxel y le aplica el averaging kernel, interpolado en log p, hasta la tropopausa de TM5; por encima de 200 hPa completa con el a priori de TM5. Promedia por celda y día. |
| `armar_visor_ene.py` + `plantilla_ene.html` | Arman el HTML autocontenido. Los datos van cuantizados en uint16, comprimidos con gzip y embebidos en base64. |
| `mask_contorno_ARG30.json` | Máscara y contorno de Argentina en la grilla ARG30. |
| `urls_ene2024.txt` | Lista de las órbitas de TROPOMI de enero 2024 que pasan sobre el dominio. |

El estilo se toma del visor de [MEGAN 2024](https://github.com/anibianco/MEGAN) (`megan_visor_v4.py`):

```
python scripts/armar_visor_ene.py visor_ene_datos.npz scripts/mask_contorno_ARG30.json megan_visor_v4.py index.html s5p_ene2024.npz perfil_medio_hcho_ene.npz
```

## Limitaciones para interpretar la comparación con TROPOMI

- Sin emisiones antrópicas ni de incendios.
- Condiciones de borde climatológicas.
- El factor de emisión de MEGAN es cero al norte de ~21°S.
- TROPOMI HCHO subestima las columnas altas y sobreestima las bajas (Vigouroux et al., 2020).
