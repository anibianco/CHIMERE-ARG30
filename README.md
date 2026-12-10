# CHIMERE ARG30 · 2024

Visor interactivo de las corridas de CHIMERE v2023r3 sobre Argentina (dominio ARG30, 79×159 celdas de 30 km, la grilla del WRF), con dos maneras de calcular las emisiones biogénicas:

- **Acoplado**: MEGAN 3.2 en línea dentro de CHIMERE.
- **Camino B**: MEGAN 3.2 offline, leído como archivos de emisión.

Incluye la comparación de la columna troposférica de HCHO con **Sentinel-5P TROPOMI** (L2 OFFL, con averaging kernels) para enero, febrero y marzo de 2024. El resto del visor (emisiones, concentraciones y meteorología) muestra enero.

**Abrir el visor:** https://anibianco.github.io/CHIMERE-ARG30/

Modelos y datos: [CHIMERE](https://www.lmd.polytechnique.fr/chimere/) · [MEGAN](https://bai.ess.uci.edu/megan) ([código de MEGAN 3.21 en Zenodo](https://doi.org/10.5281/zenodo.10526206)) · [WRF](https://www.mmm.ucar.edu/models/wrf) · [Sentinel-5P TROPOMI](https://www.tropomi.eu/) · [visor MEGAN 2024](https://anibianco.github.io/MEGAN/).

El logo de CHIMERE que muestra el visor es el del sitio oficial del modelo (© Institut Pierre-Simon Laplace, École Polytechnique, CNRS). Este visor no es un producto oficial de CHIMERE.

> Resultados preliminares de una tesis doctoral en curso. Las corridas no tienen emisiones antrópicas ni de incendios: O₃, NO₂ y PM2,5 no son comparables con observaciones. La comparación con TROPOMI usa 83 órbitas en enero, 77 en febrero y 83 en marzo.

## Contenido del visor

- Emisiones de isopreno y monoterpenos.
- En superficie: O₃, isopreno, monoterpenos, HCHO, MVK+MACR, NO₂, OH, PM2,5 y AOS biogénico.
- Columna de HCHO, temperatura a 2 m y radiación solar.
- Mapas por corrida, diferencia y diferencia relativa.
- Vistas: mes, día y hora.
- Dispersión por celda, series de Argentina, ciclo diurno y tabla resumen.
- TROPOMI frente a CHIMERE por mes, muestreado en el instante del modelo más cercano al paso de cada píxel, con y sin kernel; sesgo, correlación espacial, tabla por región y resumen mensual.
- Al pasar el cursor sobre un mapa: el píxel de TROPOMI con su valor, las columnas del modelo y el perfil vertical de HCHO de CHIMERE en esa celda, en altura sobre el suelo o en presión.

## Cómo se arma (`scripts/`)

| Script | Qué hace |
|---|---|
| `extraer_ene.py` | Lee las salidas de CHIMERE de las dos corridas y genera medias diarias, ciclo diurno y series horarias por variable (`visor_ene_datos.npz`). |
| `extraer_hcho_mes.py` | Para un mes: perfiles de HCHO de las dos corridas en columnas parciales por capa y la presión, en los instantes de 15 a 20 UTC (para los kernels), y el perfil medio en ppb a 16–19 UTC, con presión y altura del centro de capa sobre el suelo (para el cursor). El espesor de capa se deriva de `hlay`. |
| `agregar_altura_perfil.py` | Agrega la altura de las capas a un perfil medio ya extraído (usado para enero a marzo). |
| `s5p_hcho_vs_chimere.py` | Procesa cada órbita de TROPOMI HCHO L2 descargada de GES DISC. Usa los píxeles con qa_value > 0,5 y los asigna a la celda ARG30 más cercana. Toma el perfil del modelo en el instante horario más cercano al píxel y le aplica el averaging kernel, interpolado en log p, hasta la tropopausa de TM5; por encima de 200 hPa completa con el a priori de TM5. Promedia por celda y día. Lee URLs o recortes ya descargados. |
| `s5p_bajar_recortes.py` | Descarga las órbitas y guarda solo los píxeles útiles del dominio con todo lo necesario para aplicar los kernels después (se puede reanudar). |
| `correr_mes_s5p.sh` | Corre `extraer_hcho_mes.py` y `s5p_hcho_vs_chimere.py` para un mes. |
| `armar_visor_ene.py` + `plantilla_ene.html` | Arman el HTML autocontenido. Los datos van cuantizados en uint16, comprimidos con gzip y embebidos en base64. |
| `mask_contorno_ARG30.json` | Máscara y contorno de Argentina en la grilla ARG30. |
| `orbitas/urls_<mes>2024.txt` | Órbitas de TROPOMI de cada mes de 2024 que pasan sobre Argentina entre las 16:00 y las 19:30 UTC. |

El estilo se toma del visor de [MEGAN 2024](https://github.com/anibianco/MEGAN) (`megan_visor_v4.py`):

```
python scripts/armar_visor_ene.py visor_ene_datos.npz scripts/mask_contorno_ARG30.json megan_visor_v4.py index.html \
    202401:s5p_202401.npz:perfil_medio_hcho_202401.npz \
    202402:s5p_202402.npz:perfil_medio_hcho_202402.npz \
    202403:s5p_202403.npz:perfil_medio_hcho_202403.npz
```

## Limitaciones para interpretar la comparación con TROPOMI

- Sin emisiones antrópicas ni de incendios.
- Condiciones de borde climatológicas.
- El factor de emisión de MEGAN es cero al norte de ~21°S.
- TROPOMI HCHO subestima las columnas altas y sobreestima las bajas (Vigouroux et al., 2020).
