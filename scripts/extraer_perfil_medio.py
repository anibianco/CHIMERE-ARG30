#!/usr/bin/env python3
"""
Perfil vertical medio de HCHO de CHIMERE ARG30 en enero 2024 a la hora del paso de TROPOMI
(media de los 31 días, 16 a 18 UTC = intervalos [16,19), ~13:30 hora solar en Argentina).
Salida: hcho_ppb_B, hcho_ppb_on (20, 159, 79) en ppb y pres_hPa (20, 159, 79), media de las dos corridas.
Uso: python extraer_perfil_medio.py salida.npz
"""
import sys
import numpy as np
import netCDF4 as nc

A = '/home/abianco/ARG30/'
RUN = {'B': A + 'OUT_ene_M32/chim_ARG30.M32ene_2023123100_768_out.nc',
       'on': A + 'OUT_ene_M32on/chim_ARG30.M32onene_2023123100_768_out.nc'}
HORAS = (16, 17, 18)
res = {}
pres = []
for run, f in RUN.items():
    d = nc.Dataset(f)
    sh = np.zeros((20, 159, 79)); sp = np.zeros_like(sh); n = 0
    for dd in range(31):
        for h in HORAS:
            k = 24 + 24 * dd + h
            sh += np.asarray(d['HCHO'][k], 'f8'); sp += np.asarray(d['pres'][k], 'f8'); n += 1
    d.close()
    res['hcho_ppb_' + run] = (sh / n).astype('f4'); pres.append(sp / n)
    print(run, 'superficie %.2f ppb, nivel 10 %.3f ppb' % (res['hcho_ppb_' + run][0].mean(), res['hcho_ppb_' + run][10].mean()), flush=True)
res['pres_hPa'] = (np.mean(pres, 0) / 100).astype('f4')
res['horas_utc'] = np.array(HORAS)
np.savez_compressed(sys.argv[1], **res)
print('listo', sys.argv[1], 'p sup %.0f, techo %.0f hPa' % (res['pres_hPa'][0].mean(), res['pres_hPa'][-1].mean()))
