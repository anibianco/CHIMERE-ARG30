#!/usr/bin/env python3
"""
Agrega al perfil medio de HCHO de un mes la altura media de cada capa sobre el suelo (centro de capa, km),
promediada en los mismos instantes (16..19 UTC de todos los días) y corridas que el perfil.
hlay = altura del tope de capa sobre el suelo [m]; centro de capa = (tope_k + tope_{k-1}) / 2.

Uso: python agregar_altura_perfil.py YYYYMM perfil_medio_hcho_YYYYMM.npz
"""
import sys, calendar
import numpy as np
import netCDF4 as nc

ym, fmed = sys.argv[1:3]
Y, M = int(ym[:4]), int(ym[4:]); ND = calendar.monthrange(Y, M)[1]
A = '/home/abianco/ARG30/'
if ym == '202401':
    RUN = [A + 'OUT_ene_M32/chim_ARG30.M32ene_2023123100_768_out.nc', A + 'OUT_ene_M32on/chim_ARG30.M32onene_2023123100_768_out.nc']
    OFF = 24
else:
    RUN = [A + 'OUT_%s_%s/chim_ARG30.%s_%s0100_%d_out.nc' % (ym, c, c, ym, ND * 24) for c in ('M32', 'M32on')]
    OFF = 0
HMED = (16, 17, 18, 19)
s = np.zeros((20, 159, 79)); n = 0
for f in RUN:
    d = nc.Dataset(f)
    assert int(float(d['Times'][OFF + HMED[0] - 1])) == int('%04d%02d01%02d0000' % (Y, M, HMED[0]))
    for dd in range(ND):
        for H in HMED:
            hl = np.asarray(d['hlay'][OFF + 24 * dd + H - 1], 'f8')
            s += 0.5 * (hl + np.concatenate([np.zeros((1,) + hl.shape[1:]), hl[:-1]])); n += 1
    d.close()
z = dict(np.load(fmed))
z['alt_km'] = (s / n / 1000).astype('f4')
np.savez_compressed(fmed, **z)
print(ym, 'altura centro de capa (media ARG30): capa 1 %.0f m, capa 10 %.2f km, capa 20 %.2f km' % (z['alt_km'][0].mean() * 1000, z['alt_km'][9].mean(), z['alt_km'][-1].mean()))
