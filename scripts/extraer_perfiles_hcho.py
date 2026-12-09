#!/usr/bin/env python3
"""
Perfiles de HCHO de CHIMERE ARG30 (enero 2024) a las horas de paso de TROPOMI, para aplicar kernels.
Para cada corrida (B, on), día (1..31) y hora UTC h en HORAS (intervalo [h, h+1), centro h:30):
  pc   (31, nh, 20, 159, 79)  columna parcial de HCHO por capa [molec cm-2] = ppb*1e-9 * airm * thlay*100
  pmid (31, nh, 20, 159, 79)  presión de la capa [Pa]
Índice en out.nc: 24 + 24*d + h (el 31/12 es spin-up).
Uso: python extraer_perfiles_hcho.py salida.npz
"""
import sys, time
import numpy as np
import netCDF4 as nc

A = '/home/abianco/ARG30/'
RUN = {'B': A + 'OUT_ene_M32/chim_ARG30.M32ene_2023123100_768_out.nc',
       'on': A + 'OUT_ene_M32on/chim_ARG30.M32onene_2023123100_768_out.nc'}
HORAS = list(range(15, 21))
t0 = time.time()
res = {'horas_utc': np.array(HORAS)}
for run, f in RUN.items():
    d = nc.Dataset(f)
    pc = np.zeros((31, len(HORAS), 20, 159, 79), np.float32)
    pm = np.zeros_like(pc)
    for dd in range(31):
        a = 24 + 24 * dd + HORAS[0]; b = a + len(HORAS)
        h = np.asarray(d['HCHO'][a:b], 'f8'); am = np.asarray(d['airm'][a:b], 'f8')
        th = np.asarray(d['thlay'][a:b], 'f8')
        pc[dd] = h * 1e-9 * am * th * 100.0
        pm[dd] = np.asarray(d['pres'][a:b], 'f4')
    res['pc_' + run] = pc; res['pmid_' + run] = pm
    print(run, 'columna media %.3g molec/cm2' % pc.sum(2).mean(), '%.0f s' % (time.time() - t0), flush=True)
    d.close()
np.savez(sys.argv[1], **res)
print('listo', sys.argv[1], '%.0f s' % (time.time() - t0))
