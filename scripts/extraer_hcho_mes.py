#!/usr/bin/env python3
"""
HCHO de CHIMERE ARG30 para comparar con TROPOMI, un mes de 2024 (las dos corridas: B y acoplado).

Las salidas *_out.nc son instantáneas al final de cada hora: el registro i es el instante inicio + (i+1) h.
Para el instante H (UTC, hora entera) del día d del mes: índice = OFF + 24*d + H - 1
(OFF = 24 en enero, que empieza el 31/12 con un día de spin-up; 0 en los demás meses).

Salida 1 (perfiles, para aplicar kernels), instantes 15..20 UTC:
  pc_<run>   (ND, 6, 20, 159, 79) columna parcial por capa [molec cm-2] = ppb*1e-9 * airm * espesor*100
  pmid_<run> (ND, 6, 20, 159, 79) presión de la capa [Pa]
  El espesor se deriva de hlay (altura del tope de capa), que está en accurmet=medium (thlay no).
Salida 2 (perfil medio, para el visor): media del mes en los instantes 16..19 UTC
  hcho_ppb_<run> (20, 159, 79), pres_hPa (20, 159, 79), alt_km (20, 159, 79) altura del centro de capa sobre el suelo

Uso: python extraer_hcho_mes.py YYYYMM perfiles.npz perfil_medio.npz
"""
import sys, time, calendar
import numpy as np
import netCDF4 as nc

ym, fperf, fmed = sys.argv[1:4]
Y, M = int(ym[:4]), int(ym[4:])
ND = calendar.monthrange(Y, M)[1]
A = '/home/abianco/ARG30/'
if ym == '202401':
    RUN = {'B': A + 'OUT_ene_M32/chim_ARG30.M32ene_2023123100_768_out.nc',
           'on': A + 'OUT_ene_M32on/chim_ARG30.M32onene_2023123100_768_out.nc'}
    OFF = 24
else:
    H = ND * 24
    RUN = {c: A + 'OUT_%s_%s/chim_ARG30.%s_%s0100_%d_out.nc' % (ym, cfg, cfg, ym, H) for c, cfg in (('B', 'M32'), ('on', 'M32on'))}
    OFF = 0
HORAS = list(range(15, 21))
HMED = (16, 17, 18, 19)
t0 = time.time()
res = {'horas_utc': np.array(HORAS), 'ND': np.array(ND)}
med = {'horas_utc': np.array(HMED)}
pres_med = []; alt_med = []
for run, f in RUN.items():
    d = nc.Dataset(f)
    # control: el instante del primer registro usado debe ser el día 1, 15 UTC
    k0 = OFF + HORAS[0] - 1
    tk = int(float(d['Times'][k0]))
    assert tk == int('%04d%02d01%02d0000' % (Y, M, HORAS[0])), (run, tk)
    pc = np.zeros((ND, len(HORAS), 20, 159, 79), np.float32)
    pm = np.zeros_like(pc)
    sh = np.zeros((20, 159, 79)); sp = np.zeros_like(sh); sz = np.zeros_like(sh); nm = 0
    for dd in range(ND):
        a = OFF + 24 * dd + HORAS[0] - 1; b = a + len(HORAS)
        h = np.asarray(d['HCHO'][a:b], 'f8'); am = np.asarray(d['airm'][a:b], 'f8')
        hl = np.asarray(d['hlay'][a:b], 'f8')
        th = np.diff(np.concatenate([np.zeros((hl.shape[0], 1) + hl.shape[2:]), hl], axis=1), axis=1)
        p = np.asarray(d['pres'][a:b], 'f8')
        pc[dd] = h * 1e-9 * am * th * 100.0
        pm[dd] = p
        for j, H_ in enumerate(HORAS):
            if H_ in HMED:
                sh += h[j]; sp += p[j]; sz += hl[j] - 0.5 * th[j]; nm += 1
    d.close()
    res['pc_' + run] = pc; res['pmid_' + run] = pm
    med['hcho_ppb_' + run] = (sh / nm).astype('f4'); pres_med.append(sp / nm); alt_med.append(sz / nm)
    print(ym, run, 'columna media %.3g molec/cm2' % pc.sum(2).mean(), 'HCHO sup %.2f ppb' % med['hcho_ppb_' + run][0].mean(),
          '%.0f s' % (time.time() - t0), flush=True)
med['pres_hPa'] = (np.mean(pres_med, 0) / 100).astype('f4')
med['alt_km'] = (np.mean(alt_med, 0) / 1000).astype('f4')
np.savez(fperf, **res)
np.savez_compressed(fmed, **med)
print('listo', fperf, fmed, '%.0f s' % (time.time() - t0))
