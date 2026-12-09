#!/usr/bin/env python3
"""
Extrae resúmenes de enero 2024 (camino B y acoplado) para el visor CHIMERE ARG30.
Para cada variable y corrida guarda:
  dia  (31, 159, 79)  media diaria (días UTC 1..31)
  diur (24, 159, 79)  media de enero por hora local (UTC-3), 0..23
  hor  (744,)         media horaria sobre Argentina (concentraciones) o total horario (emisiones, t/h)
Índice horario k = 0..743 <-> intervalo UTC [k, k+1) h desde 2024-01-01 00 (se descarta el 31/12, spin-up).
Python 3.6 (venv_viz en Serafín).
"""
import json, sys, time
import datetime as dt
import numpy as np
import netCDF4 as nc

A = '/home/abianco/ARG30/'
RUN = {'B': A + 'OUT_ene_M32/chim_ARG30.M32ene_2023123100_768_',
       'on': A + 'OUT_ene_M32on/chim_ARG30.M32onene_2023123100_768_'}
ED = '/home/abianco/chimere_inputs/EMIS_MEGAN32_INBN2_ARG30/EMIS.ARG30.%s.s.nc'
J0, NT = 24, 744
NA = 6.02214076e23
MT = ['APINEN', 'BPINEN', 'LIMONE', 'OCIMEN', 'TERPEN']
MM = {'C5H8': 68.12, 'APINEN': 136.23, 'BPINEN': 136.23, 'LIMONE': 136.23, 'OCIMEN': 136.23, 'TERPEN': 136.23}
OFF = -3

mk = json.load(open(sys.argv[1]))
MASK = np.array(mk['mask'], np.uint8).reshape(159, 79).astype(bool)
OUT = sys.argv[2]

# variables de superficie: id -> (lista de especies sumadas, factor, unidad, nombre, grupo)
SUP = [
    ('O3',    ['O3'],                   1.0,  'ppb',   'Ozono (O₃)', 'conc'),
    ('ISOP',  ['C5H8'],                 1.0,  'ppb',   'Isopreno', 'conc'),
    ('MT',    MT,                       1.0,  'ppb',   'Monoterpenos', 'conc'),
    ('HCHO',  ['HCHO'],                 1.0,  'ppb',   'Formaldehído (HCHO)', 'conc'),
    ('MVKMAC', ['MVK', 'MAC'],          1.0,  'ppb',   'MVK + MACR', 'conc'),
    ('NO2',   ['NO2'],                  1.0,  'ppb',   'NO₂', 'conc'),
    ('OH',    ['OH'],                   1e3,  'ppt',   'OH', 'conc'),
    ('PM25',  ['PM25'],                 1.0,  'µg m⁻³', 'PM2,5', 'conc'),
    ('BSOA',  ['pBiA1D', 'pBiBmP', 'pISOPA1'], 1.0, 'µg m⁻³', 'AOS biogénico', 'conc'),
    ('T2',    ['tem2'],                 1.0,  '°C',    'Temperatura a 2 m', 'met'),
    ('SWRD',  ['swrd'],                 1.0,  'W m⁻²', 'Radiación solar en superficie', 'met'),
]


def resumen(x):
    """x: (744, 159, 79) -> dia, diur (hora local)."""
    dia = x.reshape(31, 24, 159, 79).mean(1)
    diur = np.zeros((24, 159, 79), np.float64)
    hu = np.arange(NT) % 24
    for hl in range(24):
        diur[hl] = x[hu == (hl - OFF) % 24].mean(0)
    return dia.astype(np.float32), diur.astype(np.float32)


res = {}
meta = []
t0 = time.time()
for run, pre in RUN.items():
    d = nc.Dataset(pre + 'out.nc')
    for vid, sps, fac, uni, nom, grp in SUP:
        if grp == 'met' and run == 'on':
            continue                      # meteorología idéntica entre corridas (verificado en fase 4)
        x = np.zeros((NT, 159, 79), np.float64)
        for s in sps:
            v = d[s]
            for a in range(J0, J0 + NT, 96):
                b = min(a + 96, J0 + NT)
                if v.ndim == 4:
                    x[a - J0:b - J0] += np.asarray(v[a:b, 0], 'f8')
                else:
                    x[a - J0:b - J0] += np.asarray(v[a:b], 'f8')
        x *= fac
        if vid == 'T2':
            x -= 273.15
        dia, diur = resumen(x)
        hor = x[:, MASK].mean(1).astype(np.float32)
        res['%s_%s_dia' % (vid, run)] = dia
        res['%s_%s_diur' % (vid, run)] = diur
        res['%s_%s_hor' % (vid, run)] = hor
        if run == 'B':
            meta.append(dict(id=vid, nombre=nom, unidad=uni, grupo=grp, agg='media'))
        print('%-6s %-2s media ARG %.4g  (%.0f s)' % (vid, run, hor.mean(), time.time() - t0), flush=True)

    # columna de HCHO (molec/cm2): sum(HCHO ppb * 1e-9 * airm * thlay*100)
    x = np.zeros((NT, 159, 79), np.float64)
    for a in range(J0, J0 + NT, 24):
        b = min(a + 24, J0 + NT)
        h = np.asarray(d['HCHO'][a:b], 'f8'); am = np.asarray(d['airm'][a:b], 'f8'); th = np.asarray(d['thlay'][a:b], 'f8')
        x[a - J0:b - J0] = (h * 1e-9 * am * th * 100.0).sum(1)
    x /= 1e15
    dia, diur = resumen(x)
    res['HCHOcol_%s_dia' % run] = dia; res['HCHOcol_%s_diur' % run] = diur
    res['HCHOcol_%s_hor' % run] = x[:, MASK].mean(1).astype(np.float32)
    if run == 'B':
        meta.append(dict(id='HCHOcol', nombre='Columna de HCHO', unidad='10¹⁵ molec cm⁻²', grupo='col', agg='media'))
    print('HCHOcol %-2s media ARG %.4g  (%.0f s)' % (run, x[:, MASK].mean(), time.time() - t0), flush=True)
    d.close()

# emisiones biogénicas, mg m-2 h-1 ; serie = total horario de Argentina en t/h (celdas de 30 km)
def a_mg(x, sp):
    return x * 1e4 * MM[sp] / NA * 1e3 * 3600.0

bem = nc.Dataset(RUN['on'] + 'bem.nc')
lat = np.asarray(bem['nav_lat'][:], 'f4'); lon = np.asarray(bem['nav_lon'][:], 'f4')
days = [dt.date(2024, 1, 1) + dt.timedelta(i) for i in range(32)]
E = {dd: nc.Dataset(ED % dd.strftime('%Y%m%d')) for dd in days}
for vid, sps, nom in [('E_ISOP', ['C5H8'], 'Emisión de isopreno'), ('E_MT', MT, 'Emisión de monoterpenos')]:
    for run in ['B', 'on']:
        x = np.zeros((NT, 159, 79), np.float64)
        for s in sps:
            if run == 'on':
                x += np.asarray(bem[s][J0:J0 + NT], 'f8') * 1e3 * 3600.0   # bem en g m-2 s-1
            else:
                y = []
                for dd in days[:31]:
                    y.append(np.asarray(E[dd][s][1:, 0], 'f8'))
                    y.append(np.asarray(E[dd + dt.timedelta(1)][s][:1, 0], 'f8'))
                x += a_mg(np.concatenate(y), s)
        dia, diur = resumen(x)
        res['%s_%s_dia' % (vid, run)] = dia; res['%s_%s_diur' % (vid, run)] = diur
        res['%s_%s_hor' % (vid, run)] = (x[:, MASK].sum(1) * 9e8 / 1e9).astype(np.float32)   # mg/h por celda -> t/h
        print('%-6s %-2s total ARG %.1f Gg  (%.0f s)' % (vid, run, res['%s_%s_hor' % (vid, run)].sum() / 1e3, time.time() - t0), flush=True)
    meta.append(dict(id=vid, nombre=nom, unidad='mg m⁻² h⁻¹', grupo='emis', agg='total', unidad_serie='t h⁻¹'))

res['lat'] = lat; res['lon'] = lon; res['mask'] = MASK.astype(np.uint8)
np.savez_compressed(OUT, **res)
json.dump(meta, open(OUT.replace('.npz', '_meta.json'), 'w'), ensure_ascii=False)
print('listo', OUT, '%.0f s' % (time.time() - t0))
