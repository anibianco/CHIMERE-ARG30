#!/usr/bin/env python3
"""
TROPOMI HCHO L2 (OFFL, GES DISC) frente a la columna de HCHO de CHIMERE ARG30, un mes de 2024.

Por órbita: descarga -> píxeles del dominio con qa_value > 0.5 -> celda ARG30 más cercana (centro a < 25 km)
-> perfil del modelo de esa celda en el instante horario más cercano al píxel (15..20 UTC) -> columna suavizada con el kernel:
     N' = sum_l A(p_l) * pc_l   (capas del modelo bajo la tropopausa TM5; A interpolado en log p)
        + sum_j A_j * xa_j * aire_j   (capas TM5 bajo la tropopausa y por encima del techo del modelo, a priori TM5)
-> se borra la órbita. Acumula por (día, celda): media de TROPOMI, del modelo con kernel y sin kernel (B y acoplado).
Columna sin kernel: suma de las capas del modelo bajo la tropopausa TM5 + a priori por encima del techo.

Uso: python s5p_hcho_vs_chimere.py YYYYMM lista.txt   (lista: URLs de GES DISC o rutas a recortes .npz)
      perfiles_hcho_MES.npz visor_ene_datos.npz salida.npz
(perfiles de extraer_hcho_mes.py; visor_ene_datos.npz solo aporta la grilla lat/lon)
"""
import os, sys, time, subprocess
import numpy as np
import netCDF4 as nc
from scipy.spatial import cKDTree

ym, urls, fperf, fvis, fout = sys.argv[1:6]
TMP = os.path.expanduser('~/S5P_HCHO_2024/tmp_' + ym)   # una carpeta por mes: se pueden correr en paralelo
os.makedirs(TMP, exist_ok=True)
NA = 6.02214076e23; G = 9.80665; MAIR = 28.9647e-3
PTOP = 20000.0                      # techo del modelo (pres_topdom = 200 hPa)
MOL2MOLEC = 6.02214e19              # mol m-2 -> molec cm-2
import datetime as _dt
TMES = (_dt.datetime(int(ym[:4]), int(ym[4:]), 1) - _dt.datetime(2010, 1, 1)).total_seconds()

P = np.load(fperf); HOR = list(P['horas_utc']); ND = int(P['ND'])
PC = {r: P['pc_' + r] for r in ('B', 'on')}      # (31, nh, 20, 159, 79)
PM = {r: P['pmid_' + r] for r in ('B', 'on')}
V = np.load(fvis); lat = V['lat'].astype('f8'); lon = V['lon'].astype('f8')
R, C = lat.shape; RC = R * C


def xyz(la, lo):
    la = np.radians(la); lo = np.radians(lo)
    return np.c_[np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)]


tree = cKDTree(xyz(lat.ravel(), lon.ravel()))
DMAX = 25.0 / 6371.0

def guardar(fn, nproc):
    n = S['n']
    out = {'n': n.reshape(ND, R, C).astype('f4'), 'orbitas': np.array(nproc), 'norb': np.array(len(lista))}
    with np.errstate(invalid='ignore', divide='ignore'):
        for k in ('sat', 'kB', 'kon', 'rB', 'ron'):
            out[k] = (S[k] / n / 1e15).reshape(ND, R, C).astype('f4')     # 10^15 molec cm-2, NaN sin datos
    tmp = fn + '.tmp.npz'
    np.savez_compressed(tmp, **out); os.replace(tmp, fn)


S = {k: np.zeros((ND, RC)) for k in ('sat', 'kB', 'kon', 'rB', 'ron', 'n')}
log = open(fout.replace('.npz', '.log'), 'a')
t0 = time.time()
lista = [u.strip() for u in open(urls) if u.strip()]
for io, u in enumerate(lista):
    if u.endswith('.npz'):                 # recorte de s5p_bajar_recortes.py
        z = np.load(u)
        if 'vacio' in z.files:
            continue
        la = z['la']; lo = z['lo']; vc = z['vc']; ps = z['ps']; itr = z['itr']; a = z['a']; b = z['b']
        dt_ms = z['t_ms'] - TMES * 1e3
        ak = z['ak'].astype('f8'); xa = z['xa'].astype('f8'); n0 = vc.size
    else:
        f = os.path.join(TMP, os.path.basename(u))
        for intento in range(3):
            rc = subprocess.call(['curl', '-s', '-f', '-n', '-L', '-c', TMP + '/ck', '-b', TMP + '/ck', '-o', f, u])
            if rc == 0:
                break
        if rc != 0:
            print('FALLA descarga', u, file=log, flush=True); continue
        d = nc.Dataset(f); Pr = d['PRODUCT']; I = d['PRODUCT/SUPPORT_DATA/INPUT_DATA']; Dr = d['PRODUCT/SUPPORT_DATA/DETAILED_RESULTS']
        la = Pr['latitude'][0]; lo = Pr['longitude'][0]
        dom = (la > -63) & (la < -17) & (lo > -82) & (lo < -45)
        sl = np.where(dom.any(1))[0]
        if sl.size == 0:
            d.close(); os.remove(f); continue
        s0, s1 = sl.min(), sl.max() + 1
        la = np.asarray(la[s0:s1], 'f8'); lo = np.asarray(lo[s0:s1], 'f8')
        qa = np.asarray(Pr['qa_value'][0, s0:s1], 'f4')
        vc = Pr['formaldehyde_tropospheric_vertical_column'][0, s0:s1]
        ok = (qa > 0.5) & ~np.ma.getmaskarray(vc) & dom[s0:s1]
        vc = np.asarray(np.ma.filled(vc, np.nan), 'f8') * MOL2MOLEC
        # delta_time: ms desde el inicio del día de la órbita (variable time, s desde 2010-01-01)
        t_ref = float(Pr['time'][0]) - TMES
        dt_ms = np.asarray(Pr['delta_time'][0, s0:s1], 'f8') + t_ref * 1e3
        ps = np.asarray(I['surface_pressure'][0, s0:s1], 'f8')
        itr = np.asarray(I['tm5_tropopause_layer_index'][0, s0:s1])
        a = np.asarray(I['tm5_constant_a'][0], 'f8'); b = np.asarray(I['tm5_constant_b'][0], 'f8')
        ak = Dr['averaging_kernel'][0, s0:s1]; xa = Dr['formaldehyde_profile_apriori'][0, s0:s1]
        ii = np.where(ok)
        n0 = ii[0].size
        if n0 == 0:
            d.close(); os.remove(f); continue
        la = la[ii]; lo = lo[ii]; vc = vc[ii]; dt_ms = dt_ms[ii]; ps = ps[ii]; itr = itr[ii]
        ak = np.asarray(np.ma.filled(ak, np.nan), 'f8')[ii]; xa = np.asarray(np.ma.filled(xa, np.nan), 'f8')[ii]
        d.close(); os.remove(f)
    # celda y tiempo
    dist, cell = tree.query(xyz(la, lo))
    # instante horario del modelo más cercano al píxel (las salidas son instantáneas a hora entera)
    hr = np.round(dt_ms / 3.6e6).astype(int); day = hr // 24; hu = hr % 24
    keep = (dist < DMAX) & (day >= 0) & (day < ND) & (hu >= HOR[0]) & (hu <= HOR[-1]) & np.isfinite(vc) & np.isfinite(ak).all(1) & np.isfinite(xa).all(1)
    if not keep.any():
        continue
    cell = cell[keep]; day = day[keep]; ih = hu[keep] - HOR[0]; vc = vc[keep]; ps = ps[keep]; itr = itr[keep]; ak = ak[keep]; xa = xa[keep]
    N = cell.size; r_, c_ = np.divmod(cell, C)
    # niveles TM5 (centros) y bordes
    ptm = a[None, :] + b[None, :] * ps[:, None]                      # (N,34), decreciente
    edge = np.empty((N, 35)); edge[:, 0] = ps; edge[:, 1:34] = 0.5 * (ptm[:, :-1] + ptm[:, 1:]); edge[:, 34] = 0.0
    aire = (edge[:, :-1] - edge[:, 1:]) / (G * MAIR) * NA / 1e4     # molec cm-2 por capa TM5
    lyr = np.arange(34)[None, :]
    trop = lyr <= itr[:, None]
    ptrop = np.take_along_axis(edge, (itr + 1)[:, None], 1)[:, 0]   # borde superior de la capa de tropopausa
    sobre = trop & (ptm < PTOP)                                       # capas TM5 por encima del techo del modelo
    extra_k = np.where(sobre, ak * xa * aire, 0).sum(1)
    extra_r = np.where(sobre, xa * aire, 0).sum(1)
    lptm = np.log(ptm)
    for run in ('B', 'on'):
        pc = PC[run][day, ih, :, r_, c_].astype('f8')                 # (N,20)
        pm = PM[run][day, ih, :, r_, c_].astype('f8')
        lpm = np.log(pm)
        # interpolación lineal en log p de A (34 niveles TM5, p decreciente) a los niveles del modelo
        k = (ptm[:, None, :] > pm[:, :, None]).sum(2)                 # cantidad de niveles TM5 con p mayor
        k = np.clip(k, 1, 33)
        l0 = np.take_along_axis(lptm, k - 1, 1); l1 = np.take_along_axis(lptm, k, 1)
        a0 = np.take_along_axis(ak, k - 1, 1); a1 = np.take_along_axis(ak, k, 1)
        w = np.clip((lpm - l0) / (l1 - l0), 0, 1)
        akm = a0 + w * (a1 - a0)
        akm = np.where(pm > ptm[:, :1], ak[:, :1], akm)                # bajo el primer nivel TM5: valor de superficie
        bajo = pm > ptrop[:, None]
        nk = np.where(bajo, akm * pc, 0).sum(1) + extra_k
        nr = np.where(bajo, pc, 0).sum(1) + extra_r
        np.add.at(S['k' + run], (day, cell), nk)
        np.add.at(S['r' + run], (day, cell), nr)
    np.add.at(S['sat'], (day, cell), vc)
    np.add.at(S['n'], (day, cell), 1)
    if (io + 1) % 5 == 0:
        guardar(fout.replace('.npz', '_parcial.npz'), io + 1)
    print('%3d/%d %s  píxeles qa>0.5 %d  usados %d  %.0f s' % (io + 1, len(lista), os.path.basename(u)[20:35], n0, N, time.time() - t0), file=log, flush=True)

guardar(fout, len(lista))
print('listo', fout, '%.0f s' % (time.time() - t0), file=log, flush=True)
